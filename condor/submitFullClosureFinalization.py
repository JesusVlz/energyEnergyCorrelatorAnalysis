#!/usr/bin/env python3
"""Submit a complete configuration's frozen merge/projection/closure exactly once."""
import argparse
import datetime as dt
import fcntl
import json
from pathlib import Path
import shutil
import subprocess
import uuid

from manageRun3MC import verify, v6_receipt, parse_submission
from mergeRun3MC import digest, require, write_json, normalize_v6_artifact
from fullClosureReuse import validate_receipt
from parallelFullClosure import no_active, SCHEDD


def dependencies(root, manifest, config, audited):
    require(audited['card_id']==config['id'] and audited['status']=='ALL_CANONICAL_RECEIPTS_AND_ARTIFACTS_VERIFIED',
            'Wrong audit configuration/status')
    expected=set(range(config['job_count']))
    rows=audited['shards']
    require(len(rows)==len(expected) and {r['shard'] for r in rows}==expected,'Incomplete/duplicate audited shard set')
    require(audited['source_files']==len(manifest['samples'][config['sample']]['inputs']),'Incomplete source files')
    verified=[]
    for row in rows:
        receipt=v6_receipt(root,manifest,config,'production',row['shard'])
        require(receipt is not None,'Missing dependency')
        normalized,entries=validate_receipt(receipt,config,manifest,row['shard'],normalize_v6_artifact)
        expected_path=Path(manifest['output_root'])/config['sample']/config['id']/'production'/('job%05d.run.json'%row['shard'])
        require(str(expected_path)==row['receipt_path'] and digest(expected_path)==row['receipt_sha256'] and
                receipt['job_sha256']==row['job_sha256'],'Dependency changed since audit')
        require(sum(entries)==row['processed_events'],'Dependency coverage changed')
        verified.append(dict(shard=row['shard'],receipt_path=str(expected_path),receipt_sha256=row['receipt_sha256'],
                             job_sha256=row['job_sha256'],artifacts=receipt['artifacts'],processed_events=sum(entries)))
    return verified


def submit(root, audit_path, config_ids):
    with (root/'.v6_controller.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        manifest=verify(root);statepath=root/'v6_submissions.json';state=json.loads(statepath.read_text())
        owner=state['full_closure_parallel'];target=Path(owner['path']);index=json.loads((target/'parallel_index.json').read_text())
        require(owner['parallel_id']==index['parallel_id'] and owner['status']=='SUBMITTED','Unexpected parallel owner')
        audit=json.loads(audit_path.read_text())
        require(audit['archive_sha256']==manifest['archive_sha256']==index['archive_sha256'] and
                audit['manifest_sha256']==digest(root/'manifest.json')==index['manifest_sha256'],'Frozen input identity changed')
        # File hashes include both payload-facing wrappers and prepared submits.
        for name,checksum in index['file_sha256'].items():
            require(digest(target/name)==checksum,'Frozen control changed: '+name)
        require(digest(target/'workflow.tar.gz')==index['workflow_sha256'],'Workflow archive changed')
        configs={c['id']:c for c in manifest['configurations']}
        require(config_ids and len(set(config_ids))==len(config_ids) and set(config_ids)<=set(configs),'Invalid configuration selection')
        destination=target/'finalization';destination.mkdir(exist_ok=True)
        for cid in config_ids:
            config=configs[cid];logical=cid+':full_closure:0'
            recordpath=destination/(cid+'.json')
            require(cid not in owner.get('closure_jobs',{}) and not recordpath.exists() and logical not in state['jobs'],
                    'Existing closure intent: reconcile it before any retry')
            matches=[g for g in audit['groups'] if g['card_id']==cid]
            require(len(matches)==1,'Missing/duplicate configuration audit')
            verified=dependencies(root,manifest,config,matches[0])
            receipt=Path(manifest['output_root'])/'closure_full'/cid/'closure_receipt.json'
            require(not receipt.exists(),'Existing canonical closure result: inspect before retry')
            # Include all same-campaign producer/closure attempts, regardless of
            # which controller token they carry.
            constraint='Owner == "jvelazqu" && EECRun3Campaign == "'+manifest['archive_sha256'][:16]+'" && (EECRun3Card == "'+cid+'" || EECV6LogicalJob == "'+logical+'")'
            absent=no_active(constraint)
            inventory=destination/(cid+'.inputs.json');write_json(inventory,dict(config=cid,shards=verified,queue=absent))
            intent=uuid.uuid4().hex;now=dt.datetime.now(dt.timezone.utc).isoformat()
            description=target/(cid+'_closure.sub')
            command=['condor_submit','-name',SCHEDD,'-terse','-append','+EECClosureIntent = "'+intent+'"',
                     '-append','+EECRun3Card = "'+cid+'"','-append','+EECRun3Attempt = "'+intent+'"',
                     '-append','+EECClosureInputInventorySHA256 = "'+digest(inventory)+'"',
                     '-append','+JobBatchName = "'+manifest['tag']+'_closure_'+cid+'"',str(description)]
            record=dict(status='INTENT',intent=intent,config=cid,logical=logical,parallel_id=owner['parallel_id'],
                        created_utc=now,archive_sha256=manifest['archive_sha256'],workflow_sha256=index['workflow_sha256'],
                        submit_sha256=digest(description),inventory_path=str(inventory),inventory_sha256=digest(inventory),
                        expected_shards=config['job_count'],command=command)
            owner.setdefault('closure_jobs',{})[cid]=record
            state['jobs'][logical]=dict(status='INTENT',attempt=intent,phase='full_closure',card_id=cid,parallel_id=owner['parallel_id'])
            # Both durable records precede the only scheduler mutation.
            write_json(recordpath,record);write_json(statepath,state)
            try:
                result=subprocess.run(command,capture_output=True,text=True,timeout=90)
                record.update(returncode=result.returncode,stdout=result.stdout,stderr=result.stderr)
                require(result.returncode==0,'Submission uncertain: '+result.stdout+result.stderr)
                cluster,count=parse_submission(result.stdout)
                require(count==1,'Expected exactly one closure process')
                record.update(status='SUBMITTED',cluster=cluster,proc=0,submitted_utc=dt.datetime.now(dt.timezone.utc).isoformat())
                state['jobs'][logical].update(status='SUBMITTED',cluster=cluster,proc=0)
                for row in verified:
                    state['jobs'][cid+':production:'+str(row['shard'])].update(status='OUTPUT_VALIDATED',receipt_sha256=row['receipt_sha256'])
                write_json(recordpath,record);write_json(statepath,state)
                print(json.dumps(record),flush=True)
            except BaseException as error:
                record.update(status='SUBMISSION_UNRESOLVED',error=repr(error))
                state['jobs'][logical]['status']='SUBMISSION_UNRESOLVED'
                write_json(recordpath,record);write_json(statepath,state)
                raise


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--production-root',required=True,type=Path)
    parser.add_argument('--audit',required=True,type=Path)
    parser.add_argument('--config',required=True,action='append')
    args=parser.parse_args();submit(args.production_root,args.audit,args.config)


if __name__=='__main__':main()
