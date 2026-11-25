#!/usr/bin/env python3
"""Submit independent frozen FullClosure shards with audited completed skips.

The explicit --all-at-once-authorized flag records the user's override of the
original 12-worker policy. No DAG, wave size, or materialization cap is used.
Uncertain submission intents are never automatically retried.
"""
import argparse
import datetime as dt
import fcntl
import json
from pathlib import Path
import re
import shutil
import subprocess
import uuid

from manageRun3MC import verify, v6_receipt, parse_submission
from mergeRun3MC import digest, require, write_json, normalize_v6_artifact
from fullClosureReuse import validate_receipt

REPO = Path(__file__).resolve().parents[1]
SCHEDD = 'bigbird28.cern.ch'


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def run(command, timeout=40):
    return subprocess.run(command, capture_output=True, text=True, timeout=timeout)


def no_active(constraint):
    # condor_q -json can print no bytes for an empty queue. Require the explicit
    # scheduler identity and a successful textual total, never an empty string.
    result = run(['condor_q','-name',SCHEDD,'-constraint',constraint,'-totals'])
    require(result.returncode == 0 and '-- Schedd: '+SCHEDD in result.stdout and
            re.search(r'^Total for query: 0 jobs;',result.stdout,re.M),
            'Active jobs or unknown queue state: '+result.stdout+result.stderr)
    return dict(utc=now(),constraint=constraint,stdout=result.stdout,stderr=result.stderr)


def campaign_constraint(manifest):
    return 'Owner == "jvelazqu" && EECRun3Campaign == "'+manifest['archive_sha256'][:16]+'"'


def wrapper(original, checksum):
    needle='exec python3 condor/run3_mc_worker.py "$eec_card" "$eec_shard" "$eec_sha" "${4:-historical}" "${5:-legacy}"'
    require(original.count(needle)==1, 'Unrecognized frozen wrapper')
    # Keep the frozen event processor and all its inputs unchanged. Exit 10 is
    # the only preflight outcome allowed to reach that processor.
    replacement='''printf '%s  %s\\n' 'CHECKSUM' "$eec_scratch/fullClosureReuse.py" | sha256sum -c -
set +e
python3 "$eec_scratch/fullClosureReuse.py" "$eec_card" "$eec_shard" "$eec_sha" "${4:-historical}" "${5:-legacy}"
eec_reuse_status=$?
set -e
if [[ "$eec_reuse_status" == 0 ]]; then exit 0; fi
if [[ "$eec_reuse_status" != 10 ]]; then exit "$eec_reuse_status"; fi
'''.replace('CHECKSUM',checksum)+needle
    return original.replace(needle,replacement)


def prepare(root, name, authorized):
    require(authorized, 'Explicit all-at-once authorization is required')
    require(re.fullmatch('[A-Za-z0-9_]+',name), 'Unsafe output directory')
    with (root/'.v6_controller.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        manifest=verify(root)
        require(all(c['producer']=='folded' and c['family']=='U0' and c['submit_enabled'] for c in manifest['configurations']),
                'Dedicated folded U0 campaign required')
        state=json.loads((root/'v6_submissions.json').read_text())
        require('full_closure_parallel' not in state, 'Another parallel controller already owns the campaign')
        prior=[state[k] for k in ('full_closure_dag','pending_full_closure_recovery') if k in state]
        constraint=campaign_constraint(manifest)
        for owner in prior:
            require(type(owner.get('dag_cluster')) is int, 'Unresolved old controller')
            constraint+=' || (Owner == "jvelazqu" && (ClusterId == %d || DAGManJobId == %d))'%(owner['dag_cluster'],owner['dag_cluster'])
        absence=no_active(constraint)
        require(Path(manifest['output_root']).is_dir(), 'Output filesystem unavailable; cannot audit missing receipts')
        target=root/name;target.mkdir(exist_ok=False);(target/'logs').mkdir()
        write_json(target/'queue_before.json',absence)
        write_json(target/'previous_controller_state.json',state)
        token=uuid.uuid4().hex
        jobs=[];complete=[];groups=[]
        for config in manifest['configurations']:
            pending=[];done=[]
            for shard in range(config['job_count']):
                logical=config['id']+':production:'+str(shard)
                data=v6_receipt(root,manifest,config,'production',shard)
                if data is None:
                    row=dict(logical=logical,card_id=config['id'],phase='production',shard=shard,attempt=uuid.uuid4().hex)
                    pending.append(row);jobs.append(row)
                else:
                    rows,entries=validate_receipt(data,config,manifest,shard,normalize_v6_artifact)
                    path=Path(manifest['output_root'])/config['sample']/config['id']/'production'/('job%05d.run.json'%shard)
                    row=dict(logical=logical,card_id=config['id'],shard=shard,status='OUTPUT_VALIDATED',
                        receipt_path=str(path),receipt_sha256=digest(path),job_sha256=data['job_sha256'],
                        source_attempt=Path(rows[0]['path']).parent.name,processed_events=sum(entries))
                    done.append(row);complete.append(row)
            groups.append(dict(card_id=config['id'],expected=config['job_count'],validated=len(done),
                               pending=len(pending),intent=uuid.uuid4().hex,status='PREPARED'))
            print(config['id'],'validated',len(done),'pending',len(pending),flush=True)
        require(len(jobs)+len(complete)==sum(c['job_count'] for c in manifest['configurations']), 'Coverage partition differs')
        require(len({j['logical'] for j in jobs+complete})==len(jobs)+len(complete), 'Duplicate logical shard')
        for name_ in ('fullClosureReuse.py','parallelFullClosure.py'):
            shutil.copy2(REPO/'condor'/name_,target/name_)
        (target/'run_parallel.sh').write_text(wrapper((root/'run_job.sh').read_text(),digest(target/'fullClosureReuse.py')))
        (target/'run_parallel.sh').chmod(0o755)
        # Preserve the reviewed downstream workflow for explicit complete-only
        # finalization after independent workers have finished.
        previous=root/'full_dag_v4'
        old=json.loads((previous/'dag_index.json').read_text())
        require(digest(previous/'workflow.tar.gz')==old['workflow_sha256'],'Downstream workflow differs')
        for name_ in ('workflow.tar.gz','run_downstream.sh'):
            shutil.copy2(previous/name_,target/name_)
        for config,group in zip(manifest['configurations'],groups):
            cid=config['id'];pending=[j for j in jobs if j['card_id']==cid]
            itemdata=target/(cid+'.items')
            itemdata.write_text(''.join('%d %s\n'%(j['shard'],j['attempt']) for j in pending))
            original=(root/config['sample']/cid/'production.sub').read_text()
            replacements={
                'initialdir':str(target), 'executable':str(target/'run_parallel.sh'),
                'log':str(target/'logs/jobs.$(ClusterId).log'),
                'output':str(target/'logs/job.$(ClusterId).$(ProcId).out'),
                'error':str(target/'logs/job.$(ClusterId).$(ProcId).err'),
                'transfer_input_files':str(root/'analysis_payload.tar.gz')+','+str(target/'fullClosureReuse.py'),
                '+JobBatchName':'"'+manifest['tag']+'_parallel_'+('OO_integrated' if 'integrated' in cid else 'OO_split' if config['sample']=='OOMC' else 'pp')+'"'}
            for key,value in replacements.items():
                original,n=re.subn(r'^'+re.escape(key)+r'\s*=.*$',key+' = '+value,original,flags=re.M)
                require(n==1,'Missing/duplicate submit key: '+key)
            require(original.count('queue 1')==1,'Unexpected queue statement')
            desc=original.replace('queue 1',
                '+EECRun3Attempt = "$(attempt)"\n+EECFullClosureParallel = "'+token+'"\n'+
                '+EECParallelIntent = "'+group['intent']+'"\n+EECParallelControlSHA256 = "'+digest(target/'fullClosureReuse.py')+'"\n'+
                'queue shard,attempt from '+str(itemdata))
            require(not re.search(r'(?im)^\s*(max_materialize|max_idle|concurrency_limits)\s*=',desc),'Unexpected concurrency throttle')
            path=target/(cid+'.sub');path.write_text(desc)
            if pending:
                dryrun=target/(cid+'.dryrun.ads')
                result=run(['condor_submit','-name',SCHEDD,'-dry-run',str(dryrun),str(path)],90)
                require(result.returncode==0,'Submit dry run failed: '+result.stdout+result.stderr)
                ads=dryrun.read_text()
                require(len(re.findall(r'^ProcId\s*=\s*\d+\s*$',ads,re.M))==len(pending),'Dry run process count differs')
                for j in pending:
                    require(j['attempt'] in ads and j['logical'] in ads,'Dry run identity missing')
            closure=(previous/(cid+'_closure.sub')).read_text().replace(str(previous),str(target))
            closure=re.sub(r'^\+EECFullClosureDAG\s*=.*$', '+EECFullClosureParallel = "'+token+'"',closure,flags=re.M)
            (target/(cid+'_closure.sub')).write_text(closure)
        index=dict(schema_version=1,status='PREPARED',created_utc=now(),path=str(target),production_root=str(root),
            parallel_id=token,schedd=SCHEDD,archive_sha256=manifest['archive_sha256'],manifest_sha256=digest(root/'manifest.json'),
            workflow_sha256=old['workflow_sha256'],authorization='User explicitly authorized all remaining shards at once and override of previous 12-worker limit.',
            concurrency_limit=None,jobs=jobs,validated=complete,groups=groups,
            file_sha256={p.name:digest(p) for p in target.iterdir() if p.is_file()})
        write_json(target/'parallel_index.json',index)
        print(json.dumps(dict(path=str(target),validated=len(complete),pending=len(jobs),status=index['status'])),flush=True)
        return target


def submit(root, target):
    with (root/'.v6_controller.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        manifest=verify(root);path=target/'parallel_index.json';index=json.loads(path.read_text())
        require(index['status']=='PREPARED','Already submitted or uncertain: reconcile existing intents; do not resubmit')
        require(index['manifest_sha256']==digest(root/'manifest.json'),'Manifest differs')
        for name,checksum in index['file_sha256'].items():
            require(digest(target/name)==checksum,'Parallel control differs: '+name)
        statepath=root/'v6_submissions.json';state=json.loads(statepath.read_text())
        require('full_closure_parallel' not in state,'Parallel controller already installed')
        prior=json.loads((target/'previous_controller_state.json').read_text())
        require(state==prior,'Controller ownership changed during preparation')
        no_active(json.loads((target/'queue_before.json').read_text())['constraint'])
        for row in index['validated']:
            require(digest(row['receipt_path'])==row['receipt_sha256'],'Validated receipt changed before submission')
        # Atomic controller transition under the same lock as both old submitters.
        for key in ('full_closure_dag','pending_full_closure_recovery'):
            if key in state:
                retired=state.pop(key);retired.update(retired_utc=now(),status='CANCELLED_USER_REPLACED_WITH_INDEPENDENT_JOBS')
                state.setdefault('retired_full_closure_dags',[]).append(retired)
        state['full_closure_parallel']=dict(parallel_id=index['parallel_id'],path=str(target),status='SUBMISSION_INTENT',schedd=SCHEDD)
        for row in index['jobs']:
            previous=state['jobs'].get(row['logical'],{})
            state['jobs'][row['logical']]=dict(row,status='INTENT',parallel_id=index['parallel_id'],
                previous_attempts=previous.get('previous_attempts',[])+[{k:v for k,v in previous.items() if k!='previous_attempts'}])
        for row in index['validated']:
            state['jobs'][row['logical']].update(status='OUTPUT_VALIDATED',parallel_id=index['parallel_id'],receipt_sha256=row['receipt_sha256'])
        write_json(statepath,state)
        index['status']='SUBMISSION_INTENT';write_json(path,index)
        for group in index['groups']:
            if not group['pending']:
                group['status']='COMPLETE_VALIDATED';write_json(path,index);continue
            group['status']='INTENT';group['intent_utc']=now();write_json(path,index)
            command=['condor_submit','-name',SCHEDD,'-terse',str(target/(group['card_id']+'.sub'))]
            try:
                result=run(command,90)
                group.update(command=command,returncode=result.returncode,stdout=result.stdout,stderr=result.stderr)
                require(result.returncode==0,'Submission uncertain: '+result.stdout+result.stderr)
                cluster,count=parse_submission(result.stdout)
                require(count==group['pending'],'Submission process count differs')
                group.update(status='SUBMITTED',cluster=cluster,submitted_jobs=count,submitted_utc=now())
                for proc,row in enumerate(j for j in index['jobs'] if j['card_id']==group['card_id']):
                    state['jobs'][row['logical']].update(status='SUBMITTED',cluster_id=cluster,proc_id=proc,intent=group['intent'])
                write_json(statepath,state);write_json(path,index)
                print(group['card_id'],cluster,count,'SUBMITTED',flush=True)
            except BaseException as error:
                group.update(status='SUBMISSION_UNRESOLVED',error=repr(error));index['status']='SUBMISSION_UNRESOLVED'
                state['full_closure_parallel']['status']='SUBMISSION_UNRESOLVED'
                write_json(path,index);write_json(statepath,state)
                raise
        index['status']='SUBMITTED';index['submitted_utc']=now();write_json(path,index)
        state['full_closure_parallel']['status']='SUBMITTED';write_json(statepath,state)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command',choices=('prepare','submit'))
    parser.add_argument('--production-root',type=Path,required=True)
    parser.add_argument('--name',default='parallel_v1')
    parser.add_argument('--all-at-once-authorized',action='store_true')
    args=parser.parse_args()
    if args.command=='prepare':prepare(args.production_root,args.name,args.all_at_once_authorized)
    else:submit(args.production_root,args.production_root/args.name)


if __name__=='__main__':main()
