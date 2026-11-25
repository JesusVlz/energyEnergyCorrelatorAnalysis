#!/usr/bin/env python3
"""Receipt-bound pair export reduction controller, with a pilot per frozen WP.

Only the six explicitly selected full-review populations are admitted. Existing
submission intents are never retried automatically. Every event loop runs in
Condor; this controller only validates receipts and submits independent jobs.
"""
import argparse,datetime,fcntl,hashlib,json,shutil,subprocess,tarfile,uuid
from pathlib import Path
from urllib.parse import urlsplit
from manageRun3MC import verify,v6_receipt,parse_submission
from mergeRun3MC import digest,write_json
SCHEDD='bigbird28.cern.ch'
REPO=Path(__file__).resolve().parents[1]

def local(url):
    p=urlsplit(url)
    if p.scheme!='root' or p.netloc!='eoscms.cern.ch':raise ValueError('Unexpected endpoint')
    return Path('/'+p.path.lstrip('/'))

def prepare(root):
    root.mkdir();(root/'logs').mkdir();(root/'jobs').mkdir()
    groups=[];base=Path('/afs/cern.ch/user/j/jvelazqu/condor/production')
    for tag,sample in [('PreapprovalV6_20261115_pairs_v5','OOMC'),('PreapprovalV6_ppPairsNoID_20261116_v1','ppMC')]:
        source=base/tag;m=verify(source)
        for c in m['configurations']:
            if c['sample']==sample and c['family']=='P0' and c['submit_enabled']:
                groups.append(dict(root=str(source),manifest_sha256=digest(source/'manifest.json'),config=c['id'],system='OO' if sample=='OOMC' else 'pp',sample=sample,working_point=c['working_point'],namespace=c['namespace'],expected_shards=c['job_count'],expected_inputs=m['samples'][sample]['inputs'] if 'inputs' in m['samples'][sample] else [i for shard in m['samples'][sample]['shards'] for i in shard]))
    if len(groups)!=6:raise ValueError('Expected three WP for each collision system')
    staging=root/'payload';(staging/'condor').mkdir(parents=True);(staging/'validation/run3Pairs').mkdir(parents=True);(staging/'trackCorrectionTables').mkdir()
    for path in (REPO/'validation/run3Pairs').glob('*.py'):shutil.copy2(path,staging/'validation/run3Pairs'/path.name)
    shutil.copy2(REPO/'condor/reduceRun3PairExports.py',staging/'condor/reduceRun3PairExports.py')
    reference='trackCorrectionTables/trackPairEfficiencyCorrection_pp2017_32DeltaRBins_2023-07-11.root';shutil.copy2(REPO/reference,staging/reference)
    with tarfile.open(root/'payload.tar.gz','w:gz') as archive:archive.add(staging,arcname='analysis')
    checksum=digest(root/'payload.tar.gz')
    (root/'run.sh').write_text('#!/bin/bash\nset -eo pipefail\nprintf "%s  %s\\n" '+checksum+' payload.tar.gz | sha256sum -c -\ntar -xzf payload.tar.gz\nsource /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh\npython3 analysis/condor/reduceRun3PairExports.py "$1"\n')
    (root/'run.sh').chmod(0o755)
    write_json(root/'manifest.json',dict(schema=1,groups=groups,payload_sha256=checksum,wrapper_sha256=digest(root/'run.sh'),output_root='/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/FullReview_20261116_v1/pair_counts',max_logical_jobs=sum(g['expected_shards'] for g in groups),authorization='All remaining full-sample shards in parallel; exact frozen finite inventory',qualification='Counts and candidate diagnostics only; no map activation'))
    write_json(root/'state.json',dict(jobs={}))
    print(root,checksum,flush=True)

def admit_export(manifest,config,shard,path):
    """Validate frozen identity here; the worker verifies receipt/archive bytes.

    Pair reduction consumes only the export bundle. Do not serially rehash the
    unused native ROOT products on the submission host; every reducer verifies
    its exact downloaded receipt and bundle SHA before reading any event.
    """
    r=json.loads(path.read_text())
    expected=manifest['samples'][config['sample']]['shards'][shard]
    identity=dict(campaign=manifest['tag'],card_id=config['id'],phase='production',shard=shard,
        archive_sha256=manifest['archive_sha256'],card_sha256=config['card_sha256'],inputs=expected)
    checksum=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
    if r.get('status')!='PASS' or r.get('job_sha256')!=checksum or any(r.get(k)!=v for k,v in identity.items()):
        raise ValueError('Export receipt differs from frozen job')
    entries=r.get('source_entries',[])
    if len(entries)!=len(expected) or any(not isinstance(n,int) or n<0 for n in entries) or r.get('processed_expected')!=sum(entries):
        raise ValueError('Incomplete uncapped source coverage')
    bundles=[a for a in r.get('artifacts',[]) if a['name']=='artifacts.tar.gz']
    if len(bundles)!=1 or not local(bundles[0]['url']).is_relative_to(manifest['output_root']) or len(bundles[0]['sha256'])!=64 or bundles[0]['size']<=0:
        raise ValueError('Invalid immutable export bundle')
    return r


def completed(job):
    path=local(job['output_url']+'.json')
    if not path.exists():return None
    r=json.loads(path.read_text())
    if r['status']!='COUNTS_COMPLETE_NOT_NORMALIZED' or r['job_sha256']!=job['job_sha256'] or r['source_receipt_sha256']!=job['receipt_sha256']:raise ValueError('Count receipt mismatch')
    f=local(r['artifact']['url']);st=f.stat()
    if st.st_size!=r['artifact']['bytes']:raise ValueError('Count archive size differs')
    signature=[digest(path),st.st_size,st.st_mtime_ns]
    if job.get('verified_signature')!=signature:
        if digest(f)!=r['artifact']['sha256']:raise ValueError('Count archive checksum differs')
        job['verified_signature']=signature
    job['status']='COMPLETE';job['receipt']=str(path);return r

def tick(root):
    with (root/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        m=json.loads((root/'manifest.json').read_text());state=json.loads((root/'state.json').read_text())
        if digest(root/'payload.tar.gz')!=m['payload_sha256'] or digest(root/'run.sh')!=m['wrapper_sha256']:raise ValueError('Frozen reduction payload changed')
        def save():write_json(root/'state.tmp.json',state);(root/'state.tmp.json').replace(root/'state.json')
        for job in state['jobs'].values():completed(job)
        save();pending=[]
        for g in m['groups']:
            src=Path(g['root'])
            if digest(src/'manifest.json')!=g['manifest_sha256']:raise ValueError('Source inventory changed')
            native=json.loads((src/'manifest.json').read_text());c=next(c for c in native['configurations'] if c['id']==g['config'])
            prefix=g['config']+':'
            existing=[j for key,j in state['jobs'].items() if key.startswith(prefix)]
            pilot_pass=any(j['status']=='COMPLETE' for j in existing)
            if existing and not pilot_pass:continue
            for shard in range(g['expected_shards']):
                logical=prefix+str(shard)
                if logical in state['jobs']:continue
                path=Path(native['output_root'])/c['sample']/c['id']/'production'/('job%05d.run.json'%shard)
                if not path.exists():continue
                receipt=admit_export(native,c,shard,path)
                if receipt is None:continue
                attempt=uuid.uuid4().hex
                record=dict(config=c['id'],system=g['system'],namespace=g['namespace'],working_point=g['working_point'],shard=shard,receipt_url='root://eoscms.cern.ch/'+str(path),receipt_sha256=digest(path),source_job_sha256=receipt['job_sha256'],source_archive_sha256=native['archive_sha256'],inputs=receipt['inputs'],output_url='root://eoscms.cern.ch/'+m['output_root']+'/'+c['id']+'/'+attempt+'/job%05d'%shard)
                jobfile=root/'jobs'/(attempt+'.json');write_json(jobfile,record)
                record.update(job_sha256=digest(jobfile),job_file=str(jobfile),logical=logical,status='INTENT',attempt=attempt,pilot=not pilot_pass)
                state['jobs'][logical]=record;pending.append(record)
                if not pilot_pass:break
        save()
        if pending:
            token=uuid.uuid4().hex;items=root/('queue_'+token+'.items')
            items.write_text(''.join(j['job_file']+' '+j['attempt']+'\n' for j in pending))
            sub=root/('queue_'+token+'.sub')
            sub.write_text(f'''universe = vanilla
initialdir = {root}
executable = {root}/run.sh
arguments = $(attempt).json
log = {root}/logs/count.$(ClusterId).log
output = {root}/logs/count.$(ClusterId).$(ProcId).out
error = {root}/logs/count.$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {root}/payload.tar.gz,$(jobfile)
transfer_output_files = ""
request_cpus = 1
request_memory = 8000MB
request_disk = 24000MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "workday"
+JobBatchName = "FullReview_pair_counts"
+EECCountCampaign = "{m['payload_sha256'][:16]}"
+EECCountAttempt = "$(attempt)"
max_retries = 0
priority = 10
queue jobfile,attempt from {items}
''')
            subprocess.run(['condor_submit','-name',SCHEDD,'-dry-run',str(sub.with_suffix('.ads')),str(sub)],capture_output=True,text=True,check=True,timeout=90)
            r=subprocess.run(['condor_submit','-name',SCHEDD,'-terse',str(sub)],capture_output=True,text=True,timeout=120)
            write_json(sub.with_suffix('.submission.json'),dict(returncode=r.returncode,stdout=r.stdout,stderr=r.stderr,logical_jobs=[j['logical'] for j in pending]))
            if r.returncode:raise RuntimeError('Submission failed; durable intents require reconciliation')
            cluster,count=parse_submission(r.stdout)
            if count!=len(pending):raise ValueError('Scheduler count mismatch; reconcile intents')
            for proc,j in enumerate(pending):j.update(status='SUBMITTED',cluster=cluster,proc=proc)
            save();print('SUBMITTED_COUNTS',cluster,count,flush=True)
        result=dict(updated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),submitted=len(state['jobs']),complete=sum(j['status']=='COMPLETE' for j in state['jobs'].values()),expected=m['max_logical_jobs'],groups={g['config']:dict(expected=g['expected_shards'],submitted=sum(k.startswith(g['config']+':') for k in state['jobs']),complete=sum(k.startswith(g['config']+':') and j['status']=='COMPLETE' for k,j in state['jobs'].items())) for g in m['groups']})
        write_json(root/'status.json',result);print(json.dumps(result),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=['prepare','tick']);p.add_argument('root',type=Path);a=p.parse_args()
    (prepare if a.command=='prepare' else tick)(a.root)
if __name__=='__main__':main()
