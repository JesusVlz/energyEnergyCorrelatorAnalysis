#!/usr/bin/env python3
"""Idempotent complete-inventory training/parallel holdout/final plotting controller."""
import argparse,datetime,fcntl,json,shutil,subprocess,tarfile,uuid
from pathlib import Path
from manageRun3MC import parse_submission
from mergeRun3MC import digest,write_json
from manageRun3PairCounts import local,completed as counts_completed,SCHEDD
from reduceRun3PairExports import extract
REPO=Path(__file__).resolve().parents[1]
EXPECTED={'train':'TRAINING_COMPLETE_CANDIDATE','validate':'HOLDOUT_SHARD_COMPLETE','finalize':'FULL_PAIR_DIAGNOSTICS_COMPLETE_NOT_QUALIFIED'}

def prepare(root,counts):
    root.mkdir();(root/'jobs').mkdir();(root/'logs').mkdir()
    payload=root/'payload';shutil.copytree(counts/'payload',payload)
    shutil.copy2(REPO/'condor/finalizeRun3PairCounts.py',payload/'condor/finalizeRun3PairCounts.py')
    # Rendering labels follow sample-independent candidate wording. Physics reducers remain frozen.
    shutil.copy2(REPO/'validation/run3Pairs/plot_closure.py',payload/'validation/run3Pairs/plot_closure.py')
    (payload/'plotting').mkdir()
    for name in ('plotRun3PairEfficiency.C','JDrawer.h'):shutil.copy2(REPO/'plotting'/name,payload/'plotting'/name)
    with tarfile.open(root/'payload.tar.gz','w:gz') as archive:archive.add(payload,arcname='analysis')
    sha=digest(root/'payload.tar.gz')
    (root/'run.sh').write_text('#!/bin/bash\nset -eo pipefail\nprintf "%s  %s\\n" '+sha+' payload.tar.gz | sha256sum -c -\ntar -xzf payload.tar.gz\nsource /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh\npython3 analysis/condor/finalizeRun3PairCounts.py "$1"\n')
    (root/'run.sh').chmod(0o755)
    write_json(root/'manifest.json',dict(counts_root=str(counts),counts_manifest_sha256=digest(counts/'manifest.json'),payload_sha256=sha,wrapper_sha256=digest(root/'run.sh'),output_root='/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/FullReview_20261116_v1/pair_finalization',plot_root=str(REPO/'figures/OO_pp_MC_fullReview_20261116/pairTables')))
    write_json(root/'state.json',dict(jobs={}))
    print(root,sha,flush=True)

def record(job):
    path=local(job['output_url']+'.json')
    return dict(receipt_url=job['output_url']+'.json',receipt_sha256=digest(path),job_sha256=job['job_sha256'],expected_status=EXPECTED[job['stage']])

def tick(root):
    with (root/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        m=json.loads((root/'manifest.json').read_text());state=json.loads((root/'state.json').read_text());cr=Path(m['counts_root'])
        if digest(cr/'manifest.json')!=m['counts_manifest_sha256'] or digest(root/'payload.tar.gz')!=m['payload_sha256'] or digest(root/'run.sh')!=m['wrapper_sha256']:raise ValueError('Frozen workflow changed')
        cm=json.loads((cr/'manifest.json').read_text());cs=json.loads((cr/'state.json').read_text())
        def save():write_json(root/'state.tmp.json',state);(root/'state.tmp.json').replace(root/'state.json')
        for job in state['jobs'].values():
            rp=local(job['output_url']+'.json')
            if not rp.exists():continue
            r=json.loads(rp.read_text())
            if r['job_sha256']!=job['job_sha256'] or r['status']!=EXPECTED[job['stage']]:raise ValueError('Finalization receipt mismatch')
            artifact=local(r['artifact']['url']);st=artifact.stat();signature=[digest(rp),st.st_size,st.st_mtime_ns]
            if st.st_size!=r['artifact']['bytes']:raise ValueError('Artifact size changed')
            if job.get('verified_signature')!=signature:
                if digest(artifact)!=r['artifact']['sha256']:raise ValueError('Artifact digest changed')
                job['verified_signature']=signature
            job['status']='COMPLETE';job['receipt']=str(rp)
            if job['stage'] in ('train','finalize') and not job.get('published'):
                target=Path(m['plot_root'])/job['config']/job['stage'];target.mkdir(parents=True,exist_ok=True)
                staging=target/('incoming_'+job['attempt'])
                with tarfile.open(artifact) as a:names=[mem.name for mem in a if mem.isfile()]
                extract(artifact,staging,names)
                for p in (staging/'products').iterdir():shutil.move(str(p),str(target/p.name))
                shutil.rmtree(staging);shutil.copy2(rp,target/'stage_receipt.json');job['published']=True
        save();pending=[]
        def new(logical,stage,g,extra):
            attempt=uuid.uuid4().hex;job=dict(stage=stage,config=g['config'],system=g['system'],working_point=g['working_point'],output_url='root://eoscms.cern.ch/'+m['output_root']+'/'+g['config']+'/'+stage+'/'+attempt+'/result',**extra)
            p=root/'jobs'/(attempt+'.json');write_json(p,job)
            row=dict(job,job_file=str(p),job_sha256=digest(p),attempt=attempt,status='INTENT',logical=logical)
            state['jobs'][logical]=row;pending.append(row)
        for g in cm['groups']:
            cid=g['config'];keys=[cid+':'+str(i) for i in range(g['expected_shards'])]
            countjobs=[cs['jobs'][k] for k in keys if k in cs['jobs'] and cs['jobs'][k]['status']=='COMPLETE']
            tk=cid+':train';fj=state['jobs'].get(tk)
            if fj is None and len(countjobs)==len(keys):
                sources=[]
                for j in countjobs:
                    if counts_completed(j) is None:raise ValueError('Lost completed counts')
                    sources.append(dict(receipt_url=j['output_url']+'.json',receipt_sha256=digest(local(j['output_url']+'.json')),job_sha256=j['job_sha256'],expected_status='COUNTS_COMPLETE_NOT_NORMALIZED'))
                new(tk,'train',g,dict(counts=sources,expected_inputs=g['expected_inputs']));continue
            if fj is None or fj['status']!='COMPLETE':continue
            train=record(fj);vkeys=[]
            for i,j in enumerate(countjobs):
                vk=cid+':validate:'+str(i);vkeys.append(vk)
                if vk not in state['jobs']:
                    source=dict(receipt_url=j['output_url']+'.json',receipt_sha256=digest(local(j['output_url']+'.json')),job_sha256=j['job_sha256'],expected_status='COUNTS_COMPLETE_NOT_NORMALIZED')
                    new(vk,'validate',g,dict(training=train,counts=source))
            fk=cid+':finalize'
            if fk not in state['jobs'] and len(vkeys)==len(keys) and all(state['jobs'][k]['status']=='COMPLETE' for k in vkeys):new(fk,'finalize',g,dict(training=train,validation=[record(state['jobs'][k]) for k in vkeys]))
        save()
        for stage in ('train','validate','finalize'):
            selected=[j for j in pending if j['stage']==stage]
            if not selected:continue
            token=uuid.uuid4().hex;items=root/('queue_'+token+'.items');items.write_text(''.join(j['job_file']+' '+j['attempt']+'\n' for j in selected));sub=root/('queue_'+token+'.sub')
            memory=16000 if stage!='validate' else 8000;disk=120000 if stage=='train' else (80000 if stage=='finalize' else 24000)
            sub.write_text(f'''universe = vanilla
initialdir = {root}
executable = {root}/run.sh
arguments = $(attempt).json
log = {root}/logs/{stage}.$(ClusterId).log
output = {root}/logs/{stage}.$(ClusterId).$(ProcId).out
error = {root}/logs/{stage}.$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {root}/payload.tar.gz,$(jobfile)
transfer_output_files = ""
request_cpus = 1
request_memory = {memory}MB
request_disk = {disk}MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "tomorrow"
+JobBatchName = "FullReview_pair_{stage}"
+EECFinalPairCampaign = "{m['payload_sha256'][:16]}"
+EECFinalPairAttempt = "$(attempt)"
max_retries = 0
priority = 20
queue jobfile,attempt from {items}
''')
            subprocess.run(['condor_submit','-name',SCHEDD,'-dry-run',str(sub.with_suffix('.ads')),str(sub)],check=True,capture_output=True,text=True,timeout=90)
            r=subprocess.run(['condor_submit','-name',SCHEDD,'-terse',str(sub)],capture_output=True,text=True,timeout=120);write_json(sub.with_suffix('.submission.json'),dict(returncode=r.returncode,stdout=r.stdout,stderr=r.stderr))
            if r.returncode:raise RuntimeError('Submission failed; reconcile retained intents')
            cluster,count=parse_submission(r.stdout)
            if count!=len(selected):raise ValueError('Accepted count mismatch')
            for proc,j in enumerate(selected):j.update(status='SUBMITTED',cluster=cluster,proc=proc)
            save();print('SUBMITTED_PAIR_STAGE',stage,cluster,count,flush=True)
        status=dict(updated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),jobs=len(state['jobs']),stages={stage:dict(submitted=sum(j['stage']==stage for j in state['jobs'].values()),complete=sum(j['stage']==stage and j['status']=='COMPLETE' for j in state['jobs'].values())) for stage in EXPECTED})
        write_json(root/'status.json',status);print(json.dumps(status),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=['prepare','tick']);p.add_argument('root',type=Path);p.add_argument('--counts-root',type=Path);a=p.parse_args()
    if a.command=='prepare':
        if not a.counts_root:p.error('--counts-root is required')
        prepare(a.root,a.counts_root)
    else:tick(a.root)
if __name__=='__main__':main()
