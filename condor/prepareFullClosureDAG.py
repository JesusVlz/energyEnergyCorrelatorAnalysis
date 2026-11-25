#!/usr/bin/env python3
"""Finite singleton DAG using frozen native workers and complete-only closure jobs."""
import argparse
import datetime as dt
import fcntl
import hashlib
import json
import os
import tempfile
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import uuid

from manageRun3MC import verify, v6_receipt, v6_scheduler
from mergeRun3MC import require, digest, write_json

REPO=Path(__file__).resolve().parents[1]


def singleton(description, shard, attempt, output, logical):
    result=subprocess.run(['condor_submit','-dry-run',str(output),'-append','shard = '+str(shard),
        '-append','attempt = '+attempt,str(description)],capture_output=True,text=True)
    require(result.returncode==0,result.stdout+result.stderr)
    text=output.read_text()
    require(len(re.findall(r'^ProcId\s*=\s*0\s*$',text,re.M))==1 and not re.search(r'^ProcId\s*=\s*[1-9]',text,re.M),
            'DAG node must create exactly one process')
    require(logical in text and attempt in text,'Wrong frozen DAG identity')


def prepare(root, name, max_jobs):
    m=verify(root)
    require(m['profile']=='preapproval-v6' and all(c['family']=='U0' and c['submit_enabled'] for c in m['configurations']),
            'Use a dedicated enabled U0 campaign')
    require(1<=max_jobs<=m['max_active_jobs']<=12,'Invalid worker limit')
    require(re.fullmatch('[A-Za-z0-9_]+',name),'Unsafe DAG name')
    target=root/name;target.mkdir(exist_ok=False);(target/'logs').mkdir()
    workflow=target/'workflow';workflow.mkdir()
    (workflow/'condor').mkdir();shutil.copy2(REPO/'condor/fullClosureWorker.py',workflow/'condor/fullClosureWorker.py')
    shutil.copy2(root/'manifest.json',workflow/'full_manifest.json')
    templates=REPO/'validation/preapproval/evidence_v6_20261115/runtime/RooUnfold305_templates'
    shutil.copytree(templates,workflow/'runtime/RooUnfold305_templates')
    write_json(workflow/'workflow_files.json',{str(f.relative_to(workflow)):digest(f) for f in sorted(workflow.rglob('*')) if f.is_file()})
    archive=target/'workflow.tar.gz'
    with tarfile.open(archive,'w:gz') as bundle:
        for path in sorted(workflow.iterdir()):bundle.add(path,arcname=path.name)
    whash=digest(archive);token=uuid.uuid4().hex
    wrapper='''#!/bin/bash
set -eo pipefail
[[ $# == 3 && "$1" =~ ^[A-Za-z0-9_]+$ && "$2" =~ ^[a-f0-9]{64}$ && "$3" =~ ^[a-f0-9]{64}$ ]]
eec_card=$1
case "$PWD" in /afs/*|/eos/*) exit 64 ;; esac
printf '%s  analysis_payload.tar.gz\\n' "$2" | sha256sum -c -
printf '%s  workflow.tar.gz\\n' "$3" | sha256sum -c -
tar -xzf analysis_payload.tar.gz
tar -xzf workflow.tar.gz -C analysis
cd analysis
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh
export ROOT_INCLUDE_PATH="$PWD/runtime/RooUnfold305_templates:$ROOT_INCLUDE_PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 XRD_REQUESTTIMEOUT=120 XRD_CONNECTIONWINDOW=60
set -u
python3 - <<'VERIFY'
import hashlib,json,pathlib
for name,expected in json.loads(pathlib.Path('workflow_files.json').read_text()).items():
 assert hashlib.sha256(pathlib.Path(name).read_bytes()).hexdigest()==expected,name
VERIFY
exec python3 condor/fullClosureWorker.py --config "$eec_card"
'''
    (target/'run_downstream.sh').write_text(wrapper);(target/'run_downstream.sh').chmod(0o755)
    # The access point has AFS but no EOS FUSE mount. Native workers validate
    # ROOT products and publish their canonical receipt last using XRootD.
    # The mandatory downstream worker independently verifies every receipt,
    # artifact checksum, coverage and physical-event ledger before merging.
    # Never call the lxplus-only v6_receipt filesystem check in a POST script.
    lines=['NODE_STATUS_FILE '+str(target/'node_status.txt')+' 60 ALWAYS-UPDATE']
    jobs=[]
    for number,c in enumerate(m['configurations']):
        native=target/(c['id']+'.sub')
        original=(root/c['sample']/c['id']/'production.sub').read_text()
        require(original.count('queue 1')==1,'Not a singleton production description')
        native.write_text(original.replace('queue 1','+EECRun3Attempt = "$(attempt)"\n+EECFullClosureDAG = "'+token+'"\nqueue 1'))
        parents=[]
        for shard in range(c['job_count']):
            node='C%d_S%05d'%(number,shard);attempt=uuid.uuid4().hex
            logical=c['id']+':production:'+str(shard)
            jobs.append(dict(node=node,logical=logical,card_id=c['id'],phase='production',shard=shard,attempt=attempt))
            parents.append(node)
            lines += ['JOB '+node+' '+str(native),'PRIORITY '+node+' '+str(-shard),
                'VARS '+node+' shard="'+str(shard)+'" attempt="'+attempt+'"']
        for shard in {0,c['job_count']-1}:
            row=jobs[-c['job_count']+shard]
            singleton(native,shard,row['attempt'],target/('dryrun_%d_%d.ads'%(number,shard)),row['logical'])
        node='C%d_CLOSURE'%number
        desc=target/(c['id']+'_closure.sub')
        desc.write_text(f'''universe = vanilla
initialdir = {target}
executable = {target}/run_downstream.sh
arguments = {c['id']} {m['archive_sha256']} {whash}
log = {target}/logs/closure.$(ClusterId).log
output = {target}/logs/closure.$(ClusterId).$(ProcId).out
error = {target}/logs/closure.$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {root}/analysis_payload.tar.gz,{archive}
transfer_output_files = ""
request_cpus = 1
request_memory = 10000MB
request_disk = 30000MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "tomorrow"
+JobBatchName = "{m['tag']}_closure"
+EECRun3Campaign = "{m['archive_sha256'][:16]}"
+EECV6LogicalJob = "{c['id']}:full_closure:0"
+EECV6Phase = "full_closure"
+EECFullClosureDAG = "{token}"
max_retries = 0
queue 1
''')
        subprocess.run(['condor_submit','-dry-run',str(target/('dryrun_closure_%d.ads'%number)),str(desc)],check=True,capture_output=True)
        lines += ['JOB '+node+' '+str(desc),'PRIORITY '+node+' 1','PARENT '+' '.join(parents)+' CHILD '+node]
    (target/'full_closure.dag').write_text('\n'.join(lines)+'\n')
    # Parse the complete graph with the installed DAGMan without executing it.
    # The only relaxed strict-mode warning concerns local /tmp log placement.
    with tempfile.TemporaryDirectory(prefix='eec-dag-parse-') as temporary:
        scratch=Path(temporary)
        graph=(target/'full_closure.dag').read_text().replace(str(target/'node_status.txt'),str(scratch/'node_status.txt'))
        (scratch/'full_closure.dag').write_text(graph)
        env=dict(os.environ,_CONDOR_DAGMAN_LOG=str(scratch/'parser.log'),_CONDOR_DAGMAN_USE_STRICT='0')
        parsed=subprocess.run(['condor_dagman','-p','0','-f','-l',str(scratch),'-Dag',str(scratch/'full_closure.dag'),
            '-DumpRescue','-Lockfile',str(scratch/'parse.lock')],cwd=scratch,env=env,capture_output=True,text=True,timeout=60)
        if (scratch/'parser.log').exists():shutil.copy2(scratch/'parser.log',target/'parser_validation.log')
        require(parsed.returncode==0,'Complete DAG parser validation failed: '+parsed.stdout+parsed.stderr)
    shutil.copy2(Path(__file__),target/'prepareFullClosureDAG.py')
    for name in ('manageRun3MC.py','mergeRun3MC.py'):shutil.copy2(REPO/'condor'/name,target/name)
    index=dict(status='PREPARED_NOT_SUBMITTED',dag_id=token,production_root=str(root),manifest_sha256=digest(root/'manifest.json'),
        archive_sha256=m['archive_sha256'],workflow_sha256=whash,production_nodes=len(jobs),closure_nodes=len(m['configurations']),
        max_jobs=max_jobs,reserved_external_workers=12-max_jobs,jobs=jobs,
        file_sha256={str(p.relative_to(target)):digest(p) for p in target.rglob('*') if p.is_file() and 'workflow' not in p.parts})
    write_json(target/'dag_index.json',index)
    return target


def submit(root, target):
    # Share the native controller lock. A durable intent precedes every scheduler call.
    with (root/'.v6_controller.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        m=verify(root);index=json.loads((target/'dag_index.json').read_text())
        require(index['status']=='PREPARED_NOT_SUBMITTED','Already submitted or unresolved DAG; inspect its existing identity')
        require(digest(root/'manifest.json')==index['manifest_sha256'],'Campaign manifest changed')
        require(digest(target/'workflow.tar.gz')==index['workflow_sha256'],'Workflow payload changed')
        for name,checksum in index['file_sha256'].items():require(digest(target/name)==checksum,'DAG control changed: '+name)
        for c in m['configurations']:require(v6_receipt(root,m,c,'pilot',0) is not None,'Pilot not validated: '+c['id'])
        queue=v6_scheduler('condor_q','EECRun3Campaign =!= undefined && JobUniverse == 5')
        require(len(queue)<=index['reserved_external_workers'],'Global worker reserve exceeded')
        require(not any(x.get('EECRun3Campaign')==m['archive_sha256'][:16] for x in queue),'New campaign already has active workers')
        statepath=root/'v6_submissions.json';state=json.loads(statepath.read_text())
        require(state['archive_sha256']==m['archive_sha256'],'Controller archive differs')
        require(not any(job['logical'] in state['jobs'] for job in index['jobs']),'Existing production ownership; do not duplicate')
        for job in index['jobs']:
            state['jobs'][job['logical']]=dict(job,status='DAG_PENDING',dag_id=index['dag_id'],utc=dt.datetime.now(dt.timezone.utc).isoformat())
        state['full_closure_dag']=dict(dag_id=index['dag_id'],path=str(target),status='INTENT')
        write_json(statepath,state)
        index['status']='SUBMISSION_INTENT';write_json(target/'dag_index.json',index)
        cmd=['condor_submit_dag','-AutoRescue','0','-MaxJobs',str(index['max_jobs']),'-MaxIdle',str(index['max_jobs']),
             '-MaxPost','1','-MaxPre','1','-Batch-Name',m['tag']+'_full_closure',
             '-Append','+EECFullClosureDAG = "'+index['dag_id']+'"',str(target/'full_closure.dag')]
        result=subprocess.run(cmd,cwd=target,capture_output=True,text=True)
        index.update(submit_command=cmd,submit_returncode=result.returncode,submit_stdout=result.stdout,submit_stderr=result.stderr,
                     status='SUBMITTED' if result.returncode==0 else 'SUBMISSION_UNRESOLVED')
        match=re.search(r'submitted to cluster (\d+)',result.stdout)
        if match:index['dag_cluster']=int(match.group(1))
        write_json(target/'dag_index.json',index)
        state['full_closure_dag'].update(status=index['status'],dag_cluster=index.get('dag_cluster'));write_json(statepath,state)
        print(result.stdout+result.stderr,flush=True)
        require(result.returncode==0,'DAG submit unresolved; inspect EECFullClosureDAG identity before retry')
        print(json.dumps({k:index[k] for k in ('status','dag_id','production_nodes','closure_nodes','max_jobs','dag_cluster')}))


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--production-root',type=Path,required=True)
    p.add_argument('--name',default='full_dag');p.add_argument('--max-jobs',type=int,default=8)
    p.add_argument('--submit-prepared',action='store_true');a=p.parse_args()
    if a.submit_prepared:submit(a.production_root,a.production_root/a.name)
    else:
        target=prepare(a.production_root,a.name,a.max_jobs)
        print(json.dumps(dict(status='PREPARED_NOT_SUBMITTED',path=str(target))))


if __name__=='__main__':main()
