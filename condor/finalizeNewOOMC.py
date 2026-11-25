#!/usr/bin/env python3
"""Install validated frozen OO controls; submission remains an explicit command."""
import argparse
import datetime as dt
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import tarfile
from run3_mc_worker import sha256

REPO=Path(__file__).resolve().parents[1]

SUBMIT_DRIVER='''#!/usr/bin/env python3
"""Submit this frozen DAG once, preserving intent before contacting the scheduler."""
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys

base=Path(__file__).resolve().parent
checks=json.loads((base/'control_sha256.json').read_text())
for relative,expected in checks.items():
    h=hashlib.sha256()
    with (base/relative).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    if h.hexdigest()!=expected:raise SystemExit('Frozen control changed: '+relative)
manifest=json.loads((base/'manifest.json').read_text())
constraint='EECNewOOMC == "'+manifest['tag']+'"'
prior=subprocess.run(['condor_q','-constraint',constraint,'-json'],capture_output=True,text=True,check=True)
if json.loads(prior.stdout.strip() or '[]'):raise SystemExit('Campaign already exists in the scheduler; inspect status.sh')
intent=base/'submission_intent.json'
try:
    with intent.open('x') as stream:
        json.dump({'campaign':manifest['tag'],'created_utc':dt.datetime.now(dt.timezone.utc).isoformat(),
                   'command':['condor_submit','-terse','campaign.dag.condor.sub']},stream,indent=2)
        stream.write('\\n')
        stream.flush()
        os.fsync(stream.fileno())
except FileExistsError:
    raise SystemExit('Submission intent already exists. Inspect queue/history and receipt; do not blindly resubmit.')
result=subprocess.run(['condor_submit','-terse','campaign.dag.condor.sub'],cwd=base,text=True,capture_output=True)
(base/'submission.stdout').write_text(result.stdout)
(base/'submission.stderr').write_text(result.stderr)
match=re.fullmatch(r'\\s*(\\d+)\\.0(?:\\s*-\\s*\\1\\.0)?\\s*',result.stdout)
receipt={'campaign':manifest['tag'],'returncode':result.returncode,'stdout':result.stdout,'stderr':result.stderr,
         'submitted_utc':dt.datetime.now(dt.timezone.utc).isoformat(),
         'dag_cluster':int(match.group(1)) if match and result.returncode==0 else None}
(base/'submission_receipt.json').write_text(json.dumps(receipt,indent=2)+'\\n')
print(json.dumps(receipt,indent=2))
if result.returncode or receipt['dag_cluster'] is None:
    raise SystemExit('Submission acknowledgement uncertain; inspect condor_q/condor_history by EECNewOOMC before any retry.')
'''


def executable(path,text):
    path.write_text(text);path.chmod(0o755)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',type=Path)
    args=parser.parse_args()
    stage=args.stage.absolute();runtime=stage/'analysis'
    manifest=json.loads((stage/'manifest.json').read_text())
    if json.loads((runtime/'campaign.json').read_text())!=manifest:raise ValueError('Runtime and external manifests differ')
    for relative,digest in manifest['runtime_sha256'].items():
        if sha256(runtime/relative)!=digest:raise ValueError('Runtime changed: '+relative)
    smoke=[]
    # This is a small, explicitly created local validation directory.
    for case in sorted((stage/'smoke').iterdir()):
        report=case/'job/local_validation.json'
        if report.is_file():
            row=json.loads(report.read_text())
            if row['status']!='PASS' or row['smoke_events']<=0 or row.get('runtime_manifest_sha256')!=sha256(runtime/'campaign.json'):raise ValueError('Failed smoke report')
            smoke.append(row)
    required={'OO_MC_integrated_jetResponse','OO_MC_split_truthGuard5','OO_MC_split_trackPairResolution',
              'OO_Nominal_RecoReco','OO_Loose_RecoReco','OO_Tight_RecoReco','OO_MC_split_GenGen_NH',
              'OO_MC_split_allCones','OO_MC_integrated_GenGen_allCones','OO_MC_integrated_GenReco'}
    if not required<={r['card_id'] for r in smoke}:raise ValueError('Worker smoke coverage incomplete: '+repr(required-{r['card_id'] for r in smoke}))
    target=Path(manifest['production_root'])
    if any(target.iterdir()):raise ValueError('Control target must still be empty')
    output=Path(manifest['output_root'])
    if output.exists():raise ValueError('Output namespace already exists')
    archive=stage/'analysis_payload.tar.gz'
    with tarfile.open(archive,'w:gz',compresslevel=6) as handle:handle.add(runtime,arcname='analysis')
    digest=sha256(archive)
    for directory in ('submits','logs','validation'): (target/directory).mkdir()
    shutil.copy2(archive,target/archive.name)
    shutil.copy2(stage/'manifest.json',target/'manifest.json')
    shutil.copy2(stage/'build.log',target/'validation/build.log')
    for filename in ('README.md','catalog.json','validation.json'):
        shutil.copy2(REPO/'cards/R4/OO'/filename,target/'validation'/('cards_'+filename))
    (target/'validation/smoke_reports.json').write_text(json.dumps(smoke,indent=2)+'\n')
    for case in (stage/'smoke').iterdir():
        if (case/'worker.log').is_file():shutil.copy2(case/'worker.log',target/'validation'/('smoke_'+case.name+'.log'))
        for relative in ('raw.log','A.log','B.log','export.log','pairs.native/reco.log','pairs.native/gen.log'):
            source=case/'job/artifacts'/relative
            if source.is_file():shutil.copy2(source,target/'validation'/('smoke_'+case.name+'_'+relative.replace('/','_')))
    if (stage/'smoke/results.json').exists():shutil.copy2(stage/'smoke/results.json',target/'validation/smoke_timings.json')
    (target/'archive.sha256').write_text(digest+'  analysis_payload.tar.gz\n')
    wrapper='\n'.join(['#!/bin/bash','set -eo pipefail','export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1',
        'oomc_start="$PWD"',f'echo "{digest}  analysis_payload.tar.gz" | sha256sum --check --status',
        'tar -xzf analysis_payload.tar.gz','source /cvmfs/cms.cern.ch/cmsset_default.sh',
        'export SCRAM_ARCH='+shlex.quote(manifest['scram_arch']),
        'cd '+shlex.quote(manifest['cmssw_base']),
        'oomc_runtime=$(scram runtime -sh)','eval "$oomc_runtime"','cd "$oomc_start/analysis"',
        'exec python3 condor/new_oomc_worker.py "$@"',''])
    executable(target/'run_job.sh',wrapper)
    configs=[c for c in manifest['configurations'] if c['submit_enabled']]
    for config in configs:
        cid=config['id']
        # 72 hours allows expensive uncapped pair/mixing analysis; other jobs get 24 hours.
        flavour='testmatch' if config['producer']=='pairs' or config['donors'] else 'tomorrow'
        text=f'''# Exactly one process per DAG node: MaxJobs is therefore the worker cap.
universe = vanilla
initialdir = {target}
executable = {target}/run_job.sh
arguments = {cid} $(input_index) {digest}
log = {target}/logs/workers.log
output = {target}/logs/{cid}.$(input_index).$(ClusterId).out
error = {target}/logs/{cid}.$(input_index).$(ClusterId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {target}/analysis_payload.tar.gz
transfer_output_files = ""
request_cpus = 1
request_memory = {config['memory_mb']}MB
request_disk = {config['disk_mb']}MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "{flavour}"
+JobBatchName = "{manifest['tag']}"
+EECNewOOMC = "{manifest['tag']}"
+EECNewOOMCCard = "{cid}"
+EECNewOOMCInput = $(input_index)
on_exit_remove = True
notification = Never
queue 1
'''
        (target/'submits'/(cid+'.sub')).write_text(text)
    dag=['# All nodes independent; single-process nodes; no implicit retries.',
         'NODE_STATUS_FILE campaign.nodes.status 30 ALWAYS-UPDATE',
         'DOT campaign.dot DONT-UPDATE']
    for index in range(len(manifest['inputs'])):
        for ordinal,config in enumerate(configs):
            name='F%05d_C%02d'%(index,ordinal)
            dag.extend(['JOB '+name+' submits/'+config['id']+'.sub',
                        'VARS '+name+' input_index="'+str(index)+'"'])
    (target/'campaign.dag').write_text('\n'.join(dag)+'\n')
    (target/'dagman.config').write_text('DAGMAN_MAX_SUBMITS_PER_INTERVAL = 100\nDAGMAN_USER_LOG_SCAN_INTERVAL = 5\nDAGMAN_SUBMIT_DELAY = 0\n')
    command=['condor_submit_dag','-no_submit','-maxjobs',str(manifest['max_active_jobs']),'-maxidle',str(manifest['max_active_jobs']),
             '-config','dagman.config','-batch-name',manifest['tag'],'-notification','Never',
             '-append','+EECNewOOMC = "'+manifest['tag']+'"','campaign.dag']
    result=subprocess.run(command,cwd=target,capture_output=True,text=True)
    (target/'validation/dag_prepare.log').write_text(result.stdout+result.stderr)
    result.check_returncode()
    # Validate each worker submit description without contacting the scheduler.
    for config in configs:
        result=subprocess.run(['condor_submit','-dry-run',str(stage/('dryrun_'+config['id']+'.ads')),
                               str(target/'submits'/(config['id']+'.sub')),'input_index=0'],capture_output=True,text=True)
        (target/'validation'/(config['id']+'.submit_check.log')).write_text(result.stdout+result.stderr)
        result.check_returncode()
    result=subprocess.run(['condor_submit','-dry-run',str(stage/'dryrun_dag.ads'),'campaign.dag.condor.sub'],cwd=target,capture_output=True,text=True)
    (target/'validation/dag_submit_check.log').write_text(result.stdout+result.stderr)
    result.check_returncode()
    parse_dir=stage/'dag_parser_check';parse_dir.mkdir()
    # Parse all nodes without placing jobs or writing state in the live control directory.
    (parse_dir/'campaign.dag').write_text((target/'campaign.dag').read_text().replace(' submits/',' '+str(target/'submits')+'/'))
    result=subprocess.run(['condor_dagman','-p','0','-f','-l','.', '-Dag','campaign.dag',
                           '-Lockfile','parser.lock','-DryRun','-DumpRescue','-AutoRescue','0'],
                          cwd=parse_dir,capture_output=True,text=True,env={**os.environ,'_CONDOR_DAGMAN_USE_STRICT':'0'})
    logs=result.stdout+result.stderr
    for name in ('campaign.dag.dagman.out','default.dagman.out'):
        if (parse_dir/name).exists():logs+=(parse_dir/name).read_text()
    (target/'validation/dag_parser_check.log').write_text(logs)
    result.check_returncode()
    if 'Dag contains '+str(manifest['jobs'])+' total nodes' not in logs:raise ValueError('DAG parser node count differs')
    executable(target/'submit.py',SUBMIT_DRIVER)
    executable(target/'submit.sh','#!/bin/bash\nset -euo pipefail\nexec python3 '+shlex.quote(str(target/'submit.py'))+'\n')
    executable(target/'status.sh','#!/bin/bash\nset -euo pipefail\ncondor_q -constraint '+shlex.quote('EECNewOOMC == "'+manifest['tag']+'"')+' -nobatch\n')
    readme=f'''# New OO MC production: {manifest['tag']}

Prepared from {manifest['source_list']} and cards/R4/OO.
{len(manifest['inputs'])} signal files, {manifest['source_entries']:,} source events.
{manifest['jobs']:,} independent, single-process jobs; DAGMan MaxJobs and MaxIdle are both {manifest['max_active_jobs']}.
100 is a maximum, subject to available batch slots. The DAG manager is one additional scheduler process.

Submit once: ./submit.sh
Queue status: ./status.sh
Per-node progress: campaign.nodes.status and campaign.dag.dagman.out
Submission acknowledgement: submission_receipt.json
Output root: {manifest['output_root']}

26 cards are covered by 23 configurations. The three RecoGen pair cards are produced together with their corresponding RecoReco cards.
Eight unresolved templates are excluded; see manifest.json blocked_templates.
Strict NH benchmarks retain 10,000 signal events per input and the fixed 100,000-event HIJING prefix.
Ordinary MC mixing stages the declared OO HIJING pilot-A files locally on each worker.
The legacy ordinary reader uses the first-file entry count (30,097 in these checks); strict mixing explicitly reads its 100,000-event chain prefix. This existing behavior is recorded in the smoke logs.
Response and correlation closure jobs preserve independent physical-event A/B folds.

The existing Run-3 unity generator-weight policy is preserved, although stored event weights vary.
These are raw production products; scheduling or worker validation does not establish physics closure or a qualified correction table.
Resources: one CPU, per-card memory/disk in submits/*.sub; 24-hour jobs or 72-hour pair/mixing jobs. Short smoke checks do not establish full-file timing.

Only jobNNNNN.run.json PASS receipts select authoritative attempts. Merge the ROOT URLs named in these receipts; do not glob attempt directories.
A worker validates ROOT coverage, saved cards, finite histograms and branch-specific products before uploading. Uploads use XRootD checksums and POSC; receipts are written last and read back.
Retries reuse an already verified receipt. Failed nodes have no automatic retry; inspect failures and use a reviewed DAG rescue.
submission_intent.json prevents accidental duplicate submission; if acknowledgement was interrupted, inspect queue/history before recovery.
'''
    (target/'README.md').write_text(readme)
    frozen=['manifest.json','analysis_payload.tar.gz','archive.sha256','run_job.sh','campaign.dag','campaign.dag.condor.sub','dagman.config','submit.py']
    frozen.extend('submits/'+c['id']+'.sub' for c in configs)
    (target/'control_sha256.json').write_text(json.dumps({p:sha256(target/p) for p in frozen},indent=2)+'\n')
    output.mkdir(parents=True)
    for name in ('manifest.json','archive.sha256','README.md'):shutil.copy2(target/name,output/name)
    print(json.dumps(dict(status='PREPARED_AND_SUBMIT_DESCRIPTIONS_VALIDATED',target=str(target),output=str(output),jobs=manifest['jobs'],archive_sha256=digest,smoke_cases=len(smoke))),flush=True)

if __name__=='__main__':main()
