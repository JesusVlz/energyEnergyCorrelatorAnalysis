#!/usr/bin/env python3
"""Prepare or install an 817-process replacement for a canceled frozen OO DAG."""
import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path
import shlex
import shutil
import subprocess
import tarfile
from grouped_oomc_worker import sha256

REPO=Path(__file__).resolve().parents[1]
SUBMIT='''#!/usr/bin/env python3
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

base=Path(__file__).resolve().parent
for name,expected in json.loads((base/'control_sha256.json').read_text()).items():
    h=hashlib.sha256()
    with (base/name).open('rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    if h.hexdigest()!=expected:raise SystemExit('Frozen control changed: '+name)
group=json.loads((base/'grouping.json').read_text())
constraint='EECNewOOMC == "'+group['tag']+'" || EECNewOOMC == "'+group['original_campaign']+'"'
result=subprocess.run(['condor_q','-constraint',constraint,'-json'],capture_output=True,text=True,check=True)
if json.loads(result.stdout.strip() or '[]'):raise SystemExit('Original or grouped workers are active; do not duplicate them.')
with (base/'submission_intent.json').open('x') as f:
    json.dump(dict(campaign=group['tag'],jobs=group['job_count'],created_utc=dt.datetime.now(dt.timezone.utc).isoformat()),f,indent=2)
    f.write('\\n');f.flush();os.fsync(f.fileno())
result=subprocess.run(['condor_submit','-terse','jobs.sub'],cwd=base,capture_output=True,text=True)
(base/'submission.stdout').write_text(result.stdout);(base/'submission.stderr').write_text(result.stderr)
m=re.fullmatch(r'\\s*(\\d+)\\.0\\s*-\\s*\\1\\.(\\d+)\\s*',result.stdout)
receipt=dict(campaign=group['tag'],returncode=result.returncode,stdout=result.stdout,stderr=result.stderr,
             submitted_utc=dt.datetime.now(dt.timezone.utc).isoformat(),cluster=int(m[1]) if m else None,
             acknowledged_jobs=int(m[2])+1 if m else None)
(base/'submission_receipt.json').write_text(json.dumps(receipt,indent=2)+'\\n')
print(json.dumps(receipt,indent=2))
if result.returncode or receipt['acknowledged_jobs']!=group['job_count']:
    raise SystemExit('Uncertain submission acknowledgement: inspect queue/history; retain intent and do not blindly retry.')
'''


def executable(path,text):path.write_text(text);path.chmod(0o755)


def prepare(args):
    parent=args.parent.absolute();stage=args.stage.absolute()
    if stage.exists():raise ValueError('Use a new local stage')
    old=json.loads((parent/'manifest.json').read_text())
    if json.loads((parent/'cancellation_receipt.json').read_text())['status']!='CANCELLED':raise ValueError('Original DAG must be canceled')
    checksum=(parent/'archive.sha256').read_text().split()[0]
    if sha256(parent/'analysis_payload.tar.gz')!=checksum:raise ValueError('Original payload changed')
    stage.mkdir(parents=True)
    shutil.copy2(parent/'analysis_payload.tar.gz',stage/'analysis_payload.tar.gz')
    with tarfile.open(stage/'analysis_payload.tar.gz') as archive:
        for member in archive.getmembers():
            if (member.name!='analysis' and not member.name.startswith('analysis/')) or '..' in Path(member.name).parts or not (member.isfile() or member.isdir()):
                raise ValueError('Unexpected original archive member')
        archive.extractall(stage)
    runtime=stage/'analysis'
    if json.loads((runtime/'campaign.json').read_text())!=old:raise ValueError('Original manifest mismatch')
    for name,value in old['runtime_sha256'].items():
        if sha256(runtime/name)!=value:raise ValueError('Original runtime differs: '+name)
    tag=dt.datetime.now(dt.timezone.utc).strftime('grouped_%Y%m%d_%H%M%S')
    target=parent/tag
    output=Path(old['output_root'])/'grouped'/tag
    configurations=[c for c in old['configurations'] if c['submit_enabled']]
    shutil.copy2(REPO/'condor/grouped_oomc_worker.py',stage/'grouped_oomc_worker.py')
    group=dict(schema_version=1,tag=tag,created_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
               original_campaign=old['tag'],original_dag=9770241,parent_controls=str(parent),production_root=str(target),
               output_root=old['output_root'],group_output_root=str(output),group_output_url='root://eosuser.cern.ch/'+str(output),
               archive_sha256=checksum,analysis_manifest_sha256=sha256(runtime/'campaign.json'),
               driver_sha256=sha256(stage/'grouped_oomc_worker.py'),job_count=len(old['inputs']),
               cards_covered=len(old['configurations']),configuration_ids=[c['id'] for c in configurations],
               analysis_tasks=len(old['inputs'])*len(configurations),source_entries=old['source_entries'],
               max_active_jobs=len(old['inputs']),application_throttle=False,request_cpus=1,request_memory_mb=12000,
               request_disk_mb=80000,job_flavour='nextweek',max_retries=1,blocked_templates=old['blocked_templates'],
               limitations=old['limitations']+['All cards are sequential inside one job; the grouped walltime is their sum.',
                                              'Seven days is a conservative walltime ceiling, not a measured runtime estimate.',
                                              'CERN scheduling and fair share determine simultaneous execution.'])
    (stage/'grouping.json').write_text(json.dumps(group,indent=2)+'\n')
    executable(stage/'run_job.sh','\n'.join(['#!/bin/bash','set -eo pipefail',
        'export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1',
        'oomc_start="$PWD"',
        'echo '+shlex.quote(checksum+'  analysis_payload.tar.gz')+' | sha256sum --check --status',
        'echo '+shlex.quote(group['driver_sha256']+'  grouped_oomc_worker.py')+' | sha256sum --check --status',
        'echo '+shlex.quote(sha256(stage/'grouping.json')+'  grouping.json')+' | sha256sum --check --status',
        'tar -xzf analysis_payload.tar.gz','source /cvmfs/cms.cern.ch/cmsset_default.sh',
        'export SCRAM_ARCH='+shlex.quote(old['scram_arch']), 'cd '+shlex.quote(old['cmssw_base']),
        'oomc_runtime=$(scram runtime -sh)','eval "$oomc_runtime"','cd "$oomc_start"',
        'exec python3 grouped_oomc_worker.py group "$1"','']))
    (stage/'inputs.tsv').write_text(''.join(str(i)+'\n' for i in range(group['job_count'])))
    (stage/'jobs.sub').write_text(f'''# One input per process; all configured cards execute sequentially.
universe = vanilla
initialdir = {target}
executable = {target}/run_job.sh
arguments = $(input_index)
log = {target}/logs/workers.log
output = {target}/logs/input.$(input_index).$(ClusterId).$(ProcId).out
error = {target}/logs/input.$(input_index).$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {target}/analysis_payload.tar.gz,{target}/grouped_oomc_worker.py,{target}/grouping.json
transfer_output_files = ""
request_cpus = {group['request_cpus']}
request_memory = {group['request_memory_mb']}MB
request_disk = {group['request_disk_mb']}MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "{group['job_flavour']}"
+JobBatchName = "OOMC_{tag}"
+EECNewOOMC = "{tag}"
+EECOriginalOOMC = "{old['tag']}"
+EECNewOOMCInput = $(input_index)
max_retries = {group['max_retries']}
success_exit_code = 0
notification = Never
queue input_index from {target}/inputs.tsv
''')
    executable(stage/'submit.py',SUBMIT)
    executable(stage/'submit.sh','#!/bin/bash\nset -euo pipefail\nexec python3 '+shlex.quote(str(target/'submit.py'))+'\n')
    executable(stage/'status.sh','#!/bin/bash\nset -euo pipefail\nexec condor_q -constraint '+shlex.quote('EECNewOOMC == "'+tag+'"')+' "$@"\n')
    (stage/'README.md').write_text(f'''# Grouped OO MC production: {tag}

{group['job_count']} independent jobs, one signal file per job. Each runs all {len(configurations)} configurations sequentially, covering {group['cards_covered']} runnable cards (paired RecoGen outputs are produced together with RecoReco).
All jobs are submitted together in one vanilla cluster. No 100-job campaign throttle remains; CERN determines actual running slots.
A single condor_q summary row groups the cluster. ./status.sh -nobatch shows individual processes.

Original analysis tasks: {group['analysis_tasks']:,}; source events: {group['source_entries']:,}. Grouping does not remove physics work.
Original canceled DAG: 9770241. Frozen archive: {checksum}.
Controls: {target}
Analysis products: {old['output_root']}
Grouped receipts/logs: {output}

The executable, cards, pair exports, physical-event folds, HIJING inputs, strict benchmark caps and generator-weight policy are the original frozen versions.
Eight unresolved templates remain excluded. See grouping.json blocked_templates and limitations.
Ordinary mixing retains the legacy first-file entry count; strict mixing uses its explicit 100,000-event prefix.

Signal and HIJING files are staged once into a private local cache, validated against frozen metadata, downloaded with XRootD checksum checking, then checked by SHA-256 and kept read-only.
Each card receives its own clean runtime directory. Only the frozen worker's staging adapter changes.
Every card publishes and verifies its own completion receipt before its scratch products are removed. Existing matching receipts are reused only after artifact verification. Group receipts pin those receipts by SHA-256.
Independent cards continue after an isolated card failure; shared-input failures stop the group. An incomplete group exits nonzero.
Condor may retry a failed process once. Previously verified card results are skipped on retry; other failures need investigation before a later targeted resubmission.

Requested resources: one CPU, 12,000 MB RAM, 80,000 MB disk; nextweek (seven-day ceiling). The scheduler may adjust allocations. This ceiling is conservative, not a full-file timing measurement.

Submit once: ./submit.sh
Status: ./status.sh
Individual processes: ./status.sh -nobatch
Acknowledgement: submission_receipt.json
Never merge attempt directories by glob; use the canonical per-card PASS receipts.
''')
    (stage/'validation').mkdir()
    print(json.dumps(dict(status='PREPARED_FOR_GROUP_VALIDATION',stage=str(stage),target=str(target),jobs=group['job_count'],tag=tag)),flush=True)


def install(args):
    stage=args.stage.absolute();group=json.loads((stage/'grouping.json').read_text())
    if sha256(stage/'grouped_oomc_worker.py')!=group['driver_sha256'] or sha256(stage/'analysis_payload.tar.gz')!=group['archive_sha256']:
        raise ValueError('Frozen grouped controls changed')
    if (stage/'inputs.tsv').read_text().splitlines()!=list(map(str,range(group['job_count']))):
        raise ValueError('Input index list does not cover every source exactly once')
    smoke=json.loads((stage/'validation/group_smoke.json').read_text())
    if smoke['status']!='PASS' or smoke['group_manifest_sha256']!=sha256(stage/'grouping.json') or smoke['smoke_events']<=0:
        raise ValueError('Grouped smoke validation missing or stale')
    required={'OO_MC_split_allCones','OO_MC_integrated_jetResponse','OO_MC_split_truthGuard5','OO_Nominal_RecoReco','OO_MC_split_GenGen_NH'}
    if not required<={r['card_id'] for r in smoke['cards'] if r['status']=='PASS'}:raise ValueError('Grouped smoke family coverage missing')
    reuse=json.loads((stage/'validation/reuse_checks.json').read_text())
    if len(reuse)!=2 or any(r['outcome']!='REUSED' or r['status']!='PASS' for r in reuse):raise ValueError('Existing-result reuse not validated')
    target=Path(group['production_root'])
    target.mkdir();(target/'logs').mkdir();(target/'validation').mkdir()
    names=['analysis_payload.tar.gz','grouped_oomc_worker.py','grouping.json','run_job.sh','inputs.tsv','jobs.sub','submit.py','submit.sh','status.sh','README.md']
    for name in names:shutil.copy2(stage/name,target/name)
    for path in (stage/'validation').iterdir():
        if path.is_file():shutil.copy2(path,target/'validation'/path.name)
    result=subprocess.run(['condor_submit','-dry-run',str(stage/'dryrun.ads'),'jobs.sub'],cwd=target,capture_output=True,text=True)
    (target/'validation/submit_check.log').write_text(result.stdout+result.stderr);result.check_returncode()
    import re
    ad=(stage/'dryrun.ads').read_text()
    procs=[int(x) for x in re.findall(r'^ProcId\s*=\s*(\d+)\s*$',ad,re.M)]
    if procs!=list(range(group['job_count'])):raise ValueError('Dry-run did not produce every input exactly once')
    if not re.search(r'^OnExitRemove\s*=.*NumJobCompletions',ad,re.M):raise ValueError('Expected bounded retry policy absent from dry-run')
    (target/'validation/submission_validation.json').write_text(json.dumps(dict(status='PASS',jobs=len(procs),max_retries=1,application_throttle=False),indent=2)+'\n')
    (target/'control_sha256.json').write_text(json.dumps({name:sha256(target/name) for name in names},indent=2)+'\n')
    output=Path(group['group_output_root']);output.mkdir(parents=True)
    for name in ('grouping.json','README.md'):shutil.copy2(target/name,output/name)
    print(json.dumps(dict(status='INSTALLED_AND_VALIDATED',target=str(target),jobs=len(procs))),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--parent',type=Path,default=Path('/afs/cern.ch/user/j/jvelazqu/condor/production/OOMC/new_mc'))
    parser.add_argument('--stage',type=Path,required=True);parser.add_argument('--install',action='store_true')
    args=parser.parse_args()
    install(args) if args.install else prepare(args)

if __name__=='__main__':main()
