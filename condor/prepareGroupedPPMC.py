#!/usr/bin/env python3
"""Freeze, validate and install a pp MC one-input/all-cards campaign. Submit explicitly."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import datetime as dt
import json
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tarfile

from prepareNewOOMC import initialize_root, inventory, lines
from prepareOOMC import ARCH, CMSSW, build_snapshot, sha256, veto_map_payload_files
from prepareRun3MC import eos_url

REPO=Path(__file__).resolve().parents[1]
CARDS=REPO/'cards/R4/pp'
SIGNAL=Path('/eos/user/j/jvelazqu/Foresting/ppMC/ppMC_QCD_pThat15to1200_PPrefProd_prod_v1.txt')
PARENT=Path('/afs/cern.ch/user/j/jvelazqu/condor/production/ppMC/new_mc')
OUTPUT=Path('/eos/user/j/jvelazqu/HIN/eec-outputs/ppMC')
SUBMIT='''#!/usr/bin/env python3
import datetime as dt
import hashlib,json,os,re,subprocess
from pathlib import Path
base=Path(__file__).resolve().parent
for name,wanted in json.loads((base/'control_sha256.json').read_text()).items():
    h=hashlib.sha256()
    with (base/name).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    if h.hexdigest()!=wanted:raise SystemExit('Frozen control changed: '+name)
g=json.loads((base/'grouping.json').read_text())
constraint=('EECNewPPMC == "'+g['tag']+'" || (EECNewPPMCSourceHash == "'+g['source_list_sha256']+'" && EECNewPPMCCatalogHash == "'+g['source_catalog_sha256']+'")')
query=subprocess.run(['condor_q','-constraint',constraint,'-json'],capture_output=True,text=True,check=True)
if json.loads(query.stdout.strip() or '[]'):raise SystemExit('Matching pp campaign is already active; do not duplicate it.')
with (base/'submission_intent.json').open('x') as f:
    json.dump(dict(campaign=g['tag'],jobs=g['job_count'],created_utc=dt.datetime.now(dt.timezone.utc).isoformat()),f,indent=2)
    f.write('\\n');f.flush();os.fsync(f.fileno())
r=subprocess.run(['condor_submit','-terse','jobs.sub'],cwd=base,capture_output=True,text=True)
(base/'submission.stdout').write_text(r.stdout);(base/'submission.stderr').write_text(r.stderr)
m=re.fullmatch(r'\\s*(\\d+)\\.0\\s*-\\s*\\1\\.(\\d+)\\s*',r.stdout)
receipt=dict(campaign=g['tag'],returncode=r.returncode,stdout=r.stdout,stderr=r.stderr,
 submitted_utc=dt.datetime.now(dt.timezone.utc).isoformat(),cluster=int(m[1]) if m else None,acknowledged_jobs=int(m[2])+1 if m else None)
(base/'submission_receipt.json').write_text(json.dumps(receipt,indent=2)+'\\n')
print(json.dumps(receipt,indent=2))
if r.returncode or receipt['acknowledged_jobs']!=g['job_count']:
    raise SystemExit('Uncertain acknowledgement: inspect matching queue/history before any retry; retain intent.')
'''


def write_json(path,value):path.write_text(json.dumps(value,indent=2)+'\n')
def executable(path,text):path.write_text(text);path.chmod(0o755)


def prepare(stage):
    if stage.exists():raise ValueError('Use a new local staging directory')
    subprocess.run(['python3',str(CARDS/'build_cards.py'),'--check'],cwd=REPO,check=True)
    payload_check=subprocess.run(['python3','cards/install_ppref_pair_tables.py','--check'],cwd=REPO,capture_output=True,text=True,check=True)
    catalog=json.loads((CARDS/'catalog.json').read_text())
    paths=lines(SIGNAL)
    if not paths or len(paths)!=len(set(paths)) or sha256(SIGNAL)!=catalog['signal_list_sha256']:raise ValueError('Signal list differs from card inventory')
    prefix='/eos/cms/store/group/phys_top/gkrintir/HiForest/ppref2024/MC/QCD_pThat-15to1200_TuneCP5_5p36TeV_pythia8/PPrefProd_prod_v1_b'
    if any(not p.startswith(prefix) or not p.endswith('.root') for p in paths):raise ValueError('Unexpected pp signal namespace')
    print('Validating',len(paths),'explicit pp inputs',flush=True)
    with ProcessPoolExecutor(max_workers=4,initializer=initialize_root) as pool:inputs=list(pool.map(inventory,paths))
    if len({i['root_uuid'] for i in inputs})!=len(inputs):raise ValueError('Repeated input UUID')
    old_stats={r['path']:r for r in json.loads(SIGNAL.with_suffix('.validation.json').read_text())}
    for row in inputs:
        if any(row[k]!=old_stats[row['path']][k] for k in ('entries','size_bytes','mtime_ns','root_uuid')):raise ValueError('Source inventory changed: '+row['path'])
    stage.mkdir(parents=True);(stage/'validation').mkdir()
    (stage/'validation/payload_check.json').write_text(payload_check.stdout)
    tag=dt.datetime.now(dt.timezone.utc).strftime('ppmc_grouped_%Y%m%d_%H%M%S')
    target=PARENT/tag;output=OUTPUT/tag
    if target.exists() or output.exists():raise ValueError('Campaign destination exists')
    configurations=[];blocked=[]
    for record in catalog['cards']:
        source=CARDS/record['path']
        if sha256(source)!=record['sha256']:raise ValueError('Card checksum changed')
        if record['required_tokens']:
            blocked.append(dict(card=record['path'],reason='qualified pair payload required',tokens=record['required_tokens']));continue
        s={k:v.split() for k,v in record['settings'].items()}
        if s['DataType']!=['12'] or s['BackgroundMethods'] not in (['0'],['3']) or 'MixingFileList' in s:raise ValueError('Not a no-mixing pp MC card')
        producer=record['producer']
        if producer=='pair_export':producer='pairs' if s['McCorrelationType']==['0'] else 'paired_alias'
        elif producer=='physical_event_folds':producer='folded'
        if producer not in ('native','pairs','paired_alias','folded'):raise ValueError('Unknown producer')
        cid=source.stem
        c=dict(id=cid,source_card=str(source),card='cards/pp/'+record['path'],card_sha256=record['sha256'],settings=s,
            role=record['role'],producer=producer,submit_enabled=producer!='paired_alias',system='pp',profile='preapproval-v6',
            donors=[],mixing_list=None,output_url=eos_url(output/cid))
        if producer=='pairs':c['paired_card']=cid.replace('_RecoReco','_RecoGen')
        if producer=='paired_alias':c['produced_by']=cid.replace('_RecoGen','_RecoReco')
        configurations.append(c)
    if len({c['id'] for c in configurations})!=len(configurations):raise ValueError('Duplicate card ID')
    for record in catalog['unfolding_templates']:
        blocked.append(dict(card=record['path'],reason='projected response/fold products and split evidence required',tokens=record['required_tokens']))
    enabled=[c for c in configurations if c['submit_enabled']]
    if (len(configurations),len(enabled),len(blocked))!=(35,32,11):raise ValueError('Unexpected pp card coverage')
    manifest=dict(schema_version=1,tag=tag,system='pp',profile='preapproval-v6',created_at=dt.datetime.now(dt.timezone.utc).isoformat(),
        production_root=str(target),output_root=str(output),source_list=str(SIGNAL),source_list_sha256=sha256(SIGNAL),
        source_catalog_sha256=sha256(CARDS/'catalog.json'),sample_namespace=catalog['sample_namespace'],inputs=inputs,
        configurations=configurations,blocked_templates=blocked,jobs=len(inputs),analysis_tasks=len(inputs)*len(enabled),
        source_entries=sum(i['entries'] for i in inputs),cmssw_base=CMSSW,scram_arch=ARCH,
        limitations=['Current native Run-3 generator-factor unity and pp vz weighting are retained; sample normalization is not established by submission.',
            'All 32 executions run sequentially per input; grouping preserves analysis work. CERN fair share determines parallel slots.',
            'Three pair-export executions cover six RR/RG cards. All exports use preapproval-v6 low-pT settings.',
            'Four response/reference configurations preserve synchronized physical-event A/B folds and one pp namespace.',
            'Existing 20261116 pair maps are preliminary Jet-ID-ON closure tests, not newly qualified payloads.',
            'Nine qualified-pair templates and two downstream-unfolding templates remain excluded.',
            'Single-track component tables are not rederived by analyzer cards; pair products remain preparation inputs.',
            'Seven days is a conservative ceiling, not a measured full-file walltime. No mixed cones or application job throttle.'])
    runtime=stage/'analysis';runtime.mkdir()
    def copy_file(source,relative):
        dest=runtime/relative;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(source,dest)
    for name in ('Makefile','eecAnalysis.cxx'):copy_file(REPO/name,name)
    for source in (REPO/'src').iterdir():
        if source.is_file() and source.suffix in ('.h','.cxx'):copy_file(source,source.relative_to(REPO))
    for name,wanted in catalog['correction_payloads'].items():
        if sha256(REPO/name)!=wanted:raise ValueError('Correction changed: '+name)
        copy_file(REPO/name,name)
    jec='jetEnergyCorrections/pp2024/Prompt24HIpp_V2_MC_L2Relative_AK4PF.txt';copy_file(REPO/jec,jec)
    for name in veto_map_payload_files(REPO,{c['id']:Path(c['source_card']).read_text() for c in configurations}):copy_file(REPO/name,name)
    copy_file(REPO/'trackCorrectionTables/pp2024/pair/20261116/manifest.json','trackCorrectionTables/pp2024/pair/20261116/manifest.json')
    for c in configurations:copy_file(Path(c['source_card']),c['card'])
    for name in ('README.md','catalog.json','validation.json'):copy_file(CARDS/name,'cards/pp/'+name)
    for folder in ('validation/run3Pairs','validation/run3Unfolding/batch'):
        for source in (REPO/folder).iterdir():
            if source.is_file() and source.suffix=='.py':copy_file(source,source.relative_to(REPO))
    for name in ('new_ppmc_worker.py','run3_mc_worker.py','frozen_input.py'):copy_file(REPO/'condor'/name,'condor/'+name)
    (runtime/'output').mkdir()
    commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip();manifest['git_commit']=commit
    main=runtime/'eecAnalysis.cxx';main.write_text(main.read_text().replace('GITHASHHERE',commit+'-new-ppmc'))
    manifest['source_sha256']={str(p.relative_to(runtime)):sha256(p) for p in sorted(runtime.rglob('*')) if p.is_file()}
    print('Building frozen pp executable; log:',stage/'build.log',flush=True)
    build_snapshot(runtime,Path(CMSSW),ARCH,2,stage/'build.log',optimize=True)
    manifest['runtime_sha256']={str(p.relative_to(runtime)):sha256(p) for p in sorted(runtime.rglob('*')) if p.is_file()}
    write_json(runtime/'campaign.json',manifest);write_json(stage/'manifest.json',manifest)
    with tarfile.open(stage/'analysis_payload.tar.gz','w:gz',compresslevel=6) as archive:archive.add(runtime,arcname='analysis')
    digest=sha256(stage/'analysis_payload.tar.gz')
    shutil.copy2(REPO/'condor/grouped_ppmc_worker.py',stage/'grouped_ppmc_worker.py')
    group=dict(schema_version=1,tag=tag,original_campaign=tag,system='pp',production_root=str(target),parent_controls=str(PARENT),
        output_root=str(output),group_output_root=str(output/'grouped'),group_output_url=eos_url(output/'grouped'),
        archive_sha256=digest,analysis_manifest_sha256=sha256(runtime/'campaign.json'),driver_sha256=sha256(stage/'grouped_ppmc_worker.py'),
        source_list_sha256=manifest['source_list_sha256'],source_catalog_sha256=manifest['source_catalog_sha256'],
        job_count=len(inputs),cards_covered=len(configurations),configuration_ids=[c['id'] for c in enabled],
        analysis_tasks=manifest['analysis_tasks'],source_entries=manifest['source_entries'],application_throttle=False,
        request_cpus=1,request_memory_mb=12000,request_disk_mb=80000,job_flavour='nextweek',max_retries=1,
        blocked_templates=blocked,limitations=manifest['limitations'])
    write_json(stage/'grouping.json',group)
    (stage/'archive.sha256').write_text(digest+'  analysis_payload.tar.gz\n')
    executable(stage/'run_job.sh','\n'.join(['#!/bin/bash','set -eo pipefail',
        'export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1',
        'ppmc_start="$PWD"',
        'echo '+shlex.quote(digest+'  analysis_payload.tar.gz')+' | sha256sum --check --status',
        'echo '+shlex.quote(group['driver_sha256']+'  grouped_ppmc_worker.py')+' | sha256sum --check --status',
        'echo '+shlex.quote(sha256(stage/'grouping.json')+'  grouping.json')+' | sha256sum --check --status',
        'tar -xzf analysis_payload.tar.gz','source /cvmfs/cms.cern.ch/cmsset_default.sh','export SCRAM_ARCH='+ARCH,
        'cd '+shlex.quote(CMSSW),'ppmc_runtime=$(scram runtime -sh)','eval "$ppmc_runtime"','cd "$ppmc_start"',
        'exec python3 grouped_ppmc_worker.py group "$1"','']))
    (stage/'inputs.tsv').write_text(''.join(str(i)+'\n' for i in range(len(inputs))))
    (stage/'jobs.sub').write_text(f'''# One input per job; all runnable cards are processed sequentially.
universe = vanilla
initialdir = {target}
executable = {target}/run_job.sh
arguments = $(input_index)
log = {target}/logs/workers.log
output = {target}/logs/input.$(input_index).$(ClusterId).$(ProcId).out
error = {target}/logs/input.$(input_index).$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {target}/analysis_payload.tar.gz,{target}/grouped_ppmc_worker.py,{target}/grouping.json
transfer_output_files = ""
request_cpus = 1
request_memory = 12000MB
request_disk = 80000MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "nextweek"
+JobBatchName = "{tag}"
+EECNewPPMC = "{tag}"
+EECNewPPMCInput = $(input_index)
+EECNewPPMCSourceHash = "{group['source_list_sha256']}"
+EECNewPPMCCatalogHash = "{group['source_catalog_sha256']}"
max_retries = 1
success_exit_code = 0
notification = Never
queue input_index from {target}/inputs.tsv
''')
    executable(stage/'submit.py',SUBMIT)
    executable(stage/'submit.sh','#!/bin/bash\nset -euo pipefail\nexec python3 '+shlex.quote(str(target/'submit.py'))+'\n')
    executable(stage/'status.sh','#!/bin/bash\nset -euo pipefail\nexec condor_q -constraint '+shlex.quote('EECNewPPMC == "'+tag+'"')+' "$@"\n')
    (stage/'README.md').write_text(f'''# Grouped pp MC: {tag}

{len(inputs)} jobs, one input per job, {len(enabled)} executions covering {len(configurations)} runnable cards. All jobs enter one vanilla cluster together, without the old 100-job application limit. CERN determines running slots. Use ./status.sh -nobatch to see individual processes.

Signal events: {manifest['source_entries']:,}; analysis executions: {manifest['analysis_tasks']:,}. Reporting 10–160 GeV, n=1,2, inclusive pp, no mixed cones. Reflected/perpendicular backgrounds only. Installed preliminary pair applications are closure tests.
Controls: {target}
Outputs: {output}
Grouped receipts: {output/'grouped'}

Nine unresolved pair templates and two unfolding-study templates are not queued. All 35 runnable cards are covered; each RR pair export produces its RG partner in the same execution. Response/reference cards use synchronized A/B physical-event folds.

The frozen archive includes exact cards, sources, a rebuilt executable, pp tracking/pair/JEC/veto payloads and helper code. All inputs are metadata-frozen. Each job stages its input once into a private checksum-validated cache; cards run in fresh directories. Per-card artifacts are uploaded with checksum/POSC and a canonical PASS receipt is read back before cleanup. Group receipts pin every per-card receipt by SHA256. Retry reuses completed artifacts only after verification. Failed independent cards do not prevent remaining cards from running; incomplete groups exit nonzero and may retry once. Merge only products selected by canonical PASS receipts, never glob attempt directories.

Resources: 1 CPU requested, 12 GB RAM, 80 GB disk, nextweek ceiling. Scheduler may allocate more CPUs for memory. Cards execute sequentially inside each job; no nested parallel production. Log streaming flags are absent per CERN policy.

Submit once with ./submit.sh. Submission intent and acknowledgement are saved. Repeated submission is guarded against active matching pp inputs/catalog; OO production is independent. See grouping.json and manifest.json limitations and validation/ for actual checks.
''')
    print(json.dumps(dict(status='PREPARED_PENDING_GROUP_SMOKE',stage=str(stage),target=str(target),tag=tag,jobs=len(inputs),configurations=len(enabled),output_root=str(output))),flush=True)


def install(stage):
    group=json.loads((stage/'grouping.json').read_text());manifest=json.loads((stage/'manifest.json').read_text())
    if manifest!=json.loads((stage/'analysis/campaign.json').read_text()):raise ValueError('External/runtime manifest mismatch')
    for name,wanted in [('analysis_payload.tar.gz',group['archive_sha256']),('grouped_ppmc_worker.py',group['driver_sha256']),('analysis/campaign.json',group['analysis_manifest_sha256'])]:
        if sha256(stage/name)!=wanted:raise ValueError('Frozen input differs: '+name)
    if (stage/'inputs.tsv').read_text().splitlines()!=list(map(str,range(group['job_count']))):raise ValueError('Input index coverage differs')
    report=json.loads((stage/'validation/group_smoke.json').read_text())
    if (report['status']!='PASS' or report['smoke_events']<=0 or report['group_manifest_sha256']!=sha256(stage/'grouping.json')
        or [c['card_id'] for c in report['cards']]!=group['configuration_ids'] or any(c['status']!='PASS' for c in report['cards'])):raise ValueError('Complete grouped worker smoke missing/stale')
    target=Path(group['production_root']);target.mkdir(parents=True,exist_ok=False);(target/'logs').mkdir()
    names=['analysis_payload.tar.gz','grouped_ppmc_worker.py','grouping.json','manifest.json','archive.sha256','run_job.sh','inputs.tsv','jobs.sub','submit.py','submit.sh','status.sh','README.md']
    for name in names:shutil.copy2(stage/name,target/name)
    shutil.copytree(stage/'validation',target/'validation');shutil.copy2(stage/'build.log',target/'validation/build.log')
    result=subprocess.run(['condor_submit','-dry-run',str(stage/'dryrun.ads'),'jobs.sub'],cwd=target,capture_output=True,text=True)
    (target/'validation/submit_check.log').write_text(result.stdout+result.stderr);result.check_returncode()
    ads=(stage/'dryrun.ads').read_text();procs=list(map(int,re.findall(r'^ProcId\s*=\s*(\d+)\s*$',ads,re.M)))
    if procs!=list(range(group['job_count'])):raise ValueError('Dry-run coverage differs')
    if not re.search(r'^OnExitRemove\s*=.*NumJobCompletions',ads,re.M):raise ValueError('Retry policy missing')
    if any(key in (target/'jobs.sub').read_text().lower() for key in ('stream_output','stream_error')):raise ValueError('Unsupported log streaming')
    write_json(target/'validation/submission_validation.json',dict(status='PASS',jobs=len(procs),application_throttle=False,max_retries=1))
    write_json(target/'control_sha256.json',{name:sha256(target/name) for name in names})
    output=Path(group['output_root']);output.mkdir(parents=True,exist_ok=False);(output/'grouped').mkdir()
    for name in ('grouping.json','manifest.json','README.md'):shutil.copy2(target/name,output/name)
    print(json.dumps(dict(status='INSTALLED_AND_VALIDATED',production_root=str(target),jobs=len(procs),output_root=str(output))),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--stage',type=Path,required=True);p.add_argument('--install',action='store_true');a=p.parse_args()
    install(a.stage.absolute()) if a.install else prepare(a.stage.absolute())
if __name__=='__main__':main()
