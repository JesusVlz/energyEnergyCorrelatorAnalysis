#!/usr/bin/env python3
"""Freeze a dedicated, unthrottled OO split-centrality GenGen background campaign.

Preparation writes only --stage. Installation and submission are separate,
explicit commands; a complete-file smoke test is required before installation.
"""
import argparse
import copy
import datetime as dt
import json
import math
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tarfile

from grouped_oomc_worker import sha256
from run3_mc_worker import settings


REPO = Path(__file__).resolve().parents[1]
PARENT = Path('/afs/cern.ch/user/j/jvelazqu/condor/production/OOMC/new_mc')
CONTROL_PARENT = PARENT.parent / 'gengen_background'
OUTPUT_PARENT = Path('/eos/user/j/jvelazqu/HIN/eec-outputs/OOMC')
BASE_CARD_ID = 'OO_MC_split_GenGen_allCones'
CARD = REPO / 'cards/R4/OO/background-optimized/OO_MC_split_GenGen_allCones_fast.input'
FAST_POOL = 'mixingFileList/OO2025_HIJING_MC_fast_singlepool.txt'
EXPECTED_INPUTS = 817
EXPECTED_EVENTS = 99668000
CONTROL_FILES = ('analysis_payload.tar.gz', 'archive.sha256', 'grouped_oomc_worker.py',
                 'grouping.json', 'manifest.json', 'catalog.json', 'run_job.sh',
                 'inputs.tsv', 'jobs.sub', 'submit.py', 'submit.sh', 'status.sh', 'README.md')

SUBMIT = '''#!/usr/bin/env python3
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

base = Path(__file__).resolve().parent
for name, expected in json.loads((base/'control_sha256.json').read_text()).items():
    h = hashlib.sha256()
    with (base/name).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024), b''): h.update(block)
    if h.hexdigest() != expected: raise SystemExit('Frozen control changed: '+name)
g = json.loads((base/'grouping.json').read_text())
constraint = ('EECGenGenSourceHash == "'+g['source_list_sha256']+'" || '
              'EECNewOOMC == "'+g['parent_campaign']+'" || '
              'EECOriginalOOMC == "'+g['parent_campaign']+'"')
r = subprocess.run(['condor_q','-constraint',constraint,'-json','-attributes','ClusterId,ProcId'],
                   capture_output=True,text=True,check=True)
if json.loads(r.stdout.strip() or '[]'):
    raise SystemExit('An overlapping GenGen or original OO campaign remains active.')
with (base/'submission_intent.json').open('x') as stream:
    json.dump(dict(campaign=g['tag'],jobs=g['job_count'],
                   created_utc=dt.datetime.now(dt.timezone.utc).isoformat()),stream,indent=2)
    stream.write('\\n');stream.flush();os.fsync(stream.fileno())
r = subprocess.run(['condor_submit','-terse','jobs.sub'],cwd=base,capture_output=True,text=True)
(base/'submission.stdout').write_text(r.stdout)
(base/'submission.stderr').write_text(r.stderr)
m = re.fullmatch(r'\\s*(\\d+)\\.0\\s*-\\s*\\1\\.(\\d+)\\s*',r.stdout)
receipt = dict(campaign=g['tag'],returncode=r.returncode,stdout=r.stdout,stderr=r.stderr,
               submitted_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
               cluster=int(m[1]) if m else None,acknowledged_jobs=int(m[2])+1 if m else None)
(base/'submission_receipt.json').write_text(json.dumps(receipt,indent=2)+'\\n')
print(json.dumps(receipt,indent=2))
if r.returncode or receipt['acknowledged_jobs'] != g['job_count']:
    raise SystemExit('Uncertain submission acknowledgement: inspect queue/history before retry; retain intent.')
'''


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2) + '\n')


def executable(path, text):
    Path(path).write_text(text)
    Path(path).chmod(0o755)


def file_hashes(root):
    """Freeze runtime bytes, excluding only generated Python caches and manifest."""
    result = {}
    for path in sorted(Path(root).rglob('*')):
        relative = path.relative_to(root)
        if '__pycache__' in relative.parts or relative.as_posix() == 'campaign.json':
            continue
        if path.is_symlink():
            raise ValueError('Runtime must contain ordinary files, not symlinks: ' + str(relative))
        if path.is_file():
            result[relative.as_posix()] = sha256(path)
    return result


def validate_inventory(manifest, listed):
    inputs = manifest['inputs']
    paths = [row['path'] for row in inputs]
    if (len(inputs) != EXPECTED_INPUTS or len(paths) != len(set(paths)) or paths != listed
            or any(row['entries'] <= 0 for row in inputs)
            or sum(row['entries'] for row in inputs) != EXPECTED_EVENTS
            or manifest['source_entries'] != EXPECTED_EVENTS):
        raise ValueError('Expected exactly 817 unique frozen inputs and 99,668,000 events')


def validate_card(text, baseline):
    """Restrict changes to the reviewed GenGen optimization contract."""
    actual = settings(text)
    required = dict(DataType=['10'], McCorrelationType=['3'], MatchJets=['0'],
                    FilledHistograms=['18'], BackgroundMethods=['7'],
                    Run3JetQA=['0'], SkipCovarianceMatrix=['1'],
                    CentralityBinEdges=['-1','0','30','50','90','100'], MaxEventsPerFile=['0'],
                    MixingFileList=[FAST_POOL], MixingDonorIsPureBackground=['1'])
    for key, wanted in required.items():
        if actual.get(key) != wanted:
            raise ValueError('Unexpected optimized GenGen setting: ' + key)
    permitted = {'FilledHistograms', 'Run3JetQA', 'SkipCovarianceMatrix',
                 'MixingDonorIsPureBackground', 'MixingFileList', 'MixingSeed', 'MixingTrackCacheMB'}
    if 'MixingTrackCacheMB' in actual:
        cache = actual['MixingTrackCacheMB']
        if len(cache) != 1 or not cache[0].isdigit() or not 1 <= int(cache[0]) <= 1024:
            raise ValueError('The selected-donor cache must be an integer from 1 to 1024 MiB')
    if (len(actual.get('MixingSeed', [])) != 1 or not actual['MixingSeed'][0].isdigit()
            or not 1 <= int(actual['MixingSeed'][0]) <= 2147483647):
        raise ValueError('A fixed positive MixingSeed is required for replay')
    for key in baseline.keys() | actual.keys():
        if key not in permitted and actual.get(key) != baseline.get(key):
            raise ValueError('Unreviewed GenGen setting change: ' + key)
    return actual


def resources(memory_mb, disk_mb, max_runtime_seconds):
    if memory_mb < 1000 or disk_mb < 8000 or not 600 <= max_runtime_seconds <= 86400:
        raise ValueError('Resources require >=1000 MB RAM, >=8000 MB disk, and 600..86400 seconds')
    # CERN allocates at least one CPU per 3 GB requested memory. The analysis
    # itself remains single threaded; do not hide the scheduling cost of RAM.
    return dict(request_cpus=math.ceil(memory_mb / 3000), request_memory_mb=memory_mb,
                request_disk_mb=disk_mb, max_runtime_seconds=max_runtime_seconds,
                job_flavour='workday' if max_runtime_seconds == 28800 else None)


def prepare(args):
    stage, parent = args.stage.absolute(), args.parent.absolute()
    if stage.exists():
        raise ValueError('Use a fresh local stage')
    old = json.loads((parent / 'manifest.json').read_text())
    archive_digest = (parent / 'archive.sha256').read_text().split()[0]
    if sha256(parent / 'analysis_payload.tar.gz') != archive_digest:
        raise ValueError('Parent archive changed')
    with tarfile.open(parent / 'analysis_payload.tar.gz') as archive:
        archived_manifest = archive.extractfile('analysis/campaign.json')
        if archived_manifest is None or json.load(archived_manifest) != old:
            raise ValueError('Parent manifest differs from its frozen archive')
    source = Path(old['source_list'])
    if sha256(source) != old['source_list_sha256']:
        raise ValueError('Signal input list changed')
    listed = [value for line in source.read_text().splitlines()
              if (value := line.split('#', 1)[0].strip())]
    validate_inventory(old, listed)
    baseline = next(c for c in old['configurations'] if c['id'] == BASE_CARD_ID)
    if baseline['producer'] != 'native' or not baseline['submit_enabled'] or not baseline['donors']:
        raise ValueError('Unexpected parent GenGen producer or donor inventory')
    card = args.card.absolute()
    chosen_settings = validate_card(card.read_text(), baseline['settings'])
    if args.runtime is None:
        raise ValueError('--runtime must name the reviewed, built analysis runtime')
    source_runtime = args.runtime.absolute()
    before = file_hashes(source_runtime)
    required = ('eecAnalysis', 'eecAnalysis.cxx', 'Makefile', 'src/EECAnalyzer.cxx',
                'condor/new_oomc_worker.py', 'condor/run3_mc_worker.py', 'condor/frozen_input.py',
                FAST_POOL)
    if any(name not in before for name in required):
        raise ValueError('The runtime is missing analysis source, executable, worker, or donor list')
    # Keep the reviewed checkout's staging and receipt validation. The parent
    # archive predates added matched-response validation in new_oomc_worker.py.
    for name in required[4:7]:
        if before[name] != sha256(REPO / name):
            raise ValueError('Runtime differs from reviewed worker support: ' + name)
    donor_paths = [line.strip() for line in (source_runtime / FAST_POOL).read_text().splitlines()
                   if line.strip() and not line.lstrip().startswith('#')]
    if donor_paths != [baseline['donors'][0]['path']]:
        raise ValueError('Fast mixing list must contain exactly the first frozen parent donor')
    resource = resources(args.memory_mb, args.disk_mb, args.max_runtime_seconds)
    tag = args.tag or dt.datetime.now(dt.timezone.utc).strftime('oomc_gengen_background_%Y%m%d_%H%M%S')
    if not re.fullmatch(r'[A-Za-z0-9_-]+', tag):
        raise ValueError('Invalid campaign tag')
    target, output = args.control_parent.absolute() / tag, args.output_parent.absolute() / tag
    if target.exists() or output.exists():
        raise ValueError('Campaign namespace already exists')
    stage.mkdir(parents=True)
    (stage / 'validation').mkdir()
    runtime = stage / 'analysis'
    shutil.copytree(source_runtime, runtime, ignore=shutil.ignore_patterns('__pycache__'))
    if file_hashes(source_runtime) != before or file_hashes(runtime) != before:
        raise ValueError('Runtime changed while freezing')
    config = copy.deepcopy(baseline)
    config.update(id=card.stem, source_card=str(card), card='cards/OO/background-optimized/' + card.name,
                  card_sha256=sha256(card), settings=chosen_settings,
                  donors=copy.deepcopy(baseline['donors'][:1]), mixing_list=FAST_POOL,
                  memory_mb=args.memory_mb, disk_mb=args.disk_mb,
                  output_url='root://eosuser.cern.ch/' + str(output / card.stem))
    destination = runtime / config['card']
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(card, destination)
    if sha256(destination) != config['card_sha256']:
        raise ValueError('Selected card changed while freezing')
    catalog = dict(schema_version=1, parent_archive_sha256=archive_digest,
                   parent_catalog_sha256=old['source_catalog_sha256'],
                   cards=[dict(id=config['id'],sha256=config['card_sha256'],settings=chosen_settings)])
    write_json(stage / 'catalog.json', catalog)
    limitations = [
        'Run-3 generator factor retains the inherited unity policy; varying stored event weights are not applied.',
        'The selected card runs once for every complete source file; event offsets are not supported.',
        'Ordinary reflected, perpendicular and mixed cones are evaluated, without strict NH benchmark caps.',
        'Only the first original HIJING donor is staged, preserving the 30,097-event pool exposed by the old ordinary-mixing reader.',
        'MixingSeed and the immutable input ROOT UUID determine a reproducible per-file stream; per-file outputs support file-block jackknife conditional on this fixed donor pool.',
        'CERN scheduling and fair share determine concurrency; no application job limit is imposed.',
        'Completed products from previous OO and pp campaigns remain separate and unchanged.',
        'Execution and baseline parity do not establish physics closure or the final generator-weight prescription.']
    manifest = copy.deepcopy(old)
    hashes = file_hashes(runtime)
    manifest.update(tag=tag, created_at=dt.datetime.now(dt.timezone.utc).isoformat(),
                    production_root=str(target), output_root=str(output), configurations=[config],
                    source_catalog_sha256=sha256(stage / 'catalog.json'),
                    jobs=EXPECTED_INPUTS, analysis_tasks=EXPECTED_INPUTS, max_active_jobs=EXPECTED_INPUTS,
                    blocked_templates=[], parent_campaign=old['tag'], parent_archive_sha256=archive_digest,
                    parent_executable_sha256=old['runtime_sha256']['eecAnalysis'],
                    executable_sha256=hashes['eecAnalysis'], runtime_sha256=hashes,
                    source_sha256={name:digest for name,digest in hashes.items()
                                   if name.endswith(('.cxx','.h','.py','.input','.txt')) or name == 'Makefile'},
                    runtime_source=str(source_runtime), weight_policy='inherited-unity',
                    mixing_seed=int(chosen_settings['MixingSeed'][0]),
                    seed_policy='MixingSeed-and-input-ROOT-UUID-FNV32', limitations=limitations)
    write_json(runtime / 'campaign.json', manifest)
    write_json(stage / 'manifest.json', manifest)
    write_json(stage / 'validation/runtime_provenance.json',
               dict(source_runtime=str(source_runtime), source_runtime_sha256=before,
                    frozen_runtime_sha256=hashes, parent_archive_sha256=archive_digest,
                    parent_worker_sha256={name:old['runtime_sha256'][name] for name in required[4:7]},
                    worker_sha256={name:before[name] for name in required[4:7]},
                    parent_executable_sha256=manifest['parent_executable_sha256'],
                    executable_sha256=manifest['executable_sha256']))
    if args.baseline_report:
        shutil.copy2(args.baseline_report, stage / 'validation/baseline_full_file.json')
    with tarfile.open(stage / 'analysis_payload.tar.gz', 'w:gz', compresslevel=6) as archive:
        archive.add(runtime, arcname='analysis')
    digest = sha256(stage / 'analysis_payload.tar.gz')
    (stage / 'archive.sha256').write_text(digest + '  analysis_payload.tar.gz\n')
    shutil.copy2(REPO / 'condor/grouped_oomc_worker.py', stage / 'grouped_oomc_worker.py')
    group = dict(schema_version=1, tag=tag, original_campaign=tag, parent_campaign=old['tag'],
                 production_root=str(target), output_root=str(output), group_output_root=str(output / 'grouped'),
                 group_output_url='root://eosuser.cern.ch/' + str(output / 'grouped'),
                 archive_sha256=digest, analysis_manifest_sha256=sha256(runtime / 'campaign.json'),
                 driver_sha256=sha256(stage / 'grouped_oomc_worker.py'),
                 source_list_sha256=old['source_list_sha256'],source_catalog_sha256=manifest['source_catalog_sha256'],
                 job_count=EXPECTED_INPUTS,cards_covered=1,configuration_ids=[config['id']],
                 analysis_tasks=EXPECTED_INPUTS,source_entries=EXPECTED_EVENTS,max_active_jobs=EXPECTED_INPUTS,
                 application_throttle=False,max_retries=1,blocked_templates=[],limitations=limitations,**resource)
    write_json(stage / 'grouping.json', group)
    executable(stage / 'run_job.sh', '\n'.join([
        '#!/bin/bash', 'set -eo pipefail',
        'export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1',
        'gengen_start="$PWD"',
        'echo ' + shlex.quote(digest + '  analysis_payload.tar.gz') + ' | sha256sum --check --status',
        'echo ' + shlex.quote(group['driver_sha256'] + '  grouped_oomc_worker.py') + ' | sha256sum --check --status',
        'echo ' + shlex.quote(sha256(stage / 'grouping.json') + '  grouping.json') + ' | sha256sum --check --status',
        'tar -xzf analysis_payload.tar.gz', 'source /cvmfs/cms.cern.ch/cmsset_default.sh',
        'export SCRAM_ARCH=' + shlex.quote(old['scram_arch']), 'cd ' + shlex.quote(old['cmssw_base']),
        'gengen_runtime=$(scram runtime -sh)', 'eval "$gengen_runtime"', 'cd "$gengen_start"',
        'exec python3 grouped_oomc_worker.py group "$1"', '']))
    (stage / 'inputs.tsv').write_text(''.join(str(i) + '\n' for i in range(EXPECTED_INPUTS)))
    flavour = '+JobFlavour = "workday"\n' if resource['job_flavour'] else ''
    (stage / 'jobs.sub').write_text(f'''# One complete input and exactly one GenGen card per process.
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
request_cpus = {resource['request_cpus']}
request_memory = {args.memory_mb}MB
request_disk = {args.disk_mb}MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
{flavour}+MaxRuntime = {args.max_runtime_seconds}
+JobBatchName = "{tag}"
+EECGenGenOOMC = "{tag}"
+EECGenGenSourceHash = "{old['source_list_sha256']}"
+EECGenGenCatalogHash = "{manifest['source_catalog_sha256']}"
+EECGenGenInput = $(input_index)
max_retries = 1
success_exit_code = 0
notification = Never
queue input_index from {target}/inputs.tsv
''')
    executable(stage / 'submit.py', SUBMIT)
    executable(stage / 'submit.sh', '#!/bin/bash\nset -euo pipefail\nexec python3 ' + shlex.quote(str(target / 'submit.py')) + '\n')
    executable(stage / 'status.sh', '#!/bin/bash\nset -euo pipefail\nexec condor_q -constraint ' + shlex.quote('EECGenGenOOMC == "' + tag + '"') + ' "$@"\n')
    (stage / 'README.md').write_text(f'''# OO GenGen split-centrality background production: {tag}

Exactly 817 jobs and 817 analysis tasks cover all 99,668,000 source events.
Each job runs only {config['id']}, with BackgroundMethods 7 and centrality
edges -1, 0, 30, 50, 90, 100. No 100-job throttle remains. This executable has
no event offset interface, so each frozen input is processed exactly once in full.

Controls: {target}
Outputs: {output}
Parent archive: {archive_digest}
Executable: {manifest['executable_sha256']}
Card: {config['card_sha256']}

RAM {args.memory_mb} MB, scratch {args.disk_mb} MB, allocation
{resource['request_cpus']} CPU(s); analysis threads remain one. Runtime ceiling
{args.max_runtime_seconds} seconds. CERN scheduling and fair share determine
actual concurrency. One retry is allowed; canonical PASS receipts are verified
before completed work is reused. No products from an older campaign are removed.

Signal and the first frozen HIJING donor file are staged with source identity and
checksum checks. The validated workers check output cards, finite histograms and
complete event coverage before publishing checksum-verified ROOT and PASS receipts.
Only canonical per-card receipts identify products for merging.

The old ordinary mixing reader exposed only the first donor's 30,097 events.
The explicit single-file pool retains that exposure and avoids copying the three
unused donors. MixingSeed {manifest['mixing_seed']} and the input ROOT UUID
derive a distinct deterministic stream per file, recorded in the analysis log.
File-block resampling conditions on this common fixed donor pool.

The generator factor preserves inherited unity for baseline parity; stored
event weights are not applied. This production does not resolve the sample's
final weighting prescription or establish physics closure. Runtime provenance
and the full-file smoke report are retained under validation/.

Submit once: ./submit.sh. Inspect every process: ./status.sh -nobatch.
The submit wrapper rejects overlapping active OO/GenGen work and retains a
durable intent plus a scheduler receipt to prevent accidental duplicate retries.
''')
    print(json.dumps(dict(status='PREPARED_PENDING_FULL_FILE_VALIDATION',stage=str(stage),
                          target=str(target),output=str(output),jobs=EXPECTED_INPUTS,**resource)),flush=True)


def validate_stage(stage):
    group = json.loads((stage / 'grouping.json').read_text())
    manifest = json.loads((stage / 'manifest.json').read_text())
    if (group['job_count'] != EXPECTED_INPUTS or group['analysis_tasks'] != EXPECTED_INPUTS
            or group['cards_covered'] != 1 or group['application_throttle'] is not False
            or group['source_entries'] != EXPECTED_EVENTS
            or len(manifest['configurations']) != 1
            or group['configuration_ids'] != [manifest['configurations'][0]['id']]):
        raise ValueError('GenGen-only task coverage changed')
    validate_inventory(manifest, [row['path'] for row in manifest['inputs']])
    if manifest != json.loads((stage / 'analysis/campaign.json').read_text()):
        raise ValueError('External/runtime manifest mismatch')
    for name, wanted in [('analysis_payload.tar.gz',group['archive_sha256']),
                         ('grouped_oomc_worker.py',group['driver_sha256']),
                         ('analysis/campaign.json',group['analysis_manifest_sha256']),
                         ('catalog.json',group['source_catalog_sha256'])]:
        if sha256(stage / name) != wanted:
            raise ValueError('Frozen control changed: ' + name)
    if file_hashes(stage / 'analysis') != manifest['runtime_sha256']:
        raise ValueError('Frozen runtime changed')
    if (stage / 'inputs.tsv').read_text().splitlines() != list(map(str,range(EXPECTED_INPUTS))):
        raise ValueError('Every input index must be queued exactly once')
    report = json.loads((stage / 'validation/group_smoke.json').read_text())
    index = report['source_index']
    if (not 0 <= index < EXPECTED_INPUTS or report['status'] != 'PASS'
            or report['smoke_events'] != manifest['inputs'][index]['entries']
            or report['source_input'] != manifest['inputs'][index]
            or report['group_manifest_sha256'] != sha256(stage / 'grouping.json')
            or report['analysis_archive_sha256'] != group['archive_sha256']
            or [row['card_id'] for row in report['cards']] != group['configuration_ids']
            or any(row['status'] != 'PASS' for row in report['cards'])):
        raise ValueError('Full-file GenGen smoke is missing, partial, or stale')
    for row in report['cards']:
        if sha256(stage / 'validation' / (row['card_id'] + '.log')) != row['log_sha256']:
            raise ValueError('Smoke log changed')
    return group, manifest


def install(args):
    stage = args.stage.absolute()
    group, manifest = validate_stage(stage)
    target, output = Path(group['production_root']), Path(group['output_root'])
    if target.exists() or output.exists():
        raise ValueError('Installation requires unused control/output namespaces')
    # Validate all 817 ClassAds locally before creating external directories.
    preview = stage / 'validation/preview.sub'
    preview.write_text((stage / 'jobs.sub').read_text().replace(str(target),str(stage)))
    (stage / 'logs').mkdir(exist_ok=True)
    ads = stage / 'validation/dryrun.ads'
    result = subprocess.run(['condor_submit','-dry-run',str(ads),str(preview)],
                            cwd=stage,capture_output=True,text=True)
    (stage / 'validation/submit_check.log').write_text(result.stdout + result.stderr)
    result.check_returncode()
    ad_text = ads.read_text()
    if list(map(int,re.findall(r'^ProcId\s*=\s*(\d+)\s*$',ad_text,re.M))) != list(range(EXPECTED_INPUTS)):
        raise ValueError('Condor dry-run did not produce exactly 817 processes')
    if not re.search(r'^OnExitRemove\s*=.*NumJobCompletions',ad_text,re.M):
        raise ValueError('Bounded retry policy missing')
    if any(key in (stage / 'jobs.sub').read_text().lower() for key in
           ('stream_output','stream_error','concurrency_limits','maxjobs','maxidle')):
        raise ValueError('Unsupported streaming flag or application throttle')
    write_json(stage / 'validation/submission_validation.json',
               dict(status='PASS',jobs=EXPECTED_INPUTS,analysis_tasks=EXPECTED_INPUTS,
                    application_throttle=False,max_retries=1))
    target.mkdir(parents=True)
    (target / 'logs').mkdir()
    for name in CONTROL_FILES:
        shutil.copy2(stage / name,target / name)
    shutil.copytree(stage / 'validation',target / 'validation')
    frozen = {name:sha256(target / name) for name in CONTROL_FILES}
    frozen.update({path.relative_to(target).as_posix():sha256(path)
                   for path in (target / 'validation').rglob('*') if path.is_file()})
    write_json(target / 'control_sha256.json',frozen)
    output.mkdir(parents=True)
    (output / 'grouped').mkdir()
    for name in ('grouping.json','manifest.json','catalog.json','README.md'):
        shutil.copy2(target / name,output / name)
    print(json.dumps(dict(status='INSTALLED_AND_VALIDATED',target=str(target),
                          output=str(output),jobs=group['job_count'])),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage',type=Path,required=True)
    parser.add_argument('--parent',type=Path,default=PARENT)
    parser.add_argument('--runtime',type=Path)
    parser.add_argument('--card',type=Path,default=CARD)
    parser.add_argument('--control-parent',type=Path,default=CONTROL_PARENT)
    parser.add_argument('--output-parent',type=Path,default=OUTPUT_PARENT)
    parser.add_argument('--baseline-report',type=Path)
    parser.add_argument('--tag')
    parser.add_argument('--memory-mb',type=int,default=3000)
    parser.add_argument('--disk-mb',type=int,default=12000)
    parser.add_argument('--max-runtime-seconds',type=int,default=28800)
    action = parser.add_mutually_exclusive_group()
    action.add_argument('--install',action='store_true')
    action.add_argument('--validate',action='store_true',help='validate staged full-file evidence without installing')
    args = parser.parse_args()
    if args.validate:
        group, _ = validate_stage(args.stage.absolute())
        print(json.dumps(dict(status='VALIDATED',stage=str(args.stage.absolute()),jobs=group['job_count'])),flush=True)
    elif args.install:
        install(args)
    else:
        prepare(args)


if __name__ == '__main__':
    main()
