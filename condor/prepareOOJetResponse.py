#!/usr/bin/env python3
"""Prepare a separate matched-response supplement from the frozen OO runtime."""
import argparse
import copy
import datetime as dt
import json
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import tarfile

from grouped_oomc_worker import sha256
from new_oomc_worker import replace
from run3_mc_worker import settings

REPO = Path(__file__).resolve().parents[1]
ORIGINAL = Path('/afs/cern.ch/user/j/jvelazqu/condor/production/OOMC/new_mc')
PARENT = ORIGINAL.parent / 'jet_response'
OUTPUT = Path('/eos/user/j/jvelazqu/HIN/eec-outputs/OOMC')
CARDS = REPO / 'cards/R4/OO/jet-response-matched'

SUBMIT = '''#!/usr/bin/env python3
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
g=json.loads((base/'grouping.json').read_text())
constraint='EECJetResponseSourceHash == "'+g['source_list_sha256']+'" && EECJetResponseCatalogHash == "'+g['source_catalog_sha256']+'"'
r=subprocess.run(['condor_q','-constraint',constraint,'-json','-attributes','ClusterId,ProcId'],capture_output=True,text=True,check=True)
if json.loads(r.stdout.strip() or '[]'):raise SystemExit('Matching OO response supplement already active.')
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
    raise SystemExit('Uncertain submission acknowledgement. Inspect queue/history before any retry; retain intent.')
'''


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + '\n')


def executable(path, text):
    path.write_text(text)
    path.chmod(0o755)


def prepare(stage):
    if stage.exists():
        raise ValueError('Use a fresh local stage')
    old = json.loads((ORIGINAL / 'manifest.json').read_text())
    original_digest = (ORIGINAL / 'archive.sha256').read_text().split()[0]
    if sha256(ORIGINAL / 'analysis_payload.tar.gz') != original_digest:
        raise ValueError('Original frozen archive changed')
    source_list = Path(old['source_list'])
    if sha256(source_list) != old['source_list_sha256']:
        raise ValueError('Signal list changed since original production')
    listed = [line.strip() for line in source_list.read_text().splitlines() if line.strip() and not line.startswith('#')]
    if listed != [row['path'] for row in old['inputs']]:
        raise ValueError('Frozen input ordering differs')
    # Reuse the complete, validated inventory. Each worker independently checks
    # source metadata, download checksum and event count before processing.
    stage.mkdir(parents=True)
    (stage / 'validation').mkdir()
    with tarfile.open(ORIGINAL / 'analysis_payload.tar.gz') as archive:
        for member in archive.getmembers():
            if (member.name != 'analysis' and not member.name.startswith('analysis/')) or '..' in Path(member.name).parts or not (member.isfile() or member.isdir()):
                raise ValueError('Unsafe original archive member')
        archive.extractall(stage)
    runtime = stage / 'analysis'
    if json.loads((runtime / 'campaign.json').read_text()) != old:
        raise ValueError('Original manifest differs from archived manifest')
    for name, wanted in old['runtime_sha256'].items():
        if sha256(runtime / name) != wanted:
            raise ValueError('Original runtime changed: ' + name)
    tag = dt.datetime.now(dt.timezone.utc).strftime('oomc_jet_response_%Y%m%d_%H%M%S')
    target, output = PARENT / tag, OUTPUT / tag
    if target.exists() or output.exists():
        raise ValueError('Campaign namespace already exists')
    configurations, catalog_rows = [], []
    for category in ('integrated', 'split'):
        original_id = 'OO_MC_' + category + '_jetResponse'
        c = copy.deepcopy(next(c for c in old['configurations'] if c['id'] == original_id))
        original_text = (runtime / c['card']).read_text()
        new_id = original_id + '_matchedJets'
        source = CARDS / (new_id + '.input')
        text = source.read_text()
        expected = settings(replace(original_text, 'MatchJets', 1))
        if settings(text) != expected:
            raise ValueError('Matched card must change only MatchJets: ' + str(source))
        if expected['FilledHistograms'] != ['67'] or expected['BackgroundMethods'] != ['0'] or expected['MaxEventsPerFile'] != ['0']:
            raise ValueError('Unexpected response card')
        c.update(id=new_id, source_card=str(source), card='cards/OO/jet-response-matched/' + source.name,
                 card_sha256=sha256(source), settings=expected, role='matched_jet_response',
                 producer='native', donors=[], mixing_list=None, require_matched_jet_response=True,
                 memory_mb=2000, disk_mb=8000, output_url='root://eosuser.cern.ch/' + str(output / new_id))
        destination = runtime / c['card']
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, destination)
        configurations.append(c)
        catalog_rows.append(dict(id=new_id, path=source.name, sha256=sha256(source), settings=expected,
                                 original_card=original_id, changed_settings={'MatchJets': ['0', '1']}))
    catalog = dict(schema_version=1, original_archive_sha256=original_digest, cards=catalog_rows)
    if json.loads((CARDS / 'catalog.json').read_text()) != catalog:
        raise ValueError('Matched-response catalog is stale')
    shutil.copy2(REPO / 'condor/new_oomc_worker.py', runtime / 'condor/new_oomc_worker.py')
    manifest = copy.deepcopy(old)
    manifest.update(tag=tag, created_at=dt.datetime.now(dt.timezone.utc).isoformat(),
        production_root=str(target), output_root=str(output), configurations=configurations,
        source_catalog_sha256=sha256(CARDS / 'catalog.json'), jobs=len(old['inputs']),
        analysis_tasks=2 * len(old['inputs']), max_active_jobs=len(old['inputs']), blocked_templates=[],
        parent_campaign=old['tag'], parent_archive_sha256=original_digest,
        executable_sha256=sha256(runtime / 'eecAnalysis'),
        limitations=['Matched jets require a reconstructed/generated pT ratio between 0.5 and 2, as in the frozen analyzer.',
            'Original Run-3 generator factor remains unity; stored event weights are not applied.',
            'Existing unselected jet QA and other active OO products are separate from this matched-jet sample.',
            'Response production does not establish physics closure or complete downstream unfolding.',
            'All source events are processed; empty selected-jet files are explicitly reported, never confused with a missing response.',
            'Two configurations execute sequentially per input; CERN fair share determines concurrent jobs.'])
    for c in configurations:
        manifest['source_sha256'][c['card']] = c['card_sha256']
    manifest['source_sha256']['condor/new_oomc_worker.py'] = sha256(runtime / 'condor/new_oomc_worker.py')
    manifest['runtime_sha256'] = {name: sha256(runtime / name) for name in old['runtime_sha256']}
    for c in configurations:
        manifest['runtime_sha256'][c['card']] = c['card_sha256']
    write_json(runtime / 'campaign.json', manifest)
    write_json(stage / 'manifest.json', manifest)
    with tarfile.open(stage / 'analysis_payload.tar.gz', 'w:gz', compresslevel=6) as archive:
        archive.add(runtime, arcname='analysis')
    digest = sha256(stage / 'analysis_payload.tar.gz')
    shutil.copy2(REPO / 'condor/grouped_oomc_worker.py', stage / 'grouped_oomc_worker.py')
    group = dict(schema_version=1, tag=tag, original_campaign=tag, parent_campaign=old['tag'],
        production_root=str(target), output_root=str(output), group_output_root=str(output / 'grouped'),
        group_output_url='root://eosuser.cern.ch/' + str(output / 'grouped'),
        archive_sha256=digest, analysis_manifest_sha256=sha256(runtime / 'campaign.json'),
        driver_sha256=sha256(stage / 'grouped_oomc_worker.py'), source_list_sha256=old['source_list_sha256'],
        source_catalog_sha256=manifest['source_catalog_sha256'], job_count=len(old['inputs']), cards_covered=2,
        configuration_ids=[c['id'] for c in configurations], analysis_tasks=manifest['analysis_tasks'],
        source_entries=old['source_entries'], application_throttle=False, request_cpus=1,
        request_memory_mb=2000, request_disk_mb=8000, job_flavour='workday', max_retries=1,
        blocked_templates=[], limitations=manifest['limitations'])
    write_json(stage / 'grouping.json', group)
    (stage / 'archive.sha256').write_text(digest + '  analysis_payload.tar.gz\n')
    executable(stage / 'run_job.sh', '\n'.join(['#!/bin/bash', 'set -eo pipefail',
        'export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1',
        'response_start="$PWD"',
        'echo ' + shlex.quote(digest + '  analysis_payload.tar.gz') + ' | sha256sum --check --status',
        'echo ' + shlex.quote(group['driver_sha256'] + '  grouped_oomc_worker.py') + ' | sha256sum --check --status',
        'echo ' + shlex.quote(sha256(stage / 'grouping.json') + '  grouping.json') + ' | sha256sum --check --status',
        'tar -xzf analysis_payload.tar.gz', 'source /cvmfs/cms.cern.ch/cmsset_default.sh',
        'export SCRAM_ARCH=' + shlex.quote(old['scram_arch']), 'cd ' + shlex.quote(old['cmssw_base']),
        'response_runtime=$(scram runtime -sh)', 'eval "$response_runtime"', 'cd "$response_start"',
        'exec python3 grouped_oomc_worker.py group "$1"', '']))
    (stage / 'inputs.tsv').write_text(''.join(str(i) + '\n' for i in range(group['job_count'])))
    (stage / 'jobs.sub').write_text(f'''universe = vanilla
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
request_cpus = 1
request_memory = 2000MB
request_disk = 8000MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "workday"
+JobBatchName = "{tag}"
+EECJetResponseOOMC = "{tag}"
+EECJetResponseSourceHash = "{group['source_list_sha256']}"
+EECJetResponseCatalogHash = "{group['source_catalog_sha256']}"
+EECJetResponseInput = $(input_index)
max_retries = 1
success_exit_code = 0
notification = Never
queue input_index from {target}/inputs.tsv
''')
    executable(stage / 'submit.py', SUBMIT)
    executable(stage / 'submit.sh', '#!/bin/bash\nset -euo pipefail\nexec python3 ' + shlex.quote(str(target / 'submit.py')) + '\n')
    executable(stage / 'status.sh', '#!/bin/bash\nset -euo pipefail\nexec condor_q -constraint ' + shlex.quote('EECJetResponseOOMC == "' + tag + '"') + ' "$@"\n')
    (stage / 'README.md').write_text(f'''# OO R4 matched jet response: {tag}

The original jetResponse cards have MatchJets 0 and fill QA but no jetPtClosure.
This supplement changes only MatchJets to 1 in two new cards: integrated and
centrality split (-1,0,30,50,90,100). R4 WTA, report 40–160 GeV; native jets are
kept from 40 to 5020 GeV. The frozen original executable is reused byte-for-byte.

{group['job_count']} independent jobs, one input and both cards per job;
{group['analysis_tasks']} analyses, {group['source_entries']:,} source events.
No 100-job application throttle. No mixing files are required for jet response.
The original grouped OO and pp productions remain independent.

Controls: {target}
Outputs: {output}
Original archive SHA256: {original_digest}
Executable SHA256: {manifest['executable_sha256']}

All workers check frozen input identity, exact cards, event coverage, finite
histograms, matched-response dimensionality/centrality, and equality of closure
and selected-jet entries. Smoke validation additionally requires nonzero entries.
Each card publishes checksum-verified ROOT output and a canonical PASS receipt.
Retries verify and reuse completed cards. Merge canonical receipts only.

Resources: one CPU, 2000 MB RAM, 8000 MB disk; workday (8 hours), one retry.
Both cards run sequentially per input. See validation/ for measured smoke tests.
Submit once: ./submit.sh. Status: ./status.sh -nobatch.
Full-file execution success does not establish physics closure; generator weights
remain at the original Run-3 unity policy. See manifest.json for limitations.
''')
    print(json.dumps(dict(status='PREPARED_PENDING_VALIDATION',stage=str(stage),target=str(target),output=str(output),jobs=group['job_count'])), flush=True)


def install(stage):
    group = json.loads((stage / 'grouping.json').read_text())
    manifest = json.loads((stage / 'manifest.json').read_text())
    if manifest != json.loads((stage / 'analysis/campaign.json').read_text()):
        raise ValueError('External/runtime manifest mismatch')
    for name, wanted in [('analysis_payload.tar.gz', group['archive_sha256']),
                         ('grouped_oomc_worker.py', group['driver_sha256']),
                         ('analysis/campaign.json', group['analysis_manifest_sha256'])]:
        if sha256(stage / name) != wanted:
            raise ValueError('Frozen input changed: ' + name)
    if (stage / 'inputs.tsv').read_text().splitlines() != list(map(str, range(group['job_count']))):
        raise ValueError('Input coverage differs')
    report = json.loads((stage / 'validation/group_smoke.json').read_text())
    if (report['status'] != 'PASS' or report['smoke_events'] != manifest['inputs'][report['source_index']]['entries']
            or report['group_manifest_sha256'] != sha256(stage / 'grouping.json')
            or [r['card_id'] for r in report['cards']] != group['configuration_ids']
            or any(r['status'] != 'PASS' for r in report['cards'])):
        raise ValueError('Full-file grouped smoke missing or stale')
    for row in report['cards']:
        cid = row['card_id']
        log = stage / 'validation' / (cid + '.log')
        if sha256(log) != row['log_sha256']:
            raise ValueError('Matched-response smoke log changed')
        evidence = [json.loads(line.split(' ', 1)[1]) for line in log.read_text().splitlines()
                    if line.startswith('MATCHED_JET_RESPONSE_VALIDATION ')]
        expected_edges = [float(x) for c in manifest['configurations'] if c['id'] == cid
                          for x in c['settings']['CentralityBinEdges']]
        if (len(evidence) != 1 or evidence[0]['status'] != 'PASS'
                or evidence[0]['closure_entries'] <= 0
                or evidence[0]['closure_entries'] != evidence[0]['inclusive_jet_entries']
                or evidence[0]['centrality_edges'] != expected_edges):
            raise ValueError('Missing or invalid matched-response validation evidence')
    target = Path(group['production_root'])
    target.mkdir(parents=True, exist_ok=False)
    (target / 'logs').mkdir()
    names = ['analysis_payload.tar.gz','grouped_oomc_worker.py','grouping.json','manifest.json','archive.sha256',
             'run_job.sh','inputs.tsv','jobs.sub','submit.py','submit.sh','status.sh','README.md']
    for name in names:
        shutil.copy2(stage / name, target / name)
    shutil.copytree(stage / 'validation', target / 'validation')
    result = subprocess.run(['condor_submit','-dry-run',str(stage / 'dryrun.ads'),'jobs.sub'],
                            cwd=target, capture_output=True, text=True)
    (target / 'validation/submit_check.log').write_text(result.stdout + result.stderr)
    result.check_returncode()
    ads = (stage / 'dryrun.ads').read_text()
    if list(map(int, re.findall(r'^ProcId\s*=\s*(\d+)\s*$', ads, re.M))) != list(range(group['job_count'])):
        raise ValueError('Dry-run job coverage differs')
    if not re.search(r'^OnExitRemove\s*=.*NumJobCompletions', ads, re.M):
        raise ValueError('Bounded retry policy missing')
    if any(key in (target / 'jobs.sub').read_text().lower() for key in ('stream_output','stream_error')):
        raise ValueError('Unsupported streaming flag')
    write_json(target / 'validation/submission_validation.json', dict(status='PASS',jobs=group['job_count'],application_throttle=False,max_retries=1))
    write_json(target / 'control_sha256.json', {name: sha256(target / name) for name in names})
    output = Path(group['output_root'])
    output.mkdir(parents=True, exist_ok=False)
    (output / 'grouped').mkdir()
    for name in ('grouping.json','manifest.json','README.md'):
        shutil.copy2(target / name, output / name)
    print(json.dumps(dict(status='INSTALLED_AND_VALIDATED',target=str(target),output=str(output),jobs=group['job_count'])), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', type=Path, required=True)
    parser.add_argument('--install', action='store_true')
    args = parser.parse_args()
    install(args.stage.absolute()) if args.install else prepare(args.stage.absolute())
