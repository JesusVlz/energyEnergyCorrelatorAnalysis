#!/usr/bin/env python3
"""Prepare an isolated, audited continuation of the frozen November OO MC run."""
import argparse
import copy
import datetime as dt
import hashlib
import json
from pathlib import Path
import shlex
import shutil
import subprocess
import tarfile

REPO = Path(__file__).resolve().parents[1]
DEFAULT_PARENT = Path('/afs/cern.ch/user/j/jvelazqu/condor/production/OOMC/new_mc')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def write(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2) + '\n')


def url(path):
    return 'root://eosuser.cern.ch/' + str(path)


def prepare(args):
    parent = args.parent.resolve()
    group_dir = (args.grouping_dir or parent).resolve()
    stage = args.stage.resolve()
    stage.mkdir(parents=True, exist_ok=False)
    original = json.loads((parent / 'manifest.json').read_text())
    grouping = json.loads((group_dir / 'grouping.json').read_text())
    if sha(group_dir / 'analysis_payload.tar.gz') != grouping['archive_sha256']:
        raise ValueError('Original archive checksum differs')
    with tarfile.open(group_dir / 'analysis_payload.tar.gz') as archive:
        archive.extractall(stage, filter='data')
    runtime = stage / 'analysis'
    if sha(runtime / 'campaign.json') != grouping['analysis_manifest_sha256']:
        raise ValueError('Original runtime manifest differs')
    if json.loads((runtime / 'campaign.json').read_text()) != original:
        raise ValueError('Original manifests differ')
    changes = {}
    for relative, digest in original['runtime_sha256'].items():
        if sha(runtime / relative) != digest:
            raise ValueError('Original runtime differs: ' + relative)
    for relative in args.runtime_files:
        if relative not in original['runtime_sha256'] or Path(relative).is_absolute() or '..' in Path(relative).parts:
            raise ValueError('Runtime replacement is not an original frozen file: ' + relative)
        source = args.optimized.resolve() / relative
        if not source.is_file():
            raise ValueError('Missing optimized runtime: ' + relative)
        changes[relative] = {'old_sha256': sha(runtime / relative),
                             'new_sha256': sha(source),
                             'reason': args.optimization_reason}
        shutil.copy2(source, runtime / relative)
    tag = args.tag or dt.datetime.now(dt.timezone.utc).strftime('oomc_fast_%Y%m%d_%H%M%S')
    target = args.target_parent.resolve() / tag
    output = Path(original['output_root']).parent / tag
    if target.exists() or output.exists():
        raise ValueError('Destination already exists')
    manifest = copy.deepcopy(original)
    manifest.update(tag=tag, production_root=str(target), output_root=str(output),
                    created_at=dt.datetime.now(dt.timezone.utc).isoformat(),
                    original_campaign=original['tag'], original_archive_sha256=grouping['archive_sha256'])
    for config in manifest['configurations']:
        config['output_url'] = url(output / config['id'])
    for relative, change in changes.items():
        manifest['runtime_sha256'][relative] = change['new_sha256']
        if relative in manifest['source_sha256']:
            manifest['source_sha256'][relative] = change['new_sha256']
    manifest['limitations'] = [line for line in original['limitations']
                               if not line.startswith(('All 32 executions', 'Seven days'))]
    manifest['limitations'] += [
        'Only unfinished tasks are computed; original PASS artifacts retain their original provenance.',
        'Covariance contents, errors and entries are preserved; zero-only sparse allocations can differ.',
        'At most four independent configurations share one input cache; no application concurrency cap.',
        'The tomorrow job flavour is a 24-hour ceiling, not an ETA.']
    manifest['continuation_changes'] = changes
    write(runtime / 'campaign.json', manifest)
    write(stage / 'manifest.json', manifest)
    shutil.copy2(parent / 'manifest.json', stage / 'original_manifest.json')
    shutil.copy2(group_dir / 'grouping.json', stage / 'original_grouping.json')
    shutil.copy2(REPO / 'condor/fast_oomc_worker.py', stage / 'fast_oomc_worker.py')
    # The worker and reuse audit need the exact original receipt validator/cache code.
    shutil.copy2(group_dir / 'grouped_oomc_worker.py', stage / 'grouped_oomc_worker.py')
    (stage / 'validation').mkdir()
    for evidence in args.evidence:
        shutil.copy2(evidence, stage / 'validation' / evidence.name)
    with tarfile.open(stage / 'analysis_payload.tar.gz', 'w:gz', compresslevel=6) as archive:
        archive.add(runtime, arcname='analysis')
    archive_sha = sha(stage / 'analysis_payload.tar.gz')
    (stage / 'archive.sha256').write_text(archive_sha + '  analysis_payload.tar.gz\n')
    plan = dict(schema_version=1, tag=tag, production_root=str(target), output_root=str(output),
                parent_cluster=args.parent_cluster, parent_production=str(parent),
                parent_grouping_production=str(group_dir), parent_campaign=original['tag'],
                parent_grouping_tag=grouping['tag'],
                worker_sha256=sha(stage / 'fast_oomc_worker.py'),
                analysis_manifest_sha256=sha(runtime / 'campaign.json'),
                original_manifest={'path': 'original_manifest.json', 'sha256': sha(stage / 'original_manifest.json')},
                original_grouping={'path': 'original_grouping.json', 'sha256': sha(stage / 'original_grouping.json')},
                runtime_changes=changes, old_workers_quiesced=False,
                archive_sha256=archive_sha, bundle_output_url=url(output / 'continuation'),
                optimization_evidence=[{'path': str(f.relative_to(stage)), 'sha256': sha(f)}
                                       for f in sorted((stage / 'validation').iterdir()) if f.is_file()],
                tasks=[], jobs=[])
    # Initial smoke plan exercises each producer with the same physical event namespace.
    smoke_cards = args.smoke_cards.split(',')
    if not 1 <= len(smoke_cards) <= 4 or len(set(smoke_cards)) != len(smoke_cards):
        raise ValueError('Choose one to four distinct smoke cards')
    if not set(smoke_cards) <= {c['id'] for c in original['configurations'] if c['submit_enabled']}:
        raise ValueError('Unknown or nonrunnable smoke card')
    for number, card in enumerate(smoke_cards):
        plan['tasks'].append({'task_id': number, 'input_index': args.smoke_input, 'card_id': card})
    plan['jobs'] = [{'job_id': 0, 'task_ids': list(range(len(smoke_cards)))}]
    plan['required_smoke_cards'] = smoke_cards
    write(stage / 'continuation.json', plan)
    print(json.dumps({'status': 'PREPARED_FOR_SMOKE', 'stage': str(stage), 'tag': tag,
                      'target': str(target), 'archive_sha256': archive_sha}, indent=2))


def finalize(args):
    stage = args.stage.resolve()
    plan = json.loads((stage / 'continuation.json').read_text())
    manifest = json.loads((stage / 'manifest.json').read_text())
    audit = json.loads(args.audit.read_text())
    smoke = json.loads((stage / 'validation/worker_smoke.json').read_text())
    if (smoke.get('status') != 'PASS' or smoke.get('smoke_events', 0) <= 0
            or {t.get('card_id') for t in smoke.get('tasks', [])} != set(plan['required_smoke_cards'])
            or any(t.get('status') != 'PASS' for t in smoke['tasks'])):
        raise ValueError('Required producer smoke validation is missing or failed')
    if smoke.get('worker_sha256') != plan['worker_sha256'] or smoke.get('archive_sha256') != plan['archive_sha256']:
        raise ValueError('Smoke validation does not bind this worker/archive')
    # The stopped queue is checked live, not inferred from an earlier cancellation request.
    constraint = ('ClusterId == %d || EECNewOOMC == %s || EECNewOOMC == %s || EECOriginalOOMC == %s || EECJetResponseOOMC == %s') % (
        plan['parent_cluster'], json.dumps(plan['parent_grouping_tag']),
        json.dumps(plan['parent_campaign']), json.dumps(plan['parent_campaign']), json.dumps(plan['parent_campaign']))
    pending = subprocess.run(['condor_q', '-constraint', constraint, '-json'],
                             capture_output=True, text=True, check=True)
    if json.loads(pending.stdout.strip() or '[]'):
        raise ValueError('Original workers still present; do not duplicate their work')
    if audit.get('original_manifest_sha256') != plan['original_manifest']['sha256']:
        raise ValueError('Reuse audit does not match the parent manifest')
    if audit.get('archive_sha256') != json.loads((stage / 'original_grouping.json').read_text())['archive_sha256']:
        raise ValueError('Reuse audit archive mismatch')
    if audit.get('status') not in ('PASS', 'PASS_WITH_DEFERRED_CHECKS'):
        raise ValueError('Reuse audit is not complete and PASS')
    if any(t.get('status') not in ('PASS', 'DEFERRED') for t in audit['tasks']):
        raise ValueError('Unresolved reuse verification failures')
    # A slow storage read must not hold up independent work. Deferred tasks are
    # scheduled normally; the worker verifies and reuses their original receipt.
    selected = set(args.cards.split(',')) if args.cards else {c['id'] for c in manifest['configurations'] if c['submit_enabled']}
    if not selected <= {c['id'] for c in manifest['configurations'] if c['submit_enabled']}:
        raise ValueError('Unknown or nonrunnable selected card')
    old = [t for t in audit['tasks'] if t.get('status') == 'PASS' and t['card_id'] in selected]
    reused = {(t['index'], t['card_id']): t for t in old}
    if len(reused) != len(old):
        raise ValueError('Duplicate audited result')
    configs = [c for c in manifest['configurations'] if c['id'] in selected]
    allowed = {(i, c['id']) for i in range(len(manifest['inputs'])) for c in configs}
    if set(reused) - allowed:
        raise ValueError('Unexpected reused task')
    tasks, jobs = [], []
    # Schedule the formerly delayed cone/response products early. Each task remains full-input.
    def priority(config):
        cid = config['id']
        return (0 if config['producer'] == 'folded' else 1 if config['producer'] == 'native' and not config.get('donors') else
                2 if config['producer'] == 'pairs' else 3, cid)
    configs.sort(key=priority)
    for index in range(len(manifest['inputs'])):
        remaining = []
        pair_tasks = []
        mixing_tasks = []
        for config in configs:
            if (index, config['id']) in reused:
                continue
            task_id = len(tasks)
            tasks.append({'task_id': task_id, 'input_index': index, 'card_id': config['id']})
            (pair_tasks if config['producer'] == 'pairs' else mixing_tasks if config.get('donors') else remaining).append(task_id)
        for start in range(0, len(remaining), 4):
            jobs.append({'job_id': len(jobs), 'task_ids': remaining[start:start + 4]})
        # Export JSON intermediates can occupy ~9 GB for a large forest. Separate
        # pair tasks also bound disk use when a failed task retains diagnostics.
        for task_id in pair_tasks:
            jobs.append({'job_id': len(jobs), 'task_ids': [task_id]})
        # OO mixing remains expensive after covariance optimization. Isolate each
        # card to maximize parallelism and keep full-file jobs within their lifetime.
        for task_id in mixing_tasks:
            jobs.append({'job_id': len(jobs), 'task_ids': [task_id]})
    by_id = {t['task_id']: t for t in tasks}
    by_card = {c['id']: c for c in configs}
    for job in jobs:
        kinds = [by_card[by_id[t]['card_id']] for t in job['task_ids']]
        pair_job = any(c['producer'] == 'pairs' for c in kinds)
        job.update(memory_mb=args.pair_memory if pair_job else args.memory,
                   disk_mb=args.pair_disk if pair_job else args.disk,
                   flavour='tomorrow')
    plan.update(old_workers_quiesced=True, tasks=tasks, jobs=jobs, reused_tasks=len(reused),
                selected_card_ids=sorted(selected),
                deferred_original_checks=[{'index': t['index'], 'card_id': t['card_id']} for t in audit['tasks'] if t.get('status') == 'DEFERRED'],
                expected_analysis_tasks=len(allowed),
                snapshot_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                reuse_audit={'path': 'reuse_audit.json', 'sha256': sha(args.audit)})
    shutil.copy2(args.audit, stage / 'reuse_audit.json')
    write(stage / 'continuation.json', plan)
    target = Path(plan['production_root'])
    (stage / 'jobs.tsv').write_text(''.join('%s %s %s %s\n' % (j['job_id'], j['memory_mb'], j['disk_mb'], j['flavour']) for j in jobs))
    controls = ['analysis_payload.tar.gz', 'fast_oomc_worker.py', 'grouped_oomc_worker.py',
                'continuation.json', 'original_manifest.json', 'original_grouping.json', 'reuse_audit.json']
    controls += [e['path'] for e in plan['optimization_evidence']]
    # Keep validation paths in the transferred sandbox rather than flattening them.
    archive_controls = stage / 'controls.tar.gz'
    with tarfile.open(archive_controls, 'w:gz') as archive:
        for name in controls[1:]:
            archive.add(stage / name, arcname=name)
    run = '\n'.join([
        '#!/bin/bash', 'set -eo pipefail',
        'export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1',
        'oomc_start="$PWD"',
        'echo ' + shlex.quote(plan['archive_sha256'] + '  analysis_payload.tar.gz') + ' | sha256sum --check --status',
        'echo ' + shlex.quote(sha(archive_controls) + '  controls.tar.gz') + ' | sha256sum --check --status',
        'tar -xzf controls.tar.gz', 'tar -xzf analysis_payload.tar.gz',
        'source /cvmfs/cms.cern.ch/cmsset_default.sh', 'export SCRAM_ARCH=' + manifest['scram_arch'],
        'cd ' + shlex.quote(manifest['cmssw_base']), 'oomc_runtime=$(scram runtime -sh)',
        'eval "$oomc_runtime"', 'cd "$oomc_start"',
        'exec python3 fast_oomc_worker.py "$1" --plan continuation.json --analysis analysis --archive-sha256 ' + plan['archive_sha256'], ''])
    (stage / 'run_job.sh').write_text(run)
    (stage / 'run_job.sh').chmod(0o755)
    (stage / 'jobs.sub').write_text(f'''universe = vanilla
initialdir = {target}
executable = {target}/run_job.sh
arguments = $(job_id)
log = {target}/logs/workers.log
output = {target}/logs/job.$(job_id).$(ClusterId).$(ProcId).out
error = {target}/logs/job.$(job_id).$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {target}/analysis_payload.tar.gz,{target}/controls.tar.gz
transfer_output_files = ""
request_cpus = 1
request_memory = $(memory_mb)MB
request_disk = $(disk_mb)MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "$(flavour)"
+JobBatchName = "{plan['tag']}"
+EECFastOOMC = "{plan['tag']}"
+EECFastOOMCParent = {plan['parent_cluster']}
+EECFastOOMCBundle = $(job_id)
+EECNewOOMC = "{plan['tag']}"
+EECNewOOMCSourceHash = "{manifest['source_list_sha256']}"
+EECNewOOMCCatalogHash = "{manifest['source_catalog_sha256']}"
max_retries = 2
success_exit_code = 0
notification = Never
queue job_id,memory_mb,disk_mb,flavour from {target}/jobs.tsv
''')
    write(stage / 'completion_plan.json', {
        'tag': plan['tag'], 'expected_tasks': len(allowed),
        'original_products': old,
        'new_products': [dict(t, receipt_url=next(c for c in configs if c['id'] == t['card_id'])['output_url'] + '/job%05d.run.json' % t['input_index']) for t in tasks],
        'selection_rule': 'Use precisely one PASS receipt per card/input. Original artifacts retain original provenance; optimized results retain new provenance.'})
    (stage / 'README.txt').write_text(
        f"Optimized continuation {plan['tag']} of cluster {plan['parent_cluster']}.\n"
        f"Verified original PASS executions: {len(reused)}. Remaining executions: {len(tasks)} in {len(jobs)} bundles, maximum four per input.\n"
        "Exact cards, configured event coverage (including strict NH caps), corrections, A/B namespace and covariance retained.\n"
        "Pair-export tasks run alone to bound uncompressed JSON scratch use.\n"
        "1 CPU per job, resources by task type in jobs.tsv, tomorrow (24h ceiling). No application concurrency limit.\n"
        "completion_plan.json selects original and new receipts without double counting.\n"
        "Canonical per-card receipts checkpoint each completed analysis; failed bundles retry and verify prior artifacts.\n")
    print(json.dumps({'status': 'READY_TO_INSTALL', 'reused': len(reused), 'remaining': len(tasks),
                      'jobs': len(jobs), 'target': str(target)}, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--stage', type=Path, required=True)
    parser.add_argument('--parent', type=Path, default=DEFAULT_PARENT)
    parser.add_argument('--grouping-dir', type=Path)
    parser.add_argument('--parent-cluster', type=int)
    parser.add_argument('--target-parent', type=Path)
    parser.add_argument('--smoke-cards')
    parser.add_argument('--smoke-input', type=int, default=1)
    parser.add_argument('--cards', help='Selected runnable configuration IDs; omitted means all')
    parser.add_argument('--memory', type=int, default=3000)
    parser.add_argument('--disk', type=int, default=20000)
    parser.add_argument('--pair-memory', type=int, default=3000)
    parser.add_argument('--pair-disk', type=int, default=20000)
    parser.add_argument('--optimized', type=Path)
    parser.add_argument('--runtime-files', nargs='+', default=['src/EECAnalyzer.cxx', 'eecAnalysis'])
    parser.add_argument('--optimization-reason', default='Equivalent covariance accumulation: skip zero products, cache transformed coordinates, preserve entries')
    parser.add_argument('--tag')
    parser.add_argument('--evidence', type=Path, nargs='*', default=[])
    parser.add_argument('--finalize', action='store_true')
    parser.add_argument('--audit', type=Path)
    args = parser.parse_args()
    if args.finalize:
        if not args.audit:
            parser.error('--audit is required for finalize')
        finalize(args)
    else:
        if not all((args.optimized, args.parent_cluster, args.target_parent, args.smoke_cards)):
            parser.error('--optimized, --parent-cluster, --target-parent, --smoke-cards are required for prepare')
        prepare(args)


if __name__ == '__main__':
    main()
