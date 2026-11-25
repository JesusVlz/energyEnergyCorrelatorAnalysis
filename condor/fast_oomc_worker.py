#!/usr/bin/env python3
"""Run frozen OOMC card/file tasks in small bundles, retaining both runtime lineages.

The plan maps unique task_ids to (input_index, card_id), and job_ids to at most
four tasks for one input. New products use the new campaign's standard receipts;
old PASS products are referenced by a separate bundle record, never relabeled.
"""
import argparse
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import time
from types import SimpleNamespace
import uuid
import zlib


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_bound(record, directory):
    path = (directory / record['path']).resolve()
    require(sha256(path) == record['sha256'], 'Bound provenance file changed: ' + str(path))
    return json.loads(path.read_text())


def validate_plan(plan, original, current, grouping, *, smoke=False):
    """Reject changed physics, overlapping tasks, and undeclared runtime changes."""
    require(plan['schema_version'] == 1, 'Unsupported continuation plan schema')
    require(plan['tag'] == current['tag'] and current['tag'] != original['tag'], 'A distinct continuation campaign is required')
    require(current['output_root'] != original['output_root'], 'New output root must differ from original')
    for key in ('system', 'profile', 'sample_namespace', 'inputs', 'source_entries', 'source_list_sha256', 'source_catalog_sha256'):
        require(current.get(key) == original.get(key), 'Frozen campaign definition changed: ' + key)
    require(grouping.get('original_campaign', grouping['tag']) == original['tag'], 'Original grouping campaign differs')
    old_configs = {c['id']: c for c in original['configurations']}
    new_configs = {c['id']: c for c in current['configurations']}
    require(len(old_configs) == len(original['configurations']) and len(new_configs) == len(current['configurations']), 'Duplicate configuration ID')
    require(old_configs.keys() == new_configs.keys(), 'Configuration coverage changed')
    for name, old in old_configs.items():
        new = new_configs[name]
        require({k: v for k, v in old.items() if k != 'output_url'} == {k: v for k, v in new.items() if k != 'output_url'}, 'Frozen configuration changed: ' + name)
        require(new['output_url'] != old['output_url'], 'Configuration output overlaps original: ' + name)
        require(new['output_url'].endswith('/' + current['tag'] + '/' + name), 'Unexpected continuation output URL: ' + name)
    old_runtime, new_runtime = original['runtime_sha256'], current['runtime_sha256']
    changes = {p for p in old_runtime.keys() | new_runtime.keys() if old_runtime.get(p) != new_runtime.get(p)}
    require(changes == set(plan['runtime_changes']), 'Runtime changes are not fully declared')
    require('eecAnalysis' in changes, 'Continuation does not identify an optimized executable')
    for path in changes:
        row = plan['runtime_changes'][path]
        require(row.get('old_sha256') == old_runtime.get(path) and row.get('new_sha256') == new_runtime.get(path) and bool(row.get('reason')), 'Runtime change lineage differs: ' + path)
        require(not path.startswith(('cards/', 'trackCorrectionTables/', 'jetEnergyCorrections/', 'jetVetoMaps/')), 'Physics cards or correction payloads changed: ' + path)
    for path in ('condor/new_oomc_worker.py', 'condor/run3_mc_worker.py', 'condor/frozen_input.py'):
        require(old_runtime.get(path) == new_runtime.get(path), 'Frozen execution helper changed: ' + path)
    selected = selected_cards(plan, current)
    tasks = {}
    identities = set()
    for task in plan['tasks']:
        tid, index, card = task['task_id'], task['input_index'], task['card_id']
        require(type(tid) is int and tid >= 0 and tid not in tasks, 'Duplicate or invalid task_id')
        require(type(index) is int and 0 <= index < len(current['inputs']), 'Invalid input_index')
        require(card in selected, 'Task card is outside the selected runnable cards')
        require((index, card) not in identities, 'Duplicate canonical output writer')
        identities.add((index, card)); tasks[tid] = task
    assigned = []
    jobs = {}
    for job in plan['jobs']:
        jid, tids = job['job_id'], job['task_ids']
        require(type(jid) is int and jid >= 0 and jid not in jobs, 'Duplicate or invalid job_id')
        require(1 <= len(tids) <= 4 and len(set(tids)) == len(tids), 'Bundles require one to four unique tasks')
        require(all(t in tasks for t in tids), 'Bundle references unknown task')
        require(len({tasks[t]['input_index'] for t in tids}) == 1, 'Bundle mixes input files')
        require(smoke or len(tids) == 1 or not any(new_configs[tasks[t]['card_id']]['producer'] == 'pairs' for t in tids), 'Pair-export tasks require singleton production bundles')
        assigned.extend(tids); jobs[jid] = job
    require(len(assigned) == len(tasks) and set(assigned) == set(tasks), 'Tasks must be assigned exactly once')
    require(smoke or plan.get('old_workers_quiesced') is True, 'Old workers must be quiesced before production')
    require(plan['bundle_output_url'].endswith('/' + current['tag'] + '/continuation'), 'Unexpected bundle report URL')
    return tasks, jobs


def selected_cards(plan, manifest):
    runnable = {c['id'] for c in manifest['configurations'] if c['submit_enabled']}
    selected = plan.get('selected_card_ids', sorted(runnable))
    require(isinstance(selected, list) and selected and len(set(selected)) == len(selected)
            and set(selected) <= runnable, 'Invalid selected_card_ids')
    return set(selected)


def expected_roots(config):
    return ({'A.root', 'B.root'} if config['producer'] == 'folded' else
            {'pairs.native__reco.root', 'pairs.native__gen.root'} if config['producer'] == 'pairs' else {'raw.root'})


def setting_int(config, name, default=None):
    values = config.get('settings', {}).get(name)
    require(values is not None or default is not None, 'Missing frozen setting: ' + name)
    value = int(values[0]) if values is not None else default
    require(value >= 0, 'Negative event cap: ' + name)
    return value


def expected_processed(config, source_entries, smoke=0):
    per_file = smoke or setting_int(config, 'MaxEventsPerFile', 0)
    expected = min(source_entries, per_file) if per_file else source_entries
    if config['producer'] == 'strict':
        expected = min(expected, smoke or setting_int(config, 'OOClosureMaxSignalEvents'))
    return expected


def validate_receipt(receipt, config, index, manifest, manifest_sha, archive_sha, *, smoke=0):
    """Validate exact OO identity, frozen full/prefix coverage and publication shape.

    Strict benchmark source_entries describes its source file, while processed
    events follows its unchanged global signal cap. OO has no pp contract rows.
    """
    item = manifest['inputs'][index]
    fields = dict(campaign=manifest['tag'], card_id=config['id'], index=index, input=item,
                  archive_sha256=archive_sha, card_sha256=config['card_sha256'])
    identity = hashlib.sha256(json.dumps(fields, sort_keys=True).encode()).hexdigest()
    require(all(receipt.get(k) == v for k, v in fields.items()), 'Receipt identity fields differ')
    require(receipt.get('status') == 'PASS' and receipt.get('job_sha256') == identity, 'Receipt PASS identity differs')
    require(receipt.get('runtime_manifest_sha256') == manifest_sha, 'Receipt runtime manifest differs')
    require(receipt.get('smoke_events') == smoke and receipt.get('source_entries') == item['entries'], 'Receipt source/smoke coverage differs')
    producer = config['producer']
    require(producer in ('native', 'folded', 'pairs', 'strict'), 'Unsupported OO producer')
    expected = expected_processed(config, item['entries'], smoke)
    reports = receipt.get('validation', [])
    require(reports and all(isinstance(r.get('coverage'), dict) for r in reports), 'Missing OO native validation')
    counts = []
    for row in reports:
        coverage = row['coverage']; count = coverage.get('processed_events')
        require(type(count) in (int, float) and count > 0 and count == coverage.get('expected_events'), 'Incomplete validated event coverage')
        sources = coverage.get('source_entries', [])
        require(sources and all(type(n) is int and n > 0 for n in sources), 'Invalid coverage source counts')
        require(sum(sources) == (count if producer == 'folded' else item['entries']), 'Coverage source counts differ')
        counts.append(count)
    if producer == 'folded':
        require(len(reports) == 2 and {r.get('fold') for r in reports} == {'A', 'B'} and sum(counts) == expected, 'A/B folds do not cover the expected source')
    elif producer == 'pairs':
        require(len(reports) == 2 and {r.get('card_id') for r in reports} == {config['id'], config['paired_card']}
                and counts == [expected, expected], 'Paired populations do not cover the expected source')
    else:
        require(len(reports) == 1 and counts == [expected], 'Native source coverage differs')
    if producer == 'strict':
        coverage = reports[0]['coverage']
        signal_cap = smoke or setting_int(config, 'OOClosureMaxSignalEvents')
        pool_cap = setting_int(config, 'OOClosureMaxPoolEvents')
        if smoke: pool_cap = min(2000, pool_cap)
        pool_entries = sum(d['entries'] for d in config['donors'])
        globally_limited = min(item['entries'], signal_cap)
        per_file = smoke or setting_int(config, 'MaxEventsPerFile', 0)
        marks = int(pool_entries > pool_cap) + int(item['entries'] > globally_limited) + int(bool(per_file) and globally_limited > per_file)
        require(coverage.get('strict_global_event_cap') == signal_cap and coverage.get('expected_truncation_marks') == marks
                and coverage.get('signal_truncated') == (item['entries'] > expected), 'Strict cap/truncation accounting differs')
        ledger = coverage.get('ledgers', {})
        require(ledger.get('pool_entries') == pool_cap, 'Strict donor ledger coverage differs')
        require(all(type(ledger.get(k)) is int and ledger[k] >= 0 for k in ('selected_signals', 'matched_signals', 'matched_jets', 'contribution_rows')), 'Missing strict exposure ledgers')
        require(ledger['matched_signals'] <= ledger['selected_signals'] <= expected, 'Strict signal ledger exposure differs')
        require(coverage.get('histogram_entries', {}).get('inclusiveJet') == ledger['matched_jets'], 'Strict histogram/ledger jet exposure differs')
    if config.get('require_matched_jet_response'):
        require(producer == 'native', 'Matched response requires native producer')
        coverage = reports[0]['coverage']; matched = coverage.get('matched_jet_response', {})
        require(matched.get('status') == 'PASS' and matched.get('dimensions') == 7 and matched.get('centrality_axis') == 3, 'Missing matched jet response validation')
        require(matched.get('centrality_edges') == [float(x) for x in config['settings']['CentralityBinEdges']], 'Matched response centrality edges differ')
        closure = matched.get('closure_entries')
        require(type(closure) is int and closure >= 0 and closure == matched.get('inclusive_jet_entries')
                and closure == coverage.get('histogram_entries', {}).get('jetPtClosure')
                and closure == coverage.get('histogram_entries', {}).get('inclusiveJet'), 'Matched response exposure differs')
    artifacts = receipt.get('artifacts', [])
    if smoke:
        require(not artifacts, 'Smoke validation unexpectedly contains published artifacts')
        return artifacts
    names = expected_roots(config) | {'artifacts.tar.gz'}
    require(len(artifacts) == len(names) and {a['name'] for a in artifacts} == names, 'Incomplete or duplicated artifact set')
    prefix = config['output_url'] + '/job%05d/attempt_' % index
    attempts = set()
    for artifact in artifacts:
        require(artifact['url'].startswith(prefix), 'Artifact belongs to another task')
        suffix = artifact['url'][len(prefix):]
        require(re.fullmatch(r'[a-f0-9]{32}/' + re.escape(artifact['name']), suffix), 'Invalid artifact attempt/name')
        attempts.add(suffix.split('/')[0])
        require(type(artifact['size_bytes']) is int and artifact['size_bytes'] > 0
                and re.fullmatch('[a-f0-9]{64}', artifact['sha256']), 'Invalid artifact size/digest')
    require(len(attempts) == 1, 'Artifacts mix publication attempts')
    return artifacts


class SharedInputError(RuntimeError):
    pass


class InputCache:
    """Private checksum-verified cache, using the frozen staging implementation."""
    def __init__(self, path, check, download):
        self.path = Path(path).resolve(); self.path.mkdir(parents=True, exist_ok=True)
        self.check, self.download = check, download

    def stage(self, record, destination):
        try:
            key = hashlib.sha256(json.dumps(record, sort_keys=True).encode()).hexdigest()
            cached, proof = self.path / (key + '.root'), self.path / (key + '.json')
            before = self.check(record['url'], record)
            if cached.exists() or proof.exists():
                require(cached.is_file() and proof.is_file(), 'Incomplete private input cache')
                saved = json.loads(proof.read_text())
                require(saved['input'] == record and cached.stat().st_size == record['size_bytes'] and sha256(cached) == saved['sha256'], 'Private input cache differs')
                print('CACHE_REUSE', record['url'], flush=True)
            else:
                temporary = self.path / (key + '.' + uuid.uuid4().hex + '.partial')
                try:
                    self.download(record, temporary)
                    require(temporary.stat().st_size == record['size_bytes'], 'Staged input size differs')
                    saved = dict(input=record, sha256=sha256(temporary), created_utc=now())
                    temporary.chmod(0o444); temporary.replace(cached)
                    proof.write_text(json.dumps(saved, sort_keys=True) + '\n'); proof.chmod(0o444)
                finally:
                    if temporary.exists(): temporary.unlink()
                print('CACHE_STAGED', record['url'], flush=True)
            after = self.check(record['url'], record)
            require(before == after, 'Remote input changed while using cache')
            Path(destination).symlink_to(cached)
            return dict(before=before, after=after)
        except Exception as error:
            raise SharedInputError(str(error)) from error


def original_checkpoint(worker, original, original_sha, grouping, task, destination):
    """Return verified original products, or None only for a definite missing receipt."""
    config = next(c for c in original['configurations'] if c['id'] == task['card_id'])
    index = task['input_index']; item = original['inputs'][index]
    prefix = config['output_url'] + '/job%05d' % index
    url = prefix + '.run.json'
    if not worker.remote_exists(url):
        return None
    destination.mkdir(parents=True, exist_ok=False)
    path = destination / 'original.run.json'; worker.copy(url, path)
    receipt = json.loads(path.read_text())
    fields = dict(campaign=original['tag'], card_id=config['id'], index=index, input=item,
                  archive_sha256=grouping['archive_sha256'], card_sha256=config['card_sha256'])
    identity = hashlib.sha256(json.dumps(fields, sort_keys=True).encode()).hexdigest()
    require(all(receipt.get(k) == v for k, v in fields.items()), 'Original receipt identity fields differ')
    validate_receipt(receipt, config, index, original, original_sha, grouping['archive_sha256'])
    for i, entry in enumerate(receipt['artifacts']):
        require(entry['url'].startswith(prefix + '/attempt_'), 'Original artifact lies outside its task')
        require(re.fullmatch('[a-f0-9]{64}', entry['sha256']) and entry['size_bytes'] > 0, 'Invalid original artifact digest or size')
        target = destination / ('verified%d' % i); worker.copy(entry['url'], target)
        require(target.stat().st_size == entry['size_bytes'] and sha256(target) == entry['sha256'], 'Original artifact differs from receipt')
        target.unlink()
    return dict(status='PASS', outcome='REUSED_ORIGINAL', receipt_url=url, receipt_sha256=sha256(path),
                job_sha256=receipt['job_sha256'], source_entries=receipt['source_entries'], artifacts=receipt['artifacts'],
                producer_campaign=original['tag'], producer_archive_sha256=grouping['archive_sha256'],
                producer_manifest_sha256=original_sha, producer_executable_sha256=original['runtime_sha256']['eecAnalysis'])


def card_process(args):
    plan_path = Path(args.plan).resolve(); plan = json.loads(plan_path.read_text())
    original = read_bound(plan['original_manifest'], plan_path.parent)
    grouping = read_bound(plan['original_grouping'], plan_path.parent)
    task = next(t for t in plan['tasks'] if t['task_id'] == args.identifier)
    base = Path.cwd(); sys.path.insert(0, str(base / 'condor'))
    import new_oomc_worker as worker
    from frozen_input import check_source_identity
    current = json.loads((base / 'campaign.json').read_text())
    config = next(c for c in current['configurations'] if c['id'] == task['card_id'])
    work = Path(args.work).resolve()
    new_url = config['output_url'] + '/job%05d.run.json' % task['input_index']
    try:
        # A resumed new task takes precedence; its frozen helper verifies every product.
        row = None
        if args.verify_reuse_only or (not args.smoke and not worker.remote_exists(new_url)):
            row = original_checkpoint(worker, original, plan['original_manifest']['sha256'], grouping, task, work / 'original')
        require(not args.verify_reuse_only or row is not None, 'No original PASS checkpoint available to verify')
        if row is None:
            cache = InputCache(args.cache, check_source_identity, worker.stage)
            worker.stage = cache.stage
            native_work = work / 'native'
            worker.run(SimpleNamespace(card_id=task['card_id'], index=task['input_index'],
                archive_sha256=args.archive_sha256, smoke=args.smoke, work=str(native_work), cache=None))
            receipt = native_work / ('local_validation.json' if args.smoke else ('previous.json' if (native_work / 'previous.json').exists() else 'result.run.json'))
            saved = json.loads(receipt.read_text())
            validate_receipt(saved, config, task['input_index'], current, sha256(base / 'campaign.json'), args.archive_sha256, smoke=args.smoke)
            row = dict(status='PASS', outcome='SMOKE' if args.smoke else ('REUSED_CONTINUATION' if receipt.name == 'previous.json' else 'PRODUCED'),
                receipt_url=None if args.smoke else new_url, receipt_sha256=sha256(receipt), job_sha256=saved['job_sha256'],
                source_entries=saved['source_entries'], artifacts=saved.get('artifacts', []), producer_campaign=current['tag'],
                producer_archive_sha256=args.archive_sha256, producer_manifest_sha256=sha256(base / 'campaign.json'),
                producer_executable_sha256=current['runtime_sha256']['eecAnalysis'])
        row.update(task_id=task['task_id'], input_index=task['input_index'], card_id=task['card_id'], validated_utc=now())
        work.mkdir(parents=True, exist_ok=True)
        (work / 'task_result.json').write_text(json.dumps(row, indent=2) + '\n')
        return 0
    except Exception as error:
        print('CARD_ERROR', type(error).__name__, str(error), flush=True)
        for log in sorted(work.rglob('*.log')):
            print('FAILED_NATIVE_LOG', log, flush=True)
            print(''.join(log.read_text(errors='replace').splitlines(keepends=True)[-60:]), flush=True)
        return 86 if isinstance(error, SharedInputError) else 1


def upload(path, url, helpers):
    subprocess.run(['xrdcp', '--retry', '3', '--cksum', 'adler32', '--posc', str(path), url], check=True)
    host, remote_path = helpers.xrd_path(url)
    remote = subprocess.run(['xrdfs', host, 'query', 'checksum', remote_path], capture_output=True, text=True, check=True)
    value = 1
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''): value = zlib.adler32(block, value)
    require(remote.stdout.split()[-1].lower().lstrip('0') == ('%08x' % (value & 0xffffffff)).lstrip('0'), 'Bundle upload checksum differs')


def product_identity(report):
    return [(r['task_id'], r['receipt_url'], r['receipt_sha256'], r['job_sha256']) for r in report['tasks']]


def publish(report, work, plan, helpers):
    prefix = plan['bundle_output_url'] + '/job%05d' % report['job_id']
    destination = prefix + '/attempt_' + uuid.uuid4().hex
    host, directory = helpers.xrd_path(destination)
    subprocess.run(['xrdfs', host, 'mkdir', '-p', directory], check=True)
    bundle = work / 'logs.tar.gz'
    with tarfile.open(bundle, 'w:gz', compresslevel=1) as archive:
        archive.add(work / 'logs', arcname='logs')
        archive.add(work / 'task_results', arcname='task_results')
    upload(bundle, destination + '/logs.tar.gz', helpers)
    report['log_artifact'] = dict(url=destination + '/logs.tar.gz', sha256=sha256(bundle), size_bytes=bundle.stat().st_size)
    path = work / 'bundle_result.json'; path.write_text(json.dumps(report, indent=2) + '\n')
    upload(path, destination + '/run.json', helpers)
    if report['status'] == 'PASS':
        canonical = prefix + '.run.json'
        if helpers.remote_exists(canonical):
            previous = work / 'previous_bundle.json'; helpers.copy(canonical, previous)
            old = json.loads(previous.read_text())
            require(old.get('status') == 'PASS' and old.get('plan_sha256') == report['plan_sha256'] and product_identity(old) == product_identity(report), 'Conflicting bundle receipt')
        else:
            upload(path, canonical, helpers)
            previous = work / 'bundle_readback.json'; helpers.copy(canonical, previous)
            require(previous.read_bytes() == path.read_bytes(), 'Bundle receipt readback differs')
        print('CONTINUATION_SUCCESS', canonical, flush=True)
    else:
        print('CONTINUATION_FAILED_REPORT', destination + '/run.json', flush=True)


def bundle_process(args):
    plan_path = Path(args.plan).resolve(); plan = json.loads(plan_path.read_text())
    analysis = Path(args.analysis).resolve(); current = json.loads((analysis / 'campaign.json').read_text())
    require(not plan.get('archive_sha256') or args.archive_sha256 == plan['archive_sha256'], 'Continuation archive identity differs')
    require(sha256(__file__) == plan['worker_sha256'], 'Continuation worker changed')
    require(sha256(analysis / 'campaign.json') == plan['analysis_manifest_sha256'], 'Continuation manifest changed')
    original = read_bound(plan['original_manifest'], plan_path.parent)
    grouping = read_bound(plan['original_grouping'], plan_path.parent)
    require(plan['original_manifest']['sha256'] == grouping['analysis_manifest_sha256'], 'Original grouping/manifest binding differs')
    tasks, jobs = validate_plan(plan, original, current, grouping, smoke=bool(args.smoke or args.verify_reuse_only))
    require(args.identifier in jobs, 'Unknown bundle job_id')
    for relative, digest in current['runtime_sha256'].items():
        require(sha256(analysis / relative) == digest, 'Frozen runtime changed: ' + relative)
    evidence = []
    for item in plan.get('optimization_evidence', []):
        path = (plan_path.parent / item['path']).resolve()
        require(sha256(path) == item['sha256'], 'Optimization evidence changed')
        evidence.append(item)
    selected = jobs[args.identifier]['task_ids']
    if args.cards:
        require(args.smoke > 0 or args.verify_reuse_only, '--cards is only valid for nonpublishing checks')
        cards = args.cards.split(',')
        require(len(cards) == len(set(cards)) and set(cards) <= {tasks[t]['card_id'] for t in selected}, 'Unknown or duplicated smoke card')
        selected = [t for t in selected if tasks[t]['card_id'] in cards]
    work = Path(args.work or 'continuation_job').resolve(); work.mkdir(parents=True, exist_ok=False)
    for folder in ('logs', 'task_results', 'input_cache'): (work / folder).mkdir()
    report = dict(status='RUNNING', job_id=args.identifier, campaign=current['tag'], started_utc=now(), smoke_events=args.smoke,
        plan_sha256=sha256(plan_path), worker_sha256=sha256(__file__), archive_sha256=args.archive_sha256,
        analysis_manifest_sha256=plan['analysis_manifest_sha256'], original_manifest_sha256=plan['original_manifest']['sha256'],
        original_archive_sha256=grouping['archive_sha256'], optimization_evidence=evidence, verify_reuse_only=args.verify_reuse_only, expected_tasks=len(selected), tasks=[])
    def save(): (work / 'bundle_result.json').write_text(json.dumps(report, indent=2) + '\n')
    save()
    for tid in selected:
        task = tasks[tid]; home = work / ('task%05d' % tid)
        shutil.copytree(analysis, home / 'analysis')
        command = [sys.executable, str(Path(__file__).resolve()), str(tid), '--card-process', '--plan', str(plan_path),
            '--archive-sha256', args.archive_sha256, '--work', str(home / 'work'), '--cache', str(work / 'input_cache'), '--smoke', str(args.smoke)]
        if args.verify_reuse_only: command.append('--verify-reuse-only')
        log = work / 'logs' / ('task%05d_%s.log' % (tid, task['card_id']))
        print('TASK_START', tid, task['card_id'], now(), flush=True); started = time.monotonic()
        with log.open('w') as stream:
            result = subprocess.run(command, cwd=home / 'analysis', stdout=stream, stderr=subprocess.STDOUT)
        receipt = home / 'work/task_result.json'
        if result.returncode == 0 and receipt.exists():
            row = json.loads(receipt.read_text()); shutil.copy2(receipt, work / 'task_results' / ('task%05d.json' % tid))
        else:
            row = dict(task_id=tid, input_index=task['input_index'], card_id=task['card_id'], status='FAILED', exit_code=result.returncode, fatal=result.returncode == 86)
            print(''.join(log.read_text(errors='replace').splitlines(keepends=True)[-80:]), flush=True)
        row.update(wall_seconds=round(time.monotonic() - started, 3), log_sha256=sha256(log))
        report['tasks'].append(row); save()
        # Successful native products have already been uploaded and read back.
        if not args.smoke and not args.verify_reuse_only and row['status'] == 'PASS': shutil.rmtree(home)
        print('TASK_FINISH', tid, row['status'], row.get('outcome', ''), row['wall_seconds'], flush=True)
        if row.get('fatal'): break
    report.update(completed_tasks=sum(r['status'] == 'PASS' for r in report['tasks']), finished_utc=now())
    report['status'] = 'PASS' if len(report['tasks']) == len(selected) and report['completed_tasks'] == len(selected) else 'FAILED'
    save()
    if args.verify_reuse_only:
        print('CONTINUATION_REUSE_CHECK_' + report['status'], str(work), flush=True)
    elif args.smoke:
        print('CONTINUATION_SMOKE_' + report['status'], str(work), flush=True)
    else:
        sys.path.insert(0, str(analysis / 'condor')); import run3_mc_worker as helpers
        publish(report, work, plan, helpers)
    return 0 if report['status'] == 'PASS' else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('identifier', type=int, help='job_id; internal --card-process uses task_id')
    parser.add_argument('--plan', default='continuation.json')
    parser.add_argument('--archive-sha256', required=True)
    parser.add_argument('--analysis', default='analysis')
    parser.add_argument('--work')
    parser.add_argument('--smoke', type=int, default=0)
    parser.add_argument('--cards')
    parser.add_argument('--verify-reuse-only', action='store_true', help='Verify original PASS artifacts without analysis or any publication')
    parser.add_argument('--card-process', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument('--cache', help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.identifier < 0 or args.smoke < 0 or not re.fullmatch('[a-f0-9]{64}', args.archive_sha256):
        parser.error('Invalid identifier, smoke limit, or archive checksum')
    if args.smoke and args.verify_reuse_only: parser.error('Choose smoke or verify-reuse-only')
    return card_process(args) if args.card_process else bundle_process(args)


if __name__ == '__main__':
    sys.exit(main())
