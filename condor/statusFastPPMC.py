#!/usr/bin/env python3
"""Read-only receipt and queue status for an optimized ppMC continuation."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import datetime as dt
import hashlib
import json
from pathlib import Path
import re
import subprocess
from urllib.parse import urlsplit


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''): digest.update(block)
    return digest.hexdigest()


def require(ok, message):
    if not ok: raise ValueError(message)


def load(path):
    return json.loads(Path(path).read_text())


def local_url(url):
    parsed = urlsplit(url)
    require(parsed.scheme == 'root' and parsed.hostname == 'eosuser.cern.ch', 'Unsupported receipt/artifact host: ' + url)
    path = Path('/' + parsed.path.lstrip('/'))
    require(str(path).startswith('/eos/user/') and '..' not in path.parts, 'Unexpected EOS path: ' + url)
    return path


def key(row):
    return (row.get('input_index', row.get('index')), row['card_id'])


def expected_roots(config):
    return {'A.root', 'B.root'} if config['producer'] == 'folded' else ({'pairs.native__reco.root', 'pairs.native__gen.root'} if config['producer'] == 'pairs' else {'raw.root'})


def validate_receipt(receipt, config, index, manifest, manifest_sha, archive_sha):
    """Check native/folded/paired coverage without loading any ROOT payload."""
    item = manifest['inputs'][index]
    fields = dict(campaign=manifest['tag'], card_id=config['id'], index=index, input=item,
                  archive_sha256=archive_sha, card_sha256=config['card_sha256'])
    require(all(receipt.get(k) == v for k, v in fields.items()), 'Receipt identity differs')
    identity = hashlib.sha256(json.dumps(fields, sort_keys=True).encode()).hexdigest()
    require(receipt.get('status') == 'PASS' and receipt.get('job_sha256') == identity, 'Receipt is not the expected PASS identity')
    require(receipt.get('smoke_events') == 0 and receipt.get('source_entries') == item['entries'], 'Incomplete or smoke-only source coverage')
    require(receipt.get('runtime_manifest_sha256') == manifest_sha, 'Receipt runtime manifest differs')
    artifacts = receipt.get('artifacts', [])
    require(len(artifacts) == len(expected_roots(config)) + 1 and {a['name'] for a in artifacts} == expected_roots(config) | {'artifacts.tar.gz'}, 'Missing or duplicate artifact set')
    prefix = config['output_url'] + '/job%05d/attempt_' % index
    attempts = set()
    for a in artifacts:
        require(a['url'].startswith(prefix), 'Artifact belongs to another task')
        tail = a['url'][len(prefix):]
        require(re.fullmatch(r'[a-f0-9]{32}/' + re.escape(a['name']), tail) is not None, 'Invalid artifact attempt/name')
        attempts.add(tail.split('/')[0])
        require(type(a['size_bytes']) is int and a['size_bytes'] > 0 and re.fullmatch('[a-f0-9]{64}', a['sha256']), 'Invalid artifact size/digest')
    require(len(attempts) == 1, 'Artifacts mix publication attempts')
    reports = receipt.get('validation', [])
    require(reports and all(r.get('coverage') and r.get('contract') for r in reports), 'Missing native validation')
    processed = []
    for report in reports:
        coverage = report['coverage']; actual = coverage.get('processed_events'); expected = coverage.get('expected_events')
        require(isinstance(actual, (int, float)) and actual > 0 and actual == expected, 'Incomplete validated event coverage')
        require(sum(coverage.get('source_entries', [])) == expected, 'Coverage source entry counts differ')
        processed.append(actual)
    if config['producer'] == 'folded':
        require(len(reports) == 2 and {r.get('fold') for r in reports} == {'A', 'B'} and sum(processed) == item['entries'], 'A/B folds do not cover the full source')
    elif config['producer'] == 'pairs':
        require(len(reports) == 2 and {r.get('card_id') for r in reports} == {config['id'], config['paired_card']} and all(n == item['entries'] for n in processed), 'Paired populations do not cover the full source')
    else:
        require(len(reports) == 1 and processed == [item['entries']], 'Native source coverage differs')
    return artifacts


def inspect_product(task_key, receipt_url, manifest, manifest_sha, archive_sha, *, verify_sha=False, receipt_sha=None):
    path = local_url(receipt_url)
    if not path.exists():
        return dict(key=task_key, state='INVALID' if receipt_sha else 'MISSING', receipt_url=receipt_url, error='Referenced PASS receipt is missing' if receipt_sha else None)
    try:
        if receipt_sha: require(sha256(path) == receipt_sha, 'Referenced receipt checksum changed')
        receipt = load(path); index, card = task_key
        config = next(c for c in manifest['configurations'] if c['id'] == card)
        require(receipt_url == config['output_url'] + '/job%05d.run.json' % index, 'Noncanonical receipt URL')
        artifacts = validate_receipt(receipt, config, index, manifest, manifest_sha, archive_sha)
        for artifact in artifacts:
            artifact_path = local_url(artifact['url'])
            require(artifact_path.is_file() and artifact_path.stat().st_size == artifact['size_bytes'], 'Artifact missing or wrong size: ' + artifact['name'])
            if verify_sha: require(sha256(artifact_path) == artifact['sha256'], 'Artifact checksum changed: ' + artifact['name'])
        return dict(key=task_key, state='PASS', receipt_url=receipt_url, source_entries=receipt['source_entries'], completed_utc=receipt.get('completed_utc'), artifact_count=len(artifacts))
    except Exception as error:
        return dict(key=task_key, state='INVALID', receipt_url=receipt_url, error=str(error))


def queue_status(tag):
    try:
        result = subprocess.run(['condor_q', '-constraint', 'EECFastPPMC == ' + json.dumps(tag), '-json', '-attributes',
            'ClusterId,ProcId,JobStatus,EECFastPPMCBundle,HoldReason,RemoteWallClockTime,RemoteUserCpu,RemoteSysCpu'], capture_output=True, text=True, timeout=30, check=True)
        rows = json.loads(result.stdout or '[]')
        names = {1:'IDLE',2:'RUNNING',3:'REMOVED',4:'COMPLETED',5:'HELD',6:'TRANSFERRING_OUTPUT',7:'SUSPENDED'}
        return dict(available=True, counts=dict(Counter(names.get(r['JobStatus'], 'UNKNOWN') for r in rows)), jobs=rows)
    except (OSError, subprocess.SubprocessError, ValueError) as error:
        return dict(available=False, error=str(error), counts={})


def collect(directory, *, workers=8, verify_sha=False, with_condor=True):
    directory = Path(directory).resolve()
    plan_sha = sha256(directory / 'continuation.json')
    plan = load(directory / 'continuation.json'); completion = load(directory / 'completion_plan.json'); manifest = load(directory / 'manifest.json')
    require(sha256(directory / 'manifest.json') == plan['analysis_manifest_sha256'], 'Continuation manifest digest differs')
    require(plan['tag'] == completion['tag'] == manifest['tag'], 'Control campaign tags differ')
    require(plan.get('old_workers_quiesced') is True, 'Continuation plan is not finalized')
    original_path = directory / plan['original_manifest']['path']; grouping_path = directory / plan['original_grouping']['path']
    require(sha256(original_path) == plan['original_manifest']['sha256'] and sha256(grouping_path) == plan['original_grouping']['sha256'], 'Original control digests differ')
    original, grouping = load(original_path), load(grouping_path)
    require(plan['original_manifest']['sha256'] == grouping['analysis_manifest_sha256'], 'Original manifest lineage differs')
    audit_path = directory / plan['reuse_audit']['path']
    require(sha256(audit_path) == plan['reuse_audit']['sha256'], 'Original reuse audit digest differs')
    audit = load(audit_path)
    require(audit['status'] in ('PASS', 'PASS_WITH_DEFERRED_CHECKS') and audit['original_manifest_sha256'] == plan['original_manifest']['sha256'] and audit['archive_sha256'] == grouping['archive_sha256'], 'Original reuse audit identity differs')
    require(all(row.get('status') in ('PASS', 'DEFERRED') for row in audit['tasks']), 'Original audit contains an unresolved nondeferral failure')
    require(audit['status'] == 'PASS_WITH_DEFERRED_CHECKS' or all(row['status'] == 'PASS' for row in audit['tasks']), 'Original audit incorrectly claims complete verification')
    audited_pass = [row for row in audit['tasks'] if row['status'] == 'PASS']
    require(completion['original_products'] == audited_pass, 'Completion plan changed the fully audited original selection')
    configs = {c['id']: c for c in manifest['configurations'] if c['submit_enabled']}
    old_configs = {c['id']: c for c in original['configurations']}
    allowed = {(i, cid) for i in range(len(manifest['inputs'])) for cid in configs}
    require(completion['expected_tasks'] == len(allowed), 'Expected task count differs')
    original_rows, pending_rows = completion['original_products'], completion['new_products']
    original_keys = [key(r) for r in original_rows]; pending_keys = [key(r) for r in pending_rows]
    require(len(set(original_keys + pending_keys)) == len(original_keys) + len(pending_keys) and set(original_keys + pending_keys) == allowed, 'Completion selection has duplicate or missing task identities')
    task_by_id = {t['task_id']: t for t in plan['tasks']}
    require(len(task_by_id) == len(plan['tasks']) == len(pending_rows) and {key(t) for t in plan['tasks']} == set(pending_keys), 'Continuation task coverage differs')
    require(all(r['task_id'] in task_by_id and key(task_by_id[r['task_id']]) == key(r) for r in pending_rows), 'Completion task IDs differ')
    require(len({j['job_id'] for j in plan['jobs']}) == len(plan['jobs']), 'Duplicate bundle job_id')
    assigned = [tid for j in plan['jobs'] for tid in j['task_ids']]
    require(len(assigned) == len(task_by_id) and set(assigned) == set(task_by_id), 'Bundle tasks overlap or are incomplete')
    done = {}; issues = []
    for row in original_rows:
        task_key = key(row); index, cid = task_key
        require(row['status'] == 'PASS' and row['source_entries'] == manifest['inputs'][index]['entries'], 'Invalid audited original task')
        require(row.get('original_runtime_manifest_sha256') == plan['original_manifest']['sha256'], 'Audited original runtime differs')
        require(all(a.get('full_sha256_verified') is True for a in row['artifacts']), 'Original artifact was not fully audited')
        require(row['receipt_url'] == old_configs[cid]['output_url'] + '/job%05d.run.json' % index, 'Audited original receipt URL differs')
        done[task_key] = dict(origin='original_audit', source_entries=row['source_entries'])
    # Enumerate only canonical receipts. Attempt directories are never merged or counted.
    new_urls = {}
    for cid, config in configs.items():
        folder = local_url(config['output_url'])
        if not folder.exists(): continue
        for path in folder.glob('job*.run.json'):
            match = re.fullmatch(r'job(\d{5})\.run\.json', path.name)
            if not match:
                issues.append('Unexpected canonical filename: ' + str(path)); continue
            task_key = (int(match[1]), cid)
            if task_key not in allowed or task_key in done:
                issues.append('Unexpected or duplicate new canonical output: ' + str(path))
            new_urls[task_key] = config['output_url'] + '/' + path.name
    # Bundle PASS records can reference a late original checkpoint instead of a new receipt.
    fallbacks = {}; references = {}
    bundle_folder = local_url(plan['bundle_output_url'])
    if bundle_folder.exists():
        for job in plan['jobs']:
            path = bundle_folder / ('job%05d.run.json' % job['job_id'])
            if not path.exists(): continue
            try:
                bundle = load(path)
                require(bundle.get('status') == 'PASS' and bundle.get('plan_sha256') == plan_sha and bundle.get('job_id') == job['job_id'], 'Bundle identity/status differs')
                require({r['task_id'] for r in bundle['tasks']} == set(job['task_ids']) and len(bundle['tasks']) == len(job['task_ids']), 'Bundle task coverage differs')
                for row in bundle['tasks']:
                    require(row['status'] == 'PASS' and key(row) == key(task_by_id[row['task_id']]), 'Bundle task identity differs')
                    if row.get('outcome') == 'REUSED_ORIGINAL':
                        require(row.get('producer_manifest_sha256') == plan['original_manifest']['sha256'] and row.get('producer_archive_sha256') == grouping['archive_sha256'], 'Original fallback runtime differs')
                        fallbacks[key(row)] = (row['receipt_url'], row['receipt_sha256'])
                    else:
                        require(row.get('outcome') in ('PRODUCED', 'REUSED_CONTINUATION') and row.get('producer_manifest_sha256') == plan['analysis_manifest_sha256'] and row.get('producer_archive_sha256') == plan['archive_sha256'], 'Continuation bundle runtime differs')
                    references[key(row)] = (row['receipt_url'], row['receipt_sha256'])
            except Exception as error:
                issues.append(str(path) + ': ' + str(error))
    requests = []; origins = {}; early_missing = []
    for row in pending_rows:
        task_key = key(row); index, cid = task_key
        new_url = configs[cid]['output_url'] + '/job%05d.run.json' % index
        old_url = old_configs[cid]['output_url'] + '/job%05d.run.json' % index
        require(row['receipt_url'] in (new_url, old_url), 'Unknown completion receipt URL')
        fallback = fallbacks.get(task_key)
        if fallback and task_key in new_urls:
            issues.append('Both original fallback and new canonical exist: ' + str(task_key))
        if row['receipt_url'] == old_url or fallback:
            if task_key in new_urls: issues.append('Duplicate original/new selected output: ' + str(task_key))
            chosen, bound_sha = fallback if fallback else (old_url, row.get('receipt_sha256'))
            require(chosen == old_url, 'Fallback is not the original canonical receipt')
            requests.append((task_key, chosen, original, plan['original_manifest']['sha256'], grouping['archive_sha256'], False, bound_sha)); origins[task_key] = 'original_fallback'
        else:
            reference = references.get(task_key)
            require(not reference or reference[0] == new_url, 'Bundle references a noncanonical new receipt')
            if task_key not in new_urls:
                if reference: issues.append('PASS bundle references a missing canonical receipt: ' + new_url)
                early_missing.append(dict(input_index=index, card_id=cid, receipt_url=new_url))
            else:
                requests.append((task_key, new_url, manifest, plan['analysis_manifest_sha256'], plan['archive_sha256'], verify_sha, reference[1] if reference else None))
            origins[task_key] = 'continuation'
    def inspect(args):
        return inspect_product(*args[:5], verify_sha=args[5], receipt_sha=args[6])
    with ThreadPoolExecutor(max_workers=workers) as pool: results = list(pool.map(inspect, requests))
    missing = early_missing
    for result in results:
        task_key = result['key']
        if result['state'] == 'PASS': done[task_key] = dict(origin=origins[task_key], source_entries=result['source_entries'])
        elif result['state'] == 'MISSING': missing.append(dict(input_index=task_key[0], card_id=task_key[1], receipt_url=result['receipt_url']))
        else: issues.append(result['receipt_url'] + ': ' + result['error'])
    per_card = []
    for cid, config in configs.items():
        selected = [r for (_, card), r in done.items() if card == cid]
        count = Counter(r['origin'] for r in selected); exposure = sum(r['source_entries'] for r in selected)
        per_card.append(dict(card_id=cid, producer=config['producer'], completed_inputs=len(selected), expected_inputs=len(manifest['inputs']),
            original=count['original_audit'], original_fallback=count['original_fallback'], new=count['continuation'], source_events=exposure,
            expected_source_events=manifest['source_entries'], complete=len(selected) == len(manifest['inputs']) and exposure == manifest['source_entries'],
            paired_card=config.get('paired_card')))
    queue = queue_status(plan['tag']) if with_condor else dict(available=False, counts={}, error='Condor query disabled')
    complete = len(done) == len(allowed) and all(r['complete'] for r in per_card)
    active = sum(queue['counts'].get(name, 0) for name in ('IDLE', 'RUNNING', 'HELD', 'TRANSFERRING_OUTPUT', 'SUSPENDED'))
    queue_activity = ('ACTIVE' if active else 'NO_ACTIVE_JOBS') if queue['available'] else 'UNKNOWN'
    status = 'FAILED' if issues else ('COMPLETE' if complete else ('FAILED' if queue['counts'].get('HELD', 0) else ('INCOMPLETE' if queue_activity == 'NO_ACTIVE_JOBS' else 'RUNNING')))
    return dict(status=status, checked_utc=dt.datetime.now(dt.timezone.utc).isoformat(), tag=plan['tag'], expected_tasks=len(allowed),
        completed_tasks=len(done), original_reused=len(original_rows), original_audit_deferred=sum(row['status'] == 'DEFERRED' for row in audit['tasks']), original_fallback=sum(r['origin'] == 'original_fallback' for r in done.values()),
        new_completed=sum(r['origin'] == 'continuation' for r in done.values()), missing_tasks=len(missing), invalid_or_conflicting_records=len(issues),
        source_events_per_configuration=manifest['source_entries'], configurations=len(configs), covered_cards=len(configs) + sum(c['producer'] == 'pairs' for c in configs.values()),
        verification='Original artifacts use the immutable full-SHA audit; new receipt identity, full coverage and artifact sizes checked' + ('; new artifact SHA256 checked.' if verify_sha else '.'),
        per_card=per_card, queue=queue, queue_activity=queue_activity, issues=issues, missing=missing)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('production_directory', type=Path)
    parser.add_argument('--json', action='store_true', help='Print the complete machine-readable report')
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--no-condor', action='store_true')
    parser.add_argument('--verify-artifacts-sha', action='store_true', help='Also hash new artifacts; old audited payloads are never reread')
    args = parser.parse_args()
    if not 1 <= args.workers <= 32: parser.error('--workers must be between 1 and 32')
    try:
        report = collect(args.production_directory, workers=args.workers, verify_sha=args.verify_artifacts_sha, with_condor=not args.no_condor)
    except Exception as error:
        report = dict(status='FAILED', error=str(error))
    if args.json: print(json.dumps(report, indent=2))
    elif 'error' in report: print('FAILED:', report['error'])
    else:
        print(f"{report['status']} {report['tag']}: {report['completed_tasks']}/{report['expected_tasks']} executions; "
              f"original={report['original_reused']}, fallback={report['original_fallback']}, new={report['new_completed']}, missing={report['missing_tasks']}")
        print('Condor:', json.dumps(report['queue']['counts'], sort_keys=True) if report['queue']['available'] else report['queue']['error'])
        if report['queue_activity'] == 'NO_ACTIVE_JOBS' and report['status'] != 'COMPLETE': print('NO_ACTIVE_JOBS: receipts remain incomplete; no queued/running workers can currently finish them.')
        print(f"Full exposure per configuration: {report['source_events_per_configuration']:,} events; {report['covered_cards']} cards covered.")
        print('complete/inputs  original  new  source-events  configuration')
        for row in report['per_card']:
            print(f"{row['completed_inputs']:3d}/{row['expected_inputs']:<3d}  {row['original'] + row['original_fallback']:8d}  {row['new']:3d}  {row['source_events']:13,d}  {row['card_id']}")
        for issue in report['issues'][:20]: print('ISSUE:', issue)
        if len(report['issues']) > 20: print('Further issues omitted; use --json.')
    return 2 if report['status'] == 'FAILED' else (1 if report['status'] == 'INCOMPLETE' else 0)


if __name__ == '__main__':
    raise SystemExit(main())
