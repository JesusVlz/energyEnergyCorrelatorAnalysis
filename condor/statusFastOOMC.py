#!/usr/bin/env python3
"""Read-only receipt and queue status for an optimized OOMC continuation.

Install alongside fast_oomc_worker.py, which supplies the exact OO receipt validator."""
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

from fast_oomc_worker import validate_receipt, expected_processed, selected_cards, expected_roots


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
        result = subprocess.run(['condor_q', '-constraint', 'EECFastOOMC == ' + json.dumps(tag), '-json', '-attributes',
            'ClusterId,ProcId,JobStatus,EECFastOOMCBundle,HoldReason,RemoteWallClockTime,RemoteUserCpu,RemoteSysCpu'], capture_output=True, text=True, timeout=30, check=True)
        rows = json.loads(result.stdout or '[]')
        names = {1:'IDLE',2:'RUNNING',3:'REMOVED',4:'COMPLETED',5:'HELD',6:'TRANSFERRING_OUTPUT',7:'SUSPENDED'}
        return dict(available=True, counts=dict(Counter(names.get(r['JobStatus'], 'UNKNOWN') for r in rows)), jobs=rows)
    except (OSError, subprocess.SubprocessError, ValueError) as error:
        return dict(available=False, error=str(error), counts={})


def supplemental_hashes(directory, plan, audit):
    """Read the plan-bound full-byte supplement, never old artifact payloads."""
    records = [r for r in plan.get('optimization_evidence', [])
               if Path(r['path']).name == 'oomc_unproven_bundles_fullsha_20261121.json']
    require(len(records) <= 1, 'Duplicate supplemental hash evidence')
    if not records: return {}
    record = records[0]; path = directory / record['path']
    require(sha256(path) == record['sha256'], 'Supplemental artifact audit digest differs')
    evidence = load(path)
    require(evidence.get('status') == 'PASS' and evidence.get('source_inventory_sha256') == audit.get('inventory_sha256'),
            'Supplemental artifact audit inventory binding differs')
    rows = evidence.get('rows', [])
    require(len(rows) == evidence.get('full_byte_artifacts') and sum(r['size_bytes'] for r in rows) == evidence.get('full_byte_count'),
            'Supplemental artifact audit coverage differs')
    by_url = {}
    for row in rows:
        require(row.get('status') == 'PASS' and row.get('verification_mode') == 'fresh_full_sha256', 'Supplemental full-byte check failed')
        require(row['url'] not in by_url, 'Duplicate supplemental artifact identity')
        by_url[row['url']] = row
    return by_url


def validate_audited_original(row, config, index, original, grouping, audit, manifest_sha, supplement):
    """Accept both explicit per-row SHA audits and the bound OO evidence schema."""
    if row.get('original_runtime_manifest_sha256') is not None:
        require(row['original_runtime_manifest_sha256'] == manifest_sha, 'Audited original runtime differs')
        require(all(a.get('full_sha256_verified') is True for a in row['artifacts']), 'Original artifact was not fully audited')
        return Counter({'full_sha256_audit': len(row['artifacts'])})
    require(audit.get('schema') == 'oomc-original-reuse-evidence-v1', 'Unknown original audit runtime-binding schema')
    # This schema verifies runtime_manifest_sha256 in every canonical receipt and
    # binds that immutable manifest at audit level, not redundantly in each row.
    fields = dict(campaign=original['tag'], card_id=config['id'], index=index,
                  input=original['inputs'][index], archive_sha256=grouping['archive_sha256'], card_sha256=config['card_sha256'])
    identity = hashlib.sha256(json.dumps(fields, sort_keys=True).encode()).hexdigest()
    require(row.get('campaign') == original['tag'] and row.get('job_sha256') == identity, 'Audited original job identity differs')
    require(row.get('verification_mode') == 'identity_runtime_coverage_artifact_size_with_explicit_hash_evidence', 'Original runtime was not audited')
    require(row.get('processed_events') == expected_processed(config, original['inputs'][index]['entries']), 'Audited configured event coverage differs')
    require(re.fullmatch('[a-f0-9]{64}', row.get('receipt_sha256', '')), 'Missing audited receipt checksum')
    artifacts = row['artifacts']; names = expected_roots(config) | {'artifacts.tar.gz'}
    require(len(artifacts) == len(names) and {a['name'] for a in artifacts} == names, 'Audited artifact set differs')
    prefix = config['output_url'] + '/job%05d/attempt_' % index
    counts = Counter(); attempts = set()
    for artifact in artifacts:
        require(artifact['url'].startswith(prefix), 'Audited artifact belongs to another task')
        suffix = artifact['url'][len(prefix):]
        require(re.fullmatch(r'[a-f0-9]{32}/' + re.escape(artifact['name']), suffix), 'Invalid audited artifact attempt/name')
        attempts.add(suffix.split('/')[0])
        require(type(artifact['size_bytes']) is int and artifact['size_bytes'] > 0 and re.fullmatch('[a-f0-9]{64}', artifact['sha256']), 'Invalid audited artifact size/digest')
        require(artifact.get('stat', {}).get('size_bytes') == artifact['size_bytes'], 'Audited artifact size evidence differs')
        mode = artifact.get('verification_mode')
        if mode == 'fresh_full_sha256':
            require(artifact.get('full_sha256_verified_this_scan') is True, 'Missing current full-byte verification')
            counts['fresh_full_sha256'] += 1
        elif mode == 'historical_full_sha256_plus_current_identity_size_and_preproof_metadata':
            proof = artifact.get('historical_hash_proof', {})
            require(proof.get('artifact_sha256') == artifact['sha256'] and proof.get('size_bytes') == artifact['size_bytes']
                    and (not proof.get('receipt_sha256') or proof['receipt_sha256'] == row['receipt_sha256']), 'Historical artifact proof identity differs')
            require(re.fullmatch('[a-f0-9]{64}', proof.get('sha256', '')), 'Missing historical proof file checksum')
            cutoff = int(dt.datetime.fromisoformat(proof['checked_utc']).timestamp() * 1e9)
            require(artifact['stat']['mtime_ns'] <= cutoff and artifact['stat']['ctime_ns'] <= cutoff, 'Artifact postdates historical full-byte proof')
            counts['historical_full_sha256'] += 1
        elif mode == 'original_receipt_sha256_plus_current_identity_and_size':
            proof = supplement.get(artifact['url'], {})
            require(proof.get('sha256') == artifact['sha256'] and proof.get('size_bytes') == artifact['size_bytes']
                    and proof.get('receipt_sha256') == row['receipt_sha256'] and proof.get('card_id') == config['id']
                    and proof.get('index') == index and proof.get('stat') == artifact['stat'], 'Missing or mismatched supplemental full-byte proof')
            counts['supplemental_fresh_full_sha256'] += 1
        else:
            raise ValueError('Original artifact lacks recognized full-byte evidence: ' + str(mode))
    require(len(attempts) == 1, 'Audited artifacts mix attempts')
    return counts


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
    selected_ids = selected_cards(plan, manifest)
    audited_pass = [row for row in audit['tasks'] if row['status'] == 'PASS' and row['card_id'] in selected_ids]
    require(completion['original_products'] == audited_pass, 'Completion plan changed the fully audited original selection')
    configs = {c['id']: c for c in manifest['configurations'] if c['id'] in selected_ids}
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
    supplement = supplemental_hashes(directory, plan, audit)
    original_evidence = Counter()
    for row in original_rows:
        task_key = key(row); index, cid = task_key
        require(row['status'] == 'PASS' and row['source_entries'] == manifest['inputs'][index]['entries'], 'Invalid audited original task')
        original_evidence.update(validate_audited_original(row, old_configs[cid], index, original, grouping, audit, plan['original_manifest']['sha256'], supplement))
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
        processed = sum(expected_processed(config, manifest['inputs'][i]['entries']) for (i, card) in done if card == cid)
        expected_events = sum(expected_processed(config, item['entries']) for item in manifest['inputs'])
        per_card.append(dict(processed_events=processed, expected_processed_events=expected_events, card_id=cid, producer=config['producer'], completed_inputs=len(selected), expected_inputs=len(manifest['inputs']),
            original=count['original_audit'], original_fallback=count['original_fallback'], new=count['continuation'], source_events=exposure,
            expected_source_events=manifest['source_entries'], complete=len(selected) == len(manifest['inputs']) and exposure == manifest['source_entries'],
            paired_card=config.get('paired_card')))
    queue = queue_status(plan['tag']) if with_condor else dict(available=False, counts={}, error='Condor query disabled')
    complete = len(done) == len(allowed) and all(r['complete'] for r in per_card)
    active = sum(queue['counts'].get(name, 0) for name in ('IDLE', 'RUNNING', 'HELD', 'TRANSFERRING_OUTPUT', 'SUSPENDED'))
    queue_activity = ('ACTIVE' if active else 'NO_ACTIVE_JOBS') if queue['available'] else 'UNKNOWN'
    status = 'FAILED' if issues else ('COMPLETE' if complete else ('FAILED' if queue['counts'].get('HELD', 0) else ('INCOMPLETE' if queue_activity == 'NO_ACTIVE_JOBS' else 'RUNNING')))
    return dict(status=status, checked_utc=dt.datetime.now(dt.timezone.utc).isoformat(), tag=plan['tag'], expected_tasks=len(allowed),
        completed_tasks=len(done), original_reused=len(original_rows), original_audit_deferred=sum(row['status'] == 'DEFERRED' and row['card_id'] in selected_ids for row in audit['tasks']), original_fallback=sum(r['origin'] == 'original_fallback' for r in done.values()),
        new_completed=sum(r['origin'] == 'continuation' for r in done.values()), missing_tasks=len(missing), invalid_or_conflicting_records=len(issues),
        source_events_per_configuration=manifest['source_entries'], configurations=len(configs), covered_cards=len(configs) + sum(c['producer'] == 'pairs' for c in configs.values()),
        original_artifact_hash_evidence=dict(original_evidence),
        verification='Original artifacts use bound current or historical full-SHA evidence, including the supplemental byte audit; new receipt identity, frozen configured coverage (including strict signal/pool caps) and artifact sizes checked' + ('; new artifact SHA256 checked.' if verify_sha else '.'),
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
        print(f"Source-file exposure per configuration: {report['source_events_per_configuration']:,} events; {report['covered_cards']} cards covered.")
        print('complete/inputs  original  new  source-events  processed/expected  configuration')
        for row in report['per_card']:
            print(f"{row['completed_inputs']:3d}/{row['expected_inputs']:<3d}  {row['original'] + row['original_fallback']:8d}  {row['new']:3d}  {row['source_events']:13,d}  {row['processed_events']:,}/{row['expected_processed_events']:,}  {row['card_id']}")
        for issue in report['issues'][:20]: print('ISSUE:', issue)
        if len(report['issues']) > 20: print('Further issues omitted; use --json.')
    return 2 if report['status'] == 'FAILED' else (1 if report['status'] == 'INCOMPLETE' else 0)


if __name__ == '__main__':
    raise SystemExit(main())
