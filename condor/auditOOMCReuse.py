#!/usr/bin/env python3
"""Read-only OOMC receipt inventory with explicit historical/full-byte evidence.

Never changes production. Historical merged-source hashes and folded-bundle
hashes are evidence, not a claim that the present run reread every artifact.
Use --hash-unproven to hash artifacts without an applicable historical proof.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import Counter
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import re
import tarfile
from urllib.parse import urlsplit

REPO = Path(__file__).resolve().parents[1]
BASE = Path('/afs/cern.ch/user/j/jvelazqu/condor/production/OOMC')
CAMPAIGNS = {
    'original': BASE / 'new_mc',
    'matched_jet_response': BASE / 'jet_response/oomc_jet_response_20261120_145435',
    'gengen_background': BASE / 'gengen_background/oomc_gengen_background_20261120_180307',
}
SCHEMA = 'oomc-original-reuse-evidence-v1'


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(8 * 1024**2), b''):
            h.update(b)
    return h.hexdigest()


def metadata(path):
    s = Path(path).stat()
    return dict(size_bytes=s.st_size, device=s.st_dev, inode=s.st_ino,
                mtime_ns=s.st_mtime_ns, ctime_ns=s.st_ctime_ns)


def mounted(url):
    u = urlsplit(url)
    p = Path('/' + u.path.lstrip('/'))
    if (u.scheme != 'root' or u.netloc != 'eosuser.cern.ch' or u.query or u.fragment
            or '..' in p.parts or not str(p).startswith('/eos/user/j/jvelazqu/HIN/eec-outputs/OOMC/')):
        raise ValueError('Unexpected OOMC artifact URL: ' + url)
    return p


def historical_proofs():
    proofs = {}
    folder = REPO / 'projected/OOMC_20261120'
    # A successful merge is only possible after stage() hashes each original
    # ROOT against this source record. Bind to that proof file's present hash.
    for p in folder.glob('*/*/merged/*.merge.json'):
        obj = json.loads(p.read_text())
        if obj.get('status') != 'PASS':
            continue
        proof = dict(path=str(p), sha256=digest(p), checked_utc=obj['completed_utc'],
                     kind='successful_merge_source_sha256')
        for r in obj['sources']:
            if '/eec-outputs/OOMC/' in r['path']:
                proofs[r['path']] = dict(proof, artifact_sha256=r['sha256'],
                                        size_bytes=r['size_bytes'], receipt_sha256=r.get('receipt_sha256'))
    p = folder / 'provenance/input_audit/fold_bundle_audit.json'
    obj = json.loads(p.read_text())
    if not obj['status'].startswith('PASS'):
        raise ValueError('Historical folded-bundle audit is not PASS')
    proof = dict(path=str(p), sha256=digest(p), checked_utc=obj['completed_utc'],
                 kind='full_bundle_sha256_and_ledger_audit')
    for r in obj['rows']:
        if r['status'] != 'PASS_BUNDLE_LEDGER_HASH_AND_FOLD_METADATA':
            raise ValueError('Historical folded-bundle row failed')
        proofs[r['bundle_path']] = dict(proof, artifact_sha256=r['bundle_sha256'],
                                       size_bytes=r['bundle_size_bytes'])
    return proofs


def frozen(directory):
    archive_sha = (directory / 'archive.sha256').read_text().split()[0]
    archive = directory / 'analysis_payload.tar.gz'
    if digest(archive) != archive_sha:
        raise ValueError('Frozen archive SHA mismatch: ' + str(directory))
    with tarfile.open(archive) as tar:
        raw = tar.extractfile('analysis/campaign.json').read()
        manifest_sha = hashlib.sha256(raw).hexdigest()
        manifest = json.loads(raw)
        if (directory / 'manifest.json').read_bytes() != raw:
            raise ValueError('Published/frozen manifest bytes differ')
        for config in manifest['configurations']:
            if config.get('submit_enabled'):
                card = tar.extractfile('analysis/' + config['card']).read()
                if hashlib.sha256(card).hexdigest() != config['card_sha256']:
                    raise ValueError('Frozen card hash differs: ' + config['id'])
    return manifest, manifest_sha, archive_sha


def audit(config, index, manifest, manifest_sha, archive_sha, proofs, hash_unproven):
    url = config['output_url'] + '/job%05d.run.json' % index
    path = mounted(url)
    result = dict(card_id=config['id'], index=index, receipt_url=url, receipt_path=str(path), status='FAIL')
    try:
        receipt_stat = metadata(path)
        raw = path.read_bytes()
        if metadata(path) != receipt_stat:
            raise ValueError('Receipt changed during read')
        sha = hashlib.sha256(raw).hexdigest()
        receipt = json.loads(raw)
        item = manifest['inputs'][index]
        identity = dict(campaign=manifest['tag'], card_id=config['id'], index=index,
                        input=item, archive_sha256=archive_sha, card_sha256=config['card_sha256'])
        job_sha = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
        if any(receipt.get(k) != v for k, v in identity.items()):
            raise ValueError('Frozen receipt identity mismatch')
        if (receipt.get('status') != 'PASS' or receipt.get('job_sha256') != job_sha
                or receipt.get('smoke_events') != 0 or receipt.get('source_entries') != item['entries']
                or receipt.get('runtime_manifest_sha256') != manifest_sha):
            raise ValueError('Receipt status/runtime/source coverage mismatch')
        reports = receipt['validation']
        producer = config['producer']
        cap = int(config['settings'].get('OOClosureMaxSignalEvents', ['0'])[0])
        expected = min(item['entries'], cap) if cap else item['entries']
        counts = [r['coverage']['processed_events'] for r in reports]
        if producer == 'folded':
            if len(reports) != 2 or {r.get('fold') for r in reports} != {'A', 'B'} or sum(counts) != expected:
                raise ValueError('Fold coverage mismatch')
            for report in reports:
                c = report['coverage']
                if sum(c['source_entries']) != c['processed_events'] or c['expected_events'] != c['processed_events']:
                    raise ValueError('Individual fold coverage mismatch')
            names = {'A.root', 'B.root', 'artifacts.tar.gz'}
        else:
            if any(n != expected for n in counts):
                raise ValueError('Processed event coverage mismatch')
            if producer == 'pairs':
                if len(reports) != 2 or {r.get('card_id') for r in reports} != {config['id'], config['paired_card']}:
                    raise ValueError('Pair alias coverage mismatch')
                names = {'pairs.native__reco.root', 'pairs.native__gen.root', 'artifacts.tar.gz'}
            else:
                if len(reports) != 1:
                    raise ValueError('Native coverage count mismatch')
                names = {'raw.root', 'artifacts.tar.gz'}
        artifacts = receipt['artifacts']
        if len(artifacts) != len(names) or {r['name'] for r in artifacts} != names:
            raise ValueError('Artifact set mismatch')
        checked, attempts = [], set()
        prefix = config['output_url'] + '/job%05d' % index
        for entry in artifacts:
            attempt = entry['url'].rsplit('/', 1)[0]
            if (not re.fullmatch(re.escape(prefix) + r'/attempt_[0-9a-f]{32}', attempt)
                    or entry['url'] != attempt + '/' + entry['name']
                    or not re.fullmatch(r'[a-f0-9]{64}', entry['sha256'])):
                raise ValueError('Artifact identity or namespace mismatch')
            attempts.add(attempt)
            artifact = mounted(entry['url'])
            stat = metadata(artifact)
            if stat['size_bytes'] != entry['size_bytes'] or stat['size_bytes'] <= 0:
                raise ValueError('Artifact size mismatch')
            proof = proofs.get(str(artifact))
            applicable = bool(proof and proof['artifact_sha256'] == entry['sha256']
                and proof['size_bytes'] == entry['size_bytes']
                and (not proof.get('receipt_sha256') or proof['receipt_sha256'] == sha))
            evidence = dict(entry, path=str(artifact), stat=stat, full_sha256_verified_this_scan=False,
                            verification_mode='original_receipt_sha256_plus_current_identity_and_size')
            if applicable:
                cutoff = int(dt.datetime.fromisoformat(proof['checked_utc']).timestamp() * 1e9)
                if stat['mtime_ns'] <= cutoff and stat['ctime_ns'] <= cutoff:
                    evidence.update(historical_hash_proof=proof,
                        verification_mode='historical_full_sha256_plus_current_identity_size_and_preproof_metadata')
                else:
                    applicable = False
            if not applicable and hash_unproven:
                if digest(artifact) != entry['sha256'] or metadata(artifact) != stat:
                    raise ValueError('Artifact full SHA mismatch or changed during read')
                evidence.update(full_sha256_verified_this_scan=True, bytes_verified_utc=now(),
                                verification_mode='fresh_full_sha256')
            checked.append(evidence)
        if len(attempts) != 1:
            raise ValueError('Artifacts from different attempts')
        result.update(status='PASS', receipt_sha256=sha, receipt_stat=receipt_stat,
                      job_sha256=job_sha, source_entries=item['entries'], processed_events=expected,
                      completed_utc=receipt['completed_utc'], artifacts=checked,
                      verification_mode='identity_runtime_coverage_artifact_size_with_explicit_hash_evidence')
    except Exception as exc:
        result['error'] = str(exc)
    return result


def lifecycle(path):
    if not path.exists():
        return {'path': str(path), 'available': False}
    text = path.read_text(errors='replace')
    counts = Counter(re.findall(r'^(\d{3}) \(', text, flags=re.M))
    return dict(path=str(path), sha256=digest(path), events=dict(counts),
        explicit_condor_rm_mentions=text.count('via condor_rm'),
        interpretation=('Removed before any execute event; no demonstrated worker runtime failure.'
                        if counts.get('001', 0) == 0 and counts.get('009', 0) else
                        'Workers executed, then were removed; missing late cards are not evidence of a runtime failure.'))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output', type=Path, default=Path('/tmp/jvelazqu/oomc_fast_inventory_20261121.json'))
    ap.add_argument('--campaign', choices=list(CAMPAIGNS), action='append')
    ap.add_argument('--workers', type=int, default=6)
    ap.add_argument('--hash-unproven', action='store_true')
    args = ap.parse_args()
    if not 1 <= args.workers <= 8:
        ap.error('workers must be 1..8')
    proofs = historical_proofs()
    result = dict(schema=SCHEMA, status='PASS', checked_utc=now(), validator_sha256=digest(__file__),
        verification_scope='Frozen payload/card/manifest bytes; canonical receipt identity, runtime and full or capped event coverage; all artifact namespace/existence/size; historical hash evidence where available; fresh unproven hashes only when requested.',
        limitations=['Historical proof reuse assumes ordinary EOS filesystem mutation semantics; present mtime/ctime predate proof, but original audits did not retain source stat snapshots.',
                     'PASS is a validated production execution within frozen card scope, not physics closure or interchangeable campaign settings.',
                     'Original artifact provenance is retained; no receipt is relabelled as an optimized replacement result.'],
        campaigns={}, tasks=[])
    manifests = {}
    for label in args.campaign or list(CAMPAIGNS):
        directory = CAMPAIGNS[label]
        m, mh, ah = frozen(directory)
        manifests[label] = m
        configs = [c for c in m['configurations'] if c.get('submit_enabled')]
        jobs = []
        for c in configs:
            for p in mounted(c['output_url']).glob('job*.run.json'):
                match = re.fullmatch(r'job(\d{5})\.run\.json', p.name)
                if not match or not 0 <= int(match[1]) < len(m['inputs']):
                    raise ValueError('Unexpected canonical receipt path: ' + str(p))
                jobs.append((c, int(match[1])))
        rows = []
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            pending = [pool.submit(audit, c, i, m, mh, ah, proofs, args.hash_unproven) for c, i in jobs]
            for future in as_completed(pending):
                row = future.result()
                row['campaign_label'] = label
                row['campaign'] = m['tag']
                rows.append(row)
                if len(rows) % 500 == 0:
                    print(label, len(rows), '/', len(jobs), flush=True)
        rows.sort(key=lambda r: (r['card_id'], r['index']))
        summaries = []
        for c in configs:
            covered = [r for r in rows if r['card_id'] == c['id'] and r['status'] == 'PASS']
            indices = {r['index'] for r in covered}
            summaries.append(dict(card_id=c['id'], producer=c['producer'], card_sha256=c['card_sha256'],
                paired_card=c.get('paired_card'), expected_tasks=len(m['inputs']), completed_tasks=len(covered),
                missing_tasks=len(m['inputs']) - len(covered), covered_indices=sorted(indices),
                missing_indices=sorted(set(range(len(m['inputs']))) - indices),
                source_events=sum(r['source_entries'] for r in covered),
                processed_events=sum(r['processed_events'] for r in covered),
                settings=c['settings'], donors=c.get('donors', []), mixing_list=c.get('mixing_list')))
        logdir = directory / 'grouped_20261120_050643' if label == 'original' else directory
        campaign = dict(tag=m['tag'], directory=str(directory), output_root=m['output_root'],
            original_manifest_sha256=mh, archive_sha256=ah, source_list_sha256=m['source_list_sha256'],
            source_catalog_sha256=m['source_catalog_sha256'], sample_namespace=m['sample_namespace'],
            source_files=len(m['inputs']), source_events=m['source_entries'],
            expected_tasks=len(configs) * len(m['inputs']), completed_tasks=sum(r['status'] == 'PASS' for r in rows),
            failed_receipts=sum(r['status'] != 'PASS' for r in rows), configurations=summaries,
            lifecycle=lifecycle(logdir / 'logs/workers.log'), tasks=rows)
        result['campaigns'][label] = campaign
        result['tasks'].extend(rows)
        if campaign['failed_receipts']:
            result['status'] = 'FAIL'
    if all(k in manifests for k in CAMPAIGNS):
        old, fast, jet = (manifests[k] for k in ['original', 'gengen_background', 'matched_jet_response'])
        original = next(c for c in old['configurations'] if c['id'] == 'OO_MC_split_GenGen_allCones')
        latest = next(c for c in fast['configurations'] if c.get('submit_enabled'))
        keys = set(original['settings']) | set(latest['settings'])
        result['campaign_comparison'] = dict(same_inputs=old['inputs'] == fast['inputs'] == jet['inputs'],
            same_sample_namespace=old['sample_namespace'] == fast['sample_namespace'] == jet['sample_namespace'],
            fast_gengen_settings_difference={k: {'original': original['settings'].get(k), 'new': latest['settings'].get(k)} for k in sorted(keys) if original['settings'].get(k) != latest['settings'].get(k)},
            gengen_receipts_interchangeable=False,
            gengen_reason='New frozen card, payload, mixing list/donor catalog and campaign identities differ. Complete current GG background does not fulfill original strict-NH or old cones execution identities.',
            matched_jet_response_reuse_from_old_QA=False,
            matched_jet_response_reason='Old jet QA has MatchJets=0; both supplement cards have MatchJets=1 and require matched-jet response. All 1634 supplement tasks are missing.')
    result['checked_utc'] = now()
    result['summary'] = dict(canonical_tasks=len(result['tasks']),
        passed=sum(t['status'] == 'PASS' for t in result['tasks']),
        failed=sum(t['status'] != 'PASS' for t in result['tasks']),
        artifact_verification_modes=dict(Counter(a['verification_mode'] for t in result['tasks'] for a in t.get('artifacts', []))))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temp = args.output.with_suffix('.partial.json')
    temp.write_text(json.dumps(result, indent=2) + '\n')
    temp.replace(args.output)
    print(json.dumps({'output': str(args.output), 'status': result['status'], 'summary': result['summary']}), flush=True)
    return 0 if result['status'] == 'PASS' else 1


if __name__ == '__main__':
    raise SystemExit(main())
