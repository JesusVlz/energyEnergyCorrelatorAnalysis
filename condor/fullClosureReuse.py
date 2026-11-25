#!/usr/bin/env python3
"""Read-only reuse preflight for unchanged frozen folded-production payloads.

Exit 10 means the canonical receipt definitely does not exist. Every other
failure is fatal, so a corrupt/unreadable receipt never triggers reprocessing.
"""
import argparse
import json
from pathlib import Path
import re
import sys
import tempfile


def require(condition, message):
    if not condition:
        raise ValueError(message)


def validate_receipt(record, config, manifest, shard, normalize):
    require(sorted(a['name'] for a in record['artifacts']) == ['A_raw.root','B_raw.root','artifacts.tar.gz'],
            'Missing, duplicate, or unexpected production artifact')
    rows = [normalize(record, config, manifest, shard, fold) for fold in ('A','B')]
    entries = record['source_entries']
    require(len(entries) == len(record['inputs']) and all(type(n) is int and n > 0 for n in entries),
            'Invalid source entry counts')
    require(sum(entries) == record['processed_expected'], 'Incomplete source coverage')
    require([a+b for a,b in zip(rows[0]['source_entries'],rows[1]['source_entries'])] == entries,
            'A/B coverage differs from sources')
    return rows, entries


def reuse(args, base, worker, normalize):
    manifest = json.loads((base/'campaign.json').read_text())
    require(manifest['profile'] == 'preapproval-v6' and args.phase == 'production', 'Production v6 only')
    require(re.fullmatch('[a-f0-9]{32}', args.attempt), 'Invalid attempt')
    require(re.fullmatch('[a-f0-9]{64}', args.archive_sha256), 'Invalid payload digest')
    if 'archive_sha256' in manifest:
        require(manifest['archive_sha256'] == args.archive_sha256, 'Payload identity differs')
    manifest['archive_sha256'] = args.archive_sha256
    config = next(c for c in manifest['configurations'] if c['id'] == args.card_id)
    require(config['submit_enabled'] and config['producer'] == 'folded', 'Expected enabled folded producer')
    require(0 <= args.shard < len(manifest['samples'][config['sample']]['shards']), 'Invalid shard')
    require(worker.sha256(base/config['card']) == config['card_sha256'], 'Frozen card differs')
    url = config['output_url']+'/production/job%05d.run.json'%args.shard
    if not worker.remote_exists(url):
        return None
    with tempfile.TemporaryDirectory(prefix='reuse-', dir=base.parent) as temporary:
        scratch = Path(temporary)
        worker.copy(url, scratch/'before.json')
        receipt_hash = worker.sha256(scratch/'before.json')
        record = json.loads((scratch/'before.json').read_text())
        rows, entries = validate_receipt(record, config, manifest, args.shard, normalize)
        for i, item in enumerate(record['artifacts']):
            # xrdcp refuses existing local destinations: each artifact gets its own.
            local = scratch/('artifact_%d'%i)
            worker.copy(item['url'], local)
            require(local.stat().st_size == item['size'] and worker.sha256(local) == item['sha256'],
                    'Prior artifact size/checksum mismatch')
        worker.copy(url, scratch/'after.json')
        require(worker.sha256(scratch/'after.json') == receipt_hash, 'Canonical receipt changed during reuse')
        return dict(status='ALREADY_COMPLETE', receipt_url=url, receipt_sha256=receipt_hash,
                    job_sha256=record['job_sha256'], requested_attempt=args.attempt,
                    source_attempt=Path(rows[0]['path']).parent.name,
                    control_sha256=worker.sha256(Path(__file__)), canonical_unchanged=True,
                    artifacts_verified=len(record['artifacts']), processed_events=sum(entries))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('card_id')
    parser.add_argument('shard', type=int)
    parser.add_argument('archive_sha256')
    parser.add_argument('phase')
    parser.add_argument('attempt')
    args = parser.parse_args()
    base = Path.cwd()
    sys.path.insert(0, str(base/'condor'))
    import run3_mc_worker as worker
    from mergeRun3MC import normalize_v6_artifact
    result = reuse(args, base, worker, normalize_v6_artifact)
    if result is None:
        print('NO_CANONICAL_RECEIPT: running frozen worker', flush=True)
        return 10
    print(json.dumps(result, sort_keys=True), flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
