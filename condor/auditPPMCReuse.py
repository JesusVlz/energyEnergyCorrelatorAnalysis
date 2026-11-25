#!/usr/bin/env python3
"""Audit original ppMC canonical receipts and all artifact bytes, without writes to EOS.

The JSON cache records original production identities, never replacement identities.
On a subsequent scan a verified artifact is reused only if the receipt and its
file metadata are unchanged. Delete the cache to force every byte to be reread.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import re
import tarfile
import time
from urllib.parse import urlsplit

SCHEMA = 'ppmc-original-reuse-full-sha256-v1'


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def metadata(path):
    s = Path(path).stat()
    return dict(size_bytes=s.st_size, device=s.st_dev, inode=s.st_ino,
                mtime_ns=s.st_mtime_ns, ctime_ns=s.st_ctime_ns)


def mounted(url):
    parsed = urlsplit(url)
    if (parsed.scheme != 'root' or parsed.netloc != 'eosuser.cern.ch'
            or parsed.query or parsed.fragment):
        raise ValueError('Unexpected artifact host or URL: ' + url)
    path = Path('/' + parsed.path.lstrip('/'))
    if '..' in path.parts or not str(path).startswith('/eos/user/j/jvelazqu/HIN/eec-outputs/ppMC/'):
        raise ValueError('Unexpected production path: ' + str(path))
    return path


def frozen(campaign):
    group = json.loads((campaign / 'grouping.json').read_text())
    archive = campaign / 'analysis_payload.tar.gz'
    if digest(archive) != group['archive_sha256']:
        raise ValueError('Original payload archive SHA-256 differs')
    with tarfile.open(archive) as handle:
        raw = handle.extractfile('analysis/campaign.json').read()
        manifest_sha = hashlib.sha256(raw).hexdigest()
        if manifest_sha != group['analysis_manifest_sha256']:
            raise ValueError('Original analysis manifest SHA-256 differs')
        manifest = json.loads(raw)
        for config in manifest['configurations']:
            if config['submit_enabled']:
                raw_card = handle.extractfile('analysis/' + config['card']).read()
                if hashlib.sha256(raw_card).hexdigest() != config['card_sha256']:
                    raise ValueError('Original frozen card SHA-256 differs: ' + config['id'])
    return manifest, manifest_sha, group['archive_sha256']


def audit(config, index, manifest, manifest_sha, archive_sha, cached):
    prefix = config['output_url'] + '/job%05d' % index
    receipt_url = prefix + '.run.json'
    path = mounted(receipt_url)
    row = dict(card_id=config['id'], index=index, receipt_path=str(path),
               receipt_url=receipt_url, status='FAIL', checked_utc=now())
    try:
        before = metadata(path)
        raw = path.read_bytes()
        if metadata(path) != before:
            raise ValueError('Receipt changed during read')
        receipt_sha = hashlib.sha256(raw).hexdigest()
        row.update(receipt_sha256=receipt_sha, receipt_stat=before)
        receipt = json.loads(raw)
        item = manifest['inputs'][index]
        identity_fields = dict(campaign=manifest['tag'], card_id=config['id'], index=index,
                               input=item, archive_sha256=archive_sha, card_sha256=config['card_sha256'])
        identity = hashlib.sha256(json.dumps(identity_fields, sort_keys=True).encode()).hexdigest()
        if any(receipt.get(k) != v for k, v in identity_fields.items()):
            raise ValueError('Original receipt identity fields differ')
        roots = ({'A.root', 'B.root'} if config['producer'] == 'folded' else
                 {'pairs.native__reco.root', 'pairs.native__gen.root'} if config['producer'] == 'pairs' else
                 {'raw.root'})
        artifacts = receipt.get('artifacts', [])
        if (receipt.get('status') != 'PASS' or receipt.get('job_sha256') != identity
                or receipt.get('smoke_events') != 0 or receipt.get('source_entries') != item['entries']
                or receipt.get('runtime_manifest_sha256') != manifest_sha
                or len(artifacts) != len(roots) + 1
                or {a['name'] for a in artifacts} != roots | {'artifacts.tar.gz'}):
            raise ValueError('Incomplete or conflicting original receipt')
        reports = receipt.get('validation', [])
        if not reports or any(not r.get('coverage') or not r.get('contract') for r in reports):
            raise ValueError('Missing original native validation')
        if config['producer'] == 'folded' and {r.get('fold') for r in reports} != {'A', 'B'}:
            raise ValueError('Missing original folded validation')
        if config['producer'] == 'pairs' and {r.get('card_id') for r in reports} != {config['id'], config['paired_card']}:
            raise ValueError('Missing original paired validation')
        old = {}
        if (cached and cached.get('status') == 'PASS' and cached.get('receipt_sha256') == receipt_sha
                and cached.get('job_sha256') == identity):
            old = {a['name']: a for a in cached.get('artifacts', [])}
        checked = []
        attempt_urls = set()
        read_bytes = 0
        for entry in artifacts:
            attempt = entry['url'].rsplit('/', 1)[0]
            if (not re.fullmatch(re.escape(prefix) + r'/attempt_[0-9a-f]{32}', attempt)
                    or entry['url'] != attempt + '/' + entry['name']
                    or not re.fullmatch(r'[0-9a-f]{64}', entry['sha256'])):
                raise ValueError('Artifact is outside original task attempt: ' + entry['name'])
            attempt_urls.add(attempt)
            artifact_path = mounted(entry['url'])
            stat = metadata(artifact_path)
            if stat['size_bytes'] != entry['size_bytes']:
                raise ValueError('Artifact size differs: ' + entry['name'])
            previous = old.get(entry['name'], {})
            reuse = (previous.get('url') == entry['url'] and previous.get('sha256') == entry['sha256']
                     and previous.get('stat') == stat and previous.get('full_sha256_verified') is True)
            if not reuse:
                actual = digest(artifact_path)
                read_bytes += stat['size_bytes']
                if actual != entry['sha256']:
                    raise ValueError('Artifact SHA-256 differs: ' + entry['name'])
            if metadata(artifact_path) != stat:
                raise ValueError('Artifact changed during verification: ' + entry['name'])
            checked.append(dict(**entry, path=str(artifact_path), stat=stat,
                                full_sha256_verified=True, cache_reused=reuse,
                                bytes_verified_utc=previous.get('bytes_verified_utc') if reuse else now()))
        if len(attempt_urls) != 1 or metadata(path) != before:
            raise ValueError('Receipt attempt conflict or receipt changed during audit')
        row.update(status='PASS', job_sha256=identity, artifacts=checked,
                   source_entries=item['entries'], producer=config['producer'],
                   original_runtime_manifest_sha256=manifest_sha,
                   bytes_hashed_this_scan=read_bytes, checked_utc=now())
    except Exception as error:
        row.update(error=type(error).__name__ + ': ' + str(error), checked_utc=now())
    return row


def save(path, report):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp.%d' % os.getpid())
    with temporary.open('w') as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def run(args):
    started = time.monotonic()
    manifest, manifest_sha, archive_sha = frozen(args.campaign)
    old = json.loads(args.cache.read_text()) if args.cache.exists() else {}
    old_rows = {}
    validator_sha = digest(__file__)
    if (old.get('schema_version') == SCHEMA and old.get('validator_sha256') == validator_sha
            and old.get('original_manifest_sha256') == manifest_sha and old.get('archive_sha256') == archive_sha):
        old_rows = {(r['card_id'], r['index']): r for r in old.get('tasks', [])}
    configs = [c for c in manifest['configurations'] if c['submit_enabled']]
    tasks = []
    for config in configs:
        directory = mounted(config['output_url'])
        for path in directory.glob('job*.run.json'):
            match = re.fullmatch(r'job(\d{5})\.run\.json', path.name)
            if not match or not 0 <= int(match[1]) < len(manifest['inputs']):
                raise ValueError('Unexpected canonical receipt: ' + str(path))
            tasks.append((config, int(match[1])))
    tasks.sort(key=lambda item: (item[0]['id'], item[1]))
    report = dict(schema_version=SCHEMA, validator_sha256=validator_sha, status='RUNNING',
                  original_campaign=manifest['tag'], original_campaign_path=str(args.campaign),
                  original_manifest_sha256=manifest_sha, archive_sha256=archive_sha,
                  original_native_sha256=manifest['runtime_sha256']['eecAnalysis'],
                  started_utc=now(), checked_utc=None, workers=args.workers,
                  inventory_receipts=len(tasks), expected_tasks=len(configs) * len(manifest['inputs']),
                  tasks=[], summary={})
    # Keep verified rows until their rescan completes so interruption is resumable.
    rows = {key: value for key, value in old_rows.items()
            if key in {(c['id'], i) for c, i in tasks}}
    finished = 0
    scanned_rows = []
    def checkpoint(final=False):
        report['tasks'] = sorted(rows.values(), key=lambda r: (r['card_id'], r['index']))
        report['summary'] = dict(scanned=finished, total=len(tasks),
                                passed=sum(r['status'] == 'PASS' for r in scanned_rows),
                                failed=sum(r['status'] != 'PASS' for r in scanned_rows),
                                bytes_hashed_this_scan=sum(r.get('bytes_hashed_this_scan', 0) for r in scanned_rows),
                                wall_seconds=round(time.monotonic() - started, 3))
        if final:
            report['status'] = 'PASS' if report['summary']['failed'] == 0 else 'FAIL'
            report['checked_utc'] = now()
        save(args.cache, report)
        print(json.dumps(dict(status=report['status'], **report['summary'])), flush=True)
    checkpoint()
    last_save = time.monotonic()
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = [executor.submit(audit, c, i, manifest, manifest_sha, archive_sha,
                                   old_rows.get((c['id'], i))) for c, i in tasks]
        for future in as_completed(futures):
            row = future.result()
            rows[(row['card_id'], row['index'])] = row
            scanned_rows.append(row)
            finished += 1
            if row['status'] != 'PASS':
                print(json.dumps(row), flush=True)
            if finished % 25 == 0 or time.monotonic() - last_save >= 10:
                checkpoint()
                last_save = time.monotonic()
    checkpoint(final=True)
    return 0 if report['status'] == 'PASS' else 1


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign', type=Path, required=True)
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=6)
    args = parser.parse_args()
    if not 1 <= args.workers <= 8:
        parser.error('Use between one and eight I/O threads')
    raise SystemExit(run(args))
