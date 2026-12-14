"""Verify frozen pair holdout shards sequentially during global training.

The training worker replaces its stage_count with this module's stage_count,
moves *.streamed_holdout.json beside the count/identity shards, then calls
install_streaming() before batch_pairs.merge_training. That merge only records
the returned holdout path; it must never open it after checked_file returns.
Validation jobs continue to fetch their own holdout shards normally.
"""
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlsplit


SCHEMA = 'OO-lowpt-streamed-holdout-v1'
SIDE_SUFFIX = '.streamed_holdout.json'
VERIFIED_SUFFIX = '.streamed_holdout.verified.json'
FILE_SUFFIXES = {'counts': '.counts.json.gz', 'identities': '.identities.bin.gz',
                 'holdout': '.holdout.jsonl.gz'}


def _worker():
    import nominal_pair_worker
    return nominal_pair_worker


def _file_row(row, name):
    if not isinstance(row, dict) or row.get('name') != name or Path(name).name != name:
        raise ValueError('Invalid frozen shard artifact name')
    checksum = row.get('sha256', '')
    size = row.get('bytes')
    if (not isinstance(checksum, str) or len(checksum) != 64
            or any(character not in '0123456789abcdef' for character in checksum)
            or type(size) is not int or size < 0):
        raise ValueError('Frozen shard artifact requires SHA256 and byte size')
    return {'name': name, 'sha256': checksum, 'bytes': size}


def _artifact(worker, campaign, row, name):
    result = _file_row(row, name)
    url = row.get('url')
    if not isinstance(url, str):
        raise ValueError('Frozen shard artifact requires its publication URL')
    parsed = urlsplit(url)
    if (parsed.scheme != 'root' or parsed.netloc != 'eosuser.cern.ch'
            or parsed.query or parsed.fragment
            or not url.startswith(campaign['output_url'] + '/count/')
            or Path(parsed.path).name != name):
        raise ValueError('Holdout artifact is outside the frozen count namespace')
    worker.remote_parts(url)
    return dict(result, url=url)


def _new_json(worker, path, value):
    if path.exists():
        raise ValueError('Streaming verification requires fresh scratch: ' + str(path))
    worker.save(path, value)


def stage_count(campaign, campaign_hash, index, directory):
    """Stage count/identity bytes and a bound descriptor for deferred holdout."""
    worker = _worker()
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=False)
    tasks = worker.load(worker.BASE / 'tasks.json')['tasks']
    if type(index) is not int or not 0 <= index < len(tasks):
        raise ValueError('Count index is outside the frozen task manifest')
    receipt = worker.checked_receipt(campaign, campaign_hash, 'count', index, directory)
    if receipt.get('smoke_events') != 0 or receipt.get('task') != tasks[index]:
        raise ValueError('Count completion is capped or uses a different task')
    prefix = worker.prefix(index)
    native = worker.materialize(receipt, prefix + '.receipt.json', directory)
    shard = worker.load(native)
    if shard.get('task') != tasks[index]:
        raise ValueError('Internal shard task differs from the frozen manifest')
    files = shard.get('files')
    if not isinstance(files, dict) or set(files) != set(FILE_SUFFIXES):
        raise ValueError('Internal shard must contain counts, identities and holdout')
    published = {row['name']: row for row in receipt['artifacts']}
    artifacts = {}
    for kind, suffix in FILE_SUFFIXES.items():
        name = prefix + suffix
        internal = _file_row(files[kind], name)
        artifact = _artifact(worker, campaign, published[name], name)
        if internal != {key: artifact[key] for key in internal}:
            raise ValueError('Published shard differs from internal training receipt')
        artifacts[kind] = artifact
    for kind in ('counts', 'identities'):
        row = artifacts[kind]
        path = worker.materialize(receipt, row['name'], directory)
        if path.stat().st_size != row['bytes'] or worker.digest(path) != row['sha256']:
            raise ValueError('Staged shard differs from internal training receipt')
    sidecar = {'schema': SCHEMA, 'campaign_sha256': campaign_hash,
               'output_url': campaign['output_url'], 'index': index,
               'count_receipt_sha256': worker.digest(directory / 'count.run.json'),
               'shard_receipt_name': native.name,
               'shard_receipt_sha256': worker.digest(native),
               'artifact': artifacts['holdout']}
    _new_json(worker, directory / (prefix + SIDE_SUFFIX), sidecar)
    return directory


def install_streaming():
    """Patch holdout verification for this process's global-training stage only.

    Every payload is downloaded and verified in full before its deletion. The
    original checked_file is returned so an embedding caller can restore it.
    This function must not be installed in count, validation or finalization.
    """
    import batch_pairs
    worker = _worker()
    campaign_path = worker.BASE / 'campaign.json'
    campaign = worker.load(campaign_path)
    campaign_hash = worker.digest(campaign_path)
    worker.remote_parts(campaign['output_url'])
    original = batch_pairs.checked_file
    if getattr(original, '_lowpt_streaming', False):
        raise ValueError('Streaming holdout verification is already installed')

    def checked_file(directory, receipt, kind):
        if kind != 'holdout':
            return original(directory, receipt, kind)
        directory = Path(directory)
        record = receipt['files']['holdout']
        name = record.get('name', '')
        suffix = FILE_SUFFIXES['holdout']
        if not isinstance(name, str) or not name.endswith(suffix):
            raise ValueError('Invalid streamed holdout filename')
        prefix = name[:-len(suffix)]
        internal = _file_row(record, name)
        sidecar_path = directory / (prefix + SIDE_SUFFIX)
        sidecar = worker.load(sidecar_path)
        index = sidecar.get('index')
        if (sidecar.get('schema') != SCHEMA
                or sidecar.get('campaign_sha256') != campaign_hash
                or sidecar.get('output_url') != campaign['output_url']
                or type(index) is not int or not 0 <= index < campaign['source_files']
                or worker.prefix(index) != prefix):
            raise ValueError('Streamed holdout descriptor belongs to another campaign/shard')
        receipt_name = prefix + '.receipt.json'
        receipt_path = directory / receipt_name
        if (sidecar.get('shard_receipt_name') != receipt_name
                or sidecar.get('shard_receipt_sha256') != worker.digest(receipt_path)
                or worker.load(receipt_path) != receipt):
            raise ValueError('Streamed holdout descriptor is bound to another receipt')
        artifact = _artifact(worker, campaign, sidecar.get('artifact'), name)
        if internal != {key: artifact[key] for key in internal}:
            raise ValueError('Streamed holdout URL/checksum/size differs from its receipt')
        target = directory / name
        verification_path = directory / (prefix + VERIFIED_SUFFIX)
        if target.exists() or verification_path.exists():
            raise ValueError('Streamed holdout verification requires fresh scratch')
        worker.fetch(artifact['url'], target, artifact['sha256'], artifact['bytes'])
        actual_size = target.stat().st_size
        actual_hash = worker.digest(target)
        if actual_size != artifact['bytes'] or actual_hash != artifact['sha256']:
            raise ValueError('Streamed holdout differs after full-byte verification')
        verification = {'schema': SCHEMA, 'status': 'VERIFIED_FULL_BYTES',
                        'campaign_sha256': campaign_hash, 'index': index,
                        'artifact': artifact, 'actual_sha256': actual_hash,
                        'actual_bytes': actual_size,
                        'shard_receipt_sha256': sidecar['shard_receipt_sha256'],
                        'descriptor_sha256': worker.digest(sidecar_path),
                        'verified_utc': datetime.now(timezone.utc).isoformat()}
        _new_json(worker, verification_path, verification)
        target.unlink()
        return target

    checked_file._lowpt_streaming = True
    batch_pairs.checked_file = checked_file
    return original
