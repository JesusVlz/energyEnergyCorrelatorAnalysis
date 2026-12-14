#!/usr/bin/env python3
"""Frozen nominal OO pair-only DAG stages; large native exports stay in scratch."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import traceback
from types import SimpleNamespace
from urllib.parse import urlsplit
import uuid

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / 'validation/run3Pairs'))
sys.path.insert(0, str(BASE / 'condor'))


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def load(path):
    return json.loads(Path(path).read_text())


def fetch(url, target, checksum=None, size=None):
    target = Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(['xrdcp', '--nopbar', '--retry', '2', '--cksum', 'adler32', '--posc', url, str(target)], check=True)
    if size is not None and target.stat().st_size != size:
        raise ValueError('Downloaded artifact size differs: ' + url)
    if checksum is not None and digest(target) != checksum:
        raise ValueError('Downloaded artifact SHA256 differs: ' + url)
    return target


def remote_parts(url):
    item = urlsplit(url)
    if item.scheme != 'root' or item.hostname != 'eosuser.cern.ch' or item.query or item.fragment:
        raise ValueError('Unexpected output endpoint')
    path = '/' + item.path.lstrip('/')
    if '..' in Path(path).parts or not path.startswith('/eos/user/j/jvelazqu/HIN/eec-outputs/OOMC/'):
        raise ValueError('Unexpected output namespace')
    return 'root://' + item.netloc, path


def upload(path, url):
    remote_parts(url)
    subprocess.run(['xrdcp', '--nopbar', '--retry', '2', '--cksum', 'adler32', '--posc', str(path), url], check=True)


def prefix(index):
    return f'OO_{index:03d}'


def canonical(campaign, stage, index):
    stem = prefix(index) if stage in ('count', 'validate') else stage
    return campaign['output_url'] + '/' + stage + '/' + stem + '.run.json'


def checked_receipt(campaign, campaign_hash, stage, index, directory):
    path = fetch(canonical(campaign, stage, index), directory / (stage + '.run.json'))
    receipt = load(path)
    if (receipt.get('status') != 'COMPLETE' or receipt.get('campaign_sha256') != campaign_hash
            or receipt.get('stage') != stage or receipt.get('index') != index):
        raise ValueError('Upstream stage identity differs')
    names = [r['name'] for r in receipt['artifacts']]
    if len(names) != len(set(names)) or any(Path(n).name != n for n in names):
        raise ValueError('Invalid upstream artifact names')
    for row in receipt['artifacts']:
        if not row['url'].startswith(campaign['output_url'] + '/' + stage + '/'):
            raise ValueError('Upstream artifact outside campaign stage')
    return receipt


def materialize(receipt, name, directory):
    row = next(r for r in receipt['artifacts'] if r['name'] == name)
    return fetch(row['url'], directory / name, row['sha256'], row['bytes'])


def publish(campaign, campaign_hash, stage, index, products, details):
    stem = prefix(index) if stage in ('count', 'validate') else stage
    destination = campaign['output_url'] + '/' + stage + '/' + stem + '/attempt_' + uuid.uuid4().hex
    host, path = remote_parts(destination)
    subprocess.run(['xrdfs', host, 'mkdir', '-p', path], check=True)
    artifacts = []
    for source in sorted(products.iterdir()):
        if not source.is_file():
            raise ValueError('Publication accepts explicit flat products only')
        url = destination + '/' + source.name
        upload(source, url)
        artifacts.append({'name': source.name, 'url': url, 'bytes': source.stat().st_size, 'sha256': digest(source)})
    receipt = {'status': 'COMPLETE', 'campaign': campaign['tag'], 'campaign_sha256': campaign_hash,
               'stage': stage, 'index': index, 'processing_worker_sha256': digest(Path(__file__)),
               'completed_utc': datetime.now(timezone.utc).isoformat(),
               'artifacts': artifacts, **details}
    path = products.parent / 'publication.json'
    save(path, receipt)
    url = canonical(campaign, stage, index)
    host, parent = remote_parts(url.rsplit('/', 1)[0])
    subprocess.run(['xrdfs', host, 'mkdir', '-p', parent], check=True)
    upload(path, url)
    readback = fetch(url, products.parent / 'publication.readback.json', digest(path))
    if readback.read_bytes() != path.read_bytes():
        raise ValueError('Published receipt readback differs')
    return receipt


def checkpoint(campaign, campaign_hash, stage, index, work):
    # A canonical completion is written last. Missing-file responses alone allow
    # work; authentication/storage errors must never be mistaken for absence.
    url = canonical(campaign, stage, index)
    target = work / 'previous.run.json'
    run = subprocess.run(['xrdcp', '--nopbar', url, str(target)], capture_output=True, text=True)
    if run.returncode:
        text = run.stdout + run.stderr
        if any(token in text.lower() for token in ('no such file', 'does not exist', '[3011]', '[4004]')):
            return None
        raise RuntimeError('Cannot check prior completion: ' + text)
    receipt = load(target)
    if (receipt.get('status') != 'COMPLETE' or receipt.get('campaign_sha256') != campaign_hash
            or receipt.get('stage') != stage or receipt.get('index') != index):
        raise ValueError('Conflicting existing completion; refusing overwrite')
    return receipt


def raw_counter(path, expected):
    import ROOT
    source = ROOT.TFile.Open(str(path))
    if not source or source.IsZombie():
        raise ValueError('Unreadable native ROOT')
    try:
        hist = source.Get('nEvents')
        actual = int(hist.GetBinContent(1)) if hist else -1
        if actual != expected:
            raise ValueError(f'Native raw coverage {actual} differs from {expected}')
        return actual
    finally:
        source.Close()


def count(campaign, campaign_hash, index, work, products, smoke=0):
    import batch_pairs as batch
    import export_forest
    import pair_counts as physics
    from frozen_input import stage_frozen_input
    physics.configure_profile(campaign['profile'])
    manifest_path = BASE / 'tasks.json'
    task = dict(load(manifest_path)['tasks'][index])
    source_info = task['input_identity']
    source = work / 'input.root'
    stage_frozen_input(source_info['url'], source, source_info,
        lambda: subprocess.run(['xrdcp', '--nopbar', '--retry', '2', '--cksum', 'adler32', '--posc', source_info['url'], str(source)], check=True))
    import ROOT
    handle = ROOT.TFile.Open(str(source))
    if not handle or handle.IsZombie():
        raise ValueError('Staged forest is unreadable')
    entries = int(handle.Get('hiEvtAnalyzer/HiTree').GetEntries())
    root_uuid = str(handle.GetUUID().AsString())
    handle.Close()
    if entries != source_info['entries'] or root_uuid != source_info['root_uuid']:
        raise ValueError('Staged forest entries/UUID differ from inventory')
    if smoke:
        task.update(entry_limit=min(smoke, task['entry_limit']), scope='BOUNDED_SMOKE_ONLY')
    export = work / 'native/events.jsonl'
    export.parent.mkdir()
    export_forest.export(SimpleNamespace(input=source, output=export, system='OO', sample_namespace=task['sample_namespace'],
        payload=None, card=BASE / 'cards/nominal.input', max_events=task['entry_limit'], profile=campaign['profile'],
        responses=False, parity=bool(smoke), reuse_native=False))
    metadata_path = Path(str(export) + '.metadata.json')
    metadata = load(metadata_path)
    metadata.update(original_input=task['input'], original_input_identity=source_info,
        raw_input_sha256=digest(source), frozen_task_manifest_sha256=digest(manifest_path),
        nominal_worker_sha256=digest(Path(__file__)))
    save(metadata_path, metadata)
    native = Path(metadata['native_outputs'])
    counters = {population: raw_counter(native / (population + '.root'), task['entry_limit']) for population in ('reco', 'gen')}
    effective = {population: (native / (population + '.input')).read_text() for population in ('reco', 'gen')}
    for text in effective.values():
        settings = {fields[0]: fields[1:] for line in text.splitlines() if (fields := line.split('#', 1)[0].split())}
        if (settings['Run3TrackSelection'] != ['Nominal'] or settings['DisableTrackPairEfficiencyCorrection'] != ['1']
                or settings['MinJetPtCut'] != ['10'] or settings['MaxJetPtCut'] != ['5020']):
            raise ValueError('Native card lost nominal/profile/pair-off contract')
    receipt = batch.train(export, products / prefix(index), native / 'reco.jsonl.events.jsonl', metadata_path, task)
    if receipt['event_counts']['raw'] != task['entry_limit']:
        raise ValueError('Count shard does not cover the full expected source')
    shutil.copy2(metadata_path, products / (prefix(index) + '.native_metadata.json'))
    for population, text in effective.items():
        (products / (prefix(index) + '.' + population + '.input')).write_text(text)
    return {'event_counts': receipt['event_counts'], 'native_raw_counters': counters,
            'task': task, 'smoke_events': smoke,
            'persisted_bytes': sum(p.stat().st_size for p in products.iterdir())}


def stage_count(campaign, campaign_hash, index, directory):
    directory.mkdir(parents=True)
    receipt = checked_receipt(campaign, campaign_hash, 'count', index, directory)
    if receipt.get('smoke_events') != 0 or receipt.get('task') != load(BASE / 'tasks.json')['tasks'][index]:
        raise ValueError('Count completion is capped or uses a different task')
    native = materialize(receipt, prefix(index) + '.receipt.json', directory)
    shard = load(native)
    for record in shard['files'].values():
        path = materialize(receipt, record['name'], directory)
        if path.stat().st_size != record['bytes'] or digest(path) != record['sha256']:
            raise ValueError('Published shard differs from internal training receipt')
    return directory


def table_products(result, products):
    import ROOT
    import plot_closure as plots
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    tables = products.parent / 'tables'
    tables.mkdir()
    plots.write_tables(ROOT, result, tables)
    roots = list(tables.glob('trackPairEfficiencyCorrection_OO_*.root'))
    if len(roots) != 1:
        raise ValueError('Expected precisely one OO table')
    shutil.copy2(roots[0], products / 'trackPairEfficiencyCorrection_OO_Nominal.root')


def train(campaign, campaign_hash, work, products):
    import batch_pairs as batch
    import pair_counts as physics
    physics.configure_profile(campaign['profile'])
    inputs = work / 'inputs'
    inputs.mkdir()
    def stage(index):
        return stage_count(campaign, campaign_hash, index, inputs / prefix(index))
    folders = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        for number, folder in enumerate(pool.map(stage, range(campaign['source_files'])), 1):
            folders.append(folder)
            if number % 50 == 0 or number == campaign['source_files']:
                print(f'STAGED_VERIFIED_COUNTS {number}/{campaign["source_files"]}', flush=True)
    merged = work / 'counts'
    merged.mkdir()
    for folder in folders:
        for path in folder.iterdir():
            if path.name.endswith(('.counts.json.gz', '.holdout.jsonl.gz', '.identities.bin.gz', '.receipt.json')):
                path.rename(merged / path.name)
    print('GLOBAL_IDENTITY_AUDIT_AND_COUNT_MERGE_START', flush=True)
    result = batch.merge_training(BASE / 'tasks.json', merged, 'OO', products / 'training.json.gz', work / 'identities.sqlite', min_pairs=10)
    if result['event_counts']['raw'] != campaign['source_events'] or len(result['shards']) != campaign['source_files']:
        raise ValueError('Global training does not cover the complete frozen source')
    table_products(result, products)
    return {'event_counts': result['event_counts'], 'identity_audit': result['identity_audit'],
            'source_files': len(result['shards']), 'training_sha256': digest(products / 'training.json.gz'),
            'physics_qualification': 'CANDIDATE; independent holdout validation follows'}


def training_input(campaign, campaign_hash, work):
    receipt = checked_receipt(campaign, campaign_hash, 'train', -1, work / 'train')
    return materialize(receipt, 'training.json.gz', work / 'train')


def validate(campaign, campaign_hash, index, work, products):
    import batch_pairs as batch
    import pair_counts as physics
    physics.configure_profile(campaign['profile'])
    training = training_input(campaign, campaign_hash, work)
    receipt = checked_receipt(campaign, campaign_hash, 'count', index, work / 'count')
    cache = materialize(receipt, prefix(index) + '.holdout.jsonl.gz', work / 'count')
    output = products / (prefix(index) + '.validation.json.gz')
    result = batch.validate_cache(cache, training, output)
    return {'holdout_events': result['holdout_events'], 'training_sha256': digest(training),
            'source_index': index}


def finalize(campaign, campaign_hash, work, products):
    import batch_pairs as batch
    import pair_counts as physics
    physics.configure_profile(campaign['profile'])
    training = training_input(campaign, campaign_hash, work)
    validation = work / 'validation'
    validation.mkdir()
    def stage(index):
        folder = work / 'validation_inputs' / prefix(index)
        receipt = checked_receipt(campaign, campaign_hash, 'validate', index, folder)
        if receipt['training_sha256'] != digest(training):
            raise ValueError('Validation used another training table')
        source = materialize(receipt, prefix(index) + '.validation.json.gz', folder)
        source.rename(validation / source.name)
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(stage, range(campaign['source_files'])))
    result = batch.merge_validation(training, validation, products / 'candidate.json.gz')
    if result['event_counts']['raw'] != campaign['source_events']:
        raise ValueError('Final source exposure differs')
    table_products(result, products)
    unsupported = result['unsupported_holdout_bins']
    summary = {'campaign': campaign['tag'], 'source_files': campaign['source_files'], 'event_counts': result['event_counts'],
        'training_sha256': digest(training), 'identity_audit': result['identity_audit'],
        'unsupported_holdout_bins': len(unsupported), 'shape_status': result['shape_status'],
        'correction_version': result['correction_version'], 'nominal_only': True,
        'jet_export_range_GeV': [10, 5020], 'minimum_raw_gen_and_reco_pairs_per_cell_and_control': 10,
        'physics_qualification': 'FULL_SAMPLE_CANDIDATE_WITH_INDEPENDENT_DIAGNOSTICS; not automatically activated',
        'finite_training_map_uncertainty': 'NOT_EVALUATED',
        'unsupported_policy': result['invalid_cell_policy'], 'generator_weight_policy': campaign['generator_weight_policy']}
    save(products / 'validation_summary.json', summary)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('count', 'train', 'validate', 'finalize'))
    parser.add_argument('index', type=int)
    parser.add_argument('--work', type=Path, default=Path('pair_work'))
    parser.add_argument('--smoke', type=int, default=0)
    parser.add_argument('--local-only', action='store_true')
    args = parser.parse_args()
    campaign_path = BASE / 'campaign.json'
    campaign = load(campaign_path)
    campaign_hash = digest(campaign_path)
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    products = work / 'products'
    products.mkdir()
    if args.smoke and (args.stage != 'count' or not args.local_only):
        raise ValueError('Smoke is a local-only count stage')
    if args.stage in ('count', 'validate') and not 0 <= args.index < campaign['source_files']:
        raise ValueError('Index outside frozen source inventory')
    if args.stage in ('train', 'finalize') and args.index != -1:
        raise ValueError('Global stage requires index -1')
    if not args.local_only:
        previous = checkpoint(campaign, campaign_hash, args.stage, args.index, work)
        if previous:
            print(json.dumps({'status': 'REUSED_COMPLETE', 'receipt': previous}), flush=True)
            return
    if args.stage == 'count':
        details = count(campaign, campaign_hash, args.index, work, products, args.smoke)
    elif args.stage == 'validate':
        details = validate(campaign, campaign_hash, args.index, work, products)
    else:
        details = globals()[args.stage](campaign, campaign_hash, work, products)
    save(work / 'local_result.json', {'status': 'PASS', 'stage': args.stage, 'index': args.index, **details})
    if not args.local_only:
        publish(campaign, campaign_hash, args.stage, args.index, products, details)
    print(json.dumps({'status': 'PASS', 'stage': args.stage, 'index': args.index, **details}), flush=True)


if __name__ == '__main__':
    try:
        main()
    except Exception:
        traceback.print_exc()
        # Only worker-local diagnostic files; never enumerate a shared tree.
        for path in Path('.').glob('pair_work/native/*.native/*.log'):
            print('NATIVE_DIAGNOSTIC', path, file=sys.stderr)
            with path.open(errors='replace') as stream:
                from collections import deque
                print(''.join(deque(stream, maxlen=80)), file=sys.stderr)
        raise SystemExit(1)
