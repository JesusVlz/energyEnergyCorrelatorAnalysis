#!/usr/bin/env python3
"""Merge receipt-bound OO MC outputs per card, preserving A/B and a combined sum.

Every original is SHA256 checked in local scratch before event-counter promotion.
The existing strict merge_root backend validates all histogram cells, squared
errors, axes, invariant cards, metadata and event totals. Originals are read only.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
import time
from urllib.parse import urlsplit
import zlib

import merge_root as backend
from merge_data_worker import _promote_event_counter

backend.RUNTIME_CARD_KEYS |= {'OOClosureOutputPrefixString', 'PairExportFileString'}
CARD_IDS = ('OO_MC_split_Nominal_allCones', 'OO_MC_split_GenGen')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024**2), b''):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def run(command, **kwargs):
    return subprocess.run([str(x) for x in command], check=True, **kwargs)


def remote_parts(url):
    u = urlsplit(url)
    require(u.scheme == 'root' and u.hostname == 'eosuser.cern.ch' and
            u.path.startswith('//eos/user/j/jvelazqu/HIN/eec-outputs/newOOMC/'),
            'Unexpected publication URL')
    return 'root://' + u.hostname, '/' + u.path.lstrip('/')


def ensure_absent(url):
    host, path = remote_parts(url)
    result = subprocess.run(['xrdfs', host, 'stat', path], text=True, capture_output=True)
    require(result.returncode != 0 and
            ('[3011]' in result.stderr + result.stdout or
             'No such file or directory' in result.stderr + result.stdout),
            'Publication target exists or absence cannot be established: ' + url)


def upload(path, url):
    host, remote = remote_parts(url)
    run(['xrdfs', host, 'mkdir', '-p', remote.rsplit('/', 1)[0]])
    run(['xrdcp', '--nopbar', '--retry', '3', '--cksum', 'adler32', '--posc', path, url])
    result = run(['xrdfs', host, 'query', 'checksum', remote], capture_output=True, text=True)
    checksum = 1
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024**2), b''):
            checksum = zlib.adler32(block, checksum)
    require(result.stdout.split()[-1].lower().lstrip('0') ==
            ('%08x' % (checksum & 0xffffffff)).lstrip('0'), 'Publication checksum differs')


def stage(task):
    record, target, local = task
    require(not target.exists(), 'Scratch input exists')
    if local:
        shutil.copyfile(record['path'], target)
    else:
        run(['xrdcp', '--nopbar', '--retry', '3', '--cksum', 'adler32', record['url'], target])
    require(target.stat().st_size == record['size_bytes'], 'Input size differs: ' + record['url'])
    require(sha256(target) == record['sha256'], 'Input SHA256 differs: ' + record['url'])
    return str(target)


def check_source(path, record, card_id):
    rootfile = backend._open(path)
    try:
        expected = {'DataType': 10, 'McCorrelationType': 0 if card_id == CARD_IDS[0] else 3,
                    'BackgroundMethods': 7 if card_id == CARD_IDS[0] else 0,
                    'DisableTrackPairEfficiencyCorrection': 0 if card_id == CARD_IDS[0] else 1,
                    'MatchJets': 0, 'MinPairTrackPt': 2, 'TrackEtaCut': 2.4,
                    'MinTrackPtCut': .5, 'MaxTrackPtCut': 500, 'VertexMaxDistance': 3,
                    'Run3JEC': 1, 'Run3JetID': 1, 'ApplyJetVeto': 1,
                    'MinJetPtCut': 40, 'MaxEventsPerFile': 0, 'SubeventCut': 2}
        for key, value in expected.items():
            obj = rootfile.Get('JCard/' + key)
            actual = backend._card_value(obj)['value'] if obj else None
            require(actual is not None and len(actual) == 1 and
                    abs(actual[0] - value) <= max(1.e-6, abs(value) * 1.e-6),
                    'Unexpected MC card ' + key + ': ' + str(actual))
        events = rootfile.Get('nEvents')
        require(events and events.GetBinContent(1) == record['expected_raw_events'],
                'Raw event count differs from source fold receipt')
    finally:
        rootfile.Close()


def checked_merge(paths, output, expected_events, label):
    started = time.monotonic()
    result = backend.merge_root(paths, output, {'all_events': expected_events})
    print(json.dumps({'stage': label, 'status': result['status'],
                      'all_events': result['expected_totals']['all_events'],
                      'output_bytes': output.stat().st_size,
                      'elapsed_seconds': round(time.monotonic() - started, 2)}), flush=True)
    return result


def merge_fold(card, fold, records, work, batch_size, local_stage):
    folder = work / fold
    folder.mkdir()
    parents, reports = [], []
    for number, first in enumerate(range(0, len(records), batch_size)):
        batch = records[first:first + batch_size]
        staging = folder / ('stage%03d' % number)
        staging.mkdir()
        paths = [staging / ('source%05d.root' % row['index']) for row in batch]
        with ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(stage, [(row, path, local_stage) for row, path in zip(batch, paths)]))
        for row, path in zip(batch, paths):
            check_source(path, row, card['card_id'])
            _promote_event_counter(path)
        parent = folder / ('batch%03d.root' % number)
        validation = checked_merge(paths, parent, sum(r['expected_raw_events'] for r in batch),
                                   fold + '_batch%03d' % number)
        proof = work / ('%s_batch%03d.validation.json' % (fold, number))
        save(proof, {'fold': fold, 'input_records': batch, 'artifact_sha256': sha256(parent),
                     'artifact_size_bytes': parent.stat().st_size, 'validation': validation})
        parents.append(parent)
        reports.append(proof)
        shutil.rmtree(staging)
    output = work / ('merged_' + card['card_id'] + '_' + fold + '.root')
    validation = checked_merge(parents, output, sum(r['expected_raw_events'] for r in records), fold + '_FINAL')
    proof = work / (fold + '.validation.json')
    save(proof, {'fold': fold, 'input_count': len(records), 'validation': validation,
                 'artifact_sha256': sha256(output), 'artifact_size_bytes': output.stat().st_size})
    reports.append(proof)
    shutil.rmtree(folder)
    return output, validation, reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--card', choices=CARD_IDS, required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--smoke-inputs', type=int, default=0,
                        help='Use first N per fold; automatically disables publication')
    parser.add_argument('--local-stage', action='store_true', help='Smoke tests only')
    args = parser.parse_args()
    require(args.smoke_inputs >= 0 and (not args.local_stage or args.smoke_inputs > 0),
            'Local staging requires an explicitly partial smoke test')
    manifest = json.loads(args.manifest.read_text())
    manifest_sha = sha256(args.manifest)
    inventory_path = args.manifest.parent / manifest['inventory_file']
    require(sha256(inventory_path) == manifest['inventory_sha256'], 'Inventory SHA differs')
    for name, digest in manifest['helper_sha256'].items():
        require(sha256(args.manifest.parent / name) == digest, 'Merge helper SHA differs: ' + name)
    inventory = json.loads(inventory_path.read_text())
    card = next(c for c in inventory['cards'] if c['card_id'] == args.card)
    require(sha256(args.manifest.parent / (args.card + '.input')) == card['card_sha256'],
            'Frozen card SHA differs')
    for fold in ('A', 'B'):
        require([r['index'] for r in card['folds'][fold]] == list(range(817)), 'Missing/repeated source indices')
        require(all(r['fold'] == fold for r in card['folds'][fold]), 'Fold membership differs')
    work = args.work.resolve()
    require(not str(work).startswith(('/afs/', '/eos/')), 'Merge requires local scratch')
    work.mkdir(parents=True, exist_ok=False)
    publication_base = manifest['output_base_url'] + '/' + args.card + '/'
    names = ['merged_' + args.card + suffix for suffix in ('_A.root', '_B.root', '.root', '.audit.tar.gz', '.merge.json')]
    if not args.smoke_inputs:
        for name in names:
            ensure_absent(publication_base + name)
    outputs, fold_validations, proofs = [], {}, []
    started = time.monotonic()
    for fold in ('A', 'B'):
        records = card['folds'][fold]
        if args.smoke_inputs:
            records = records[:args.smoke_inputs]
        output, validation, reports = merge_fold(card, fold, records, work,
            manifest['batch_size'], args.local_stage)
        outputs.append(output)
        fold_validations[fold] = validation
        proofs.extend(reports)
    combined = work / ('merged_' + args.card + '.root')
    expected = sum(v['expected_totals']['all_events'] for v in fold_validations.values())
    validation = checked_merge(outputs, combined, expected, 'COMBINED_A_PLUS_B')
    save(work / 'combined.validation.json', validation)
    proofs.append(work / 'combined.validation.json')
    outputs.append(combined)
    archive = work / ('merged_' + args.card + '.audit.tar.gz')
    with tarfile.open(archive, 'w:gz') as bundle:
        for path in [args.manifest, inventory_path, args.manifest.parent / (args.card + '.input'), *proofs]:
            bundle.add(path, arcname=path.name, recursive=False)
    outputs.append(archive)
    report = {'status': 'SMOKE_PASS_NO_PUBLICATION' if args.smoke_inputs else 'PASS',
              'card_id': args.card, 'source_cluster': 9823786, 'manifest_sha256': manifest_sha,
              'inventory_sha256': manifest['inventory_sha256'], 'card_sha256': card['card_sha256'],
              'helper_sha256': manifest['helper_sha256'], 'folds': {f: {
                  'input_count': min(args.smoke_inputs, 817) if args.smoke_inputs else 817,
                  'raw_events': v['expected_totals']['all_events'],
                  'root_validation_status': v['status']} for f, v in fold_validations.items()},
              'combined_raw_events': expected, 'combined_validation_status': validation['status'],
              'combined_population': 'A plus B, includes pair-map training; use separate B for independent holdout',
              'event_counter_storage': 'TH1D; only verified scratch copies promoted',
              'limitations': ['Histogram merging does not establish physics closure.',
                  'Finite pair-map uncertainty is not evaluated.',
                  'Keep A and B separate for independent closure analyses.'],
              'completed_utc': datetime.now(timezone.utc).isoformat(),
              'elapsed_seconds': time.monotonic() - started,
              'artifacts': [{'name': path.name, 'url': publication_base + path.name,
                             'size_bytes': path.stat().st_size, 'sha256': sha256(path)} for path in outputs]}
    receipt = work / ('merged_' + args.card + '.merge.json')
    save(receipt, report)
    if not args.smoke_inputs:
        require(expected == inventory['total_source_events'] == 99668000, 'Combined source coverage differs')
        for path in outputs:
            upload(path, publication_base + path.name)
        upload(receipt, publication_base + receipt.name)
    print(json.dumps({'status': report['status'], 'card': args.card,
                      'combined_raw_events': expected, 'receipt': str(receipt),
                      'output_base_url': publication_base}), flush=True)


if __name__ == '__main__':
    main()
