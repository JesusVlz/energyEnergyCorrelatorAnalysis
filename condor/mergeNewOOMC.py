#!/usr/bin/env python3
"""Reduce canonical OO artifacts in bounded batches, retaining independent folds.

The input inventory is frozen from canonical PASS receipts. Original artifacts
are never changed. Each staged source is hash checked before normalization of
the event counter to TH1D; merge_root checks all bins, errors and metadata.
"""
import argparse
import concurrent.futures
import datetime as dt
import fcntl
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

REPO = Path(__file__).resolve().parents[1]


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024**2), b''):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + '.partial')
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def totals(records):
    return {k: sum(r['expected_totals'][k] for r in records)
            for k in ('all_events', 'inclusive_jet_entries', 'eec_entries')}


def stage(record, destination):
    source = Path(record['path'])
    if source.stat().st_size != record['size_bytes']:
        raise ValueError('Source size differs: ' + str(source))
    shutil.copyfile(source, destination)
    if digest(destination) != record['sha256']:
        raise ValueError('Source digest differs: ' + str(source))
    return destination


def publish(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    checksum = digest(source)
    if destination.exists():
        if digest(destination) != checksum:
            raise ValueError('Conflicting published output: ' + str(destination))
        return checksum
    temp = destination.with_name(destination.name + '.partial')
    shutil.copyfile(source, temp)
    if digest(temp) != checksum:
        raise ValueError('Publication checksum differs')
    temp.replace(destination)
    return checksum


def _merge_backend():
    import merge_root as root_merge
    # These per-worker paths are runtime provenance, not physics selections.
    root_merge.RUNTIME_CARD_KEYS = root_merge.RUNTIME_CARD_KEYS | {
        'OOClosureOutputPrefixString', 'PairExportFileString'}
    return root_merge


def _reduce_batch(unit_id, number, batch, work):
    """Serialize checkpoint ownership even if a prior unit parent has exited."""
    work = Path(work)
    with (work / ('batch%04d.lock' % number)).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        return _reduce_batch_locked(unit_id, number, batch, work)


def _reduce_batch_locked(unit_id, number, batch, work):
    """Reduce one independent checkpoint in this process's ROOT runtime."""
    from merge_data_worker import _promote_event_counter
    merge_root = _merge_backend().merge_root
    work = Path(work)
    merged = work / ('batch%04d.root' % number)
    proof = work / ('batch%04d.json' % number)
    if proof.exists():
        saved = json.loads(proof.read_text())
        if saved['source_sha256'] != [r['sha256'] for r in batch] or digest(merged) != saved['sha256']:
            raise ValueError('Changed completed scratch batch')
    else:
        # ROOT UPDATE of many staged cards can wait on the shared /tmp
        # filesystem journal. Bound temporary RAM scratch per batch and
        # persist only the validated reduction/checkpoint on disk.
        memory_parent=Path('/dev/shm')/('jvelazqu_oomc_merge_'+str(os.getuid()))
        byte_count=sum(r['size_bytes'] for r in batch)
        use_memory=(byte_count <= 1536*1024**2 and
                    shutil.disk_usage('/dev/shm').free > byte_count+4*1024**3)
        temporary=None
        if use_memory:
            memory_parent.mkdir(exist_ok=True)
            temporary=tempfile.TemporaryDirectory(prefix=unit_id+'_',dir=memory_parent)
            staging=Path(temporary.name)
        else:
            staging = work / ('stage%04d' % number)
            staging.mkdir(exist_ok=True)
        paths = [staging / ('input%05d.root' % i) for i in range(len(batch))]
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            list(pool.map(stage, batch, paths))
        for path in paths:
            _promote_event_counter(path)
        if merged.exists():
            merged.unlink()  # Only this uncommitted, private scratch product.
        reduced=staging/'reduced.root' if use_memory else merged
        validation = merge_root(paths, reduced, totals(batch))
        if use_memory:
            shutil.copyfile(reduced,merged)
            if digest(merged)!=digest(reduced):
                raise ValueError('Validated batch copy changed')
        save(proof, dict(status='PASS', source_sha256=[r['sha256'] for r in batch],
            sha256=digest(merged), expected_totals=validation['expected_totals'],
            validation=validation))
        if temporary:
            temporary.cleanup()
        else:
            shutil.rmtree(staging)
    return number, str(merged), len(batch)


def run_unit(manifest_path, unit_id, work, output, batch_size, batch_workers=1):
    if batch_workers not in (1, 2):
        raise ValueError('batch_workers must be 1 or 2')
    merge_root = _merge_backend().merge_root
    manifest = json.loads(Path(manifest_path).read_text())
    unit = next(u for u in manifest['units'] if u['id'] == unit_id)
    records = unit['records']
    if not records or len({r['path'] for r in records}) != len(records):
        raise ValueError('Empty or duplicate source selection')
    work = Path(work) / unit_id
    work.mkdir(parents=True, exist_ok=True)
    destination = Path(output) / unit['scope'] / unit['card_id'] / 'merged' / (unit_id + '.root')
    receipt_path = destination.with_suffix('.merge.json')
    if receipt_path.exists():
        previous = json.loads(receipt_path.read_text())
        if (previous['inventory_sha256'] != digest(manifest_path)
                or previous['artifact']['sha256'] != digest(destination)):
            raise ValueError('Previously published unit differs')
        print('ALREADY_COMPLETE', unit_id, flush=True)
        return previous
    batches = [(number, records[first:first + batch_size])
               for number, first in enumerate(range(0, len(records), batch_size))]
    parents_by_number = {}
    completed_inputs = 0
    start = time.monotonic()
    def accept(result):
        nonlocal completed_inputs
        number, merged, input_count = result
        parents_by_number[number] = Path(merged)
        completed_inputs += input_count
        print(json.dumps(dict(unit=unit_id, completed_inputs=completed_inputs,
            total_inputs=len(records), batch_number=number,
            elapsed_seconds=round(time.monotonic()-start,1))), flush=True)
    if batch_workers == 1:
        for number, batch in batches:
            accept(_reduce_batch(unit_id, number, batch, work))
    else:
        # Spawn gives each worker an independent ROOT interpreter and heap.
        # The parent keeps the unit flock until every checkpoint and final
        # reduction passes; children only own their distinct batch paths.
        context = multiprocessing.get_context('spawn')
        with concurrent.futures.ProcessPoolExecutor(
                max_workers=batch_workers, mp_context=context) as pool:
            futures = [pool.submit(_reduce_batch, unit_id, number, batch, work)
                       for number, batch in batches]
            try:
                for future in concurrent.futures.as_completed(futures):
                    accept(future.result())
            except BaseException:
                for future in futures:
                    future.cancel()
                raise
    # Completion order may differ, but reduction/input order never does.
    parents = [parents_by_number[number] for number in range(len(batches))]
    final = work / 'merged.root'
    if final.exists():
        final.unlink()
    validation = merge_root(parents, final, totals(records))
    checksum = publish(final, destination)
    result = dict(status='PASS', unit_id=unit_id, card_id=unit['card_id'], scope=unit['scope'],
        inventory_sha256=digest(manifest_path), inventory=str(Path(manifest_path).resolve()),
        sources=records, source_events=unit.get('source_events'), indices=unit.get('indices'),
        artifact=dict(path=str(destination), sha256=checksum, size_bytes=destination.stat().st_size),
        validation=validation, event_counter_storage='TH1D; only verified private copies normalized',
        completed_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        elapsed_seconds=time.monotonic()-start)
    save(receipt_path, result)
    print('MERGE_COMPLETE', unit_id, str(destination), flush=True)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inventory', type=Path, required=True)
    p.add_argument('--work', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--unit')
    p.add_argument('--workers', type=int, default=2)
    p.add_argument('--batch-size', type=int, default=48)
    p.add_argument('--batch-workers', type=int, default=1, choices=(1, 2))
    args = p.parse_args()
    if args.unit:
        unit_work=args.work/args.unit
        unit_work.mkdir(parents=True,exist_ok=True)
        with (unit_work/'merge.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            run_unit(args.inventory, args.unit, args.work, args.output, args.batch_size,
                     args.batch_workers)
        return
    inventory = json.loads(args.inventory.read_text())
    args.output.mkdir(parents=True, exist_ok=True)
    publish(args.inventory, args.output/'provenance'/'input_inventory.json')
    logdir = args.output/'logs'
    logdir.mkdir(exist_ok=True)
    def execute(unit):
        command = [sys.executable, str(Path(__file__).resolve()), '--inventory', str(args.inventory),
            '--work', str(args.work), '--output', str(args.output), '--unit', unit['id'],
            '--batch-size', str(args.batch_size), '--batch-workers', str(args.batch_workers)]
        with (logdir/(unit['id']+'.merge.log')).open('w') as stream:
            result = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT)
        print('UNIT_FINISHED', unit['id'], result.returncode, flush=True)
        return dict(unit=unit['id'], returncode=result.returncode)
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(execute, inventory['units']))
    save(args.output/'merge_status.json', results)
    if any(r['returncode'] for r in results):
        raise SystemExit('Some units failed; inspect per-unit logs and resume safely')


if __name__ == '__main__':
    main()
