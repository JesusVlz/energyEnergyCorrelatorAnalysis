#!/usr/bin/env python3
"""Verify existing pair-training artifacts and metadata; ROOT comparisons stay native.

Only two named nominal configurations and four explicit receipt/artifact paths are
read. This never scans forests, derives a map, or promotes a closure status.
"""
import argparse
import csv as csv_module
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
from urllib.parse import urlsplit

REPO = Path(__file__).resolve().parents[2]
CONFIG = {'OO': 'OO_MC_PairExport_Nominal_RecoReco',
          'pp': 'ppRef_MC_PairExport_Nominal_RecoReco_noJetID'}
STATUSES = {'train': 'TRAINING_COMPLETE_CANDIDATE',
            'finalize': 'FULL_PAIR_DIAGNOSTICS_COMPLETE_NOT_QUALIFIED'}

def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as source:
        for block in iter(lambda: source.read(1024*1024), b''):
            h.update(block)
    return h.hexdigest()

def require(condition, message):
    if not condition:
        raise ValueError(message)

def read_checked(path, expected):
    path = Path(path)
    require(path.stat().st_size <= 32*1024*1024, 'Receipt/job exceeds bounded size')
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == expected, 'Receipt/job SHA256 mismatch: '+str(path))
    return json.loads(data)

def mounted_path(url):
    parsed = urlsplit(url)
    require(parsed.scheme == 'root' and parsed.hostname == 'eoscms.cern.ch'
            and not parsed.query and not parsed.fragment, 'Unsupported artifact endpoint')
    path = Path('/'+parsed.path.lstrip('/'))
    require(str(path).startswith('/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/'),
            'Artifact outside explicit historical output scope')
    require('..' not in path.parts, 'Unsafe artifact path')
    return path

def member(archive, name, output):
    # Read one exact member, never extract a supplied pathname or link.
    with tarfile.open(archive) as tar:
        info = tar.getmember(name)
        require(info.isfile() and info.size <= 128*1024*1024, 'Invalid or oversized selected member')
        with tar.extractfile(info) as source, output.open('xb') as destination:
            shutil.copyfileobj(source, destination)
    return output

def document(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as source:
        return json.load(source)

def validate_documents(system, metadata, tasks_file, training_file, candidate_file, train_receipt, final_receipt):
    tasks = document(tasks_file)['tasks']; trained = document(training_file); candidate = document(candidate_file)
    require(len(tasks) == train_receipt['tasks'], 'Training task coverage differs')
    namespaces = {task['sample_namespace'] for task in tasks}
    require(len(namespaces) == 1 and all(task['system'] == system for task in tasks), 'Mixed namespaces/systems')
    require(len({task['file_index'] for task in tasks}) == len(tasks), 'Repeated training file index')
    checksum = digest(tasks_file)
    require(checksum == metadata['provenance']['input_sha256'] == trained['input_sha256'] == candidate['input_sha256'], 'Installed table/task hash differs')
    training_hash = digest(training_file)
    require(training_hash == train_receipt['training_sha256'] == final_receipt['training_sha256'] == candidate['training_sha256'], 'Training/candidate binding differs')
    for value in (trained, candidate):
        require(value['system'] == system and value['correction_version'] == metadata['metadata']['Run3PairCorrectionVersion'], 'Version/system differs')
        require(value['fold_algorithm'] == metadata['provenance']['fold_algorithm'], 'Fold algorithm differs')
        require(value['tracking_contracts'][system]['selection'] == 'Nominal', 'Non-nominal tracking derivation')
        require(value['tracking_contracts'][system]['payload_sha256'] == metadata['metadata']['Run3SingleTrackPayloadSHA256'], 'Single-track payload differs')
        require(value['identity_audit']['status'] == 'PASS', 'Historical global identity audit did not pass')
        require(value['event_counts'] == train_receipt['event_counts'] == final_receipt['event_counts'], 'Event exposure differs')
    return {'task_manifest_sha256': checksum, 'training_sha256': training_hash,
            'candidate_sha256': digest(candidate_file), 'sample_namespace': next(iter(namespaces)),
            'sample_namespace_utf8_hex': next(iter(namespaces)).encode('utf-8').hex(),
            'task_count': len(tasks), 'event_counts': trained['event_counts'],
            'identity_audit': {**trained['identity_audit'], 'verification_scope': 'RECORDED_PASS; not rerun from raw identity ledgers'},
            'fold_algorithm': trained['fold_algorithm'], 'physics_core_sha256': trained['physics_core_sha256'],
            'native_signature': trained['native_signature'],
            'historical_shape_status': candidate['shape_status'],
            'historical_covariance_status': candidate['covariance_status'],
            'historical_unsupported_holdout_bins': final_receipt['unsupported_holdout_bins'],
            'new_validation_independence': 'NOT_ESTABLISHED; current forest identities/source reuse not compared with original training',
            'physics_qualification': 'NOT_EVALUATED_MISSING_INPUT; lineage is not closure qualification'}

def audit(state_path, metadata_path, output, native=None, consumer=None):
    require(not output.exists(), 'Choose a new output directory')
    output.mkdir(parents=True)
    state = json.loads(state_path.read_text())['jobs']
    metadata = json.loads(metadata_path.read_text())['pair_tables']
    result = {'schema': 'run3-pair-training-binding-v1', 'state_path': str(state_path),
              'state_sha256': digest(state_path), 'metadata_audit_sha256': digest(metadata_path),
              'tool_sha256': digest(Path(__file__)), 'systems': {}}
    producer_manifest = state_path.parent/'manifest.json'
    producer = json.loads(producer_manifest.read_text())
    payload = state_path.parent/'payload.tar.gz'
    require(digest(payload) == producer['payload_sha256'], 'Frozen producer payload SHA256 differs')
    sources = {}
    with tarfile.open(payload) as archive:
        for name in ('analysis/validation/run3Pairs/pair_counts.py', 'analysis/validation/run3Pairs/batch_pairs.py',
                     'analysis/validation/run3Pairs/plot_closure.py', 'analysis/condor/finalizeRun3PairCounts.py'):
            data = archive.extractfile(name).read()
            sources[name] = hashlib.sha256(data).hexdigest()
    result['frozen_producer'] = {'manifest_sha256': digest(producer_manifest), 'payload_sha256': digest(payload),
                                 'source_sha256': sources}
    for system, config in CONFIG.items():
        row = next(item for item in metadata if item['metadata']['Run3PairCollisionSystem'] == system)
        installed = REPO/row['path']; require(digest(installed) == row['sha256'], 'Installed table changed since metadata audit')
        directory = output/system; directory.mkdir(); records = {}; tables = {}
        version = row['metadata']['Run3PairCorrectionVersion']; table_name = f'trackPairEfficiencyCorrection_{system}_{version}.root'
        for stage in ('train', 'finalize'):
            job = state[config+':'+stage]; require(job['status'] == 'COMPLETE' and job['published'], 'Historical stage incomplete')
            job_data = read_checked(job['job_file'], job['job_sha256'])
            receipt = read_checked(job['receipt'], job['verified_signature'][0])
            require(receipt['status'] == STATUSES[stage] and receipt['stage'] == stage, 'Unexpected stage status')
            require(receipt['job_sha256'] == job['job_sha256'], 'Receipt not bound to job')
            artifact = receipt['artifact']; require(artifact['bytes'] <= 32*1024*1024, 'Historical artifact exceeds bounded copy')
            source = mounted_path(artifact['url']); target = directory/(stage+'.tar.gz')
            require(source.stat().st_size == artifact['bytes'], 'Artifact size differs'); shutil.copyfile(source, target)
            require(digest(target) == artifact['sha256'], 'Artifact SHA256 differs')
            tables[stage] = member(target, 'products/'+('tables/' if stage == 'train' else 'closure/')+table_name, directory/(stage+'-'+table_name))
            if stage == 'train':
                tasks = member(target, 'products/tasks.json', directory/'tasks.json')
                training = member(target, 'products/training.json.gz', directory/'training.json.gz')
            else:
                candidate = member(target, 'products/candidate.json.gz', directory/'candidate.json.gz')
                require(job_data['training']['receipt_sha256'] == state[config+':train']['verified_signature'][0], 'Final job points to another training receipt')
            (directory/(stage+'-receipt.json')).write_text(json.dumps(receipt, indent=2)+'\n')
            records[stage] = {'receipt': str(job['receipt']), 'receipt_sha256': job['verified_signature'][0],
                              'job_file': job['job_file'], 'job_sha256': job['job_sha256'],
                              'artifact': artifact, 'verified': True, 'document': receipt}
        record = validate_documents(system, row, tasks, training, candidate, records['train']['document'], records['finalize']['document'])
        require(record['physics_core_sha256'] == sources['analysis/validation/run3Pairs/pair_counts.py'], 'Training physics core not bound to frozen producer')
        for stage in records:
            del records[stage]['document']
        record.update(installed_table=row['path'], installed_sha256=row['sha256'], receipts=records,
                      original_table_sha256=digest(tables['finalize']), table_binding='EXACT_FILE_REUSE' if digest(tables['finalize']) == row['sha256'] else 'NATIVE_MAP_COMPARISON_REQUIRED')
        if native:
            comparisons = {}
            for label, left, right in [('installed_vs_original', installed, tables['finalize']), ('final_vs_training', tables['finalize'], tables['train'])]:
                csv = directory/(label+'.csv'); run = subprocess.run([str(native), str(left), str(right), str(csv)], capture_output=True, text=True)
                comparisons[label] = {'exit_code': run.returncode, 'message': run.stdout+run.stderr, 'csv': str(csv), 'csv_sha256': digest(csv) if csv.exists() else None}
            with (directory/'installed_vs_original.csv').open() as source:
                raw_differences = [row for row in csv_module.DictReader(source) if row['status'] != 'CONTENTS_ERRORS_AXES_EQUAL']
            comparisons['installed_vs_original']['raw_differences_only_in_mask_zero_content'] = bool(raw_differences) and all(row['status'] == 'MASKED_CONTENT_ONLY' for row in raw_differences)
            record['native_comparisons'] = comparisons
            if comparisons['installed_vs_original']['exit_code'] != 0:
                record['table_binding'] = 'NOT_LOSSLESS_FROM_VERIFIED_ORIGINAL; do not infer repaired support from unchanged provenance'
            elif record['table_binding'] != 'EXACT_FILE_REUSE':
                record['table_binding'] = 'LOSSLESS_EXPORT_VERIFIED; physics qualification remains separate'
        if consumer:
            csv = directory/'mask_aware_consumer.csv'
            run = subprocess.run([str(consumer), str(installed), str(tables['finalize']), str(csv)], capture_output=True, text=True)
            record['mask_aware_consumer'] = {'exit_code': run.returncode, 'message': run.stdout+run.stderr,
                                            'csv': str(csv), 'csv_sha256': digest(csv) if csv.exists() else None}
            if run.returncode != 0:
                record['table_binding'] = 'NOT_LOSSLESS_EFFECTIVE_LOOKUPS; correction support differs'
            elif 'NOT_LOSSLESS' in record['table_binding'] and record.get('native_comparisons', {}).get('installed_vs_original', {}).get('raw_differences_only_in_mask_zero_content'):
                record['table_binding'] = 'MASKED_RAW_DIFFERENCES; MASK_AWARE_LOOKUPS_EQUAL_TO_VERIFIED_ORIGINAL'
        result['systems'][system] = record
    (output/'training-binding.json').write_text(json.dumps(result, indent=2)+'\n')
    return result

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('state', type=Path); parser.add_argument('metadata', type=Path); parser.add_argument('new_output', type=Path)
    parser.add_argument('--native-auditor', type=Path); parser.add_argument('--native-consumer-auditor', type=Path)
    args = parser.parse_args(); result = audit(args.state, args.metadata, args.new_output, args.native_auditor, args.native_consumer_auditor)
    for system, row in result['systems'].items():
        print(system, row['table_binding'], 'namespace='+row['sample_namespace'])
    if any('NOT_LOSSLESS' in row['table_binding'] for row in result['systems'].values()):
        raise SystemExit(2)
if __name__ == '__main__':
    main()
