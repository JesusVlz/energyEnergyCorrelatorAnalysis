#!/usr/bin/env python3
"""Independently audit the frozen OO merge/projection inventory and write its index.

Read published products only.  --allow-pending permits an incomplete snapshot,
never an invalid product; a final audit requires every expected receipt/product.
The expensive histogram-bin checks belong to the pinned merge/projector receipts.
This gate rehashes every committed ROOT file and reopens its cards/event counter.
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import struct

REPO = Path(__file__).resolve().parents[1]
TOTAL_KEYS = ('all_events', 'inclusive_jet_entries', 'eec_entries')
CSV_FIELDS = ('unit', 'card_id', 'campaign', 'inventory_sha256', 'scope', 'fold', 'kind', 'power', 'status',
              'source_files', 'source_events', 'processed_events', 'path',
              'sha256', 'size_bytes', 'receipt')
CARD_KEYS = ('DataType', 'McCorrelationType', 'BackgroundMethods', 'MatchJets',
             'CentralityBinEdges', 'JetPtBinEdgesEEC', 'TrackPtBinEdgesEEC',
             'TrackPtBinEdges', 'WeightExponent', 'FilledHistograms',
             'SkipCovarianceMatrix', 'JetRadius', 'MinPairTrackPt',
             'MixingDonorIsPureBackground', 'MixingSeed', 'MixingTrackCacheMB')
QUALIFICATIONS = [
    'These are raw histogram merges and raw EEC projections; no new correction table, '
    'background subtraction, shape normalization, unfolding result or physics qualification is produced.',
    'The inherited Run-3 generator factor is unity; varying stored generator weights remain unapplied.',
    'Complete means all 817 frozen source forests, not a new global physical-event uniqueness audit. '
    'A/B event folds remain separate; their additional all product contains each fold once.',
    'Partial categories retain their exact input indices. Strict NH retains its 10000-signal-event '
    'per-file and 100000-pool-event limits; source events and processed events are different quantities.',
    'Available EventQA/Run3JetQA and native jet exposure are retained. Embedded veto maps are invariant payload '
    'snapshots, not event counts. JetQA with MatchJets=0 is not a qualified matched-jet response.',
    'Pair matching is not pair efficiency. Angle response repeats across powers. Reconstructed tracks '
    'have no restored generator-origin decomposition. Count combined mixed origin S1/S2 only once '
    'except ordered jet/reflected pairs.',
    'Stored covariance and merged errors do not establish event/joint cross-file covariance, '
    'embedding independence, physics closure or final correction-table validity.',
    'Existing receipts validate all merged histogram bins and selected EEC/response/jet projections. '
    'Legacy track/QA projection families are not all independently recomputed bin by bin by this gate.',
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(Path(path).read_text())


def digest(path):
    result = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024**2), b''):
            result.update(block)
    return result.hexdigest()


def absolute(path):
    path = Path(path)
    return (path if path.is_absolute() else REPO / path).resolve()


def save(path, value):
    temporary = path.with_name(path.name + '.partial')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def totals(records):
    return {key: math.fsum(record['expected_totals'][key] for record in records)
            for key in TOTAL_KEYS}


def merge_path(output, unit):
    return output / unit['scope'] / unit['card_id'] / 'merged' / (unit['id'] + '.root')


def category(unit):
    bits = int(unit['settings']['FilledHistograms'][0])
    return ('pairResponse' if bits & 256 else 'unfolding' if bits & 128 else
            'jetQA' if bits == 67 else 'eec')


def projection_mask(unit):
    bits = int(unit['settings']['FilledHistograms'][0])
    require(bits & ~511 == 0, 'Unsupported native histogram mask')
    mapping = {1: 1, 2: 2, 4: 12, 8: 240, 16: 256, 32: 1536,
               64: 6144, 128: 40960, 256: 16384}
    result = sum(projected for native, projected in mapping.items() if bits & native)
    if not int(unit['settings']['SkipCovarianceMatrix'][0]) and bits & (16 | 128):
        result |= 65536
    return result


def card(directory):
    require(bool(directory), 'Missing ROOT card directory')
    result = {}
    for key in directory.GetListOfKeys():
        name = str(key.GetName())
        require(name not in result, 'Duplicate card key: ' + name)
        obj = directory.Get(name)
        if obj.InheritsFrom('TObjString'):
            value = {'class': str(obj.ClassName()), 'value': str(obj.GetString())}
        else:
            require(obj.InheritsFrom('TVectorT<float>') or obj.InheritsFrom('TVectorT<double>'),
                    'Unsupported card object: ' + name)
            value = {'class': str(obj.ClassName()), 'lower_bound': int(obj.GetLwb()),
                     'value': [float(obj(i)) for i in range(obj.GetLwb(), obj.GetUpb() + 1)]}
        result[name] = value
    return result


def root_metadata(path, projected=False):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    handle = ROOT.TFile.Open(str(path), 'READ')
    require(bool(handle) and handle.IsOpen() and not handle.IsZombie() and
            not handle.TestBit(ROOT.TFile.kRecovered), 'Invalid/recovered ROOT: ' + str(path))
    try:
        events = handle.Get('nEvents')
        require(bool(events) and events.InheritsFrom('TH1') and events.GetDimension() == 1,
                'Missing one-dimensional nEvents')
        result = {'card': card(handle.GetDirectory('JCard')),
                  'n_events_bins': [float(events.GetBinContent(i)) for i in range(events.GetNcells())],
                  'n_events_errors': [float(events.GetBinError(i)) for i in range(events.GetNcells())],
                  'n_events_entries': float(events.GetEntries()),
                  'n_events_class': str(events.ClassName())}
        require(all(math.isfinite(x) for key in ('n_events_bins', 'n_events_errors') for x in result[key]),
                'Nonfinite event counter')
        if projected:
            result['input_card'] = card(handle.GetDirectory('InputJCard'))
            provenance = handle.Get('NewOOMCProjection')
            require(bool(provenance) and provenance.InheritsFrom('TObjString'),
                    'Missing NewOOMCProjection metadata')
            result['projection'] = json.loads(str(provenance.GetString()))
        return result
    finally:
        handle.Close()


def pins(output):
    directory = output / 'provenance/projection_validation'
    final = read(directory / 'projection_final_driver_validation.json')
    require(final['status'] == 'PASS', 'Final projector smoke validation is not PASS')
    names = {'qa': 'qa_system', 'pair': 'pair', 'unfold': 'unfold_ram_preserved',
             'cones': 'cones_ram_preserved'}
    cases = {(row['category'], row['power']): row for row in final['cases']}
    require(len(cases) == len(final['cases']) == 7, 'Expected seven final smoke cases')
    libraries = set()
    for label, name in names.items():
        report = read(directory / ('projection_driver_smoke_' + name + '.json'))
        require(report['status'] == 'PASS' and report['eec_mode'] == 'raw', 'Unvalidated/raw-mode smoke')
        require([p['power'] for p in report['products']] == ([1] if label == 'qa' else [1, 2]),
                'Smoke power coverage differs')
        for product in report['products']:
            require(cases[label, product['power']]['sha256'] == product['sha256'],
                    'Final smoke case does not identify the preserved smoke product')
            libraries.add(product['library_sha256'])
    require(len(libraries) == 1, 'Smoke libraries differ')
    checks = read(directory / 'frozen_sources_sha256.json')
    for relative, expected in checks.items():
        path = directory / relative if relative == 'standardManager.so' else directory / 'sources' / relative
        require(digest(path) == expected, 'Pinned projection source/library changed: ' + relative)
    library = next(iter(libraries))
    require(checks['standardManager.so'] == library and
            checks['condor/projectNewOOMC.py'] == final['driver_sha256'], 'Projection pin mismatch')
    return {'driver_sha256': final['driver_sha256'], 'library_sha256': library,
            'frozen_sources': checks, 'directory': str(directory),
            'smoke_validation_sha256': digest(directory / 'projection_final_driver_validation.json')}


def inventory_units(path, output):
    inventory = read(path)
    checksum = digest(path)
    require(digest(output / 'provenance/input_inventory.json') == checksum,
            'Published input inventory differs')
    source_path = output / 'provenance/input_audit/production_manifest.json'
    require(digest(source_path) == inventory['source_manifest_sha256'], 'Frozen production manifest differs')
    source = read(source_path)
    require(source['tag'] == inventory['campaign'] == 'new_mc_20261119_223925' and
            len(source['inputs']) == 817 and source['source_entries'] == 99668000,
            'Unexpected campaign/sample coverage')
    require(len({x['url'] for x in source['inputs']}) == len({x['root_uuid'] for x in source['inputs']}) == 817,
            'Duplicate frozen source URL or UUID')
    configs = {c['id']: c for c in source['configurations']}
    units = inventory['units']
    require(len(units) == len({u['id'] for u in units}) == 33, 'Expected 33 original units')
    for unit in units:
        records, indices = unit['records'], unit['indices']
        require(indices == sorted(set(indices)) == [r['index'] for r in records], 'Duplicate/unordered unit indices')
        require(unit['scope'] == ('complete' if len(indices) == 817 else 'partial'), 'Wrong coverage scope')
        require(len(records) == unit['input_count'] and unit['source_file_count'] == len(indices),
                'Unit file count differs')
        require(unit['source_events'] == unit['covered_source_events'] ==
                sum(source['inputs'][i]['entries'] for i in indices), 'Source event coverage differs')
        require(unit['expected_totals'] == totals(records) and
                unit['processed_events'] == unit['expected_totals']['all_events'], 'Unit totals differ')
        require(unit['settings'] == configs[unit['card_id']]['settings'] and
                unit['card_sha256'] == configs[unit['card_id']]['card_sha256'], 'Frozen card identity differs')
        frozen = output / 'provenance/input_audit/frozen_cards' / (unit['card_id'] + '.input')
        require(digest(frozen) == unit['card_sha256'], 'Preserved frozen card differs')
        require(len({r['path'] for r in records}) == len(records), 'Duplicate artifact selection')
        for record in records:
            require(record['source_input'] == source['inputs'][record['index']], 'Record source differs')
    by_id = {u['id']: u for u in units}
    derived = []
    for left in units:
        if left['fold'] == 'A':
            right = by_id[left['card_id'] + '__B']
            require(left['indices'] == right['indices'] and left['scope'] == right['scope'],
                    'Fold source coverage differs')
            unit = {k: v for k, v in left.items() if k != 'records'}
            unit.update(id=left['card_id'] + '__all', fold='all', parent_units=[left['id'], right['id']],
                        processed_events=left['processed_events'] + right['processed_events'],
                        expected_totals={k: left['expected_totals'][k] + right['expected_totals'][k]
                                         for k in TOTAL_KEYS})
            require(unit['processed_events'] == unit['source_events'], 'A+B coverage differs')
            derived.append(unit)
    require(len(derived) == 10, 'Expected ten derived A+B units')
    evidence = output / 'provenance/input_audit'
    fold_audit = read(evidence / 'fold_bundle_audit_summary.json')
    index = read(evidence / 'provenance_index.json')
    require(digest(evidence / 'fold_bundle_audit_summary.json') ==
            index['audit_sha256']['fold_bundle_audit_summary.json'], 'Fold audit summary changed')
    require(fold_audit['status'].startswith('PASS_') and fold_audit['merge_plan_sha256'] == checksum and
            fold_audit['audited_bundles'] == fold_audit['cross_card_equal_decompressed_ledgers'] == 4095 and
            fold_audit['baseline_source_events'] == 99668000, 'Incomplete fold metadata audit')
    return inventory, checksum, units + derived


def extra_inventory_units(path, output):
    """Validate the separately frozen, full-file optimized GenGen addition."""
    evidence = output / 'provenance/new_gengen_input_audit'
    inventory, checksum = read(path), digest(path)
    require(digest(evidence / 'new_gengen_plan.json') == checksum,
            'Published extra input inventory differs')
    require(inventory['original_inventory_sha256'] == digest(output / 'provenance/input_inventory.json') and
            inventory['append_only'] is True, 'Extra inventory does not preserve the original inventory')
    source_path = evidence / 'production_manifest.json'
    require(digest(source_path) == inventory['source_manifest_sha256'],
            'Extra frozen production manifest differs')
    source = read(source_path)
    require(source['tag'] == inventory['campaign'] == 'oomc_gengen_background_20261120_180307',
            'Unexpected extra campaign')
    require(len(source['inputs']) == 817 and source['source_entries'] == 99668000,
            'Extra source coverage differs')
    original_source = read(output / 'provenance/input_audit/production_manifest.json')
    require(source['inputs'] == original_source['inputs'],
            'Extra source forests differ from the original frozen source sample')
    require(len({r['url'] for r in source['inputs']}) ==
            len({r['root_uuid'] for r in source['inputs']}) == 817,
            'Duplicate extra source URL or UUID')
    units = inventory['units']
    require(len(units) == len(source['configurations']) == 1, 'Expected one extra native GenGen unit')
    unit, config = units[0], source['configurations'][0]
    require(unit['id'] == 'OO_MC_split_GenGen_allCones_fast__raw' and
            unit['card_id'] == config['id'] == 'OO_MC_split_GenGen_allCones_fast' and
            unit['fold'] == 'raw' and unit['producer'] == 'native' and unit['scope'] == 'complete',
            'Extra unit identity/scope differs')
    require(unit['settings'] == config['settings'] and unit['card_sha256'] == config['card_sha256'],
            'Extra frozen card identity differs')
    require(digest(evidence / 'frozen_cards' / (unit['card_id'] + '.input')) == unit['card_sha256'],
            'Preserved extra frozen card differs')
    expected_settings = {'DataType': ['10'], 'McCorrelationType': ['3'], 'BackgroundMethods': ['7'],
        'FilledHistograms': ['18'], 'Run3JetQA': ['0'], 'SkipCovarianceMatrix': ['1'],
        'MixingDonorIsPureBackground': ['1'], 'MixingSeed': ['12345'],
        'MixingTrackCacheMB': ['512'], 'MaxEventsPerFile': ['0'], 'WeightExponent': ['1', '2']}
    for key, value in expected_settings.items():
        require(unit['settings'][key] == value, 'Extra authorized setting differs: ' + key)
    require(projection_mask(unit) == 258, 'Extra projection mask differs')
    indices, records = unit['indices'], unit['records']
    require(indices == list(range(817)) == [r['index'] for r in records] and
            unit['source_file_count'] == unit['input_count'] == 817,
            'Extra coverage contains missing/duplicate source indices')
    require(unit['source_events'] == unit['covered_source_events'] == unit['processed_events'] == 99668000,
            'Extra source/processed event count differs')
    require(unit['expected_totals'] == totals(records) and
            unit['expected_totals']['all_events'] == 99668000,
            'Extra expected totals differ')
    require(len({r['path'] for r in records}) == 817 and
            unit['input_bytes'] == sum(r['size_bytes'] for r in records),
            'Extra artifact selection/byte count differs')
    for record in records:
        require(record['source_input'] == source['inputs'][record['index']] and
                record['expected_totals']['all_events'] == record['source_input']['entries'],
                'Extra record source/full-event coverage differs')
        receipt = evidence / 'receipts' / Path(record['receipt_path']).name
        require(digest(receipt) == record['receipt_sha256'], 'Extra preserved canonical receipt changed')
    audit_path = evidence / 'audit.json'
    audit = read(audit_path)
    require(audit['status'] == 'PASS' and audit['inventory_sha256'] == checksum and
            audit['source_manifest_sha256'] == inventory['source_manifest_sha256'] and
            audit['canonical_pass_receipts'] == 817 and audit['source_events'] == 99668000 and
            audit['indices'] == indices, 'Incomplete extra input audit')
    require(audit['archive_sha256'] == unit['archive_sha256'] == inventory['archive_sha256'] and
            audit['card_sha256'] == unit['card_sha256'] and audit['expected_totals'] == unit['expected_totals'] and
            audit['first_root_sha256_verified'] is True and audit['all_artifact_sizes_verified'] is True,
            'Extra audit identity/coverage differs')
    require(audit['projection']['mask'] == 258 and audit['projection']['energy_powers'] == [1, 2] and
            audit['projection']['eec_mode'] == 'raw' and
            audit['projection']['mixing_donor_is_pure_background'] == 1,
            'Extra projection qualification differs')
    index = read(evidence / 'provenance_index.json')
    require(index['status'] == 'PASS', 'Extra provenance index is not PASS')
    hashes = {relative: value['sha256'] for relative, value in index['files'].items()}
    require(hashes['audit.json'] == digest(audit_path) and hashes['new_gengen_plan.json'] == checksum and
            hashes['production_manifest.json'] == inventory['source_manifest_sha256'],
            'Extra provenance audit/inventory pin differs')
    for relative, expected in hashes.items():
        target = (evidence / relative).resolve()
        require(target.is_relative_to(evidence.resolve()) and
                target.stat().st_size == index['files'][relative]['size_bytes'] and digest(target) == expected,
                'Extra preserved provenance changed: ' + relative)
    return inventory, checksum, units, {'path': str(evidence), 'audit_sha256': digest(audit_path),
                                     'provenance_index_sha256': digest(evidence / 'provenance_index.json')}


def verify_merge(unit, output, inventory_hash, verified):
    path = merge_path(output, unit)
    receipt_path = path.with_suffix('.merge.json')
    if not receipt_path.exists():
        return None
    receipt = read(receipt_path)
    require(receipt['status'] == 'PASS' and receipt['unit_id'] == unit['id'] and
            receipt['card_id'] == unit['card_id'] and receipt['scope'] == unit['scope'],
            'Merge receipt identity/status differs')
    if unit['fold'] == 'all':
        derived_path = output / 'provenance' / (unit['id'] + '.inventory.json')
        derived = read(derived_path)
        require(len(derived['units']) == 1, 'Derived inventory must contain exactly one unit')
        saved = derived['units'][0]
        for key in ('id', 'card_id', 'scope', 'fold', 'indices', 'source_events', 'processed_events',
                    'source_file_count', 'expected_totals', 'card_sha256', 'settings'):
            require(saved[key] == unit[key], 'Derived inventory differs: ' + key)
        require(saved['input_count'] == len(saved['records']) == 2, 'Derived parent count differs')
        require(saved['derived_from_units'] == unit['parent_units'], 'Derived parent identities differ')
        for record, parent_id in zip(saved['records'], unit['parent_units']):
            require(parent_id in verified, 'Derived parent has not passed this audit')
            parent = verified[parent_id]
            require(absolute(record['path']) == Path(parent['path']) and
                    record['sha256'] == parent['sha256'] and record['size_bytes'] == parent['size_bytes'] and
                    record['receipt_sha256'] == parent['receipt_sha256'] and
                    {k: record['expected_totals'][k] for k in TOTAL_KEYS} == parent['expected_totals'],
                    'Derived parent artifact/receipt differs')
        require(saved['input_bytes'] == sum(r['size_bytes'] for r in saved['records']),
                'Derived input byte count differs')
        expected_records = saved['records']
        expected_inventory_hash = digest(derived_path)
    else:
        expected_records, expected_inventory_hash = unit['records'], inventory_hash
    require(receipt['inventory_sha256'] == expected_inventory_hash and receipt['sources'] == expected_records,
            'Merge source inventory/records differ')
    require(receipt['indices'] == unit['indices'] and receipt['source_events'] == unit['source_events'],
            'Merge source coverage differs')
    validation = receipt['validation']
    require(validation['status'] == 'PASS_ALL_HISTOGRAM_BINS_AND_CANONICAL_CARD',
            'Missing all-bin merge validation')
    require({k: validation['expected_totals'][k] for k in TOTAL_KEYS} == unit['expected_totals'],
            'Merged expected totals differ')
    artifact = receipt['artifact']
    require(absolute(artifact['path']) == path and path.stat().st_size == artifact['size_bytes'] and
            digest(path) == artifact['sha256'], 'Merged ROOT path/size/hash differs')
    metadata = root_metadata(path)
    require(metadata['card'] == validation['root_validation']['card'], 'Merged ROOT card differs from validation')
    require(metadata['n_events_bins'] == validation['expected_totals']['n_events_bins'] and
            metadata['n_events_bins'][1] == unit['processed_events'], 'Merged ROOT event counter differs')
    require(metadata['n_events_class'] == 'TH1D', 'Merged event counter was not promoted to TH1D')
    for key in CARD_KEYS:
        if key in unit['settings']:
            expected = [struct.unpack('f', struct.pack('f', float(x)))[0] for x in unit['settings'][key]]
            require(metadata['card'][key]['value'] == expected, 'Merged frozen card setting differs: ' + key)
    return {'path': str(path), 'sha256': artifact['sha256'], 'size_bytes': artifact['size_bytes'],
            'receipt_path': str(receipt_path), 'receipt_sha256': digest(receipt_path),
            'inventory_sha256': expected_inventory_hash, 'expected_totals': unit['expected_totals'],
            'metadata': metadata}


def verify_projection(unit, output, merged, pin):
    directory = output / unit['scope'] / unit['card_id'] / 'projections' / unit['fold']
    receipt_path = directory / 'projection.json'
    if not receipt_path.exists():
        return None
    receipt = read(receipt_path)
    powers = [1] if category(unit) == 'jetQA' else [1, 2]
    require(receipt['status'] == 'PASS' and receipt['eec_mode'] == 'raw' and
            receipt['category'] == category(unit), 'Projection status/category/mode differs')
    require(receipt['mask'] == projection_mask(unit), 'Projection histogram mask differs')
    require(receipt['driver_sha256'] == pin['driver_sha256'], 'Projection used an unpinned final driver')
    require(absolute(receipt['input']) == Path(merged['path']) and
            receipt['input_sha256'] == merged['sha256'], 'Projection input differs from validated merge')
    require([p['power'] for p in receipt['products']] == powers, 'Projection power/product coverage differs')
    result = []
    for product in receipt['products']:
        power = product['power']
        require(product['mask'] == projection_mask(unit), 'Projected product histogram mask differs')
        path = directory / ('qa_processed.root' if category(unit) == 'jetQA' else 'n%d_processed.root' % power)
        require(absolute(product['path']) == path and digest(path) == product['sha256'],
                'Projected ROOT path/hash differs')
        require(product['library_sha256'] == pin['library_sha256'], 'Projection library differs from smoke pin')
        checks = product['validation']
        require(checks['finite_histograms'] > 0 and checks['finite_bins_including_flow'] > 0 and
                checks['exact_native_qa_values_compared'] > 0, 'Missing projector finite/native-QA validation')
        require(checks['centrality_intervals'] == len(unit['settings']['CentralityBinEdges']) - 1 and
                checks['jet_intervals'] == len(unit['settings']['JetPtBinEdgesEEC']) - 1 and
                checks['track_thresholds'] == len(unit['settings']['TrackPtBinEdgesEEC']) - 1,
                'Projected bin coverage differs')
        if category(unit) != 'jetQA':
            require(checks['eec_bins_compared'] > 0, 'Missing EEC projection validation')
        if category(unit) in ('pairResponse', 'unfolding'):
            require(checks['response_bins_compared'] > 0, 'Missing response projection validation')
        metadata = root_metadata(path, projected=True)
        require(metadata['input_card'] == merged['metadata']['card'], 'Projected original JCard differs')
        for key in CARD_KEYS:
            if key in merged['metadata']['card']:
                expected = [float(power)] if key == 'WeightExponent' else merged['metadata']['card'][key]['value']
                require(metadata['card'][key]['value'] == expected, 'Projected card setting differs: ' + key)
        for key in ('n_events_bins', 'n_events_errors', 'n_events_entries', 'n_events_class'):
            require(metadata[key] == merged['metadata'][key], 'Projected event counter differs: ' + key)
        require(metadata['projection']['eec_mode'] == 'raw' and
                metadata['projection']['source_sha256'] == merged['sha256'], 'Embedded projection provenance differs')
        standard_path = directory / ('build_n%d' % power) / 'projection_receipt.json'
        require(absolute(product['standard_projection_receipt']) == standard_path,
                'Intermediate projection receipt path differs')
        standard = read(standard_path)
        require(standard['input_sha256'] == merged['sha256'] and standard['power'] == power and
                standard['mask'] == projection_mask(unit) and
                standard['library_sha256'] == pin['library_sha256'] and
                standard['macro_sha256'] == pin['frozen_sources']['plotting/projectEEChistograms.C'],
                'Standard projection provenance differs')
        for source, checksum in standard['source_sha256'].items():
            require(pin['frozen_sources'].get(source) == checksum, 'Unpinned projection dependency: ' + source)
        require(product['final_hash_supersedes_standard_receipt'] is True,
                'Final post-update ROOT hash is not authoritative')
        result.append({'power': power, 'path': str(path), 'sha256': product['sha256'],
                       'size_bytes': path.stat().st_size, 'receipt_path': str(receipt_path),
                       'receipt_sha256': digest(receipt_path), 'validation': checks})
    return result


def audit(args):
    output = args.output.resolve()
    inventory, inventory_hash, units = inventory_units(args.inventory, output)
    require(args.extra_inventory or not (output / 'provenance/new_gengen_input_audit/new_gengen_plan.json').exists(),
            'The published additional GenGen inventory requires --extra-inventory')
    inventories = [{'path': str(args.inventory.resolve()), 'sha256': inventory_hash,
                    'campaign': inventory['campaign'], 'kind': 'original',
                    'unit_ids': [u['id'] for u in units]}]
    inventory_by_unit = {u['id']: inventories[0] for u in units}
    inherited = list(inventory['limitations'])
    for extra_path in args.extra_inventory:
        extra, checksum, added, evidence = extra_inventory_units(extra_path, output)
        require(checksum not in {i['sha256'] for i in inventories}, 'Repeated input inventory')
        require(not ({u['id'] for u in units} & {u['id'] for u in added}), 'Duplicate unit across inventories')
        require(not ({u['card_id'] for u in units} & {u['card_id'] for u in added}),
                'Category is represented by multiple inventories')
        identity = {'path': str(extra_path.resolve()), 'sha256': checksum,
                    'campaign': extra['campaign'], 'kind': 'additional',
                    'unit_ids': [u['id'] for u in added], 'input_audit': evidence}
        inventories.append(identity)
        inventory_by_unit.update({u['id']: identity for u in added})
        units.extend(added)
        inherited.extend(extra['limitations'])
    extra_count = len(inventories) - 1
    categories = {u['card_id']: u['scope'] for u in units}
    require(len(units) == 43 + extra_count and len(categories) == 23 + extra_count and
            sum(scope == 'complete' for scope in categories.values()) == 7 + extra_count and
            sum(scope == 'partial' for scope in categories.values()) == 16,
            'Combined unit/category scope count differs')
    pin = pins(output)
    verified, entries, pending, errors = {}, [], [], []
    index_rows = []
    for unit in units:
        uid = unit['id']
        identity = inventory_by_unit[uid]
        record = {'id': uid, 'card_id': unit['card_id'], 'scope': unit['scope'], 'fold': unit['fold'],
                  'campaign': identity['campaign'], 'inventory_sha256': identity['sha256'],
                  'source_file_count': unit['source_file_count'], 'indices': unit['indices'],
                  'covered_source_events': unit['source_events'], 'processed_events': unit['processed_events'],
                  'centrality_bin_edges': unit['settings']['CentralityBinEdges'],
                  'expected_totals': unit['expected_totals'], 'merged': None, 'projections': [], 'status': 'PENDING'}
        try:
            merged = verify_merge(unit, output, identity['sha256'], verified)
            if merged is None:
                pending.append({'unit': uid, 'stage': 'merge'})
            else:
                verified[uid] = merged
                record['merged'] = {k: v for k, v in merged.items() if k != 'metadata'}
                projections = verify_projection(unit, output, merged, pin)
                if projections is None:
                    pending.append({'unit': uid, 'stage': 'projection'})
                else:
                    record['projections'], record['status'] = projections, 'PASS'
        except Exception as error:
            record['status'] = 'FAIL'
            errors.append({'unit': uid, 'error': str(error)})
        entries.append(record)
        products = [('merged', '', merge_path(output, unit), record['merged'])]
        directory = output / unit['scope'] / unit['card_id'] / 'projections' / unit['fold']
        for power in ([1] if category(unit) == 'jetQA' else [1, 2]):
            name = 'qa_processed.root' if category(unit) == 'jetQA' else 'n%d_processed.root' % power
            item = next((p for p in record['projections'] if p['power'] == power), None)
            products.append(('projected', power, directory / name, item))
        for kind, power, path, product in products:
            index_rows.append({'unit': uid, 'card_id': unit['card_id'], 'scope': unit['scope'],
                'campaign': identity['campaign'], 'inventory_sha256': identity['sha256'],
                'fold': unit['fold'], 'kind': kind, 'power': power,
                'status': 'PASS' if product else record['status'], 'source_files': unit['source_file_count'],
                'source_events': unit['source_events'], 'processed_events': unit['processed_events'],
                'path': str(path), 'sha256': product['sha256'] if product else '',
                'size_bytes': product['size_bytes'] if product else '',
                'receipt': product['receipt_path'] if product else ''})
        print(json.dumps({'unit': uid, 'status': record['status'],
                          'merged': bool(record['merged']), 'projections': len(record['projections'])}), flush=True)
    require(len(entries) == 43 + extra_count and len(index_rows) == 127 + 3 * extra_count,
            'Expected final product count differs')
    merged_count = sum(bool(row['merged']) for row in entries)
    projected_count = sum(len(row['projections']) for row in entries)
    status = 'FAIL' if errors else 'IN_PROGRESS' if pending else 'PASS'
    result = {'schema_version': 2, 'status': status, 'complete': status == 'PASS',
        'checked_utc': dt.datetime.now(dt.timezone.utc).isoformat(), 'campaign': inventory['campaign'],
        'inventory': str(args.inventory.resolve()), 'inventory_sha256': inventory_hash,
        'inventories': inventories, 'campaigns': [i['campaign'] for i in inventories],
        'audit_driver_sha256': digest(__file__), 'projection_pins': pin,
        'expected': {'merge_units': 43 + extra_count, 'projection_units': 43 + extra_count,
                     'merged_roots': 43 + extra_count, 'projected_roots': 84 + 2 * extra_count,
                     'authoritative_root_files': 127 + 3 * extra_count,
                     'categories': 23 + extra_count, 'complete_categories': 7 + extra_count,
                     'partial_categories': 16},
        'verified': {'merged_roots': merged_count, 'projected_roots': projected_count,
                     'complete_units': sum(r['status'] == 'PASS' for r in entries)},
        'pending': pending, 'errors': errors, 'inherited_limitations': list(dict.fromkeys(inherited)),
        'qualifications': QUALIFICATIONS,
        'audit_scope': 'Frozen inventories, authoritative PASS receipts and exact expected totals/indices; '
            'fresh SHA256 of every committed ROOT; reopened complete cards, selected powers/modes/bins '
            'and exact nEvents preservation. Existing merge/projector all-bin validation receipts are retained; '
            'costly all-bin scans and global physical-event duplicate scans are not repeated.',
        'units': entries}
    save(output / 'manifest.json', result)
    temporary = output / 'index.csv.partial'
    with temporary.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=CSV_FIELDS)
        writer.writeheader()
        writer.writerows(index_rows)
    temporary.replace(output / 'index.csv')
    verification = {k: v for k, v in result.items() if k not in ('units', 'projection_pins')}
    verification['manifest_sha256'] = digest(output / 'manifest.json')
    verification['index_sha256'] = digest(output / 'index.csv')
    save(output / 'finalverification.json', verification)
    print(json.dumps({'status': status, 'verified': result['verified'],
                      'pending': len(pending), 'errors': errors}), flush=True)
    return 2 if errors else (0 if not pending or args.allow_pending else 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inventory', required=True, type=Path)
    parser.add_argument('--extra-inventory', type=Path, action='append', default=[],
                        help='Additional separately frozen inventory (repeatable; duplicate units are rejected)')
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--allow-pending', action='store_true')
    args = parser.parse_args()
    try:
        code = audit(args)
    except Exception as error:
        args.output.mkdir(parents=True, exist_ok=True)
        failure = {'schema_version': 2, 'status': 'FAIL', 'complete': False,
            'checked_utc': dt.datetime.now(dt.timezone.utc).isoformat(), 'error': str(error),
            'audit_driver_sha256': digest(__file__), 'units': [],
            'note': 'This failed audit invalidates any index from a previous invocation.'}
        save(args.output / 'manifest.json', failure)
        temporary = args.output / 'index.csv.partial'
        with temporary.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=CSV_FIELDS)
            writer.writeheader()
            writer.writerow({'unit': '__audit__', 'status': 'FAIL'})
        temporary.replace(args.output / 'index.csv')
        failure['manifest_sha256'] = digest(args.output / 'manifest.json')
        failure['index_sha256'] = digest(args.output / 'index.csv')
        save(args.output / 'finalverification.json', failure)
        raise
    raise SystemExit(code)


if __name__ == '__main__':
    main()
