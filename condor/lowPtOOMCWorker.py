#!/usr/bin/env python3
"""Qualify an extended OO pair map, then run the frozen low-pT MC worker.

Qualification certifies technical support in the requested signal channels.
It does not certify residual closure or evaluate finite-map uncertainty.
The analysis runtime must already be unpacked as the scratch CWD's analysis/.
"""
import argparse
import gzip
import importlib.util
import itertools
import json
import math
import os
from pathlib import Path
import shutil
import sys
import traceback

BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BASE / 'condor'))
sys.path.insert(0, str(BASE / 'validation/run3Pairs'))

import nominal_pair_worker as pair

SOURCE_FILES = 817
SOURCE_EVENTS = 99668000
SAMPLE_NAMESPACE = 'OO2025_QCD_dijet_pThat15_event_weighted_OO4cProd_prod_v1'
TABLE_NAME = 'trackPairEfficiencyCorrection_OO_Nominal.root'
CARDS = ('OO_MC_split_Nominal_allCones_TrackPt05', 'OO_MC_split_GenGen_TrackPt05')
SELECTIONS = ('C0_30', 'C30_50', 'C50_90')
UNSUPPORTED_POLICY = ('use supported full-event jet-independent cell when differential unsupported; '
                      'otherwise null, never unity/clamp/smooth/clip')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def edges(values, name):
    require(isinstance(values, list) and len(values) >= 2, 'Missing ' + name + ' bin edges')
    require(all(finite(value) for value in values), 'Nonfinite ' + name + ' edge')
    require(all(a < b for a, b in zip(values, values[1:])), 'Unordered ' + name + ' edges')
    return values


def close(a, b):
    return math.isclose(a, b, rel_tol=2e-6, abs_tol=1e-7)


def source_contract(campaign):
    require(campaign.get('source_files') == SOURCE_FILES, 'Expected the frozen 817-file source')
    require(campaign.get('source_events') == SOURCE_EVENTS, 'Expected the complete frozen raw exposure')
    manifest = pair.load(BASE / 'tasks.json')
    tasks = manifest['tasks']
    require(len(tasks) == SOURCE_FILES, 'Pair task count differs from the frozen source')
    require(sum(task['entry_limit'] for task in tasks) == SOURCE_EVENTS,
            'Pair tasks do not cover the frozen raw exposure')
    require(all(task.get('sample_namespace') == SAMPLE_NAMESPACE for task in tasks),
            'Pair task physical-event namespace differs')
    inputs = pair.load(BASE / 'inputs.json')
    require(isinstance(inputs, list) and len(inputs) == SOURCE_FILES,
            'MC inputs do not cover the frozen source')
    require(sum(row['entries'] for row in inputs) == SOURCE_EVENTS,
            'MC input raw exposure differs')
    require([task['input_identity'] for task in tasks] == inputs,
            'MC inputs and pair task inventory differ')
    return inputs


def root_contract(table, candidate):
    import ROOT
    from preparation_contract import payload_path, validate_contract

    contract = validate_contract(candidate.get('tracking_contracts', {}).get('OO'))
    require(contract['system'] == 'OO' and contract['selection'] == 'Nominal',
            'Pair derivation must use Nominal OO tracking')
    require(contract['payload_sha256'] == pair.digest(payload_path('OO', 'Nominal')),
            'Pair-map single-track lineage differs from the frozen MC payload')
    handle = ROOT.TFile.Open(str(table), 'READ')
    require(bool(handle) and not handle.IsZombie() and not handle.TestBit(ROOT.TFile.kRecovered),
            'Unreadable or recovered pair table')
    try:
        metadata = {
            'Run3TrackSelectionVersion': contract['version'],
            'Run3TrackSelection': 'Nominal',
            'Run3PairCollisionSystem': 'OO',
            'Run3SingleTrackPayloadSHA256': contract['payload_sha256'],
            'Run3PairCorrectionVersion': candidate['correction_version'],
        }
        for name, expected in metadata.items():
            obj = handle.Get(name)
            require(bool(obj) and str(obj.GetTitle()) == expected, 'Pair-table metadata differs: ' + name)
        for name, expected in (('TrackPairPtBinEdges', candidate['binning']['pt']),
                               ('JetPtBinEdgesEEC', candidate['binning']['jet']),
                               ('DataType', [10])):
            vector = handle.Get('JCard/' + name)
            require(bool(vector) and vector.GetNrows() == len(expected),
                    'Pair-table JCard size differs: ' + name)
            actual = [float(vector.GetMatrixArray()[i]) for i in range(len(expected))]
            require(all(close(a, b) for a, b in zip(actual, expected)),
                    'Pair-table JCard values differ: ' + name)
        return metadata
    finally:
        handle.Close()


def support_gate(candidate):
    require(candidate.get('system') == 'OO', 'Expected the OO candidate')
    require(candidate.get('event_counts', {}).get('raw') == SOURCE_EVENTS,
            'Candidate does not cover 99,668,000 raw events')
    audit = candidate.get('identity_audit', {})
    require(audit.get('status') == 'PASS' and audit.get('raw_unique_physical_ids') == SOURCE_EVENTS,
            'Complete physical-event identity audit must pass')
    require(candidate.get('input_sha256') == pair.digest(BASE / 'tasks.json'),
            'Candidate was derived from another task manifest')
    require(len(candidate.get('shards', [])) == SOURCE_FILES,
            'Candidate does not contain all 817 source shards')
    require(candidate.get('invalid_cell_policy') == UNSUPPORTED_POLICY,
            'Unsupported cells must remain null, never receive a unity substitute')
    require('FNV1a64' in candidate.get('fold_algorithm', ''), 'Expected the frozen FNV physical-event folds')
    pt = edges(candidate['binning']['pt'], 'track-pT')
    require(close(pt[0], .5) and len(pt) - 1 <= 12,
            'Extended table requires a first edge of 0.5 GeV and at most 12 track-pT bins')
    jets = edges(candidate['binning']['jet'], 'jet-pT')
    angular = edges(candidate['binning']['dr_support'], 'delta-R')
    require(any(close(edge, 40.) for edge in jets) and any(close(edge, 160.) for edge in jets),
            'Jet grid must retain the physical 40 and 160 GeV boundaries')
    jet_bins = [i for i, (lo, hi) in enumerate(zip(jets, jets[1:])) if lo >= 40. and hi <= 160.]
    dr_bins = [i for i, (lo, hi) in enumerate(zip(angular, angular[1:])) if lo < .4 and hi > .008]
    require(jet_bins and dr_bins, 'Requested support domain is absent from the native grid')
    require(angular[0] <= .008 and angular[-1] >= .4, 'Native angular grid does not cover the requested interval')
    spectra = {}
    for row in candidate['holdout_spectra']:
        key = tuple(row['key'])
        require(key not in spectra, 'Duplicate candidate holdout channel')
        spectra[key] = row
    selected, populated, empty, fallback = [], 0, 0, 0
    for jet, n, selection, dr in itertools.product(jet_bins, (1, 2), SELECTIONS, dr_bins):
        key = ('OO', 'R04', jet, n, selection, dr)
        require(key in spectra, 'Missing requested signal support channel: ' + repr(key))
        row = spectra[key]
        require(row.get('masked_pairs') == 0, 'Masked pair in requested signal channel: ' + repr(key))
        require(all(isinstance(row.get(name), int) and row[name] >= 0 for name in ('reco_pairs', 'gen_pairs')),
                'Invalid native pair population: ' + repr(key))
        is_populated = row['reco_pairs'] > 0 or row['gen_pairs'] > 0
        if is_populated:
            require(finite(row.get('pair')), 'Nonfinite corrected pair yield in populated channel: ' + repr(key))
            populated += 1
        else:
            empty += 1
        fallback += row.get('fallback_pairs', 0)
        selected.append({'key': list(key), 'jet_pt_GeV': jets[jet:jet + 2],
                         'native_deltaR': angular[dr:dr + 2], 'populated': is_populated,
                         'masked_pairs': row['masked_pairs']})
    return {
        'qualification_kind': 'TECHNICAL_SIGNAL_SUPPORT_ONLY',
        'support_status': 'PASS',
        'source_files': SOURCE_FILES,
        'source_events': SOURCE_EVENTS,
        'sample_namespace': SAMPLE_NAMESPACE,
        'identity_audit': audit,
        'track_pt_edges_GeV': pt,
        'jet_pt_requested_GeV': [40., 160.],
        'centrality_requested_percent': [0., 90.],
        'selections': list(SELECTIONS),
        'powers': [1, 2],
        'deltaR_requested': [.008, .4],
        'deltaR_policy': 'Every native bin with a nonempty intersection with [0.008,0.4); no interpolation',
        'signal_channels_checked': len(selected),
        'populated_signal_channels': populated,
        'empty_signal_channels': empty,
        'fallback_pair_channel_sum': fallback,
        'signal_channels': selected,
        'unsupported_policy': UNSUPPORTED_POLICY,
        'residual_ratio_unity_requirement': 'NOT_APPLIED',
        'residual_closure_qualification': 'NOT_EVALUATED_BY_THIS_SUPPORT_GATE',
        'finite_training_map_uncertainty': 'NOT_EVALUATED',
    }


def qualify(campaign, campaign_hash, work):
    source_contract(campaign)
    upstream = work / 'finalize'
    receipt = pair.checked_receipt(campaign, campaign_hash, 'finalize', -1, upstream)
    candidate_path = pair.materialize(receipt, 'candidate.json.gz', upstream)
    table = pair.materialize(receipt, TABLE_NAME, upstream)
    with gzip.open(candidate_path, 'rt') as stream:
        candidate = json.load(stream)
    summary = support_gate(candidate)
    require(candidate.get('training_sha256') == receipt.get('training_sha256'),
            'Candidate and finalization receipt have different training lineage')
    summary.update({
        'status': 'COMPLETE',
        'campaign': campaign['tag'],
        'campaign_sha256': campaign_hash,
        'candidate_sha256': pair.digest(candidate_path),
        'source_finalize_receipt_sha256': pair.digest(upstream / 'finalize.run.json'),
        'qualified_pair_sha256': pair.digest(table),
        'qualified_pair_table_name': TABLE_NAME,
        'root_contract': root_contract(table, candidate),
        'qualification_worker_sha256': pair.digest(Path(__file__)),
    })
    products = work / 'products'
    products.mkdir()
    pair.save(products / 'qualification.json', summary)
    shutil.copy2(table, products / TABLE_NAME)
    require(pair.digest(products / TABLE_NAME) == summary['qualified_pair_sha256'],
            'Qualification must publish the unchanged finalized table')
    return pair.publish(campaign, campaign_hash, 'qualify', -1, products, summary)


def copy_control(source, destination):
    if destination.exists():
        require(destination.is_file() and pair.digest(source) == pair.digest(destination),
                'Scratch control file already differs: ' + str(destination))
        return
    shutil.copy2(source, destination)


def stage_qualification(campaign, campaign_hash, work):
    directory = work / 'qualify'
    receipt = pair.checked_receipt(campaign, campaign_hash, 'qualify', -1, directory)
    summary_path = pair.materialize(receipt, 'qualification.json', directory)
    table = pair.materialize(receipt, TABLE_NAME, directory)
    summary = pair.load(summary_path)
    require(summary.get('status') == 'COMPLETE' and summary.get('support_status') == 'PASS'
            and summary.get('qualification_kind') == 'TECHNICAL_SIGNAL_SUPPORT_ONLY',
            'MC requires a complete technical signal-support qualification')
    require(summary.get('campaign_sha256') == campaign_hash and summary.get('source_files') == SOURCE_FILES
            and summary.get('source_events') == SOURCE_EVENTS, 'Qualified campaign identity differs')
    require(receipt.get('qualified_pair_sha256') == summary.get('qualified_pair_sha256') == pair.digest(table),
            'Qualified pair-table checksum differs')
    require(summary.get('unsupported_policy') == UNSUPPORTED_POLICY,
            'Qualified table permits an unsupported-cell substitute')
    relative = Path(campaign['mc_pair_table_relative'])
    require(not relative.is_absolute() and '..' not in relative.parts and relative.suffix == '.root',
            'MC pair-table path must be a relative ROOT file below analysis/')
    destination = BASE / relative
    require(destination.resolve().is_relative_to(BASE.resolve()), 'Pair-table target escapes the frozen runtime')
    destination.parent.mkdir(parents=True, exist_ok=True)
    copy_control(table, destination)
    require(pair.digest(destination) == summary['qualified_pair_sha256'], 'Staged pair table differs')
    staged = {
        'campaign_sha256': campaign_hash,
        'qualified_pair_sha256': summary['qualified_pair_sha256'],
        'qualification_receipt_sha256': pair.digest(directory / 'qualify.run.json'),
        'qualification_summary_sha256': pair.digest(summary_path),
        'qualified_pair_table_relative': str(relative),
        'source_finalize_receipt_sha256': summary['source_finalize_receipt_sha256'],
    }
    pair.save(BASE / 'qualification_staged.json', staged)
    return staged


def mc(campaign, campaign_hash, index, work):
    inputs = source_contract(campaign)
    start = Path.cwd().resolve()
    require((start / 'analysis').resolve() == BASE.resolve(),
            'MC must start in scratch containing the unpacked analysis/ runtime')
    staged = stage_qualification(campaign, campaign_hash, work)
    donors = pair.load(BASE / 'donors.json')
    require(isinstance(donors, list) and len(donors) == 4 and len(set(donors)) == 4,
            'Expected the four frozen mixing donor URLs')
    copy_control(BASE / 'inputs.json', start / 'inputs.json')
    copy_control(BASE / 'donors.json', start / 'donors.json')
    for card in CARDS:
        copy_control(BASE / 'mc_cards' / (card + '.input'), start / (card + '.input'))
    frozen = BASE / 'condor/fullchain_lowpt_worker.py'
    spec = importlib.util.spec_from_file_location('fullchain_lowpt_worker', frozen)
    require(spec is not None and spec.loader is not None, 'Missing frozen full-chain MC worker')
    worker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(worker)
    require(worker.OUT_BASE == campaign['mc_output_url'] and worker.SAMPLE_NS == SAMPLE_NAMESPACE,
            'Frozen MC output namespace or physical-event namespace differs')
    print(json.dumps({'status': 'QUALIFIED_MC_START', 'index': index, 'input': inputs[index], **staged}), flush=True)
    previous_argv = sys.argv
    try:
        sys.argv = [str(frozen), str(index), '--work', str(work / 'mc_work')]
        result = worker.main()
    finally:
        sys.argv = previous_argv
    require(result in (None, 0), 'Frozen full-chain MC worker failed')
    return {'status': 'COMPLETE', 'index': index, **staged}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('qualify', 'mc'))
    parser.add_argument('index', type=int)
    parser.add_argument('--work', type=Path, default=Path('lowpt_control'))
    args = parser.parse_args()
    require(args.index == -1 if args.stage == 'qualify' else 0 <= args.index < SOURCE_FILES,
            'Qualification requires -1; MC requires a frozen source index in 0..816')
    campaign_path = BASE / 'campaign.json'
    campaign = pair.load(campaign_path)
    campaign_hash = pair.digest(campaign_path)
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    if args.stage == 'qualify':
        result = qualify(campaign, campaign_hash, work)
    else:
        result = mc(campaign, campaign_hash, args.index, work)
    pair.save(work / 'local_result.json', result)
    print(json.dumps(result, allow_nan=False), flush=True)


if __name__ == '__main__':
    try:
        main()
    except Exception:
        traceback.print_exc()
        raise SystemExit(1)
