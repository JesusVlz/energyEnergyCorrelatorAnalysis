#!/usr/bin/env python3
"""Receipt-bound full-sample OO nominal map projection and exhaustive ROOT audit."""
import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import gzip
import json
import math
import os
from pathlib import Path
import shutil
import sys

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'condor'))
import nominal_pair_worker as worker


def load(path):
    with (gzip.open(path, 'rt') if str(path).endswith('.gz') else Path(path).open()) as stream:
        return json.load(stream)


def same(actual, expected):
    return math.isnan(actual) if expected is None else math.isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-14)


def cells(ROOT, result, payload, output):
    source = ROOT.TFile.Open(str(payload), 'READ')
    if not source or source.IsZombie():
        raise ValueError('Unreadable nominal ROOT table')
    try:
        for key, expected in [('Run3PairCollisionSystem', 'OO'), ('Run3TrackSelection', 'Nominal')]:
            obj = source.Get(key)
            if not obj or obj.GetTitle() != expected:
                raise ValueError('Wrong table metadata: ' + key)
        pt, jet, dr = (result['binning'][name] for name in ('pt', 'jet', 'dr_support'))
        centrality = [0, 30, 50, 90, 100]
        for key, expected in [('TrackPairPtBinEdges', pt), ('JetPtBinEdgesEEC', jet), ('CentralityBinEdges', centrality)]:
            vector = source.Get('JCard/' + key)
            if not vector or vector.GetNrows() != len(expected):
                raise ValueError('Missing/incompatible axis: ' + key)
            if any(not math.isclose(vector.GetMatrixArray()[i], x, rel_tol=1e-7, abs_tol=1e-7) for i, x in enumerate(expected)):
                raise ValueError('Incorrect axis: ' + key)
        records, summary = [], Counter()
        grouped = defaultdict(Counter)
        for family, near in [('map', True), ('jet_independent_map', False)]:
            lookup = {tuple(row['key']): row for row in result[family]}
            if len(lookup) != len(result[family]):
                raise ValueError('Repeated reduced map key')
            for c in range(4):
                for high in range(len(pt) - 1):
                    for low in range(high + 1):
                        for j in (range(len(jet) - 1) if near else [None]):
                            name = ('trackPairEfficiencyCorrectionCloseToJet' if near else 'trackPairEfficiencyCorrection') + f'_C{c}T{high}A{low}'
                            if near:
                                name += f'J{j}'
                            objects = {s: source.Get(name + s) for s in ('', '_valid', '_genPairs', '_recoPairs', '_controlSingleOverGen')}
                            if not all(objects.values()) or any(h.GetNbinsX() != len(dr) - 1 for h in objects.values()):
                                raise ValueError('Missing/incompatible table object: ' + name)
                            if not math.isnan(objects[''].GetBinContent(0)) or not math.isnan(objects[''].GetBinContent(len(dr))):
                                raise ValueError('Flow bins are not explicitly unsupported')
                            for b in range(len(dr) - 1):
                                key = ('OO', 'R04', c, j, high, low, b) if near else ('OO', 'R04', c, high, low, b)
                                cell = lookup.get(key, {})
                                valid = bool(cell.get('valid'))
                                epsilon = 1 / cell['correction'] if valid else None
                                for suffix, expected in [('', epsilon), ('_valid', int(valid)), ('_genPairs', cell.get('gen_pairs', 0)), ('_recoPairs', cell.get('reco_pairs', 0)), ('_controlSingleOverGen', cell.get('large_angle_single_over_gen'))]:
                                    hist = objects[suffix]
                                    if not same(hist.GetBinContent(b + 1), expected):
                                        raise ValueError(f'ROOT/count mismatch {name}{suffix} bin {b}')
                                    if not same(hist.GetXaxis().GetBinLowEdge(b + 1), dr[b]) or not same(hist.GetXaxis().GetBinUpEdge(b + 1), dr[b + 1]):
                                        raise ValueError('Incorrect angular edges')
                                control = cell.get('control', {})
                                row = dict(family=family, centrality_bin=c, centrality_low=centrality[c], centrality_high=centrality[c + 1], jet_bin=j if near else 'inclusive', jet_low=jet[j] if near else '', jet_high=jet[j + 1] if near else '', pt_high_low=pt[high], pt_high_high=pt[high + 1], pt_low_low=pt[low], pt_low_high=pt[low + 1], dr_bin=b, delta_r_low=dr[b], delta_r_high=dr[b + 1], supported=int(valid), mask_reason=cell.get('mask_reason') or ('' if valid else 'NO_TRAINING_CELL'), normalized_efficiency=epsilon, correction=cell.get('correction'), alpha=cell.get('large_angle_single_over_gen'), gen=cell.get('gen', 0), reco_raw=cell.get('raw', 0), reco_single=cell.get('single', 0), gen_pairs=cell.get('gen_pairs', 0), reco_pairs=cell.get('reco_pairs', 0), control_gen=control.get('gen', 0), control_single=control.get('single', 0), control_gen_pairs=control.get('gen_pairs', 0), control_reco_pairs=control.get('reco_pairs', 0), training_uncertainty='NOT_EVALUATED')
                                records.append(row)
                                state = 'supported' if valid else 'unsupported'
                                summary[family + '_' + state] += 1
                                grouped[(family, c, j)][state] += 1
        with (output / 'all_table_cells.csv').open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(records[0]))
            writer.writeheader()
            writer.writerows(records)
        stored = json.loads(str(source.Get('SupportSummary').GetString()))
        for family, label in [('map', 'jet_dependent'), ('jet_independent_map', 'jet_independent')]:
            for state in ('supported', 'unsupported'):
                if summary[family + '_' + state] != stored[label + '_' + state]:
                    raise ValueError('ROOT support summary differs')
        return records, dict(status='PASS_EVERY_REGULAR_CELL_VALUES_MASKS_COUNTERS_AXES', cells=len(records), totals=dict(summary), by_centrality_and_jet=[dict(family=k[0], centrality_bin=k[1], jet_bin=k[2], **v) for k, v in grouped.items()])
    finally:
        source.Close()


def failed_cell(result, rows, old_table, ROOT):
    point = dict(delta_r=0.000195, high_pt=13.37, low_pt=12.65, jet_pt=30, centrality=11)
    edges = result['binning']
    high, low = [bisect_right(edges['pt'], point[k]) - 1 for k in ('high_pt', 'low_pt')]
    j = bisect_right(edges['jet'], point['jet_pt']) - 1
    b = bisect_right(edges['dr_support'], point['delta_r']) - 1
    selected = [r for r in rows if r['centrality_bin'] == 0 and r['pt_high_low'] == edges['pt'][high] and r['pt_low_low'] == edges['pt'][low] and r['dr_bin'] == b and (r['jet_bin'] == j or r['family'] == 'jet_independent_map')]
    if len(selected) != 2:
        raise ValueError('Original crash point does not identify exactly two maps')
    previous = {}
    handle = ROOT.TFile.Open(str(old_table))
    if not handle or handle.IsZombie():
        raise ValueError('Unreadable original table')
    try:
        for row in selected:
            name = ('trackPairEfficiencyCorrectionCloseToJet' if row['family'] == 'map' else 'trackPairEfficiencyCorrection') + f'_C0T{high}A{low}'
            if row['family'] == 'map':
                name += f'J{j}'
            hist = handle.Get(name)
            if not hist:
                raise ValueError('Original comparison map absent')
            old_bin = hist.FindBin(point['delta_r'])
            previous[row['family']] = {field: handle.Get(name + suffix).GetBinContent(old_bin) for field, suffix in [('supported', '_valid'), ('gen_pairs', '_genPairs'), ('reco_pairs', '_recoPairs')]}
    finally:
        handle.Close()
    return dict(lookup=point, new_cells=selected, previous_cells=previous, previous_table_sha256=worker.digest(old_table), both_new_maps_unsupported=not any(r['supported'] for r in selected))


def figures(rows, result, output):
    os.environ.setdefault('MPLCONFIGDIR', '/tmp/jvelazqu/matplotlib')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    pt = result['binning']['pt']
    groups = defaultdict(list)
    for row in rows:
        groups[(row['centrality_bin'], row['jet_bin'])].append(row)
    paths = []
    for (c, j), group in groups.items():
        fig, axes = plt.subplots(3, 3, figsize=(14, 11), sharex=True)
        example = group[0]
        jets = 'inclusive selected-event pairs' if j == 'inclusive' else f'{example["jet_low"]:g}–{example["jet_high"]:g} GeV jets'
        fig.suptitle(f'OO MC Nominal, {example["centrality_low"]}–{example["centrality_high"]}%; {jets}\n817 forests / {result["event_counts"]["raw"]:,} raw events; {result["event_counts"]["train"]:,} training events')
        for high, ax in enumerate(axes.flat):
            valid_any = False
            valid_values = []
            for low in range(high + 1):
                line = sorted((r for r in group if r['pt_high_low'] == pt[high] and r['pt_low_low'] == pt[low]), key=lambda r: r['dr_bin'])
                valid_any = valid_any or any(r['supported'] for r in line)
                valid_values.extend(r['normalized_efficiency'] for r in line if r['supported'])
                ax.plot([(r['delta_r_low'] + r['delta_r_high']) / 2 for r in line], [r['normalized_efficiency'] if r['supported'] else math.nan for r in line], '.-', lw=.7, ms=2, label=f'{pt[low]:g}–{pt[low + 1]:g}')
            ax.set_title(f'High track pT {pt[high]:g}–{pt[high + 1]:g} GeV', fontsize=10)
            if valid_values and max(valid_values) / min(valid_values) > 30:
                ax.set_yscale('log')
            ax.set_xscale('log')
            ax.set_xlim(max(result['binning']['dr_support'][1] / 2, 1e-6), .8)
            ax.axhline(1, color='black', ls='--', lw=.7)
            ax.grid(alpha=.2)
            ax.set_xlabel('Pair ΔR')
            ax.set_ylabel('Normalized pair yield ratio')
            if valid_any:
                ax.legend(title='Low track pT (GeV)', fontsize=6, title_fontsize=6, ncol=2)
            else:
                ax.text(.5, .5, 'NO SUPPORTED CELLS', ha='center', va='center', transform=ax.transAxes, fontsize=10, bbox=dict(facecolor='white', edgecolor='none'))
        fig.text(.04, .025, 'ε = reco single-track-corrected n=0 pair yield / (α × generator pair yield); α from strict 0.1 < ΔR < 0.4.\nGaps indicate unsupported cells. Minimum 10 raw gen/reco pairs in both cell and control. No smoothing; training-map uncertainty not evaluated.', fontsize=8)
        fig.tight_layout(rect=(0, .06, 1, .94))
        path = output / f'C{c}_{"inclusive" if j == "inclusive" else "J" + str(j)}_all_track_bins.pdf'
        fig.savefig(path)
        plt.close(fig)
        paths.append(path.name)
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--campaign', type=Path, required=True)
    parser.add_argument('--destination', type=Path, required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--stage', choices=('train', 'finalize'), default='finalize')
    parser.add_argument('--old-table', type=Path, default=REPO / 'trackCorrectionTables/OO2025/pair/trackPairEfficiencyCorrection_OO_Nominal.root')
    args = parser.parse_args()
    campaign = load(args.campaign)
    campaign_hash = worker.digest(args.campaign)
    args.work.mkdir(parents=True, exist_ok=False)
    args.destination.mkdir(parents=True, exist_ok=False)
    receipt = worker.checked_receipt(campaign, campaign_hash, args.stage, -1, args.work)
    expected = dict(raw=99668000, selected=84264373, train=42135927, holdout=42128446)
    if receipt.get('event_counts') != expected or receipt.get('source_files') != 817:
        raise ValueError('Published coverage differs from audited full source')
    name = 'training.json.gz' if args.stage == 'train' else 'candidate.json.gz'
    data_path = worker.materialize(receipt, name, args.work)
    payload = worker.materialize(receipt, 'trackPairEfficiencyCorrection_OO_Nominal.root', args.work)
    result = load(data_path)
    if result['event_counts'] != expected or result['identity_audit']['raw_unique_physical_ids'] != expected['raw'] or len(result['shards']) != 817 or result['identity_audit']['status'] != 'PASS':
        raise ValueError('Incomplete merged exposure or identity audit')
    import ROOT
    ROOT.gROOT.SetBatch(True)
    records, audit = cells(ROOT, result, payload, args.destination)
    inclusive = {(r['centrality_bin'], r['pt_high_low'], r['pt_low_low'], r['dr_bin']): r['supported'] for r in records if r['family'] == 'jet_independent_map'}
    outcomes = defaultdict(Counter)
    for r in records:
        if r['family'] != 'map':
            continue
        key = (r['centrality_bin'], r['pt_high_low'], r['pt_low_low'], r['dr_bin'])
        state = 'direct' if r['supported'] else ('inclusive_fallback' if inclusive[key] else 'both_unsupported')
        outcomes[(r['centrality_bin'], r['jet_low'], r['jet_high'])][state] += 1
    audit['lookup_outcomes_by_centrality_and_jet'] = [dict(centrality_bin=k[0], jet_low=k[1], jet_high=k[2], **v) for k, v in outcomes.items()]
    audit['metric_scope'] = 'Unweighted regular cells; these are not yield fractions, uncertainty estimates or bias estimates.'
    failure = failed_cell(result, records, args.old_table, ROOT)
    for source in (data_path, payload, args.campaign, args.work / (args.stage + '.run.json')):
        shutil.copy2(source, args.destination / source.name)
    if args.stage == 'finalize':
        summary = worker.materialize(receipt, 'validation_summary.json', args.work)
        shutil.copy2(summary, args.destination / summary.name)
    (args.destination / 'figures').mkdir()
    plots = figures(records, result, args.destination / 'figures')
    report = dict(status='PROJECTED_FULL_SAMPLE_NOMINAL', created_utc=datetime.now(timezone.utc).isoformat(), projection_tool_sha256=worker.digest(Path(__file__)), campaign=campaign['tag'], campaign_sha256=campaign_hash, stage=args.stage, source_files=817, event_counts=result['event_counts'], identity_audit=result['identity_audit'], payload_sha256=worker.digest(payload), merged_data_sha256=worker.digest(data_path), root_verification=audit, original_crash_cell=failure, figures=plots, batch_status=result['batch_status'], shape_status=result.get('shape_status', 'HOLDOUT_PENDING'), finite_training_map_uncertainty='NOT_EVALUATED', production_payload_activated=False, figure_scale_policy='Logarithmic vertical axis when supported ratios span a factor greater than 30')
    note = [
        '# OO nominal pair tracking table', '',
        f"Campaign: {campaign['tag']}",
        f"Source: 817 forests, {expected['raw']:,} raw events; {expected['selected']:,} selected events.",
        f"Estimator: {expected['train']:,} selected training events; independent holdout: {expected['holdout']:,} events.",
        'All raw source events enter the exact global identity audit. The existing deterministic physical-event fold is retained.', '',
        'The ROOT payload stores normalized single-track-corrected n=0 reconstructed/generator pair yield ratios. The runtime applies their reciprocal.',
        'Raw pair and strict 0.1 < ΔR < 0.4 normalization-control sums are combined before deriving ratios or applying the minimum-pair support requirement.',
        'No averaging of file-level efficiencies, EEC momentum weighting, smoothing, or unity filling is used in the table.', '',
        f"Payload SHA256: {report['payload_sha256']}",
        f"Coverage/mask/ratio/counter/axis verification: {audit['status']} ({audit['cells']:,} regular cells).",
        'all_table_cells.csv contains every cell, raw counters, normalization controls and support reason.',
        'figures/ contains one PDF per centrality and jet selection, with all track-pT combinations.', '',
        f"Processing status: {result['batch_status']}",
        f"Normalized-shape diagnostics: {report['shape_status']}",
        'Finite-training-map uncertainty has not been evaluated. Mask=0 cells remain unsupported, with NaN ratio values.',
        'The original failing lookup is recorded in projection_audit.json, including both map families and the installed-table comparison.',
        'This result is a separately versioned candidate; the installed correction has not been replaced.', '',
        'Reproduce with plotting/projectNominalOOPairs.py using the saved manifest and canonical stage receipt.', ''
    ]
    (args.destination / 'README.md').write_text('\n'.join(note))
    worker.save(args.destination / 'projection_audit.json', report)
    paths = [p for p in args.destination.iterdir() if p.is_file()]
    worker.save(args.destination / 'checksums.json', {**{p.name: worker.digest(p) for p in paths}, **{'figures/' + name: worker.digest(args.destination / 'figures' / name) for name in plots}})
    print(json.dumps({k: report[k] for k in ('status', 'event_counts', 'payload_sha256', 'root_verification', 'original_crash_cell')}, indent=2), flush=True)


if __name__ == '__main__':
    main()
