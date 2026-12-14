#!/usr/bin/env python3
"""Plot receipt-bound OO holdout EEC at three actual correction stages.

Absolute EEC per common weighted reconstructed jet. Uses only whole native
angular bins inside the requested range; never synthesizes a pair-on spectrum.
Statistical errors retain physical-event covariance, conditional on the map and
jet denominator. The finite-training-map uncertainty is not included.
"""
import argparse
from array import array
from collections import defaultdict
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
import numpy as np

REPO = Path(__file__).resolve().parents[1]
FIELDS = ('gen', 'single', 'pair')
LABELS = ('Generated particles', 'Tracks: nominal single', 'Tracks: nominal single + pair')
COLORS = ('#202020', '#cc4b37', '#007d79')
MARKERS = ('o', 's', '^')
SELECTIONS = ('C0_30', 'C30_50', 'C50_90')


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def ratio_error(stat, field, value, truth):
    ratio = value / truth
    terms = (stat[field + '2'], ratio * ratio * stat['gen2'],
             -2 * ratio * stat[field + '_gen'])
    variance = sum(terms)
    if variance < -1e-10 * max(abs(term) for term in terms):
        raise ValueError('Inconsistent event covariance')
    return math.sqrt(max(variance, 0.)) / truth


def load_channels(source, receipt):
    artifacts = {row['name']: row for row in receipt['artifacts']}
    if receipt['status'] != 'COMPLETE':
        raise ValueError('Finalization receipt is incomplete')
    if sha256(source) != artifacts[source.name]['sha256']:
        raise ValueError('Candidate SHA differs from finalization receipt')
    table = source.parent / 'trackPairEfficiencyCorrection_OO_Nominal.root'
    if sha256(table) != artifacts[table.name]['sha256']:
        raise ValueError('Table SHA differs from finalization receipt')
    with gzip.open(source, 'rt') as stream:
        result = json.load(stream)
    if result['event_counts'] != receipt['event_counts']:
        raise ValueError('Event counts differ from finalization receipt')
    if result['identity_audit']['status'] != 'PASS':
        raise ValueError('Missing successful physical-event identity audit')
    edges = result['binning']['dr_support']
    bins = [i for i in range(len(edges) - 1)
            if edges[i] >= .008 and edges[i + 1] <= .4]
    stats = {tuple(row['key']): row for row in result['event_statistics']}
    norms = {tuple(row['key']): row['weighted_jets'] for row in result['jet_event_sums']}
    grouped = defaultdict(list)
    for row in result['holdout_spectra']:
        system, radius, jet, power, centrality, ibin = row['key']
        if system == 'OO' and radius == 'R04' and jet in range(4, 8) and power in (1, 2) and centrality in SELECTIONS and ibin in bins:
            grouped[tuple(row['key'][:-1])].append(row)
    if len(grouped) != 24:
        raise ValueError('Missing requested OO channels')
    channels = {}
    for key, rows in grouped.items():
        rows.sort(key=lambda row: row['key'][-1])
        if [row['key'][-1] for row in rows] != bins:
            raise ValueError('Missing/repeated angular bins')
        _, _, jet, power, centrality = key
        norm = norms[('OO', 'R04', jet, centrality)]
        if norm <= 0:
            raise ValueError('Invalid weighted jet exposure')
        points = []
        for row in rows:
            if row['masked_pairs'] or row['masked_single']:
                raise ValueError('Unsupported contribution in requested OO channel')
            ibin = row['key'][-1]
            low, high = edges[ibin:ibin + 2]
            width = high - low
            stat = stats[tuple(row['key'])]
            point = {'bin': ibin, 'low': low, 'high': high, 'x': (low + high) / 2}
            for field in FIELDS:
                value = row[field]
                if value is None or not math.isfinite(value) or value <= 0:
                    raise ValueError('Missing/nonpositive spectrum value')
                point[field] = value / norm / width
                point[field + '_error'] = math.sqrt(stat[field + '2']) / norm / width
                if field != 'gen':
                    point[field + '_ratio'] = value / row['gen']
                    point[field + '_ratio_error'] = ratio_error(stat, field, value, row['gen'])
            points.append(point)
        channels[key] = {'key': list(key), 'jet_edges': result['binning']['jet'][jet:jet + 2],
                         'weighted_jets': norm, 'points': points,
                         'integral_ratios': {f: sum(r[f] for r in rows) / sum(r['gen'] for r in rows)
                                             for f in ('single', 'pair')}}
    metadata = {'created_utc': datetime.now(timezone.utc).isoformat(),
                'input': str(source.resolve()), 'input_sha256': sha256(source),
                'receipt': str((source.parent / 'finalize.run.json').resolve()),
                'receipt_sha256': sha256(source.parent / 'finalize.run.json'),
                'table': str(table.resolve()), 'table_sha256': sha256(table),
                'event_counts': result['event_counts'], 'display_window': [.008, .4],
                'whole_native_bin_coverage': [edges[bins[0]], edges[bins[-1] + 1]],
                'native_bins': bins, 'normalization': 'common selected weighted reconstructed jets and one native angular bin width',
                'particles': 'pT > 2 GeV, |eta| < 2.4; all subevents; same reconstructed R=0.4 jets',
                'weight': '(pT1*pT2)^n times native event/jet weights and indicated tracking corrections',
                'uncertainty': result['covariance_status'],
                'qualification': 'before/after diagnostic, not a declaration of residual closure',
                'source_code': str(Path(__file__).resolve()), 'source_sha256': sha256(__file__)}
    return channels, metadata


def draw_panels(top, ratio, channel, n, legend=False):
    points = channel['points']
    x = np.array([p['x'] for p in points])
    xerr = np.array([(p['high'] - p['low']) / 2 for p in points])
    ratio_extents = [1.]
    for field, label, color, marker in zip(FIELDS, LABELS, COLORS, MARKERS):
        y = np.array([p[field] for p in points])
        err = np.array([p[field + '_error'] for p in points])
        top.errorbar(x, y, yerr=err, xerr=xerr, color=color, marker=marker,
                     markersize=3.4, linewidth=1.05, elinewidth=.7, label=label,
                     markerfacecolor='white' if field == 'gen' else color, capsize=0)
        if field != 'gen':
            r = np.array([p[field + '_ratio'] for p in points])
            re = np.array([p[field + '_ratio_error'] for p in points])
            ratio.errorbar(x, r, yerr=re, xerr=xerr, color=color, marker=marker,
                           markersize=3.4, linewidth=1.05, elinewidth=.7, capsize=0)
            ratio_extents.extend(r - re)
            ratio_extents.extend(r + re)
    top.set_yscale('log')
    all_y = [p[f] for p in points for f in FIELDS]
    top.set_ylim(min(all_y) * .68, max(all_y) * 2.8)
    for axis in (top, ratio):
        axis.set_xscale('log')
        axis.set_xlim(.008, .4)
        axis.tick_params(which='both', direction='in', top=True, right=True)
        axis.xaxis.set_major_locator(LogLocator(base=10))
        axis.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{x:g}'))
        axis.xaxis.set_minor_formatter(NullFormatter())
    top.tick_params(labelbottom=False)
    top.set_ylabel(r'$(1/N_{\mathrm{jet}})\,d\Sigma^{(%d)}/d\Delta R$' % n)
    ratio.axhline(1., color='.4', linewidth=.85, linestyle='--')
    span = max(max(ratio_extents) - min(ratio_extents), .08)
    ratio.set_ylim(min(min(ratio_extents) - .12 * span, .94),
                   max(max(ratio_extents) + .12 * span, 1.06))
    ratio.set_ylabel('Reco / gen')
    ratio.set_xlabel(r'$\Delta R$')
    ratio.grid(axis='y', alpha=.16)
    low, high = channel['jet_edges']
    top.text(.045, .95, rf'${low:g}\leq p_{{\mathrm{{T,jet}}}}<{high:g}$ GeV',
             transform=top.transAxes, ha='left', va='top', fontsize=10)
    if legend:
        top.legend(loc='lower right', fontsize=8, frameon=False)


def export_root(channels, metadata, path):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    rootfile = ROOT.TFile(str(path), 'RECREATE')
    ROOT.TObjString(json.dumps(metadata, sort_keys=True)).Write('Provenance')
    for key, channel in sorted(channels.items()):
        directory = rootfile.mkdir('_'.join(str(x) for x in key))
        directory.cd()
        points = channel['points']
        edges = [p['low'] for p in points] + [points[-1]['high']]
        for field in FIELDS:
            hist = ROOT.TH1D(field, ';#DeltaR;EEC per weighted jet', len(points), array('d', edges))
            for ibin, point in enumerate(points, 1):
                hist.SetBinContent(ibin, point[field])
                hist.SetBinError(ibin, point[field + '_error'])
            hist.Write()
            if field != 'gen':
                graph = ROOT.TGraphErrors(len(points))
                graph.SetName(field + '_over_gen')
                for i, point in enumerate(points):
                    graph.SetPoint(i, point['x'], point[field + '_ratio'])
                    graph.SetPointError(i, (point['high'] - point['low']) / 2, point[field + '_ratio_error'])
                graph.Write()
        rootfile.cd()
    rootfile.Close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=REPO / 'projected/OOMC_NominalPairs_99M_20261126_v1/final/candidate.json.gz')
    parser.add_argument('--output', type=Path, required=True, help='New, nonexistent output directory')
    args = parser.parse_args()
    receipt = json.loads((args.input.parent / 'finalize.run.json').read_text())
    channels, metadata = load_channels(args.input, receipt)
    args.output.mkdir(parents=True, exist_ok=False)
    plt.rcParams.update({'font.size': 10, 'axes.labelsize': 11, 'pdf.fonttype': 42, 'ps.fonttype': 42})
    with PdfPages(args.output / 'OO_all_selections.pdf') as book:
        for n in (1, 2):
            for centrality in SELECTIONS:
                cent = centrality[1:].replace('_', '–')
                fig = plt.figure(figsize=(15.2, 6.3))
                grid = fig.add_gridspec(2, 4, height_ratios=(3.0, 1.35), hspace=.04, wspace=.38,
                                        left=.065, right=.985, top=.79, bottom=.17)
                for col, jet in enumerate(range(4, 8)):
                    top = fig.add_subplot(grid[0, col])
                    ratio = fig.add_subplot(grid[1, col], sharex=top)
                    draw_panels(top, ratio, channels[('OO', 'R04', jet, n, centrality)], n, col == 0)
                fig.text(.065, .955, 'OO MC  |  Tracking correction before / after', fontsize=16, weight='bold')
                fig.text(.065, .90, f'Centrality {cent}%, n = {n}; common reconstructed R = 0.4 jets; all subevents', fontsize=11)
                fig.text(.065, .853, r'$p_{\mathrm{T,track}}>2$ GeV, $|\eta_{\mathrm{track}}|<2.4$; independent 42.13M-event holdout', fontsize=11)
                fig.text(.065, .065, 'Physical-event statistical errors; fixed map and jet normalization. Finite-map uncertainty is not included.', fontsize=9)
                fig.text(.065, .03, 'Whole native bins: 0.009870 ≤ ΔR < 0.397647; common absolute scale. Pair table: OO nominal 99M, SHA256 34d2fccf…', fontsize=9)
                stem = args.output / f'OO_{centrality}_n{n}_before_after'
                fig.savefig(stem.with_suffix('.pdf'))
                fig.savefig(stem.with_suffix('.png'), dpi=160)
                book.savefig(fig)
                plt.close(fig)
    with (args.output / 'OO_curves.csv').open('w', newline='') as stream:
        columns = ['centrality', 'n', 'jet_low', 'jet_high', 'weighted_jets'] + list(next(iter(channels.values()))['points'][0])
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        for key, channel in sorted(channels.items()):
            for point in channel['points']:
                writer.writerow(dict(centrality=key[4], n=key[3], jet_low=channel['jet_edges'][0],
                                     jet_high=channel['jet_edges'][1], weighted_jets=channel['weighted_jets'], **point))
    export_root(channels, metadata, args.output / 'OO_curves.root')
    summary = []
    for key, channel in sorted(channels.items()):
        summary.append({k: v for k, v in channel.items() if k != 'points'} | {
            'angular_bins': len(channel['points']),
            'ratio_ranges': {f: [min(p[f + '_ratio'] for p in channel['points']), max(p[f + '_ratio'] for p in channel['points'])] for f in ('single', 'pair')}})
    (args.output / 'OO_review.json').write_text(json.dumps({'provenance': metadata, 'channels': summary}, indent=2, allow_nan=False) + '\n')
    checksums = {p.name: sha256(p) for p in sorted(args.output.iterdir()) if p.is_file()}
    (args.output / 'checksums.json').write_text(json.dumps(checksums, indent=2) + '\n')
    print(json.dumps({'status': 'OO_THREE_CURVES_EXPORTED', 'channels': len(channels), 'points_per_channel': 22,
                      'output': str(args.output.resolve())}))


if __name__ == '__main__':
    main()
