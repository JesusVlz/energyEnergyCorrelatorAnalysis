#!/usr/bin/env python3
"""Combine audited OO holdout and explicitly preliminary matched-input pp curves."""
import argparse
from collections import defaultdict
import csv
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from plotTrackingPairBeforeAfter import draw_panels, sha256


def read_curves(path, centrality=None):
    groups = defaultdict(list)
    with path.open() as stream:
        for row in csv.DictReader(stream):
            if centrality and row['centrality'] != centrality:
                continue
            key = (int(row['n']), float(row['jet_low']), float(row['jet_high']))
            point = {name: float(row[name]) for name in (
                'low', 'high', 'x', 'gen', 'single', 'pair',
                'gen_error', 'single_error', 'pair_error', 'single_ratio',
                'pair_ratio', 'single_ratio_error', 'pair_ratio_error')}
            groups[key].append(point)
    return {key: {'jet_edges': list(key[1:]), 'points': sorted(points, key=lambda p: p['low'])}
            for key, points in groups.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--oo-csv', required=True, type=Path)
    parser.add_argument('--pp-csv', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path, help='New output directory')
    args = parser.parse_args()
    oo = read_curves(args.oo_csv, 'C0_30')
    pp = read_curves(args.pp_csv)
    keys = [(n, low, high) for n in (1, 2) for low, high in ((40., 80.), (80., 120.), (120., 160.))]
    if any(key not in oo or key not in pp for key in keys):
        raise ValueError('Missing a matched comparison selection')
    edge_differences = []
    for key in keys:
        left = [(p['low'], p['high']) for p in oo[key]['points']]
        right = [(p['low'], p['high']) for p in pp[key]['points']]
        # The pp THnSparse serializes these boundaries at float32 precision;
        # OO's native reducer retains double precision. Keep each native width.
        if len(left) != len(right) or any(not math.isclose(a, b, rel_tol=2e-7, abs_tol=1e-12)
                                          for ab, cd in zip(left, right) for a, b in zip(ab, cd)):
            raise ValueError('OO/pp native angular bins differ; inspect before combining')
        edge_differences.extend(abs(a - b) for ab, cd in zip(left, right) for a, b in zip(ab, cd))
    args.output.mkdir(parents=True, exist_ok=False)
    plt.rcParams.update({'font.size': 11, 'axes.labelsize': 12, 'pdf.fonttype': 42})
    with PdfPages(args.output / 'OO_pp_all_comparisons.pdf') as book:
        for key in keys:
            n, low, high = key
            fig = plt.figure(figsize=(10.8, 7.0))
            grid = fig.add_gridspec(2, 2, height_ratios=(3., 1.35), hspace=.04, wspace=.27,
                                    left=.095, right=.98, bottom=.23, top=.78)
            ratios = []
            for col, (case, channel) in enumerate((('OO', oo[key]), ('pp', pp[key]))):
                top = fig.add_subplot(grid[0, col])
                ratio = fig.add_subplot(grid[1, col], sharex=top)
                draw_panels(top, ratio, channel, n, legend=False)
                ratios.append(ratio)
                if col == 0:
                    handles, labels = top.get_legend_handles_labels()
                subtitle = 'OO, 0–30%: independent holdout' if case == 'OO' else 'pp: preliminary pair table'
                top.set_title(subtitle, fontsize=12, pad=10)
            limits = (min(axis.get_ylim()[0] for axis in ratios), max(axis.get_ylim()[1] for axis in ratios))
            for ratio in ratios:
                ratio.set_ylim(*limits)
            fig.legend(handles, labels, loc='upper left', bbox_to_anchor=(.095, .855),
                       ncol=3, frameon=False, fontsize=9, borderaxespad=0.,
                       handletextpad=.4, columnspacing=1.2)
            fig.text(.095, .95, 'MC EEC before / after tracking corrections', fontsize=16, weight='bold')
            fig.text(.095, .90, rf'Common reconstructed $R=0.4$ jets; $p_{{\mathrm{{T,track}}}}>2$ GeV, $|\eta_{{\mathrm{{track}}}}|<2.4$; $n={n}$', fontsize=11)
            fig.text(.095, .12, 'OO: nominal 99M table; 42.13M independent holdout events; event-correlated ratio errors.', fontsize=9)
            fig.text(.095, .085, 'pp: 115 shared forests, 35.86M source events; older 20261116 map; independent-error approximation.', fontsize=9)
            fig.text(.095, .05, 'Whole native bins: 0.009870 ≤ ΔR < 0.397647. Finite-map uncertainty is not included.', fontsize=9)
            fig.text(.095, .015, 'pp map derived with JetID off, applied with JetID on; this pp diagnostic is not a final closure qualification.', fontsize=9)
            stem = args.output / f'OO_pp_n{n}_J{low:g}-{high:g}_before_after'
            fig.savefig(stem.with_suffix('.pdf'))
            fig.savefig(stem.with_suffix('.png'), dpi=170)
            book.savefig(fig)
            plt.close(fig)
    report = {'status': 'OO_HOLDOUT_AND_PRELIMINARY_PP_DIAGNOSTICS',
              'oo_input': str(args.oo_csv.resolve()), 'oo_input_sha256': sha256(args.oo_csv),
              'pp_input': str(args.pp_csv.resolve()), 'pp_input_sha256': sha256(args.pp_csv),
              'source_sha256': sha256(__file__), 'oo_centrality': [0, 30],
              'angular_axis_alignment': 'native axes agree within 2e-7 relative serialization tolerance; no rebinning',
              'maximum_angular_edge_difference': max(edge_differences),
              'ratio_axis_scale': 'same y limits for OO and pp within each figure; all plotted errors included',
              'comparisons': [list(key) for key in keys],
              'note': 'requested common range 40–160 GeV; pp uses an older preliminary table, so do not present as final-table validation'}
    (args.output / 'comparison_provenance.json').write_text(json.dumps(report, indent=2) + '\n')
    (args.output / 'checksums.json').write_text(json.dumps({p.name: sha256(p) for p in sorted(args.output.iterdir()) if p.is_file()}, indent=2) + '\n')
    print(json.dumps(report))


if __name__ == '__main__':
    main()
