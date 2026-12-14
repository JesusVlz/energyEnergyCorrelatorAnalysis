#!/usr/bin/env python3
"""Measured OO/pp EEC controls: PDF figures, native ROOT/JSON backing on EOS.
Run: bash validation/run3Workflow/offline_runtime.sh python3 plotting/plotMergedDataDecomposition.py
"""
from __future__ import annotations
import argparse
from array import array
import hashlib
import json
from pathlib import Path
import ROOT
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
CENTRALITIES = ((0, 30), (30, 50), (50, 90))
JET_BINS = ((40, 80), (80, 120), (120, 160))
PAIRINGS = ('SignalConePair', 'SignalMixedConePair', 'SignalSecondMixedConePair',
            'MixedConePair', 'MixedMixedConePair', 'SecondMixedConePair',
            'SignalPerpendicularConePair', 'SignalSecondPerpendicularConePair',
            'PerpendicularConePair', 'PerpendicularPerpendicularConePair', 'SecondPerpendicularConePair')
COMPONENTS = ('inclusive', 'background_mixed', 'background_perpendicular', 'signal_mixed', 'signal_perpendicular')
COLORS = dict(inclusive='#161616', background_mixed='#c33b35', signal_mixed='#c33b35',
              background_perpendicular='#2465b1', signal_perpendicular='#2465b1')
LABELS = dict(inclusive=r'Inclusive $R$', background_mixed=r'Mixed-cone $B$',
              background_perpendicular=r'Perpendicular-cone $B$', signal_mixed=r'Mixed-cone $R-B$',
              signal_perpendicular=r'Perpendicular-cone $R-B$')


def card_vector(f, name):
    obj = f.Get('JCard/' + name)
    if not obj:
        raise RuntimeError(f'Missing JCard/{name} in {f.GetName()}')
    return [float(obj.GetMatrixArray()[i]) for i in range(obj.GetNrows())]


def physical_bin(edges, interval):
    matches = [i for i in range(len(edges)-1) if np.allclose(edges[i:i+2], interval, rtol=0, atol=1e-6)]
    if len(matches) != 1:
        raise RuntimeError(f'Cannot match physical interval {interval} in {edges}')
    return matches[0]


def values(h, flow=False):
    return np.array([h.GetBinContent(i) for i in range(0 if flow else 1, h.GetNbinsX() + (2 if flow else 1))])


def errors(h, flow=False):
    return np.array([h.GetBinError(i) for i in range(0 if flow else 1, h.GetNbinsX() + (2 if flow else 1))])


def clone(h, name):
    result = h.Clone(name)
    result.SetDirectory(0)
    return result


def make_panel(f, system, weight, cent, jet):
    ce = card_vector(f, 'CentralityBinEdges')
    je = card_vector(f, 'JetPtBinEdgesEEC')
    te = card_vector(f, 'TrackPtBinEdgesEEC')
    if card_vector(f, 'WeightExponent') != [float(weight)]:
        raise RuntimeError('Energy weight mismatch')
    ic = physical_bin(ce, cent) if system == 'OO' else 0
    ij = physical_bin(je, jet)
    it = next(i for i, x in enumerate(te[:-1]) if abs(x - 2) < 1e-6)
    sources, source_paths = {}, {}
    for pairing in PAIRINGS:
        path = f'energyEnergyCorrelator/{pairing}/energyEnergyCorrelator{pairing}_C{ic}T{it}J{ij}'
        h = f.Get(path)
        if not h or not h.InheritsFrom('TH1') or h.GetSumw2N() == 0:
            raise RuntimeError(f'Missing native histogram/Sumw2: {f.GetName()}:{path}')
        sources[pairing] = clone(h, 'source_' + pairing)
        source_paths[pairing] = path
    raw = clone(sources['SignalConePair'], 'inclusive_native')
    nbins = raw.GetNbinsX()
    edges = np.array([raw.GetXaxis().GetBinLowEdge(i) for i in range(1, nbins + 2)])
    if nbins < 27:
        raise RuntimeError('Native angular histogram has fewer than 27 bins')
    for name, h in sources.items():
        if not np.array_equal(edges, [h.GetXaxis().GetBinLowEdge(i) for i in range(1, h.GetNbinsX()+2)]):
            raise RuntimeError(f'Angular axis mismatch: {name}')
        if not (np.isfinite(values(h, True)).all() and np.isfinite(errors(h, True)).all()):
            raise RuntimeError(f'Nonfinite native contents/errors: {name}')
    # Native projections are densities, already divided by DeltaR bin width.
    # Match the Run-3 post-unfolding legacyC1 branch, without applying unfolding:
    # B = (JC1 + JC2)/2 + C1C1 - C1C2, for mixed and perpendicular cones.
    components = {'inclusive': raw}
    for method, cone, cross in (('mixed', 'Mixed', 'MixedMixed'),
                                ('perpendicular', 'Perpendicular', 'PerpendicularPerpendicular')):
        b = clone(sources[f'Signal{cone}ConePair'], f'background_{method}_native')
        b.Add(sources[f'SignalSecond{cone}ConePair'])
        b.Scale(0.5)
        b.Add(sources[f'{cone}ConePair'])
        b.Add(sources[f'{cross}ConePair'], -1)
        s = clone(raw, f'signal_{method}_native')
        s.Add(b, -1)
        components[f'background_{method}'], components[f'signal_{method}'] = b, s
    normalization = float(raw.Integral(4, 27, 'width'))
    if not np.isfinite(normalization) or normalization <= 0:
        raise RuntimeError(f'Invalid common inclusive normalization: {normalization}')
    normalized, component_report = {}, {}
    for name, h in components.items():
        if not (np.isfinite(values(h, True)).all() and np.isfinite(errors(h, True)).all()):
            raise RuntimeError(f'Nonfinite derived contents/errors: {name}')
        normalized[name] = clone(h, name + '_normalized')
        normalized[name].Scale(1 / normalization)
        component_report[name] = {
            'native_width_integral_bins_4_to_27': float(h.Integral(4, 27, 'width')),
            'native_width_integral_all_regular_bins': float(h.Integral('width')),
            'negative_regular_bins': (np.flatnonzero(values(h) < 0)+1).tolist()}
    residuals = {}
    for method in ('mixed', 'perpendicular'):
        r = values(raw, True)
        residual = r - values(components[f'background_{method}'], True) - values(components[f'signal_{method}'], True)
        relative = float(np.max(np.abs(residual)) / max(float(np.max(np.abs(r))), 1))
        residuals[method] = dict(maximum_absolute_residual=float(np.max(np.abs(residual))),
                                 maximum_residual_relative_to_max_inclusive=relative)
        if relative > 1e-12:
            raise RuntimeError(f'R=B+S failed: {system}, n={weight}, {cent}, {jet}')
    ratios, ratio_report = {}, {}
    for kind in ('background', 'signal'):
        den, num = values(components[kind+'_mixed']), values(components[kind+'_perpendicular'])
        good = np.isfinite(den) & np.isfinite(num) & (den > 0)
        ratios[kind] = np.full(nbins, np.nan)
        ratios[kind][good] = num[good] / den[good]
        ratio_report[kind] = dict(masked_native_bins=(np.flatnonzero(~good)+1).tolist(),
                                 central_values_regular_bins=[float(x) if np.isfinite(x) else None for x in ratios[kind]])
    actual_cent = tuple(ce[ic:ic+2])
    ident = f'{system}_n{weight}_C{actual_cent[0]:g}-{actual_cent[1]:g}_J{jet[0]}-{jet[1]}'
    report = dict(system=system, weight=weight, centrality=list(actual_cent), jet_pt_GeV=list(jet),
                  track_pt_threshold_GeV=2, native_bin_indices=dict(centrality=ic, jet=ij, track=it),
                  source_file=f.GetName(), source_paths=source_paths,
                  common_inclusive_normalization=normalization, normalization_native_bins=[4, 27],
                  normalization_window_DeltaR=[float(edges[3]), float(edges[27])],
                  components=component_report, R_equals_B_plus_S=residuals, ratios_perpendicular_over_mixed=ratio_report)
    return dict(identifier=ident, system=system, weight=weight, centrality=actual_cent, jet_bin=jet,
                source_histograms=sources, components=components, normalized=normalized,
                edges=edges, ratios=ratios, report=report)


def draw_panel(fig, subplot, p):
    nested = subplot.subgridspec(3, 1, height_ratios=[3.6, 1, 1], hspace=0.06)
    ax = fig.add_subplot(nested[0])
    ab = fig.add_subplot(nested[1], sharex=ax)
    ass = fig.add_subplot(nested[2], sharex=ax)
    edges = p['edges']
    centers = 0.5*(edges[:-1] + edges[1:])
    selected = (centers >= 0.008) & (centers <= edges[27])
    all_values = np.concatenate([values(p['normalized'][n])[selected] for n in COMPONENTS])
    signed = bool(np.any(all_values <= 0))
    if signed:
        positive = all_values[all_values > 0]
        threshold = max(float(np.percentile(positive, 15))*0.15, 1e-6) if positive.size else 1e-4
        ax.set_yscale('symlog', linthresh=threshold)
        ax.axhline(0, color='0.65', lw=0.7)
    else:
        ax.set_yscale('log')
    for name in COMPONENTS:
        y, e = values(p['normalized'][name]), errors(p['normalized'][name])
        ax.stairs(y, edges, color=COLORS[name], lw=1.6 if name == 'inclusive' else 1.3,
                  linestyle='--' if name.startswith('background') else '-', label=LABELS[name])
        ax.errorbar(centers[selected], y[selected], yerr=e[selected], fmt='none',
                    ecolor=COLORS[name], elinewidth=0.65, alpha=0.43, capsize=0)
    label = 'OO' if p['system'] == 'OO' else 'pp reference (same in each centrality figure)'
    text = f"{label}, $n={p['weight']}$"
    if p['system'] == 'OO':
        text += f", {p['centrality'][0]:g}–{p['centrality'][1]:g}%"
    ax.text(0.025, 0.97, text, transform=ax.transAxes, va='top', fontsize=10, fontweight='bold')
    if signed:
        ax.text(0.025, 0.89, 'Signed bins retained (symmetric log scale)', transform=ax.transAxes,
                va='top', fontsize=8, color='0.35')
    ax.set_ylabel('EEC / common inclusive integral', fontsize=10)
    # Set y limits from displayed bins, not native bins outside the x window.
    if signed:
        ax.set_ylim(min(float(np.min(all_values))*1.4, -threshold),
                    max(float(np.max(all_values))*3, threshold*10))
    else:
        ax.set_ylim(float(np.min(all_values))*0.5, float(np.max(all_values))*3)
    for ratio_axis, kind, label in ((ab, 'background', r'$B_{\perp}/B_{\rm mixed}$'),
                                    (ass, 'signal', r'$S_{\perp}/S_{\rm mixed}$')):
        y = p['ratios'][kind]
        mask = selected & np.isfinite(y)
        ratio_axis.axhline(1, color='0.4', lw=0.8, ls=':')
        ratio_axis.plot(centers[mask], y[mask], color='#2465b1', marker='o', ms=2.2, lw=0.9)
        ratio_axis.set_ylabel(label, fontsize=10)
        ratio_axis.tick_params(axis='y', labelsize=8)
        ratio_axis.margins(y=0.22)
    for axis in (ax, ab, ass):
        axis.set_xscale('log')
        axis.set_xlim(0.008, float(edges[27]))
        axis.grid(axis='both', alpha=0.13, linewidth=0.6)
        axis.tick_params(direction='in', top=True, right=True)
    ax.tick_params(labelbottom=False)
    ab.tick_params(labelbottom=False)
    ass.set_xlabel(r'$\Delta R$', fontsize=11)
    return signed


def write_backing(path, panels, metadata):
    backing = ROOT.TFile.Open(str(path), 'CREATE')
    if not backing or backing.IsZombie():
        raise RuntimeError(f'Cannot create new backing ROOT file {path}')
    for p in panels:
        directory = backing.mkdir(p['identifier'])
        directory.cd()
        for h in p['source_histograms'].values():
            h.Write()
        for name, h in p['components'].items():
            h.Write()
            p['normalized'][name].Write()
            by = clone(h, name + '_binYield')
            for ib in range(1, h.GetNbinsX()+1):
                by.SetBinContent(ib, h.GetBinContent(ib)*h.GetBinWidth(ib))
                by.SetBinError(ib, h.GetBinError(ib)*h.GetBinWidth(ib))
            by.Write()
        for kind, y in p['ratios'].items():
            good = np.isfinite(y)
            x = 0.5*(p['edges'][:-1] + p['edges'][1:])
            graph = ROOT.TGraph(int(np.sum(good)), array('d', x[good]), array('d', y[good]))
            graph.SetName(kind + '_ratio_perpendicular_over_mixed_central_values')
            graph.Write()
        ROOT.TNamed('panel_metadata_json', json.dumps(p['report'], allow_nan=False)).Write()
    backing.cd()
    ROOT.TNamed('metadata_json', json.dumps(metadata, allow_nan=False)).Write()
    backing.Close()


def main():
    repo = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir', type=Path, default=repo/'projected/DATA_decomposition_20261130')
    parser.add_argument('--figure-dir', type=Path, default=repo/'figures/OO_pp_DATA_decomposition_20261130')
    args = parser.parse_args()
    args.input_dir, args.figure_dir = args.input_dir.resolve(), args.figure_dir.resolve()
    args.figure_dir.mkdir(parents=True, exist_ok=True)
    pdf_paths = {(c,j): args.figure_dir/f'measured_OO_pp_C{c[0]}-{c[1]}_J{j[0]}-{j[1]}_n1_n2.pdf'
                 for c in CENTRALITIES for j in JET_BINS}
    root_path = args.input_dir/'measured_decomposition_backing.root'
    json_path = args.input_dir/'measured_decomposition_validation.json'
    collisions = [str(p) for p in [*pdf_paths.values(), root_path, json_path] if p.exists()]
    if collisions:
        raise RuntimeError('Refusing to overwrite existing products: ' + ', '.join(collisions))
    files, panels, lookup = {}, [], {}
    for system in ('OO', 'pp'):
        for weight in (1, 2):
            path = args.input_dir/f'{system}_n{weight}_projected.root'
            f = ROOT.TFile.Open(str(path), 'READ')
            if not f or f.IsZombie():
                raise RuntimeError(f'Cannot read {path}')
            files[system,weight] = f
            for cent in CENTRALITIES if system == 'OO' else (CENTRALITIES[0],):
                for jet in JET_BINS:
                    p = make_panel(f, system, weight, cent, jet)
                    panels.append(p)
                    lookup[system,weight,cent if system == 'OO' else None,jet] = p
    plt.rcParams.update({'font.family':'DejaVu Sans', 'pdf.fonttype':42, 'axes.labelsize':10,
                         'xtick.labelsize':9, 'ytick.labelsize':9, 'figure.facecolor':'white'})
    figure_report = []
    for (cent,jet), pdf_path in pdf_paths.items():
        fig = plt.figure(figsize=(14.8, 13.7))
        outer = fig.add_gridspec(2, 2, left=0.075, right=0.975, bottom=0.125,
                                top=0.88, wspace=0.21, hspace=0.26)
        signed_panels = []
        for row,system in enumerate(('OO','pp')):
            for col,weight in enumerate((1,2)):
                p = lookup[system,weight,cent if system == 'OO' else None,jet]
                if draw_panel(fig, outer[row,col], p):
                    signed_panels.append(p['identifier'])
        fig.suptitle('Measured EEC decomposition — NOT UNFOLDED', fontsize=19, y=0.978, fontweight='bold')
        fig.text(0.5, 0.947, rf'OO {cent[0]}–{cent[1]}% + pp reference  |  ${jet[0]}<p_{{T}}^{{\rm jet}}<{jet[1]}$ GeV  |  $p_{{T}}^{{\rm track}}>2$ GeV', ha='center', fontsize=12)
        handles = [Line2D([0], [0], color=COLORS[n], lw=1.6,
                          ls='--' if n.startswith('background') else '-', label=LABELS[n])
                   for n in COMPONENTS]
        fig.legend(handles=handles, loc='center', bbox_to_anchor=(0.5, 0.917),
                   ncol=5, frameon=False, fontsize=9.5, handlelength=2.5, columnspacing=1.8)
        fig.text(0.5, 0.075, r'Run-3 legacyC1: $B=\frac{1}{2}(JC_1+JC_2)+C_1C_1-C_1C_2$,  $S=R-B$.  Background transfer factors pending.', ha='center', fontsize=10)
        fig.text(0.5, 0.052, r'All five curves share $\int R\,d\Delta R$ over native bins 4–27 ($0.005098<\Delta R<0.397647$). No per-curve normalization.', ha='center', fontsize=9)
        fig.text(0.5, 0.030, 'Error bars: native Sumw2 with independent-component propagation; shared covariance and normalization uncertainty omitted.\nRatios show central values only; nonpositive mixed-cone denominators are masked. These are measured-level controls.', ha='center', fontsize=8.8, linespacing=1.4, color='0.3')
        fig.savefig(pdf_path, format='pdf', metadata={'Title':'Measured OO/pp EEC decomposition — not unfolded', 'Subject':'LegacyC1 cone comparison; transfer factors pending'})
        plt.close(fig)
        if pdf_path.read_bytes()[:5] != b'%PDF-' or pdf_path.stat().st_size < 10000:
            raise RuntimeError(f'Invalid PDF product: {pdf_path}')
        figure_report.append(dict(path=str(pdf_path), size_bytes=pdf_path.stat().st_size,
                                  sha256=hashlib.sha256(pdf_path.read_bytes()).hexdigest(), signed_scale_panels=signed_panels))
        print('Saved', pdf_path, flush=True)
    metadata = dict(stage='measured_level_controls_not_unfolded', figure_formats=['pdf'], figures=figure_report,
                    figure_directory=str(args.figure_dir), backing_root=str(root_path),
                    estimator='Run3 legacyC1: B=0.5*(JC1+JC2)+C1C1-C1C2; S=R-B', unfolding_applied=False,
                    background_transfer_factors_applied=False, native_histograms_are_bin_width_normalized=True,
                    normalization='one common inclusive Integral(4,27, width) for all five components in each panel',
                    uncertainty_model='native Sumw2; independent component propagation, shared covariance and normalization uncertainty unavailable/omitted',
                    ratio_uncertainties='not evaluated; central values only; mixed denominator <=0 masked',
                    unique_panels=len(panels), panels=[p['report'] for p in panels],
                    validation=dict(all_native_and_derived_bins_and_errors_finite=True,
                                    R_equals_B_plus_S_relative_tolerance=1e-12,
                                    all_component_angular_axes_identical=True, physical_bin_lookup_from_JCard=True,
                                    pdf_count=len(figure_report)))
    write_backing(root_path, panels, metadata)
    with json_path.open('x') as handle:
        json.dump(metadata, handle, indent=2, allow_nan=False)
        handle.write('\n')
    for f in files.values():
        f.Close()
    print(f'Validated {len(panels)} unique panels, {len(figure_report)} PDF files; backing ROOT: {root_path}', flush=True)


if __name__ == '__main__':
    main()
