#!/usr/bin/env python3
"""OO data raw-EEC comparisons in the plotEEChistograms/JDrawer style.

Left: jets above 120 GeV, varying charged-track pT thresholds.
Right: tracks above 2 GeV, all explicit jet-pT bins in the input card.
Raw means same-jet, total EEC with no background subtraction. Each displayed
curve has unit full regular-bin width integral, as in EECDrawer. The projected
histograms are already bin-width densities. Saved ROOT and CSV files include
both the original densities and the normalized shapes with stored errors.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import shutil

import ROOT

REPOSITORY = Path(__file__).resolve().parents[1]
COLORS = [ROOT.kBlack, ROOT.kAzure + 2, ROOT.kRed + 1, ROOT.kGreen + 2,
          ROOT.kMagenta + 1, ROOT.kOrange + 7, ROOT.kCyan + 2]
MARKERS = [20, 21, 22, 23, 33, 34, 29]
NORMALIZATION = ('Each curve divided by its full regular-bin width integral, '
                 'after summing the selected jet bins. The input is already a '
                 'density; no second division by bin width is applied. '
                 'Underflow/overflow excluded from the integral. Stored Sumw2 '
                 'errors scaled by the same fixed factor; normalization and '
                 'between-curve covariances are not included.')


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def opened(path, mode='READ'):
    result = ROOT.TFile.Open(str(path), mode)
    require(result and not result.IsZombie() and not result.TestBit(ROOT.TFile.kRecovered),
            f'Cannot open intact ROOT file: {path}')
    return result


def vector(source, key):
    value = source.Get('JCard/' + key)
    require(value and value.InheritsFrom('TVectorT<float>'), 'Missing card: ' + key)
    return [float(value.GetMatrixArray()[i]) for i in range(value.GetNrows())]


def index_of(edges, value):
    matches = [i for i, edge in enumerate(edges) if math.isclose(edge, value, abs_tol=1.e-6)]
    require(len(matches) == 1, f'Required edge {value} not found uniquely in {edges}')
    return matches[0]


def clone(histogram, name):
    result = histogram.Clone(name)
    result.SetDirectory(0)
    result.GetXaxis().SetRange(0, 0)
    return result


def channel(source, name, track_index, jet_indices, label):
    paths = [('energyEnergyCorrelator/SignalConePair/'
              f'energyEnergyCorrelatorSignalConePair_C0T{track_index}J{jet}')
             for jet in jet_indices]
    inputs = [source.Get(path) for path in paths]
    require(all(h and h.InheritsFrom('TH1D') for h in inputs), f'Missing EEC: {paths}')
    first = inputs[0]
    for h in inputs:
        require(h.GetNbinsX() == first.GetNbinsX() and all(
            h.GetBinLowEdge(b) == first.GetBinLowEdge(b)
            for b in range(1, first.GetNbinsX() + 2)), f'Binning mismatch: {name}')
        require(all(math.isfinite(h.GetBinContent(b)) and math.isfinite(h.GetBinError(b))
                    and h.GetBinContent(b) >= 0 for b in range(h.GetNcells())),
                f'Invalid raw EEC values: {name}')
    raw = clone(first, name + '_raw')
    for h in inputs[1:]:
        raw.Add(h)
    area = raw.Integral(1, raw.GetNbinsX(), 'width')
    require(math.isfinite(area) and area > 0, f'Empty curve: {name}')
    normalized = clone(raw, name + '_normalized')
    normalized.Scale(1. / area)
    require(math.isclose(normalized.Integral(1, raw.GetNbinsX(), 'width'), 1.,
                         rel_tol=1.e-12), f'Normalization failed: {name}')
    return dict(name=name, label=label, track_index=track_index, jet_indices=jet_indices,
                source_histograms=paths, raw_width_integral=area,
                raw=raw, normalized=normalized)


def style_drawer():
    drawer = ROOT.JDrawer()
    drawer.SetMargins(.19, .04, .055, .145)
    drawer.SetTitleSizeX(.052)
    drawer.SetTitleSizeY(.052)
    drawer.SetLabelSizeX(.040)
    drawer.SetLabelSizeY(.040)
    drawer.SetTitleOffsetX(1.10)
    drawer.SetTitleOffsetY(1.60)
    drawer.SetFont(42)
    drawer.SetNDivisionsX(505)
    drawer.SetNDivisionsY(505)
    return drawer


def draw_panel(pad, curves, panel, unique, drawer):
    pad.cd()
    pad.SetMargin(.19, .04, .145, .055)
    pad.SetTicks(1, 1)
    pad.SetLogx(True)
    pad.SetLogy(True)
    # An explicit frame preserves the requested positive lower x bound even
    # though the first stored angular bin starts at zero.
    frame = ROOT.TH1D(unique + '_frame', '', 100, 1.e-3, .8)
    frame.SetDirectory(0)
    frame.SetMinimum(5.e-5)
    frame.SetMaximum(100. if panel == 'trackPt' else 250.)
    drawer.DrawHistogramToCurrentCanvas(frame, '#Deltar', 'EEC', '', 'AXIS')
    retained = [frame]
    for i, curve in enumerate(curves):
        values = curve['normalized']
        h = ROOT.TGraphErrors()
        h.SetName(unique + '_' + curve['name'])
        # TH1's log-axis painter can relocate a zero-edge bin into the frame.
        # Use the actual bin centers and show only centers inside the range.
        for b in range(1, values.GetNbinsX() + 1):
            x, y = values.GetBinCenter(b), values.GetBinContent(b)
            if not (1.e-3 <= x <= .8) or y <= 0.:
                continue
            point = h.GetN()
            h.SetPoint(point, x, y)
            h.SetPointError(point, values.GetBinWidth(b) / 2., values.GetBinError(b))
        h.SetLineColor(COLORS[i])
        h.SetMarkerColor(COLORS[i])
        h.SetMarkerStyle(MARKERS[i])
        h.SetMarkerSize(.92 if MARKERS[i] not in (29, 33) else 1.13)
        h.SetLineWidth(1)
        h.Draw('P SAME')
        retained.append(h)
    legend = ROOT.TLegend(.255, .215, .70, .63 if panel == 'jetPt' else .57)
    legend.SetFillStyle(0)
    legend.SetBorderSize(0)
    legend.SetTextFont(62)
    legend.SetTextSize(.036 if panel == 'jetPt' else .039)
    legend.SetMargin(.12)
    legend.AddEntry(ROOT.nullptr, 'OO data', '')
    legend.AddEntry(ROOT.nullptr, 'Cent: 0#minus30%', '')
    selection = ('p_{T}^{jet} > 120 GeV' if panel == 'trackPt' else 'p_{T}^{ch} > 2 GeV')
    legend.AddEntry(ROOT.nullptr, selection, '')
    for curve, h in zip(curves, retained[1:]):
        legend.AddEntry(h, curve['label'], 'p')
    legend.Draw()
    retained.append(legend)
    pad.RedrawAxis()
    pad.Modified()
    pad.Update()
    return retained


def save_canvas(canvas, output, basename):
    canvas.Modified()
    canvas.Update()
    for suffix in ('pdf', 'png'):
        canvas.SaveAs(str(output / (basename + '.' + suffix)))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--input', type=Path,
                        default=REPOSITORY / 'projected/merged_eecOO2025_processed_121026.root')
    parser.add_argument('--output', type=Path,
                        default=REPOSITORY / 'figures/OO_rawEEC_comparisons_20261119')
    args = parser.parse_args()
    args.input, args.output = args.input.resolve(), args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetOptTitle(0)
    ROOT.gStyle.SetEndErrorSize(2)
    ROOT.gStyle.SetErrorX(.5)
    ROOT.gInterpreter.Declare('#include "' + str(REPOSITORY / 'plotting/JDrawer.h') + '"')
    source = opened(args.input)
    metadata = dict(input=str(args.input),
                    input_sha256=hashlib.sha256(args.input.read_bytes()).hexdigest(),
                    created_utc=datetime.now(timezone.utc).isoformat(), root_version=ROOT.gROOT.GetVersion(),
                    card={k: vector(source, k) for k in ('DataType', 'WeightExponent', 'JetPtBinEdgesEEC',
                          'TrackPtBinEdgesEEC', 'CentralityBinEdges', 'MinJetPtCut', 'MaxJetPtCut',
                          'JetEtaCut', 'TrackEtaCut', 'JetRadius', 'JetAxis')},
                    normalization=NORMALIZATION, raw_definition='Total same-jet SignalConePair, no subtraction',
                    display_delta_r=[.001, .8], display_y_min=5.e-5,
                    selection='OO data, C0: 0-30%, energy weight n=1')
    card = metadata['card']
    require(card['DataType'] == [9.] and card['WeightExponent'] == [1.], 'Expected n=1 OO data')
    require(card['CentralityBinEdges'][:2] == [0., 30.], 'Expected C0 = 0-30%')
    require(math.isclose(card['JetRadius'][0], .4, abs_tol=1.e-6), 'Expected R=0.4')
    jet_edges, track_edges = card['JetPtBinEdgesEEC'], card['TrackPtBinEdgesEEC']
    require(card['MinJetPtCut'][0] <= jet_edges[0] and card['MaxJetPtCut'][0] >= jet_edges[-1],
            'Analysis jet cuts truncate the requested explicit jet bins')
    first_jet = index_of(jet_edges, 120.)
    left_jets = list(range(first_jet, len(jet_edges) - 1))
    left = [channel(source, f'trackPt_T{index_of(track_edges, threshold)}',
                    index_of(track_edges, threshold), left_jets,
                    f'p_{{T}}^{{ch}} > {threshold:.1f} GeV')
            for threshold in (1., 1.5, 2., 2.5, 3.)]
    track_two = index_of(track_edges, 2.)
    right = [channel(source, f'jetPt_J{j}', track_two, [j],
                     f'{low:g} < p_{{T}}^{{jet}} < {high:g} GeV')
             for j, (low, high) in enumerate(zip(jet_edges[:-1], jet_edges[1:]))]
    panels = [('trackPt', left), ('jetPt', right)]
    metadata['left_jet_pt_GeV'] = [jet_edges[first_jet], jet_edges[-1]]
    metadata['left_track_thresholds_GeV'] = [1., 1.5, 2., 2.5, 3.]
    metadata['right_track_threshold_GeV'] = 2.
    metadata['channels'] = [{k: v for k, v in c.items() if k not in ('raw', 'normalized')}
                            for _, curves in panels for c in curves]
    destination = opened(args.output / 'OO_rawEEC_comparisons.root', 'RECREATE')
    writer_file = (args.output / 'OO_rawEEC_comparisons.csv').open('w', newline='')
    writer = csv.writer(writer_file)
    writer.writerow(['panel', 'curve', 'bin', 'delta_r_low', 'delta_r_high',
                     'raw_density', 'raw_error', 'normalized_density', 'normalized_error'])
    for panel, curves in panels:
        directory = destination.mkdir(panel)
        for c in curves:
            channel_dir = directory.mkdir(c['name'])
            channel_dir.cd()
            c['raw'].Write('raw')
            c['normalized'].Write('normalized')
            for b in range(c['raw'].GetNcells()):
                writer.writerow([panel, c['name'], b, c['raw'].GetBinLowEdge(b),
                                 c['raw'].GetXaxis().GetBinUpEdge(b), c['raw'].GetBinContent(b),
                                 c['raw'].GetBinError(b), c['normalized'].GetBinContent(b),
                                 c['normalized'].GetBinError(b)])
    writer_file.close()
    drawer = style_drawer()
    retained = []
    for panel, curves in panels:
        canvas = ROOT.TCanvas('OO_rawEEC_' + panel, '', 850, 800)
        retained += draw_panel(canvas, curves, panel, panel, drawer)
        save_canvas(canvas, args.output, 'OO_rawEEC_C0_30_' + panel)
        destination.cd()
        canvas.Write()
        retained.append(canvas)
    combined = ROOT.TCanvas('OO_rawEEC_trackPt_and_jetPt', '', 1700, 800)
    for i, (panel, curves) in enumerate(panels):
        combined.cd()
        pad = ROOT.TPad('panel_' + panel, '', i / 2., 0., (i + 1) / 2., 1.)
        pad.Draw()
        retained.append(pad)
        retained += draw_panel(pad, curves, panel, 'pair_' + panel, drawer)
    save_canvas(combined, args.output, 'OO_rawEEC_C0_30_trackPt_and_jetPt')
    destination.cd()
    combined.Write()
    ROOT.TObjString(json.dumps(metadata, sort_keys=True)).Write('metadata_json')
    destination.Close()
    saved = opened(args.output / 'OO_rawEEC_comparisons.root')
    checks = 0
    for panel, curves in panels:
        for c in curves:
            for category in ('raw', 'normalized'):
                h = saved.Get(f'{panel}/{c["name"]}/{category}')
                require(h, f'Missing saved histogram: {c["name"]}/{category}')
                for b in range(h.GetNcells()):
                    require(h.GetBinContent(b) == c[category].GetBinContent(b)
                            and h.GetBinError(b) == c[category].GetBinError(b),
                            f'Saved values changed: {c["name"]} bin {b}')
                    checks += 2
    saved.Close()
    source.Close()
    metadata['validation'] = dict(unit_area_curves=len(left) + len(right), saved_content_error_checks=checks)
    (args.output / 'metadata.json').write_text(json.dumps(metadata, indent=2) + '\n')
    snapshot = args.output / 'source_snapshot'
    snapshot.mkdir(exist_ok=True)
    shutil.copy2(__file__, snapshot / Path(__file__).name)
    shutil.copy2(REPOSITORY / 'plotting/JDrawer.h', snapshot / 'JDrawer.h')
    (args.output / 'README.md').write_text(
        '# OO raw-EEC comparisons, 0–30%\n\n'
        'Input: `' + str(args.input) + '` (n=1).\n\n'
        'The two-panel PDF/PNG is `OO_rawEEC_C0_30_trackPt_and_jetPt`. '
        'Individual panels are also saved. The left panel sums explicit jet bins '
        '120–160, 160–200, 200–300, 300–500 and 500–5020 GeV before normalizing, '
        'for track thresholds 1, 1.5, 2, 2.5 and 3 GeV. The right panel uses '
        'track pT > 2 GeV and all seven explicit jet bins. The inclusive no-J '
        'histogram is not used because its card jet minimum is 10 GeV.\n\n'
        'Raw means unsubtracted total same-jet EEC. ' + NORMALIZATION + '\n\n'
        'Both original and normalized densities are in the ROOT file and CSV, '
        'including flow bins. ROOT contains editable canvases. Log-x display '
        'is 0.001–0.8; all 32 regular bins, including the first zero-edge bin, '
        'contribute to the unit-area normalization. The first bin center is '
        'below the displayed lower bound. Jet R=0.4, |eta jet|<1.6; all original '
        'cuts and corrections are retained. No collision energy is shown.\n\n'
        'Reproduce from the repository root in CMSSW/PyROOT:\n\n'
        '```bash\npython3 plotting/plotOORawEECComparisons.py --input ' + str(args.input)
        + ' --output ' + str(args.output) + '\n```\n')
    print(json.dumps(dict(output=str(args.output), channels=len(left) + len(right),
                          validation=metadata['validation']), indent=2))


if __name__ == '__main__':
    main()
