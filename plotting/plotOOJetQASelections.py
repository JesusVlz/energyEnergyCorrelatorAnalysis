#!/usr/bin/env python3
"""Draw native OO MC jet-pT selection QA with the plotEEChistograms/JDrawer style.

The stored selectionEta histogram is absent in this production; this script does
not infer eta selection spectra from final-selected jets or detector occupancy.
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

REPO = Path(__file__).resolve().parents[1]
CENTRALITIES = ((50, 80), (30, 50), (0, 30))
SELECTIONS = ((0, 'No Selection', '#252525', 20),
              (1, 'TrackMax', '#0072B2', 21),
              (2, 'JetID', '#D55E00', 33),
              (4, 'JetID+VetoMap', '#009E73', 22))
KEEP = []


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def card(file, key):
    v = file.Get('JCard/' + key)
    require(bool(v), 'Missing JCard/' + key)
    return [float(v.GetMatrixArray()[i]) for i in range(v.GetNrows())]


def retained(obj):
    ROOT.SetOwnership(obj, False)
    KEEP.append(obj)
    return obj


def projection(source, stage, low, high, name):
    axis = source.GetZaxis()
    first, last = axis.FindFixBin(low + 1.e-8), axis.FindFixBin(high - 1.e-8)
    require(abs(axis.GetBinLowEdge(first) - low) < 1.e-8 and
            abs(axis.GetBinUpEdge(last) - high) < 1.e-8,
            'Centrality boundaries must coincide with native QA bins')
    h = source.ProjectionX(name, stage + 1, stage + 1, first, last, 'e')
    h.SetDirectory(0)
    h.Rebin(5)
    h.Scale(1., 'width')
    # Independently sum original bins, including Sumw2, to check the projection.
    checks = 0
    for i in range(1, h.GetNbinsX() + 1):
        values, variances = [], []
        for x in range(5 * (i - 1) + 1, 5 * i + 1):
            for z in range(first, last + 1):
                b = source.GetBin(x, stage + 1, z)
                values.append(source.GetBinContent(b))
                variances.append(source.GetBinError(b)**2)
        width = h.GetBinWidth(i)
        require(math.isclose(h.GetBinContent(i), math.fsum(values) / width,
                             rel_tol=2.e-12, abs_tol=1.e-9), 'Projection content mismatch')
        require(math.isclose(h.GetBinError(i), math.sqrt(math.fsum(variances)) / width,
                             rel_tol=2.e-12, abs_tol=1.e-9), 'Projection error mismatch')
        checks += 2
    return retained(h), checks


def style(obj, color, marker):
    obj.SetLineColor(color)
    obj.SetMarkerColor(color)
    obj.SetMarkerStyle(marker)
    obj.SetMarkerSize(.9)
    obj.SetLineWidth(1)


def draw(histograms, ratios, low, high, output, numerical, pt_min, eta_max):
    name = f'OO_jetPt_selections_C{low}_{high}'
    drawer = retained(ROOT.JDrawer())
    drawer.SetDefaultAppearanceSplitCanvas()
    drawer.SetCanvasSize(700, 650)
    drawer.SetSplitRatio(.32)
    drawer.SetMargins(.19, .045, .06, .12)
    drawer.SetTitleOffsetY(1.85)
    drawer.SetNDivisionsX(505)
    drawer.SetGridX(False)
    drawer.SetGridY(False)
    drawer.CreateSplitCanvas()
    drawer.SetLogY(True)
    frame = retained(histograms[0].Clone(name + '_frame'))
    frame.SetDirectory(0)
    frame.Reset('ICES')
    frame.GetXaxis().SetRangeUser(0., 500.)
    shown = [(h.GetBinContent(i), h.GetBinError(i)) for h in histograms
             for i in range(1, h.GetNbinsX() + 1) if 0. <= h.GetBinCenter(i) <= 500.]
    positive = [y for y, _ in shown if y > 0.]
    frame.SetMinimum(min(positive) / 8.)
    frame.SetMaximum(max(y + e for y, e in shown) * 4.)
    drawer.DrawHistogramToUpperPad(frame, 'Jet p_{T} (GeV)',
                                  'dN^{jet}/dp_{T} (GeV^{-1})', '', 'AXIS')
    frame.GetXaxis().SetLabelSize(0)
    frame.GetXaxis().SetTitleSize(0)
    for h in histograms:
        h.DrawCopy('E1 SAME')
    legend = retained(ROOT.TLegend(.46, .43, .95, .88))
    legend.SetFillStyle(0)
    legend.SetBorderSize(0)
    legend.SetTextFont(62)
    legend.SetTextSize(.037)
    legend.SetMargin(.10)
    for line in ('Pythia+Hijing', f'OO, Cent: {low}#minus{high}%',
                 f'p_{{T}}^{{jet}} #geq {pt_min:g} GeV, |#eta^{{jet}}| < {eta_max:g}'):
        legend.AddEntry(ROOT.nullptr, line, '')
    for h, (_, label, _, _) in zip(histograms, SELECTIONS):
        legend.AddEntry(h, label, 'p')
    legend.Draw()
    drawer.GetUpperPad().RedrawAxis()
    lower = retained(frame.Clone(name + '_ratio_frame'))
    lower.SetDirectory(0)
    lower.Reset('ICES')
    lower.SetMinimum(0.)
    lower.SetMaximum(1.15)
    drawer.SetLogY(False)
    drawer.SetTitleSizeY(20)
    drawer.DrawHistogramToLowerPad(lower, 'Jet p_{T} (GeV)',
                                  '#frac{X}{No Selection}', '', 'AXIS')
    lower.GetYaxis().SetNdivisions(505)
    line = retained(ROOT.TLine(0., 1., 500., 1.))
    line.SetLineStyle(2)
    line.SetLineColor(ROOT.kGray + 2)
    line.Draw()
    for graph in ratios:
        graph.Draw('P SAME')
    drawer.GetLowerPad().RedrawAxis()
    canvas = drawer.GetUpperPad().GetCanvas()
    canvas.SetName(name)
    canvas.Modified()
    canvas.Update()
    for suffix in ('.pdf', '.png'):
        canvas.SaveAs(str(output / (name + suffix)))
    numerical.cd()
    canvas.Write('canvas')
    return canvas


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path,
                        default=REPO / 'figures/OO_MC_JetQA_selections_20261119')
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    receipt_path = REPO / 'figures/OO_pp_MC_fullReview_20261116/jetQA/OO_split_Reco/receipt.json'
    receipt = json.loads(receipt_path.read_text())
    input_path = Path(receipt['merged'])
    require(sha256(input_path) == receipt['merge_sha256'], 'Source checksum differs from full-statistics receipt')
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetEndErrorSize(2)
    ROOT.gInterpreter.Declare('#include "TH2.h"\n#include "' + str(REPO / 'plotting/JDrawer.h') + '"')
    source_file = ROOT.TFile.Open(str(input_path), 'READ')
    require(source_file and not source_file.IsZombie(), 'Cannot open source')
    require(card(source_file, 'DataType')[0] == 10., 'Expected OO MC')
    require(card(source_file, 'Run3JetID')[0] == 1., 'Jet ID must be enabled')
    require(card(source_file, 'MaxEventsPerFile')[0] == 0., 'Do not use a capped pilot')
    source = source_file.Get('run3JetQA/selectionPtWeighted')
    require(source and source.InheritsFrom('TH3D'), 'Missing native selection pT QA')
    require(source.GetNbinsY() >= 5 and source.GetNbinsX() % 5 == 0, 'Unsupported stage or pT binning')
    pt_min = card(source_file, 'MinJetPtCut')[0]
    eta_max = round(card(source_file, 'JetEtaCut')[0], 5)
    numerical = ROOT.TFile.Open(str(out / 'OO_jet_selections.root'), 'RECREATE')
    ROOT.TNamed('source_file', str(input_path)).Write()
    ROOT.TNamed('normalization', 'Weighted yields at common exposure; rebin pT by five (10 GeV bins), divide by bin width; no unit-area scaling').Write()
    ROOT.TNamed('ratio_uncertainties', 'Central values only, matching existing JetQA convention; no event-level covariance is stored').Write()
    ROOT.TNamed('eta_status', 'Missing per-selection eta spectra: selectedJetEtaWeighted requires TrackMax AND JetID AND veto').Write()
    rows, panels, canvases = [], [], []
    checks = 0
    for low, high in CENTRALITIES:
        target = numerical.mkdir(f'C{low}_{high}')
        histograms, ratios = [], []
        for stage, label, hex_color, marker in SELECTIONS:
            h, checked = projection(source, stage, low, high, f'C{low}_{high}_stage_{stage}')
            checks += checked
            style(h, ROOT.TColor.GetColor(hex_color), marker)
            target.cd()
            h.Write(f'stage_{stage}')
            ROOT.TNamed(f'label_stage_{stage}', label).Write()
            histograms.append(h)
        for h, (stage, label, hex_color, marker) in zip(histograms[1:], SELECTIONS[1:]):
            graph = retained(ROOT.TGraph())
            graph.SetName(f'ratio_stage_{stage}')
            style(graph, ROOT.TColor.GetColor(hex_color), marker)
            for i in range(1, h.GetNbinsX() + 1):
                den = histograms[0].GetBinContent(i)
                num = h.GetBinContent(i)
                value = num / den if den > 0. else None
                if 0. <= h.GetBinCenter(i) <= 500. and value is not None:
                    require(-1.e-12 <= value <= 1. + 1.e-12, 'Selection is not a subset of the baseline')
                    graph.SetPoint(graph.GetN(), h.GetBinCenter(i), value)
                    checks += 1
                rows.append({'centrality_low': low, 'centrality_high': high, 'stage': stage,
                             'selection': label, 'pt_low': h.GetBinLowEdge(i),
                             'pt_high': h.GetBinLowEdge(i + 1), 'density': num,
                             'density_error': h.GetBinError(i), 'baseline_density': den,
                             'ratio': value})
            target.cd()
            graph.Write()
            ratios.append(graph)
        canvases.append(draw(histograms, ratios, low, high, out, target, pt_min, eta_max))
        panels.append({'centrality_percent': [low, high], 'root_directory': f'C{low}_{high}',
                       'display_pt_GeV': [0, 500], 'ratio_points': [g.GetN() for g in ratios]})
    combined = retained(ROOT.TCanvas('OO_jetPt_selections', '', 2100, 650))
    combined.Divide(3, 1, 0., 0.)
    for i, canvas in enumerate(canvases, 1):
        combined.cd(i)
        canvas.DrawClonePad()
    combined.cd()
    for suffix in ('.pdf', '.png'):
        combined.SaveAs(str(out / ('OO_jetPt_selections' + suffix)))
    numerical.cd()
    combined.Write()
    numerical.Close()
    source_file.Close()
    with (out / 'jetPt_values.csv').open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    snapshot = out / 'source'
    snapshot.mkdir(exist_ok=True)
    for path in (Path(__file__), REPO / 'plotting/JDrawer.h', REPO / 'plotting/EECDrawer.cxx'):
        shutil.copy2(path, snapshot / path.name)
    shutil.copy2(receipt_path, out / 'input_qa_receipt.json')
    shutil.copy2(receipt['merge_receipt'], out / 'input_merge_receipt.json')
    report = {'created_utc': datetime.now(timezone.utc).isoformat(),
              'status': 'COMPLETE_PT_ONLY', 'input': str(input_path),
              'input_sha256': receipt['merge_sha256'], 'source_histogram': 'run3JetQA/selectionPtWeighted',
              'expected_shards': receipt['expected_shards'], 'root_version': ROOT.gROOT.GetVersion(),
              'numeric_checks': checks, 'panels': panels,
              'selections': [{'stage': s, 'label': l, 'color': c, 'marker': m} for s, l, c, m in SELECTIONS],
              'source_sha256': {p.name: sha256(p) for p in snapshot.iterdir()},
              'eta_missing': ['No Selection', 'TrackMax', 'JetID', 'JetID+VetoMap'],
              'eta_available': 'run3JetQA/selectedJetEtaWeighted: final TrackMax+JetID+VetoMap only'}
    (out / 'provenance.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({'output': str(out), 'status': report['status'], 'numeric_checks': checks}, indent=2))


if __name__ == '__main__':
    main()
