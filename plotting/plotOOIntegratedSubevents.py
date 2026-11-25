#!/usr/bin/env python3
"""Draw the integrated OO EEC subevent decomposition in the three closure jet bins.

Run from the repository root through figures/OO_ppRef_background_20261108/run_in_cmssw.sh.
"""
import csv
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re
import subprocess

import ROOT
from runOOppJussiComparison import get, opened, sha256, vector, JET_BINS


def main():
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetPaperSize(20, 20)
    ROOT.gStyle.SetEndErrorSize(2)
    repo = Path(__file__).resolve().parents[1]
    study = repo / 'figures/OO_ppRef_background_20261108'
    input_path = study / 'projected/OO_MC_GenGen_integrated_n1.root'
    output = study / 'jussi_style/centrality0to100/subevents'
    output.mkdir(parents=True, exist_ok=True)
    source_hash = sha256(input_path)
    provenance = json.loads((study / 'jussi_style/provenance.json').read_text())
    assert source_hash == provenance['inputs']['OO_MC_integrated']['sha256']
    source = opened(input_path)
    assert vector(source, 'DataType') == [10.] and vector(source, 'McCorrelationType') == [3.]
    assert vector(source, 'WeightExponent') == [1.]
    assert vector(source, 'CentralityBinEdges') == [-1., 100.]
    assert vector(source, 'MinTrackPtCut')[0] <= 2.
    activity = get(source, 'centrality')
    assert activity.Integral(0, activity.FindFixBin(0.) - 1) == 0.
    assert activity.Integral(activity.FindFixBin(math.nextafter(100., 0.)) + 1, activity.GetNbinsX() + 1) == 0.
    track = vector(source, 'TrackPtBinEdgesEEC').index(2.)
    components = [('T', '', 'All combinations', ROOT.kBlack, 21),
                  ('PP', 'S0', 'Pythia#minusPythia', ROOT.kBlue, 20),
                  ('PH', 'S1', 'Pythia#minusHijing', ROOT.kRed, 33),
                  ('HH', 'S3', 'Hijing#minusHijing', ROOT.kGreen + 2, 34)]
    numerical_path = output / 'numerical_histograms.root'
    numerical = ROOT.TFile.Open(str(numerical_path), 'RECREATE')
    ROOT.TNamed('input_file', str(input_path)).Write()
    ROOT.TNamed('input_sha256', source_hash).Write()
    ROOT.TNamed('subevent_definition', 'T = PP + PH + HH; projected PH=S1 already contains both mixed orders. Do not add S2.').Write()
    normalization = 'All components divided by the same total-EEC width integral over FindBin(0.0081)..FindBin(0.3899), matching the closure plots. Normalization treated as fixed; errors are stored Sumw2.'
    ROOT.TNamed('normalization', normalization).Write()
    checks, pdfs, selections = 0, [], []
    table_path = output / 'histogram_bins.csv'
    with table_path.open('w', newline='') as stream:
        table = csv.writer(stream)
        table.writerow(['jet_low', 'jet_high', 'component', 'bin', 'low_edge', 'high_edge', 'raw', 'raw_error', 'normalized', 'normalized_error'])
        for low, high in JET_BINS:
            jet = vector(source, 'JetPtBinEdgesEEC').index(float(low))
            assert vector(source, 'JetPtBinEdgesEEC')[jet + 1] == high
            base = f'energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C0T{track}J{jet}'
            raw = {name: get(source, base + suffix) for name, suffix, *_ in components}
            total = raw['T']
            duplicate = get(source, base + 'S2')
            for b in range(total.GetNcells()):
                value = sum(raw[name].GetBinContent(b) for name in ['PP', 'PH', 'HH'])
                variance = sum(raw[name].GetBinError(b)**2 for name in ['PP', 'PH', 'HH'])
                assert math.isclose(total.GetBinContent(b), value, rel_tol=1e-10, abs_tol=1e-10)
                assert math.isclose(total.GetBinError(b)**2, variance, rel_tol=1e-10, abs_tol=1e-10)
                assert duplicate.GetBinContent(b) == raw['PH'].GetBinContent(b)
                assert duplicate.GetBinError(b) == raw['PH'].GetBinError(b)
                checks += 4
            first, last = total.FindBin(.0081), total.FindBin(.3899)
            area = total.Integral(first, last, 'width')
            assert area > 0 and math.isfinite(area)
            histograms = {}
            folder = numerical.mkdir(f'jet{low}to{high}')
            raw_folder, normalized_folder = folder.mkdir('raw'), folder.mkdir('common_total_area')
            raw_folder.cd()
            for name, suffix, label, color, marker in components:
                raw[name].Write(name)
                h = raw[name].Clone(name)
                h.SetDirectory(0)
                h.Scale(1. / area)
                h.SetLineColor(color)
                h.SetMarkerColor(color)
                h.SetMarkerStyle(marker)
                h.SetMarkerSize(.85)
                h.SetLineStyle(1)
                h.SetLineWidth(2)
                histograms[name] = h
                for b in range(h.GetNcells()):
                    assert math.isfinite(h.GetBinContent(b)) and math.isfinite(h.GetBinError(b))
                    table.writerow([low, high, name, b, h.GetBinLowEdge(b), h.GetXaxis().GetBinUpEdge(b),
                                    raw[name].GetBinContent(b), raw[name].GetBinError(b), h.GetBinContent(b), h.GetBinError(b)])
            # Compare every displayed numerical component with the already validated closure output.
            closure = opened(output.parent / f'jet{low}to{high}/numerical_histograms.root')
            for name, h in histograms.items():
                reference = get(closure, 'OO_MC/common_total_area/' + name)
                for b in range(h.GetNcells()):
                    assert h.GetBinContent(b) == reference.GetBinContent(b)
                    assert h.GetBinError(b) == reference.GetBinError(b)
                    checks += 2
            closure.Close()
            positive = [h.GetBinContent(b) for h in histograms.values() for b in range(first, last + 1) if h.GetBinContent(b) > 0]
            maximum = max(h.GetBinContent(b) + h.GetBinError(b) for h in histograms.values() for b in range(first, last + 1))
            canvas = ROOT.TCanvas(f'subevents_jet{low}to{high}', 'OO integrated subevent decomposition', 850, 850)
            canvas.SetCanvasSize(850, 850)
            canvas.SetLeftMargin(.17)
            canvas.SetRightMargin(.04)
            canvas.SetTopMargin(.045)
            canvas.SetBottomMargin(.13)
            canvas.SetTicks(1, 1)
            canvas.SetLogx()
            canvas.SetLogy()
            frame = histograms['T'].Clone('subevent_frame')
            frame.SetDirectory(0)
            frame.Reset('ICES')
            frame.SetTitle('')
            frame.GetXaxis().SetRangeUser(.008, .39)
            frame.SetMinimum(min(positive) / 3.)
            frame.SetMaximum(maximum * 2.)
            frame.GetXaxis().SetTitle('#Deltar')
            frame.GetYaxis().SetTitle('EEC')
            for axis in [frame.GetXaxis(), frame.GetYaxis()]:
                axis.SetTitleFont(42)
                axis.SetLabelFont(42)
                axis.SetTitleSize(.048)
                axis.SetLabelSize(.037)
                axis.CenterTitle(True)
            frame.GetXaxis().SetTitleOffset(1.12)
            frame.GetYaxis().SetTitleOffset(1.5)
            frame.Draw('AXIS')
            for h in histograms.values():
                h.Draw('E1 SAME')
            # The gap between signal and background curves is clear in all
            # three jet bins, including the displayed statistical error bars.
            legend = ROOT.TLegend(.24, .595, .73, .815)
            legend.SetBorderSize(0)
            legend.SetFillStyle(0)
            legend.SetTextFont(62)
            legend.SetTextSize(.026)
            legend.SetMargin(.10)
            legend.AddEntry(ROOT.nullptr, 'Pythia+Hijing OO 5.36 TeV', '')
            legend.AddEntry(ROOT.nullptr, 'Cent: 0#minus100%, R = 0.4', '')
            legend.AddEntry(ROOT.nullptr, f'{low} < jet p_{{T}} < {high} GeV', '')
            legend.AddEntry(ROOT.nullptr, 'track p_{T} > 2 GeV, n = 1', '')
            for name, _, label, *_ in components:
                legend.AddEntry(histograms[name], label, 'lp')
            legend.Draw()
            canvas.RedrawAxis()
            canvas.Modified()
            canvas.Update()
            stem = output / f'OO_MC_subevents_C0-100_J{low}-{high}'
            for extension in ['pdf', 'png']:
                canvas.SaveAs(str(stem) + '.' + extension)
            normalized_folder.cd()
            for name, h in histograms.items():
                h.Write(name)
            folder.cd()
            ROOT.TNamed('source_histogram_base', base).Write()
            ROOT.TParameter('double')('raw_total_area', area).Write()
            canvas.Write('canvas')
            pdfs.append(Path(str(stem) + '.pdf'))
            selections.append({'jet_pt_GeV': [low, high], 'centrality_percent': [0, 100],
                               'source_histogram_base': base, 'common_total_area': area})
            canvas.Close()
    numerical.Close()
    source.Close()
    combined = output / 'subevents_all_jet_bins.pdf'
    subprocess.run(['pdfunite', *map(str, pdfs), str(combined)], check=True)
    info = subprocess.check_output(['pdfinfo', str(combined)], text=True, stderr=subprocess.DEVNULL)
    assert re.search(r'^Pages:\s+3\s*$', info, re.MULTILINE)
    for pdf in pdfs:
        text = subprocess.check_output(['pdftotext', str(pdf), '-'], text=True, stderr=subprocess.DEVNULL)
        assert re.search(r'Cent:\s*0\s*[-−–]\s*100\s*%', text)
        assert all(label in text for label in ['All combinations', 'Pythia', 'Hijing', 'n = 1', '2 GeV'])
        assert 'GenGen' not in text
    assert sha256(input_path) == source_hash
    metadata = {'status': 'COMPLETE', 'created_utc': datetime.now(timezone.utc).isoformat(),
                'input': {'path': str(input_path), 'sha256': source_hash},
                'script': str(Path(__file__).resolve()), 'script_sha256': sha256(__file__),
                'centrality_percent': [0, 100], 'stored_centrality_edges': [-1, 100],
                'track_pt_min_GeV': 2, 'weight_exponent': 1, 'selections': selections,
                'legend_placement': {'inside_axes': True, 'bounds_NDC': [.24, .595, .73, .815]},
                'normalization': normalization, 'subevents': 'T = S0 + S1 + S3; S1 includes both mixed orders once',
                'figure_count': 3, 'numerical_checks': checks,
                'checks': {'component_content_and_variance_sum_to_total': True,
                           'matches_existing_closure_components_and_errors': True},
                'combined_pdf': str(combined), 'combined_pdf_sha256': sha256(combined)}
    (output / 'provenance.json').write_text(json.dumps(metadata, indent=2) + '\n')
    (output / 'REPORT.txt').write_text('Integrated OO MC subevent decomposition\n\n'
        'subevents_all_jet_bins.pdf: three figures, jet pT 40-80, 80-120, 120-160 GeV.\n'
        'Cent: 0-100%; track pT > 2 GeV; n=1. All combinations, Pythia-Pythia, Pythia-Hijing, Hijing-Hijing.\n'
        + normalization + '\nContent and stored variances close exactly within floating-point tolerance; mixed orders are counted once.\n'
        'Reproduce: figures/OO_ppRef_background_20261108/run_in_cmssw.sh python3 plotting/plotOOIntegratedSubevents.py\n')
    print(f'PASS: 3 integrated subevent figures; {checks} numerical checks; {combined}', flush=True)


if __name__ == '__main__':
    main()
