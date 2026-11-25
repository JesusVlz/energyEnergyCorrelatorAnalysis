#!/usr/bin/env python3
"""Standard EEC decomposition and Jussi-style closure for the complete Nov-20 OO MC.

Run inside the repository's CMSSW environment. Source ROOT files are read only.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import ROOT

REPO = Path(__file__).resolve().parents[1]
CENTRALITIES = [(0, 30), (30, 50), (50, 90), (90, 100), (0, 100)]
JETS = [(40, 80), (80, 120), (120, 160), (160, 200), (200, 300), (300, 500), (500, 5020), (40, 5020)]
PAIRS = ['SignalConePair', 'SignalReflectedConePair', 'ReflectedConePair',
         'SignalMixedConePair', 'MixedConePair', 'SignalSecondMixedConePair',
         'MixedMixedConePair', 'SecondMixedConePair', 'SignalPerpendicularConePair',
         'PerpendicularConePair', 'SignalSecondPerpendicularConePair',
         'PerpendicularPerpendicularConePair', 'SecondPerpendicularConePair']
CHECKS = {}


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def close(a, b, context, tolerance=2e-9):
    CHECKS[context] = CHECKS.get(context, 0) + 1
    require(math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=tolerance, abs_tol=1e-9),
            f'{context}: {a} != {b}')


def opened(path, mode='READ'):
    f = ROOT.TFile.Open(str(path), mode)
    require(f and not f.IsZombie() and not f.TestBit(ROOT.TFile.kRecovered), f'Invalid ROOT file: {path}')
    return f


def get(f, name):
    obj = f.Get(name)
    require(bool(obj), f'Missing {f.GetName()}:{name}')
    return obj


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(8 * 1024**2), b''):
            h.update(b)
    return h.hexdigest()


def histpath(pair, c, j, suffix=''):
    return f'energyEnergyCorrelator/{pair}/energyEnergyCorrelator{pair}_C{c}T3' + (f'J{j}' if j < 10 else '') + suffix


def check_inputs(source):
    close(get(source, 'nEvents').GetBinContent(1), 99668000, 'processed exposure')
    for name, expected in [('CentralityBinEdges', [-1, 0, 30, 50, 90, 100]),
                           ('JetPtBinEdgesEEC', [5, 10, 20, 40, 80, 120, 160, 200, 300, 500, 5020])]:
        v = get(source, 'JCard/' + name)
        require([float(v.GetMatrixArray()[i]) for i in range(v.GetNrows())] == expected, 'Unexpected ' + name)
    for c in range(5):
        for j in range(11):
            hs = [get(source, histpath('SignalConePair', c, j, s)) for s in ['', 'S0', 'S1', 'S2', 'S3']]
            for b in range(hs[0].GetNcells()):
                close(hs[0].GetBinContent(b), sum(hs[i].GetBinContent(b) for i in [1, 2, 4]), 'truth components')
                close(hs[0].GetBinError(b)**2, sum(hs[i].GetBinError(b)**2 for i in [1, 2, 4]), 'truth squared errors')
                close(hs[2].GetBinContent(b), hs[3].GetBinContent(b), 'S1 S2 duplicate')
                if c == 0 or j < 3:
                    close(hs[0].GetBinContent(b), 0., 'empty special centrality and subthreshold jet bins')
    # The native pT-integrated histograms must agree with sums of populated bins.
    for pair in PAIRS:
        for c in range(1, 5):
            for suffix in ['', 'S0', 'S1', 'S2', 'S3']:
                integrated = get(source, histpath(pair, c, 10, suffix))
                parts = [get(source, histpath(pair, c, j, suffix)) for j in range(3, 10)]
                for b in range(integrated.GetNcells()):
                    close(integrated.GetBinContent(b), sum(h.GetBinContent(b) for h in parts), 'integrated jet contents', 1e-7)
                    close(integrated.GetBinError(b)**2, sum(h.GetBinError(b)**2 for h in parts), 'integrated jet squared errors', 1e-7)


def make_integrated(source, path):
    target = opened(path, 'RECREATE')
    card = target.mkdir('JCard')
    for key in get(source, 'JCard').GetListOfKeys():
        card.cd()
        if key.GetName() == 'CentralityBinEdges':
            v = ROOT.TVectorT('float')(1, 2)
            v[1], v[2] = 0., 100.
            v.Write(key.GetName())
        else:
            key.ReadObj().Write(key.GetName())
    target.cd()
    get(source, 'nEvents').Write('nEvents')
    ROOT.TNamed('DerivedSelection', 'Raw sum of C1+C2+C3+C4 (0-100%); no normalization or background stabilization; track threshold 2 GeV only.').Write()
    base = target.mkdir('energyEnergyCorrelator')
    for pair in PAIRS:
        directory = base.mkdir(pair)
        for j in range(11):
            for suffix in ['', 'S0', 'S1', 'S2', 'S3']:
                parts = [get(source, histpath(pair, c, j, suffix)) for c in range(1, 5)]
                name = histpath(pair, 0, j, suffix).split('/')[-1]
                h = parts[0].Clone(name)
                h.SetDirectory(0)
                for part in parts[1:]:
                    h.Add(part)
                for b in range(h.GetNcells()):
                    close(h.GetBinContent(b), sum(p.GetBinContent(b) for p in parts), 'centrality sum contents')
                    close(h.GetBinError(b)**2, sum(p.GetBinError(b)**2 for p in parts), 'centrality sum squared errors')
                directory.cd()
                h.Write()
    target.Close()


def replace(source, old, new):
    require(source.count(old) == 1, f'Expected exactly one source configuration match: {old}')
    return source.replace(old, new)


def shared_component_macro(source):
    """Configure the task copy for the explicitly requested covariance model."""
    start = source.index('// First-order covariance propagation.')
    end = source.index('GraphResult ratioGraph', start)
    source = source[:start] + r"""// Shared-component approximation selected by the user, not measured covariance.
// Cov(A,B) = min(sigma_A^2,sigma_B^2); rho is evaluated per bin.
double approximateCovariance(double sa,double sb) {
  return std::min(sa*sa,sb*sb);
}
double approximateCorrelation(double sa,double sb) {
  return sa>0. && sb>0. ? std::min(sa,sb)/std::max(sa,sb) : 0.;
}
double ratioUncertainty(double a,double b,double sa,double sb,double mode) {
  require(b>0. && sa>=0. && sb>=0. && mode==-1.,"Expected shared-component ratio mode");
  const double r=a/b;
  // Equivalent to Va+r^2*Vb-2*r*min(Va,Vb), evaluated without cancellation.
  const double variance=sa>=sb ? (sa-sb)*(sa+sb)+(r-1.)*(r-1.)*sb*sb
                               : r*r*(sb-sa)*(sb+sa)+(r-1.)*(r-1.)*sa*sa;
  require(std::isfinite(variance) && variance>=0.,"Invalid approximate ratio variance");
  return std::sqrt(variance)/b;
}
""" + source[end:]
    changes = [
        ('lower->GetYaxis()->SetRangeUser(ratioLow-padding,ratioHigh+(ratioLegend?0.32*(ratioHigh-ratioLow):padding));',
         'lower->GetYaxis()->SetRangeUser(0.8,1.1);'),
        ('OO_MC_CLOSURE_PASS figures=', 'OO_MC_CLOSURE_PASS ratio_range=0.8,1.1 legend=clean figures='),
        ('TParameter<double>(ratio.name+"_rho",ratio.rho).Write();',
         'TNamed((ratio.name+"_uncertainty_model").Data(),"Cov(A,B) approx min(Var(A),Var(B)); bin-dependent rho").Write();'),
        ("<<a<<','<<sa<<','<<d<<','<<sd<<','<<ratio.rho<<',';",
         "<<a<<','<<sa<<','<<d<<','<<sd<<','<<approximateCorrelation(sa,sd)<<','<<approximateCovariance(sa,sd)<<',';"),
        ('Form("Ratio errors: #rho = %.2g (assumed)",output.ratioRho)',
         '"Ratio errors: approx. correlation"'),
        ('double jetLow=40.,double jetHigh=80.,double sameSampleRho=1.,',
         'double jetLow=40.,double jetHigh=80.,double sameSampleRho=-1.,'),
        ('sameSampleRho>=0. && sameSampleRho<=1.,"Invalid jet/centrality bounds or correlation"',
         'sameSampleRho==-1.,"Invalid jet/centrality bounds or shared-component mode"'),
        ('denominator,denominator_error,rho,value,error,status',
         'denominator,denominator_error,rho,covariance,value,error,status'),
        ('TParameter<double>("same_sample_ratio_rho",sameSampleRho).Write();',
         'TNamed("ratio_covariance_model","Shared-component approximation: Cov(A,B)=min(Var(A),Var(B))").Write();'),
    ]
    for old,new in changes:
        source = replace(source,old,new)
    start = source.index('  const TString uncertaintyCaption=rho==0.?')
    end = source.index('  draw(out,',start)
    source = source[:start] + '  const TString uncertaintyCaption="One common total-area normalization; approximate Cov(A,B)=min(Var(A),Var(B)); bin-dependent correlation";\n' + source[end:]
    start = source.index('    const TString errors=Form(')
    end = source.index('\n',start)
    source = source[:start] + '    const TString errors="Shared-component approximation: Var(A/B)=[Var(A)+r^2 Var(B)-2r min(Var(A),Var(B))]/B^2, r=A/B. Per-bin rho=min(sigma_A,sigma_B)/max(sigma_A,sigma_B), zero when either error vanishes. Approximation, not measured event covariance. Component marginal errors retain independent-term propagation; common normalization is fixed. Signed numerators retained; denominator<=0 bins omitted.";' + source[end:]
    source = replace(source, '  legend.AddEntry((TObject*)nullptr,"Ratio errors: approx. correlation","");', '')
    return source


def snapshots(output):
    dest = output / 'source_snapshot'
    dest.mkdir(parents=True, exist_ok=True)
    names = ['plotEEChistograms.C', 'plotOOppJussiComparison.C', 'EECDrawer.cxx', 'EECDrawer.h',
             'EECHistogramManager.cxx', 'EECHistogramManager.h', 'EECCard.cxx', 'EECCard.h', 'JDrawer.h']
    for name in names:
        shutil.copy2(REPO / 'plotting' / name, dest / ('original_' + name))
    shutil.copy2(__file__, dest / Path(__file__).name)
    source = (REPO / 'plotting/plotOOppJussiComparison.C').read_text()
    source = replace(source,
        '    kPairNames[pair],kPairNames[pair],sample.cent,sample.track,sample.jet);',
        '    kPairNames[pair],kPairNames[pair],sample.cent,sample.track,sample.jet);\n'
        '  if(sample.jet==sample.card->GetNJetPtBinsEEC()) path.ReplaceAll(Form("J%d",sample.jet),"");')
    source = replace(source,
        's.jet=s.card->FindBinIndexJetPtEEC(jetLow,jetHigh); s.track=s.card->GetBinIndexTrackPtEEC(2.);',
        's.jet=s.card->FindBinIndexJetPtEEC(jetLow,jetHigh);\n'
        '  if(s.jet<0 && jetLow==40. && jetHigh==5020.) s.jet=s.card->GetNJetPtBinsEEC();\n'
        '  s.track=s.card->GetBinIndexTrackPtEEC(2.);')
    source = replace(source, 's.jet<s.card->GetNJetPtBinsEEC() && s.track>=0',
                     's.jet<=s.card->GetNJetPtBinsEEC() && s.track>=0')
    source = replace(source, 'Form("%s; Cent: %.0f#minus%.0f%%",mc.mode.Data(),mc.centLow,mc.centHigh)',
                     'Form("Cent: %.0f#minus%.0f%%",mc.centLow,mc.centHigh)')
    (dest / 'plotOOppJussiComparison.C').write_text(shared_component_macro(source))
    for integrated in [False, True]:
        source = (REPO / 'plotting/plotEEChistograms.C').read_text()
        for old, new in [
            ('int firstDrawnCentralityBin = 2;', f'int firstDrawnCentralityBin = {0 if integrated else 1};'),
            ('int lastDrawnCentralityBin = 2;', f'int lastDrawnCentralityBin = {0 if integrated else 4};'),
            ('int firstDrawnJetPtBinEEC = 0;', 'int firstDrawnJetPtBinEEC = 3;'),
            ('int lastDrawnJetPtBinEEC = 3;', 'int lastDrawnJetPtBinEEC = nJetPtBinsEEC - 1;'),
            ('const bool drawEnergyEnergyCorrelatorsForConstantTrackPt = true;', 'const bool drawEnergyEnergyCorrelatorsForConstantTrackPt = false;'),
            ('bool drawEnergyEnergyCorrelatorsSubevent = false;', 'bool drawEnergyEnergyCorrelatorsSubevent = true;'),
            ('TString legendComment = "";', 'TString legendComment = Form("n = %d",card->GetWeightExponent());')]:
            source = replace(source, old, new)
        source = replace(source, '  resultDrawer->DrawHistograms();',
            '  resultDrawer->DrawHistograms();\n'
            f'  TFile canvasOutput("figures/canvases_{"inclusive" if integrated else "split"}.root","RECREATE");\n'
            '  TIter nextCanvas(gROOT->GetListOfCanvases());\n'
            '  while(auto* canvas=dynamic_cast<TCanvas*>(nextCanvas())) canvas->Write();\n'
            '  canvasOutput.Close();')
        folder = dest / ('inclusive' if integrated else 'split')
        folder.mkdir(exist_ok=True)
        (folder / 'plotEEChistograms.C').write_text(source)


def run(command, cwd, log, env):
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open('w') as f:
        p = subprocess.run(command, cwd=cwd, env=env, stdout=f, stderr=subprocess.STDOUT)
    require(p.returncode == 0, f'Plot command failed; inspect {log}')
    require('Error in <' not in log.read_text() and 'segmentation violation' not in log.read_text().lower(), f'ROOT error; inspect {log}')
    return str(log)


def validate_closure(directory, source):
    result = opened(directory / 'numerical_histograms.root')
    paths = get(result, 'OO_MC/source_histogram_paths')
    expected = {}
    for key in paths.GetListOfKeys():
        h = get(source, key.ReadObj().GetTitle())
        expected[key.GetName()] = [(h.GetBinContent(b), h.GetBinError(b)**2) for b in range(h.GetNcells())]
    for method in ['mix', 'perp']:
        terms = [expected[method + '_' + t] for t in ['JC1', 'JC2', 'C1C1', 'C2C2', 'C1C2']]
        coeff = [.5, .5, .5, .5, -1.]
        expected['B' + method] = [(sum(c * t[b][0] for c, t in zip(coeff, terms)),
                                  sum(c*c * t[b][1] for c, t in zip(coeff, terms))) for b in range(len(expected['T']))]
        expected['S' + method] = [(t[0] - b[0], t[1] + b[1]) for t, b in zip(expected['T'], expected['B' + method])]
    expected['Btrue'] = [(p[0] + h[0], p[1] + h[1]) for p, h in zip(expected['PH'], expected['HH'])]
    raw_total = get(result, 'OO_MC/raw/T')
    first, last = raw_total.FindBin(.0081), raw_total.FindBin(.3899)
    def area(name):
        return sum(expected[name][b][0] * raw_total.GetBinWidth(b) for b in range(first, last + 1))
    for level in ['raw', 'common_total_area', 'unit_signal_area']:
        folder = get(result, 'OO_MC/' + level)
        for key in folder.GetListOfKeys():
            h, name = key.ReadObj(), key.GetName()
            scale = 1. if level == 'raw' else area('T' if level == 'common_total_area' else name)
            for b, (value, var) in enumerate(expected[name]):
                close(h.GetBinContent(b), value / scale, 'closure contents')
                close(h.GetBinError(b), math.sqrt(var) / scale, 'closure errors')
    points = {}
    with (directory / 'ratio_bins.csv').open() as stream:
        for row in csv.DictReader(stream):
            a, sa, b, sb = [float(row[k]) for k in ['numerator', 'numerator_error', 'denominator', 'denominator_error']]
            covariance = min(sa*sa, sb*sb)
            rho = min(sa,sb)/max(sa,sb) if sa > 0 and sb > 0 else 0.
            close(float(row['rho']), rho, 'approximate per-bin correlation')
            close(float(row['covariance']), covariance, 'approximate covariance')
            ak, bk = row['ratio'].split('_over_')
            ah, bh = [get(result, 'OO_MC/common_total_area/' + key) for key in [ak,bk]]
            bin_index = int(row['bin'])
            for value, expected in [(a,ah.GetBinContent(bin_index)),(sa,ah.GetBinError(bin_index)),
                                    (b,bh.GetBinContent(bin_index)),(sb,bh.GetBinError(bin_index))]:
                close(value,expected,'ratio plotted input')
            if b <= 0:
                require(row['status'] == 'masked_nonpositive_denominator', 'Invalid denominator not masked')
            else:
                r = a / b
                variance = (sa*sa + r*r*sb*sb - 2*r*covariance)/(b*b)
                require(variance >= -1e-14, 'Negative propagated ratio variance')
                error = math.sqrt(max(0.,variance))
                close(float(row['value']), r, 'ratio value')
                close(float(row['error']), error, 'ratio error shared component')
                graph_name = 'ratios/' + row['figure'] + '/' + row['ratio']
                graph = get(result, graph_name)
                point = points.get(graph_name,0)
                close(graph.GetPointY(point),r,'ratio graph value')
                close(graph.GetErrorY(point),error,'ratio graph error')
                close(graph.GetPointX(point),float(row['x']),'ratio graph x')
                points[graph_name] = point + 1
    for name, count in points.items():
        close(get(result,name).GetN(),count,'ratio graph point count')
    result.Close()


def standard_canvas_items(canvas, source):
    pads = [o for o in canvas.GetListOfPrimitives() if o.InheritsFrom('TPad')]
    require(len(pads) == 1, 'Expected one standard drawing pad')
    pad = pads[0]
    histograms = [o for o in pad.GetListOfPrimitives() if o.InheritsFrom('TH1')]
    legends = [o for o in pad.GetListOfPrimitives() if o.InheritsFrom('TLegend')]
    require(len(histograms) == 4 and len(legends) == 1, 'Expected four standard components and one legend')
    ncent = get(source, 'JCard/CentralityBinEdges').GetNrows() - 1
    for c in (range(1, ncent) if ncent > 1 else [0]):
        for j in range(3, 10):
            h = get(source, histpath('SignalConePair', c, j))
            if h.GetName() == histograms[0].GetName():
                return c, j, pad, histograms, legends[0]
    raise RuntimeError('No matching source selection for ' + histograms[0].GetName())


def validate_decomposition(path, source):
    f = opened(path)
    count = 0
    for key in f.GetListOfKeys():
        canvas = key.ReadObj()
        if not canvas.InheritsFrom('TCanvas'):
            continue
        c, j, pad, histograms, legend = standard_canvas_items(canvas, source)
        raw = get(source, histpath('SignalConePair', c, j))
        scale = raw.Integral(1, raw.GetNbinsX(), 'width')
        for h, suffix in zip(histograms, ['', 'S0', 'S1', 'S3']):
            original = get(source, histpath('SignalConePair', c, j, suffix))
            for b in range(h.GetNcells()):
                close(h.GetBinContent(b), original.GetBinContent(b) / scale, 'standard decomposition content')
                close(h.GetBinError(b), original.GetBinError(b) / scale, 'standard decomposition error')
        count += 1
    f.Close()
    return count


def finalize_decomposition(path, source, power):
    """Keep the standard plotEEChistograms legend inside the plotting area."""
    f = opened(path)
    layout = opened(path.with_name('layout_' + path.name), 'RECREATE')
    for key in f.GetListOfKeys():
        canvas = key.ReadObj()
        if not canvas.InheritsFrom('TCanvas'):
            continue
        c, j, pad, histograms, legend = standard_canvas_items(canvas, source)
        cents, jets = get(source, 'JCard/CentralityBinEdges'), get(source, 'JCard/JetPtBinEdgesEEC')
        clow, chigh = [int(cents.GetMatrixArray()[i]) for i in [c, c+1]]
        jlow, jhigh = [int(jets.GetMatrixArray()[i]) for i in [j, j+1]]
        ROOT.gStyle.SetOptStat(0)
        ROOT.gStyle.SetOptTitle(0)
        original_canvas = canvas
        original_histograms = histograms
        margins = [pad.GetLeftMargin(),pad.GetRightMargin(),pad.GetBottomMargin(),pad.GetTopMargin()]
        original_legend = legend
        canvas = ROOT.TCanvas(str(key.GetName()) + '_layout', '', original_canvas.GetWw(), original_canvas.GetWh())
        pad = ROOT.TPad('pad', '', 0., 0., 1., 1.)
        pad.Draw()
        pad.cd()
        pad.SetLeftMargin(margins[0])
        pad.SetRightMargin(margins[1])
        pad.SetBottomMargin(margins[2])
        pad.SetTopMargin(margins[3])
        pad.SetLogx(True)
        pad.SetLogy(True)
        pad.SetTicks(1,1)
        histograms = [h.Clone(h.GetName()) for h in original_histograms]
        for i,h in enumerate(histograms):
            h.SetDirectory(0)
            h.SetStats(False)
            h.Draw('E1' if i == 0 else 'E1 SAME')
        legend = original_legend.Clone()
        legend.Draw()
        pad.Modified()
        canvas.Modified()
        canvas.Update()
        filename = path.parent / f'energyEnergyCorrelatorSignalConePairSubeventDecomposition_OOMC5v36TeV_C={clow}-{chigh}2v0_J={jlow}-{jhigh}.pdf'
        canvas.SaveAs(str(filename))
        layout.cd()
        canvas.Write()
        canvas.Close()
    layout.Close()
    f.Close()


def assemble(files, target):
    require(all(f.is_file() for f in files), 'Missing PDF in ' + str(target))
    subprocess.run(['pdfunite', *map(str, files), str(target)], check=True)
    info = subprocess.check_output(['pdfinfo', str(target)], text=True)
    pages = int(re.search(r'^Pages:\s+(\d+)', info, re.M)[1])
    close(pages, len(files), 'PDF page count')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=REPO / 'figures/OOMC_20261120_background')
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--reuse-closure', action='store_true', help='Reuse successful closure renders; validate them again')
    args = parser.parse_args()
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    (output / 'inputs').mkdir(exist_ok=True)
    snapshots(output)
    env = os.environ.copy()
    env['ROOT_INCLUDE_PATH'] = str(REPO / 'plotting') + ':' + env.get('ROOT_INCLUDE_PATH', '')
    metadata = {'status': 'RUNNING', 'created_utc': datetime.now(timezone.utc).isoformat(),
                'source_category': 'OO_MC_split_GenGen_allCones_fast', 'source_events': 99668000,
                'centralities': CENTRALITIES, 'jet_bins': JETS, 'track_pt_min_GeV': 2,
                'weight_exponents': [1, 2], 'inputs': {}, 'ROOT': ROOT.gROOT.GetVersion(),
                'special_centrality_and_jet_bins': '[-1,0] and jets below 40 GeV are verified empty and excluded.',
                'normalization': {'decomposition': 'Standard full-range total EEC width integral, common to all components',
                                  'closure': 'Common total width integral over FindBin(0.0081)..FindBin(0.3899)'},
                'ratio_errors': 'Shared-component approximation: Cov(A,B)=min(Var(A),Var(B)); bin-dependent rho=min(sigma_A,sigma_B)/max(sigma_A,sigma_B). Not measured event covariance; component Sumw2 errors propagated independently',
                'projection': 'Original raw projections; no mixed-cone shape stabilization',
                'decomposition_layout': 'Standard plotEEChistograms/EECDrawer components and original legend inside the plot; curve overlap accepted',
                'ratio_axis_range': [0.8,1.1],
                'correlation_legend_label': False,
                'reference_style': str(REPO / 'figures/OO_ppRef_background_20261108/jussi_style/MC_closure_all_centralities.pdf')}
    jobs, selections = [], []
    for power in [1, 2]:
        source_path = REPO / f'projected/OOMC_20261120/complete/OO_MC_split_GenGen_allCones_fast/projections/raw/n{power}_processed.root'
        source = opened(source_path)
        print(f'Checking input n={power}', flush=True)
        check_inputs(source)
        derived = output / f'inputs/centrality0to100_n{power}.root'
        make_integrated(source, derived)
        source.Close()
        metadata['inputs'][str(power)] = {'path': str(source_path), 'sha256': digest(source_path), 'integrated': str(derived), 'integrated_sha256': digest(derived)}
        work = output / f'work/n{power}'
        work.mkdir(parents=True, exist_ok=True)
        decomp = output / f'n{power}/decomposition'
        decomp.mkdir(parents=True, exist_ok=True)
        for link, target in [('figures', decomp), ('plotting', REPO / 'plotting')]:
            if not (work / link).exists():
                (work / link).symlink_to(target, target_is_directory=True)
        for label, path in [('split', source_path), ('inclusive', derived)]:
            macro = output / f'source_snapshot/{label}/plotEEChistograms.C'
            jobs.append((['root', '-l', '-b', '-q', f'{macro}({json.dumps(str(path))})'], work, output / f'logs/decomposition_n{power}_{label}.log', env))
        for c, (clow, chigh) in enumerate(CENTRALITIES):
            source_selected = derived if (clow, chigh) == (0, 100) else source_path
            for jlow, jhigh in JETS:
                folder = output / f'n{power}/closure/centrality{clow}to{chigh}/jet{jlow}to{jhigh}'
                macro = output / 'source_snapshot/plotOOppJussiComparison.C'
                command = f'{macro}({json.dumps(str(source_selected))},{json.dumps(str(folder))},{jlow},{jhigh},-1.,{clow},{chigh})'
                log = output / f'logs/closure_n{power}_c{clow}to{chigh}_j{jlow}to{jhigh}.log'
                if not (args.reuse_closure and log.exists() and 'OO_MC_CLOSURE_PASS ratio_range=0.8,1.1 legend=clean' in log.read_text() and (folder / 'ratio_bins.csv').is_file() and 'covariance' in (folder / 'ratio_bins.csv').read_text().splitlines()[0]):
                    jobs.append((['root', '-l', '-b', '-q', command], REPO, log, env))
                selections.append((power, clow, chigh, jlow, jhigh, folder, source_selected))
    (output / 'provenance.json').write_text(json.dumps(metadata, indent=2) + '\n')
    print(f'Rendering {len(jobs)} jobs', flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run, *job) for job in jobs]
        for i, future in enumerate(as_completed(futures), 1):
            future.result()
            if i % 10 == 0 or i == len(futures):
                print(f'Rendered {i}/{len(futures)}', flush=True)
    for power in [1, 2]:
        sources = {False: opened(metadata['inputs'][str(power)]['path']), True: opened(metadata['inputs'][str(power)]['integrated'])}
        decomp = output / f'n{power}/decomposition'
        count = 0
        for label, integrated in [('split', False), ('inclusive', True)]:
            count += validate_decomposition(decomp / f'canvases_{label}.root', sources[integrated])
            finalize_decomposition(decomp / f'canvases_{label}.root', sources[integrated], power)
        close(count, 35, 'decomposition selection count')
        decomposition_files = []
        closure_files, background_files = [], []
        for n, clow, chigh, jlow, jhigh, folder, source_selected in selections:
            if n != power:
                continue
            validate_closure(folder, sources[(clow, chigh) == (0, 100)])
            suffix = f'_J={jlow}-{jhigh}' if (jlow, jhigh) != (40, 5020) else ''
            if (jlow, jhigh) != (40, 5020):
                matches = list(decomp.glob(f'*_C={clow}-{chigh}2v0{suffix}.pdf'))
                require(len(matches) == 1, f'Expected one decomposition PDF: c{clow}-{chigh} j{jlow}-{jhigh}; got {matches}')
                decomposition_files.extend(matches)
            closure_files.extend([folder / 'OO_MC_signal_closure.pdf', folder / 'OO_MC_background_closure.pdf'])
            background_files.append(folder / 'OO_MC_background_closure.pdf')
        for files, name in [(decomposition_files, 'background_decomposition_all_centralities.pdf'),
                            (closure_files, 'MC_closure_all_centralities.pdf'),
                            (background_files, 'MC_background_closure_all_centralities.pdf')]:
            assemble(files, output / f'n{power}' / name)
        for f in sources.values():
            f.Close()
        require(digest(metadata['inputs'][str(power)]['path']) == metadata['inputs'][str(power)]['sha256'], 'Input changed during plotting')
    metadata.update(status='PASS', finished_utc=datetime.now(timezone.utc).isoformat(),
                    decomposition_figures=70, closure_figures=160, numeric_checks=sum(CHECKS.values()),
                    source_sha256={str(p.relative_to(output)): digest(p) for p in (output / 'source_snapshot').rglob('*') if p.is_file()},
                    drawing_library_sha256=digest(REPO / 'plotting/DrawingClasses.so'))
    (output / 'validation.json').write_text(json.dumps({'status': 'PASS', 'checks': CHECKS}, indent=2) + '\n')
    (output / 'provenance.json').write_text(json.dumps(metadata, indent=2) + '\n')
    (output / 'REPORT.txt').write_text(
        'OOMC_20261120: standard EEC background decomposition and MC closure\n\n'
        'Input: complete GenGen all-cones sample, 99,668,000 events. Track pT > 2 GeV.\n'
        'Each n=1/n=2 folder: 35 standard plotEEChistograms decomposition pages,\n'
        '80 Jussi-style signal/background closure pages, and 40 background-only pages.\n'
        'Centralities: 0-30, 30-50, 50-90, 90-100, and raw-summed 0-100%.\n'
        'Jet pT: 40-80, 80-120, 120-160, 160-200, 200-300, 300-500, 500-5020 GeV; closure also includes inclusive 40-5020 GeV.\n'
        'Special centrality [-1,0] and jet bins below 40 GeV are empty.\n'
        'Truth: total=PP+(PH+HP)+HH. The duplicate S2 is not added.\n'
        'Decomposition uses the standard full-range total-area normalization.\n'
        'Closure uses one total-area normalization over [0.008,0.39]. Raw cone shapes are retained.\n'
        'Ratio uncertainties use Cov(A,B) approximately min(Var(A),Var(B)) for both background and signal ratios; bin-dependent rho. This is not measured event covariance.\n'
        'All ratio axes are fixed to 0.8-1.1. Numerical tables retain points outside the display range.\n'
        'Decomposition legends use their original placement inside the plot, with overlap accepted.\n'
        'Negative subtractions are retained; nonpositive truth denominators are masked.\n'
        f'Validated {sum(CHECKS.values())} numerical quantities. Source ROOT files are unchanged.\n')
    print(f'PASS: 70 decomposition + 160 closure plots; {sum(CHECKS.values())} checks; {output}', flush=True)


if __name__ == '__main__':
    main()
