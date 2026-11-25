#!/usr/bin/env python3
"""Expand the existing n=1 OO MC closure atlas; use the CMSSW ROOT environment."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import json
import os
import re
from pathlib import Path
import shutil
import subprocess

import ROOT
import plotOOMC20261120Background as base

JET_EDGES = [5, 10, 20, 40, 80, 120, 160, 200, 300, 500, 5020]
TRACK_MINS = [0.5, 1, 1.5, 2, 2.5, 3]
SUFFIXES = ['', 'S0', 'S1', 'S2', 'S3']


def token(value):
    return f'{value:g}'.replace('.', 'p')


def histpath(pair, c, j, t, suffix=''):
    return f'energyEnergyCorrelator/{pair}/energyEnergyCorrelator{pair}_C{c}T{t}J{j}{suffix}'


def vector(source, name):
    v = base.get(source, 'JCard/' + name)
    return [float(v.GetMatrixArray()[i]) for i in range(v.GetNrows())]


def configure_macro():
    source = (base.REPO / 'plotting/plotOOppJussiComparison.C').read_text()
    source = base.shared_component_macro(source)
    changes = [
        ('bool isOO=false,isMC=false,mixed=false,perpendicular=false,truth=false;',
         'bool isOO=false,isMC=false,mixed=false,perpendicular=false,truth=false;\n  double requestedTrackPt=2.,productionPairPtMin=0.,effectivePairPtMin=2.;'),
        ('double jetLow,double jetHigh,double centLow,double centHigh) {',
         'double jetLow,double jetHigh,double centLow,double centHigh,double trackMin) {'),
        ('s.centLow=centLow; s.centHigh=centHigh;',
         's.centLow=centLow; s.centHigh=centHigh; s.requestedTrackPt=trackMin;'),
        ('s.minimumTrackPt=scalar(*s.file,"MinTrackPtCut");',
         's.minimumTrackPt=scalar(*s.file,"MinTrackPtCut");\n  s.productionPairPtMin=scalar(*s.file,"MinPairTrackPt");\n  s.effectivePairPtMin=std::max(trackMin,std::max(s.minimumTrackPt,s.productionPairPtMin));'),
        ('s.minimumTrackPt<=2.+1.e-6,"Input track floor is above requested 2 GeV threshold: "+path',
         's.minimumTrackPt<=trackMin+1.e-6,"Input track floor is above requested threshold: "+path'),
        ('s.track=s.card->GetBinIndexTrackPtEEC(2.);',
         's.track=s.card->GetBinIndexTrackPtEEC(trackMin);'),
        ('s.card->GetLowBinBorderTrackPtEEC(s.track)-2.',
         's.card->GetLowBinBorderTrackPtEEC(s.track)-trackMin'),
        ('track threshold 2 GeV; n=%.0f; R=0.4; WTA",centrality.Data(),sample.jetLow,sample.jetHigh,sample.weightExponent',
         'requested track threshold %g GeV; effective pair floor %g GeV; n=%.0f; R=0.4; WTA",centrality.Data(),sample.jetLow,sample.jetHigh,sample.requestedTrackPt,sample.effectivePairPtMin,sample.weightExponent'),
        ('TParameter<double>("weight_exponent",sample.weightExponent).Write();',
         'TParameter<double>("weight_exponent",sample.weightExponent).Write();\n  TParameter<double>("track_pt_min",sample.requestedTrackPt).Write();\n  TParameter<double>("requested_track_pt_min",sample.requestedTrackPt).Write();\n  TParameter<double>("production_min_pair_track_pt",sample.productionPairPtMin).Write();\n  TParameter<double>("effective_pair_pt_min",sample.effectivePairPtMin).Write();'),
        ('double jetLow=40.,jetHigh=80.,weightExponent=1.,ratioRho=1.;',
         'double jetLow=40.,jetHigh=80.,weightExponent=1.,ratioRho=1.,trackMin=2.,effectivePairPtMin=2.;'),
        ('legend.AddEntry((TObject*)nullptr,Form("track p_{T} > 2 GeV, n = %.0f",output.weightExponent),"");',
         'if(output.trackMin+1.e-6<output.effectivePairPtMin) {\n    legend.AddEntry((TObject*)nullptr,Form("Requested track p_{T} > %g GeV",output.trackMin),"");\n    legend.AddEntry((TObject*)nullptr,Form("Effective pair floor: %g GeV, n = %.0f",output.effectivePairPtMin,output.weightExponent),"");\n  } else legend.AddEntry((TObject*)nullptr,Form("track p_{T} > %g GeV, n = %.0f",output.trackMin,output.weightExponent),"");'),
        ('Form("%s; Cent: %.0f#minus%.0f%%",mc.mode.Data(),mc.centLow,mc.centHigh)',
         'Form("Cent: %.0f#minus%.0f%%",mc.centLow,mc.centHigh)'),
        ('canvas->SaveAs(base+".pdf"); canvas->SaveAs(base+".png");',
         'canvas->SaveAs(base+".pdf");'),
        ('double centLow=0.,double centHigh=30.) {',
         'double centLow=0.,double centHigh=30.,double trackMin=2.) {'),
        ('load(ooMCName,"OO_MC",true,true,jetLow,jetHigh,centLow,centHigh)',
         'load(ooMCName,"OO_MC",true,true,jetLow,jetHigh,centLow,centHigh,trackMin)'),
        ('out.ratioRho=sameSampleRho; out.root.reset',
         'out.ratioRho=sameSampleRho; out.trackMin=trackMin; out.effectivePairPtMin=oomc->effectivePairPtMin; out.root.reset'),
    ]
    for old, new in changes:
        source = base.replace(source, old, new)
    base.require('SaveAs(base+".png")' not in source, 'PNG export still enabled')
    return source


def integrated_input(source, target, tracks):
    out = base.opened(target, 'RECREATE')
    card = out.mkdir('JCard')
    for key in base.get(source, 'JCard').GetListOfKeys():
        card.cd()
        if key.GetName() == 'CentralityBinEdges':
            v = ROOT.TVectorT('float')(1, 2)
            v[1], v[2] = 0., 100.
            v.Write(key.GetName())
        else:
            key.ReadObj().Write(key.GetName())
    out.cd()
    base.get(source, 'nEvents').Write('nEvents')
    ROOT.TNamed('DerivedSelection', 'Raw C1+C2+C3+C4 sum, 0-100%; all ten jet bins and requested track thresholds 0.5,1,1.5,2,2.5,3 GeV. Effective pair floor is max(requested threshold, MinTrackPtCut, MinPairTrackPt). No normalization or shape stabilization.').Write()
    directory = out.mkdir('energyEnergyCorrelator')
    for pair in base.PAIRS:
        dest = directory.mkdir(pair)
        for t in tracks:
            for j in range(10):
                for suffix in SUFFIXES:
                    parts = [base.get(source, histpath(pair, c, j, t, suffix)) for c in range(1, 5)]
                    name = histpath(pair, 0, j, t, suffix).split('/')[-1]
                    h = parts[0].Clone(name)
                    h.SetDirectory(0)
                    for part in parts[1:]:
                        h.Add(part)
                    for b in range(h.GetNcells()):
                        base.close(h.GetBinContent(b), sum(p.GetBinContent(b) for p in parts), 'grid centrality sum')
                        base.close(h.GetBinError(b)**2, sum(p.GetBinError(b)**2 for p in parts), 'grid centrality sum errors')
                    dest.cd()
                    h.Write()
    out.Close()


def verify_selection(source, c, j, t):
    histograms = [base.get(source, histpath('SignalConePair', c, j, t, s)) for s in SUFFIXES]
    for b in range(histograms[0].GetNcells()):
        base.close(histograms[0].GetBinContent(b), sum(histograms[i].GetBinContent(b) for i in (1, 2, 4)), 'grid truth components')
        base.close(histograms[0].GetBinError(b)**2, sum(histograms[i].GetBinError(b)**2 for i in (1, 2, 4)), 'grid truth errors')
        base.close(histograms[2].GetBinContent(b), histograms[3].GetBinContent(b), 'grid duplicate mixed origin')
    h = histograms[0]
    area = h.Integral(h.FindBin(.0081), h.FindBin(.3899), 'width')
    if area > 0:
        return 'populated', area
    base.close(area, 0., 'empty grid normalization')
    # Empty placeholders are allowed only after checking every stored pairing,
    # origin, bin and error, including flow cells. Never display a fake ratio.
    for pair in base.PAIRS:
        for suffix in SUFFIXES:
            h = base.get(source, histpath(pair, c, j, t, suffix))
            for b in range(h.GetNcells()):
                base.close(h.GetBinContent(b), 0., 'empty selection content')
                base.close(h.GetBinError(b), 0., 'empty selection error')
    return 'empty', area


def empty_pdfs(folder, centrality, jet, track, jet_floor, pair_floor):
    folder.mkdir(parents=True, exist_ok=True)
    effective_floor = max(track, pair_floor)
    for kind in ['signal', 'background']:
        name = 'OO_MC_' + kind + '_closure'
        canvas = ROOT.TCanvas(name, '', 800, 800)
        label = ROOT.TLatex()
        label.SetNDC(True)
        label.SetTextFont(42)
        label.SetTextSize(.033)
        for y, text in [(.90, 'Pythia+Hijing OO 5.36 TeV, GenGen, R = 0.4'),
                        (.83, f'Centrality {centrality[0]}#minus{centrality[1]}%, n = 1'),
                        (.76, f'{jet[0]} < jet p_{{T}} < {jet[1]} GeV'),
                        (.69, f'Requested track p_{{T}} > {track:g} GeV' if track < effective_floor else f'track p_{{T}} > {track:g} GeV'),
                        (.62, f'Effective pair floor: {effective_floor:g} GeV' if track < effective_floor else ''),
                        (.55, kind.capitalize() + ' closure: empty selection'),
                        (.47, f'Production jet selection: p_{{T}} > {jet_floor:g} GeV'),
                        (.39, 'All source pairing contents and errors are zero.'),
                        (.31, 'Normalization and closure ratios are undefined.')]:
            label.DrawLatex(.08, y, text)
        canvas.SaveAs(str(folder / (name + '.pdf')))
        canvas.Close()
    (folder / 'empty_selection.json').write_text(json.dumps({
        'status': 'EMPTY_SOURCE_SELECTION', 'centrality': centrality,
        'jet_pt': jet, 'track_pt_min': track, 'requested_track_pt_min': track,
        'production_min_pair_track_pt': pair_floor, 'effective_pair_pt_min': effective_floor,
        'production_min_jet_pt': jet_floor,
        'all_pairings_origins_contents_and_errors_zero': True,
        'normalization': None, 'ratio': None}, indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=base.REPO / 'figures/OOMC_20261120_background')
    parser.add_argument('--workers', type=int, default=6)
    parser.add_argument('--reuse-renders', action='store_true', help='Reuse complete batches with the same macro; revalidate every numerical output')
    args = parser.parse_args()
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    output = args.output.resolve()
    grid = output / 'n1/closure_grid'
    grid.mkdir(parents=True, exist_ok=True)
    audit = grid / 'provenance'
    audit.mkdir(exist_ok=True)
    source_path = base.REPO / 'projected/OOMC_20261120/complete/OO_MC_split_GenGen_allCones_fast/projections/raw/n1_processed.root'
    source_sha = base.digest(source_path)
    source = base.opened(source_path)
    base.require(vector(source, 'JetPtBinEdgesEEC') == JET_EDGES, 'Jet edges mismatch')
    track_edges = vector(source, 'TrackPtBinEdgesEEC')
    tracks = [track_edges.index(t) for t in TRACK_MINS]
    base.close(base.get(source, 'nEvents').GetBinContent(1), 99668000, 'grid exposure')
    jet_floor = vector(source, 'MinJetPtCut')[0]
    pair_floor = vector(source, 'MinPairTrackPt')[0]
    base.require(vector(source, 'MinTrackPtCut')[0] <= min(TRACK_MINS), 'Input track floor too high')
    base.require(vector(source, 'CentralityBinEdges') == [-1, 0, 30, 50, 90, 100], 'Centrality edges mismatch')
    derived = audit / 'centrality0to100_n1.root'
    integrated_input(source, derived, tracks)
    inclusive = base.opened(derived)
    macro = audit / 'plotOOppJussiComparison.C'
    previous_macro = macro.read_text() if macro.exists() else None
    macro.write_text(configure_macro())
    reuse_macro = previous_macro == macro.read_text()
    shutil.copy2(__file__, audit / Path(__file__).name)
    shutil.copy2(base.__file__, audit / Path(base.__file__).name)
    shutil.copy2(base.REPO / 'plotting/plotOOppJussiComparison.C', audit / 'original_plotOOppJussiComparison.C')
    env = os.environ.copy()
    env['ROOT_INCLUDE_PATH'] = str(base.REPO / 'plotting') + ':' + env.get('ROOT_INCLUDE_PATH', '')
    metadata = {'status': 'RUNNING', 'started_utc': datetime.now(timezone.utc).isoformat(),
                'source': str(source_path), 'source_sha256': source_sha, 'source_events': 99668000,
                'weight_exponent': 1, 'jet_edges_GeV': JET_EDGES, 'track_pt_thresholds_GeV': TRACK_MINS,
                'centralities': base.CENTRALITIES, 'formats': ['pdf'], 'source_min_jet_pt': jet_floor,
                'source_min_pair_track_pt': pair_floor,
                'track_semantics': 'Requested cumulative lower thresholds; effective pair floor=max(requested threshold, MinTrackPtCut, MinPairTrackPt). Thresholds below the production pair cut do not include lower-pT pairs.',
                'ratio_axis_range': [0.8, 1.1], 'uncertainties': 'Inherited shared-component covariance approximation',
                'scope': 'Replaces n1 combined signal/background closure and background-only atlas; n2 and decomposition unchanged'}
    (grid / 'manifest.json').write_text(json.dumps(metadata, indent=2) + '\n')
    selections, jobs = [], []
    for centrality in base.CENTRALITIES:
        clow, chigh = centrality
        selected = inclusive if centrality == (0, 100) else source
        selected_path = derived if centrality == (0, 100) else source_path
        c = 0 if centrality == (0, 100) else base.CENTRALITIES.index(centrality) + 1
        for track, t in zip(TRACK_MINS, tracks):
            calls = []
            for j, (jlow, jhigh) in enumerate(zip(JET_EDGES, JET_EDGES[1:])):
                folder = grid / f'centrality{clow}to{chigh}/jet{jlow}to{jhigh}/track{token(track)}'
                folder.mkdir(parents=True, exist_ok=True)
                status, area = verify_selection(selected, c, j, t)
                row = dict(centrality=list(centrality), jet_pt=[jlow, jhigh], track_pt_min=track,
                           requested_track_pt_min=track, production_min_pair_track_pt=pair_floor,
                           effective_pair_pt_min=max(track, pair_floor),
                           track_index=t, centrality_index=c, jet_index=j, status=status,
                           raw_total_area=area, folder=str(folder), source=str(selected_path))
                selections.append(row)
                if status == 'empty':
                    base.require(jhigh <= jet_floor, 'Unexpected empty selected jet bin')
                    empty_pdfs(folder, centrality, (jlow, jhigh), track, jet_floor, pair_floor)
                else:
                    calls.append(f'  plotOOppJussiComparison({json.dumps(str(selected_path))},{json.dumps(str(folder))},{jlow},{jhigh},-1.,{clow},{chigh},{track});')
            if calls:
                batch_name = f'batch_c{clow}to{chigh}_t{token(track)}'
                wrapper = audit / (batch_name + '.C')
                wrapper.write_text('#include "plotOOppJussiComparison.C"\nvoid ' + batch_name + '(){\n' + '\n'.join(calls) + '\n}\n')
                log = audit / (batch_name + '.log')
                prior_log = log.read_text() if log.exists() else ''
                reusable = (args.reuse_renders and reuse_macro and prior_log.count('OO_MC_CLOSURE_PASS ratio_range=0.8,1.1 legend=clean figures=2') == len(calls) and 'FAILED' not in prior_log and 'Error in <' not in prior_log)
                if not reusable:
                    jobs.append((['root', '-l', '-b', '-q', str(wrapper)], base.REPO, log, env))
    print(f'Rendering {len(jobs)} batches; {len(selections)} selections', flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(base.run, *job) for job in jobs]
        for i, future in enumerate(as_completed(futures), 1):
            future.result()
            print(f'Rendered batch {i}/{len(futures)}', flush=True)
    # Order the atlas by centrality, jet interval, then track threshold.
    selections.sort(key=lambda s: (base.CENTRALITIES.index(tuple(s['centrality'])), s['jet_index'], s['track_pt_min']))
    closure_files, background_files = [], []
    for i, row in enumerate(selections, 1):
        folder = Path(row['folder'])
        selected = inclusive if row['centrality'] == [0, 100] else source
        if row['status'] == 'populated':
            (folder/'selection_metadata.json').write_text(json.dumps({k: row[k] for k in ['centrality', 'jet_pt', 'track_pt_min', 'requested_track_pt_min', 'production_min_pair_track_pt', 'effective_pair_pt_min', 'track_index', 'centrality_index', 'jet_index']}, indent=2)+'\n')
            base.validate_closure(folder, selected)
            numeric = base.opened(folder / 'numerical_histograms.root')
            base.close(base.get(numeric, 'OO_MC/track_pt_min').GetVal(), row['track_pt_min'], 'requested track threshold')
            base.close(base.get(numeric, 'OO_MC/effective_pair_pt_min').GetVal(), row['effective_pair_pt_min'], 'effective pair floor')
            base.close(base.get(numeric, 'OO_MC/production_min_pair_track_pt').GetVal(), pair_floor, 'production pair floor')
            base.close(base.get(numeric, 'OO_MC/track_index').GetVal(), row['track_index'], 'requested track index')
            base.close(base.get(numeric, 'OO_MC/jet_index').GetVal(), row['jet_index'], 'requested jet index')
            base.close(base.get(numeric, 'OO_MC/centrality_index').GetVal(), row['centrality_index'], 'requested centrality index')
            for key in base.get(numeric, 'OO_MC/source_histogram_paths').GetListOfKeys():
                actual = re.search(r'_C(\d+)T(\d+)J(\d+)(?:S\d+)?$', key.ReadObj().GetTitle())
                base.require(actual is not None and list(map(int, actual.groups())) == [row['centrality_index'], row['track_index'], row['jet_index']], 'Recorded source selection mismatch')
            numeric.Close()
        for kind in ['signal', 'background']:
            path = folder / f'OO_MC_{kind}_closure.pdf'
            text = subprocess.check_output(['pdftotext', str(path), '-'], text=True)
            base.require(f"{row['track_pt_min']:g} GeV" in text, 'Missing correct track threshold in PDF')
            if row['track_pt_min'] < row['effective_pair_pt_min']:
                base.require('Requested track' in text and f"Effective pair floor: {row['effective_pair_pt_min']:g} GeV" in text, 'Missing effective pair-floor warning in PDF')
            info = subprocess.check_output(['pdfinfo', str(path)], text=True)
            base.require(int(re.search(r'^Pages:\s+(\d+)', info, re.M)[1]) == 1, 'Individual PDF is not one page')
            row[kind + '_pdf'] = str(path.relative_to(output))
            row[kind + '_sha256'] = base.digest(path)
            closure_files.append(path)
            if kind == 'background':
                background_files.append(path)
        if i % 50 == 0:
            print(f'Validated {i}/{len(selections)} selections', flush=True)
    base.require(not list(grid.rglob('*.png')), 'Unexpected PNG output')
    base.require(len(selections) == 300 and len(closure_files) == 600, 'Incomplete requested grid')
    for paths, name in [(closure_files, 'MC_closure_all_centralities.pdf'),
                        (background_files, 'MC_background_closure_all_centralities.pdf')]:
        staged = grid / name
        base.assemble(paths, staged)
        target = output / 'n1' / name
        previous = audit / ('previous_' + name)
        if target.exists() and not previous.exists():
            shutil.copy2(target, previous)
        os.replace(staged, target)
    source.Close()
    inclusive.Close()
    base.require(base.digest(source_path) == source_sha, 'Source changed during plotting')
    metadata.update(status='PASS', finished_utc=datetime.now(timezone.utc).isoformat(),
                    selections=selections, populated_selections=sum(s['status']=='populated' for s in selections),
                    empty_selections=sum(s['status']=='empty' for s in selections), individual_pdf_count=600,
                    checks=base.CHECKS, combined_pages=600, background_only_pages=300,
                    derived_input_sha256=base.digest(derived), macro_sha256=base.digest(macro),
                    driver_sha256=base.digest(__file__), drawing_library_sha256=base.digest(base.REPO/'plotting/DrawingClasses.so'),
                    combined_sha256=base.digest(output/'n1/MC_closure_all_centralities.pdf'),
                    background_only_sha256=base.digest(output/'n1/MC_background_closure_all_centralities.pdf'))
    (grid/'manifest.json').write_text(json.dumps(metadata, indent=2)+'\n')
    with (grid/'index.csv').open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(selections[0]))
        writer.writeheader(); writer.writerows(selections)
    (grid/'README.txt').write_text(
        'n=1 OO MC GenGen closure grid: all ten jet bins, six cumulative track-pT thresholds, five centralities.\n'
        f'Production MinPairTrackPt={pair_floor:g} GeV. Requested thresholds below this cut share its effective pair floor; they do not contain lower-pT pairs.\n'
        '600 individual PDFs: signal and background closure for each selection.\n'
        '210 populated selections; 90 empty selections (jets below the production 40 GeV cut) are explicitly labelled.\n'
        'No closure ratios or normalization are invented for empty selections. No PNG files generated.\n'
        'Atlas order: centrality, jet interval, track threshold, signal then background.\n'
        'The same raw cone estimators, total-area normalization, covariance approximation and ratio display range are retained.\n'
        'n2 and decomposition outputs are unchanged. See index.csv and manifest.json for exact paths and validation.\n')
    artifacts_path = output/'artifacts.json'
    artifacts = json.loads(artifacts_path.read_text()) if artifacts_path.exists() else []
    for item in artifacts:
        if item['path'] in ['n1/MC_closure_all_centralities.pdf', 'n1/MC_background_closure_all_centralities.pdf']:
            path=output/item['path']
            item.update(pages=600 if 'MC_closure_' in item['path'] else 300, sha256=base.digest(path), bytes=path.stat().st_size,
                        validation='n1/closure_grid/manifest.json')
    artifacts_path.write_text(json.dumps(artifacts,indent=2)+'\n')
    (grid/'REPRODUCE.txt').write_text(
        'From the repository root:\nfigures/OO_ppRef_background_20261108/run_in_cmssw.sh python3 plotting/plotOOMCClosureGrid.py --workers 6\n')
    print(f'PASS: 600 individual PDFs, 600-page combined atlas, 300-page background atlas; {sum(base.CHECKS.values())} checks', flush=True)


if __name__ == '__main__':
    main()
