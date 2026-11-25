#!/usr/bin/env python3
"""Render 0-100% jetQA using the archived style of the OO first-review figures.

Run from the repository root through figures/OO_ppRef_background_20261108/run_in_cmssw.sh.
"""
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

import ROOT


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    repo = Path(__file__).resolve().parents[1]
    output = repo / 'figures/OO_MC_firstReview/jetQA'
    report_path = output / 'style_provenance.json'
    report = json.loads(report_path.read_text())
    macro = output / 'source_snapshot/plotRun3JetQA.C'
    assert sha(macro) == report['macro_sha256'], 'Archived plotting style differs from provenance'
    source_info = report['inputs']['integrated']
    assert sha(source_info['path']) == source_info['sha256'], 'Integrated input changed'
    configuration = next(item for item in report['selections'] if item['sample'] == 'integrated')
    prefix = Path(configuration['prefix'])
    stages_by_variant = {'selection_independent': [0, 1, 2, 4],
                         'selection_cumulative': [0, 1, 3, 5],
                         'calibration_fixed_jets': [0, 2]}
    untouched = {str(p): sha(p) for p in output.glob('OO_MC_split_jetResponse_*') if p.is_file()}
    original = ROOT.TFile.Open(str(prefix) + '_numerical.root', 'READ')
    source = ROOT.TFile.Open(source_info['path'], 'READ')
    assert source and not source.IsZombie()
    references = {}
    for variant, stages in stages_by_variant.items():
        key = 'calibrationPtWeighted' if variant.startswith('calibration') else 'selectionPtWeighted'
        h = source.Get('run3JetQA/' + key)
        assert h
        low = h.GetZaxis().FindFixBin(0.)
        high = h.GetZaxis().FindFixBin(math.nextafter(100., 0.))
        assert h.GetZaxis().GetBinLowEdge(low) == 0. and h.GetZaxis().GetBinUpEdge(high) == 100.
        assert h.Integral(0, h.GetNbinsX() + 1, 0, h.GetNbinsY() + 1, 0, low - 1) == 0.
        references[variant] = {}
        for stage in stages:
            expected = h.ProjectionX(f'expected_{variant}_{stage}', stage + 1, stage + 1, low, high, 'e')
            expected.SetDirectory(0)
            expected.Rebin(5)
            expected.Scale(1., 'width')
            references[variant][stage] = [(expected.GetBinContent(b), expected.GetBinError(b)) for b in range(expected.GetNcells())]
            if original and not original.IsZombie():
                old = original.Get(f'{prefix.name}_{variant}/stage_{stage}')
                assert old and old.GetNcells() == expected.GetNcells()
                assert [(old.GetBinContent(b), old.GetBinError(b)) for b in range(old.GetNcells())] == references[variant][stage]
    source.Close()
    if original:
        original.Close()
    command = str(macro) + '(' + ','.join(json.dumps(v) for v in [source_info['path'], str(prefix), 0., 100.]) + ')'
    log = repo / 'figures/OO_MC_firstReview/logs/OO_MC_integrated_jetResponse_C0-100.log'
    with log.open('w') as stream:
        subprocess.run(['root', '-l', '-b', '-q', command], check=True, stdout=stream, stderr=subprocess.STDOUT)
    saved = ROOT.TFile.Open(str(prefix) + '_numerical.root', 'READ')
    assert saved and not saved.IsZombie()
    checks = 0
    pdfs = []
    for variant, stages in stages_by_variant.items():
        directory = saved.GetDirectory(prefix.name + '_' + variant)
        assert directory and directory.Get('selection').GetTitle() == 'Reco, Cent: 0#minus100%'
        for j, stage in enumerate(stages):
            h = directory.Get(f'stage_{stage}')
            assert h and h.GetNcells() == len(references[variant][stage])
            assert h.GetMarkerStyle() == 24 and h.GetLineStyle() == 1
            assert h.GetMarkerColor() == [ROOT.kBlue, ROOT.kRed, ROOT.kBlack, ROOT.kGreen + 2][j]
            for b, (value, error) in enumerate(references[variant][stage]):
                assert h.GetBinContent(b) == value and h.GetBinError(b) == error
                checks += 2
            if variant.startswith('selection') and stage:
                baseline = references[variant][0]
                expected = [(h.GetBinCenter(b), references[variant][stage][b][0] / baseline[b][0])
                            for b in range(1, h.GetNbinsX() + 1) if baseline[b][0] > 0]
                graph = directory.Get(f'ratio_stage_{stage}')
                assert graph.GetN() == len(expected)
                for i, (x, y) in enumerate(expected):
                    assert graph.GetPointX(i) == x and graph.GetPointY(i) == y
                    checks += 2
        canvas = directory.Get('canvas')
        pads = [p for p in canvas.GetListOfPrimitives() if p.InheritsFrom('TPad')]
        assert len(pads) == (1 if variant.startswith('calibration') else 2)
        assert pads[0].GetLogy() and not pads[0].GetLogx()
        for pad in pads:
            frames = [p for p in pad.GetListOfPrimitives() if p.InheritsFrom('TH1') and 'frame' in p.GetName()]
            assert frames
            for frame in frames:
                axis = frame.GetXaxis()
                assert axis.GetBinLowEdge(axis.GetFirst()) == 0. and axis.GetBinUpEdge(axis.GetLast()) == 450.
        pdf = Path(str(prefix) + '_' + variant + '.pdf')
        assert pdf.with_suffix('.png').read_bytes().startswith(b'\x89PNG')
        text = subprocess.check_output(['pdftotext', str(pdf), '-'], text=True, stderr=subprocess.DEVNULL)
        assert re.search(r'Cent:\s*0\s*[-−–]\s*100\s*%', text)
        assert 'Pythia+Hijing OO 5.36 TeV' in text and '40 GeV' in text
        assert 'GenGen' not in text and 'Final jet' not in text and 'Weighted jets, common exposure' not in text
        pdfs.append(pdf)
    saved.Close()
    combined = output / 'jetQA_integrated_0to100.pdf'
    subprocess.run(['pdfunite', *map(str, pdfs), str(combined)], check=True)
    all_pdfs = [str(item['prefix']) + '_' + variant + '.pdf'
                for item in report['selections'] for variant in stages_by_variant]
    subprocess.run(['pdfunite', *all_pdfs, str(output / 'jetQA_all.pdf')], check=True)
    for pdf, pages in [(combined, 3), (output / 'jetQA_all.pdf', 12)]:
        info = subprocess.check_output(['pdfinfo', str(pdf)], text=True, stderr=subprocess.DEVNULL)
        assert re.search(rf'^Pages:\s+{pages}\s*$', info, re.MULTILINE)
    assert sha(source_info['path']) == source_info['sha256']
    assert all(sha(p) == value for p, value in untouched.items()), 'Split plots changed'
    # All existing plots use the same archived macro; keep its actual reproducible path.
    report['macro'] = str(macro)
    for item in report['selections']:
        if item['sample'] == 'integrated':
            item['centrality_range'] = [0, 100]
            item['command'] = command
        else:
            item['command'] = str(macro) + item['command'][item['command'].find('('):]
    report['integrated_update'] = {'finished_utc': datetime.now(timezone.utc).isoformat(),
        'script': str(Path(__file__).resolve()), 'script_sha256': sha(__file__),
        'centrality_percent': [0, 100], 'numerical_checks': checks,
        'unchanged_histograms_errors_and_ratios': True, 'split_outputs_unchanged': True,
        'combined_pdf': str(combined), 'combined_pdf_sha256': sha(combined)}
    report_path.write_text(json.dumps(report, indent=2) + '\n')
    index = output / 'REPORT.txt'
    text = index.read_text()
    note = '\njetQA_integrated_0to100.pdf: the three integrated jetQA plots, explicitly labeled Cent: 0-100%, using the same archived style and 0-450 GeV display. Individual PDFs/PNGs retain the OO_MC_integrated_jetResponse_integrated prefix. Reproduce with figures/OO_ppRef_background_20261108/run_in_cmssw.sh python3 plotting/runOOIntegratedJetQA.py\n'
    if 'jetQA_integrated_0to100.pdf:' not in text:
        index.write_text(text + note)
    print(f'PASS: 3 integrated jetQA figures; {checks} numerical checks; {combined}', flush=True)


if __name__ == '__main__':
    main()
