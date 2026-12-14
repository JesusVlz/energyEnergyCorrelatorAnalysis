#!/usr/bin/env python3
"""Render and validate MC-only closure plots for every centrality and jet bin.

Run from repository root through the study's run_in_cmssw.sh wrapper.
"""
import argparse
import csv
import hashlib
import json
import math
import re
from pathlib import Path
import shutil
import subprocess
from datetime import datetime, timezone
import ROOT

JET_BINS = [(40, 80), (80, 120), (120, 160)]
CENTRALITY_BINS = [(0, 30), (30, 50), (50, 90), (0, 100)]
SAMPLES = {'OO_MC': 'OO_MC_GenGen_n1.root',
           'OO_MC_integrated': 'OO_MC_GenGen_integrated_n1.root'}
FIGURES = {'OO_MC_signal_closure', 'OO_MC_background_closure'}
SOURCES = ['plotting/plotOOppJussiComparison.C', 'plotting/runOOppJussiComparison.py',
           'plotting/projectOOIntegratedBackground.py',
           'plotting/JDrawer.h', 'plotting/EECCard.h', 'plotting/EECCard.cxx',
           'plotting/DrawingClasses.so', 'plotting/archive/run2/validateBackgroundSubtraction.C']


def centrality_directory(output, low, high):
    # Preserve the existing 0-30% paths and links.
    return output if (low, high) == (0, 30) else output / f'centrality{low}to{high}'


def input_sample(low, high):
    return 'OO_MC_integrated' if (low, high) == (0, 100) else 'OO_MC'


def configurations(output):
    for cent_low, cent_high in CENTRALITY_BINS:
        for low, high in JET_BINS:
            directory = centrality_directory(output, cent_low, cent_high) / f'jet{low}to{high}'
            yield cent_low, cent_high, low, high, directory


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def opened(path):
    result = ROOT.TFile.Open(str(path), 'READ')
    if not result or result.IsZombie() or result.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f'Cannot read intact ROOT file: {path}')
    return result


def get(source, path):
    result = source.Get(path)
    if not result:
        raise RuntimeError(f'Missing object {source.GetName()}:{path}')
    return result


def vector(source, name):
    v = get(source, 'JCard/' + name)
    return [float(v.GetMatrixArray()[i]) for i in range(v.GetNoElements())]


def validate(study, output):
    result = {'status': 'PASS', 'numeric_checks': 0, 'bins': {}}

    def close(actual, expected, context):
        result['numeric_checks'] += 1
        if not math.isfinite(actual) or not math.isclose(actual, expected, rel_tol=2e-10, abs_tol=1e-10):
            raise AssertionError(f'{context}: {actual} != {expected}')

    for cent_low, cent_high, low, high, directory in configurations(output):
        root = opened(directory / 'numerical_histograms.root')
        folders = {key.GetName() for key in root.GetListOfKeys() if key.GetClassName() == 'TDirectoryFile'}
        assert folders == {'OO_MC', 'ratios', 'canvases'}, folders
        for folder in ['ratios', 'canvases']:
            assert {key.GetName() for key in get(root, folder).GetListOfKeys()} == FIGURES
        for filename in ['sample_manifest.csv', 'histogram_bins.csv']:
            with (directory / filename).open() as stream:
                assert {row['sample'] for row in csv.DictReader(stream)} == {'OO_MC'}
        details = {'OO_centrality_percent': [cent_low, cent_high], 'jet_pt_GeV': [low, high],
                   'directory': str(directory.relative_to(output)), 'samples': {}, 'ratios': {}, 'figures': 0}
        for sample, filename in [('OO_MC', SAMPLES[input_sample(cent_low, cent_high)])]:
            source = opened(study / 'projected' / filename)
            jet = vector(source, 'JetPtBinEdgesEEC').index(float(low))
            assert vector(source, 'JetPtBinEdgesEEC')[jet + 1] == high
            edges = vector(source, 'CentralityBinEdges')
            integrated = (cent_low, cent_high) == (0, 100) and edges == [-1., 100.]
            cent = 0 if integrated else edges.index(float(cent_low))
            if sample.startswith('OO'):
                assert edges[cent + 1] == cent_high
                if integrated:
                    activity = get(source, 'centrality')
                    first = activity.FindFixBin(0.)
                    last = activity.FindFixBin(math.nextafter(100., 0.))
                    close(activity.Integral(0, first - 1), 0., 'integrated negative centrality')
                    close(activity.Integral(last + 1, activity.GetNbinsX() + 1), 0., 'integrated overflow')
                close(get(root, sample + '/source_centrality_low').GetVal(), edges[cent], 'stored source centrality low')
                close(get(root, sample + '/source_centrality_high').GetVal(), edges[cent + 1], 'stored source centrality high')
                close(get(root, sample + '/centrality_low').GetVal(), cent_low, sample + '/centrality_low')
                close(get(root, sample + '/centrality_high').GetVal(), cent_high, sample + '/centrality_high')
            track = vector(source, 'TrackPtBinEdgesEEC').index(2.)
            for key, value in [('jet_index', jet), ('centrality_index', cent), ('track_index', track)]:
                close(get(root, sample + '/' + key).GetVal(), value, sample + '/' + key)
            raw = root.GetDirectory(sample + '/raw')
            expected = {}
            paths = root.GetDirectory(sample + '/source_histogram_paths')
            for key in paths.GetListOfKeys():
                name = key.GetName()
                path = paths.Get(name).GetTitle()
                assert f'_C{cent}T{track}J{jet}' in path
                h = get(source, path)
                expected[name] = [(h.GetBinContent(b), h.GetBinError(b)**2) for b in range(h.GetNcells())]
            for method in ['mix', 'perp']:
                terms = [expected[method + '_' + term] for term in ['JC1', 'JC2', 'C1C1', 'C2C2', 'C1C2']]
                coefficients = [0.5, 0.5, 0.5, 0.5, -1.]
                background = [(sum(c * term[b][0] for c, term in zip(coefficients, terms)),
                               sum(c*c * term[b][1] for c, term in zip(coefficients, terms)))
                              for b in range(len(expected['T']))]
                expected['B' + method] = background
                expected['S' + method] = [(t[0]-b[0], t[1]+b[1]) for t, b in zip(expected['T'], background)]
            if sample == 'OO_MC':
                expected['Btrue'] = [(p[0]+h[0], p[1]+h[1]) for p, h in zip(expected['PH'], expected['HH'])]
            total = raw.Get('T')
            first, last = total.FindBin(0.0081), total.FindBin(0.3899)
            total_area = sum(expected['T'][b][0]*total.GetBinWidth(b) for b in range(first, last+1))
            for level in ['raw', 'common_total_area', 'unit_signal_area']:
                folder = root.GetDirectory(sample + '/' + level)
                for key in folder.GetListOfKeys():
                    name = key.GetName()
                    h = folder.Get(name)
                    scale = 1. if level == 'raw' else total_area
                    if level == 'unit_signal_area':
                        scale = sum(expected[name][b][0]*h.GetBinWidth(b) for b in range(first, last+1))
                    for b, (value, variance) in enumerate(expected[name]):
                        close(h.GetBinContent(b), value/scale, f'{sample}/{level}/{name}/{b}/content')
                        close(h.GetBinError(b), math.sqrt(variance)/scale, f'{sample}/{level}/{name}/{b}/error')
            details['samples'][sample] = {'jet_index': jet, 'centrality_index': cent, 'track_index': track,
                                          'raw_histograms_checked': len(expected)}
            source.Close()
        groups = {}
        with (directory / 'ratio_bins.csv').open() as stream:
            for row in csv.DictReader(stream):
                groups.setdefault((row['figure'], row['ratio']), []).append(row)
        expected_ratios = {('OO_MC_signal_closure', key + '_over_PP') for key in ['Smix', 'Sperp']}
        expected_ratios |= {('OO_MC_background_closure', key + '_over_Btrue') for key in ['Bmix', 'Bperp']}
        assert set(groups) == expected_ratios
        for (figure, name), rows in groups.items():
            graph = get(root, f'ratios/{figure}/{name}')
            rho = 1.
            close(get(root, f'ratios/{figure}/{name}_rho').GetVal(), rho, name + '/rho')
            point = 0
            a_key, b_key = name.split('_over_')
            a_path, b_path = ['OO_MC/common_total_area/' + key for key in [a_key, b_key]]
            numerator, denominator = get(root, a_path), get(root, b_path)
            for row in rows:
                a, sa, b, sb = [float(row[k]) for k in ['numerator', 'numerator_error', 'denominator', 'denominator_error']]
                close(float(row['rho']), rho, name + '/csv_rho')
                bin_index = int(row['bin'])
                for value, expected, label in [(a, numerator.GetBinContent(bin_index), 'numerator'),
                                               (sa, numerator.GetBinError(bin_index), 'numerator_error'),
                                               (b, denominator.GetBinContent(bin_index), 'denominator'),
                                               (sb, denominator.GetBinError(bin_index), 'denominator_error')]:
                    close(value, expected, name + '/input_' + label)
                if b <= 0:
                    assert row['status'] == 'masked_nonpositive_denominator'
                    continue
                assert row['status'] == 'valid'
                value = a/b
                error = abs(sa-value*sb)/b
                close(float(row['value']), value, name + '/csv_value')
                close(float(row['error']), error, name + '/csv_error')
                close(graph.GetPointX(point), float(row['x']), name + '/graph_x')
                close(graph.GetPointY(point), value, name + '/graph_value')
                close(graph.GetErrorY(point), error, name + '/graph_error')
                point += 1
            assert graph.GetN() == point
            details['ratios'][figure + '/' + name] = {'rho': rho, 'points': point}
        with (directory / 'run_manifest.csv').open() as stream:
            manifest = list(csv.DictReader(stream))
        assert len(manifest) == 2 and {row['figure'] for row in manifest} == FIGURES
        for row in manifest:
            canvas = get(root, 'canvases/' + row['figure'])
            pads = [p for p in canvas.GetListOfPrimitives() if p.InheritsFrom('TPad')]
            assert len(pads) == 2
            assert pads[0].GetLogx() and pads[1].GetLogx()
            assert not pads[0].GetGridy() and pads[1].GetGridy()
            pdf = directory / (row['figure'] + '.pdf')
            assert pdf.read_bytes().startswith(b'%PDF')
            text = subprocess.check_output(['pdftotext', str(pdf), '-'], text=True)
            assert f'{low} < jet' in text and f'< {high} GeV' in text, pdf
            assert 'GenGen' not in text, pdf
            assert re.search(rf'{cent_low}\s*[-−–]\s*{cent_high}\s*%', text), pdf
            assert not re.search(r'\bdata\b', text, re.IGNORECASE), pdf
            if row['figure'] == 'OO_MC_signal_closure':
                assert all(label in text for label in ['True signal', 'Mixed cone subtracted', 'Perpendicular subtracted'])
            if row['figure'] == 'OO_MC_background_closure':
                assert all(label in text for label in ['True background', 'Mixed cone', 'Perpendicular cone'])
            details['figures'] += 1
        root.Close()
        result['bins'][f'centrality{cent_low}to{cent_high}/jet{low}to{high}'] = details
    (output / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    return result


def remove_legacy_data_outputs(output):
    obsolete_figures = {
        'OO_data_background_methods', 'OO_data_signal_extraction',
        'ppRef_data_background_methods', 'ppRef_data_signal_extraction',
        'OO_over_ppRef_signal_shapes', 'OO_over_ppRef_unsubtracted_shapes',
        'OO_ppRef_EEC_all_methods', 'OO_data_vs_OO_MC_background_methods',
    }
    removed = 0
    for *_, directory in configurations(output):
        for name in obsolete_figures:
            path = directory / (name + '.pdf')
            if path.exists():
                path.unlink()
                removed += 1
    for low, high in JET_BINS:
        (output / 'logs' / f'jet{low}to{high}.log').unlink(missing_ok=True)
    (output / 'ratio_edge_validation.json').unlink(missing_ok=True)
    return removed


def validate_combined_pdfs(output):
    def check(path, pages):
        info = subprocess.check_output(['pdfinfo', str(path)], text=True)
        assert re.search(rf'^Pages:\s+{pages}\s*$', info, re.MULTILINE), path
        text = subprocess.check_output(['pdftotext', str(path), '-'], text=True)
        assert not re.search(r'\bdata\b|GenGen', text, re.IGNORECASE), path
    for *_, directory in configurations(output):
        assert {path.stem for path in directory.glob('*.pdf')} == FIGURES | {'all_comparisons'}
        check(directory / 'all_comparisons.pdf', 2)
    for low, high in CENTRALITY_BINS:
        directory = centrality_directory(output, low, high)
        for name in ['all_jet_bins.pdf', 'MC_closure_all_jet_bins.pdf']:
            check(directory / name, 6)
    for name in ['all_centralities.pdf', 'MC_closure_all_centralities.pdf']:
        check(output / name, 2 * len(JET_BINS) * len(CENTRALITY_BINS))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study', type=Path, default=Path('figures/OO_ppRef_background_20261108'))
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    study = args.study.resolve()
    output = (args.output or study / 'jussi_style').resolve()
    output.mkdir(parents=True, exist_ok=True)
    (output / 'logs').mkdir(exist_ok=True)
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    inputs = {sample: {'path': str(study / 'projected' / filename),
                       'sha256': sha256(study / 'projected' / filename)} for sample, filename in SAMPLES.items()}
    metadata = {'status': 'IN_PROGRESS', 'created_utc': datetime.now(timezone.utc).isoformat(),
                'jet_pt_bins_GeV': JET_BINS, 'track_pt_min_GeV': 2, 'OO_centrality_bins_percent': CENTRALITY_BINS,
                'weight_exponent': 1, 'inputs': inputs, 'ROOT_version': ROOT.gROOT.GetVersion(),
                'sources': {path: sha256(path) for path in SOURCES},
                'ratio_uncertainties': {'same_sample_rho': 1,
                    'formula': 'variance=(sa^2+r^2*sb^2-2*r*rho*sa*sb)/b^2; r=a/b',
                    'assumption': 'rho=1 is an approximation, not a measured covariance',
                    'component_errors': 'Existing independent linear-term errors; normalizations treated as fixed'},
                'normalization': 'All MC closure components use the same total-area scale',
                'style_source': 'Jussi split canvas with user reference colors, markers, and solid lines',
                'histogram_style': {'truth': 'black filled circle', 'mixed': 'red open square',
                    'perpendicular': 'blue open cross', 'line_style': 'solid', 'line_width': 2, 'marker_size': 0.85}}
    projection_report = study / 'logs' / 'project_OO_MC_GenGen_integrated.json'
    if projection_report.exists():
        metadata['integrated_projection'] = json.loads(projection_report.read_text())
        assert metadata['integrated_projection']['output_sha256'] == inputs['OO_MC_integrated']['sha256']
    (output / 'provenance.json').write_text(json.dumps(metadata, indent=2) + '\n')
    for cent_low, cent_high, low, high, directory in configurations(output):
        values = [inputs[input_sample(cent_low, cent_high)]['path'], str(directory), low, high, 1, cent_low, cent_high]
        macro = 'plotting/plotOOppJussiComparison.C(' + ','.join(json.dumps(v) for v in values) + ')'
        log = output / 'logs' / f'centrality{cent_low}to{cent_high}_jet{low}to{high}.log'
        with log.open('w') as stream:
            subprocess.run(['root', '-l', '-b', '-q', macro], stdout=stream, stderr=subprocess.STDOUT, check=True)
        print(f'Rendered OO {cent_low}-{cent_high}%, jet {low}-{high} GeV', flush=True)
    checks = validate(study, output)
    for item in inputs.values():
        assert sha256(item['path']) == item['sha256'], 'Input changed during plotting'
    centrality_atlases, closure_atlases = [], []
    for cent_low, cent_high in CENTRALITY_BINS:
        directory = centrality_directory(output, cent_low, cent_high)
        all_pages = [directory / f'jet{low}to{high}' / 'all_comparisons.pdf' for low, high in JET_BINS]
        closures = [directory / f'jet{low}to{high}' / f'OO_MC_{kind}_closure.pdf'
                    for low, high in JET_BINS for kind in ['signal', 'background']]
        for files, name in [(all_pages, 'all_jet_bins.pdf'), (closures, 'MC_closure_all_jet_bins.pdf')]:
            subprocess.run(['pdfunite', *map(str, files), str(directory / name)], check=True)
        centrality_atlases.append(directory / 'all_jet_bins.pdf')
        closure_atlases.append(directory / 'MC_closure_all_jet_bins.pdf')
    for files, name in [(centrality_atlases, 'all_centralities.pdf'), (closure_atlases, 'MC_closure_all_centralities.pdf')]:
        subprocess.run(['pdfunite', *map(str, files), str(output / name)], check=True)
    snapshot = output / 'source_snapshot'
    snapshot.mkdir(exist_ok=True)
    for path in SOURCES:
        if not path.endswith('.so'):
            shutil.copy2(path, snapshot / Path(path).name)
    removed = remove_legacy_data_outputs(output)
    validate_combined_pdfs(output)
    metadata['status'] = 'COMPLETE'
    metadata['figure_count'] = 2 * len(JET_BINS) * len(CENTRALITY_BINS)
    metadata['scope'] = 'MC only'
    metadata['selections'] = [{'OO_centrality_percent': [c0, c1], 'jet_pt_GeV': [j0, j1],
                               'directory': str(directory.relative_to(output))}
                              for c0, c1, j0, j1, directory in configurations(output)]
    metadata['display_labels'] = 'Pythia+Hijing OO 5.36 TeV; track p_T > 2 GeV; n = 1; GenGen omitted from legends'
    metadata['numeric_checks'] = checks['numeric_checks']
    metadata['finished_utc'] = datetime.now(timezone.utc).isoformat()
    (output / 'provenance.json').write_text(json.dumps(metadata, indent=2) + '\n')
    (output / 'REPORT.txt').write_text(
        'Jussi-style OO MC closure study\n\n'
        'all_centralities.pdf: 24 MC closure plots, covering three split centrality bins plus 0-100%, and three jet bins.\n'
        'MC_closure_all_centralities.pdf: 24 signal/background MC closure plots.\n'
        'all_jet_bins.pdf and MC_closure_all_jet_bins.pdf: 6 MC plots for the original 0-30% centrality.\n'
        'centrality30to50/, centrality50to90/, centrality0to100/: additional classes, each with its own combined PDFs.\n'
        'The 0-100% class uses the separately projected integrated MC production; stored [-1,100] has no negative-centrality events.\n'
        'Labels: Pythia+Hijing OO 5.36 TeV; track p_T > 2 GeV; n = 1. GenGen is omitted from legends.\n'
        'Style: black filled circles (truth), red open squares (mixed cone), blue open crosses (perpendicular); solid lines.\n'
        'Selections: jet pT 40-80, 80-120, 120-160 GeV; track pT >2 GeV; OO 0-30%, 30-50%, 50-90%, 0-100%; n=1.\n'
        'MC closure ratios assume rho=1.\n'
        'The assumed correlation is not a measured covariance. Component errors and normalization match the original study.\n'
        'Background labels describe estimates; signal labels describe the subtracted signals.\n'
        f"Independent validation: {checks['numeric_checks']} numerical checks passed.\n\n"
        'Reproduce from repository root:\n'
        f"  {study / 'run_in_cmssw.sh'} python3 plotting/projectOOIntegratedBackground.py --study {study}\n"
        f"  {study / 'run_in_cmssw.sh'} python3 plotting/runOOppJussiComparison.py --study {study} --output /path/to/output\n")
    print(f'Removed {removed} legacy data-related PDFs', flush=True)
    print(f"PASS: {metadata['figure_count']} figures; {checks['numeric_checks']} numerical checks; {output}", flush=True)


if __name__ == '__main__':
    main()
