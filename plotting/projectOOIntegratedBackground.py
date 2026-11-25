#!/usr/bin/env python3
"""Project integrated OO cone input and validate the established projection/stabilization.

Run from the repository root through figures/OO_ppRef_background_20261108/run_in_cmssw.sh.
"""
import argparse
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import ROOT
from runOOppJussiComparison import get, opened, sha256, vector, JET_BINS


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study', type=Path, default=Path('figures/OO_ppRef_background_20261108'))
    parser.add_argument('--input', type=Path, default=Path('/eos/user/j/jvelazqu/HIN/eec-outputs/OOMC/GenGen_R04_Run3_NH_20261029_integrated/merged_eecAnalysis_OOMC_GenGen.root'))
    args = parser.parse_args()
    study, source_path = args.study.resolve(), args.input.resolve()
    output = study / 'projected' / 'OO_MC_GenGen_integrated_n1.root'
    output.parent.mkdir(parents=True, exist_ok=True)
    (study / 'logs').mkdir(exist_ok=True)
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    source = opened(source_path)
    assert vector(source, 'CentralityBinEdges') == [-1., 100.]
    assert vector(source, 'DataType') == [10.] and vector(source, 'McCorrelationType') == [3.]
    activity = get(source, 'centrality')
    assert activity.Integral(0, activity.FindFixBin(0.) - 1) == 0.
    assert activity.Integral(activity.FindFixBin(math.nextafter(100., 0.)) + 1, activity.GetNbinsX() + 1) == 0.
    paths = ['plotting/projectOOIntegratedBackground.py', 'plotting/runOOppJussiComparison.py',
             'plotting/projectEEChistograms.C', 'plotting/EECHistogramManager.cxx',
             'plotting/EECHistogramManager.h', 'plotting/EECCard.cxx', 'plotting/EECCard.h',
             'plotting/DrawingClasses.so']
    metadata = {'input': str(source_path), 'input_sha256': sha256(source_path),
                'sources': {p: sha256(p) for p in paths},
                'started_utc': datetime.now(timezone.utc).isoformat(),
                'stored_centrality_edges': [-1, 100], 'physical_centrality_percent': [0, 100],
                'weight_exponent': 1, 'histogram_selection': 259,
                'background_stabilization': 'Standard LoadHistograms convention, matching existing split plots: mixed C1C1/C1C2/C2C2 use the all-jet-pT shape scaled to each jet-bin integral over FindBin(0.008)..FindBin(0.39). Perpendicular terms are unstabilized.',
                'ROOT_version': ROOT.gROOT.GetVersion()}
    with tempfile.NamedTemporaryFile(dir=output.parent, suffix='.root', delete=False) as tmp:
        temporary = Path(tmp.name)
    temporary.unlink()
    expression = 'plotting/projectEEChistograms.C(' + ','.join(json.dumps(v) for v in [str(source_path), str(temporary), 259, 1]) + ')'
    metadata['command'] = ['root', '-l', '-b', '-q', expression]
    with (study / 'logs' / 'project_OO_MC_GenGen_integrated.log').open('w') as stream:
        subprocess.run(metadata['command'], check=True, stdout=stream, stderr=subprocess.STDOUT)
    projected = opened(temporary)
    assert vector(projected, 'CentralityBinEdges') == [-1., 100.]
    assert vector(projected, 'WeightExponent') == [1.]
    sparse = get(source, 'energyEnergyCorrelator')
    names = ['SignalConePair', 'SignalReflectedConePair', 'ReflectedConePair', 'SignalMixedConePair',
             'MixedConePair', 'SignalSecondMixedConePair', 'MixedMixedConePair', 'SecondMixedConePair',
             'SignalPerpendicularConePair', 'PerpendicularConePair', 'SignalSecondPerpendicularConePair',
             'PerpendicularPerpendicularConePair', 'SecondPerpendicularConePair']
    track = vector(source, 'TrackPtBinEdgesEEC').index(2.)
    weight = vector(source, 'WeightExponent').index(1.) + 1
    checks = 0
    histograms = 0
    for low, high in JET_BINS:
        jet = vector(source, 'JetPtBinEdgesEEC').index(float(low))
        for pair in [0, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]:
            for subevent in ([-1, 0, 1, 3] if pair == 0 else [-1]):
                for i in range(sparse.GetNdimensions()):
                    sparse.GetAxis(i).SetRange(0, 0)
                sparse.GetAxis(1).SetRange(jet + 1, jet + 1)
                sparse.GetAxis(2).SetRange(track + 1, sparse.GetAxis(2).GetNbins() + 1)
                sparse.GetAxis(3).SetRange(1, 1)
                sparse.GetAxis(4).SetRange(pair + 1, pair + 1)
                sparse.GetAxis(6).SetRange(weight, weight)
                if subevent >= 0:
                    sparse.GetAxis(5).SetRange(subevent + 1, 3 if subevent == 1 else subevent + 1)
                expected = sparse.Projection(0, 'E')
                expected.SetDirectory(0)
                expected.Scale(1., 'width')
                if pair in [4, 6, 7] and subevent == -1:
                    first, last = expected.FindBin(.008), expected.FindBin(.39)
                    target = expected.Integral(first, last, 'width')
                    if target > 0:
                        sparse.GetAxis(1).SetRange(0, 0)
                        inclusive = sparse.Projection(0, 'E')
                        inclusive.SetDirectory(0)
                        inclusive.Scale(1., 'width')
                        inclusive.Scale(target / inclusive.Integral(first, last, 'width'))
                        expected = inclusive
                name = f'energyEnergyCorrelator/{names[pair]}/energyEnergyCorrelator{names[pair]}_C0T{track}J{jet}'
                if subevent >= 0:
                    name += f'S{subevent}'
                actual = get(projected, name)
                assert actual.GetNcells() == expected.GetNcells()
                for b in range(actual.GetNcells()):
                    for a, e in [(actual.GetBinContent(b), expected.GetBinContent(b)),
                                 (actual.GetBinError(b), expected.GetBinError(b))]:
                        assert math.isfinite(a) and math.isclose(a, e, rel_tol=2e-10, abs_tol=1e-10), (name, b, a, e)
                        checks += 1
                histograms += 1
    projected.Close()
    source.Close()
    assert sha256(source_path) == metadata['input_sha256']
    # Finish ROOT updates in a child process before hashing the closed output.
    annotation_code = '''import ROOT, sys
f = ROOT.TFile.Open(sys.argv[1], 'UPDATE')
assert f and not f.IsZombie()
f.cd('JCard')
for key, value in zip(['ProjectionGitHash', 'ProjectionMacroSha256', 'RawInputSha256'], sys.argv[2:]):
    ROOT.TObjString(value).Write(key, ROOT.TObject.kOverwrite)
f.Close()
'''
    subprocess.run([sys.executable, '-c', annotation_code, str(temporary),
                    subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip(),
                    metadata['sources']['plotting/projectEEChistograms.C'], metadata['input_sha256']], check=True)
    temporary.replace(output)
    metadata.update(status='PASS', output=str(output), output_sha256=sha256(output),
                    numeric_checks=checks, histograms_checked=histograms,
                    finished_utc=datetime.now(timezone.utc).isoformat())
    (study / 'logs' / 'project_OO_MC_GenGen_integrated.json').write_text(json.dumps(metadata, indent=2) + '\n')
    snapshot = study / 'source_snapshot' / 'integrated_projection'
    snapshot.mkdir(parents=True, exist_ok=True)
    for path in paths:
        if not path.endswith('.so'):
            shutil.copy2(path, snapshot / Path(path).name)
    print(f'PASS: {histograms} projected/stabilized histograms, {checks} numerical checks; {output}', flush=True)


if __name__ == '__main__':
    main()
