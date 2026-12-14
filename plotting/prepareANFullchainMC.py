#!/usr/bin/env python3
"""Receipt-bound native A/B MC projection for AN7E/7F preparation.

--smoke uses the four audited job00000 outputs (108000 raw events total), never
forests. Full mode accepts an explicit source manifest with four records:
{"schema_version":1,"scope":"FULL_STATISTICS_RAW_MC",
 "records":[{"kind":"RecoReco","fold":"A","file":"...root",
 "sha256":"...","raw_events":49833985,"source_files":817,
 "evidence_file":"...json","source_inventory_sha256":"..."}, ... RecoReco B, GenGen A/B ...]}.

Full mode requires identical exposure in matching folds and a pinned existing
merge receipt. Output remains projected MC, not corrected-signal closure.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[1]


def need(ok, why):
    if not ok:
        raise ValueError(why)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def save(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def vector(f, name):
    v = f.Get('JCard/' + name)
    need(bool(v), 'Missing card ' + name)
    return [float(v.GetMatrixArray()[i]) for i in range(v.GetNrows())]


def array(h):
    return np.frombuffer(h.GetArray(), dtype=np.float64, count=h.GetNcells()).copy()


def checks(ROOT, source_path, output_path, power, expected):
    source, out = [ROOT.TFile.Open(str(p)) for p in (source_path, output_path)]
    need(source and out and not source.IsZombie() and not out.IsZombie(), 'Unreadable verification file')
    need(vector(out, 'WeightExponent') == [float(power)], 'Projected power differs')
    need(float(out.Get('nEvents').GetBinContent(1)) == expected['raw_events'], 'Exposure differs')
    eec = source.Get('energyEnergyCorrelator')
    tracks, powers = vector(source, 'TrackPtBinEdgesEEC'), vector(source, 'WeightExponent')
    power_bin = powers.index(float(power)) + 1
    names = ['SignalConePair', 'SignalReflectedConePair', 'ReflectedConePair', 'SignalMixedConePair', 'MixedConePair', 'SignalSecondMixedConePair', 'MixedMixedConePair', 'SecondMixedConePair', 'SignalPerpendicularConePair', 'PerpendicularConePair', 'SignalSecondPerpendicularConePair', 'PerpendicularPerpendicularConePair', 'SecondPerpendicularConePair']
    counts = {'raw_histograms': 0, 'stabilized_histograms': 0, 'cells_and_errors': 0, 'covariance_cells': 0, 'threshold_resolved_covariance_cells': 0, 'flattened_histograms': 0}
    is_reco = expected['kind'] == 'RecoReco'
    def project(c, t, p, j, sub):
        for a in range(eec.GetNdimensions()):
            eec.GetAxis(a).SetRange(0, 0)
        for axis, low, high in [(2, t + 1, eec.GetAxis(2).GetNbins() + 1), (3, c + 1, c + 1), (4, p + 1, p + 1), (6, power_bin, power_bin)]:
            eec.GetAxis(axis).SetRange(low, high)
        if j >= 0:
            eec.GetAxis(1).SetRange(j + 1, j + 1)
        if sub >= 0:
            eec.GetAxis(5).SetRange(2 if sub in (1, 2) and p != 1 else sub + 1, 3 if sub in (1, 2) and p != 1 else sub + 1)
        h = eec.Projection(0, 'E')
        h.SetDirectory(0)
        h.Scale(1., 'width')
        return h
    def compare(actual, expected_hist, label):
        need(bool(actual), 'Missing projected object ' + label)
        need(actual.GetNcells() == expected_hist.GetNcells(), 'Cell count differs ' + label)
        a, b = array(actual), array(expected_hist)
        need(np.isfinite(a).all() and np.allclose(a, b, rtol=2e-11, atol=1e-10), 'Projection contents differ ' + label)
        ea = np.array([actual.GetBinError(i) for i in range(actual.GetNcells())])
        eb = np.array([expected_hist.GetBinError(i) for i in range(expected_hist.GetNcells())])
        need(np.allclose(ea, eb, rtol=2e-11, atol=1e-10), 'Projection errors differ ' + label)
        counts['cells_and_errors'] += 2 * actual.GetNcells()
    for c in (1, 2, 3):
        for threshold in (2., 2.5, 3.):
            t = tracks.index(threshold)
            pairs = range(13) if is_reco else (0,)
            for pair in pairs:
                for sub in ((-1,) if is_reco else (-1, 0, 1, 2, 3)):
                    inclusive = project(c, t, pair, -1, sub)
                    for j in (3, 4, 5):
                        h = project(c, t, pair, j, sub)
                        name = f'energyEnergyCorrelator{names[pair]}_C{c}T{t}J{j}' + (f'S{sub}' if sub >= 0 else '')
                        suffix = names[pair] + '/' + name
                        compare(out.Get('rawEnergyEnergyCorrelator/' + suffix), h, 'raw/' + suffix)
                        counts['raw_histograms'] += 1
                        if is_reco and pair in (2, 4, 6, 7):
                            low, high = h.FindBin(.008), h.FindBin(.39)
                            target = h.Integral(low, high, 'width')
                            if target > 0:
                                h = inclusive.Clone()
                                h.SetDirectory(0)
                                h.Scale(target / h.Integral(low, high, 'width'))
                        compare(out.Get('energyEnergyCorrelator/' + suffix), h, suffix)
                        counts['stabilized_histograms'] += 1
            flat = out.Get(f'jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_C{c}T{t}')
            need(bool(flat) and flat.GetNbinsX() == 320, 'Missing reconstructed inclusive count marginal')
            for j in range(10):
                h = out.Get(f'rawEnergyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C{c}T{t}J{j}')
                for b in range(1, 33):
                    need(np.isclose(flat.GetBinContent(j * 32 + b), h.GetBinContent(b) * h.GetBinWidth(b), rtol=2e-12, atol=1e-10), 'Flattened marginal differs')
            counts['flattened_histograms'] += 1
            cov = source.Get('jetPtUnfoldingCovariance')
            for a in range(cov.GetNdimensions()):
                cov.GetAxis(a).SetRange(0, 0)
            for axis, low, high in [(2, t + 1, cov.GetAxis(2).GetNbins() + 1), (3, c + 1, c + 1), (4, power_bin, power_bin)]:
                cov.GetAxis(axis).SetRange(low, high)
            reference = cov.Projection(1, 0, 'E')
            reference.SetDirectory(0)
            actual = out.Get(f'jetPtUnfoldingCovariance/jetPtUnfoldingCovariance_C{c}T{t}')
            need(bool(actual) and np.array_equal(array(reference), array(actual)), 'Inclusive covariance count projection differs')
            counts['covariance_cells'] += actual.GetNcells()
            cov.GetAxis(2).SetRange(t + 1, t + 1)
            exact = cov.Projection(1, 0, 'E')
            exact.SetDirectory(0)
            actual_exact = out.Get(f'jetPtUnfoldingCovarianceThresholdResolved/jetPtUnfoldingCovarianceThresholdResolved_C{c}T{t}')
            need(bool(actual_exact) and np.array_equal(array(exact), array(actual_exact)), 'Threshold-resolved covariance differs')
            counts['threshold_resolved_covariance_cells'] += actual_exact.GetNcells()
    source.Close()
    out.Close()
    return counts


def inputs(args):
    if args.smoke:
        audit = REPO / 'projected/AN_sections_20261201/source_review/mc_inputs.json'
        data = json.loads(audit.read_text())
        records = []
        for x in data['sample_compact_roots_checked_this_review']:
            records.append(dict(kind='RecoReco' if 'Nominal' in x['campaign'] else 'GenGen', fold=x['fold'], file=x['path'], sha256=x['actual_sha256'], raw_events=x['source_event_counts'][x['fold']], source_files=1, evidence_file=x['receipt']))
        return dict(schema_version=1, scope='PARTIAL_SMOKE_JOB00000_108000_RAW_EVENTS_NOT_FULL_STATISTICS', records=records, source_audit=str(audit), source_audit_sha256=sha(audit))
    return json.loads(args.input_manifest.read_text())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument('--smoke', action='store_true')
    g.add_argument('--input-manifest', type=Path)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--power', choices=['all', '1', '2'], default='all')
    p.add_argument('--allow-partial', action='store_true', help='Accept only an explicitly PARTIAL_SMOKE input manifest; never marks it full statistics')
    args = p.parse_args()
    manifest = inputs(args)
    need(manifest.get('schema_version') == 1 and bool(manifest.get('scope')), 'Invalid source manifest')
    need(not args.allow_partial or (not args.smoke and manifest['scope'].startswith('PARTIAL_SMOKE')), '--allow-partial requires an explicit PARTIAL_SMOKE source manifest')
    partial = args.smoke or args.allow_partial
    records = manifest.get('records', [])
    need(len(records) == 4 and {(x['kind'], x['fold']) for x in records} == {(k, f) for k in ('RecoReco', 'GenGen') for f in ('A', 'B')}, 'Require exactly RecoReco and GenGen A/B')
    need(not args.output.exists(), 'Use a fresh output directory')
    for x in records:
        file, evidence = Path(x['file']), Path(x['evidence_file'])
        need(file.is_file() and evidence.is_file(), 'Missing explicit source or evidence')
        need(sha(file) == x['sha256'], 'MC source hash differs')
        evidence_sha = sha(evidence)
        need(x.get('evidence_sha256', evidence_sha) == evidence_sha, 'Evidence hash differs')
        x['evidence_sha256'] = evidence_sha
        if not args.smoke:
            proof = json.loads(evidence.read_text())
            need(proof.get('artifact_sha256') == x['sha256'] and proof.get('kind') == x['kind'] and proof.get('fold') == x['fold'], 'Merge evidence does not bind the specified artifact, kind and fold')
            need(proof.get('source_files') == x['source_files'] and proof.get('raw_events') == x['raw_events'], 'Merge evidence exposure differs')
            need(proof.get('inventory_sha256') == x.get('source_inventory_sha256'), 'Merge source inventory differs')
            need(proof.get('status') == ('SMOKE_PASS_NO_PUBLICATION' if partial else 'PASS_SELECTED_NOMINAL'), 'Merge evidence has not passed the requested scope')
        if not partial:
            need(x['source_files'] == 817, 'Full mode requires all 817 source files')
            need(x['raw_events'] == {'A':49833985, 'B':49834015}[x['fold']], 'Full fold exposure differs from the audited physical partition')
    for fold in ('A', 'B'):
        selected = [x for x in records if x['fold'] == fold]
        need(selected[0]['raw_events'] == selected[1]['raw_events'], 'RecoReco and GenGen fold exposures differ')
    if not partial:
        need(sum(x['raw_events'] for x in records if x['kind'] == 'RecoReco') == 99668000, 'Full raw exposure differs from 99668000')
    args.output.mkdir(parents=True)
    (args.output / 'logs').mkdir()
    save(args.output / 'source_manifest.json', manifest)
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    macro = REPO / 'plotting/projectANFullchainMC.C'
    report = dict(status='RUNNING_NATIVE_PROJECTION', scope=manifest['scope'], source_manifest_sha256=sha(args.output / 'source_manifest.json'), implementation_sha256={str(macro.relative_to(REPO)):sha(macro), 'plotting/prepareANFullchainMC.py':sha(__file__)}, products=[], final_corrected_signal=False, no_forests_read=True)
    for row in records:
        for power in (1, 2):
            if args.power not in ('all', str(power)):
                continue
            output = (args.output / row['kind'] / row['fold'] / f'n{power}_processed.root').resolve()
            output.parent.mkdir(parents=True, exist_ok=True)
            log = (args.output / 'logs' / f'{row["kind"]}_{row["fold"]}_n{power}.log').resolve()
            arguments = [row['file'], str(output), power, row['fold'], manifest['scope'], row['sha256'], row['evidence_file']]
            command = ['bash', str(REPO / 'validation/run3Workflow/runRootMacro.sh'), str(macro), 'projectANFullchainMC', json.dumps(arguments), str(output), str(log), str(REPO)]
            with log.with_suffix('.driver.log').open('w') as stream:
                done = subprocess.run(command, cwd=REPO, stdout=stream, stderr=subprocess.STDOUT)
            need(done.returncode == 0, 'Projection failed: ' + str(log))
            validation = checks(ROOT, row['file'], output, power, row)
            report['products'].append(dict(kind=row['kind'], fold=row['fold'], power=power, file=str(output), sha256=sha(output), bytes=output.stat().st_size, raw_events=row['raw_events'], source_files=row['source_files'], validation=validation))
            save(args.output / 'projection_report.json', report)
            print('PROJECTED', row['kind'], row['fold'], power, validation, flush=True)
    report['status'] = 'COMPLETE_NATIVE_MC_PROJECTION_CORRECTIONS_PENDING'
    save(args.output / 'projection_report.json', report)
    print('REPORT', args.output / 'projection_report.json', flush=True)


if __name__ == '__main__':
    main()
