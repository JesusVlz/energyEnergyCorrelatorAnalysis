#!/usr/bin/env python3
"""Display every stored jet bin from an existing, completed full-sample scan.

Uses the frozen scan's study_math functions and full unfolding vectors. Never
reruns a solver or relaxes a support/covariance gate. Unsupported bins are listed.
"""
import argparse
from array import array
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analysis', type=Path, required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    analysis, work = args.analysis.resolve(), args.work.resolve()
    status = json.loads((work/'closure_status.json').read_text())
    if not status['status'].startswith('FULL_SAMPLE_SCAN_'):
        raise ValueError('Requires completed full-sample workflow')
    sys.path.insert(0, str(analysis/'validation/run3Unfolding'))
    import numpy as np
    import ROOT
    from study_math import normalization_bins, normalize, summarize_scan
    ROOT.gROOT.SetBatch(True)
    source = json.loads((work/'channels.json').read_text())
    statuses = {row['channel']: row for row in status['channels']}
    edges = [5, 10, 20, 30, 40, 80, 120, 160, 200, 300, 500, 5020]
    output = work/'all_bin_figures'
    output.mkdir(exist_ok=False)
    inventory = []
    for channel in source['channels']:
        cid = channel['id']
        dest = output/cid
        dest.mkdir()
        scan = work/'scan_results'/cid
        completed = scan/'unfolding_scan.root'
        data = None
        if completed.exists():
            with np.load(scan/'plot_data.npz') as stored:
                data = {key: stored[key] for key in stored.files}
            if not np.array_equal(data['jets'], edges):
                raise ValueError('Unexpected stored jet edges')
        for j, (low, high) in enumerate(zip(edges, edges[1:])):
            record = dict(channel=cid, jet_index=j, jet_low=low, jet_high=high,
                          role='REPORTING' if 1 <= j <= 6 else 'MIGRATION_SUPPORT',
                          status='NOT_AVAILABLE', reason='', plots=[])
            inventory.append(record)
            if data is None:
                record['reason'] = statuses[cid]['reason']
                continue
            # Reported bins reuse the original serialized objects exactly.
            serialized = completed
            try:
                if not 1 <= j <= 6:
                    dr = data['dr']; n = len(dr)-1
                    norm, _ = normalization_bins(dr, source['delta_r_region'])
                    sl = slice(j*n, (j+1)*n)
                    # Explicitly retain the original reported-bin support gate.
                    for held in (0, 1):
                        # K_0 trains A and truth_0 validates B (and vice versa).
                        training = held
                        ids = j*n+np.flatnonzero(norm)
                        if (data[f'measured_{1-held}'][ids].sum() <= 0 or
                                data[f'truth_{1-held}'][ids].sum() <= 0):
                            raise ValueError('No training support in this stored jet bin')
                        if np.any((data[f'truth_{held}'][ids] > 0) &
                                  (data[f'K_{training}'][:, ids].sum(axis=0) <= 0)):
                            raise ValueError('Truth bins have zero trained efficiency')
                    rows, candidate = summarize_scan(data, data['jets'], dr,
                                                    source['delta_r_region'], [(low, high)])
                    serialized = dest/f'display_{low}_{high}.root'
                    root_file = ROOT.TFile(str(serialized), 'RECREATE')
                    try:
                        def shape(name, values, covariance):
                            density, vcov, _ = normalize(values, covariance, np.diff(dr), norm)
                            h = ROOT.TH1D(name, name, n, array('d', dr))
                            h.SetDirectory(0)
                            for b in range(n):
                                width = float(dr[b+1]-dr[b])
                                h.SetBinContent(b+1, float(density[b])*width)
                                h.SetBinError(b+1, float(np.sqrt(max(0., vcov[b, b])))*width)
                            h.Write()
                        for s in (0, 1):
                            shape(f'eec_truth_split{s+1}_jet{j}', data[f'truth_{s}'][sl],
                                  np.diag(data[f'truth_var_{s}'][sl]))
                            shape(f'eec_measured_split{s+1}_jet{j}', data[f'measured_{s}'][sl],
                                  data[f'measured_cov_{s}'][sl, sl])
                            chi = ROOT.TGraph(); chi.SetName(f'chi2_split{s+1}_jet{j}')
                            for row in rows:
                                if row['split'] == s+1:
                                    chi.SetPoint(chi.GetN(), row['iteration'], row['chi2'])
                            chi.Write()
                            for k in range(1, 21):
                                shape(f'eec_unfolded_split{s+1}_k{k}_jet{j}', data[f'u_{s}_{k}'][sl],
                                      data[f'cov_{s}_{k}'][sl, sl])
                                graph = ROOT.TGraphErrors()
                                graph.SetName(f'ratio_split{s+1}_k{k}_jet{j}')
                                ratios, errors = data[f'ratio_{s}_{k}_{j}'], data[f'error_{s}_{k}_{j}']
                                for b in range(n):
                                    if np.isfinite(ratios[b]) and np.isfinite(errors[b]):
                                        p = graph.GetN()
                                        graph.SetPoint(p, float((dr[b]+dr[b+1])/2), float(ratios[b]))
                                        graph.SetPointError(p, float((dr[b+1]-dr[b])/2), float(errors[b]))
                                graph.Write()
                        ROOT.TObjString(json.dumps(dict(source_sha256=digest(completed),
                            qualification='DIAGNOSTIC_ONLY', candidate=candidate))).Write('DisplayProvenance')
                    finally:
                        root_file.Close()
                label = cid.replace('_', ' ')+('; Jet ID off' if channel['system'] == 'pp' else '')
                for macro, stem in [('plotRun3IterationClosure', 'ratios_chi2'),
                                    ('plotRun3EECIterationSpectra', 'spectra')]:
                    target = dest/f'{stem}_{low}_{high}'
                    expression = 'plotting/'+macro+'.C('+','.join(map(json.dumps,
                        [str(serialized), str(target), label, j, low, high]))+')'
                    with target.with_suffix('.log').open('w') as log:
                        subprocess.run(['root', '-l', '-b', '-q', '-e',
                            'gSystem->Load('+json.dumps(str(work/'standardManager.so'))+
                            ');gSystem->Load("libRooUnfold");', expression], cwd=analysis,
                            stdout=log, stderr=subprocess.STDOUT, check=True)
                    record['plots'].extend(str(p.relative_to(output)) for p in sorted(dest.glob(target.name+'*.png')))
                record.update(status='DISPLAYED_DIAGNOSTIC_ONLY', source_sha256=digest(completed))
            except (ValueError, subprocess.CalledProcessError) as error:
                record.update(status='UNSUPPORTED_OR_DISPLAY_FAILED', reason=str(error))
    (output/'coverage.json').write_text(json.dumps(dict(config=status['config'],
        source_status=status['status'], tool_sha256=digest(__file__),
        frozen_study_math_sha256=digest(analysis/'validation/run3Unfolding/study_math.py'),
        qualification='DIAGNOSTIC_ONLY; no joint closure covariance; no iteration frozen',
        bins=inventory), indent=2)+'\n')
    with (output/'coverage.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=['channel', 'jet_index', 'jet_low',
            'jet_high', 'role', 'status', 'reason'], extrasaction='ignore')
        writer.writeheader(); writer.writerows(inventory)
    print(json.dumps(dict(config=status['config'], intervals=len(inventory),
                          displayed=sum(r['status']=='DISPLAYED_DIAGNOSTIC_ONLY' for r in inventory))))


if __name__ == '__main__':
    main()
