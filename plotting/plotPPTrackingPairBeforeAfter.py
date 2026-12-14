#!/usr/bin/env python3
"""Extract genuine pp common-source correction stages and plot a preliminary diagnostic.

Read only the explicit canonical inventory records. Raw sparse sums are divided
by one native angular width and the same weighted reconstructed-jet exposure.
No one-dimensional pair-map approximation or area normalization is performed.
"""
import argparse
from array import array
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import shutil
import sys
import time

import numpy as np
import ROOT
ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import plotTrackingPairBeforeAfter as style

REPO = Path(__file__).resolve().parents[1]
CONFIGS = {
    'gen': 'ppRef_MC_Nominal_RecoGen_singleOnly',
    'single': 'ppRef_MC_Nominal_RecoReco_singleOnly',
    'pair': 'ppRef_MC_Nominal_RecoReco_preliminaryPairOn',
}
JETS = ((40., 80.), (80., 120.), (120., 160.))
TABLE = 'trackCorrectionTables/pp2024/pair/20261116/Nominal/trackPairEfficiencyCorrection_pp_run3-an751-v6-32dr-lowpt.root'
LIMITATIONS = [
    'Preliminary 20261116 pp pair table; derived with Jet ID OFF and applied here with Jet ID ON.',
    'The current table file SHA is recorded; historical production table bytes were not frozen in the raw outputs.',
    'Partial production: only the common 115 physical source files (35.86M source events) are compared.',
    'Independence from pair-map training is not established; this is a diagnostic, not a holdout qualification.',
    '160–200 GeV is unavailable because the production MaxJetPtCut was 160 GeV.',
    'Ratio errors use independent marginal errors: same-event covariance is unavailable. Map and jet-normalization uncertainties are omitted.',
]


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def open_root(path):
    handle = ROOT.TFile.Open(str(path), 'READ')
    if not handle or handle.IsZombie():
        raise ValueError(f'Cannot read ROOT file: {path}')
    return handle


def reset(sparse):
    for axis in range(sparse.GetNdimensions()):
        sparse.GetAxis(axis).SetRange(0, 0)


def read_hist(hist):
    n = hist.GetNbinsX()
    return (np.array([hist.GetBinContent(i) for i in range(n + 2)], dtype=float),
            np.array([hist.GetBinError(i) ** 2 for i in range(n + 2)], dtype=float))


def project_eec(sparse, power, jet):
    reset(sparse)
    # Same jet; native pT > 2 threshold (bin 4 through overflow); all pp
    # subevents including the underflow populated by this production.
    sparse.GetAxis(1).SetRange(5 + jet, 5 + jet)
    sparse.GetAxis(2).SetRange(4, sparse.GetAxis(2).GetNbins() + 1)
    sparse.GetAxis(3).SetRange(1, 1)
    sparse.GetAxis(4).SetRange(1, 1)
    sparse.GetAxis(6).SetRange(power, power)
    hist = sparse.Projection(0, 'E')
    values, variances = read_hist(hist)
    return values, variances


def jet_spectrum(sparse):
    reset(sparse)
    sparse.GetAxis(4).SetRange(1, 1)
    hist = sparse.Projection(0, 'E')
    values, variances = read_hist(hist)
    norms = []
    for low, high in JETS:
        first = hist.GetXaxis().FindFixBin(low + 1e-6)
        last = hist.GetXaxis().FindFixBin(high - 1e-6)
        norms.append(float(np.sum(values[first:last + 1])))
    return values, variances, np.array(norms)


def inspect_card(handle, expected_pair, expected_type):
    def vector(name):
        obj = handle.Get('JCard/' + name)
        if not obj:
            raise ValueError('Missing card metadata: ' + name)
        return [float(obj.GetMatrixArray()[i]) for i in range(obj.GetNrows())]
    expected = {'DisableTrackPairEfficiencyCorrection': expected_pair,
                'McCorrelationType': expected_type, 'MaxJetPtCut': 160.,
                'MinPairTrackPt': 2., 'Run3JetID': 1., 'MatchJets': 0.,
                'TrackEfficiencyVariation': 0., 'BackgroundMethods': 0.}
    found = {}
    for key, value in expected.items():
        found[key] = vector(key)
        if found[key] != [value]:
            raise ValueError(f'Unexpected card metadata {key}: {found[key]} != {value}')
    return found


def validate_projection(units):
    """Match direct sparse projections to the canonical existing projection."""
    rows = []
    for field, config in CONFIGS.items():
        merged = REPO / f'projected/ppMC/partial/{config}/merged/{config}__raw.root'
        source = open_root(merged)
        sparse = source.Get('energyEnergyCorrelator')
        for power in (1, 2):
            target_path = REPO / f'projected/ppMC/partial/{config}/projections/raw/n{power}_processed.root'
            target = open_root(target_path)
            for jet in range(3):
                values, variances = project_eec(sparse, power, jet)
                key = f'energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C0T3J{4 + jet}'
                expected = target.Get(key)
                if not expected:
                    raise ValueError('Missing reference key: ' + key)
                widths = np.array([expected.GetXaxis().GetBinWidth(i) for i in range(1, expected.GetNbinsX() + 1)])
                actual = values[1:-1] / widths
                actual_error = np.sqrt(variances[1:-1]) / widths
                canonical, error2 = read_hist(expected)
                canonical = canonical[1:-1]
                canonical_error = np.sqrt(error2[1:-1])
                if not np.allclose(actual, canonical, rtol=2e-6, atol=1e-9):
                    raise ValueError('Reference projection content mismatch: ' + field + '/' + key)
                if not np.allclose(actual_error, canonical_error, rtol=2e-6, atol=1e-9):
                    raise ValueError('Reference projection error mismatch: ' + field + '/' + key)
                rows.append({'field': field, 'n': power, 'jet': list(JETS[jet]), 'key': key,
                             'maximum_relative_content_difference': float(np.max(np.abs(actual-canonical)/np.maximum(abs(canonical),1e-30))),
                             'maximum_relative_error_difference': float(np.max(np.abs(actual_error-canonical_error)/np.maximum(abs(canonical_error),1e-30)))})
            target.Close()
        source.Close()
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--sha-proof', type=Path, required=True)
    args = parser.parse_args()
    inventory_path = REPO / 'projected/ppMC/provenance/input_inventory.json'
    inventory = json.loads(inventory_path.read_text())
    proof = json.loads(args.sha_proof.read_text())
    inventory_sha = sha256(inventory_path)
    if proof['status'] != 'PASS' or proof['inventory_sha256'] != inventory_sha:
        raise ValueError('Independent raw-source SHA proof is not applicable')
    units = {field: next(u for u in inventory['units'] if u['card_id'] == config and u.get('fold') == 'raw')
             for field, config in CONFIGS.items()}
    records = {field: {r['index']: r for r in unit['records']} for field, unit in units.items()}
    common = sorted(set.intersection(*(set(r) for r in records.values())))
    if len(common) != 115 or common != proof['common_indices']:
        raise ValueError('Unexpected common physical-source set')
    proof_records = {(r['card_id'], r['index']): r for r in proof['records']}
    selected = []
    identities = []
    for index in common:
        first = records['gen'][index]['source_input']
        identity = (index, first['url'], first['root_uuid'], first['entries'])
        identities.append(identity)
        for field, config in CONFIGS.items():
            row = records[field][index]
            src = row['source_input']
            if (index, src['url'], src['root_uuid'], src['entries']) != identity:
                raise ValueError('Physical source identity mismatch')
            audited = proof_records[(config, index)]
            if audited['path'] != row['path'] or audited['actual_sha256'] != row['sha256'] or audited['size_bytes'] != row['size_bytes']:
                raise ValueError('Raw source does not match SHA proof')
            selected.append({'stage': field, 'card_id': config, **row})
    source_events = sum(identity[-1] for identity in identities)
    if source_events != 35860000:
        raise ValueError('Unexpected source-event count')
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / 'common-source-inventory.json').write_text(json.dumps({'source_events': source_events, 'indices': common, 'records': selected}, indent=2) + '\n')
    shutil.copyfile(args.sha_proof, args.output / 'raw-sha256-proof.json')
    print('VALIDATING_DIRECT_PROJECTION_AGAINST_CANONICAL', flush=True)
    projection_validation = validate_projection(units)
    print('EXTRACTING_345_RAW_FILES_COMMON_115', flush=True)
    sums = {field: np.zeros((2, 3, 34), dtype=float) for field in CONFIGS}
    variances = {field: np.zeros((2, 3, 34), dtype=float) for field in CONFIGS}
    jet_totals = {field: np.zeros(3) for field in CONFIGS}
    card_metadata = {}
    perfile = []
    edges = None
    event_counts = None
    started = time.monotonic()
    for position, index in enumerate(common):
        base = None
        for field, config in CONFIGS.items():
            record = records[field][index]
            source = open_root(record['path'])
            if position == 0:
                card_metadata[field] = inspect_card(source, 0. if field == 'pair' else 1., 1. if field == 'gen' else 0.)
            sparse = source.Get('energyEnergyCorrelator')
            jets = source.Get('inclusiveJet')
            events = source.Get('nEvents')
            if not sparse or not jets or not events or sparse.GetNdimensions() != 7:
                raise ValueError('Missing raw nominal EEC/jet/event histogram')
            if not sparse.GetCalculateErrors():
                raise ValueError('Raw EEC has no sum-of-squared-weights error storage')
            axis = sparse.GetAxis(0)
            this_edges = np.array([axis.GetBinLowEdge(i) for i in range(1, axis.GetNbins()+2)])
            if edges is None:
                edges = this_edges
            if not np.array_equal(edges, this_edges) or len(edges) != 33:
                raise ValueError('Inconsistent angular binning')
            jet_values, jet_variances, norms = jet_spectrum(jets)
            counts, _ = read_hist(events)
            if not math.isclose(counts[1], record['expected_totals']['all_events'], rel_tol=1e-12):
                raise ValueError('Raw all-event count differs from canonical source record')
            if base is None:
                base = (jet_values, jet_variances, counts)
                if event_counts is None:
                    event_counts = np.zeros_like(counts)
                event_counts += counts
            elif not (np.allclose(jet_values, base[0], rtol=1e-7, atol=1e-6) and
                      np.allclose(jet_variances, base[1], rtol=1e-7, atol=1e-6) and
                      np.array_equal(counts, base[2])):
                raise ValueError('Different weighted jets/event selection between correction stages')
            jet_totals[field] += norms
            for power in (1, 2):
                for jet in range(3):
                    value, variance = project_eec(sparse, power, jet)
                    sums[field][power-1, jet] += value
                    variances[field][power-1, jet] += variance
            perfile.append({'stage': field, 'index': index, 'weighted_jets': norms.tolist(),
                            'nEvents_all': float(counts[1]), 'nEvents_last_populated': float(counts[np.nonzero(counts)[0][-1]])})
            source.Close()
        if position % 10 == 0 or position == len(common)-1:
            print(f'EXTRACTED_COMMON_SOURCES {position+1}/115 elapsed={time.monotonic()-started:.1f}s', flush=True)
    for field in CONFIGS:
        if not np.array_equal(jet_totals[field], jet_totals['gen']):
            raise ValueError('Aggregate jet exposure differs')
    native_bins = [i for i in range(32) if edges[i] >= .008 and edges[i+1] <= .4]
    if len(native_bins) != 22:
        raise ValueError('Unexpected fully contained angular bins')
    channels = {}
    for power in (1, 2):
        for jet, jet_edges in enumerate(JETS):
            denominator = jet_totals['gen'][jet]
            if denominator <= 0:
                raise ValueError('Nonpositive common weighted jets')
            points = []
            for ibin in native_bins:
                width = edges[ibin+1] - edges[ibin]
                point = {'bin': ibin, 'low': edges[ibin], 'high': edges[ibin+1], 'x': (edges[ibin]+edges[ibin+1])/2}
                for field in CONFIGS:
                    point[field] = sums[field][power-1, jet, ibin+1] / denominator / width
                    point[field+'_error'] = math.sqrt(variances[field][power-1, jet, ibin+1]) / denominator / width
                    if not math.isfinite(point[field]) or point[field] <= 0:
                        raise ValueError('Nonpositive/invalid selected EEC content')
                    if field != 'gen':
                        point[field+'_ratio'] = point[field] / point['gen']
                        point[field+'_ratio_error'] = math.hypot(point[field+'_error']/point['gen'], point[field]*point['gen_error']/point['gen']**2)
                points.append(point)
            channel = {'key': ['pp','R04',jet+4,power,'inclusive'], 'jet_edges': list(jet_edges),
                       'weighted_jets': denominator, 'points': points,
                       'integral_ratios': {field: float(sums[field][power-1,jet,np.array(native_bins)+1].sum()/sums['gen'][power-1,jet,np.array(native_bins)+1].sum()) for field in ('single','pair')}}
            channels[('pp','R04',jet+4,power,'inclusive')] = channel
    metadata = {'status': 'COMPLETE_PRELIMINARY_DIAGNOSTIC', 'created_utc': datetime.now(timezone.utc).isoformat(),
                'inventory': str(inventory_path), 'inventory_sha256': inventory_sha,
                'raw_sha_proof_sha256': sha256(args.sha_proof), 'common_source_files': 115,
                'common_source_events': source_events, 'source_identity_sha256': hashlib.sha256(json.dumps(identities,separators=(',',':')).encode()).hexdigest(),
                'configs': CONFIGS, 'card_metadata': card_metadata,
                'cards': {field: {'path': str(REPO/f'projected/ppMC/provenance/cards/{config}.input'), 'sha256': sha256(REPO/f'projected/ppMC/provenance/cards/{config}.input')} for field,config in CONFIGS.items()},
                'pair_table_path': TABLE, 'current_pair_table_sha256': sha256(REPO/TABLE), 'historical_pair_table_byte_identity': 'NOT_ESTABLISHED',
                'pair_map_training_independence': 'NOT_ESTABLISHED', 'limitations': LIMITATIONS,
                'normalization': 'absolute EEC per common weighted reconstructed jet, divided by native angular-bin width exactly once; no area rescaling',
                'particles': 'native pT > 2 GeV threshold; |eta| < 2.4; all subevents including pp underflow; same reconstructed R=0.4 jets',
                'selection': 'pp nominal Jet ID ON, veto ON, no mixed cones; gen particles versus corrected reconstructed tracks in common reconstructed jets',
                'display_window': [.008,.4], 'whole_native_bin_coverage': [float(edges[native_bins[0]]),float(edges[native_bins[-1]+1])], 'native_bins': native_bins,
                'histogram_key': 'energyEnergyCorrelator (nominal THnSparse)',
                'projection_axes': {'jet': 'axis1 native bins5,6,7', 'min_track_pt': 'axis2 bins4..overflow', 'centrality': 'axis3 bin1', 'pairing': 'axis4 bin1 (same jet)', 'subevent': 'axis5 unrestricted, including flow', 'power': 'axis6 bin n'},
                'jet_normalizer': 'inclusiveJet projected on axis0, centrality axis4 bin1, other axes unrestricted; integral over each physical pT interval',
                'errors': 'native pair-fill sumw2 marginal EEC errors; independent marginal ratio-error approximation, same-event covariance unavailable; fixed map and jet normalization',
                'weighted_jets': jet_totals['gen'].tolist(), 'jet_intervals': JETS, 'nEvents_bins': event_counts.tolist(),
                'source_code': str(Path(__file__).resolve()), 'source_sha256': sha256(__file__)}
    columns = ['n','jet_low','jet_high','weighted_jets'] + list(next(iter(channels.values()))['points'][0])
    with (args.output/'pp_curves.csv').open('w',newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
        for key, channel in sorted(channels.items()):
            for point in channel['points']:
                writer.writerow({'n':key[3], 'jet_low':channel['jet_edges'][0], 'jet_high':channel['jet_edges'][1], 'weighted_jets':channel['weighted_jets'], **point})
    (args.output/'provenance.json').write_text(json.dumps(metadata,indent=2)+'\n')
    (args.output/'validation.json').write_text(json.dumps({'status':'PASS','canonical_projection_matches':projection_validation,'all_345_raw_sources_sha256_verified':True,'same_source_and_all_event_selections':True,'same_weighted_jet_spectrum_and_sumw2_per_source':True,'per_source':perfile,'channels':[{k:v for k,v in ch.items() if k!='points'} for ch in channels.values()]},indent=2)+'\n')
    print('CSV_READY '+str(args.output/'pp_curves.csv'),flush=True)
    style.export_root(channels,metadata,args.output/'pp_curves.root')
    plt.rcParams.update({'font.size':10,'axes.labelsize':11,'pdf.fonttype':42,'ps.fonttype':42})
    with PdfPages(args.output/'pp_all_selections.pdf') as book:
        for power in (1,2):
            fig=plt.figure(figsize=(12.1,6.4))
            grid=fig.add_gridspec(2,3,height_ratios=(3.,1.35),hspace=.04,wspace=.4,left=.075,right=.985,top=.77,bottom=.2)
            for jet in range(3):
                top=fig.add_subplot(grid[0,jet]); ratio=fig.add_subplot(grid[1,jet],sharex=top)
                style.draw_panels(top,ratio,channels[('pp','R04',jet+4,power,'inclusive')],power,jet==0)
            fig.text(.075,.955,'pp MC  |  Preliminary tracking correction before / after',fontsize=15,weight='bold')
            fig.text(.075,.90,rf'$n={power}$; common reconstructed $R=0.4$ jets; $p_{{\mathrm{{T,track}}}}>2$ GeV, $|\eta_{{\mathrm{{track}}}}|<2.4$',fontsize=11)
            fig.text(.075,.85,'Common 115 source files, 35.86M events; partial production; training independence unknown',fontsize=10)
            fig.text(.075,.115,'Old preliminary 20261116 pair table: derived with Jet ID OFF, applied with Jet ID ON. Historical table bytes unproven.',fontsize=9)
            fig.text(.075,.077,'Native pair-fill marginal errors; ratio errors approximate independent marginals. No finite-map or normalization uncertainty.',fontsize=9)
            fig.text(.075,.039,'Absolute common-jet scale; whole native bins 0.009870–0.397647. 160–200 GeV unavailable (production cut).',fontsize=9)
            stem=args.output/f'pp_preliminary_n{power}_before_after'
            fig.savefig(stem.with_suffix('.pdf'));fig.savefig(stem.with_suffix('.png'),dpi=160);book.savefig(fig);plt.close(fig)
            for jet,(low,high) in enumerate(JETS):
                fig,(top,ratio)=plt.subplots(2,1,figsize=(6.5,7.2),sharex=True,gridspec_kw={'height_ratios':(3.,1.35),'hspace':.04})
                fig.subplots_adjust(left=.15,right=.97,top=.76,bottom=.22)
                style.draw_panels(top,ratio,channels[('pp','R04',jet+4,power,'inclusive')],power,True)
                fig.text(.15,.95,'pp MC | Preliminary before / after',fontsize=14,weight='bold')
                fig.text(.15,.90,rf'$n={power}$, reconstructed $R=0.4$ jets, $p_{{\mathrm{{T,track}}}}>2$ GeV',fontsize=10)
                fig.text(.15,.85,'Common 115 source files / 35.86M events; holdout unknown',fontsize=9)
                fig.text(.15,.13,'Old 20261116 pair table; Jet-ID derivation mismatch.',fontsize=9)
                fig.text(.15,.095,'Marginal-error ratio approximation; no map uncertainty.',fontsize=9)
                fig.text(.15,.06,'Absolute common-jet scale; partial production.',fontsize=9)
                stem=args.output/f'pp_jet{int(low)}to{int(high)}_n{power}_before_after'
                fig.savefig(stem.with_suffix('.pdf'));fig.savefig(stem.with_suffix('.png'),dpi=160);plt.close(fig)
    readme = '# Preliminary pp MC before/after tracking correction\n\n' + '\n'.join('- '+x for x in LIMITATIONS) + '\n\nThe three curves are genuine separately produced nominal EEC histograms on exactly the same 115 physical source files. Generated particles are correlated inside the same reconstructed jets used for both reconstructed-track curves. All 345 raw-file SHA256 values and byte counts match the canonical input inventory. The per-source weighted jet spectra, their sumw2, and all event-selection bins match between the three stages.\n\nNormalization: common weighted jets in each jet interval and one native angular-bin width; no area rescaling. The threshold is the native pT > 2 GeV threshold, all pp subevents (including their populated underflow), same-jet pairs. Whole native bins inside requested [0.008,0.4) span [0.009870133509908377,0.3976469901508295). Direct sparse projections and errors were checked against all 18 corresponding canonical processed histograms.\n\n`pp_curves.csv` contains 132 rows (six channels, 22 bins), suitable for the combined OO/pp comparison. `pp_curves.root` contains the six channels and provenance. `common-source-inventory.json` and `raw-sha256-proof.json` record all selected inputs; `validation.json` records the checks. `provenance.json` records the cards, table limitations, axes and statistical approximation.\n'
    (args.output/'README.md').write_text(readme)
    paths=sorted(p for p in args.output.iterdir() if p.is_file() and p.name!='SHA256SUMS')
    (args.output/'SHA256SUMS').write_text(''.join(sha256(p)+'  '+p.name+'\n' for p in paths))
    print('COMPLETE '+str(args.output),flush=True)


if __name__=='__main__':
    main()
