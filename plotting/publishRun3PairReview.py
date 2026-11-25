#!/usr/bin/env python3
"""Publish readable full-MC candidate pair tables and OO/pp comparison plots.

Reads the completed, receipt-gated products of manageRun3PairFinalization.
Does not derive a new correction, alter masks, or activate a physics payload.
"""
import argparse
import csv
import datetime
import gzip
import hashlib
import html
import itertools
import json
import math
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
BASE = REPO / 'figures/OO_pp_MC_fullReview_20261116/pairTables'
WP = ('Nominal', 'Loose', 'Tight')
FIELDS = ['system', 'working_point', 'activity_bin', 'activity_low_percent', 'activity_high_percent',
          'jet_bin', 'jet_pt_low', 'jet_pt_high', 'reporting_interval', 'high_pt_low', 'high_pt_high',
          'low_pt_low', 'low_pt_high', 'deltaR_low', 'deltaR_high', 'supported', 'mask_reason',
          'epsilon_normalized', 'correction_inverse_epsilon', 'alpha_control_single_over_gen',
          'gen_weighted', 'reco_raw_weighted', 'reco_single_corrected_weighted',
          'gen_pair_count', 'reco_pair_count', 'control_gen_weighted', 'control_single_weighted',
          'control_gen_pair_count', 'control_reco_pair_count', 'training_uncertainty']


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda: f.read(1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def write_json(path, data):
    path = Path(path)
    temp = path.with_name(path.name + '.tmp')
    temp.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def finite(x):
    return x is not None and math.isfinite(x)


def config(system, wp):
    return ('OO_MC_PairExport_' + wp + '_RecoReco' if system == 'OO' else
            'ppRef_MC_PairExport_' + wp + '_RecoReco_noJetID')


def export_tables(ROOT, source, training, output, system, wp):
    """Check every regular cell against the ROOT payload and export explicit masks."""
    output.mkdir(parents=True, exist_ok=True)
    payload = next((source / 'train/tables').glob('trackPairEfficiencyCorrection_*.root'))
    rfile = ROOT.TFile(str(payload), 'READ')
    if rfile.IsZombie():
        raise ValueError('Unreadable payload: ' + str(payload))
    for key, value in [('Run3PairCollisionSystem', system), ('Run3TrackSelection', wp)]:
        obj = rfile.Get(key)
        if not obj or obj.GetTitle() != value:
            raise ValueError('Payload metadata mismatch: ' + key)
    edges = training['binning']; pt, jet, dr = [edges[k] for k in ('pt', 'jet', 'dr_support')]
    activities = [(0, 30), (30, 50), (50, 90), (90, 100)] if system == 'OO' else [(-1, 100)]
    summaries = []
    try:
        for collection, near in [('jet_independent_map', False), ('map', True)]:
            lookup = {tuple(row['key']): row for row in training[collection]}
            target = output / ('jet_dependent.csv' if near else 'jet_independent.csv')
            temp = target.with_suffix('.csv.tmp'); total = supported = 0
            with temp.open('w', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=FIELDS); writer.writeheader()
                for a, bounds in enumerate(activities):
                    for hi in range(len(pt) - 1):
                        for lo in range(hi + 1):
                            for j in (range(len(jet) - 1) if near else [None]):
                                name = ('trackPairEfficiencyCorrectionCloseToJet' if near else 'trackPairEfficiencyCorrection') + f'_C{a}T{hi}A{lo}'
                                if near: name += f'J{j}'
                                hist, mask = rfile.Get(name), rfile.Get(name + '_valid')
                                if not hist or not mask: raise ValueError('Missing ROOT cell: ' + name)
                                for b in range(len(dr) - 1):
                                    key = (system, 'R04', a, j, hi, lo, b) if near else (system, 'R04', a, hi, lo, b)
                                    row = lookup.get(key, {}); correction = row.get('correction')
                                    valid = bool(row.get('valid')) and finite(correction) and correction > 0
                                    epsilon = 1. / correction if valid else None
                                    if bool(mask.GetBinContent(b + 1)) != valid:
                                        raise ValueError('Validity mismatch: ' + str(key))
                                    actual = hist.GetBinContent(b + 1)
                                    if valid and not math.isclose(actual, epsilon, rel_tol=1e-12, abs_tol=1e-14):
                                        raise ValueError('Efficiency mismatch: ' + str(key))
                                    if not valid and math.isfinite(actual):
                                        raise ValueError('Unsupported ROOT cell must be NaN: ' + str(key))
                                    reason = row.get('mask_reason')
                                    if not row: reason = 'OUTSIDE_RECO_JET_PT_SELECTION' if near and jet[j + 1] <= 10 else 'MISSING_TRAINING_CELL'
                                    ctrl = row.get('control', {})
                                    writer.writerow(dict(system=system, working_point=wp, activity_bin=a,
                                        activity_low_percent=bounds[0], activity_high_percent=bounds[1],
                                        jet_bin=j if near else 'independent', jet_pt_low=jet[j] if near else '',
                                        jet_pt_high=jet[j + 1] if near else '',
                                        reporting_interval=int(near and 10 <= jet[j] and jet[j + 1] <= 160),
                                        high_pt_low=pt[hi], high_pt_high=pt[hi + 1], low_pt_low=pt[lo], low_pt_high=pt[lo + 1],
                                        deltaR_low=dr[b], deltaR_high=dr[b + 1], supported=int(valid), mask_reason=reason,
                                        epsilon_normalized=epsilon, correction_inverse_epsilon=correction if valid else None,
                                        alpha_control_single_over_gen=row.get('large_angle_single_over_gen'),
                                        gen_weighted=row.get('gen', 0), reco_raw_weighted=row.get('raw', 0),
                                        reco_single_corrected_weighted=row.get('single', 0),
                                        gen_pair_count=row.get('gen_pairs', 0), reco_pair_count=row.get('reco_pairs', 0),
                                        control_gen_weighted=ctrl.get('gen'), control_single_weighted=ctrl.get('single'),
                                        control_gen_pair_count=ctrl.get('gen_pairs'), control_reco_pair_count=ctrl.get('reco_pairs'),
                                        training_uncertainty='NOT_EVALUATED'))
                                    total += 1; supported += int(valid)
            temp.replace(target)
            summaries.append(dict(path=str(target.relative_to(BASE)), rows=total, supported=supported,
                                  unsupported=total-supported, sha256=digest(target)))
    finally:
        rfile.Close()
    return dict(status='PASS_ALL_REGULAR_CELLS_MATCH_ROOT', payload=str(payload.relative_to(BASE)),
                payload_sha256=digest(payload), tables=summaries)


def comparison(ROOT, oo, pp, wp, activity, output):
    sources = [pp / 'train/pairEfficiency/C0_independent_pt6_8_3_4.csv',
               oo / f'train/pairEfficiency/C{activity}_independent_pt6_8_3_4.csv']
    if not all(p.exists() for p in sources): return None
    signature = {str(p.relative_to(BASE)): digest(p) for p in sources}
    prefix = output / f'pp_OO_C{activity}_{wp}_pt6_8_3_4'
    receipt = prefix.with_suffix('.json')
    if receipt.exists() and json.loads(receipt.read_text()).get('sources') == signature:
        return json.loads(receipt.read_text())
    cells = []
    for path in sources:
        with path.open() as f: rows = list(csv.DictReader(f))
        cells.append([r for r in rows if r['supported'] == '1' and float(r['deltaR_low']) > 0 and float(r['deltaR_high']) >= .004])
    if any(not rs for rs in cells): return None
    output.mkdir(parents=True, exist_ok=True)
    values = [float(r['epsilon']) for rs in cells for r in rs]
    ymin, ymax = min(.5, min(values) * .9), max(1.5, max(values) * 1.1)
    canvas = ROOT.TCanvas(prefix.name, '', 1400, 700); canvas.Divide(2, 1, 0, 0)
    keep = []; labels = ['pp MC; jet ID off', f'OO MC, {[(0,30),(30,50),(50,90),(90,100)][activity][0]}-{[(0,30),(30,50),(50,90),(90,100)][activity][1]}%']
    for side, rows in enumerate(cells):
        pad = canvas.cd(side+1); pad.SetLogx(); pad.SetLeftMargin(.16); pad.SetRightMargin(.04); pad.SetBottomMargin(.15); pad.SetTopMargin(.20);pad.SetTicks(1,1)
        frame = ROOT.TH1D('frame_'+str(side), ';#DeltaR;Track pair efficiency', 100, .004, .8)
        frame.SetStats(0); frame.SetMinimum(ymin); frame.SetMaximum(ymax); frame.GetYaxis().SetTitleOffset(1.5);frame.Draw('AXIS')
        graph = ROOT.TGraphErrors(); graph.SetName('efficiency_'+('pp' if side==0 else 'OO'))
        for i, r in enumerate(rows):
            lo, hi = float(r['deltaR_low']), float(r['deltaR_high']); graph.SetPoint(i,(lo+hi)/2,float(r['epsilon']));graph.SetPointError(i,(hi-lo)/2,0)
        graph.SetMarkerColor(ROOT.kBlue); graph.SetLineColor(ROOT.kBlue);graph.SetMarkerStyle(20);graph.SetMarkerSize(.5);graph.Draw('P SAME')
        line = ROOT.TLine(.004,1,.8,1);line.SetLineStyle(2);line.Draw()
        text = ROOT.TLatex();text.SetNDC();text.SetTextFont(42);text.SetTextSize(.033)
        text.DrawLatex(.16,.95,'CMS Simulation Preliminary');text.DrawLatex(.16,.90,labels[side]+', '+wp)
        text.SetTextSize(.029);text.DrawLatex(.16,.85,'6 < p_{T,t} < 8; 3 < p_{T,a} < 4 GeV')
        text.SetTextSize(.026);text.DrawLatex(.20,.74,'Candidate; full training sample');text.DrawLatex(.20,.69,'Jet-independent selected-event pairs')
        text.DrawLatex(.20,.64,'Horizontal bars: bin widths; map uncertainty pending')
        keep.extend([frame, graph, line, text])
    canvas.SaveAs(str(prefix.with_suffix('.png')));canvas.SaveAs(str(prefix.with_suffix('.pdf')))
    rootfile = ROOT.TFile(str(prefix.with_suffix('.root')), 'RECREATE');canvas.Write('canvas')
    for obj in keep:
        if obj.InheritsFrom('TGraph'):obj.Write()
    ROOT.TNamed('definition','single-track-corrected n=0 reco/(alpha*gen), alpha from strict 0.1<DeltaR<0.4; no finite-training uncertainty').Write();rootfile.Close();canvas.Close()
    result=dict(status='CANDIDATE_NOT_QUALIFIED', sources=signature, png=str(prefix.with_suffix('.png').relative_to(BASE)),
                pdf=str(prefix.with_suffix('.pdf').relative_to(BASE)), root=str(prefix.with_suffix('.root').relative_to(BASE)))
    write_json(receipt,result);return result


def render_closure(ROOT, source, target):
    """Refresh presentation and verify all histogram/graph numbers are unchanged."""
    sys.path.insert(0, str(REPO / 'validation/run3Pairs'))
    import batch_plot
    import plot_closure
    candidate = source / 'finalize/candidate.json.gz'
    original = source / 'finalize/closure/closure.root'
    signature = dict(candidate_sha256=digest(candidate), original_root_sha256=digest(original),
                     plotter_sha256=digest(Path(plot_closure.__file__)), adapter_sha256=digest(Path(batch_plot.__file__)))
    receipt = target / 'render_receipt.json'
    if receipt.exists():
        old = json.loads(receipt.read_text())
        if old.get('signature') == signature:
            return old
    target.mkdir(parents=True, exist_ok=True)
    data = batch_plot.load_json(candidate)
    absolute, _, _, _ = batch_plot.prepare_statistics(data, absolute_only=True)
    file = ROOT.TFile(str(target / 'closure.root'), 'RECREATE')
    report = plot_closure.draw_closure(ROOT, data, target, file, statistics_override=absolute)
    file.Close()
    before = ROOT.TFile(str(original), 'READ')
    after = ROOT.TFile(str(target / 'closure.root'), 'READ')
    checked = [0, 0]
    def equal(a, b):
        return (math.isnan(a) and math.isnan(b)) or a == b
    def walk(directory, prefix=''):
        for key in directory.GetListOfKeys():
            path = prefix + key.GetName()
            obj = directory.Get(key.GetName())
            if obj.InheritsFrom('TDirectory'):
                walk(obj, path + '/')
            elif obj.InheritsFrom('TH1'):
                other = after.Get(path)
                if not other or obj.GetNcells() != other.GetNcells():
                    raise ValueError('Changed histogram structure: ' + path)
                for i in range(obj.GetNcells()):
                    if not equal(obj.GetBinContent(i), other.GetBinContent(i)) or not equal(obj.GetBinError(i), other.GetBinError(i)):
                        raise ValueError('Changed histogram values/errors: ' + path)
                for i in range(1, obj.GetNbinsX()+2):
                    if obj.GetXaxis().GetBinLowEdge(i) != other.GetXaxis().GetBinLowEdge(i):
                        raise ValueError('Changed histogram axes: ' + path)
                checked[0] += 1
            elif obj.InheritsFrom('TGraphErrors'):
                other = after.Get(path)
                if not other or obj.GetN() != other.GetN():
                    raise ValueError('Changed graph structure: ' + path)
                for i in range(obj.GetN()):
                    for method in ('GetPointX', 'GetPointY', 'GetErrorX', 'GetErrorY'):
                        if not equal(getattr(obj, method)(i), getattr(other, method)(i)):
                            raise ValueError('Changed graph points/errors: ' + path)
                checked[1] += 1
    walk(before)
    before.Close(); after.Close()
    result = dict(status='PASS_PRESENTATION_ONLY_NUMERICS_IDENTICAL', signature=signature,
                  histograms_compared=checked[0], graphs_compared=checked[1], plots=len(report),
                  source=str(original.relative_to(BASE)), channels=report)
    write_json(receipt, result)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--base',type=Path,default=BASE);args=parser.parse_args()
    if args.base.resolve()!=BASE.resolve():raise ValueError('This publication script targets the recorded full-review campaign only')
    import ROOT
    ROOT.gROOT.SetBatch(True);ROOT.gStyle.SetOptStat(0);ROOT.TH1.AddDirectory(False)
    ROOT.gInterpreter.Declare('#include "' + str(REPO/'plotting/JDrawer.h') + '"')
    out=BASE/'review';out.mkdir(parents=True,exist_ok=True);entries=[];comparisons=[]
    for system,wp in itertools.product(('OO','pp'),WP):
        cid=config(system,wp);source=BASE/cid;train=source/'train/stage_receipt.json';final=source/'finalize/stage_receipt.json'
        entry=dict(system=system,working_point=wp,configuration=cid,train_status='PENDING',closure_status='PENDING')
        if train.exists():
            receipt=json.loads(train.read_text())
            if receipt['status']!='TRAINING_COMPLETE_CANDIDATE':raise ValueError('Unexpected training receipt')
            tp=source/'train/training.json.gz'
            if digest(tp)!=receipt['training_sha256']:raise ValueError('Training input changed')
            target=out/'tables'/f'{system}_{wp}';cached=target/'export_receipt.json'
            data=json.load(gzip.open(tp,'rt'))
            if data['identity_audit']['status']!='PASS':raise ValueError('Physical identity audit did not pass')
            if len(data['input_files'])!=(333 if system=='OO' else 999):raise ValueError('Full source inventory is incomplete')
            counts=receipt['event_counts']
            if counts['train']+counts['holdout']!=counts['selected'] or data['identity_audit']['raw_unique_physical_ids']!=counts['raw']:raise ValueError('Event/fold coverage mismatch')
            if cached.exists() and json.loads(cached.read_text()).get('training_sha256')==receipt['training_sha256']:
                audit=json.loads(cached.read_text())
                if digest(BASE/audit['payload'])!=audit['payload_sha256']:raise ValueError('ROOT payload changed')
                if any(digest(BASE/r['path'])!=r['sha256'] for r in audit['tables']):raise ValueError('Export changed')
            else:
                audit=export_tables(ROOT,source,data,target,system,wp);audit['training_sha256']=receipt['training_sha256'];write_json(cached,audit)
            entry.update(train_status='COMPLETE_CANDIDATE',event_counts=receipt['event_counts'],table_audit=audit,
                         train_receipt=str(train.relative_to(BASE)),identity_audit=data['identity_audit'],
                         calibration_activity_bins=data['binning']['activity_hiBin'],input_files=len(data['input_files']))
        if final.exists():
            r=json.loads(final.read_text())
            if r['status']!='FULL_PAIR_DIAGNOSTICS_COMPLETE_NOT_QUALIFIED':raise ValueError('Unexpected final receipt')
            if not train.exists() or r['training_sha256']!=receipt['training_sha256']:raise ValueError('Holdout used a different training map')
            entry.update(closure_status=r['status'],shape_status=r['shape_status'],unsupported_holdout_bins=r['unsupported_holdout_bins'],final_receipt=str(final.relative_to(BASE)))
            entry['render_audit']=render_closure(ROOT,source,out/'closure_plots'/f'{system}_{wp}')
        entry['efficiency_pngs']=sorted(str(p.relative_to(BASE)) for p in (source/'train/pairEfficiency').glob('*.png'))
        entry['closure_pngs']=sorted(str(p.relative_to(BASE)) for p in (out/'closure_plots'/f'{system}_{wp}').glob('*.png')) if final.exists() else []
        entries.append(entry)
    for wp in WP:
        oo,pp=BASE/config('OO',wp),BASE/config('pp',wp)
        if all((p/'train/stage_receipt.json').exists() for p in [oo,pp]):
            for a in range(4):
                result=comparison(ROOT,oo,pp,wp,a,out/'comparisons')
                if result:comparisons.append(result)
    status=dict(updated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                training_complete=sum(x['train_status']=='COMPLETE_CANDIDATE' for x in entries),
                closure_complete=sum(x['closure_status']=='FULL_PAIR_DIAGNOSTICS_COMPLETE_NOT_QUALIFIED' for x in entries),
                expected_configurations=6,qualification='CANDIDATES; not activated for physics production',configurations=entries,comparisons=comparisons)
    write_json(out/'manifest.json',status)
    with (out/'table_support_summary.csv').open('w',newline='') as stream:
        writer=csv.writer(stream);writer.writerow(['system','working_point','table','regular_cells','supported_cells'])
        for entry in entries:
            for table in entry.get('table_audit',{}).get('tables',[]):
                writer.writerow([entry['system'],entry['working_point'],Path(table['path']).stem,table['rows'],table['supported']])
    (out/'README.txt').write_text('Full OO and pp MC track-pair review.\n\nROOT payloads: ../<configuration>/train/tables/trackPairEfficiencyCorrection_*.root\nCSV exports: tables/<system>_<working-point>/{jet_independent,jet_dependent}.csv\nEach CSV regular cell is checked against its ROOT payload and validity mask.\nROOT stores epsilon; the runtime correction is its reciprocal, applied once. The same n=0 pair map is tested with both EEC powers n=1 and n=2.\nUndefined cells are masked/blank, never zero or unity corrections. Weighted yields and raw occupancy are distinct columns.\nCSV maps cover all track-pT cells, 11 stored jet-pT bins and physical activities; six reporting jet intervals carry reporting_interval=1.\nOO tables use 0-30,30-50,50-90,90-100%; integrated holdout plots combine event contributions, not averaged tables.\nEfficiency figures show 6-8 versus 3-4 GeV pairs. Comparisons put pp next to each OO activity.\nClosure plots use independent holdout events, both n=1,2 and the six reporting jet intervals. Open squares retain only supported pair contributions.\nTables are candidates. Finite-training-map uncertainty is not evaluated. Horizontal bars on efficiency plots are bin widths.\nAbsolute closure errors are conditional on the training map and common jet denominator. Normalized shapes are blocked because literal .008/.4 boundaries are absent; no interpolation or altered normalization is used.\nSee manifest.json for current complete/pending stages and source hashes.\n')
    parts=['<!doctype html><meta charset="utf-8"><title>Full MC track-pair tables and plots</title><style>body{font:16px system-ui;max-width:1500px;margin:2em auto;padding:1em}table{border-collapse:collapse}td,th{border:1px solid #ccc;padding:.6em}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(330px,1fr));gap:1em}img{width:100%}figure{margin:.4em}summary{padding:.7em;background:#eef3f7;cursor:pointer}figcaption{overflow-wrap:anywhere;font-size:13px}</style><h1>Full MC track-pair tables and plots</h1>',
           '<p>Updated '+status['updated_utc']+'. Candidates; finite-training uncertainty and normalized-shape qualification remain pending. pp jet ID is off.</p><p><a href="README.txt">Definitions and limitations</a> · <a href="manifest.json">Source and support inventory</a> · <a href="table_support_summary.csv">Table support summary</a> · <a href="../../index.html">Full MC review</a></p>',
           '<table><tr><th>System</th><th>Tracks</th><th>Table</th><th>Holdout diagnostics</th><th>Raw / training / holdout events</th></tr>']
    for x in entries:
        events=x.get('event_counts',{});parts.append('<tr><td>'+x['system']+'</td><td>'+x['working_point']+'</td><td>'+x['train_status']+'</td><td>'+x['closure_status']+'</td><td>'+' / '.join(str(events.get(k,'pending')) for k in ['raw','train','holdout'])+'</td></tr>')
    parts.append('</table><h2>pp and OO pair efficiency: 6-8 vs 3-4 GeV</h2><div class="grid">')
    for item in comparisons:
        p='../'+item['png'];parts.append('<figure><a href="'+p+'"><img src="'+p+'" loading="lazy"></a><figcaption>'+html.escape(Path(p).stem)+' · <a href="../'+item['pdf']+'">PDF</a></figcaption></figure>')
    parts.append('</div>')
    for x in entries:
        parts.append('<h2>'+x['system']+' '+x['working_point']+'</h2>')
        if 'table_audit' in x:
            a=x['table_audit'];parts.append('<p><a href="../'+a['payload']+'">Candidate ROOT table</a> · '+ ' · '.join('<a href="../'+r['path']+'">'+Path(r['path']).stem+' CSV ('+str(r['supported'])+'/'+str(r['rows'])+' supported)</a>' for r in a['tables'])+'</p>')
        for key,title in [('efficiency_pngs','Efficiency, all stored jet intervals'),('closure_pngs','Absolute holdout closure, six reporting intervals and both energy powers')]:
            paths=x[key];parts.append('<details><summary>'+title+' — '+str(len(paths))+' plots</summary><div class="grid">')
            for p in paths:
                pdf=str(Path(p).with_suffix('.pdf'));parts.append('<figure><a href="../'+p+'"><img loading="lazy" src="../'+p+'"></a><figcaption>'+html.escape(Path(p).stem)+' · <a href="../'+pdf+'">PDF</a></figcaption></figure>')
            parts.append('</div></details>')
        if 'render_audit' in x:
            parts.append('<p><a href="closure_plots/'+x['system']+'_'+x['working_point']+'/closure.root">Closure histograms, graphs and uncertainties (ROOT)</a> · <a href="closure_plots/'+x['system']+'_'+x['working_point']+'/render_receipt.json">Plot validation and provenance</a></p>')
        if 'shape_status' in x:parts.append('<p>'+x['shape_status']+'; unsupported holdout bins: '+str(x['unsupported_holdout_bins'])+'.</p>')
    tmp=out/'index.html.tmp';tmp.write_text('\n'.join(parts));tmp.replace(out/'index.html')
    print(json.dumps({k:status[k] for k in ['updated_utc','training_complete','closure_complete','expected_configurations']}),flush=True)


if __name__=='__main__':main()
