#!/usr/bin/env python3
"""Receipt-bound partial OO AN7.5.1 residual pair tables and holdout diagnostics.

Uses the existing scientific reducers without modifying their source. Candidate
tables remain under figures and are never installed into production payloads.
"""
import argparse
from array import array
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import time
import types

REPO = Path(__file__).resolve().parents[1]
CORE = REPO / 'validation/run3Pairs'
INVENTORY = REPO / 'projected/OOMC_20261120/provenance/input_audit/merge_plan.json'
WORK = Path('/tmp/jvelazqu/oomc_pair_tables_20261121')
OUTPUT = REPO / 'figures/OOMC/tracking_pair_efficiency'
WPS = ('Nominal', 'Loose', 'Tight')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def write(path, data):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def run(cmd, log):
    log = Path(log); log.parent.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    with log.open('w') as stream:
        result = subprocess.run([str(x) for x in cmd], cwd=REPO, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError('Command failed; inspect ' + str(log))
    return {'command': [str(x) for x in cmd], 'elapsed_seconds': time.monotonic() - start, 'log': str(log)}


def prepare(output, work):
    plan = json.loads(INVENTORY.read_text())
    provenance = output / 'provenance'; provenance.mkdir(parents=True, exist_ok=True)
    sources = {'inventory': str(INVENTORY), 'inventory_sha256': sha(INVENTORY),
               'created_utc': datetime.now(timezone.utc).isoformat(), 'working_points': {}}
    for wp in WPS:
        unit = next(u for u in plan['units'] if u.get('card_id') == 'OO_' + wp + '_RecoReco')
        tasks = []
        for record in unit['records']:
            index = record['index']; destination = work / wp / f'source{index:05d}'
            destination.mkdir(parents=True, exist_ok=True)
            receipt = Path(record['receipt_path'])
            if sha(receipt) != record['receipt_sha256']:
                raise ValueError('Changed canonical receipt: ' + str(receipt))
            native = json.loads(receipt.read_text())
            if native['status'] != 'PASS' or native['job_sha256'] != record['job_sha256']:
                raise ValueError('Invalid source receipt')
            bundle = record['bundleartifact']; archive = destination / 'artifacts.tar.gz'
            if not archive.exists():
                shutil.copyfile(bundle['path'], archive)
            if sha(archive) != bundle['sha256']:
                raise ValueError('Changed paired export archive')
            members = ['artifacts/pairs.jsonl', 'artifacts/pairs.jsonl.metadata.json',
                       'artifacts/pairs.native/reco.jsonl.events.jsonl',
                       'artifacts/pairs.native/reco.input', 'artifacts/pairs.native/gen.input']
            if not all((destination / name).exists() for name in members):
                with tarfile.open(archive, 'r:gz') as handle:
                    for name in members:
                        item = handle.getmember(name)
                        if not item.isfile(): raise ValueError('Expected regular export member')
                        target = destination / name; target.parent.mkdir(parents=True, exist_ok=True)
                        with handle.extractfile(item) as src, target.open('wb') as dst:
                            shutil.copyfileobj(src, dst)
            metadata = json.loads((destination / members[1]).read_text())
            if metadata['tracking_contract']['selection'] != wp:
                raise ValueError('Wrong working point')
            if not metadata['native_selection_weight_identity'].startswith('PASS'):
                raise ValueError('Native common population was not verified')
            if not all(r['pass'] for rows in metadata['native_eec_parity'].values() for r in rows):
                raise ValueError('Native/export EEC parity failed')
            export_hash = sha(destination / members[0])
            if export_hash != metadata['output_sha256']:
                raise ValueError('Export differs from native metadata')
            task = dict(system='OO', input=record['source_input']['path'], file_index=index,
                        sample_namespace=unit['sample_namespace'], entry_limit=record['full_source_entries'],
                        input_identity=record['source_input'], preparation_version='preapproval-v6',
                        working_point=wp, source_receipt_sha256=record['receipt_sha256'],
                        source_archive_sha256=unit['archive_sha256'],
                        native_export_sha256={name: sha(destination / name) for name in members},
                        scope='COMPLETE_AVAILABLE_SOURCE_FILE_PARTIAL_CAMPAIGN')
            task_path = destination / 'task.json'; write(task_path, task); tasks.append(task)
            saved = provenance / wp / f'job{index:05d}'; saved.mkdir(parents=True, exist_ok=True)
            shutil.copy2(receipt, saved / 'receipt.json')
            for name in members[1:]:
                if name.endswith('.input') or 'metadata' in name:
                    shutil.copy2(destination / name, saved / Path(name).name)
            write(saved / 'source.json', {'record': record, 'task': task,
                                        'bundle_sha256': bundle['sha256'], 'export_sha256': export_hash})
            print(f'STAGED {wp} {index} {record["full_source_entries"]} raw events', flush=True)
        manifest = output / wp / 'tasks.json'; write(manifest, {'profile': 'preapproval-v6', 'tasks': tasks})
        sources['working_points'][wp] = {'scope': 'PARTIAL', 'source_events': unit['source_events'],
             'forests': len(tasks), 'indices': [t['file_index'] for t in tasks],
             'source_card': unit['settings'], 'source_card_sha256': unit['card_sha256'],
             'tasks': str(manifest), 'tasks_sha256': sha(manifest)}
    dependencies = ['pair_counts.py', 'batch_pairs.py', 'batch_plot.py', 'plot_closure.py', 'preparation_contract.py']
    sources['dependencies'] = {str(CORE / p): sha(CORE / p) for p in dependencies}
    for name in dependencies:
        shutil.copy2(CORE / name, provenance / name)
    write(provenance / 'sources.json', sources)
    return sources


def train(output, work, workers):
    jobs = []
    for wp in WPS:
        for task in json.loads((output / wp / 'tasks.json').read_text())['tasks']:
            index = task['file_index']; src = work / wp / f'source{index:05d}'
            prefix = output / wp / 'counts' / f'OO_{index:03d}'
            if Path(str(prefix) + '.receipt.json').exists(): continue
            cmd = [sys.executable, CORE / 'batch_pairs.py', '--profile', 'preapproval-v6', 'train',
                   src / 'artifacts/pairs.jsonl', prefix, '--raw-ledger',
                   src / 'artifacts/pairs.native/reco.jsonl.events.jsonl', '--metadata',
                   src / 'artifacts/pairs.jsonl.metadata.json', '--task', src / 'task.json']
            jobs.append((cmd, output / wp / 'logs' / f'train_{index:03d}.log'))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(run, *job) for job in jobs]
        for future in as_completed(futures):
            info = future.result(); print('TRAIN_PASS', info['log'], info['elapsed_seconds'], flush=True)
            write(Path(info['log']).with_suffix('.timing.json'), info)
    for wp in WPS:
        target = output / wp / 'training.json.gz'
        if target.exists(): continue
        identity = work / wp / 'identities.sqlite'
        if identity.exists(): identity.unlink()
        info = run([sys.executable, CORE / 'batch_pairs.py', '--profile', 'preapproval-v6',
                    'merge-training', output / wp / 'tasks.json', output / wp / 'counts', target,
                    '--system', 'OO', '--identity-db', identity, '--min-pairs', '10'],
                   output / wp / 'logs/merge_training.log')
        write(output / wp / 'logs/merge_training.timing.json', info)
        print('TRAINING_TABLE_PASS', wp, flush=True)


def closure_worker(cache, training, output, threshold):
    sys.path.insert(0, str(CORE))
    import pair_counts as physics
    import batch_pairs as batch
    physics.configure_profile('preapproval-v6')
    physics.SELECTIONS['OO'] = ('MB', 'C0_30', 'C30_50', 'C50_90', 'C90_100')
    physics.selection_names = lambda event: (('MB', physics.SELECTIONS['OO'][physics.activity_index(event) + 1])
                                              if event['sample'] == 'OO' else physics.SELECTIONS['pp'])
    original_events = batch.events
    def filtered(path):
        for event in original_events(path):
            for jet in event['jets']:
                for population in ('gen', 'reco'):
                    jet[population] = [t for t in jet[population] if t['pt'] > threshold]
            yield event
    batch.events = filtered
    result = batch.validate_cache(cache, training, output)
    print(json.dumps({'status': 'PASS', 'threshold': threshold, 'holdout_events': result['holdout_events']}))


def holdout(output, work, workers):
    jobs = []
    for wp in WPS:
        with gzip.open(output / wp / 'training.json.gz', 'rt') as stream: trained = json.load(stream)
        for threshold in (2., 2.5, 3.):
            tag = f'track{threshold:g}'
            for shard in trained['shards']:
                target = output / wp / tag / 'validation' / (shard['prefix'] + '.validation.json.gz')
                if target.exists(): continue
                jobs.append(([sys.executable, __file__, '--internal-closure', shard['holdout'],
                    str(output / wp / 'training.json.gz'), str(target), str(threshold)],
                    output / wp / 'logs' / (tag + '_' + shard['prefix'] + '.log')))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for future in as_completed([pool.submit(run, *job) for job in jobs]):
            info = future.result(); print('HOLDOUT_PASS', info['log'], info['elapsed_seconds'], flush=True)
            write(Path(info['log']).with_suffix('.timing.json'), info)
    sys.path.insert(0, str(CORE))
    import pair_counts as physics
    import batch_pairs as batch
    physics.configure_profile('preapproval-v6')
    physics.SELECTIONS['OO'] = ('MB', 'C0_30', 'C30_50', 'C50_90', 'C90_100')
    for wp in WPS:
        for threshold in (2., 2.5, 3.):
            directory = output / wp / f'track{threshold:g}'
            target = directory / 'candidate.json.gz'
            if not target.exists():
                result = batch.merge_validation(output / wp / 'training.json.gz', directory / 'validation', target)
            else:
                result = batch.read_json(target)
            if (result.get('closure_track_pt_min_exclusive') != threshold or
                    result['scope']['OO_selections'] != list(physics.SELECTIONS['OO'])):
                result['requested_track_pt_min'] = threshold
                result['closure_track_pt_min_exclusive'] = threshold
                result['scope']['OO_selections'] = list(physics.SELECTIONS['OO'])
                result['partial_source_coverage'] = json.loads((output / 'provenance/sources.json').read_text())['working_points'][wp]
                result['selection_extension'] = 'Add C90_100 to existing MB and split event selections; identical pair/statistics definitions'
                batch.write_json(target, result)
            print('HOLDOUT_MERGED', wp, threshold, flush=True)


def map_csv(ROOT, training, payload, destination, wp):
    """Exhaustively compare every regular payload cell with reduced counts."""
    source = ROOT.TFile.Open(str(payload), 'READ')
    if not source or source.IsZombie(): raise ValueError('Unreadable candidate table')
    pt, jet, dr = [training['binning'][key] for key in ('pt', 'jet', 'dr_support')]
    rows = []
    for family, near in [('map', True), ('jet_independent_map', False)]:
        lookup = {tuple(row['key']): row for row in training[family]}
        for activity in range(4):
            for high in range(len(pt) - 1):
                for low in range(high + 1):
                    for j in (range(len(jet) - 1) if near else [None]):
                        name = ('trackPairEfficiencyCorrectionCloseToJet' if near else 'trackPairEfficiencyCorrection') + f'_C{activity}T{high}A{low}'
                        if near: name += f'J{j}'
                        histogram, mask = source.Get(name), source.Get(name + '_valid')
                        if not histogram or not mask or histogram.GetNbinsX() != len(dr) - 1:
                            raise ValueError('Missing candidate table object: ' + name)
                        for b in range(len(dr) - 1):
                            key = ('OO', 'R04', activity, j, high, low, b) if near else ('OO', 'R04', activity, high, low, b)
                            cell = lookup.get(key, {}); valid = bool(cell.get('valid'))
                            epsilon = 1. / cell['correction'] if valid else None
                            actual = histogram.GetBinContent(b + 1)
                            if bool(mask.GetBinContent(b + 1)) != valid:
                                raise ValueError('Mask mismatch')
                            if valid and not math.isclose(epsilon, actual, rel_tol=1e-12, abs_tol=1e-14):
                                raise ValueError('Numerical table mismatch')
                            if not valid and not math.isnan(actual):
                                raise ValueError('Unsupported cell must remain NaN')
                            if not math.isclose(histogram.GetXaxis().GetBinLowEdge(b+1), dr[b], abs_tol=1e-14):
                                raise ValueError('Angular schema mismatch')
                            control = cell.get('control', {})
                            reason = cell.get('mask_reason') or ('' if valid else ('OUTSIDE_SOURCE_JET_SELECTION' if near and (jet[j] < 40 or jet[j+1] > 160) else 'NO_TRAINING_CELL'))
                            rows.append(dict(working_point=wp, family=family, activity_bin=activity,
                                centrality_low=(0,30,50,90)[activity], centrality_high=(30,50,90,100)[activity],
                                jet_bin=j if near else 'independent', jet_low=jet[j] if near else '', jet_high=jet[j+1] if near else '',
                                pt_high_low=pt[high], pt_high_high=pt[high+1], pt_low_low=pt[low], pt_low_high=pt[low+1],
                                dr_bin=b, delta_r_low=dr[b], delta_r_high=dr[b+1], supported=int(valid), mask_reason=reason,
                                normalized_efficiency=epsilon, correction=cell.get('correction'), alpha=cell.get('large_angle_single_over_gen'),
                                gen=cell.get('gen',0), reco_raw=cell.get('raw',0), reco_single=cell.get('single',0),
                                gen_pairs=cell.get('gen_pairs',0), reco_pairs=cell.get('reco_pairs',0),
                                control_gen=control.get('gen',0), control_single=control.get('single',0),
                                control_gen_pairs=control.get('gen_pairs',0), control_reco_pairs=control.get('reco_pairs',0),
                                training_uncertainty='NOT_EVALUATED'))
    source.Close()
    destination.mkdir(parents=True, exist_ok=True)
    path = destination / 'all_table_cells.csv'
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    in_scope=[r for r in rows if r['family']=='jet_independent_map' or (40<=r['jet_low'] and r['jet_high']<=160)]
    return rows, {'status':'PASS_EVERY_REGULAR_CELL', 'cells':len(rows), 'supported':sum(r['supported'] for r in rows),
                  'unsupported':sum(not r['supported'] for r in rows),
                  'source_scope_cells':len(in_scope),'source_scope_supported':sum(r['supported'] for r in in_scope),
                  'payload_sha256':sha(payload), 'csv_sha256':sha(path)}


def plot_maps(rows, training, destination, wp, coverage):
    os.environ.setdefault('MPLCONFIGDIR', '/tmp/jvelazqu/matplotlib')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    pt = training['binning']['pt']; jet = training['binning']['jet']
    groups = defaultdict(list)
    for row in rows:
        if row['family']=='map' and not (40 <= row['jet_low'] and row['jet_high'] <= 160): continue
        groups[(row['activity_bin'],row['jet_bin'])].append(row)
    paths=[]
    for (activity,j), cells in groups.items():
        fig, axes = plt.subplots(3,3,figsize=(15,12),sharex=True)
        bounds = [(0,30),(30,50),(50,90),(90,100)][activity]
        selection = 'selected-event pairs; trigger |eta|<1.6' if j=='independent' else f'{jet[j]:g}–{jet[j+1]:g} GeV reconstructed jets'
        fig.suptitle(f'OO MC {wp}: residual pair efficiency, {bounds[0]}–{bounds[1]}%, {selection}\n'
                     f'PARTIAL: {coverage["forests"]} source forests / {coverage["source_events"]:,} events; fold 0 training only',fontsize=15)
        for high,ax in enumerate(axes.flat):
            valid_values=[]
            for low in range(high+1):
                line=sorted([r for r in cells if r['pt_high_low']==pt[high] and r['pt_low_low']==pt[low]],key=lambda r:r['dr_bin'])
                x=[(r['delta_r_low']+r['delta_r_high'])/2 for r in line]
                y=[r['normalized_efficiency'] if r['supported'] else np.nan for r in line]
                valid_values.extend(v for v in y if math.isfinite(v))
                ax.plot(x,y,'o-',ms=2.4,lw=.8,label=f'low pT {pt[low]:g}–{pt[low+1]:g}')
            ax.set_title(f'high pT {pt[high]:g}–{pt[high+1]:g} GeV',fontsize=10)
            ax.set_xscale('log'); ax.set_xlim(.004,.8); ax.axhline(1,color='black',ls='--',lw=.7)
            if valid_values and max(valid_values)/min(valid_values)>30: ax.set_yscale('log')
            elif valid_values: ax.set_ylim(0,max(1.2,max(valid_values)*1.12))
            if not valid_values: ax.text(.5,.5,'NO SUPPORTED CELLS',ha='center',transform=ax.transAxes,fontsize=10)
            ax.grid(alpha=.2); ax.legend(fontsize=6,loc='best',ncol=2)
            ax.set_xlabel('Pair Δr'); ax.set_ylabel('Normalized reco-single / gen')
        fig.text(.03,.025,'No EEC momentum weights in table. α = reco-single/gen in strict 0.1 < Δr < 0.4; correction = 1/ε.\n'
                 'Gaps are unsupported cells (≥10 raw gen and reco pairs required in cell and control). No smoothing/fits; training-map uncertainty not evaluated.\n'
                 'Candidate only; not installed or qualified. The same residual factor is applied once for n=1 and n=2.',fontsize=9)
        fig.tight_layout(rect=(0,.08,1,.92))
        path=destination/f'C{activity}_{"independent" if j=="independent" else "J"+str(j)}_all_track_bins.pdf'
        fig.savefig(path);plt.close(fig);paths.append(path)
    fig,axes=plt.subplots(2,2,figsize=(12,9))
    for ax,j in zip(axes.flat,('independent',4,5,6)):
        values=[]
        for activity,bounds in enumerate(((0,30),(30,50),(50,90),(90,100))):
            line=sorted([r for r in groups[(activity,j)] if r['pt_high_low']==6 and r['pt_low_low']==3],key=lambda r:r['dr_bin'])
            x=[(r['delta_r_low']+r['delta_r_high'])/2 for r in line]
            y=[r['normalized_efficiency'] if r['supported'] else np.nan for r in line]
            values.extend(v for v in y if math.isfinite(v))
            ax.plot(x,y,'o-',ms=3,lw=1,label=f'{bounds[0]}–{bounds[1]}%')
        ax.set_title('AN method 1: jet-independent' if j=='independent' else f'AN method 2: jets {jet[j]:g}–{jet[j+1]:g} GeV')
        ax.set_xscale('log');ax.set_xlim(.004,.8);ax.axhline(1,color='black',ls='--',lw=.8)
        if values and max(values)/min(values)>30:ax.set_yscale('log')
        elif values:ax.set_ylim(0,max(1.2,max(values)*1.12))
        if not values:ax.text(.5,.5,'NO SUPPORTED CELLS',ha='center',transform=ax.transAxes)
        ax.grid(alpha=.2);ax.legend(fontsize=9);ax.set_xlabel('Pair Δr');ax.set_ylabel('Normalized reco-single / gen')
    fig.suptitle(f'OO MC {wp}: AN7.5.1 example, high pT 6–8 / low pT 3–4 GeV\n'
                 f'PARTIAL: {coverage["forests"]} forests / {coverage["source_events"]:,} events; fold 0 training',fontsize=14)
    fig.text(.06,.035,'No momentum weights; strict0.1<Δr<0.4 control normalization. Gaps are unsupported; no smoothing or fits.\n'
             'Candidate residual ratios, not absolute efficiencies. Training-map uncertainty not evaluated; no payload qualification.',fontsize=10)
    fig.tight_layout(rect=(0,.09,1,.92));path=destination/'AN751_pt6to8_pt3to4.pdf'
    fig.savefig(path);plt.close(fig);paths.append(path)
    return paths


def closure_csv(result, statistics, target):
    sys.path.insert(0,str(CORE)); import plot_closure as original
    jets={tuple(r['key']):r['weighted_jets'] for r in result['jet_event_sums']}
    rows=[]; dr=result['binning']['dr_support']
    for row in result['holdout_spectra']:
        key=tuple(row['key']); stat=statistics[key]; j,n,selection,b=key[2:]
        if result['binning']['jet'][j]<40 or result['binning']['jet'][j+1]>160:continue
        denominator=jets.get(('OO','R04',j,selection),0)
        for field in original.FIELDS:
            value=row.get(field); supported=value is not None
            partial=row.get(original.EVENT_FIELDS.get(field,field))
            normalization=denominator*(dr[b+1]-dr[b])
            rows.append(dict(jet_bin=j,n=n,selection=selection,track_threshold=result['requested_track_pt_min'],
                 delta_r_low=dr[b],delta_r_high=dr[b+1],field=field,complete=int(supported),raw_sum=value,
                 per_weighted_jet_density=value/normalization if supported and normalization>0 else None,
                 event_error=math.sqrt(stat[field+'2'])/normalization if supported and normalization>0 else None,
                 ratio_to_truth=value/row['gen'] if supported and row['gen']>0 else None,
                 ratio_event_error=original.ratio_error(stat,field,value,row['gen']) if supported and row['gen']>0 else None,
                 partial_supported_sum=partial if not supported else None,truth_sum=row['gen'],weighted_jets=denominator,
                 masked_pairs=row['masked_pairs'],fallback_pairs=row['fallback_pairs'],status=row['status']))
    with target.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    return len(rows)


def validate_closure_root(ROOT, result, statistics, path):
    """Compare stored ROOT bins/errors to independent reduced sums and moments."""
    handle=ROOT.TFile.Open(str(path),'READ')
    if not handle or handle.IsZombie():raise ValueError('Unreadable closure ROOT')
    fields=('gen','raw','single','pair','pair_jet_independent')
    normalizers={tuple(r['key']):r['weighted_jets'] for r in result['jet_event_sums']}
    dr=result['binning']['dr_support'];checked=0
    for row in result['holdout_spectra']:
        key=tuple(row['key']);b=key[-1];stat=statistics[key]
        count=normalizers.get(('OO','R04',key[2],key[4]),0.)
        scale=(1./count if count>0 else 1.)/(dr[b+1]-dr[b])
        directory='closure/'+'_'.join(str(v) for v in key[:-1])
        for field in fields:
            hist=handle.Get(directory+'/'+field)
            if not hist:raise ValueError('Missing closure histogram '+directory+'/'+field)
            value=row.get(field);actual=hist.GetBinContent(b+1);error=hist.GetBinError(b+1)
            if value is None:
                if not math.isnan(actual) or error!=0:raise ValueError('Masked closure yield became finite')
            else:
                wanted=value*scale;wanted_error=math.sqrt(stat[field+'2'])*scale
                if not math.isclose(actual,wanted,rel_tol=2e-12,abs_tol=1e-12):raise ValueError('Closure sum mismatch')
                if not math.isclose(error,wanted_error,rel_tol=2e-12,abs_tol=1e-12):raise ValueError('Closure error mismatch')
            if not math.isclose(hist.GetXaxis().GetBinLowEdge(b+1),dr[b],abs_tol=1e-14):raise ValueError('Closure axis mismatch')
            checked+=1
    handle.Close()
    return {'status':'PASS_ALL_STORED_CLOSURE_BINS','bin_content_error_checks':checked}


def render(output, work):
    sys.path.insert(0,str(CORE))
    import batch_pairs as batch
    import batch_plot
    import plot_closure as original
    import pair_counts as physics
    physics.configure_profile('preapproval-v6')
    ROOT=original.root_setup()
    sources=json.loads((output/'provenance/sources.json').read_text())
    results={}; all_pdfs=[]
    for wp in WPS:
        coverage=sources['working_points'][wp]
        training=batch.read_json(output/wp/'training.json.gz')
        scratch=work/wp/'render';scratch.mkdir(parents=True,exist_ok=True)
        tables=scratch/'tables';tables.mkdir(exist_ok=True)
        original.write_tables(ROOT,training,tables)
        payload=next(tables.glob('trackPairEfficiencyCorrection_*.root'))
        rows,audit=map_csv(ROOT,training,payload,tables,wp)
        maps=plot_maps(rows,training,tables,wp,coverage)
        write(tables/'validation.json',audit)
        final_tables=output/wp/'tables';shutil.copytree(tables,final_tables,dirs_exist_ok=True)
        all_pdfs.extend(final_tables/p.name for p in maps)
        results[wp]={'source_coverage':coverage,'events':training['event_counts'],'identity_audit':training['identity_audit'],
                     'table_validation':audit,'closure':[]}
        for threshold in (2.,2.5,3.):
            tag=f'track{threshold:g}'; result=batch.read_json(output/wp/tag/'candidate.json.gz')
            statistics,_,_,_=batch_plot.prepare_statistics(result,absolute_only=True)
            # Restrict plots to native jet selection, retaining all other cells in candidate JSON/tables.
            result['holdout_spectra']=[r for r in result['holdout_spectra'] if 40<=result['binning']['jet'][r['key'][2]] and result['binning']['jet'][r['key'][2]+1]<=160]
            text=(CORE/'plot_closure.py').read_text()
            text=text.replace("if result.get('profile') == 'preapproval-v6':canvas.SaveAs(str(filename.with_suffix('.png')))", '# PDF-only requested; source histogram values unchanged')
            text=text.replace("'Candidate map; no closure qualification'",repr(f'PARTIAL: {coverage["forests"]} forests, {coverage["source_events"]} source events; {wp}'))
            text=text.replace("'p_{T,track}>2 GeV, |#eta|<2.4; independent validation events'",repr(f'p_{{T,track}}>{threshold:g} GeV, |#eta|<2.4; independent validation events'))
            patched=output/'provenance'/f'plot_closure_{wp}_{tag}.py';patched.write_text(text)
            module=types.ModuleType('oomc_closure_'+wp+tag);module.__file__=str(CORE/'plot_closure.py')
            exec(compile(text,str(patched),'exec'),module.__dict__)
            directory=scratch/tag;directory.mkdir(exist_ok=True)
            rootfile=ROOT.TFile(str(directory/'closure.root'),'RECREATE')
            reports=module.draw_closure(ROOT,result,directory,rootfile,statistics_override=statistics)
            rootfile.cd();module.put_json(ROOT,'Provenance',{'coverage':coverage,'threshold':threshold,
                'candidate_sha256':sha(output/wp/tag/'candidate.json.gz'),'uncertainties':result['covariance_status'],
                'status':'PARTIAL_CANDIDATE_NOT_QUALIFIED','shape_status':result['shape_status']})
            rootfile.Close()
            count=closure_csv(result,statistics,directory/'closure_bins.csv')
            root_validation=validate_closure_root(ROOT,result,statistics,directory/'closure.root')
            write(directory/'validation.json',{'status':'PASS_RENDERING_NOT_PHYSICS_CLOSURE','plots':len(reports),'csv_rows':count,
                  'root_validation':root_validation,
                  'candidate_sha256':sha(output/wp/tag/'candidate.json.gz'),'threshold':threshold,'event_counts':result['event_counts'],
                  'unsupported_holdout_bins':len(result['unsupported_holdout_bins']),'shape_status':result['shape_status'],
                  'uncertainties':result['covariance_status'],'reports':reports})
            final=output/wp/tag/'closure';shutil.copytree(directory,final,dirs_exist_ok=True)
            all_pdfs.extend(sorted(final.glob('*.pdf')))
            results[wp]['closure'].append({'threshold':threshold,'plots':len(reports),'csv_rows':count,'unsupported_bins':len(result['unsupported_holdout_bins'])})
            print('RENDER_PASS',wp,threshold,len(reports),flush=True)
    for path in all_pdfs:
        info=subprocess.check_output(['pdfinfo',str(path)],text=True)
        if int(re.search(r'^Pages:\s+(\d+)',info,re.M).group(1))!=1:
            raise ValueError('Expected single-page individual PDF')
    atlas=output/'all_pair_tables_and_holdout_closure.pdf'
    subprocess.run(['pdfunite',*[str(p) for p in all_pdfs],str(atlas)],check=True)
    atlas_info=subprocess.check_output(['pdfinfo',str(atlas)],text=True)
    atlas_pages=int(re.search(r'^Pages:\s+(\d+)',atlas_info,re.M).group(1))
    if atlas_pages!=len(all_pdfs):raise ValueError('Atlas page count differs')
    if list(output.rglob('*.png')):raise ValueError('Unexpected PNG output')
    coverage_rows=[]
    for wp,data in results.items():
        counts=data['events'];coverage=data['source_coverage']
        for threshold in (.5,1.,1.5,2.,2.5,3.):
            for lo,hi in zip((5,10,20,40,80,120,160,200,300,500),(10,20,40,80,120,160,200,300,500,5020)):
                supported=threshold>=2 and lo>=40 and hi<=160
                coverage_rows.append(dict(working_point=wp,campaign_scope='PARTIAL',forests=coverage['forests'],
                    source_events=counts['raw'],selected_events=counts['selected'],training_events=counts['train'],
                    holdout_events=counts['holdout'],requested_track_threshold=threshold,jet_low=lo,jet_high=hi,
                    status='AVAILABLE_WITH_BIN_MASKS' if supported else 'UNSUPPORTED_SOURCE_SELECTION',
                    reason='' if supported else ('EXPORTED_TRACKS_REQUIRE_PT_GT_2' if threshold<2 else 'EXPORTED_JETS_REQUIRE_40_TO_160')))
    with (output/'coverage.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(coverage_rows[0]));writer.writeheader();writer.writerows(coverage_rows)
    manifest={'status':'PASS_SOFTWARE_PARTIAL_CANDIDATES_NOT_QUALIFIED','source_inventory_sha256':sha(INVENTORY),
              'driver_sha256':sha(__file__),'ROOT_version':ROOT.gROOT.GetVersion(),'working_points':results,
              'individual_pdfs':len(all_pdfs),'atlas_pages':atlas_pages,
              'unsupported_requests':{'jet_bins':'Only40–80,80–120,120–160 supported by source exports',
                'track_thresholds':[.5,1.,1.5],'reason':'Native exported tracks strictly pT>2 GeV; no lower-threshold measurement'},
              'table_momentum_power':0,'closure_powers':[1,2],'closure_thresholds':[2,2.5,3],
              'training_uncertainty':'NOT_EVALUATED','production_payload_changed':False,
              'pdfs':[{'path':str(p.relative_to(output)),'sha256':sha(p)} for p in all_pdfs],
              'atlas_sha256':sha(atlas)}
    write(output/'manifest.json',manifest)
    shutil.copy2(__file__,output/'provenance'/Path(__file__).name)
    (output/'README.txt').write_text('OO residual track-pair efficiency candidates from the latest PARTIAL paired exports.\n'
        'Nominal:2 forests/242000 raw events; Loose:2/264000; Tight:1/108000. These are different source subsets, not controlled working-point comparisons.\n'
        'AN2023_081_v13 Sec7.5.1 methods1/2: n=0 counts, high/low particle-pT bins, source centrality, common reconstructed jet selection.\n'
        'BOTH methods are available: method1 uses full selected-event gen/reco tracks once per event, high-pT trigger |eta|<1.6 and associated |eta|<2.4; method2 uses tracks in common selected reconstructed jets. Method1 is not a sum or average of jet bins.\n'
        'Control normalization uses actual pair coordinates strictly0.1<DeltaR<0.4. Tables store epsilon=reco_single/(alpha*gen); runtime correction is its inverse.\n'
        'Only pT>2 tracks and jets40–160 are available. Tables retain all native bins with explicit unsupported masks; no invented lower-threshold result.\n'
        'Fold0 trains, fold1 validates; exact physical identities audited. Holdout plots include inclusive0–100 and four centrality intervals, n1/n2, thresholds2/2.5/3.\n'
        'Inherited source policy: generator normalization factor1 (stored event weights not applied), fitted vertex and OO centrality weights; no new cross-section normalization claim. Native single-track payload retains its6.1GeV lookup cap and physical detector eta/source hiBin.\n'
        'No smoothing, fitting, clamping, or unity fallback. Unsupported near-jet cells use only supported independent cells; otherwise corrected whole-bin yields remain unavailable.\n'
        'Open points are supported partial contributions. Conditional common-event errors omit finite-training-map uncertainty and jet-normalizer fluctuations.\n'
        'Native32dR edges do not contain literal.008 and.4; normalized-shape closure is therefore not evaluated. Absolute per-weighted-jet closure is retained.\n'
        'Software PASS is not physics closure or payload qualification. No production correction was installed. All figures are PDFs; ROOT/CSV/JSON preserve tables, counts, masks, moments and provenance.\n')
    artifact_index={str(p.relative_to(output)):{'sha256':sha(p),'size_bytes':p.stat().st_size}
                   for p in output.rglob('*') if p.is_file() and p.name!='artifact_index.json' and '.tmp' not in p.name}
    write(output/'provenance/artifact_index.json',{'status':'PASS','files':artifact_index,
          'JDrawer_sha256':sha(REPO/'plotting/JDrawer.h'),
          'AN_source':'/eos/home-j/jvelazqu/HIN/Plan/AN2023_081_v13.pdf',
          'AN_sha256':sha('/eos/home-j/jvelazqu/HIN/Plan/AN2023_081_v13.pdf')})
    print('OOMC_PAIR_TABLES_PASS',len(all_pdfs),'individual PDFs',flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT)
    parser.add_argument('--work', type=Path, default=WORK)
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--stage', choices=('prepare', 'train', 'holdout', 'render', 'all'), default='all')
    parser.add_argument('--internal-closure', nargs=4)
    args = parser.parse_args()
    if args.internal_closure:
        closure_worker(*args.internal_closure[:3], float(args.internal_closure[3])); return
    output = args.output.resolve(); work = args.work.resolve()
    if args.stage in ('all', 'prepare'): prepare(output, work)
    if args.stage in ('all', 'train'): train(output, work, args.workers)
    if args.stage in ('all', 'holdout'): holdout(output, work, args.workers)
    if args.stage in ('all', 'render'):
        render(output, work)


if __name__ == '__main__':
    main()
