#!/usr/bin/env python3
"""Collect verified Nov 15-16 projections without changing their ROOT contents."""
import argparse, collections, csv, datetime, hashlib, html, io, json, os, re, shutil
from pathlib import Path
from urllib.parse import urlsplit

REPO = Path('/eos/home-j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis')
AFS = Path('/afs/cern.ch/user/j/jvelazqu/condor/production')
TAGS = ['FullClosure_20261115_v1', 'PreapprovalV6_20261115_v4',
        'PreapprovalV6_20261115_pairs_v5', 'PreapprovalV6_ppNoID_20261115_v2',
        'PreapprovalV6_ppPairsNoID_20261116_v1']
RUNTIME = Path('/tmp/jvelazqu/FullClosure_manual_20261116_v1/analysis/full_results')
OUT = REPO/'projected/Run3MC_20261115_20261116'
MODES = {0:'RecoReco', 1:'RecoGen', 2:'GenReco', 3:'GenGen'}


def read(path):
    return json.loads(Path(path).read_text())


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024*1024), b''): h.update(block)
    return h.hexdigest()


def path_of(url):
    return Path('/'+urlsplit(url).path.lstrip('/')) if '://' in url else Path(url)


def atomic_text(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name+'.tmp')
    temp.write_text(value)
    temp.replace(path)


def snapshot(path, relative):
    dest = OUT/'provenance'/relative
    value = Path(path).read_bytes()
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        if dest.read_bytes() != value: raise ValueError('Conflicting frozen provenance: '+str(dest))
    else: dest.write_bytes(value)
    return str(dest.relative_to(OUT))


def characteristics(config):
    s=config['settings']
    return dict(system=config['system'], sample=config['sample'], family=config['family'],
        config=config['id'], working_point=config['working_point'],
        jet_id='ON' if int(s['Run3JetID'][0]) else 'OFF',
        min_jet_pt=float(s['MinJetPtCut'][0]), jet_radius=float(s['JetRadius'][0]),
        jet_eta_max=float(s['JetEtaCut'][0]), min_track_pt=float(s['MinTrackPtCut'][0]),
        centrality_edges=list(map(float,s['CentralityBinEdges'])),
        jet_pt_edges=list(map(float,s['JetPtBinEdgesEEC'])),
        frozen_producer_settings=s, producer=config['producer'], qualification='DIAGNOSTIC_ONLY; no closure qualification implied')


def name_for(row, unit, scope):
    cid=row['config']
    if row['producer']=='pair_export': cid=cid.replace('_RecoReco','_'+row['mode'])
    return (cid+'__'+row['working_point']+'_JetID'+row['jet_id'].lower()+
        '_jetPtMin'+format(row['min_jet_pt'],'g')+'__'+unit+'_n'+str(row['power'])+
        '__'+scope+'_projected.root')


def collect():
    rows=[]; pending=[]; snapshots={}
    manifests={tag:read(AFS/tag/'manifest.json') for tag in TAGS}
    for tag,m in manifests.items():
        snapshots[Path(tag)/'manifest.json']=AFS/tag/'manifest.json'
        configs={c['id']:c for c in m['configurations']}
        for c in configs.values():
            if not c.get('submit_enabled'): continue
            folder=Path(m['output_root'])/c['sample']/c['id']/'pilot'
            for receipt_path in sorted(folder.glob('job*.run.json')):
                r=read(receipt_path)
                if r.get('status')!='PASS': continue
                if (r['campaign'],r['card_id'],r['phase'],r['archive_sha256'],r['card_sha256']) != (tag,c['id'],'pilot',m['archive_sha256'],c['pilot_card_sha256']):
                    raise ValueError('Pilot receipt differs from frozen campaign')
                receipts={p['output_sha256']:p for p in r.get('projections',[])}
                products=[a for a in r['artifacts'] if re.fullmatch(r'product\d+_n[12]\.root',a['name'])]
                if not products: continue
                provenance_rel=Path(tag)/c['id']/('pilot_job%05d.json'%r['shard'])
                snapshots[provenance_rel]=receipt_path
                snapshots[Path(tag)/c['id']/'pilot.input']=AFS/tag/c['pilot_card']
                for a in products:
                    projection=receipts[a['sha256']]
                    index,power=map(int,re.fullmatch(r'product(\d+)_n([12])\.root',a['name']).groups())
                    if projection['projected_power']!=power: raise ValueError('Power mismatch')
                    raw=[x for x in r['artifacts'] if x['sha256']==projection['input_sha256']]
                    if len(raw)!=1: raise ValueError('Ambiguous raw source')
                    row=dict(characteristics(c), campaign=tag, scope='PILOT',
                        mode=MODES[projection['mode']], power=power, fold=None,
                        source=str(path_of(a['url'])), sha256=a['sha256'], size_bytes=a['size'],
                        raw_source=str(path_of(raw[0]['url'])), raw_source_sha256=projection['input_sha256'],
                        source_receipt=str(receipt_path), source_receipt_sha256=digest(receipt_path),
                        provenance_receipt='provenance/'+str(provenance_rel), projection=projection,
                        input_files=r['inputs'], processed_events_before_fold=r['processed_expected'],
                        max_events_per_file=int(c['pilot_settings']['MaxEventsPerFile'][0]), merged=False)
                    if c['producer']=='folded':
                        row['fold']='AB'[index];unit='fold'+row['fold']
                    elif c['producer']=='pair_export':
                        row['effective_config']=c['id'].replace('_RecoReco','_'+row['mode'])
                        partner=configs[row['effective_config']]
                        snapshots[Path(tag)/row['effective_config']/'pilot.input']=AFS/tag/partner['pilot_card']
                        row['input_files']=[r['inputs'][index//2]]
                        row['processed_events_before_fold']=min(r['source_entries'][index//2],row['max_events_per_file'])
                        unit='forest%05d'%row['input_files'][0]['index']
                    else: unit='allInputs'
                    branch='pilots_legacy_ppJetIDon' if row['system']=='pp' and row['jet_id']=='ON' else 'pilots'
                    row['relative_path']=str(Path(branch)/tag/row['system']/c['family']/name_for(row,unit,'PILOT'))
                    rows.append(row)
    tag=TAGS[0];m=manifests[tag]
    for c in m['configurations']:
        cid=c['id'];base=Path(m['output_root'])/'closure_full'/cid
        for fold in 'AB':
            mid=cid+'__'+fold
            mr=Path(m['output_root'])/'merged_full'/c['sample']/mid/(mid+'.merge.json')
            for power in (1,2):
                source=base/'projected'/f'{fold}_n{power}.root'
                pr=RUNTIME/cid/f'project_{fold}_n{power}'/'projection_receipt.json'
                if not pr.exists():
                    pr=OUT/'provenance'/tag/cid/f'fold{fold}_n{power}.projection.json'
                if not source.exists() or not mr.exists() or not pr.exists():
                    pending.append(dict(campaign=tag,config=cid,fold=fold,power=power,status='AWAITING_VERIFIED_MERGED_PROJECTION',expected_source=str(source)))
                    continue
                merge=read(mr);proj=read(pr)
                if merge['status']!='COMPLETE' or merge['validation_status']!='PASS' or merge['missing_shards'] or len(merge['included_shards'])!=c['job_count']:
                    raise ValueError('Incomplete full merge '+cid)
                if proj['input_sha256']!=merge['artifact']['sha256']: raise ValueError('Projection input does not match merged source')
                row=dict(characteristics(c),campaign=tag,scope='FULL_MERGED',mode=MODES[int(c['settings']['McCorrelationType'][0])],power=power,fold=fold,
                    source=str(source),sha256=proj['output_sha256'],size_bytes=source.stat().st_size,
                    raw_source=merge['artifact']['path'],raw_source_sha256=merge['artifact']['sha256'],
                    source_receipt=str(pr),source_receipt_sha256=digest(pr),merged=True,
                    input_file_count=len(m['samples'][c['sample']]['inputs']),included_shards=merge['included_shards'],
                    processed_events_in_fold=merge['expected_totals']['all_events'],
                    identity_audit=merge['identity_audit'],projection=proj,
                    closure_status=read(base/'closure_receipt.json')['status'] if (base/'closure_receipt.json').exists() else 'SCAN_PENDING')
                rel=Path(tag)/cid/f'fold{fold}_n{power}.projection.json';snapshots[rel]=pr
                row['provenance_receipt']='provenance/'+str(rel)
                rel=Path(tag)/cid/f'fold{fold}.merge.json';snapshots[rel]=mr
                row['merge_receipt']='provenance/'+str(rel)
                snapshots[Path(tag)/cid/'production.input']=AFS/tag/c['card']
                scope='integrated' if 'integrated' in cid else ('centralitySplit' if 'split' in cid else 'inclusive')
                row['relative_path']=str(Path('merged_full')/tag/row['system']/scope/name_for(row,'fold'+fold,'FULLMERGED'))
                rows.append(row)
    tag='PreapprovalV6_20261115_v4';m=manifests[tag]
    shard_dir=REPO/'validation/preapproval/evidence_v6_20261115/OO_response_projections_shard0'
    for source in sorted(shard_dir.glob('*.root')):
        scope,fold,npower=source.stem.split('_');power=int(npower[1:])
        c=next(c for c in m['configurations'] if c['id']==f'OO_MC_{scope}_Response_RecoGen_truthGuard5')
        pr=shard_dir/(source.stem+'_receipt')/'projection_receipt.json';proj=read(pr)
        raw=Path(proj['input']);rp=raw.parent.parent.parent/'job00000.run.json';r=read(rp)
        if not any(a['sha256']==proj['input_sha256'] and path_of(a['url'])==raw for a in r['artifacts']):raise ValueError('Single-shard source mismatch')
        row=dict(characteristics(c),campaign=tag,scope='SINGLE_SHARD',mode='RecoGen',power=power,fold=fold,
            source=str(source),sha256=proj['output_sha256'],size_bytes=source.stat().st_size,
            raw_source=str(raw),raw_source_sha256=proj['input_sha256'],source_receipt=str(pr),source_receipt_sha256=digest(pr),
            input_files=r['inputs'],processed_events_before_fold=r['processed_expected'],shard=0,merged=False,projection=proj)
        rel=Path(tag)/c['id']/f'shard00000_fold{fold}_n{power}.projection.json';snapshots[rel]=pr
        row['provenance_receipt']='provenance/'+str(rel)
        snapshots[Path(tag)/c['id']/'shard00000.run.json']=rp
        row['relative_path']=str(Path('single_shard')/tag/'OO'/name_for(row,'shard00000_fold'+fold,'SINGLESHARD'))
        rows.append(row)
    if len({r['relative_path'] for r in rows})!=len(rows):raise ValueError('Duplicate destination')
    return rows,pending,snapshots


def verify_root(path, row):
    import ROOT
    # Use the mounted file directly. EOS automatic URL redirection can retain
    # the temporary pre-rename basename immediately after an atomic copy.
    f=ROOT.TFile(str(path),'READ')
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):raise ValueError('Invalid ROOT '+str(path))
    try:
        card=f.GetDirectory('JCard')
        if not card:raise ValueError('Missing projected JCard')
        for key,want in [('McCorrelationType',int(next(k for k,v in MODES.items() if v==row['mode']))),('WeightExponent',row['power']),('MinJetPtCut',row['min_jet_pt']),('Run3JetID',int(row['jet_id']=='ON'))]:
            obj=card.Get(key)
            if not obj or obj.GetNoElements()!=1 or abs(float(obj.GetMatrixArray()[0])-want)>1e-8:
                raise ValueError('Projected metadata mismatch '+key+' '+str(path))
        required=['jetPtUnfoldingResponse','oneDimensionalJetPtUnfoldingResponse','jetPtUnfoldingCovariance'] if row['family']=='U0' else ['energyEnergyCorrelator']
        for key in required:
            if not f.GetDirectory(key):raise ValueError('Missing projected directory '+key+' '+str(path))
        return dict(status='PASS',root_version=ROOT.gROOT.GetVersion(),top_level_keys=[k.GetName() for k in f.GetListOfKeys()])
    finally:f.Close()


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--dry-run',action='store_true');args=parser.parse_args()
    rows,pending,snapshots=collect()
    print(json.dumps(dict(files=len(rows),by_scope=dict(collections.Counter(r['scope'] for r in rows)),bytes=sum(r['size_bytes'] for r in rows),pending=len(pending))),flush=True)
    if args.dry_run:return
    import ROOT
    ROOT.gROOT.SetBatch(True)
    for i,row in enumerate(rows):
        source=Path(row['source']);target=OUT/row['relative_path']
        if source.stat().st_size!=row['size_bytes'] or digest(source)!=row['sha256']:raise ValueError('Source checksum mismatch '+str(source))
        target.parent.mkdir(parents=True,exist_ok=True)
        if target.exists():
            if digest(target)!=row['sha256']:raise ValueError('Conflicting target '+str(target))
        else:
            temp=target.with_suffix('.root.copying');shutil.copyfile(source,temp)
            if digest(temp)!=row['sha256']:raise ValueError('Copy checksum mismatch')
            temp.replace(target)
        row['root_validation']=verify_root(target,row)
        atomic_text(target.with_suffix('.provenance.json'),json.dumps(row,indent=2)+'\n')
        if (i+1)%20==0 or i+1==len(rows):print('VERIFIED',i+1,'/',len(rows),flush=True)
    for relative,source in snapshots.items():snapshot(source,relative)
    now=datetime.datetime.now(datetime.timezone.utc).isoformat()
    report=dict(schema_version=1,created_utc=now,directory=str(OUT),coverage='Canonical projected analysis products from the five Nov 15-16 campaigns and retained OO single-shard projections',
        copying='Physical byte-identical copies; original paths and contents preserved',
        source_contents_modified=False,files=rows,pending=pending,
        exclusions=['Unfolded/refolded curves and plot-only ROOT files remain in figures/ and validation/.','Tracking correction tables are calibration payloads, not projected analysis files.','Raw merged files are linked by provenance; A/B folds and integrated/split samples are not summed together.'])
    atomic_text(OUT/'manifest.json',json.dumps(report,indent=2)+'\n')
    columns=['relative_path','scope','campaign','system','family','working_point','mode','fold','power','jet_id','min_jet_pt','size_bytes','sha256','source','raw_source']
    stream=io.StringIO();writer=csv.DictWriter(stream,fieldnames=columns,extrasaction='ignore');writer.writeheader();writer.writerows(rows)
    atomic_text(OUT/'manifest.csv',stream.getvalue())
    counts=collections.Counter(r['scope'] for r in rows)
    summary=(f'Projected OO and pp MC products, 15-16 November 2026\nUpdated: {now}\n\n'+
        f'{len(rows)} verified ROOT copies; {counts["FULL_MERGED"]} full merged, {counts["PILOT"]} pilots, {counts["SINGLE_SHARD"]} single-shard checks.\n\n'+
        'merged_full/: projections of complete merged raw samples. Full means source inventory, not successful closure.\n'+
        'pilots/: capped pilot projections; not full MC.\n'+
        'pilots_legacy_ppJetIDon/: historical pp pilots with Jet ID ON; superseded for current pp analysis.\n'+
        'single_shard/: uncapped single-shard projections; not full MC.\n'+
        'provenance/: frozen campaign manifests, cards, native job receipts, and full-merge/projection receipts.\n\n'+
        'Names identify sample/selection, observable, actual Reco/Gen mode, tracking working point, Jet ID, minimum jet pT, fold or forest, energy power n, and processing stage.\n'+
        'The centralitySplit ROOT files contain all configured centrality intervals, recorded exactly in each sidecar.\n'+
        'A/B are independent physical-event folds. Keep them separate for closure; do not add integrated and centrality-split samples.\n'+
        'All ROOT contents are unchanged. Every copy was checked by SHA-256 and opened with ROOT; JCard mode, power, jet-pT cut, Jet ID and required projected directories were checked.\n'+
        'Source raw ROOT paths and SHA-256 values are in manifest.json and each .provenance.json.\n\n'+
        f'Pending full merged projections: {len(pending)}. Consult manifest.json. Re-run condor/organizeRecentProjections.py after publication to add them.\n'+
        'No incomplete source is labelled FULLMERGED. No additional histogram summing or analysis processing is performed by this organizer.\n')
    atomic_text(OUT/'README.txt',summary)
    parts=['<!doctype html><meta charset="utf-8"><title>Projected OO and pp MC files</title><style>body{font:15px system-ui;margin:2em}table{border-collapse:collapse}td,th{padding:.4em;border:1px solid #ddd}td:first-child{max-width:650px;overflow-wrap:anywhere}pre{white-space:pre-wrap}</style><h1>Projected OO and pp MC files: 15–16 November 2026</h1>',
        '<p><a href="README.txt">Readme</a> · <a href="manifest.csv">CSV inventory</a> · <a href="manifest.json">Full provenance manifest</a></p>', '<pre>'+html.escape(summary)+'</pre>']
    for scope in ['FULL_MERGED','PILOT','SINGLE_SHARD']:
        parts.append('<h2>'+scope+'</h2><table><tr><th>ROOT file</th><th>System</th><th>Jet ID</th><th>Mode</th><th>Power</th><th>Provenance</th></tr>')
        for r in sorted((r for r in rows if r['scope']==scope),key=lambda r:r['relative_path']):
            rel=r['relative_path'];parts.append('<tr><td><a href="'+rel+'">'+html.escape(rel)+'</a></td><td>'+r['system']+'</td><td>'+r['jet_id']+'</td><td>'+r['mode']+'</td><td>'+str(r['power'])+'</td><td><a href="'+str(Path(rel).with_suffix('.provenance.json'))+'">JSON</a></td></tr>')
        parts.append('</table>')
    atomic_text(OUT/'index.html','\n'.join(parts))
    print('ORGANIZED',OUT,flush=True)

if __name__=='__main__':main()
