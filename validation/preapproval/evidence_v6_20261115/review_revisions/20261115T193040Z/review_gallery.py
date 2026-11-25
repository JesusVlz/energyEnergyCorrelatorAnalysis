"""Index existing, receipt-bound pilot figures; no physics or plotting computation."""
import csv
import datetime
import hashlib
import html
import json
from pathlib import Path
from urllib.parse import urlsplit

SCOPES = ('OO_integrated', 'OO_0_30', 'OO_30_50', 'OO_50_90', 'pp_inclusive')
REPORTING_BINS = ((10,20), (20,30), (30,40), (40,80), (80,120), (120,160))
STORED_EDGES = (5,10,20,30,40,80,120,160,200,300,500,5020)
LABELS = {'OO_integrated':'OO integrated — native selected population; output axis [−1,100]',
          'OO_0_30':'OO 0–30%', 'OO_30_50':'OO 30–50%', 'OO_50_90':'OO 50–90%',
          'pp_inclusive':'pp reference — inclusive'}
PAIR_SELECTIONS = {'OO_integrated':'MB', 'OO_0_30':'C0_30', 'OO_30_50':'C30_50',
                   'OO_50_90':'C50_90', 'pp_inclusive':'ppRef'}
CONFIGS = {'OO_integrated':'OO_MC_integrated_Response_RecoGen_truthGuard5',
           'OO_0_30':'OO_MC_split_Response_RecoGen_truthGuard5',
           'OO_30_50':'OO_MC_split_Response_RecoGen_truthGuard5',
           'OO_50_90':'OO_MC_split_Response_RecoGen_truthGuard5',
           'pp_inclusive':'ppRef_MC_inclusive_Response_RecoGen_truthGuard5'}

def render_review(evidence, snapshot_time):
    evidence = Path(evidence)
    updated = datetime.datetime.now(datetime.timezone.utc).isoformat()
    rows = []
    def link(path, label):
        return '<a href="'+html.escape(str(path),quote=True)+'">'+html.escape(label)+'</a>'
    def local_links(stem, suffixes):
        return ' · '.join(link(stem+suffix, suffix[1:].upper()) for suffix in suffixes
                          if (evidence/(stem+suffix)).is_file())
    def text_file(relative):
        p=evidence/relative
        return p.read_text() if p.is_file() else ''
    def cell(stage, scope, power, lo, hi, observable, stem, reason='', numerical='', empty=False, detail=''):
        exists=(evidence/(stem+'.png')).is_file()
        state='EMPTY_PILOT_BIN' if empty else ('PILOT_FIGURE' if exists else 'MISSING_ARTIFACT')
        if not exists and reason and empty: state='EMPTY_PILOT_BIN'
        if not exists and not reason: reason='Figure has not been produced or is unavailable.'
        rows.append(dict(stage=stage,scope=scope,power=power,jet_low=lo,jet_high=hi,
                         observable=observable,status=state,artifact=stem+'.png' if exists else '',
                         reason=reason,numerical=numerical,qualification='NOT_PHYSICS_QUALIFIED'))
        label=observable+' · '+str(lo)+'–'+str(hi)+' GeV'
        result='<figure><figcaption>'+html.escape(label)+'</figcaption>'
        if exists:
            result+=link(stem+'.png','Open figure')+'<a href="'+html.escape(stem+'.png',quote=True)+'"><img src="'+html.escape(stem+'.png',quote=True)+'" loading="lazy" alt="'+html.escape(label,quote=True)+'"></a>'
            result+='<p>'+local_links(stem,('.pdf','.root','.csv'))+'</p>'
        if empty:result+='<p class="status">Empty pilot bin. '+html.escape(reason)+'</p>'
        elif not exists:result+='<p class="status">Missing artifact. '+html.escape(reason)+'</p>'
        if detail:result+='<p>'+html.escape(detail)+'</p>'
        if numerical and (evidence/numerical).is_file():result+='<p>'+link(numerical,'Numerical ROOT')+'</p>'
        return result+'</figure>'
    def overview(stem,label):
        if not (evidence/(stem+'.png')).is_file():return '<p>Missing overview: '+html.escape(label)+'</p>'
        return '<figure><figcaption>'+html.escape(label)+'</figcaption><a href="'+html.escape(stem+'.png',quote=True)+'"><img src="'+html.escape(stem+'.png',quote=True)+'" loading="lazy" alt="'+html.escape(label,quote=True)+'"></a><p>'+local_links(stem,('.pdf','.root','.csv'))+'</p></figure>'
    support={}
    support_file=evidence/'pair_count_pilot_result/reporting_support.csv'
    if support_file.is_file():
        with support_file.open() as f:
            support={(r['system'],r['scope'],int(r['power']),float(r['jet_low']),float(r['jet_high'])):r for r in csv.DictReader(f)}
    css='body{font:16px system-ui,sans-serif;max-width:1200px;margin:30px auto;padding:0 18px;color:#202124}a{color:#075a9c}nav{line-height:1.8}details{margin:18px 0;border:1px solid #ccd3da;border-radius:6px;padding:12px}summary{cursor:pointer;font-weight:600}h3{margin-top:24px}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(290px,1fr));gap:16px}figure{margin:0;padding:10px;border:1px solid #dce1e5;overflow-wrap:anywhere}figcaption{font-weight:600;margin-bottom:8px}img{display:block;width:100%;height:auto}figure p{font-size:14px}.status{background:#fff4d8;padding:10px}table{border-collapse:collapse;width:100%}td,th{padding:8px;border:1px solid #ccc;text-align:left}code{overflow-wrap:anywhere}small{color:#555}'
    parts=['<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Preapproval v6 — all reporting jet-pT bins</title><style>'+css+'</style></head><body>',
           '<h1>Preapproval v6 review</h1><p>All six reporting intervals: <strong>10–20, 20–30, 30–40, 40–80, 80–120, 120–160 GeV</strong>. Figures are pilot diagnostics; no physics qualification.</p>',
           '<p>The projected ROOT files retain all 11 stored intervals with edges <code>5, 10, 20, 30, 40, 80, 120, 160, 200, 300, 500, 5020 GeV</code>. The 5–10 and above-160 intervals provide migration support and are not additional reporting bins.</p>',
           '<p><small>Gallery updated '+html.escape(updated)+'. Campaign evidence snapshot '+html.escape(snapshot_time)+'. This gallery update does not refresh scheduler status.</small></p>',
           '<nav>'+ ' · '.join('<a href="#'+key+'">'+label+'</a>' for key,label in [('qa','Jet QA'),('pairs','Pair diagnostics'),('response','Response inputs'),('projected','Projected ROOT files')])+'</nav>',
           '<p>'+ ' · '.join(link(path,label) for path,label in [('task_report.txt','Task report'),('campaign_status.json','Campaign identities/status'),('jobs.csv','Actual job ledger'),('product_manifest.json','Product hashes'),('reporting_coverage.csv','Physics readiness'),('review_gallery_coverage.csv','Gallery coverage'),('systematic_readiness.csv','Systematic readiness'),('auxiliary_jobs.json','Scan/count receipts'),('task_files_and_commands.json','Files and commands'),('executed_commands.txt','Executed commands'),('next_commands.sh','Resume commands')])+'</p>',
           '<h2 id="qa">Jet QA</h2><p>Final-selected WTA jet η and φ, independent of EEC power. Empty bins are retained in the numerical files and shown explicitly below.</p>']
    for scope in SCOPES:
        parts+=['<details open><summary>'+html.escape(LABELS[scope])+'</summary><p>'+link('qa_pilots/'+scope+'_numerical.root','Numerical ROOT')+' · '+link('qa_pilots/'+scope+'_veto_events.csv','Veto event denominator')+'</p>']
        log=text_file('qa_pilots/'+scope+'.log')
        for lo,hi in REPORTING_BINS:
            parts+=['<h3>'+str(lo)+'–'+str(hi)+' GeV</h3><div class="grid">']
            for coordinate in ('Eta','Phi'):
                name='jet'+coordinate+'_'+str(lo)+'_'+str(hi)
                empty='EMPTY no figure for '+name in log
                parts.append(cell('Jet QA',scope,'independent',lo,hi,'Jet '+('η' if coordinate=='Eta' else 'φ'),
                                  'qa_pilots/'+scope+'_'+name,'Recorded as empty by the QA producer/plot log.' if empty else '',
                                  'qa_pilots/'+scope+'_numerical.root',empty))
            parts.append('</div>')
        parts.append('<details><summary>Selection, calibration and veto diagnostics</summary><div class="grid">')
        for suffix in ('selection_cumulative','selection_independent','calibration_fixed_jets','veto_occupancy_before','veto_occupancy_after','applied_veto_map'):
            parts.append(overview('qa_pilots/'+scope+'_'+suffix,suffix.replace('_',' ')))
        parts.append('</div></details></details>')
    parts+=['<h2 id="pairs">Tracking/pair correction diagnostics</h2><p>Nominal working point; independent holdout events; absolute yields only. Normalized-shape closure is blocked by absent exact normalization edges. Candidate maps are sparse and unqualified. Open squares show only supported reconstructed-pair contributions.</p>']
    for scope in SCOPES:
        system='pp' if scope=='pp_inclusive' else 'OO';selection=PAIR_SELECTIONS[scope]
        base='pair_count_pilot_result/'+system
        parts+=['<details open><summary>'+html.escape(LABELS[scope])+'</summary><p>'+link(base+'/closure.root','Numerical ROOT')+' · '+link(base+'/support_and_closure.json','Support and provenance')+'</p>']
        for lo,hi in REPORTING_BINS:
            j=next(i for i in range(len(STORED_EDGES)-1) if STORED_EDGES[i:i+2]==(lo,hi))
            parts+=['<h3>'+str(lo)+'–'+str(hi)+' GeV</h3><div class="grid">']
            for power in (1,2):
                row=support.get((system,selection,power,lo,hi));empty=bool(row and int(row['populated_bins'])==0)
                detail=('Populated angular bins: '+row['populated_bins']+'; bins with missing pair support: '+row['bins_with_missing_pair_support']+'.') if row else 'Support summary unavailable.'
                parts.append(cell('Pair diagnostics',scope,power,lo,hi,'EEC n='+str(power),base+'/'+system+'_R04_'+str(j)+'_'+str(power)+'_'+selection,
                                  'No populated angular bins in the saved support table.' if empty else '',base+'/closure.root',empty,detail))
            parts.append('</div>')
        parts.append('</details>')
    parts+=['<h2>OO background closure</h2><p>Generator-primary and bridge inputs are indexed. Extracted-signal closure remains pending. pp background studies are excluded.</p>',
           '<h2 id="response">Jet-pT unfolding: response inputs</h2><p>'+link('response_pilots/channels.json','Ten channels and both fold directions')+' · '+link('scan_pilot_result/receipt.json','Actual scan result')+'. The scan stopped at the held-out training-support gate. These are fold-A response-input figures, not unfolded spectra. The native jet response is independent of EEC power; the EEC response is power-dependent.</p>']
    for scope in SCOPES:
        for power in (1,2):
            channel=scope+'_n'+str(power);base='response_pilots/figures/'+channel
            log=text_file('response_pilots/'+CONFIGS[scope]+'/'+channel+'_plots.log')
            parts+=['<details open><summary>'+html.escape(LABELS[scope])+' · n='+str(power)+'</summary><h3>Full response matrices</h3><div class="grid">',
                    overview(base+'/nativeJetResponse','Ordinary jet migration — all 11 stored bins'),
                    overview(base+'/eecResponse','EEC response — all 352 flattened bins'),'</div><p>']
            for name in ('eecMeasured','eecTruth','storedCovariance'):
                if (evidence/(base+'/'+name+'.png')).is_file():parts.append(link(base+'/'+name+'.png',name)+' ('+local_links(base+'/'+name,('.pdf','.root','.csv'))+') · ')
            parts.append('</p>')
            for lo,hi in REPORTING_BINS:
                parts+=['<h3>'+str(lo)+'–'+str(hi)+' GeV</h3><div class="grid">']
                for direction,label in [('Reco','Fixed reconstructed jet pT'),('Gen','Fixed generator jet pT')]:
                    stem=base+'/nativeJetSlice_fixed'+direction+str(lo)+'-'+str(hi)
                    empty=not (evidence/(stem+'.png')).exists() and ('EMPTY_MATCHED_SLICE '+str(lo)+'-'+str(hi)) in log
                    parts.append(cell('Jet response slice',scope,power,lo,hi,label,stem,
                                      'Recorded as an empty matched-jet slice in the response plotting log.' if empty else '',base+'/nativeJetResponse.root',empty))
                parts.append('</div>')
            parts.append('</details>')
    parts+=['<h2 id="projected">Projected analysis ROOT files</h2><p>Each file contains the full stored jet-pT axis; there is no separate projected file per reporting interval. These links select accepted pilot products from the saved receipts. They are separate from the plot-specific ROOT files above.</p><table><thead><tr><th>Configuration</th><th>Projected files</th></tr></thead><tbody>']
    manifest=json.loads((evidence/'product_manifest.json').read_text())
    for product in manifest['products']:
        if product['family'] not in ('G0','U0') or product['phase']!='pilot':continue
        links=[]
        for artifact in product['artifacts']:
            if artifact['name'].startswith('product') and artifact['name'].endswith('.root'):
                path='/'+urlsplit(artifact['url']).path.lstrip('/')
                label=artifact['name']
                if product['family']=='U0':label+=' (fold '+('A' if artifact['name'].startswith('product0_') else 'B')+')'
                links.append(link(path,label))
        parts.append('<tr><td>'+html.escape(product['config'])+'</td><td>'+'<br>'.join(links)+'</td></tr>')
    parts+=['</tbody></table><p>'+link('product_manifest.json','Complete product manifest, including pair exports and other companion stages')+'</p>',
            '<h2>Full-chain readiness</h2><p>Qualified pair maps, supported unfolding and OO background adjustment remain required. Full shared-event and training covariance is unavailable. Additional thumbnails do not establish closure or qualification.</p></body></html>']
    with (evidence/'review_gallery_coverage.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    output=evidence/'review_index.html';output.write_text('\n'.join(parts))
    identity=dict(updated_utc=updated,campaign_snapshot_utc=snapshot_time,reporting_bins=REPORTING_BINS,
                  stored_edges=STORED_EDGES,coverage_cells=len(rows),new_physics_processing=False,
                  sources={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),Path(__file__).with_name('writeReviewIndex.py')]},
                  html_sha256=hashlib.sha256(output.read_bytes()).hexdigest())
    (evidence/'review_index_update.json').write_text(json.dumps(identity,indent=2)+'\n')
    return identity
