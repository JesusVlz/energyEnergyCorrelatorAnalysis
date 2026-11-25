#!/usr/bin/env python3
"""Build a local navigable index of actual ROOT plots and workflow status."""
import datetime,html,json,os
from pathlib import Path
REPO=Path(__file__).resolve().parents[1]
OUT=REPO/'figures/OO_pp_MC_fullReview_20261116'

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    style='body{font:16px system-ui;margin:2em;max-width:1500px;color:#17202a}a{color:#145ca1}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:1em}img{width:100%;height:260px;object-fit:contain}figure{margin:0;border:1px solid #ddd;padding:.6em}figcaption{overflow-wrap:anywhere;font-size:13px}summary{padding:1em;background:#eef3f7;cursor:pointer}code{overflow-wrap:anywhere}li{margin:.6em 0}'
    parts=['<!doctype html><meta charset="utf-8"><title>OO and pp MC full review</title><style>'+style+'</style><h1>OO and pp MC full review</h1><p>Updated '+datetime.datetime.now(datetime.timezone.utc).isoformat()+'</p><p>Jet pT minimum 10 GeV; six reporting intervals and all 11 stored intervals. Gen and Reco jets are separate. pp Jet ID is disabled in the new productions.</p><p>Tracking tables below are views of the supplied calibration payloads. Pair maps are candidates until their support and independent closure checks pass. Unfolding failures remain visible; no unsupported closure is declared.</p>']
    links=[('../FullClosure_20261115_v1/index.html','Full-sample unfolding: response matrices, iterations, refolding and support audits'),('../FullClosure_20261115_v1/manual_preview.html','Available unfolding diagnostic plots')]
    parts.append('<h2>Unfolding</h2><ul>'+''.join('<li><a href="'+u+'">'+t+'</a></li>' for u,t in links if (OUT/u).exists())+'</ul>')
    for folder,title in [('jetQA','Full-sample Gen/Reco jet QA'),('pairTables','Pair efficiency and held-out closure'),('pairPilot','Pair-efficiency pipeline preview — limited sample, not full MC'),('trackingTables','Single-track efficiency, fake, secondary and multiple rates')]:
        root=OUT/folder;parts.append('<h2>'+title+'</h2>')
        if folder=='pairTables' and (root/'review/index.html').exists():
            parts.append('<p><a href="pairTables/review/index.html">Full pair review: ROOT tables, CSV exports, OO/pp comparisons and closure status</a></p>')
        pngs=sorted(root.rglob('*.png')) if root.exists() else []
        if not pngs:parts.append('<p>Waiting for complete production and verified reduction. No placeholder figures.</p>');continue
        byparent={}
        for p in pngs:byparent.setdefault(p.parent,[]).append(p)
        for parent,files in byparent.items():
            label=str(parent.relative_to(root));parts.append('<details><summary>'+html.escape(label)+' — '+str(len(files))+' figures</summary><div class="grid">')
            for p in files:
                rel=p.relative_to(OUT).as_posix();pdf=p.with_suffix('.pdf')
                parts.append('<figure><a href="'+rel+'"><img loading="lazy" src="'+rel+'"></a><figcaption>'+html.escape(p.stem)+((' · <a href="'+pdf.relative_to(OUT).as_posix()+'">PDF</a>') if pdf.exists() else '')+'</figcaption></figure>')
            parts.append('</div><ul>')
            for p in sorted(parent.iterdir()):
                if p.suffix in ('.root','.csv','.json'):parts.append('<li><a href="'+p.relative_to(OUT).as_posix()+'">'+html.escape(p.name)+'</a></li>')
            parts.append('</ul></details>')
    parts.append('<h2>Workflow status</h2>')
    for name in ('status.json','pair_counts_status.json','pair_finalization_status.json'):
        p=OUT/name
        if p.exists():parts.append('<details><summary>'+name+'</summary><pre>'+html.escape(p.read_text())+'</pre></details>')
    parts.append('<p>Numerical ROOT files, CSV tables, support masks and source receipts accompany the figures. Candidate-map histogram zero errors do not represent evaluated training uncertainty.</p>')
    temporary=OUT/'index.tmp.html';temporary.write_text('\n'.join(parts));temporary.replace(OUT/'index.html')
    print(OUT/'index.html',flush=True)
if __name__=='__main__':main()
