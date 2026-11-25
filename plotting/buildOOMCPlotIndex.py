#!/usr/bin/env python3
"""Build a local navigation index and verify the completed latest OOMC PDF suite."""
from pathlib import Path
import concurrent.futures,csv,datetime,hashlib,html,json,re,shutil,subprocess
BASE=Path(__file__).resolve().parents[1];OUT=BASE/'figures/OOMC';SRC=BASE/'projected/OOMC_20261120'
FAMILIES={
 'background':('Background closure and decomposition','Full 817 forests / 99,668,000 events; GenGen, n1/n2; mixed and perpendicular subtraction, origin decomposition, reflected diagnostics. AN 7.2–7.4 and 8.1.'),
 'jet_qa':('Jet QA','Full inclusive and partial centrality-split QA; selections and exposure labels are on the plots. AN 5.3.'),
 'jet_response':('Jet response','Native matched response from truth guard 5/10, inclusive and partial split. Coarse stored matrices cannot replace fitted JES/JER. AN 5.2 and 7.5.2.'),
 'unfolding':('Unfolding response and validation','Independent A/B training/validation in both directions using a NumPy iterative-Bayes diagnostic; response-defined truth, iteration scan and refolding. AN 7.5.2–7.5.6. Not a full corrected-EEC closure.'),
 'tracking_closure':('Tracking and EEC tracking closures','Single-track pT/eta/phi and paired RecoReco/RecoGen EEC diagnostics before residual pair correction. Full inclusive plus partial split and partial Nominal/Loose/Tight samples. AN 6.2 and 7.5.1.'),
 'tracking_pair_efficiency':('Pair-efficiency tables and holdout closures','Jet-independent and jet-dependent n=0 candidate tables, support masks, and event-correlated independent holdout checks. Partial samples; candidates are not installed production payloads. AN 7.5.1.'),
 'pair_response':('Matched-pair response','Angle and momentum response; actual track thresholds 0.5,1,1.5,2,2.5,3; n1/n2. Complete inclusive and partial split. A matched-pair response is not efficiency.'),
 'reconstruction_comparisons':('Reconstruction effects','GenGen, GenReco, RecoGen on common event normalization before subtraction/pair correction/unfolding. AN 7.5.2.'),
}
QUICK={
 'background':['n1/background_closure_all_centralities.pdf','n1/signal_closure_all_centralities.pdf','n1/truth_decomposition_all_centralities.pdf','n2/signal_closure_all_centralities.pdf'],
 'jet_qa':['OO_MC_integrated_jetResponse/jet_qa.pdf','OO_MC_split_GenGen_allCones_fast/jet_qa.pdf'],
 'jet_response':['integrated_truthGuard5_C0_minus1_100/jet_response_and_closure.pdf','integrated_truthGuard10_C0_minus1_100/jet_response_and_closure.pdf'],
 'unfolding':['integrated_truthGuard5_C0_minus1_100_n1_track2/eec_response_and_closure.pdf','integrated_truthGuard10_C0_minus1_100_n2_track2/eec_response_and_closure.pdf'],
 'tracking_pair_efficiency':['all_pair_tables_and_holdout_closure.pdf','Nominal/tables/trackPairEfficiencyCorrection_OO_run3-an751-v6-32dr-lowpt.root','Nominal/tables/all_table_cells.csv','Loose/tables/trackPairEfficiencyCorrection_OO_run3-an751-v6-32dr-lowpt.root','Tight/tables/trackPairEfficiencyCorrection_OO_run3-an751-v6-32dr-lowpt.root'],
 'tracking_closure':['all_plots.pdf'], 'pair_response':['all_plots.pdf'], 'reconstruction_comparisons':['all_plots.pdf']}
LIMITS=[
 'The full inclusive sample contains 817 forests and 99,668,000 processed events. Reusing it in different analyses does not multiply the event count.',
 'Full centrality-split GenGen background is available. Most other centrality-split response/comparison inputs have only 2 forests / 73,000 events; split jetQA has 7 forests / 680,000 events. Each plot identifies its coverage.',
 'Pair-table source exposure: Nominal 2 forests / 242,000 events, Loose 2 / 264,000, Tight 1 / 108,000. Source subsets differ across working points. Tables use separate event folds for training and holdout validation.',
 'EEC, background and unfolding pair inputs have an effective track-pT floor of 2 GeV: requested 0.5, 1, 1.5 GeV thresholds add no lower-pT pairs. Matched-pair response and single-track histograms have separately verified lower-pT support.',
 'The main EEC selections start at 40 GeV jets. Pair-table jet-dependent inputs cover 40–160 GeV only. Missing or empty regions are masked/reported, never extrapolated.',
 'The category named integrated_jetResponse was run with MatchJets=0 and supplies QA. Jet response is obtained from populated truthGuard unfolding inputs. Fine matched JES/JER histograms are absent; no unbiased Gaussian JES/JER fit is claimed.',
 'Reflected-cone yield/origin studies are included where supported, but no OO reflected-cone scale calibration is available. They are explicitly uncalibrated diagnostics.',
 'Unfolding validation uses the response-defined truth population (matched truth uses generator particles in the reco cone), not ordinary GenGen-cone truth. The NumPy iteration diagnostic is not a tuned production RooUnfold result. No full background+tracking+unfolding EEC closure is claimed.',
 'Inherited event-weight policy: generator-event factor remains 1; configured vertex/centrality weights are retained. These products do not establish cross-section normalization.',
 'Stored Sumw2 ratios are approximate where event covariance is unavailable. Pair-table holdout closure has the documented event covariance; training-map uncertainty and systematic uncertainties are not thereby included.',
]

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()

PAGE_CACHE={}

def pdfmeta(p):
 cached=PAGE_CACHE.get(str(p.resolve()))
 if cached is not None:
  if 'bytes' in cached: assert p.stat().st_size==cached['bytes'], p
  return {'path':str(p.relative_to(OUT)),'family':p.relative_to(OUT).parts[0],'pages':cached['pages'],'bytes':p.stat().st_size}
 q=subprocess.run(['pdfinfo',str(p)],capture_output=True,text=True)
 if q.returncode:raise RuntimeError(str(p)+'\n'+q.stderr)
 m=re.search(r'^Pages:\s+(\d+)',q.stdout,re.M);assert m,p
 with p.open('rb') as f:
  assert f.read(5)==b'%PDF-',p
  f.seek(max(0,p.stat().st_size-2048));assert b'%%EOF' in f.read(),p
 return {'path':str(p.relative_to(OUT)),'family':p.relative_to(OUT).parts[0],'pages':int(m.group(1)),'bytes':p.stat().st_size}

def main():
 OUT.mkdir(exist_ok=True)
 # Reuse completed family audits rather than rerun their exhaustive validation.
 bg=json.loads((OUT/'background/manifest.json').read_text())
 assert bg['status']=='PASS' and bg.get('reflected_cone_qa',{}).get('status')=='PASS'
 for row in json.loads((OUT/'background/artifacts.json').read_text()):
  PAGE_CACHE[str((OUT/'background'/row['path']).resolve())]={'pages':row['pages'],'bytes':row['bytes']}
 for family in ['jet_qa','jet_response','unfolding']:
  done=json.loads((OUT/family/'completion.json').read_text());assert done['status']=='PASS_ARTIFACTS'
  for row in done['pdfs']:
   PAGE_CACHE[str((BASE/row['path']).resolve())]={'pages':row['pages'],'bytes':row['size_bytes']}
 table=json.loads((OUT/'tracking_pair_efficiency/manifest.json').read_text())
 assert table['status']=='PASS_SOFTWARE_PARTIAL_CANDIDATES_NOT_QUALIFIED'
 for row in table['pdfs']: PAGE_CACHE[str((OUT/'tracking_pair_efficiency'/row['path']).resolve())]={'pages':1}
 PAGE_CACHE[str((OUT/'tracking_pair_efficiency/all_pair_tables_and_holdout_closure.pdf').resolve())]={'pages':table['atlas_pages']}
 for family in ['tracking_closure','pair_response','reconstruction_comparisons']:
  assert json.loads((OUT/family/'verification.json').read_text())['status']=='PASS'
 previous=OUT/'plot_catalog.csv'
 if previous.exists():
  for row in csv.DictReader(previous.open()):
   if row['family'] in ['tracking_closure','pair_response','reconstruction_comparisons']:
    PAGE_CACHE[str((OUT/row['path']).resolve())]={'pages':int(row['pages']),'bytes':int(row['bytes'])}
 pdfs=sorted(OUT.rglob('*.pdf'))
 assert pdfs
 assert not list(OUT.rglob('*.png')),'PNG figure products found'
 with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:records=list(ex.map(pdfmeta,pdfs))
 for family in FAMILIES:assert any(r['family']==family for r in records),family
 with (OUT/'plot_catalog.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=['family','path','pages','bytes']);w.writeheader();w.writerows(records)
 shutil.copyfile(SRC/'coverage.csv',OUT/'source_coverage.csv')
 note=Path('/eos/home-j/jvelazqu/HIN/Plan/AN2023_081_v13.pdf')
 provenance={'created_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'PASS','pdf_files':len(records),'reused_family_pdf_audits':len(PAGE_CACHE),'pdf_pages_including_atlas_duplicates':sum(r['pages'] for r in records),'figure_format':'PDF only','source_merge_manifest':str(SRC/'manifest.json'),'source_merge_manifest_sha256':sha(SRC/'manifest.json'),'analysis_note':str(note),'analysis_note_sha256':sha(note),'families':{},'limitations':LIMITS}
 lines=['OOMC latest-production plot collection','=====================================','',str(OUT),'','Start with index.html or browse the family atlases. Individual PDFs, numerical exports and provenance remain in each family folder.','', 'PbPb guidance: '+str(note),'Reviewed sections: 5.2–5.3, 6.2, 7.2–7.4, 7.5.1–7.5.6, 8.1 and 8.2. OO selections and available statistics are retained; PbPb-specific calibrations are not copied.','','CONTENTS']
 sections=[]
 for family,(title,description) in FAMILIES.items():
  rs=[r for r in records if r['family']==family];provenance['families'][family]={'pdf_files':len(rs),'pages_including_duplicates':sum(r['pages'] for r in rs)}
  lines.extend(['',title+' — '+family+'/',description,f"{len(rs)} PDF files; {sum(r['pages'] for r in rs)} pages including atlas duplicates."])
  links=[]
  for r in rs:
   rel=r['path'];label=rel[len(family)+1:]
   links.append(f'<li data-search="{html.escape((family+" "+label).lower(),quote=True)}"><a href="{html.escape(rel,quote=True)}">{html.escape(label)}</a> <small>{r["pages"]} page(s)</small></li>')
  aux=[p for p in (OUT/family).glob('*') if p.is_file() and p.suffix in ['.txt','.json','.csv','.root']]
  alinks=' · '.join(f'<a href="{html.escape(str(p.relative_to(OUT)),quote=True)}">{html.escape(p.name)}</a>' for p in sorted(aux))
  quick=' · '.join(f'<a href="{family}/{html.escape(q,quote=True)}">{html.escape(q)}</a>' for q in QUICK.get(family,[]) if (OUT/family/q).is_file())
  sections.append(f'<section><h2>{html.escape(title)}</h2><p>{html.escape(description)}</p><p><strong>Start here:</strong> {quick}</p><p class="aux">{alinks}</p><details><summary>{len(rs)} PDF files — expand to browse</summary><ul>'+''.join(links)+'</ul></details></section>')
 lines.extend(['','COVERAGE AND INTERPRETATION']+['- '+x for x in LIMITS]+['','VERIFICATION',f'All {len(records)} PDF files verified; completed family audits reused for {len(PAGE_CACHE)} PDFs and pdfinfo/header checks run for the remainder. No PNG products.','Individual family manifests document numerical checks, selections, support, and input hashes.','The source coverage CSV lists per-analysis exposure, not independent samples to sum.'])
 (OUT/'README.txt').write_text('\n'.join(lines)+'\n')
 (OUT/'collection_manifest.json').write_text(json.dumps(provenance,indent=2)+'\n')
 caveats=''.join('<li>'+html.escape(x)+'</li>' for x in LIMITS)
 page='''<!doctype html><html lang="en"><meta charset="utf-8"><title>OOMC plots — latest production</title><style>body{font:16px/1.5 system-ui,sans-serif;max-width:1150px;margin:35px auto;padding:0 22px;color:#202630}h1{font-size:28px}h2{font-size:21px;margin-bottom:8px}section{border-top:1px solid #ccd2d8;padding:18px 0}a{color:#164f96}small,.aux{color:#56616f;font-size:13px}li{margin:5px 0}input{box-sizing:border-box;width:100%;padding:12px;border:1px solid #9fa9b5;border-radius:6px;font-size:16px;position:sticky;top:12px;background:white}summary{cursor:pointer;font-weight:600}.intro{background:#eef4fb;border-radius:8px;padding:18px}</style><h1>OOMC: latest-production plots and tables</h1><div class="intro"><p>R=0.4, OO at 5.36 TeV. PDF figures follow the PbPb analysis note AN2023/081 v13, adapted to the actual OO inputs.</p><p><a href="README.txt">Readme and limitations</a> · <a href="plot_catalog.csv">PDF catalog</a> · <a href="source_coverage.csv">Source coverage</a> · <a href="collection_manifest.json">Verification and provenance</a></p></div><p>Use family atlases for browsing and individual PDFs for presentations. Numerical ROOT/CSV products are linked within the families.</p><input id="filter" placeholder="Filter PDF names, e.g. n1, C0-30, track2, closure…" aria-label="Filter plots">'''+''.join(sections)+'<section><h2>Coverage and interpretation</h2><ul>'+caveats+'''</ul></section><script>document.getElementById('filter').addEventListener('input',function(){let q=this.value.toLowerCase();document.querySelectorAll('li[data-search]').forEach(e=>e.hidden=!e.dataset.search.includes(q));document.querySelectorAll('details').forEach(e=>{if(q)e.open=true;});});</script></html>'''
 (OUT/'index.html').write_text(page)
 print(json.dumps({'status':'PASS','pdfs':len(records),'pages_including_duplicates':sum(r['pages'] for r in records),'families':provenance['families']},indent=2))
if __name__=='__main__':main()
