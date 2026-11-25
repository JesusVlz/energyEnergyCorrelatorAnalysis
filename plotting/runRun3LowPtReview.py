#!/usr/bin/env python3
"""Render complete low-pT MC merges and audit projections and plotted numbers.

Run with figures/OO_ppRef_background_20261108/run_in_cmssw.sh python3
plotting/runRun3LowPtReview.py --stage reco|gen|project|background|index.
"""
import argparse, csv, fcntl, hashlib, html, json, math, re, shutil, subprocess
from datetime import datetime, timezone
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
import ROOT

REPO=Path(__file__).resolve().parents[1]
OUT=REPO/'figures/OO_pp_MC_lowPtReview_20261116'
PROJECTED=REPO/'projected/Run3MC_20261115_20261116/merged_full/LowPtBackground_20261116'
EOS=Path('/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu')
PAIRS=['SignalConePair','SignalReflectedConePair','ReflectedConePair','SignalMixedConePair','MixedConePair','SignalSecondMixedConePair','MixedMixedConePair','SecondMixedConePair','SignalPerpendicularConePair','PerpendicularConePair','SignalSecondPerpendicularConePair','PerpendicularPerpendicularConePair','SecondPerpendicularConePair']
EDGES=[5,10,20,30,40,80,120,160,200,300,500,5020]
RATIO_RHO=1.
GEN=[('OO_integrated_Gen','PreapprovalV6_20261115_v4','OOMC','OO_MC_integrated_EEC_GenGen'),('OO_split_Gen','PreapprovalV6_20261115_v4','OOMC','OO_MC_split_EEC_GenGen'),('pp_inclusive_Gen','PreapprovalV6_ppNoID_20261115_v2','ppMC','ppRef_MC_inclusive_EEC_GenGen_noJetID')]
SOURCES=['plotting/runRun3LowPtReview.py','plotting/plotOOppJussiComparison.C','plotting/plotRun3JetQA.C','plotting/plotRun3JetKinematicsAllBins.C','plotting/projectEEChistograms.C','plotting/EECHistogramManager.cxx','plotting/EECHistogramManager.h','plotting/EECCard.cxx','plotting/EECCard.h','plotting/JDrawer.h','plotting/DrawingClasses.so']

def digest(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 return h.hexdigest()
def save(path,d):
 path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')
def opened(path):
 # These inputs are mounted local paths. Avoid ROOT's automatic remote
 # redirection, which can see a stale EOS view immediately after a write.
 f=ROOT.TFile(str(path),'READ')
 if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):raise ValueError('Unreadable ROOT '+str(path))
 return f
def get(f,path):
 h=f.Get(path)
 if not h:raise ValueError('Missing '+str(f.GetName())+':'+path)
 return h
def vector(f,name):
 v=get(f,'JCard/'+name);return [float(v.GetMatrixArray()[i]) for i in range(v.GetNoElements())]
def close(a,b,where):
 if not math.isfinite(a) or not math.isclose(a,b,rel_tol=2e-9,abs_tol=1e-9):raise ValueError(f'{where}: {a} != {b}')
def macro(name,values,log):
 log.parent.mkdir(parents=True,exist_ok=True)
 cmd=['root','-l','-b','-q',name+'('+','.join(json.dumps(v) for v in values)+')']
 with log.open('w') as stream:subprocess.run(cmd,cwd=REPO,stdout=stream,stderr=subprocess.STDOUT,check=True)
 return cmd
def gen_input(item):
 label,campaign,sample,config=item
 raw=EOS/campaign/'merged_lowPtReview_20261116'/sample/config/(config+'.root')
 return label,raw,raw.with_suffix('.merge.json')
def verified(raw,report):
 d=json.loads(report.read_text());assert d['validation_status']=='PASS' and not d['missing_shards']
 assert raw.stat().st_size==d['artifact']['size_bytes'] and digest(raw)==d['artifact']['sha256']
 f=opened(raw)
 assert vector(f,'MinJetPtCut')==[10.] and vector(f,'JetPtBinEdgesEEC')==EDGES
 assert vector(f,'MaxEventsPerFile')[0]<=0
 if vector(f,'DataType')==[12.]:assert vector(f,'Run3JetID')==[0.]
 f.Close();return d

def qa(label,raw,report):
 d=verified(raw,report);dest=OUT/'jetQA'/label;dest.mkdir(parents=True,exist_ok=True)
 receipt=dest/'receipt.json';sig={'input_sha256':d['artifact']['sha256'],'macros':{s:digest(REPO/s) for s in SOURCES[2:4]}}
 if receipt.exists() and json.loads(receipt.read_text()).get('signature')==sig:return
 level='Gen' if label.endswith('Gen') else 'Reco'
 activities=[('inclusive',-1,100)] if label.startswith('pp') else ([('integrated',-1,100)] if 'integrated' in label else [('0_30',0,30),('30_50',30,50),('50_90',50,90)])
 commands=[]
 for name,lo,hi in activities:
  sub=dest/name;sub.mkdir(exist_ok=True)
  log=sub/'kinematics.log'
  commands.append(macro('plotting/plotRun3JetKinematicsAllBins.C',[str(raw),str(sub/level),level,lo,hi],log))
  assert 'VALIDATED_ALL_BINS' in log.read_text()
  if level=='Reco':commands.append(macro('plotting/plotRun3JetQA.C',[str(raw),str(sub/'jetQA'),lo,hi],sub/'selection.log'))
 pngs=list(dest.rglob('*.png'));assert len(pngs)==len(activities)*(34 if level=='Gen' else 52),(label,len(pngs))
 save(receipt,{'status':'PASS','signature':sig,'raw':str(raw),'merge_receipt':str(report),'source_files':len({url for r in d['leaf_inputs'] for url in r['input_urls']}),'expected_shards':d['expected_shards'],'plots':len(pngs),'commands':commands,'coverage':'All 11 stored intervals; six reporting intervals 10-160 GeV. 5-10 is outside selection; 500-5020 uses bounded native overflow.'})
 print('QA_PASS',label,len(pngs),flush=True)

def hpath(pair,cent,track,jet,subevent=-1):
 token=PAIRS[pair];return f'energyEnergyCorrelator/{token}/energyEnergyCorrelator{token}_C{cent}T{track}J{jet}'+(f'S{subevent}' if subevent>=0 else '')
def validate_projection(raw,path,n):
 source=opened(raw);target=opened(path)
 assert vector(target,'WeightExponent')==[n] and vector(target,'JetPtBinEdgesEEC')==EDGES
 sparse=get(source,'energyEnergyCorrelator');assert sparse.GetNdimensions()==7
 track=vector(source,'TrackPtBinEdgesEEC').index(2.);weight=vector(source,'WeightExponent').index(float(n))+1
 oo=vector(source,'DataType')==[10.];ncent=len(vector(source,'CentralityBinEdges'))-1
 pairs=range(13) if oo else [0];checks=0;histograms=0
 stabilization=[]
 for cent in range(ncent):
  for jet in range(len(EDGES)-1):
   for pair in pairs:
    for subevent in ([-1,0,1,3] if oo and pair==0 else [-1]):
     for axis in range(7):sparse.GetAxis(axis).SetRange(0,0)
     sparse.GetAxis(1).SetRange(jet+1,jet+1)
     sparse.GetAxis(2).SetRange(track+1,sparse.GetAxis(2).GetNbins()+1)
     sparse.GetAxis(3).SetRange(cent+1,cent+1);sparse.GetAxis(4).SetRange(pair+1,pair+1);sparse.GetAxis(6).SetRange(weight,weight)
     if subevent>=0:sparse.GetAxis(5).SetRange(subevent+1,3 if subevent==1 else subevent+1)
     expected=sparse.Projection(0,'E');expected.SetDirectory(0);expected.Scale(1.,'width')
     if pair in [2,4,6,7] and subevent==-1:
      lo,hi=expected.FindBin(.008),expected.FindBin(.39);area=expected.Integral(lo,hi,'width')
      before=[(expected.GetBinContent(b),expected.GetBinError(b)) for b in range(expected.GetNcells())]
      if area>0:
       sparse.GetAxis(1).SetRange(0,0);inclusive=sparse.Projection(0,'E');inclusive.SetDirectory(0);inclusive.Scale(1.,'width')
       norm=inclusive.Integral(lo,hi,'width');assert norm>0;inclusive.Scale(area/norm);expected=inclusive
     name=hpath(pair,cent,track,jet,subevent);actual=get(target,name)
     if pair in [2,4,6,7] and subevent==-1:
      for b,(v,e) in enumerate(before):stabilization.append([cent,jet,pair,b,expected.GetBinLowEdge(b),expected.GetBinLowEdge(b+1),v,e,expected.GetBinContent(b),expected.GetBinError(b),actual.GetBinContent(b),actual.GetBinError(b),area,expected.GetBinLowEdge(lo),expected.GetBinLowEdge(hi+1)])
     assert actual.GetNcells()==expected.GetNcells()
     for b in range(actual.GetNcells()):
      close(actual.GetBinContent(b),expected.GetBinContent(b),name+'/content');close(actual.GetBinError(b),expected.GetBinError(b),name+'/error');checks+=2
     histograms+=1
 source.Close();target.Close()
 if stabilization:
  with path.with_suffix('.stabilization.csv').open('w',newline='') as stream:
   writer=csv.writer(stream);writer.writerow(['centrality_index','jet_index','pair_index','angular_bin','dr_low','dr_high','raw_density','raw_error','expected_stabilized_density','expected_stabilized_error','projected_density','projected_error','target_integral','normalization_low','normalization_high']);writer.writerows(stabilization)
 return {'status':'PASS','histograms_checked':histograms,'numeric_checks':checks,'track_threshold_GeV':2,'scope':'All 11 stored jet bins and all centralities; all enabled cone components, plus OO same-jet subevent decomposition; contents and errors including flows.'}

def project(label,raw,report):
 d=verified(raw,report);PROJECTED.mkdir(parents=True,exist_ok=True)
 for n in [1,2]:
  path=PROJECTED/f'{label}__jetPtMin10_FULLMERGED_n{n}_projected.root';receipt=path.with_suffix('.provenance.json')
  sig={'raw_sha256':d['artifact']['sha256'],'n':n,'sources':{s:digest(REPO/s) for s in SOURCES[4:10]+[SOURCES[-1]]}}
  if receipt.exists():
   old=json.loads(receipt.read_text())
   if old.get('signature')==sig and old.get('sha256')==digest(path):continue
  assert not path.exists(),'Existing unverified projection: '+str(path)
  cmd=macro('plotting/projectEEChistograms.C',[str(raw),str(path),259,n],OUT/'logs'/f'project_{label}_n{n}.log')
  audit=validate_projection(raw,path,n)
  save(receipt,{'status':'PASS','signature':sig,'raw':str(raw),'merge_receipt':str(report),'path':str(path),'sha256':digest(path),'command':cmd,'validation':audit,'background_stabilization':'Framework default: reflected/mixed background-background shapes use all-jet shape preserving selected-bin integral. Perpendicular/jet-cone/truth terms unchanged.'})
  print('PROJECTION_PASS',label,n,audit,flush=True)

def validate_plot(path,projected):
 result=opened(path/'numerical_histograms.root');source=opened(projected);checks=0
 close(get(result,'same_sample_ratio_rho').GetVal(),RATIO_RHO,'ratio correlation assumption')
 exponent=vector(source,'WeightExponent')[0]
 close(get(result,'OO_MC/weight_exponent').GetVal(),exponent,'weight exponent')
 raw=get(result,'OO_MC/raw');paths=get(result,'OO_MC/source_histogram_paths');expected={}
 for key in paths.GetListOfKeys():
  name=key.GetName();h=get(source,paths.Get(name).GetTitle())
  expected[name]=[(h.GetBinContent(b),h.GetBinError(b)**2) for b in range(h.GetNcells())]
 for method in ['mix','perp']:
  terms=[expected[method+'_'+t] for t in ['JC1','JC2','C1C1','C2C2','C1C2']];coeff=[.5,.5,.5,.5,-1.]
  bg=[(sum(c*t[b][0] for c,t in zip(coeff,terms)),sum(c*c*t[b][1] for c,t in zip(coeff,terms))) for b in range(len(expected['T']))]
  expected['B'+method]=bg;expected['S'+method]=[(t[0]-b[0],t[1]+b[1]) for t,b in zip(expected['T'],bg)]
 expected['Btrue']=[(a[0]+b[0],a[1]+b[1]) for a,b in zip(expected['PH'],expected['HH'])]
 total=get(raw,'T');lo,hi=total.FindBin(.0081),total.FindBin(.3899);area=total.Integral(lo,hi,'width')
 for scale in ['raw','common_total_area','unit_signal_area']:
  folder=get(result,'OO_MC/'+scale)
  for key in folder.GetListOfKeys():
   name=key.GetName();h=folder.Get(name);norm=1. if scale=='raw' else area
   if scale=='unit_signal_area':norm=sum(expected[name][b][0]*h.GetBinWidth(b) for b in range(lo,hi+1))
   for b,(v,var) in enumerate(expected[name]):
    close(h.GetBinContent(b),v/norm,scale+'/'+name);close(h.GetBinError(b),math.sqrt(var)/norm,scale+'/'+name);checks+=2
 groups={}
 with (path/'ratio_bins.csv').open() as f:
  for row in csv.DictReader(f):groups.setdefault((row['figure'],row['ratio']),[]).append(row)
 masked=0
 for (figure,name),rows in groups.items():
  graph=get(result,f'ratios/{figure}/{name}');point=0
  for row in rows:
   a,sa,b,sb=[float(row[k]) for k in ['numerator','numerator_error','denominator','denominator_error']]
   assert float(row['rho'])==RATIO_RHO
   if b<=0:assert row['status']=='masked_nonpositive_denominator';masked+=1;continue
   ratio=a/b;error=abs(sa-ratio*sb)/b
   close(float(row['value']),ratio,'ratio CSV');close(float(row['error']),error,'ratio error CSV')
   close(graph.GetPointY(point),ratio,'ratio graph');close(graph.GetErrorY(point),error,'ratio graph error');checks+=4;point+=1
  assert graph.GetN()==point
 for figure in ['OO_MC_background_closure','OO_MC_signal_closure']:
  assert (path/(figure+'.pdf')).read_bytes().startswith(b'%PDF')
  assert (path/(figure+'.png')).read_bytes().startswith(b'\x89PNG')
 result.Close();source.Close()
 return {'status':'PASS','numeric_checks':checks,'masked_ratio_bins_all_angular_bins':masked,'ratio_rho':RATIO_RHO,'errors':'Fully correlated ratio approximation: Cov(a,b)=sigma_a*sigma_b, assumed rather than measured; component marginal errors retain independent-term propagation. Common total-area normalization cancels in these ratios.'}

def audit_correlated_change():
 baseline=OUT/'audit/ratio_uncorrelated_baseline.csv'
 with baseline.open() as stream:
  previous={(r['channel'],r['figure'],r['ratio'],r['bin']):r for r in csv.DictReader(stream)}
 seen=set();counts=Counter();maximum_delta=0.
 for path in (OUT/'background').rglob('ratio_bins.csv'):
  channel=path.parent.relative_to(OUT).as_posix()
  with path.open() as stream:
   for row in csv.DictReader(stream):
    key=(channel,row['figure'],row['ratio'],row['bin']);old=previous[key];assert key not in seen;seen.add(key)
    assert float(old['rho'])==0. and float(row['rho'])==RATIO_RHO
    assert old['status']==row['status']
    for field in ['x','numerator','numerator_error','denominator','denominator_error']:
     close(float(row[field]),float(old[field]),'unchanged '+field)
    if row['status']!='valid':counts['masked_points_unchanged']+=1;continue
    value,error,old_error=float(row['value']),float(row['error']),float(old['error'])
    close(value,float(old['value']),'unchanged ratio central value')
    maximum_delta=max(maximum_delta,abs(value-float(old['value'])))
    a,sa,b,sb=[float(row[f]) for f in ['numerator','numerator_error','denominator','denominator_error']]
    close(error,abs(sa-value*sb)/b,'fully correlated error')
    close(old_error,math.hypot(sa,value*sb)/b,'previous uncorrelated error')
    if value==0:counts['zero_ratios']+=1
    if error==0:counts['zero_errors_under_assumed_correlation']+=1
    if value>=0:
     assert error<=old_error+1e-9*max(1.,old_error);counts['nonnegative_ratio_points']+=1
    else:
     assert error+1e-9*max(1.,old_error)>=old_error;counts['negative_ratio_points']+=1
    counts['valid_points']+=1
 assert seen==set(previous) and len(seen)==11008
 audit={'status':'PASS','ratio_rho':RATIO_RHO,'correlation':'Assumed fully correlated marginal errors, not measured joint covariance.','rows_checked':len(seen),'counts':dict(counts),'maximum_central_value_change':maximum_delta,'baseline_sha256':digest(baseline)}
 save(OUT/'audit/correlated_ratio_change.json',audit);return audit

def background():
 records=[]
 for item in GEN[:2]:
  label=item[0]
  for n in [1,2]:
   projected=PROJECTED/f'{label}__jetPtMin10_FULLMERGED_n{n}_projected.root'
   receipt=json.loads(projected.with_suffix('.provenance.json').read_text());assert receipt['status']=='PASS' and receipt['sha256']==digest(projected)
   f=opened(projected);cent_edges=vector(f,'CentralityBinEdges');track=vector(f,'TrackPtBinEdgesEEC').index(2.)
   for cent,(c0,c1) in enumerate(zip(cent_edges,cent_edges[1:])):
    low=c0 if c1<=0 else max(c0,0);activity=f'centrality{low:g}to{c1:g}'
    for jet,(j0,j1) in enumerate(zip(EDGES,EDGES[1:])):
     path=OUT/'background'/f'n{n}'/activity/f'jet{j0}to{j1}'
     row={'sample':label,'n':n,'centrality':[low,c1],'jet_pt':[j0,j1],'reporting':c1>0 and 1<=jet<=6,'projected':str(projected),'directory':str(path)}
     h=get(f,hpath(0,cent,track,jet));area=h.Integral(h.FindBin(.0081),h.FindBin(.3899),'width')
     row['total_area']=area
     row['normalization_edges']=[h.GetBinLowEdge(h.FindBin(.0081)),h.GetBinLowEdge(h.FindBin(.3899)+1)]
     if c1<=0:
      assert all(h.GetBinContent(b)==0 and h.GetBinError(b)==0 for b in range(h.GetNcells()))
      row['status']='OUTSIDE_PHYSICAL_ACTIVITY';records.append(row);continue
     if j0<10 or area<=0:
      row['status']='OUTSIDE_JET_SELECTION' if j0<10 else 'NO_POSITIVE_TOTAL_IN_DISPLAY_INTERVAL';records.append(row);continue
     signature={'projected_sha256':receipt['sha256'],'macro_sha256':digest(REPO/'plotting/plotOOppJussiComparison.C'),'rho':RATIO_RHO}
     validation=path/'validation.json'
     if validation.exists() and json.loads(validation.read_text()).get('signature')==signature:row['validation']=json.loads(validation.read_text())
     else:
      macro('plotting/plotOOppJussiComparison.C',[str(projected),str(path),j0,j1,RATIO_RHO,low,c1],OUT/'logs'/f'background_{label}_n{n}_C{low:g}_{c1:g}_J{j0}_{j1}.log')
      row['validation']=validate_plot(path,projected);row['validation']['signature']=signature;save(validation,row['validation'])
     row['status']='PLOTTED';records.append(row)
     save(OUT/'background/coverage.json',records)
     print('BACKGROUND_PASS',n,activity,j0,j1,flush=True)
   f.Close()
 save(OUT/'background/coverage.json',records)

def index():
 snapshots=OUT/'source_snapshot';snapshots.mkdir(exist_ok=True)
 for s in SOURCES:
  if not s.endswith('.so'):shutil.copy2(REPO/s,snapshots/Path(s).name)
 qa=[]
 for p in sorted((OUT/'jetQA').glob('*/receipt.json')):
  q=json.loads(p.read_text());qa.append(q)
  assert len(list(p.parent.rglob('*.png')))==q['plots']
  assert len(list(p.parent.rglob('*.pdf')))==q['plots']
  level='Gen' if p.parent.name.endswith('Gen') else 'Reco'
  activities=['inclusive'] if p.parent.name.startswith('pp') else (['integrated'] if 'integrated' in p.parent.name else ['0_30','30_50','50_90'])
  expected_names={f'{level}_jet{obs}_{lo}_{hi}' for obs in ['Pt','Eta','Phi'] for lo,hi in zip(EDGES,EDGES[1:])}|{f'{level}_jetPt_allStored'}
  if level=='Reco':
   expected_names|={'jetQA_'+s for s in ['applied_veto_map','calibration_fixed_jets','selection_cumulative','selection_independent','veto_occupancy_after','veto_occupancy_before']}
   expected_names|={f'jetQA_jet{obs}_{lo}_{hi}' for obs in ['Eta','Phi'] for lo,hi in zip(EDGES[1:7],EDGES[2:8])}
  assert {image.relative_to(p.parent).as_posix() for image in p.parent.rglob('*.png')}=={f'{activity}/{name}.png' for activity in activities for name in expected_names}
 expected_labels={item[0] for item in GEN}|{item[0].replace('_Gen','_Reco') for item in GEN}
 assert {p.parent.name for p in (OUT/'jetQA').glob('*/receipt.json')}==expected_labels
 for q in qa:
  assert q['status']=='PASS'
  assert q['source_files']==(999 if 'ppRef' in q['raw'] else 333)
 assert sum(q['plots'] for q in qa)==430
 projections=[]
 for item in GEN:
  label,raw,merge_report=gen_input(item)
  archive=OUT/'merge_provenance'/label;archive.mkdir(parents=True,exist_ok=True)
  shutil.copy2(merge_report,archive/merge_report.name)
  plan=Path('/tmp/jvelazqu/LowPtReview_20261116')/item[3]/'plan.json'
  if plan.exists():
   shutil.copy2(plan,archive/'plan.json')
   for name,sha in json.loads(plan.read_text())['tool_sha256'].items():
    source=REPO/'condor'/name;assert digest(source)==sha
    shutil.copy2(source,snapshots/name)
  for n in [1,2]:
   p=PROJECTED/f'{label}__jetPtMin10_FULLMERGED_n{n}_projected.root'
   d=json.loads(p.with_suffix('.provenance.json').read_text())
   assert d['status']=='PASS' and d['validation']['status']=='PASS' and d['sha256']==digest(p)
   f=opened(p);assert vector(f,'WeightExponent')==[n] and vector(f,'JetPtBinEdgesEEC')==EDGES;f.Close()
   projections.append({'sample':label,'n':n,'path':str(p),'bytes':p.stat().st_size,'sha256':d['sha256'],'receipt':str(p.with_suffix('.provenance.json')),'validation':d['validation']})
 save(PROJECTED/'manifest.json',{'status':'PASS','jet_pt_minimum_GeV':10,'stored_jet_pt_edges_GeV':EDGES,'projections':projections,'plots':str(OUT),'pp_cone_comparison_available':False})
 (PROJECTED/'README.txt').write_text('Validated full-merge GenGen EEC projections, both n=1 and n=2. Jet pT minimum 10 GeV; pp Jet ID OFF.\nOO: integrated 0-100 and split 0-30,30-50,50-90,90-100, all cone methods enabled. The stored -1 to 0 activity slot is audited and empty. pp: inclusive, cone methods disabled.\nEach .provenance.json records the immutable raw merge, hashes and numeric audit. OO .stabilization.csv preserves raw versus stabilized background components at track pT>2 GeV.\nPlots and gallery: '+str(OUT)+'\n')
 background_file=OUT/'background/coverage.json';bg=json.loads(background_file.read_text()) if background_file.exists() else []
 if bg:
  assert len(bg)==132 and len({(r['sample'],r['n'],tuple(r['centrality']),tuple(r['jet_pt'])) for r in bg})==132
  expected_channels={(label,n,activity,(lo,hi)) for label,activities in [('OO_integrated_Gen',[(0.,100.)]),('OO_split_Gen',[(-1.,0.),(0.,30.),(30.,50.),(50.,90.),(90.,100.)])] for activity in activities for n in [1,2] for lo,hi in zip(EDGES,EDGES[1:])}
  assert {(r['sample'],r['n'],tuple(r['centrality']),tuple(r['jet_pt'])) for r in bg}==expected_channels
  assert {r['n'] for r in bg}=={1,2}
  assert sum(r['reporting'] for r in bg)==60
  for row in bg:
   if row['status']!='PLOTTED':continue
   assert row['validation']['signature']['macro_sha256']==digest(REPO/'plotting/plotOOppJussiComparison.C')
   audit=validate_plot(Path(row['directory']),Path(row['projected']))
   assert audit['numeric_checks']==row['validation']['numeric_checks']
   row['final_local_readback']=audit
  save(OUT/'background/coverage.json',bg)
 pages=['<!doctype html><html><head><meta charset="utf-8"><title>Full MC low-pT review</title><style>body{font:16px sans-serif;margin:2em}figure{display:inline-block;width:46%;vertical-align:top}img{width:100%}figcaption{font-size:13px}</style></head><body><h1>Full OO and pp MC: low-pT jet QA and OO cone backgrounds</h1><p>Jet pT minimum 10 GeV; pp Jet ID OFF. Cone ratio errors use assumed rho=1 (fully correlated approximation). <a href="README.txt">Scope and interpretation</a>. <a href="validation.json">Validation</a>.</p>']
 projected_link='../../'+PROJECTED.relative_to(REPO).as_posix()
 pages.append(f'<h2>Projected ROOT files</h2><p><a href="{projected_link}/manifest.json">Projection manifest and validation</a></p><ul>')
 for projection in projections:
  filename=Path(projection['path']).name
  pages.append(f'<li><a href="{projected_link}/{html.escape(filename)}">{html.escape(filename)}</a></li>')
 pages.append('</ul>')
 combined_pages={}
 for group in ['jetQA','background']:
  pngs=sorted((OUT/group).rglob('*.png'),key=lambda p:[int(s) if s.isdigit() else s for s in re.split(r'(\d+)',str(p))]);pdfs=[p.with_suffix('.pdf') for p in pngs]
  assert len(pngs)==(430 if group=='jetQA' else 2*sum(r['status']=='PLOTTED' for r in bg))
  bundles={Path(r['directory'])/'all_comparisons.pdf' for r in bg if r['status']=='PLOTTED'} if group=='background' else set()
  assert set(pdfs)|bundles==set((OUT/group).rglob('*.pdf'))
  for bundle in bundles:
   info=subprocess.check_output(['pdfinfo',str(bundle)],text=True)
   assert int(next(line.split(':',1)[1] for line in info.splitlines() if line.startswith('Pages:')))==2
  if pdfs:
   combined=OUT/(group+'_all.pdf');subprocess.run(['pdfunite',*map(str,pdfs),str(combined)],check=True)
   info=subprocess.check_output(['pdfinfo',str(combined)],text=True)
   count=int(next(line.split(':',1)[1] for line in info.splitlines() if line.startswith('Pages:')))
   assert count==len(pdfs);combined_pages[group]=count
   pages.append(f'<h2>{group}: {len(pngs)} plots</h2><p><a href="{combined.name}">Combined PDF</a></p>')
  section=None
  for png in pngs:
   if png.parent!=section:
    section=png.parent;pages.append(f'<h3>{html.escape(section.relative_to(OUT).as_posix())}</h3>')
   rel=png.relative_to(OUT).as_posix();pdf=png.with_suffix('.pdf').relative_to(OUT).as_posix()
   pages.append(f'<figure><a href="{html.escape(pdf)}"><img loading="lazy" src="{html.escape(rel)}"></a><figcaption>{html.escape(rel)}</figcaption></figure>')
 pages.append('</body></html>');(OUT/'index.html').write_text('\n'.join(pages))
 checks={'updated_utc':datetime.now(timezone.utc).isoformat(),'qa_configurations':len(qa),'jetQA_plots':sum(q['plots'] for q in qa),'background_channels_plotted':sum(r['status']=='PLOTTED' for r in bg),'background_plots':2*sum(r['status']=='PLOTTED' for r in bg),'background_channels_unavailable':[r for r in bg if r['status']!='PLOTTED'],'background_numeric_checks':sum(r.get('validation',{}).get('numeric_checks',0) for r in bg),'sources':{s:digest(REPO/s) for s in SOURCES},'projected_directory':str(PROJECTED),'qa':qa,'status':'PASS' if len(qa)==6 and bg else 'PARTIAL'}
 checks['combined_pdf_pages']=combined_pages;checks['projections']=projections
 checks['ratio_correlation_audit']=audit_correlated_change()
 checks['background_coverage_summary']={'stored_combinations':len(bg),'status_counts':dict(Counter(r['status'] for r in bg)),'standard_activity_reporting_pt_combinations':sum(r['reporting'] and r['centrality']!=[90.,100.] for r in bg),'additional_90_100_reporting_pt_combinations':sum(r['reporting'] and r['centrality']==[90.,100.] for r in bg)}
 save(OUT/'validation.json',checks)
 (OUT/'README.txt').write_text('Full OO/pp MC low-pT review\n\nJet pT >=10 GeV. Six reporting intervals: 10-20,20-30,30-40,40-80,80-120,120-160 GeV. All 11 stored intervals are audited; unavailable EEC intervals are listed in background/coverage.json. QA labels empty/outside-selection bins explicitly. The 500-5020 QA bin is the native overflow aggregate.\n\nReco and Gen pT, eta and phi QA use the style of figures/OO_MC_firstReview/jetQA; Reco selection/calibration QA is kept separate. All 333 OO and 999 pp frozen forest inputs are included. pp Jet ID and L1FastJet are OFF. Gen jets have no reco JEC/JetID cuts.\n\nOO background/signal comparisons use the JDrawer style of figures/OO_ppRef_background_20261108/jussi_style: black truth, red mixed-cone, blue perpendicular-cone; both n=1 and n=2, track pT>2 GeV. Background plots include integrated 0-100 and split 0-30,30-50,50-90,90-100; the empty special -1 to 0 activity slot is audited but not plotted. QA uses integrated and the standard 0-30,30-50,50-90 scopes. B=.5*(JC1+JC2+C1C1+C2C2)-C1C2; S=T-B. True B=S1+S3; true signal=S0; S1 already includes both mixed origins. Standard framework mixed/reflected background-background stabilization is preserved and checked against the raw sparse.\n\nEvery component uses one common same-jet total-area scale. The reference whole-bin display convention requests DeltaR .008-.39 and records actual edges in each sample_manifest.csv; this is not literal-boundary normalized-shape unfolding closure. Ratios mask nonpositive denominators and retain signed numerators. Ratio error bars use the fully correlated approximation rho=1: sigma(r)=abs(sigma(a)-r*sigma(b))/b, with Cov(a,b)=sigma(a)*sigma(b) assumed rather than measured. Component marginal errors retain independent-term propagation. The common total-area normalization cancels in these ratios; its uncertainty is not included in upper-panel component error bars. No statistical closure/significance qualification is made.\n\nThe pp GenGen input has BackgroundMethods=0, so only its jet QA and projected EEC are produced; no pp cone comparison is invented. Full OO RecoGen all-cones production is unavailable. These plots use full GenGen OO inputs and do not substitute for that detector-level study.\n\nROOT/CSV plotted numbers accompany every background panel. Projection audits compare contents and errors, including flows, for all stored bins and enabled cone components at track pT>2. Source raw files are immutable; SHA-256 and complete merge receipts are retained.\n\nProjected files: '+str(PROJECTED)+'\n')
 class Links(HTMLParser):
  def __init__(self):super().__init__();self.paths=[]
  def handle_starttag(self,tag,attrs):self.paths.extend(v for k,v in attrs if k in ['href','src'])
 links=Links();links.feed((OUT/'index.html').read_text())
 assert all((OUT/p).is_file() for p in links.paths)
 checks['gallery_links_checked']=len(links.paths);save(OUT/'validation.json',checks)
 print(json.dumps({k:checks[k] for k in ['status','qa_configurations','jetQA_plots','background_plots','background_numeric_checks','gallery_links_checked']},indent=2),flush=True)

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--stage',choices=['reco','gen','project','background','index'],required=True);p.add_argument('--label');args=p.parse_args()
 OUT.mkdir(parents=True,exist_ok=True);ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
 if args.stage=='reco':
  for p in sorted((REPO/'figures/OO_pp_MC_fullReview_20261116/jetQA').glob('*Reco/receipt.json')):
   d=json.loads(p.read_text());qa(p.parent.name,Path(d['merged']),Path(d['merge_receipt']))
 elif args.stage in ['gen','project']:
  for item in GEN:
   if args.label and item[0]!=args.label:continue
   label,raw,report=gen_input(item);(qa if args.stage=='gen' else project)(label,raw,report)
 elif args.stage=='background':
  with (OUT/'background.lock').open('w') as lock:
   fcntl.flock(lock,fcntl.LOCK_EX);background()
 else:index()
if __name__=='__main__':main()
