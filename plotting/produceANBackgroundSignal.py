#!/usr/bin/env python3
"""AN 7E evidence and conditional DATA signal extraction from saved Run-3 inputs.

No factor is invented outside the recorded support. Numeric WARNING factors
are conditional diagnostics, not an evaluated correction or uncertainty.
"""
from __future__ import annotations
from array import array
import argparse,csv,hashlib,json,math,subprocess
from collections import Counter
from pathlib import Path
import numpy as np
import ROOT
import plotMergedDataDecomposition as measured
import plotUnfoldedDataDecomposition as unfolded
ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
CHANNELS=[('OO',(0,30),'OO_C0-30',0),('OO',(30,50),'OO_C30-50',1),('OO',(50,90),'OO_C50-90',2),('pp',(-1,100),'pp_C-1-100',0)]
COLORS=[ROOT.kBlack,ROOT.kRed+1,ROOT.kBlue+1,ROOT.kGreen+2,ROOT.kMagenta+1]
JETS=[(40,80),(80,120),(120,160)]
COVARIANCE='Conditional fixed K and fixed unfolded/raw yield transfer. U uses saved full within-jet DATA covariance. B uses native independent-component Sumw2 diagonal. Shared U/B, mixed/perpendicular B, K, yield-transfer, response-MC and other systematic covariances unavailable.'

def writejson(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def arr(h):return measured.values(h)
def clone(h,name):return measured.clone(h,name)
def fitvalues(f,x):return np.polynomial.polynomial.polyval((np.asarray(x)-f['center'])/f['scale'],f['parameters'])
def graph(name,label,x,y,ex=None,ey=None,color=1,style=20,line=1):
 x,y=np.asarray(x,float),np.asarray(y,float);ex=np.zeros(len(x))if ex is None else np.asarray(ex,float);ey=np.zeros(len(x))if ey is None else np.asarray(ey,float)
 ok=np.isfinite(x)&np.isfinite(y)&np.isfinite(ex)&np.isfinite(ey)
 g=ROOT.TGraphErrors(int(sum(ok)),*[array('d',v[ok])for v in(x,y,ex,ey)]);g.SetName(name);g.SetTitle(label);g.SetLineColor(color);g.SetMarkerColor(color);g.SetMarkerStyle(style);g.SetMarkerSize(.55);g.SetLineStyle(line);g.SetLineWidth(2);return g

def generator_baseline(outdir):
 """Unsplit GenGen estimator test; this cannot validate the unfolded K transfer."""
 outdir.mkdir(parents=True,exist_ok=True);output=outdir/'generator_baseline.root';out=ROOT.TFile(str(output),'RECREATE');pages=out.mkdir('render_pages');metrics=[];sources=[];ipage=0
 for power in[1,2]:
  path=Path(f'projected/OOMC/complete/OO_MC_split_GenGen_allCones_fast/projections/raw/n{power}_processed.root');f=ROOT.TFile.Open(str(path));sources.append({'path':str(path),'sha256':sha(path)})
  if measured.card_vector(f,'WeightExponent')!=[float(power)]:raise RuntimeError('Energy exponent mismatch')
  if measured.card_vector(f,'McCorrelationType')!=[3.]:raise RuntimeError('Generator baseline requires GenGen MC')
  jets=measured.card_vector(f,'JetPtBinEdgesEEC');cents=measured.card_vector(f,'CentralityBinEdges');tracks=measured.card_vector(f,'TrackPtBinEdgesEEC');it=next(i for i,t in enumerate(tracks[:-1])if abs(t-2)<1e-6)
  for cent in[(0,30),(30,50),(50,90)]:
   ic=measured.physical_bin(cents,cent);ipage+=1;page=pages.mkdir(f'page{ipage:03}');page.cd();ROOT.TNamed('pdf',f'GeneratorBackgroundBaseline_n{power}.pdf').Write();ROOT.TNamed('title',f'7E | Generator-level signal-estimator baseline | OO {cent[0]}#font[122]{{-}}{cent[1]}% | n={power}').Write();ROOT.TNamed('subtitle','Unsplit PYTHIA+HIJING GenGen, track p_{T} > 2 GeV; no unfolding and no post-unfolding K adjustment').Write();ROOT.TNamed('footer','Unsplit generator estimator test; central values only. This cannot demonstrate post-unfolding adjustment improvement as in AN Fig146.').Write()
   for j,jet in enumerate(JETS):
    ij=measured.physical_bin(jets,jet)
    def h(pair,suffix=''):
     key=f'energyEnergyCorrelator/{pair}/energyEnergyCorrelator{pair}_C{ic}T{it}J{ij}'+suffix;v=f.Get(key)
     if not v:raise RuntimeError('Missing '+key)
     return clone(v,'temp')
    total=h('SignalConePair');sig=h('SignalConePair','S0');s1=h('SignalConePair','S1');s3=h('SignalConePair','S3');truth=clone(s1,'truth_background');truth.Add(s3);difference=arr(total)-arr(sig)-arr(truth);relative=float(abs(difference).max()/max(abs(arr(total)).max(),1))
    if relative>5e-6:raise RuntimeError('MC subevent decomposition fails')
    estimates=[]
    for method,cone in[('mixed','Mixed'),('perpendicular','Perpendicular')]:
     B=h('Signal'+cone+'ConePair');B.Add(h('SignalSecond'+cone+'ConePair'));B.Scale(.5);B.Add(h(cone+'ConePair'));B.Add(h(cone+cone+'ConePair'),-1);estimates.append(B)
    d=out.mkdir(f'OO_C{cent[0]}-{cent[1]}_n{power}_J{jet[0]}_{jet[1]}');d.cd();total.Write('total');sig.Write('true_signal');truth.Write('true_background')
    for method,B in zip(['mixed','perpendicular'],estimates):
     B.Write('background_'+method);S=clone(total,'signal_'+method);S.Add(B,-1);S.Write();x=np.asarray([B.GetBinCenter(i)for i in range(1,B.GetNbinsX()+1)]);active=(x>=.008)&(x<=.39);den=arr(truth);ok=active&(den>0);sok=active&(arr(sig)>0);br=arr(B)[ok]/den[ok];sr=arr(S)[sok]/arr(sig)[sok];metrics.append({'centrality':list(cent),'weight':power,'jet':list(jet),'method':method,'subevent_relative_residual':relative,'background_ratio_min':float(min(br)),'background_ratio_max':float(max(br)),'signal_ratio_min':float(min(sr)),'signal_ratio_max':float(max(sr))})
    curves=[]; signals=[]
    for v in estimates:
     extracted=clone(total,'extracted');extracted.Add(v,-1);signals.append(extracted)
    for k,(v,label)in enumerate(zip([sig,*signals],['True signal S0','Total - mixed background','Total - perpendicular background'])):
     v=clone(v,'shape');v.Scale(1/total.Integral(4,27,'width'));curves.append(graph('g',label,[v.GetBinCenter(i)for i in range(1,v.GetNbinsX()+1)],arr(v),color=[1,ROOT.kRed+1,ROOT.kBlue+1][k],style=20+k))
    for row in[0,1]:
     pd=page.mkdir(f'panel{j}_{row}');pd.cd();bounds=ROOT.TVectorD(4)
     for k,z in enumerate([.018+j*.326,.40 if row==0 else .10,.343+j*.326,.85 if row==0 else .38]):bounds[k]=z
     bounds.Write('bounds');ROOT.TNamed('title',f'{jet[0]}#font[122]{{-}}{jet[1]} GeV jets'if row==0 else'Generator extracted / true signal').Write();ROOT.TNamed('xtitle','#Deltar').Write();ROOT.TNamed('ytitle','Signal / common total integral'if row==0 else'S_{extracted} / S_{truth}').Write()
     if row==0:gs=curves
     else:
      den=arr(sig);ok=den>0;x=np.asarray([sig.GetBinCenter(i)for i in range(1,sig.GetNbinsX()+1)]);gs=[graph('g',label,x[ok],arr(v)[ok]/den[ok],color=color,style=20+k)for k,(v,label,color)in enumerate(zip(signals,['Mixed cone','Perpendicular cone'],[ROOT.kRed+1,ROOT.kBlue+1]))]
     yy=[g.GetPointY(i)for g in gs for i in range(g.GetN())if .008<=g.GetPointX(i)<=.39];lo,hi=min(yy),max(yy);span=max(hi-lo,abs(hi)*.1);limits=ROOT.TVectorD(7)
     for k,z in enumerate([.008,.39,lo-.15*span,hi+.4*span,1.,0.,float('nan')if row==0 else 1.]):limits[k]=z
     limits.Write('limits')
     for k,g in enumerate(gs):g.Write(f'curve{k:02}')
  f.Close()
 out.Close();summary={'status':'UNSPLIT_GENERATOR_ESTIMATOR_BASELINE_ONLY','products_root':str(output),'sources':sources,'pages':6,'MC_adjustment_validation_available':False,'metrics':metrics};writejson(outdir/'generator_baseline.json',summary);print(json.dumps({'generator_baseline_pages':6,'metrics':len(metrics),'adjustment_validation':False}))

def support_groups(manifest,available):
 groups={}
 for row in manifest['factor_coverage']:
  if row['available']!=available:continue
  key=(row['channel'],row['threshold'],row['iteration'],row['method'])
  rec=groups.setdefault(key,dict(channel=key[0],threshold=key[1],iteration=key[2],method=key[3],jets=[],warnings=[]))
  rec['jets'].append(row['jet']);rec['warnings']=sorted(set(rec['warnings']+row.get('warnings',[])))
 result=list(groups.values())
 if not available:result.append(dict(system='all',thresholds=[2.5,3],reason='Track-cut controls enter the n1 shift average, but threshold-specific total/background transfer fits and adjusted signals are not derived.'))
 return result


def finalize_summary(outdir,figdir,base):
 manifest=json.loads((outdir/'manifest.json').read_text());base=Path(manifest.get('input_directory',str(base)));derivation=json.loads((base/'background_iteration_derivation.json').read_text());details=[]
 for channel in derivation['channels']:
  tag=channel['system']+'_C'+('%g-%g'%tuple(channel['centrality'])if channel['centrality']else'-1-100')
  for threshold,scan in channel['track_threshold_scans'].items():
   raw=scan['raw_calibration']['raw_peak_vs_mean_fit']
   if not raw.get('valid'):continue
   xx=np.linspace(*raw['support'],10001);yy=fitvalues(raw,xx)
   for result in scan['iterations']:
    if result['iteration']not in([5,6,7,8]if channel['system']=='pp'else[4,5,6]):continue
    for match in result.get('matches',[]):
     if match.get('valid'):continue
     coef=np.asarray(raw['parameters']).copy();coef[0]-=match['target_peak'];roots=np.polynomial.polynomial.polyroots(coef);details.append({'channel':tag,'threshold':float(threshold),'iteration':result['iteration'],'jet_bin':match.get('jet_bin'),'target_peak':match['target_peak'],'supported_raw_peak_min':float(min(yy)),'supported_raw_peak_max':float(max(yy)),'mean_pt_support':raw['support'],'all_inverse_roots':[{'real':float((raw['center']+raw['scale']*z).real),'imag':float((raw['center']+raw['scale']*z).imag)}for z in roots],'in_support_candidates':match.get('candidate_effective_mean_pt',[])})
 writejson(outdir/'unsupported_inverse_details.json',details);counts=Counter(p['pdf']for p in manifest['pages']);mcpath=outdir/'generator_baseline.json'
 if mcpath.exists():counts.update({'GeneratorBackgroundBaseline_n1.pdf':3,'GeneratorBackgroundBaseline_n2.pdf':3})
 pdfs=[]
 for name,expected in counts.items():
  p=Path(figdir)/name;info=subprocess.check_output(['pdfinfo',str(p)],text=True);pages=int(next(row.split(':')[1]for row in info.splitlines()if row.startswith('Pages:')))
  if pages!=expected:raise RuntimeError('Wrong page count '+str(p))
  pdfs.append({'path':str(p),'pages':pages,'sha256':sha(p),'scope':'UNSPLIT_GENERATOR_BASELINE_ONLY'if name.startswith('Generator')else'CONDITIONAL_DATA_DIAGNOSTIC'})
 supported=[r for r in manifest['factor_coverage']if r['available']];blocked=[r for r in manifest['factor_coverage']if not r['available']];summary={'status':'PARTIAL_CONDITIONAL_DIAGNOSTICS_WITH_EXPLICIT_MISSING_MC_VALIDATION','pdfs':pdfs,'pages':sum(p['pages']for p in pdfs),'products_root':str(outdir/'products.root'),'products_sha256':sha(outdir/'products.root'),'generator_baseline_root':str(outdir/'generator_baseline.root')if mcpath.exists()else None,'signal_panels_requested':len(manifest['signal_panels']),'supported_method_factors':len(supported),'undefined_method_factors':len(blocked),'supported_cases':support_groups(manifest,True),'blocked_cases':support_groups(manifest,False),'MC_adjustment_validation':manifest['MC_adjustment_validation'],'generator_baseline_available':mcpath.exists(),'missing_MC_inputs':['Reciprocal validation folds with reconstructed-track/reconstructed-jet inclusive and every mixed/perpendicular cone pairing, using the nominal pair correction and native response selections.','Particle-level signal (PYTHIA-PYTHIA subevent S0) from the matching validation fold and all three OO centralities, with exact normalization metadata.','A reproducible fixed-response full-analysis chain producing signals before and after K, so any closure improvement is measured in both A/B directions.'],'normalization':{'decomposition':'All U/B/S share unfolded-inclusive width integral native bins4..27 (0.005098..0.397647). No independent normalization of B or S.','normalized_covariance':'Full common-U normalization Jacobian; native B diagonal assumed independent of U, fixed K/yield transfer. TH1 error squared equals covariance diagonal.','energy_weight_shift':'The n1 equal-peak shift averaged across track thresholds2/2.5/3 is shared with n2 as an unvalidated kinematic proxy.'},'covariance_scope':COVARIANCE,'input_covariance_scope':manifest.get('input_covariance_scope',''),'final_correction_evaluated':False,'validation':manifest['validation'],'software':{str(p):sha(p)for p in map(Path,['plotting/produceANBackgroundSignal.py','plotting/drawANBackgroundSignal.C','plotting/plotMergedDataDecomposition.py','plotting/plotUnfoldedDataDecomposition.py','plotting/deriveRun3BackgroundInputs.py','plotting/deriveRun3UnfoldedBackgroundFactors.py'])}}
 writejson(outdir/'summary.json',summary);print(json.dumps({'summary':str(outdir/'summary.json'),'pdfs':len(pdfs),'pages':summary['pages'],'supported_factors':len(supported),'undefined_factors':len(blocked)}))

def main():
 ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--input-dir',default='projected/DATA_decomposition_20261130');ap.add_argument('--output',default='projected/AN_sections_20261201/7E');ap.add_argument('--figures',default='figures/AN_sections_20261201/7E');ap.add_argument('--generator-baseline',action='store_true');ap.add_argument('--summarize',action='store_true');ap.add_argument('--overwrite',action='store_true',help='Replace only this workflow generated products explicitly');args=ap.parse_args();outdir=Path(args.output)
 if args.summarize:return finalize_summary(outdir,args.figures,Path(args.input_dir))
 destination=outdir/('generator_baseline.root'if args.generator_baseline else'products.root')
 if destination.exists()and not args.overwrite:raise SystemExit('Output exists; choose a fresh --output directory or explicitly use --overwrite: '+str(destination))
 if args.generator_baseline:return generator_baseline(outdir)
 outdir.mkdir(parents=True,exist_ok=True)
 base=Path(args.input_dir);scopefile=base/'preparation.json';input_scope=json.loads(scopefile.read_text()).get('scope','')if scopefile.is_file()else'';a=json.loads((base/'background_derivation_inputs.json').read_text());b,factors=unfolded.load_factors(base/'background_iteration_derivation.json');by={(r['system'],tuple(r['centrality']or[]),r['weight']):r for r in a['channels']};ib={(r['system'],tuple(r['centrality'])):r for r in b['channels']}
 productpath=outdir/'products.root.partial';root=ROOT.TFile(str(productpath),'RECREATE');pages=root.mkdir('render_pages');report={'input_directory':str(base.resolve()),'input_covariance_scope':input_scope,'status':'CONDITIONAL_DATA_BACKGROUND_AND_SIGNAL_DIAGNOSTICS','final_correction_evaluated':False,'reference':'AN2023_081_v13 Figs131,133–134,144–146,273/276','inputs':{},'signal_panels':[],'factor_coverage':[],'peak_inverse_coverage':[],'pages':[],'validation':{'U_equals_B_plus_S_max_relative_residual':0.,'normalized_covariance_symmetry_max':0.,'backing_readback_objects':0},'MC_adjustment_validation':{'available':False,'reason':'Matching raw OO A/B reconstructed-track and GenGen sources were located; full-statistics processing and background-adjustment validation remain unfinished. The reviewed pp campaign supplies unsplit controls rather than matched A/B full-chain signals.'}}
 for fn in['background_derivation_inputs.json','background_iteration_derivation.json','OO_n1_projected.root','OO_n2_projected.root','pp_n1_projected.root','pp_n2_projected.root']:
  p=base/fn;report['inputs'][str(p)]={'sha256':sha(p)}
 pageno=0
 def page(pdf,title,subtitle,foot):
  nonlocal pageno;pageno+=1;d=pages.mkdir(f'page{pageno:03}');d.cd();ROOT.TNamed('pdf',pdf).Write();ROOT.TNamed('title',title).Write();ROOT.TNamed('subtitle',subtitle).Write();ROOT.TNamed('footer',foot).Write();ROOT.TNamed('covariance_scope',input_scope).Write();report['pages'].append({'directory':d.GetPath().split(':')[-1],'pdf':pdf,'title':title});return d
 def panel(page,name,bounds,title,xtitle,ytitle,curves,xlim=None,ylim=None,logx=False,logy=False,baseline=None):
  if not curves:raise RuntimeError('An empty plot is not an allowed result: '+title)
  d=page.mkdir(name);d.cd();ROOT.TNamed('title',title).Write();ROOT.TNamed('xtitle',xtitle).Write();ROOT.TNamed('ytitle',ytitle).Write();boundsv=ROOT.TVectorD(4)
  for i,v in enumerate(bounds):boundsv[i]=v
  boundsv.Write('bounds');xx=[];yy=[]
  for g in curves:
   for k in range(g.GetN()):
    x,y=g.GetPointX(k),g.GetPointY(k)
    if(xlim is None or xlim[0]<=x<=xlim[1])and math.isfinite(y):xx.append(x);yy.append(y)
  if not xx:raise RuntimeError('No finite plotted points '+title)
  if xlim is None:xlim=(min(xx)-.08*max(np.ptp(xx),1),max(xx)+.08*max(np.ptp(xx),1))
  if ylim is None:
   if logy:
    positive=[v for v in yy if v>0];ylim=(min(positive)*.65,max(positive)*2.0)
   else:
    lo,hi=min(yy),max(yy);span=max(hi-lo,abs(hi)*.1,1e-6);ylim=(lo-span*.15,hi+span*.35)
  v=ROOT.TVectorD(7)
  for i,z in enumerate([*xlim,*ylim,int(logx),int(logy),float('nan')if baseline is None else baseline]):v[i]=z
  v.Write('limits')
  for k,g in enumerate(curves):g.SetName(f'curve{k:02}');g.Write()
 def histgraph(h,label,color,style=20,line=1,errors=True):
  return graph('g',label,[h.GetBinCenter(i)for i in range(1,h.GetNbinsX()+1)],arr(h),ey=measured.errors(h)if errors else None,color=color,style=style,line=line)
 for system,cent,tag,c in CHANNELS:
  ct=tuple(cent)if system=='OO'else();entry=ib[system,ct];candidate=[5,6,7,8]if system=='pp'else[4,5,6];title='pp'if system=='pp'else f'OO {cent[0]}#font[122]{{-}}{cent[1]}%';pdf='BackgroundEvaluation_'+tag+'.pdf';rawfiles={}
  for weight in[1,2]:
   f=ROOT.TFile.Open(str(base/f'{system}_n{weight}_projected.root'));rawfiles[weight]=f;record=by[system,ct,weight]
   pp=page(pdf,f'7E | Background-shape dependence | {title} | n = {weight}','DATA, p_{T}^{trk} > 2 GeV; reference jet interval 80#font[122]{-}120 GeV','AN Fig131 adaptation. Unit-area B only tests the scaling-only shape assumption; pair covariance is unavailable.')
   for mi,method in enumerate(['mixed','perpendicular']):
    bg=[]
    for j,jet in enumerate([(40,80),(80,120),(120,160),(160,200)]):
     je=measured.card_vector(f,'JetPtBinEdgesEEC');ij=measured.physical_bin(je,jet);ti=next(i for i,t in enumerate(measured.card_vector(f,'TrackPtBinEdgesEEC')[:-1])if abs(t-2)<1e-6)
     cone='Mixed'if method=='mixed'else'Perpendicular';pairs=[f'Signal{cone}ConePair',f'SignalSecond{cone}ConePair',f'{cone}ConePair',f'{cone}{cone}ConePair'];hs=[]
     for k,p in enumerate(pairs):
      h=f.Get(f'energyEnergyCorrelator/{p}/energyEnergyCorrelator{p}_C{c}T{ti}J{ij}');hs.append(clone(h,'temp'))
     h=clone(hs[0],'bg');h.Add(hs[1]);h.Scale(.5);h.Add(hs[2]);h.Add(hs[3],-1);h.Scale(1/h.Integral(1,h.FindBin(.39),'width'));bg.append(h)
    curves=[histgraph(h,f'{lo}#font[122]{{-}}{hi} GeV',COLORS[j],20+j,errors=False)for j,(h,(lo,hi))in enumerate(zip(bg,[(40,80),(80,120),(120,160),(160,200)]))]
    panel(pp,f'shape{mi}',(.03+mi*.49,.42,.51+mi*.49,.86),method.capitalize()+' cone','#Deltar','Unit-area background',curves,(.008,.39),logx=True)
    curves=[]
    for j,h in enumerate(bg):
     den=arr(bg[1]);good=den>0;x=np.array([h.GetBinCenter(i)for i in range(1,h.GetNbinsX()+1)]);curves.append(graph('g',f'{40+j*40}#font[122]{{-}}{80+j*40} GeV',x[good],arr(h)[good]/den[good],color=COLORS[j],style=20+j))
    panel(pp,f'ratio{mi}',(.03+mi*.49,.10,.51+mi*.49,.40),'Shape relative to 80#font[122]{-}120 GeV','#Deltar','B shape / reference',curves,(.008,.39),logx=True,baseline=1.)
  pp=page(pdf,f'7E | Total/background fits | {title}','DATA, p_{T}^{trk} > 2 GeV; measured integrals before normalization','AN Figs133#font[122]{-}134 adaptation. F=#intR/#intB through native FindBin(0.39). Fit errors use incomplete diagonal pairing covariance.')
  for wi,weight in enumerate([1,2]):
   for mi,method in enumerate(['mixed','perpendicular']):
    r=by[system,ct,weight]['methods'][method];curves=[graph('g','DATA integral ratio',r['mean_jet_pt'],r['inclusive_over_background'],r['mean_jet_pt_error'],r['ratio_error_diagonal_only'])];fit=r['trend_fit']
    if fit.get('valid'):
     x=np.linspace(*fit['support'],150);curves.append(graph('g',f'pol{fit["degree"]}: #chi^{{2}}/ndf={fit["chi2"]:.1f}/{fit["ndof"]}',x,fitvalues(fit,x),color=ROOT.kRed+1,style=1))
    panel(pp,f'fit{wi}{mi}',(.03+mi*.49,.10+(1-wi)*.38,.51+mi*.49,.47+(1-wi)*.38),f'n = {weight}, {method} cone','Mean reconstructed jet p_{T} [GeV]','F = #intR / #intB',curves)
  pp=page(pdf,f'7E | Peak matching and inferred shift | {title}','Nominal n=1 calibration at N=5; pp N=5 is an illustrative candidate, not a selected nominal','AN Figs144#font[122]{-}145. Unique inverse constrained to measured mean-p_{T} support; an absent point has no supported inverse.')
  for ti,threshold in enumerate([2.,2.5,3.]):
   scan=entry['track_threshold_scans'][str(threshold)];raw=scan['raw_calibration'];r=next(x for x in scan['iterations']if x['iteration']==5);curves=[]
   for label,rec,key,color in [('Raw',raw,'raw_peak_vs_mean_fit',1),('Unfolded N=5',r,'unfolded_peak_vs_mean_fit',ROOT.kRed+1)]:
    peaks=[v for v in rec['peaks']if v.get('peak_valid')];curves.append(graph('g',label,[v['mean_jet_pt']for v in peaks],[v['peak']for v in peaks],ey=[v['peak_error_available_covariance']for v in peaks],color=color))
    ff=rec[key]
    if ff.get('valid'):
     xx=np.linspace(*ff['support'],150);curves.append(graph('g',label+' pol2',xx,fitvalues(ff,xx),color=color,style=1))
   panel(pp,f'peak{ti}',(.018+ti*.326,.43,.343+ti*.326,.85),f'p_{{T}}^{{trk}} > {threshold:g} GeV','Mean reconstructed jet p_{T} [GeV]','Inclusive EEC peak #Deltar',curves)
   shifts=[]
   for n in candidate:
    nr=next(x for x in scan['iterations']if x['iteration']==n);good=[m for m in nr.get('matches',[])if m.get('valid')];report['peak_inverse_coverage'].append({'channel':tag,'track_threshold':threshold,'iteration':n,'valid':nr.get('valid',False),'reason':nr.get('reason'),'raw_fit_support':scan['raw_calibration']['raw_peak_vs_mean_fit'].get('support'),'matches':nr.get('matches',[])})
    if good:shifts.append(graph('g',f'N = {n}',[v['mean_jet_pt']for v in good],[100*v['relative_pt_shift']for v in good],ey=[100*v.get('relative_pt_shift_error_missing_raw_U_cross_covariance',0)for v in good],color=COLORS[candidate.index(n)],style=20+candidate.index(n)))
   if shifts:panel(pp,f'shift{ti}',(.018+ti*.326,.10,.343+ti*.326,.41),'Supported individual equal-peak inverses','Mean reconstructed jet p_{T} [GeV]','Relative mean-p_{T} shift [%]',shifts,baseline=0)
   else:
    # Still show real raw/U peak separation when none of the inverses is supported.
    peaks1=raw['peaks'];peaks2=r['peaks'];valid=[i for i in range(4)if peaks1[i].get('peak_valid')and peaks2[i].get('peak_valid')];g=graph('g','Unfolded - raw fitted peaks',[peaks1[i]['mean_jet_pt']for i in valid],[peaks2[i]['peak']-peaks1[i]['peak']for i in valid],color=ROOT.kRed+1);panel(pp,f'shift{ti}',(.018+ti*.326,.10,.343+ti*.326,.41),'No supported inverse: observed peak separation','Mean reconstructed jet p_{T} [GeV]','#Deltar_{peak}^{U} - #Deltar_{peak}^{R}',[g],baseline=0)
  for weight,f in rawfiles.items():
   key=tag+f'_n{weight}';gd=root.mkdir(key);td=gd.mkdir('T2');sigpdf='SignalExtraction_'+key+'.pdf';recs=by[system,ct,weight]
   scanpath=base/'unfolding_control'/'data'/f'{tag}_n{weight}_T2_DATA_full_response_N1-20.root';uf=ROOT.TFile.Open(str(scanpath));report['inputs'][str(scanpath)]={'sha256':sha(scanpath)}
   for n in candidate:
    supported=True;panels=[]
    for jet in JETS:
     jd=td.GetDirectory(f'J{jet[0]}_{jet[1]}')or td.mkdir(f'J{jet[0]}_{jet[1]}');nd=jd.mkdir(f'N{n}');rp=measured.make_panel(f,system,weight,cent,jet);up=unfolded.make_unfolded_panel(rp,uf,n,factors);panels.append(up);nd.cd()
     for name,h in up['components'].items():h.Write(name+'_native')
     for name,h in up['covariance'].items():h.Write(name+'_covariance_native')
     U=arr(up['components']['inclusive']);CU=unfolded.covariance_array(up['covariance']['inclusive']);norm=up['report']['common_unfolded_window_normalization'];w=np.zeros(len(U));w[3:27]=np.diff(up['edges'])[3:27];I=np.eye(len(U));JU=I/norm-np.outer(U,w)/norm**2
     for name,h in up['components'].items():
      sh=clone(h,name+'_normalized');sh.Scale(1/norm);Y=arr(h)
      if name=='inclusive':cc=JU@CU@JU.T
      else:
       varB=measured.errors(up['components']['background_'+name.split('_')[-1]])**2
       J=I/norm-np.outer(Y,w)/norm**2 if name.startswith('signal')else-np.outer(Y,w)/norm**2
       cc=J@CU@J.T+np.diag(varB)/norm**2
      if not np.isfinite(cc).all()or min(np.diag(cc))<-1e-12*max(abs(cc).max(),1):raise RuntimeError('Invalid normalized covariance')
      for angular_bin,error in enumerate(np.sqrt(np.maximum(np.diag(cc),0)),1):sh.SetBinError(angular_bin,float(error));up['normalized'][name].SetBinError(angular_bin,float(error))
      sh.Write();ch=unfolded.matrix_hist(up['covariance']['inclusive'],name+'_covariance_normalized',cc);ch.Write();report['validation']['normalized_covariance_symmetry_max']=max(report['validation']['normalized_covariance_symmetry_max'],float(abs(cc-cc.T).max()/max(abs(cc).max(),1)))
     for method in ['mixed','perpendicular']:
      rr=up['report']['factors'][method];available=up['statuses'][method]['available'];supported&=available;report['factor_coverage'].append({'channel':key,'threshold':2,'jet':list(jet),'iteration':n,'method':method,'K':rr.get('K')if rr else None,'status':rr.get('status')if rr else'UNDEFINED','available':available,'final_factor_usable':False,'warnings':rr.get('warnings')if rr else[]})
      if available:
       residual=arr(up['components']['inclusive'])-arr(up['components']['background_'+method])-arr(up['components']['signal_'+method]);report['validation']['U_equals_B_plus_S_max_relative_residual']=max(report['validation']['U_equals_B_plus_S_max_relative_residual'],float(abs(residual).max()/max(abs(U).max(),1)))
     up['report']['covariance_scope']=COVARIANCE;up['report']['normalized_covariance_policy']='Full common-U normalization Jacobian with fixed transfer coefficients and independent native B diagonal.';ROOT.TObjString(json.dumps(up['report'],allow_nan=False)).Write('metadata_json');report['signal_panels'].append(up['report'])
    if not supported:continue
    p=page(sigpdf,f'7E | Unfolded inclusive, adjusted background, signal | {title} | n = {weight}, N = {n}','DATA, p_{T}^{trk} > 2 GeV; conditional numeric WARNING factors; common unfolded-inclusive normalization','B_{adj}=B_{raw}(#intU/#intR)K; S=U-B_{adj}. Ratio central values only; factor, pairing and shared-background covariance unavailable.')
    p2=p
    for j,up in enumerate(panels):
     low,high=JETS[j];label=f'{low}#font[122]{{-}}{high} GeV jets';xx=.018+j*.326;xu=.343+j*.326
     for mi,method in enumerate(['mixed']):
      curves=[histgraph(up['normalized']['inclusive'],'Unfolded inclusive U',1),histgraph(up['normalized']['background_'+method],'Adjusted B: K=%.4f'%up['report']['factors'][method]['K'],ROOT.kRed+1,24,2),histgraph(up['normalized']['signal_'+method],'Extracted S = U - B',ROOT.kBlue+1,20)]
      allv=np.concatenate([arr(up['normalized'][k])for k in['inclusive','background_'+method,'signal_'+method]]);log=bool(np.all(allv>0));panel(p,f'c{j}_{method}',(xx,.56,xu,.86),label+', '+method+' cone','#Deltar','EEC / common #intU',curves,(.008,.39),logx=True,logy=log)
     curves=[histgraph(up['normalized']['signal_mixed'],'Mixed-cone signal',ROOT.kRed+1),histgraph(up['normalized']['signal_perpendicular'],'Perpendicular-cone signal',ROOT.kBlue+1,24)];panel(p2,f'signals{j}',(xx,.29,xu,.55),label,'#Deltar','Signal / common #intU',curves,(.008,.39),logx=True)
     den=arr(up['components']['signal_mixed']);num=arr(up['components']['signal_perpendicular']);ok=den>0;x=np.array([up['components']['inclusive'].GetBinCenter(i)for i in range(1,len(den)+1)]);g=graph('g','Perpendicular / mixed',x[ok],num[ok]/den[ok],color=ROOT.kBlue+1,style=20);panel(p2,f'ratio{j}',(xx,.09,xu,.28),'Method ratio, positive mixed-signal bins','#Deltar','S_{perpendicular} / S_{mixed}',[g],(.008,.39),logx=True,baseline=1)
   uf.Close();f.Close()
 # Compact factor panels are driven by actual evaluated coverage, never fixed channel assumptions.
 for weight in (1,2):
  available=[r for r in report['factor_coverage']if r['available']and r['channel'].endswith(f'_n{weight}')]
  if not available:continue
  pp=page('BackgroundScaleFactors.pdf',f'7E | Conditional background scale factors | n = {weight}','Supported candidate values only; complete defined/undefined coverage is tabulated separately','K=F(#mu)/F(#mu(1+#delta)); #delta from n=1, three track cuts. Numeric factors remain conditional diagnostics; undefined entries are omitted.')
  for ci,(system,cent,tag,c)in enumerate(CHANNELS):
   selected=[r for r in available if r['channel']==tag+f'_n{weight}']
   if not selected:continue
   curves=[];iterations=sorted({r['iteration']for r in selected})
   for ni,n in enumerate(iterations):
    for mi,method in enumerate(('mixed','perpendicular')):
     blocks=[r for r in selected if r['iteration']==n and r['method']==method]
     if blocks:curves.append(graph('g',f'N={n}, '+('mixed'if mi==0 else'perp.'),[sum(r['jet'])/2 for r in blocks],[r['K']for r in blocks],color=COLORS[ni%len(COLORS)],style=20+mi*4,line=1+mi))
   col,row=ci%2,ci//2
   panel(pp,f'factor{ci}',(.03+col*.49,.10+(1-row)*.38,.51+col*.49,.47+(1-row)*.38),tag.replace('_',' '),'Jet-p_{T} bin midpoint [GeV]','Conditional K',curves,baseline=1)
 root.cd();ROOT.TNamed('InputCovarianceScope',input_scope).Write();ROOT.TObjString(json.dumps({'input_covariance_scope':input_scope,'covariance_scope':COVARIANCE,'final_correction_evaluated':False})).Write('metadata_json');root.Close()
 # Independent readback tests cover every emitted central value and U=B+S identity.
 check=ROOT.TFile.Open(str(productpath))
 for p in report['signal_panels']:
  tag=p['system']+'_C'+('-1-100'if p['system']=='pp'else'%g-%g'%tuple(p['centrality']));jet=p['jet_pt_GeV'];d=check.GetDirectory(f'{tag}_n{p["weight"]}/T2/J{jet[0]}_{jet[1]}/N{p["iteration"]}')
  U=arr(d.Get('inclusive_native'))
  for name in p['components']:
   hh=d.Get(name+'_normalized');cc=unfolded.covariance_array(d.Get(name+'_covariance_normalized'));np.testing.assert_allclose(measured.errors(hh)**2,np.diag(cc),rtol=1e-12,atol=1e-15)
  for method,state in p['method_status'].items():
   if not state['available']:
    if d.Get('signal_'+method+'_native'):raise RuntimeError('Undefined factor produced a signal')
    continue
   B=arr(d.Get('background_'+method+'_native'));S=arr(d.Get('signal_'+method+'_native'));np.testing.assert_allclose(U,B+S,rtol=1e-12,atol=max(abs(U).max(),1)*1e-12);report['validation']['backing_readback_objects']+=3
 check.Close();report['validation']['passed']=True;productpath.replace(outdir/'products.root')
 with(outdir/'factor_coverage.csv').open('w')as h:
  keys=['channel','threshold','jet','iteration','method','K','status','available','final_factor_usable','warnings'];w=csv.DictWriter(h,keys);w.writeheader();w.writerows(report['factor_coverage'])
 writejson(outdir/'manifest.json',report);writejson(outdir/'validation.json',report['validation']);writejson(outdir/'peak_inverse_coverage.json',report['peak_inverse_coverage']);print(json.dumps({'pages':len(report['pages']),'signal_panels':len(report['signal_panels']),'defined_factors':sum(r['available']for r in report['factor_coverage']),'undefined_factors':sum(not r['available']for r in report['factor_coverage']),'validation':report['validation']}))
if __name__=='__main__':main()
