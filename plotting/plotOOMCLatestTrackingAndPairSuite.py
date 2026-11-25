#!/usr/bin/env python3
"""PDF-only OO latest-sample tracking/response suite; raw projections are immutable.
Guidance: AN2023_081_v13 sections6.2,7.5.1,7.5.2; Run3 tracking/response macros.
Run with system PyROOT6.40 (does not load the CMSSW DrawingClasses library).
"""
import argparse, csv, hashlib, json
from pathlib import Path
from array import array
import numpy as np
import ROOT
ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.backends.backend_pdf import PdfPages
plt.rcParams.update({'font.size':9,'axes.titlesize':10,'axes.labelsize':9,'legend.fontsize':8,'pdf.fonttype':42,'savefig.dpi':120})
BASE=Path(__file__).resolve().parents[1]
SRC=BASE/'projected/OOMC_20261120'
MAN=json.loads((SRC/'manifest.json').read_text())
assert MAN['status']=='PASS' and MAN['complete'] and not MAN['errors']
UNITS={u['id']:u for u in MAN['units']}
INDEX=list(csv.DictReader((SRC/'index.csv').open()))
ROOTFILES={}
SHA={}
COLORS=['#242424','#c5392b','#2468a0']
ERROR_NOTE='Errors: stored Sumw2; ratio covariance and normalization uncertainty unavailable.'
WEIGHT_NOTE='Production weights retained; generator-event factor = 1.'

def vec(f,key):
 v=f.Get('JCard/'+key)
 if not v: raise ValueError('Missing card '+key)
 return np.array([v.GetMatrixArray()[i] for i in range(v.GetNrows())])

def source(unit,power):
 u=UNITS[unit]
 p=SRC/u['scope']/u['card_id']/'projections'/u['fold']/f'n{power}_processed.root'
 if str(p) not in ROOTFILES:
  f=ROOT.TFile.Open(str(p));assert f and not f.IsZombie() and not f.TestBit(ROOT.TFile.kRecovered),p
  ROOTFILES[str(p)]=f
  idx=[r for r in INDEX if r['unit']==unit and r['kind']=='projected' and r['power']==str(power)]
  # Record the pinned projection hash from the verified inventory; verify by streaming once.
  h=hashlib.sha256()
  with p.open('rb') as stream:
   for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
  SHA[str(p)]=h.hexdigest()
  assert len(idx)==1, (unit,power,idx)
  assert SHA[str(p)]==idx[0]['sha256'],p
 return ROOTFILES[str(p)]

def edges(ax):return np.array([ax.GetBinLowEdge(i) for i in range(1,ax.GetNbins()+2)])

def hist(f,key,cs):
 hs=[f.Get(key.format(c=c)) for c in cs]
 if any(not h for h in hs):raise ValueError(f'Missing {key} in {f.GetName()}')
 h=hs[0].Clone('detached');h.SetDirectory(0)
 for other in hs[1:]:h.Add(other)
 vals=np.array([h.GetBinContent(i) for i in range(h.GetNcells())])
 errs=np.array([h.GetBinError(i) for i in range(h.GetNcells())])
 assert np.all(np.isfinite(vals)) and np.all(np.isfinite(errs)),key
 return h

def h1(h):return edges(h.GetXaxis()),np.array([h.GetBinContent(i) for i in range(1,h.GetNbinsX()+1)]),np.array([h.GetBinError(i) for i in range(1,h.GetNbinsX()+1)])

def h2(h):
 nx,ny=h.GetNbinsX(),h.GetNbinsY()
 a=np.array([h.GetBinContent(i) for i in range(h.GetNcells())]).reshape(ny+2,nx+2)
 e=np.array([h.GetBinError(i) for i in range(h.GetNcells())]).reshape(ny+2,nx+2)
 return edges(h.GetXaxis()),edges(h.GetYaxis()),a,e

def centers(f,include_sum=True):
 ce=vec(f,'CentralityBinEdges');out=[]
 for c,(lo,hi) in enumerate(zip(ce[:-1],ce[1:])):
  if hi<=0:continue
  out.append((f'C{lo:g}-{hi:g}',f'centrality {lo:g}–{hi:g}%' if lo>=0 else 'inclusive selected events', [c]))
 if include_sum and len(out)>1:
  cs=[c for _,_,v in out for c in v]
  out.append(('C0-100','centrality 0–100% (sum)',cs))
 return out

def coverage(unit):
 u=UNITS[unit]
 return f"{u['scope'].upper()}: {u['source_file_count']} forests; {int(u['processed_events']):,} processed events"

def agree_sources(a,b):
 ua,ub=UNITS[a],UNITS[b]
 for key in ['indices','campaign','processed_events']:
  assert ua[key]==ub[key],(a,b,key)

def check_cards(a,b):
 keys=['DataType','MatchJets','JetPtWeight','SubeventCut','CentralityBinEdges','JetPtBinEdgesEEC','TrackPtBinEdgesEEC','TrackPtBinEdges','JetRadius','MinJetPtCut','MaxJetPtCut','JetEtaCut','TrackEtaCut','ZVertexCut','MinPairTrackPt','DisableTrackPairEfficiencyCorrection']
 for k in keys:np.testing.assert_allclose(vec(a,k),vec(b,k),rtol=1e-6,atol=1e-7,err_msg=k)
 assert vec(a,'JetRadius')[0]==np.float32(.4)

def check_exposure(a,b,cs,samejets=True):
 x=hist(a,'multiplicity/multiplicity_C{c}',cs);y=hist(b,'multiplicity/multiplicity_C{c}',cs)
 for h in [x,y]:assert h.GetBinContent(0)==0 and h.GetBinContent(h.GetNbinsX()+1)==0
 nr,ng=x.Integral('width'),y.Integral('width')
 np.testing.assert_allclose(nr,ng,rtol=1e-4)
 if samejets:
  j=hist(a,'inclusiveJet/inclusiveJetPt_C{c}',cs);k=hist(b,'inclusiveJet/inclusiveJetPt_C{c}',cs)
  np.testing.assert_allclose(h1(j)[1],h1(k)[1],rtol=1e-4,atol=1e-4)
 return nr,ng

def density_rebin(h,factor):
 e,v,s=h1(h)
 assert len(v)%factor==0
 w=np.diff(e); n=len(v)//factor
 vv=(v*w).reshape(n,factor).sum(1);ss=np.sqrt(((s*w)**2).reshape(n,factor).sum(1))
 ee=e[::factor];ww=np.diff(ee)
 return ee,vv/ww,ss/ww

def ratio(a,ae,b,be):
 ok=b>0;v=np.full_like(b,np.nan);s=v.copy()
 v[ok]=a[ok]/b[ok];s[ok]=np.hypot(ae[ok]/b[ok],v[ok]*be[ok]/b[ok])
 return v,s,ok

class Output:
 def __init__(self,name,out):
  self.out=out/name;self.out.mkdir(parents=True,exist_ok=True)
  self.root=ROOT.TFile(str(self.out/'histograms.root'),'RECREATE')
  self.atlas=PdfPages(self.out/'all_plots.pdf');self.rows=[];self.saved=set();self.count=0
  self.csvfile=(self.out/'one_dimensional_values.csv').open('w',newline='');self.csv=csv.writer(self.csvfile)
  self.csv.writerow(['plot','series','bin_low','bin_high','value','error','ratio_to_first','ratio_error','valid_denominator'])
 def raw(self,h,name):
  name=name.replace('/','__')
  if name in self.saved:return
  self.root.cd();h.Write(name);self.saved.add(name)
 def save(self,fig,stem,meta):
  p=self.out/(stem+'.pdf');p.parent.mkdir(parents=True,exist_ok=True)
  fig.savefig(p);self.atlas.savefig(fig);plt.close(fig)
  self.rows.append({'pdf':str(p.relative_to(self.out)),'status':'DRAWN',**meta});self.count+=1
  if self.count%20==0:print(self.out.name,self.count,flush=True)
 def skip(self,stem,reason,**meta):self.rows.append({'pdf':stem+'.pdf','status':'UNSUPPORTED','reason':reason,**meta})
 def close(self,notes):
  self.atlas.close();self.root.Close();self.csvfile.close()
  (self.out/'manifest.json').write_text(json.dumps({'status':'COMPLETE','pdf_pages':self.count,'sources':SHA,'note':'AN2023_081_v13.pdf; sections6.2,7.5.1,7.5.2','notes':notes,'products':self.rows},indent=2)+'\n')
  (self.out/'README.txt').write_text('\n'.join(notes)+'\n\nIndividual PDF files and all_plots.pdf contain identical pages. histograms.root retains raw source histograms including flow. CSV contains plotted 1D values and approximate ratio errors.\n')
  print('COMPLETE',self.out.name,self.count,flush=True)

def draw_comparison(out,ax,rat,series,stem,xlabel,xlim,logx=False,logy=False,ylabel='Weighted density'):
 # series: (label,(edges,values,errors)); common bins and denominator.
 first=series[0][1];e,den,de=first;xx=(e[:-1]+e[1:])/2
 rr=[]
 for i,(lab,(ed,v,s)) in enumerate(series):
  np.testing.assert_allclose(e,ed,rtol=1e-10,atol=1e-10)
  ax.errorbar(xx,v,yerr=s,fmt='.',ms=2.5,lw=.5,color=COLORS[i],label=lab)
  r,re,ok=ratio(v,s,den,de)
  if i:
   rat.errorbar(xx[ok],r[ok],yerr=re[ok],fmt='.',ms=2.5,lw=.5,color=COLORS[i]);rr.append((r,re))
  for j in range(len(v)):out.csv.writerow([stem,lab,e[j],e[j+1],v[j],s[j],r[j] if i else 1 if ok[j] else np.nan,re[j] if i else 0 if ok[j] else np.nan,int(ok[j])])
 if logx:ax.set_xscale('log');rat.set_xscale('log')
 view=(xx>=xlim[0])&(xx<=xlim[1]);positive=np.concatenate([d[1][1][view] for d in series]);positive=positive[positive>0]
 if logy and len(positive):ax.set_yscale('log');ax.set_ylim(positive.min()*.45,positive.max()*3)
 lo,hi=.8,1.2
 for r,re in rr:
  good=view&np.isfinite(r)&np.isfinite(re)
  if good.any():lo=min(lo,float(np.min(r[good]-re[good])));hi=max(hi,float(np.max(r[good]+re[good])))
 span=hi-lo;rat.set_ylim(lo-.05*span,hi+.05*span)
 for a in [ax,rat]:a.set_xlim(xlim);a.grid(alpha=.18)
 ax.set_ylabel(ylabel);ax.legend(loc='best');ax.tick_params(labelbottom=False)
 rat.axhline(1,color='.45',ls='--',lw=.7);rat.set_ylabel('Ratio to gen');rat.set_xlabel(xlabel)
 return bool(len(positive))

def header(fig,title,subtitle,footer):
 fig.suptitle('CMS Simulation Preliminary  |  OO, 5.36 TeV, R = 0.4\n'+title,fontsize=12,y=.985)
 fig.text(.5,.905,subtitle,ha='center',va='top',fontsize=9)
 fig.text(.5,.015,footer,ha='center',fontsize=7.5)

def track_pages(out,unitr,unitg,label):
 agree_sources(unitr,unitg);rf,gf=source(unitr,1),source(unitg,1);check_cards(rf,gf)
 for ctag,ctitle,cs in centers(rf):
  nr,ng=check_exposure(rf,gf,cs)
  if not ng:continue
  te=vec(rf,'TrackPtBinEdges')
  selections=[('trackPt',None,None,None)]+[(f'angles_T{lo:g}-{hi:g}',i,lo,hi) for i,(lo,hi) in enumerate(zip(te[:-1],te[1:]))]
  for kind,t,lo,hi in selections:
   variables=['Pt'] if t is None else ['Eta','Phi'];fig,axes=plt.subplots(2,len(variables),figsize=(6.4*len(variables),6.5),squeeze=False,gridspec_kw={'height_ratios':[3,1]})
   fig.subplots_adjust(left=.1,right=.98,bottom=.1,top=.85,hspace=.05,wspace=.25)
   stem=f'{label}/{ctag}_{kind}'
   for j,v in enumerate(variables):
    suf='' if t is None else f'T{t}'
    keys=[f'track/track{v}_C{{c}}{suf}',f'track/track{v}_C{{c}}{suf}',f'trackUncorrected/trackUncorrected{v}_C{{c}}{suf}']
    series=[]
    for name,f,key,norm in zip(['Generated particles','Corrected tracks','Uncorrected tracks'],[gf,rf,rf],keys,[ng,nr,nr]):
     h=hist(f,key,cs);out.raw(h,stem+v+name);e,y,s=density_rebin(h,5 if t is None else 2);series.append((name,(e,y/norm,s/norm)))
    lim=(max(.5,float(vec(rf,'MinTrackPtCut')[0])),series[0][1][0][-1]) if t is None else (series[0][1][0][0],series[0][1][0][-1])
    draw_comparison(out,axes[0,j],axes[1,j],series,stem+v,{'Pt':r'$p_T^{ch}$ (GeV)','Eta':r'$\eta$','Phi':r'$\varphi$'}[v],lim,t is None,t is None,r'$(1/\sum w_{evt})\,dN/dx$')
   selection='inclusive tracks' if t is None else f'inclusive tracks, {lo:g} < track pT < {hi:g} GeV'
   header(fig,f'{label}; {ctitle}; {selection}',coverage(unitr),ERROR_NOTE+'\n'+WEIGHT_NOTE)
   out.save(fig,stem,{'sources':[unitr,unitg],'centrality':ctitle,'event_sumw_reco':nr,'event_sumw_gen':ng,'common_jet_spectrum':'PASS'})

def jet_sum(f,cs,jlo,jhi):
 h=hist(f,'inclusiveJet/inclusiveJetPt_C{c}',cs);e,v,s=h1(h)
 if jhi>e[-1]:
  # Coarse QA spectrum stops at500; do not silently discard its overflow.
  # Event normalization below is used for these diagnostics, so no extrapolation is needed.
  return None
 lo=np.where(np.isclose(e,jlo,rtol=0,atol=1e-5))[0];hi=np.where(np.isclose(e,jhi,rtol=0,atol=1e-5))[0]
 if len(lo)!=1 or len(hi)!=1:return None
 return float(np.dot(v[lo[0]:hi[0]],np.diff(e)[lo[0]:hi[0]]))

def eec_pages(out,units,label,mode):
 # First is generator reference. mode=paired fixes the reconstructed jet population;
 # mode=effects compares gen/gen, gen/reco, reco/gen on common event exposure.
 for n in [1,2]:
  fs=[source(u,n) for u in units]
  for u in units[1:]:agree_sources(units[0],u)
  for f in fs[1:]:check_cards(fs[0],f)
  jf=vec(fs[0],'JetPtBinEdgesEEC');tf=vec(fs[0],'TrackPtBinEdgesEEC')
  ts=[int(np.argmin(abs(tf-t))) for t in [2,2.5,3]]
  for ctag,ctitle,cs in centers(fs[0]):
   for f in fs[1:]:check_exposure(fs[0],f,cs,samejets=mode=='paired')
   norm=hist(fs[0],'multiplicity/multiplicity_C{c}',cs).Integral('width')
   if norm<=0:continue
   for j,(jlo,jhi) in enumerate(zip(jf[:-1],jf[1:])):
    stem=f'{label}/n{n}/{ctag}_J{jlo:g}-{jhi:g}'
    if jhi<=vec(fs[0],'MinJetPtCut')[0]:out.skip(stem,'Below selected jet-pT support');continue
    fig,axes=plt.subplots(2,3,figsize=(15,6.8),gridspec_kw={'height_ratios':[3,1]},squeeze=False)
    fig.subplots_adjust(left=.065,right=.985,top=.83,bottom=.11,wspace=.26,hspace=.05)
    drawn=False
    for k,t in enumerate(ts):
     series=[]
     names=['RecoGen: particles','RecoReco: corrected tracks'] if mode=='paired' else ['GenGen','GenReco (tracking)','RecoGen (jet effects)']
     for lab,f in zip(names,fs):
      key=f'energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C{{c}}T{t}J{j}'
      h=hist(f,key,cs);out.raw(h,stem+f'_T{tf[t]:g}_'+lab);ed,y,s=h1(h);series.append((lab,(ed,y/norm,s/norm)))
     if not any(np.any(s[1][1]>0) for s in series):
      axes[0,k].text(.5,.5,'No populated pairs',ha='center',transform=axes[0,k].transAxes);continue
     drawn|=draw_comparison(out,axes[0,k],axes[1,k],series,stem+f'_T{tf[t]:g}',r'$\Delta r$',(.006,.8),True,True,r'EEC / $\sum w_{evt}$ / $\Delta r$')
     axes[0,k].set_title(f'track pT > {tf[t]:g} GeV')
    if not drawn:plt.close(fig);out.skip(stem,'No populated pairs in source histograms');continue
    jetkind='same reconstructed jets' if mode=='paired' else 'jet bins defined separately at reco/gen level'
    title=f'{label}; {ctitle}; {jlo:g}–{jhi:g} GeV jets; n={n}'
    subtitle=coverage(units[0])+'\n'+jetkind+'; residual pair correction OFF; no subtraction or unfolding'
    header(fig,title,subtitle,ERROR_NOTE+'\n'+WEIGHT_NOTE)
    out.save(fig,stem,{'sources':units,'centrality':ctitle,'jet_bin':[jlo,jhi],'power':n,'thresholds':[2,2.5,3],'normalization':'common selected-event sumw; no independent shape or jet normalization','type':'tracking EEC closure diagnostic' if mode=='paired' else 'reconstruction-effect comparison, not full-chain closure'})

def matrix(ax,h,fig,title,xlabel,ylabel):
 xe,ye,a,err=h2(h);v=a[1:-1,1:-1]
 assert np.all(v>=0)
 sums=v.sum(axis=0);p=np.divide(v,sums[None,:],out=np.zeros_like(v),where=sums[None,:]>0)
 positive=p[p>0]
 ax.set_title(title)
 if len(positive):
  im=ax.pcolormesh(xe,ye,np.ma.masked_where(p<=0,p),norm=LogNorm(vmin=max(float(positive.min()),1e-7),vmax=1),cmap='viridis',rasterized=True)
  fig.colorbar(im,ax=ax,pad=.02).set_label('P(gen bin | reco bin, matched)')
  # Retain all native bins numerically; zero lower edges cannot be on log axes.
  for axis,ed in [('x',xe),('y',ye)]:
   pos=ed[ed>0]
   if len(pos)>1:
    getattr(ax,'set_'+axis+'scale')('log');getattr(ax,'set_'+axis+'lim')(pos[0],ed[-1])
  lo=max(xe[xe>0][0],ye[ye>0][0]);hi=min(xe[-1],ye[-1]);ax.plot([lo,hi],[lo,hi],ls='--',lw=.6,color='r')
 else:ax.text(.5,.5,'No populated matched pairs',transform=ax.transAxes,ha='center')
 ax.set_xlabel(xlabel);ax.set_ylabel(ylabel)
 return {'regular_sumw':float(v.sum()),'flow_sumw':float(a.sum()-v.sum()),'supported_reco_slices':int(np.count_nonzero(sums)),'conditional_column_max_error':float(np.max(abs(p[:,sums>0].sum(0)-1))) if np.any(sums>0) else None,'nonpositive_edge_display_bins_omitted':bool(xe[0]<=0 or ye[0]<=0)}

def pairs(out):
 audits=[]
 for label,unit in [('full_inclusive','OO_MC_integrated_trackPairResolution__raw'),('partial_split','OO_MC_split_trackPairResolution__raw')]:
  f1,f2=source(unit,1),source(unit,2)
  je=vec(f1,'JetPtBinEdgesEEC');te=vec(f1,'TrackPtBinEdgesEEC')
  for ctag,ctitle,cs in centers(f1):
   for j,(lo,hi) in enumerate(zip(je[:-1],je[1:])):
    for threshold in [.5,1,1.5,2,2.5,3]:
     t=int(np.argmin(abs(te-threshold)));assert abs(te[t]-threshold)<1e-6
     stem=f'{label}/{ctag}/J{lo:g}-{hi:g}_T{threshold:g}'
     if hi<=vec(f1,'MinJetPtCut')[0]:out.skip(stem,'Below selected jet-pT support');continue
     suffix=f'_C{{c}}J{j}T{t}'
     angle=hist(f1,'particleDeltaRResponseMatrix/particleDeltaRResponseMatrix'+suffix,cs)
     hists=[angle]+[hist(f,'particlePtResponseMatrix/particlePtResponseMatrix'+suffix,cs) for f in [f1,f2]]+[hist(f,'particlePairPtClosure/particlePairPtClosure'+suffix,cs) for f in [f1,f2]]
     if not any(h.Integral()>0 for h in hists):out.skip(stem,'No matched pairs in these source selections');continue
     fig,axes=plt.subplots(2,3,figsize=(16,9.3));fig.subplots_adjust(left=.065,right=.97,bottom=.105,top=.83,wspace=.44,hspace=.38)
     record={'plot':stem,'source':unit,'centrality':ctitle,'jet_bin':[lo,hi],'track_threshold':threshold}
     for k,(h,title,x,y) in enumerate(zip(hists[:3],['Pair angle (no energy power)','Pair momentum, n=1','Pair momentum, n=2'],[r'Reco $\Delta r$',r'Reco $p_{T1}p_{T2}$ (GeV$^2$)',r'Reco $(p_{T1}p_{T2})^2$ (GeV$^4$)'],[r'Gen $\Delta r$',r'Gen $p_{T1}p_{T2}$ (GeV$^2$)',r'Gen $(p_{T1}p_{T2})^2$ (GeV$^4$)'])):
      record[title]=matrix(axes[0,k],h,fig,title,x,y);out.raw(h,stem+title)
     for k,h in enumerate(hists[3:]):
      e,v,s=h1(h);total=v.sum();ax=axes[1,k];out.raw(h,stem+f'ratio_n{k+1}')
      if total>0:
       x=(e[:-1]+e[1:])/2;ax.errorbar(x,v/total,yerr=s/total,fmt='.',ms=3,lw=.5,color=COLORS[1]);ax.set_yscale('log')
       for b in range(len(v)):out.csv.writerow([stem,f'momentum_ratio_n{k+1}',e[b],e[b+1],v[b]/total,s[b]/total,'','',int(total>0)])
      ax.axvline(1,color='.4',ls='--',lw=.8);ax.set_xlim(e[0],e[-1]);ax.set_title(f'Momentum-ratio distribution, n={k+1}');ax.set_xlabel(r'$[(p_{T1}p_{T2})_{reco}/(p_{T1}p_{T2})_{gen}]^{%d}$'%(k+1));ax.set_ylabel('Probability / stored bin')
      record[f'ratio_n{k+1}']={'regular_sumw':float(total),'flow_sumw':float(h.GetBinContent(0)+h.GetBinContent(h.GetNbinsX()+1))}
     axes[1,2].axis('off');axes[1,2].text(0,1,'Matched-pair response, not efficiency.\n\nConditional matrices normalize each reco slice\nover regular gen bins. Empty slices are blank.\n\nFlow and all original bins retained in ROOT.\nNonpositive lower-edge bins omitted on log axes.\n\nRatio-spectrum errors keep the normalizer fixed.\n\nMatching uses the single-track selection;\nMinPairTrackPt=2 does not apply to this family.',va='top',linespacing=1.6,fontsize=10)
     header(fig,f'{ctitle}; reco jets {lo:g}–{hi:g} GeV; min reco track pT > {threshold:g} GeV',coverage(unit),WEIGHT_NOTE+'\nUncertainties are not event-bootstrap estimates; no correction fit or efficiency inference.')
     out.save(fig,stem,record);audits.append(record)
 (out.out/'response_audit.json').write_text(json.dumps(audits,indent=2)+'\n')

def main():
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=BASE/'figures/OOMC');p.add_argument('--family',choices=['tracking','pairs','comparisons','all'],default='all');a=p.parse_args()
 if a.family in ['tracking','all']:
  o=Output('tracking_closure',a.out)
  track_pages(o,'OO_MC_integrated_GenReco__all','OO_MC_integrated_GenGen__all','full_inclusive')
  track_pages(o,'OO_MC_split_GenReco__all','OO_MC_split_GenGen__all','partial_split')
  for wp in ['Nominal','Loose','Tight']:
   ur=f'OO_{wp}_RecoReco__reco';ug=f'OO_{wp}_RecoGen__gen'
   track_pages(o,ur,ug,wp);eec_pages(o,[ug,ur],wp,'paired')
  o.close(['Single-track closure follows AN6.2: generated, corrected, and uncorrected spectra per weighted selected event.','Full inclusive uses GenReco/GenGen; working-point suites use same reconstructed-jet RecoReco/RecoGen pairs. Common forest indices, cards, event exposure and same-jet spectra are checked.','EEC tracking diagnostic follows AN7.5.1: same reconstructed jets, all origins, residual pair correction OFF. This is not closure after a newly derived table.','Requested EEC thresholds0.5,1,1.5 have only effective>2GeV support; the independent single-track spectra retain their actual lower-pT support.','All supported native angular track-pT bins are plotted; source histograms stop the inclusive track-pT spectrum at50GeV, with overflow preserved in ROOT.','Paired-table working-point samples are partial and have different forest coverage; do not compare them as a common-event systematic scan.',ERROR_NOTE,WEIGHT_NOTE])
 if a.family in ['comparisons','all']:
  o=Output('reconstruction_comparisons',a.out)
  for prefix,label in [('integrated','full_inclusive'),('split','partial_split')]:
   eec_pages(o,[f'OO_MC_{prefix}_{m}__all' for m in ['GenGen','GenReco','RecoGen']],label,'effects')
  o.close(['AN7.5.2-style reconstruction-effect comparisons: GenGen, GenReco and RecoGen. These are diagnostics before subtraction, residual pair correction and unfolding, not full-chain closure.','Common selected-event exposure normalization preserves jet migration and tracking effects; no independent unit-area or per-jet normalization.','Requested EEC thresholds0.5,1,1.5 have the same effective2GeV pair floor; distinct supported thresholds2,2.5,3 shown.','Native differential jet bins are retained; bins below40GeV are unsupported. Split coverage is partial.',ERROR_NOTE,WEIGHT_NOTE])
 if a.family in ['pairs','all']:
  o=Output('pair_response',a.out);pairs(o);o.close(['Matched-pair angle and momentum response based on trackParticleMatchingPlotterRun3 / AN7.5.1. This is response, not efficiency.','Unlike EEC pair filling, ConstructParticleResponses uses the single-track threshold and does NOT apply MinPairTrackPt. The requested0.5,1,1.5,2,2.5,3 thresholds are physically distinct here.','Every supported differential jet bin, inclusive and centrality split, is shown. Inclusive complete817forests; centralitysplit partial2forests.','Matrix is P(gen bin | reco bin, matched, regular range). Each supported column is checked to sum to1. Flow and unshown log-edge bins are preserved in histograms.root.','Both n1/n2 momentum responses are shown; angle response has no n dependence. Ratio spectra use fixed regular-bin normalizers.',WEIGHT_NOTE])
 for f in ROOTFILES.values():f.Close()
if __name__=='__main__':main()
