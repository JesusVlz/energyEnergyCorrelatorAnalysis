#!/usr/bin/env python3
"""PDF-only QA and independently folded OO MC response closure diagnostics.

Read-only inputs. Native response axes are ROOT X=reco, Y=truth. Plot matrices
have truth columns/reco rows. Iterative Bayes uses native total marginals,
matched/total reco subtraction, and matched/total truth acceptance; all stored
jet guard bins are retained. Closure targets the response-defined truth, not
an independently reconstructed GenGen cone or a complete detector correction.
"""
import argparse, csv, hashlib, json, math, os, subprocess, tempfile, shutil
from array import array
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import ROOT
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
REPO=Path(__file__).resolve().parents[1]
BASE=REPO/'projected/OOMC_20261120'
OUT=REPO/'figures/OOMC'
ITERATIONS=[2,4,6,8,10]
THRESHOLDS=[2.,2.5,3.]
EDGES=np.array([5,10,20,40,80,120,160,200,300,500,5020],float)
COLORS=['#0072B2','#D55E00','#009E73','#CC79A7','#E69F00']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
 'axes.spines.right':False,'pdf.fonttype':42,'figure.facecolor':'white','savefig.facecolor':'white'})


def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as s:
  for b in iter(lambda:s.read(8*1024*1024),b''):h.update(b)
 return h.hexdigest()


def divide(a,b,fill=np.nan):
 a,b=np.broadcast_arrays(np.asarray(a,float),np.asarray(b,float))
 return np.divide(a,b,out=np.full(a.shape,fill,float),where=b!=0)


def edges(axis):return np.array([axis.GetBinLowEdge(i) for i in range(1,axis.GetNbins()+2)])


def vector(f,key):
 o=f.Get('JCard/'+key)
 return np.array([o.GetMatrixArray()[i] for i in range(o.GetNoElements())]) if o else np.array([])


def hist(f,path):
 h=f.Get(path)
 if not h or not h.InheritsFrom('TH1'):raise ValueError('Missing '+path+' in '+f.GetName())
 if h.GetDimension()==1:
  allv=np.array([h.GetBinContent(i) for i in range(h.GetNbinsX()+2)])
  err=np.array([h.GetBinError(i) for i in range(1,h.GetNbinsX()+1)])
  val=allv[1:-1];flow=float(allv[0]+allv[-1]);ey=None
 elif h.GetDimension()==2:
  nx,ny=h.GetNbinsX(),h.GetNbinsY()
  allv=np.frombuffer(h.GetArray(),dtype=np.float64,count=(nx+2)*(ny+2)).copy().reshape(ny+2,nx+2).T
  val=allv[1:-1,1:-1].copy()
  err=np.sqrt(np.frombuffer(h.GetSumw2().GetArray(),dtype=np.float64,count=(nx+2)*(ny+2)).copy().reshape(ny+2,nx+2).T[1:-1,1:-1]) if h.GetSumw2N() else np.sqrt(np.abs(val))
  flow=float(allv.sum()-val.sum());ey=edges(h.GetYaxis())
 else:raise ValueError('Only 1D/2D extraction supported')
 if not np.isfinite(allv).all():raise ValueError('Nonfinite input '+path)
 return {'hist':h,'v':val,'err':err,'x':edges(h.GetXaxis()),'y':ey,'flow':flow,'path':path}


def savehist(output,name,item):
 output.cd();clone=item['hist'].Clone(name);clone.SetDirectory(output);clone.Write();clone.SetDirectory(0)


def savearray(output,name,values,x=None,y=None):
 values=np.asarray(values,float);x=np.arange(values.shape[0]+1,dtype=float) if x is None else np.asarray(x,float)
 if values.ndim==1:
  h=ROOT.TH1D(name,name,len(values),array('d',x))
  for i,v in enumerate(values):h.SetBinContent(i+1,float(v) if np.isfinite(v) else 0.)
 else:
  y=np.arange(values.shape[1]+1,dtype=float) if y is None else np.asarray(y,float)
  h=ROOT.TH2D(name,name,*[len(x)-1,array('d',x),len(y)-1,array('d',y)])
  for i,j in zip(*np.nonzero(np.isfinite(values)&(values!=0))):h.SetBinContent(int(i+1),int(j+1),float(values[i,j]))
 output.cd();h.Write()
 # Undefined values are zero in this derived ROOT object, with a separate mask.
 if np.any(~np.isfinite(values)):
  savearray(output,name+'_defined',np.isfinite(values).astype(float),x,y)


def table(path,header,rows):
 with Path(path).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(header);w.writerows(rows)


def export_hist(folder,output,name,item):
 savehist(output,name,item)
 v=item['v'];e=item['err'];x=item['x'];y=item['y']
 if v.ndim==1:
  table(folder/(name+'.csv'),['bin','low','high','stored_bin_density' if item['hist'].GetName().startswith('inclusiveJet') else 'weighted_sum','stored_error'],[(i,x[i],x[i+1],v[i],e[i]) for i in range(len(v))])
 else:
  table(folder/(name+'.csv'),(['phi_bin','eta_bin','phi_low','phi_high','eta_low','eta_high','stored_bin_density','stored_error'] if item['hist'].GetName().startswith('inclusiveJet') else ['reco_bin','truth_bin','reco_low','reco_high','truth_low','truth_high','weighted_sum','stored_error']),[(i,j,x[i],x[i+1],y[j],y[j+1],v[i,j],e[i,j]) for i,j in zip(*np.nonzero((v!=0)|(e!=0)))])


def figure(title,subtitle,rows=1,cols=1,figsize=None):
 fig,ax=plt.subplots(rows,cols,figsize=figsize or (7.5*cols,5.7*rows),squeeze=False)
 fig.suptitle(title,fontsize=15,fontweight='semibold',y=.98)
 fig.text(.5,.935,subtitle,ha='center',fontsize=9)
 fig.subplots_adjust(left=.08,right=.96,top=.85,bottom=.15,hspace=.42,wspace=.32)
 return fig,ax


def finish(pdf,fig,footer):
 fig.text(.5,.022,footer,ha='center',fontsize=8,color='#444444')
 pdf.savefig(fig);plt.close(fig)


def norm(v):
 a=np.asarray(v);p=a[np.isfinite(a)&(a>0)]
 return LogNorm(max(p.min(),p.max()*1e-7),p.max()) if len(p) and p.max()>p.min() else None


def matrix(ax,v,title,labels=None,log=True):
 v=np.asarray(v);z=np.ma.masked_invalid(v)
 if log:z=np.ma.masked_less_equal(z,0)
 im=ax.imshow(z,origin='lower',aspect='auto',interpolation='nearest',norm=norm(v) if log else None,cmap='viridis')
 ax.set_title(title,fontsize=11);ax.set_xlabel('Truth jet pT bin [GeV]');ax.set_ylabel('Reco jet pT bin [GeV]')
 if labels:
  n=len(labels);step=v.shape[0]//n;pos=(np.arange(n)+.5)*step-.5
  ax.set_xticks(pos);ax.set_xticklabels(labels,rotation=60,ha='right',fontsize=7);ax.set_yticks(pos);ax.set_yticklabels(labels,fontsize=7)
  if step>1:
   for i in range(step,v.shape[0],step):ax.axhline(i-.5,color='white',lw=.3,alpha=.5);ax.axvline(i-.5,color='white',lw=.3,alpha=.5)
   ax.set_xlabel('Truth jet pT block; ΔR within each block');ax.set_ylabel('Reco jet pT block; ΔR within each block')
 plt.colorbar(im,ax=ax,fraction=.045,pad=.02)


def labels():return [f'{a:g}–{b:g}' for a,b in zip(EDGES[:-1],EDGES[1:])]


def step(ax,x,y,label=None,**kw):
 ax.stairs(y,x,label=label,baseline=None,**kw);ax.grid(alpha=.2)


def loadresponse(f,ci,threshold=None):
 stem='oneDimensionalJetPtUnfolding' if threshold is None else 'jetPtUnfolding'
 suffix=f'_C{ci}'
 if threshold is not None:
  th=vector(f,'TrackPtBinEdgesEEC');ti=np.flatnonzero(np.isclose(th[:-1],threshold))
  if len(ti)!=1:raise ValueError('Unaligned threshold')
  suffix+=f'T{int(ti[0])}'
 data={k.lower():hist(f,stem+k+'/'+stem+k+suffix) for k in ['Measured','Truth','Response']}
 if threshold is not None:data['covariance']=hist(f,stem+'Covariance/'+stem+'Covariance'+suffix)
 return data


def audit(d):
 r=d['response']['v'];m=d['measured']['v'];t=d['truth']['v']
 reco=m-r.sum(axis=1);truth=t-r.sum(axis=0)
 reco_relative=divide(reco,np.maximum(m,r.sum(axis=1)),0);truth_relative=divide(truth,np.maximum(t,r.sum(axis=0)),0)
 result={'measured_sum':float(m.sum()),'truth_sum':float(t.sum()),'response_sum':float(r.sum()),'reco_residual_sum':float(reco.sum()),'truth_residual_sum':float(truth.sum()),'min_reco_residual':float(reco.min()),'min_truth_residual':float(truth.min()),'min_reco_relative_residual':float(reco_relative.min()),'min_truth_relative_residual':float(truth_relative.min()),'flows':{k:v['flow'] for k,v in d.items()},'negative_reco_residual_bins':int((reco<0).sum()),'negative_truth_residual_bins':int((truth<0).sum())}
 if np.any(r<0) or np.any(m<0) or np.any(t<0):raise ValueError('Signed unfolding input')
 if any(abs(v)>max(1.,result['truth_sum'])*1e-12 for k,v in result['flows'].items() if k!='covariance'):raise ValueError('Nonzero response flow: explicit treatment required')
 if min(reco_relative.min(),truth_relative.min()) < -2e-5:raise ValueError('Marginals not nested beyond documented float tolerance')
 result['policy']='Raw residuals retained, including tiny float-rounding negatives. No negative-value clipping. Deterministic closure only; no uncertainty certification.'
 return result


def unfold(train,validation):
 r=train['response']['v'];m=train['measured']['v'];t=train['truth']['v'];measured=validation['measured']['v']
 probability=divide(r,t[None,:],0);eff=probability.sum(axis=0);purity=divide(r.sum(axis=1),m,0)
 # Algebraic template correction, evaluated in every stored reconstructed bin.
 observed=measured*purity;prior=t.copy();result={}
 for it in range(1,max(ITERATIONS)+1):
  expectation=probability@prior
  prior=divide(prior*(probability.T@divide(observed,expectation,0)),eff,0)
  if it in ITERATIONS:
   unfolded=prior.copy();unfolded[eff<=0]=np.nan
   refold=divide(probability@np.nan_to_num(unfolded),purity)
   result[it]={'unfolded':unfolded,'refolded':refold,'ratio':divide(unfolded,validation['truth']['v']),'refold_ratio':divide(refold,measured)}
 return result,eff,purity


def closure_plot(pdf,training,validation,subtitle,jet=False):
 results,eff,purity=unfold(training,validation);x=np.arange(len(eff));fig,axes=figure('Independent-fold iterative Bayes closure',subtitle,2,2,(15,9))
 target=validation['truth']['v'];meas=validation['measured']['v']
 axes[0,0].plot(x,target,color='black',lw=1.4,label='Validation response-defined truth');axes[0,1].plot(x,meas,color='black',lw=1.4,label='Validation measured')
 for it,color in zip(ITERATIONS,COLORS):
  q=results[it];axes[0,0].plot(x,q['unfolded'],color=color,lw=.8,label=f'{it} iterations');axes[0,1].plot(x,q['refolded'],color=color,lw=.8,label=f'{it} iterations')
  axes[1,0].plot(x,q['ratio'],color=color,lw=.8);axes[1,1].plot(x,q['refold_ratio'],color=color,lw=.8)
 for ax in axes[0]:ax.set_yscale('log');ax.set_ylabel('Raw weighted bin sum');ax.legend(fontsize=7,loc='best',ncol=2)
 for ax in axes[1]:ax.axhline(1,color='black',ls=':',lw=1);ax.set_ylim(.5,1.5)
 axes[1,0].set_ylabel('Unfolded / response truth');axes[1,1].set_ylabel('Refolded / measured')
 for ax,key in zip(axes[1],['ratio','refold_ratio']):
  vals=np.concatenate([q[key][np.isfinite(q[key])] for q in results.values()])
  if len(vals):
   lo=min(.99,float(vals.min()));hi=max(1.01,float(vals.max()));pad=.1*(hi-lo);ax.set_ylim(max(0,lo-pad),hi+pad)
  else:ax.text(.5,.5,'No supported ratio bins',ha='center',transform=ax.transAxes)
 for ax in axes.flat:
  ax.grid(alpha=.2);ax.set_xlabel('Stored jet-pT bin' if jet else 'Flattened (jet pT, ΔR) bin')
  if jet:ax.set_xticks(x);ax.set_xticklabels(labels(),rotation=45,ha='right',fontsize=7)
  else:
   for b in range(32,len(eff),32):ax.axvline(b-.5,color='gray',alpha=.3,lw=.5)
 finish(pdf,fig,'All finite supported ratios shown. Guard bins retained. No uncertainty bars or optimal iteration claim.')
 return results,eff,purity


def closure_export(folder,output,prefix,result,eff,purity):
 rows=[]
 for it,v in result.items():
  for name,a in v.items():savearray(output,f'{prefix}_{name}_iter{it}',a)
  for i in range(len(eff)):rows.append([it,i,eff[i],purity[i],v['unfolded'][i],v['refolded'][i],v['ratio'][i],v['refold_ratio'][i]])
 table(folder/(prefix+'_closure.csv'),['iteration','bin','training_matched_over_truth','training_matched_over_measured','unfolded','refolded','unfolded_over_validation_truth','refolded_over_validation_measured'],rows)


def angular_closure(pdf,result,d,subtitle):
 n=len(d['truth']['v'])//10;dr=d['truth']['x'][:n+1];fig,axs=figure('Response-truth closure in every native jet bin',subtitle,2,5,(18,8))
 for j,ax in enumerate(axs.flat):
  arrays=[result[it]['ratio'][j*n:(j+1)*n] for it in ITERATIONS]
  vals=np.concatenate([q[np.isfinite(q)] for q in arrays])
  ax.set_title(labels()[j]+' GeV',fontsize=10);ax.set_xlabel('ΔR');ax.set_ylabel('Unfolded / truth')
  ax.set_xlim(max(dr[1]*.1,1e-6),dr[-1]);ax.set_xscale('log')
  if len(vals):
   for it,c,q in zip(ITERATIONS,COLORS,arrays):step(ax,dr,q,color=c,lw=.8,label=f'{it}')
   lo=min(.99,float(vals.min()));hi=max(1.01,float(vals.max()));pad=.1*(hi-lo);ax.set_ylim(max(0,lo-pad),hi+pad)
   ax.axhline(1,color='black',ls=':',lw=.7)
  else:
   ax.text(.5,.5,'No supported\nclosure bins',ha='center',va='center',transform=ax.transAxes,fontsize=9);ax.set_ylim(0,2)
 axs[0,1].legend(title='Iterations',fontsize=6,ncol=2)
 finish(pdf,fig,'All finite ratio bins shown; the first ΔR bin is shown above its zero edge. Truth guards can be weakly constrained; no precision-closure claim.')


def response_suite(args,manifest):
 for scope in ['integrated','split']:
  status='complete' if scope=='integrated' else 'partial'
  centr=[(-1,100)] if scope=='integrated' else [(-1,0),(0,30),(30,50),(50,90),(90,100)]
  coverage='817 forests; 99,668,000 source events; A/B ≈49.834M each' if scope=='integrated' else 'PARTIAL: 2 forests; 73,000 source events; A/B 36,500 each'
  for guard in [5,10]:
   category=f'OO_MC_{scope}_truthGuard{guard}';paths={fold:{n:BASE/status/category/'projections'/fold/f'n{n}_processed.root' for n in [1,2]} for fold in ['A','B']}
   files={fold:{n:ROOT.TFile.Open(str(paths[fold][n]),'READ') for n in [1,2]} for fold in ['A','B']}
   for ci,(lo,hi) in enumerate(centr):
    tag=f'{scope}_truthGuard{guard}_C{ci}_{lo:g}_{hi:g}'.replace('-','minus')
    jdata={fold:loadresponse(files[fold][1],ci) for fold in ['A','B']}
    if sum(d['response']['v'].sum() for d in jdata.values())==0:
     manifest['unsupported'].append({'context':tag,'reason':'No matched response entries in stored centrality interval'});continue
    desc=f'OO MC, R=0.4, activity [{lo:g},{hi:g})%; truth ≥{guard} GeV, reco ≥40 GeV | '+coverage
    folder=OUT/'jet_response'/tag;folder.mkdir(parents=True,exist_ok=True);rf=ROOT.TFile.Open(str(folder/'numerical.root'),'RECREATE')
    audits={fold:audit(d) for fold,d in jdata.items()}
    with PdfPages(folder/'jet_response_and_closure.pdf') as pdf:
     fig,axs=figure('Native jet response and migration',desc,1,2,(15,7))
     combined=jdata['A']['response']['v']+jdata['B']['response']['v'];conditional=divide(combined,combined.sum(axis=0)[None,:])
     matrix(axs[0,0],combined,'A+B raw matched weights',labels());matrix(axs[0,1],conditional,'P(reco bin | truth bin, matched)',labels(),False)
     finish(pdf,fig,'Native oneDimensionalJetPtUnfoldingResponse. Stored generator factor is unity. Matched distributions do not by themselves measure efficiency.')
     for fold,d in jdata.items():
      for k,item in d.items():export_hist(folder,rf,fold+'_'+k,item)
     for direction,train,val in [('AtoB','A','B'),('BtoA','B','A')]:
      res,eff,purity=closure_plot(pdf,jdata[train],jdata[val],desc+' | '+train+' training → '+val+' validation',True)
      closure_export(folder,rf,direction,res,eff,purity)
     for fixed in ['truth','reco']:
      fig,axs=figure('Native jet migration slices: fixed '+fixed,desc,2,5,(18,8))
      for i,ax in enumerate(axs.flat):
       arr=combined[:,i] if fixed=='truth' else combined[i,:]
       p=divide(arr,arr.sum());ax.bar(np.arange(10),p,color='#0072B2',width=.85);ax.set_xticks(np.arange(10));ax.set_xticklabels(labels(),rotation=65,ha='right',fontsize=6);ax.set_title(labels()[i]+' GeV',fontsize=10);ax.set_ylabel('Matched-bin fraction');ax.set_ylim(0,1)
      finish(pdf,fig,'Exact native boundaries; every guard bin retained. Empty selections are blank, not inferred from adjacent bins.')
    rf.Close();(folder/'audit.json').write_text(json.dumps(audits,indent=2)+'\n')
    manifest['products'].append({'family':'jet_response','context':tag,'pdf':str((folder/'jet_response_and_closure.pdf').relative_to(REPO)),'source_paths':[str(paths[f][1]) for f in ['A','B']],'coverage':coverage})
    print('JET_DONE',tag,flush=True)
    for power in [1,2]:
     for threshold in THRESHOLDS:
      subtag=tag+f'_n{power}_track{threshold:g}';folder=OUT/'unfolding'/subtag;folder.mkdir(parents=True,exist_ok=True)
      data={fold:loadresponse(files[fold][power],ci,threshold) for fold in ['A','B']};audits={fold:audit(d) for fold,d in data.items()}
      if sum(d['response']['v'].sum() for d in data.values())==0:
       manifest['unsupported'].append({'context':subtag,'reason':'Empty EEC response'});continue
      subtitle=desc+f' | n={power}; particle pT ≥{threshold:g} GeV';rf=ROOT.TFile.Open(str(folder/'numerical.root'),'RECREATE')
      with PdfPages(folder/'eec_response_and_closure.pdf') as pdf:
       fig,axs=figure('EEC-weighted joint response',subtitle,1,2,(15,7))
       total=data['A']['response']['v']+data['B']['response']['v'];cond=divide(total,total.sum(axis=0)[None,:])
       matrix(axs[0,0],total,'A+B raw EEC-weighted response',labels());matrix(axs[0,1],cond,'Matched conditional reconstructed bin',labels(),False)
       finish(pdf,fig,'Gen-particle EEC with reconstructed/truth jet pT. Flattened coordinates are not jet pT in GeV. Native ΔR and jet guards retained.')
       for fold,d in data.items():
        for k,item in d.items():export_hist(folder,rf,fold+'_'+k,item)
        table(folder/(fold+'_marginal_residuals.csv'),['bin','measured','matched_reco','reco_residual','truth','matched_truth','truth_residual'],[(i,d['measured']['v'][i],d['response']['v'].sum(axis=1)[i],d['measured']['v'][i]-d['response']['v'].sum(axis=1)[i],d['truth']['v'][i],d['response']['v'].sum(axis=0)[i],d['truth']['v'][i]-d['response']['v'].sum(axis=0)[i]) for i in range(len(d['truth']['v']))])
       for direction,train,val in [('AtoB','A','B'),('BtoA','B','A')]:
        res,eff,purity=closure_plot(pdf,data[train],data[val],subtitle+' | '+train+' training → '+val+' validation')
        closure_export(folder,rf,direction,res,eff,purity);angular_closure(pdf,res,data[val],subtitle+' | '+direction)
       fig,axs=figure('Stored second moments and matched coverage',subtitle,1,2,(15,7))
       cov=data['A']['covariance']['v']+data['B']['covariance']['v'];matrix(axs[0,0],cov,'Stored within-jet second moments',labels())
       for fold,c in zip(['A','B'],COLORS):
        d=data[fold];axs[0,1].plot(divide(d['response']['v'].sum(axis=0),d['truth']['v']),color=c,label=fold+' matched / truth');axs[0,1].plot(divide(d['response']['v'].sum(axis=1),d['measured']['v']),color=c,ls='--',label=fold+' matched / measured')
       axs[0,1].set_ylim(0,1.05);axs[0,1].set_xlabel('Flattened bin');axs[0,1].set_ylabel('Weighted marginal fraction');axs[0,1].legend(fontsize=8);axs[0,1].grid(alpha=.2)
       finish(pdf,fig,'Second moments are not certified full event covariance. Matched fractions are response-input diagnostics; no correction uncertainty is inferred.')
      rf.Close();(folder/'audit.json').write_text(json.dumps(audits,indent=2)+'\n')
      manifest['products'].append({'family':'unfolding','context':subtag,'pdf':str((folder/'eec_response_and_closure.pdf').relative_to(REPO)),'source_paths':[str(paths[f][power]) for f in ['A','B']],'coverage':coverage})
      print('EEC_DONE',subtag,flush=True)
   for ff in files.values():
    for f in ff.values():f.Close()


def qa_suite(args,manifest):
 sources=[('complete','OO_MC_integrated_jetResponse','qa_processed.root','Reconstructed jets; no matched response',817,99668000),('partial','OO_MC_split_jetResponse','qa_processed.root','Reconstructed jets; PARTIAL coverage',7,680000),('complete','OO_MC_split_GenGen_allCones_fast','n1_processed.root','Generator jets; all-cone production',817,99668000)]
 for status,category,name,description,nfiles,events in sources:
  p=BASE/status/category/'projections/raw'/name;f=ROOT.TFile.Open(str(p),'READ');folder=OUT/'jet_qa'/category;folder.mkdir(parents=True,exist_ok=True);rf=ROOT.TFile.Open(str(folder/'numerical.root'),'RECREATE');central=vector(f,'CentralityBinEdges');desc=f'OO MC, R=0.4 | {description} | {nfiles} forests; {events:,} source events'
  with PdfPages(folder/'jet_qa.pdf') as pdf:
   for ci,(lo,hi) in enumerate(zip(central[:-1],central[1:])):
    pt=hist(f,f'inclusiveJet/inclusiveJetPt_C{ci}')
    if pt['v'].sum()==0:
     manifest['unsupported'].append({'context':category+f'_C{ci}','reason':'Empty stored selected-jet population'});continue
    items={key:hist(f,f'inclusiveJet/inclusiveJet{key}_C{ci}') for key in ['Pt','Eta','Phi','EtaPhi']}
    fig,axs=figure('Selected-jet kinematics',desc+f' | activity [{lo:g},{hi:g})%',2,2,(13,9))
    for (key,title),ax in zip([('Pt','Jet pT [GeV]'),('Eta','Jet η'),('Phi','Jet φ')],axs.flat):
     q=items[key];step(ax,q['x'],q['v'],color='#0072B2');ax.set_xlabel(title);ax.set_ylabel('Weighted density (native projection)')
     if key=='Pt':ax.set_yscale('log');ax.set_xlim(0,500)
    q=items['EtaPhi'];im=axs[1,1].pcolormesh(q['x'],q['y'],q['v'].T,shading='flat',norm=norm(q['v']),rasterized=True);plt.colorbar(im,ax=axs[1,1]);axs[1,1].set_xlabel('Jet φ');axs[1,1].set_ylabel('Jet η')
    finish(pdf,fig,'No unit-area rescaling. Jet-pT plot follows stored fine axis (0–500 GeV); native coarse exposure includes the >500 GeV bin.')
    for k,q in items.items():export_hist(folder,rf,f'C{ci}_{k}',q)
   fig,axs=figure('Event selection and native jet exposure',desc,1,2,(14,6))
   for ax,key,xlabel in zip(axs[0],['nEvents','eventQA/jetExposure'],['Event selection','Jet pT interval [GeV]']):
    q=hist(f,key);h=q['hist'];x=np.arange(len(q['v']));lab=[h.GetXaxis().GetBinLabel(i+1) or f'{q["x"][i]:g}–{q["x"][i+1]:g}' for i in range(len(x))]
    keep=np.array([bool(h.GetXaxis().GetBinLabel(i+1)) for i in range(len(x))]) if key=='nEvents' else np.ones(len(x),bool);ax.bar(x[keep],q['v'][keep],color='#0072B2');ax.set_yscale('log');ax.set_xticks(x[keep]);ax.set_xticklabels(np.array(lab)[keep],rotation=55,ha='right',fontsize=8);ax.set_xlabel(xlabel);ax.set_ylabel('Unweighted event count' if key=='nEvents' else 'Sum of jet event weights');export_hist(folder,rf,key.replace('/','_'),q)
   finish(pdf,fig,'nEvents bin 1 is processed source exposure; GetEntries is a cutflow fill count. GenGen fast production omits intermediate legacy event-QA fills.')
   qa=f.Get('run3JetQA')
   if qa:
    fig,axs=figure('Reconstructed-jet selection and calibration',desc,1,2,(15,6))
    for ax,key in zip(axs[0],['selectionPtWeighted','calibrationPtWeighted']):
     h=f.Get('run3JetQA/'+key)
     for stage in range(1,h.GetNbinsY()+1):
      q=h.ProjectionX(f'{key}_{stage}',stage,stage,0,h.GetNbinsZ()+1,'e');q.SetDirectory(0)
      if q.Integral()==0:continue
      x=edges(q.GetXaxis());v=np.array([q.GetBinContent(i) for i in range(1,q.GetNbinsX()+1)]);step(ax,x,v,label=h.GetYaxis().GetBinLabel(stage),lw=1);savehist(rf,key+f'_stage{stage}',{'hist':q});table(folder/(key+f'_stage{stage}.csv'),['low','high','sumw'],zip(x[:-1],x[1:],v))
     ax.set_yscale('log');ax.set_xlim(0,600);ax.set_xlabel('Jet pT [GeV]');ax.set_ylabel('Sum of jet event weights');ax.legend(fontsize=7)
    finish(pdf,fig,'Selection curves share exposure and are not cumulative cuts. Calibration curves use the same final-selected jets; inactive levels are omitted.')
    for before,after,title in [('signalVetoEtaPhiActivityBefore','signalVetoEtaPhiActivityAfter','Detector occupancy before and after jet veto')]:
     fig,axs=figure(title,desc,1,2,(15,6))
     for ax,key in zip(axs[0],[before,after]):
      h=f.Get('run3JetQA/'+key);q=h.Project3D('yx');q.SetDirectory(0);v=np.frombuffer(q.GetArray(),dtype=np.float64,count=q.GetNcells()).copy().reshape(q.GetNbinsY()+2,q.GetNbinsX()+2)[1:-1,1:-1];im=ax.pcolormesh(edges(q.GetXaxis()),edges(q.GetYaxis()),v,shading='flat',norm=norm(v),rasterized=True);ax.set_xlabel(q.GetXaxis().GetTitle());ax.set_ylabel(q.GetYaxis().GetTitle());ax.set_title(key.replace('signalVetoEtaPhiActivity',''));plt.colorbar(im,ax=ax);savehist(rf,key,{'hist':q})
     finish(pdf,fig,'Unweighted eligible jets in detector coordinates, summed over stored activity. This is veto occupancy, not a jet-energy response.')
   for group in ['eventQA','run3JetQA']:
    d=f.Get(group)
    if d:
     for key in d.GetListOfKeys():
      o=d.Get(key.GetName())
      if o.InheritsFrom('TNamed') and not o.InheritsFrom('TH1') and not o.InheritsFrom('THnBase'):
       rf.cd();o.Write(group+'_'+key.GetName())
  rf.Close();f.Close();manifest['products'].append({'family':'jet_qa','context':category,'pdf':str((folder/'jet_qa.pdf').relative_to(REPO)),'source_paths':[str(p)],'coverage':{'forests':nfiles,'source_events':events,'scope':status}});print('QA_DONE',category,flush=True)


def redraw_existing():
 """Replace the four EEC closure pages without touching verified raw numerics."""
 previous=json.loads((OUT/'unfolding/display_review.json').read_text())['reports'] if (OUT/'unfolding/display_review.json').exists() else []
 reports=[];known={r['context']:r for r in previous}
 for folder in sorted((OUT/'unfolding').iterdir()):
  if not folder.is_dir() or not (folder/'audit.json').exists():continue
  path=folder/'eec_response_and_closure.pdf'
  if folder.name in known and sha(path)==known[folder.name]['pdf_sha256'] and sha(folder/'numerical.root')==known[folder.name]['unchanged_numerical_root_sha256']:
   reports.append(known[folder.name]);continue
  f=ROOT.TFile.Open(str(folder/'numerical.root'),'READ')
  data={fold:{k:hist(f,fold+'_'+k) for k in ['measured','truth','response']} for fold in ['A','B']}
  bits=folder.name.split('_');scope=bits[0];guard=int(bits[1].replace('truthGuard',''));lo=bits[3].replace('minus','-');hi=bits[4];power=bits[5][1:];threshold=bits[6].replace('track','')
  coverage='FULL: 817 forests; 99,668,000 source events' if scope=='integrated' else 'PARTIAL: 2 forests; 73,000 source events'
  subtitle=f'OO MC, R=0.4, activity [{lo},{hi})%; truth ≥{guard} GeV, reco ≥40 GeV | {coverage} | n={power}; particle pT ≥{threshold} GeV'
  oldhash=sha(path);numeric_hash=sha(folder/'numerical.root')
  with tempfile.TemporaryDirectory(prefix='oomc-closure-redraw-',dir='/tmp/jvelazqu') as tmp:
   tmp=Path(tmp)
   subprocess.run(['pdfseparate','-f','1','-l','1',str(path),str(tmp/'first%d.pdf')],check=True)
   subprocess.run(['pdfseparate','-f','6','-l','6',str(path),str(tmp/'last%d.pdf')],check=True)
   with PdfPages(tmp/'closures.pdf') as pdf:
    for train,val in [('A','B'),('B','A')]:
     result,_,_=closure_plot(pdf,data[train],data[val],subtitle+' | '+train+' training → '+val+' validation')
     angular_closure(pdf,result,data[val],subtitle+' | '+train+'to'+val)
   subprocess.run(['pdfunite',str(tmp/'first1.pdf'),str(tmp/'closures.pdf'),str(tmp/'last6.pdf'),str(tmp/'result.pdf')],check=True)
   shutil.copyfile(tmp/'result.pdf',path)
  f.Close();assert sha(folder/'numerical.root')==numeric_hash
  reports.append({'context':folder.name,'pdf':str(path.relative_to(REPO)),'previous_pdf_sha256':oldhash,'pdf_sha256':sha(path),'unchanged_numerical_root_sha256':numeric_hash})
  print('REDRAW_DONE',folder.name,flush=True)
 audit={'status':'PASS','created_utc':datetime.now(timezone.utc).isoformat(),'driver_sha256':sha(__file__),'scope':'All finite ratios are displayed; unsupported bins explicitly annotated; raw response/covariance pages and numerical ROOT files unchanged.','reports':reports}
 (OUT/'unfolding/display_review.json').write_text(json.dumps(audit,indent=2)+'\n')
 (OUT/'unfolding/display_review_source.py').write_text(Path(__file__).read_text())
 print('DISPLAY_REVIEW_COMPLETE',len(reports),flush=True)


def main():
 parser=argparse.ArgumentParser();parser.add_argument('--family',choices=['all','qa','response'],default='all');parser.add_argument('--redraw-existing',action='store_true');args=parser.parse_args()
 if args.redraw_existing:redraw_existing();return
 manifest={'created_utc':datetime.now(timezone.utc).isoformat(),'driver':str(Path(__file__).relative_to(REPO)),'driver_sha256':sha(__file__),'root_version':ROOT.gROOT.GetVersion(),'inputs_index_sha256':sha(BASE/'index.csv'),'coverage_sha256':sha(BASE/'coverage.csv'),'analysis_note':'/eos/home-j/jvelazqu/HIN/Plan/AN2023_081_v13.pdf, sections 5,7.5.2/3/6,8.2','products':[],'unsupported':[],'iterations':ITERATIONS,'native_jet_edges':EDGES.tolist(),'requested_thresholds':[.5,1,1.5,2,2.5,3],'effective_response_thresholds':THRESHOLDS,'limitations':['Thresholds below2 GeV have no independent response support: MinTrackPtCut=2 and MinPairTrackPt=2. They are not relabeled as physical low-threshold results.','Historical integrated_jetResponse has MatchJets=0 and is used for QA only. Dedicated matchedJet campaign has no canonical completed artifacts at inspection.','Full inclusive A/B folds are disjoint physical-event partitions of the same817sourcefiles. Their resampling covariance and repeated embedded backgrounds remain unqualified.','Iterative closure is response-defined truth closure, not complete detector/tracking/background closure. No optimal iteration, uncertainties, chi2 or final normalization prescription is selected.','Bayes correction uses all stored bins, raw training matched/total marginal ratios and native truth acceptance. Tiny negative total-minus-matched residuals from float storage are audited and retained algebraically without clipping.','Stored covariance is an uncentered within-jet second moment and is not used as certified full uncertainty covariance.','Stored Run3 generator factor remains unity; sample normalization is not certified.']}
 for family in ['jet_qa','jet_response','unfolding']:
  (OUT/family).mkdir(parents=True,exist_ok=True)
  if args.family=='all' or (args.family=='qa' and family=='jet_qa') or (args.family=='response' and family!='jet_qa'):(OUT/family/'plotting_source.py').write_text(Path(__file__).read_text())
 if args.family in ['all','qa']:qa_suite(args,manifest)
 if args.family in ['all','response']:response_suite(args,manifest)
 for family in ['jet_qa','jet_response','unfolding']:
  subset={**manifest,'products':[p for p in manifest['products'] if p['family']==family]}
  if subset['products']:
   target=OUT/family;(target/'provenance.json').write_text(json.dumps(subset,indent=2)+'\n');table(target/'coverage.csv',['context','pdf','coverage','inputs'],[(p['context'],p['pdf'],json.dumps(p['coverage']),';'.join(p['source_paths'])) for p in subset['products']]);
   (target/'README.txt').write_text('OO MC PDF-only '+family+' diagnostics\n\n'+ '\n'.join(manifest['limitations'])+'\n\nEach context has a multipage PDF, numerical.root, CSV and residual audits. Matrix CSV contains nonzero raw cells; absent regular cells are zero, dimensions/edges remain in numerical.root. Ratios undefined at zero support are NaN in CSV and zero plus a defined mask in derived ROOT objects. Original raw histograms retain their stored errors and flows. See provenance.json for sources and coverage.\n')
 print('COMPLETE',len(manifest['products']),'PDF reports',flush=True)

if __name__=='__main__':main()
