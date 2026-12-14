#!/usr/bin/env python3
"""Measured-data inputs to AN2023_081 §7.5.9; PDF QA, not final factors.

Run in the checkout after sourcing LCG_105. Native ROOT/JSON products are kept
in projected/, PDF figures in figures/. No unfolding shift is assumed.
"""
import argparse
from array import array
import hashlib
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2
import ROOT
ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
JET_BINS=[(40.,80.),(80.,120.),(120.,160.),(160.,200.)]
COLORS=['#222222','#c43b33','#2675b9','#268451']
METHODS={
 'mixed':('SignalMixedConePair','SignalSecondMixedConePair','MixedConePair','MixedMixedConePair'),
 'perpendicular':('SignalPerpendicularConePair','SignalSecondPerpendicularConePair','PerpendicularConePair','PerpendicularPerpendicularConePair')}


def finite(v):
 if isinstance(v,dict): return {k:finite(x) for k,x in v.items()}
 if isinstance(v,(list,tuple)): return [finite(x) for x in v]
 if isinstance(v,np.ndarray): return finite(v.tolist())
 if isinstance(v,(float,np.floating)): return float(v) if np.isfinite(v) else None
 if isinstance(v,np.integer): return int(v)
 return v


def vector(f,key):
 v=f.Get('JCard/'+key)
 if not v: raise RuntimeError('Missing JCard/'+key)
 return [float(v.GetMatrixArray()[i]) for i in range(v.GetNrows())]


def histogram(f,p,c,t,j,name):
 path=f'energyEnergyCorrelator/{p}/energyEnergyCorrelator{p}_C{c}T{t}J{j}'
 h=f.Get(path)
 if not h: raise RuntimeError('Missing '+path)
 h=h.Clone(name); h.SetDirectory(0)
 return h


def arrays(h):
 return tuple(np.array([g(i) for i in range(1,h.GetNbinsX()+1)],float)
              for g in (h.GetBinCenter,h.GetBinContent,h.GetBinError,h.GetBinWidth))


def integral(h):
 _,y,e,w=arrays(h); top=h.FindBin(.39)
 return float(np.sum(y[:top]*w[:top])),float(np.sqrt(np.sum((e[:top]*w[:top])**2)))


def polynomial(x,y,e,degree,covariance=None):
 x,y,e=map(np.asarray,(x,y,e)); good=np.isfinite(x)&np.isfinite(y)&np.isfinite(e)&(e>0)
 x,y,e=x[good],y[good],e[good]
 if covariance is not None: covariance=np.asarray(covariance)[np.ix_(good,good)]
 if len(x)<=degree+1 or np.ptp(x)<=0:
  return dict(valid=False,degree=degree,reason='Insufficient points with nonzero residual degrees of freedom')
 center,scale=float(np.mean(x)),float(np.ptp(x)/2)
 a=np.polynomial.polynomial.polyvander((x-center)/scale,degree)
 if covariance is None:
  aw=a/e[:,None]; yw=y/e; effective_rank=len(x)
 else:
  eigenvalues,eigenvectors=np.linalg.eigh((covariance+covariance.T)/2)
  positive=eigenvalues>max(float(max(eigenvalues))*1e-12,0)
  effective_rank=int(sum(positive))
  if effective_rank<=degree+1: return dict(valid=False,degree=degree,reason='Insufficient covariance rank')
  whiten=(eigenvectors[:,positive]/np.sqrt(eigenvalues[positive])).T
  aw=whiten@a; yw=whiten@y
 p,_,rank,_=np.linalg.lstsq(aw,yw,rcond=None)
 if rank!=degree+1: return dict(valid=False,degree=degree,reason='Rank deficient')
 cov=np.linalg.inv(aw.T@aw); residual=yw-aw@p; chisq=float(residual@residual); ndof=effective_rank-degree-1
 prob=float(chi2.sf(chisq,ndof))
 return dict(valid=True,degree=degree,parameters=p.tolist(),center=center,scale=scale,
             basis='Ascending powers of u=(x-center)/scale',covariance=cov.tolist(),
             covariance_assumption='Absolute input variances; no residual rescaling',
             chi2=chisq,ndof=ndof,pvalue_diagonal_only=prob,npoints=len(x),
             support=[float(min(x)),float(max(x))],condition_number=float(np.linalg.cond(aw)),
             diagnostic_quality_pass=prob>=.01,complete_covariance_available=False,fit_covariance_input='Provided within-histogram covariance' if covariance is not None else 'Diagonal errors')


def basis(f,x):
 return np.polynomial.polynomial.polyvander((np.asarray(x)-f['center'])/f['scale'],f['degree'])


def evaluate(f,x): return basis(f,x)@np.asarray(f['parameters'])


def save_fit(out,name,f):
 out.cd(); ROOT.TObjString(json.dumps(finite(f),sort_keys=True)).Write(name+'_fit_metadata')
 if not f.get('valid'): return
 m=ROOT.TMatrixDSym(len(f['parameters']))
 for i,row in enumerate(f['covariance']):
  for j,v in enumerate(row): m[i][j]=v
 m.Write(name+'_parameter_covariance')
 u=f"((x-({f['center']:.17g}))/({f['scale']:.17g}))"
 fun=ROOT.TF1(name+'_fit','+'.join(f'[{i}]*pow({u},{i})' for i in range(len(f['parameters']))),*f['support'])
 for i,p in enumerate(f['parameters']): fun.SetParameter(i,p)
 fun.Write()


def graph(out,name,x,y,ex=None,ey=None):
 x,y=np.asarray(x),np.asarray(y); ex=np.zeros(len(x)) if ex is None else np.asarray(ex); ey=np.zeros(len(x)) if ey is None else np.asarray(ey)
 good=np.isfinite(x)&np.isfinite(y)&np.isfinite(ex)&np.isfinite(ey)
 out.cd(); g=ROOT.TGraphErrors(int(sum(good)),*[array('d',a[good].tolist()) for a in (x,y,ex,ey)])
 g.SetName(name); g.Write()


def peak_fit(h,covariance=None):
 x,y,e,w=arrays(h); total=float(np.sum(y*w))
 if total<=0: return dict(valid=False,reason='Nonpositive total')
 normalized_covariance=None
 if covariance is not None:
  jacobian=np.eye(len(y))/total-np.outer(y,w)/total**2
  normalized_covariance=jacobian@np.asarray(covariance)@jacobian.T
 y,e=y/total,e/total
 # PbPb fixed windows are for 100--240 GeV; use a documented diagnostic window
 # around the observed Run3 peak instead of importing those numerical choices.
 candidate=np.flatnonzero((x>=.008)&(x<=.15)&(e>0))
 allowed=np.flatnonzero((x>=.004)&(x<=.20)&(e>0))
 if len(candidate)<7 or len(allowed)<7: return dict(valid=False,reason='Fewer than seven peak-region bins')
 index=int(candidate[np.argmax(y[candidate])]); position=int(np.where(allowed==index)[0][0])
 start=max(0,min(position-3,len(allowed)-7)); bins=allowed[start:start+7]
 fit=polynomial(x[bins],y[bins],e[bins],3,normalized_covariance[np.ix_(bins,bins)] if normalized_covariance is not None else None)
 fit.update(window_policy='Seven neighboring actual bins around maximum in 0.008..0.15; allowed centers 0.004..0.20',fit_bins_1based=(bins+1).tolist(),maximum_sampled_bin_center=float(x[index]),normalization='Full regular-bin width integral',n2_use='Diagnostic only; legacy uses n1 peak shifts')
 if not fit.get('valid'): return fit
 p=np.asarray(fit['parameters']); roots=np.polynomial.polynomial.polyroots(np.polynomial.polynomial.polyder(p)); candidates=[]
 lo,hi=fit['support']
 for root in roots:
  if abs(root.imag)<1e-9:
   u=float(root.real); location=fit['center']+fit['scale']*u
   second=float(np.polynomial.polynomial.polyval(u,np.polynomial.polynomial.polyder(p,2)))
   val=float(np.polynomial.polynomial.polyval(u,p))
   if lo<location<hi and second<0 and val>max(float(evaluate(fit,lo)[0]),float(evaluate(fit,hi)[0])):
    candidates.append((val,u,location,second))
 if not candidates:
  fit.update(peak_valid=False,peak_reason='No interior stationary global maximum with negative curvature'); return fit
 _,u,location,second=max(candidates)
 gradient=np.array([0.]+[-i*u**(i-1)/second for i in range(1,len(p))])
 variance=float(gradient@np.asarray(fit['covariance'])@gradient)
 fit.update(peak_valid=True,peak=location,peak_error_available_covariance=fit['scale']*np.sqrt(max(variance,0)),peak_second_derivative_scaled_basis=second,usable_for_shift_now=False)
 return fit


def footer(fig,text):
 fig.text(.5,.01,text,ha='center',va='bottom',fontsize=7)
 fig.tight_layout(rect=(0,.045,1,.95))


def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--projected',default='projected/DATA_decomposition_20261130')
 parser.add_argument('--figures',default='figures/OO_pp_DATA_decomposition_20261130')
 parser.add_argument('--unfolding-control-dir',help='Run iteration-dependent derivation instead of rebuilding measured inputs')
 args=parser.parse_args(); datadir,figdir=Path(args.projected),Path(args.figures)
 if args.unfolding_control_dir:
  from deriveRun3UnfoldedBackgroundFactors import derive_iterations
  return derive_iterations(Path(args.unfolding_control_dir),datadir,figdir)
 datadir.mkdir(parents=True,exist_ok=True); figdir.mkdir(parents=True,exist_ok=True)
 out=ROOT.TFile(str(datadir/'background_derivation_inputs.root'),'RECREATE')
 report=dict(status='MEASURED_DATA_DERIVATION_INPUTS_ONLY',evaluated_factors=False,
  source_note='/eos/user/j/jvelazqu/HIN/Plan/AN2023_081_v13.pdf section 7.5.9',
  legacy_sources=['plotting/signalToBackgroundRatio.C:142-161','plotting/findMeanPtForUnfoldedEnergyEnergyCorrelators.C:246-409','plotting/EECSignalToBackgroundUnfoldingScale.cxx:408-418'],
  run3_estimator_source='plotting/EECHistogramManager.cxx:955-981',
  background_formula='B=0.5*(J-C1+J-C2)+C1-C1-C1-C2; Run3 legacyC1 convention',
  legacy_run2_difference='Run2 uses 0.5*(C1-C1+C2-C2) instead of C1-C1; not substituted here',
  integration='Regular bins 1 through FindBin(0.39), inclusive upper bin, width weighted; no independent normalization',
  track_pt_min=2.,jet_bins=JET_BINS,background_shape_reference_jet_bin=[80.,120.],
  covariance_status='Inclusive peak fits use stored same-jet measured covariance in count units, converted to density then normalized by its full Jacobian. Background ratios use Sumw2 only; shared raw/U and background pair covariance absent.',
  missing_for_final_evaluation=['Validated unfolding configuration and unfolded inclusive distributions','Nominal-weight raw/unfolded peak matching and relative pT shift','MC full-analysis closure and background-shape validation','Complete pairing/shared-sample covariance'],pdfs=[],channels=[])
 def savepdf(fig,name,note):
  footer(fig,note); fig.savefig(figdir/name); plt.close(fig); report['pdfs'].append(name)
 for system in ('OO','pp'):
  for weight in (1,2):
   source=datadir/f'{system}_n{weight}_projected.root'; f=ROOT.TFile.Open(str(source))
   if not f or f.IsZombie(): raise RuntimeError('Cannot open '+str(source))
   jets,tracks,cents=(vector(f,key) for key in ('JetPtBinEdgesEEC','TrackPtBinEdgesEEC','CentralityBinEdges'))
   source_jet_bins=list(zip(jets[:-1],jets[1:]))
   if any(b not in source_jet_bins for b in JET_BINS): raise RuntimeError('Missing common jet bins '+str(jets))
   source_jet_indices=[source_jet_bins.index(b) for b in JET_BINS]
   ti=next(i for i,t in enumerate(tracks[:-1]) if abs(t-2)<1e-6)
   for c in range(3 if system=='OO' else 1):
    tag=f'{system}_C{c}_n{weight}'
    title=f'{system}, '+(f'{cents[c]:g}–{cents[c+1]:g}%, ' if system=='OO' else 'inclusive, ')+f'n={weight}, track $p_T>2$ GeV'
    record=dict(system=system,weight=weight,centrality=cents[c:c+2] if system=='OO' else None,input_file=str(source.resolve()),track_index=ti,methods={},peaks=[])
    jet=f.Get(f'inclusiveJet/inclusiveJetPt_C{c}')
    if not jet: raise RuntimeError('Missing inclusiveJetPt')
    means,mean_errors,inclusive=[],[],[]
    peakfig,paxes=plt.subplots(2,2,figsize=(10,7.5)); peakfig.suptitle('Raw inclusive peak fits — '+title,fontsize=12)
    for j,(lo,hi) in enumerate(JET_BINS):
     jx,jy,je,jw=arrays(jet); used=(jx>=lo)&(jx<hi); counts=jy[used]*jw[used]; error=je[used]*jw[used]
     mu=float(np.sum(jx[used]*counts)/np.sum(counts)); mue=float(np.sqrt(np.sum(((jx[used]-mu)*error)**2))/np.sum(counts))
     means.append(mu); mean_errors.append(mue)
     h=histogram(f,'SignalConePair',c,ti,source_jet_indices[j],tag+f'_inclusive_J{j}'); inclusive.append(h)
     cov_source=f.Get(f'jetPtUnfoldingCovariance/jetPtUnfoldingCovariance_C{c}T{ti}')
     if not cov_source: raise RuntimeError('Missing nominal measured covariance')
     ndr=h.GetNbinsX(); offset=source_jet_indices[j]*ndr; widths=arrays(h)[3]
     cov_density=np.array([[cov_source.GetBinContent(offset+a+1,offset+b+1)/(widths[a]*widths[b]) for b in range(ndr)] for a in range(ndr)])
     sensitivity=peak_fit(h)
     fit=peak_fit(h,cov_density); fit.update(jet_bin=[lo,hi],mean_jet_pt=mu,mean_jet_pt_error_diagonal_only=mue,diagonal_only_sensitivity=sensitivity,covariance_source=f'jetPtUnfoldingCovariance/jetPtUnfoldingCovariance_C{c}T{ti}',covariance_native_jet_index=source_jet_indices[j],covariance_conversion='Counts /(DeltaRwidth_i*DeltaRwidth_j); full normalization Jacobian')
     record['peaks'].append(fit)
     out.cd(); h.Write(); save_fit(out,tag+f'_raw_peak_J{j}',fit)
     x,y,e,w=arrays(h); norm=float(sum(y*w)); mask=(x>=.004)&(x<=.20); ax=paxes.flat[j]
     jacobian=np.eye(len(y))/norm-np.outer(y,w)/norm**2;shape_errors=np.sqrt(np.maximum(np.diag(jacobian@cov_density@jacobian.T),0))
     ax.errorbar(x[mask],y[mask]/norm,yerr=shape_errors[mask],fmt='.',ms=4,color='black')
     if fit.get('valid'):
      xx=np.linspace(*fit['support'],150); ax.plot(xx,evaluate(fit,xx),color='#b23832'); ax.axvspan(*fit['support'],alpha=.07,color='#b23832')
      if fit.get('peak_valid'): ax.axvline(fit['peak'],color='#2675b9',ls='--')
      desc=f"$\\chi^2$/ndf={fit['chi2']:.1f}/{fit['ndof']}, "+(f"peak={fit['peak']:.4f}" if fit.get('peak_valid') else 'no interior maximum')
      ax.text(.03,.05,desc,transform=ax.transAxes,fontsize=8)
     ax.set_title(f'{lo:g}–{hi:g} GeV; mean={mu:.2f} GeV',fontsize=10); ax.set_xlabel(r'$\Delta R$'); ax.set_ylabel('Unit-area inclusive EEC'); ax.grid(alpha=.2)
    savepdf(peakfig,f'background_raw_peak_fits_{tag}.pdf','Adaptive cubic windows; stored measured covariance and normalization Jacobian. n=2 peaks diagnostic. No unfolding shift.')
    sbfig,saxes=plt.subplots(1,2,figsize=(11,4.8)); sbfig.suptitle('Background normalization input — '+title,fontsize=12)
    shapefig,shaxes=plt.subplots(2,2,figsize=(11,7.7),gridspec_kw={'height_ratios':[2,1]},sharex='col'); shapefig.suptitle('Background shape vs jet momentum — '+title,fontsize=12)
    kfig,kaxes=plt.subplots(1,2,figsize=(11,4.8)); kfig.suptitle('Conditional background transfer — '+title,fontsize=12)
    for mi,(method,pairings) in enumerate(METHODS.items()):
     bg,ratios,ratio_errors,integrals,checks=[],[],[],[],[]
     for j in range(4):
      parts=[histogram(f,p,c,ti,source_jet_indices[j],tag+f'_{method}_{i}_J{j}') for i,p in enumerate(pairings)]
      b=parts[0].Clone(tag+f'_{method}_background_J{j}'); b.Scale(.5); b.Add(parts[1],.5); b.Add(parts[2]); b.Add(parts[3],-1.)
      a,ae=integral(inclusive[j]); z,ze=integral(b)
      ratios.append(a/z if z>0 else np.nan); ratio_errors.append(float(np.hypot(ae/z,a*ze/z**2)) if z>0 else np.nan)
      integrals.append(dict(inclusive=a,inclusive_error=ae,background=z,background_error_diagonal_only=ze))
      out.cd(); b.Write(); bg.append(b)
     degree=1 if system=='OO' and c==2 else 2; fit=polynomial(means,ratios,ratio_errors,degree)
     fit['selection_reason']='AN peripheral50–90% pol1; other channels pol2. pp diagnostic; legacy unity not assumed.'
     graph(out,tag+f'_{method}_inclusive_over_background',means,ratios,mean_errors,ratio_errors)
     ax=saxes[mi]; ax.errorbar(means,ratios,xerr=mean_errors,yerr=ratio_errors,fmt='o',ms=4,color='#222222')
     if fit.get('valid'):
      xx=np.linspace(*fit['support'],200); yy=evaluate(fit,xx); v=basis(fit,xx); band=np.sqrt(np.maximum(np.einsum('ij,jk,ik->i',v,np.asarray(fit['covariance']),v),0))
      ax.plot(xx,yy,color='#c43b33',label=f'pol{degree}'); ax.fill_between(xx,yy-band,yy+band,color='#c43b33',alpha=.15)
      ax.text(.03,.94,f"$\\chi^2$/ndf={fit['chi2']:.1f}/{fit['ndof']}\np(diag)={fit['pvalue_diagonal_only']:.3g}",transform=ax.transAxes,va='top',fontsize=8); ax.legend(loc='lower right',fontsize=8)
     ax.set_title(method+' cone'); ax.set_xlabel('Mean reconstructed jet $p_T$ [GeV]'); ax.set_ylabel(r'$F=\int I_{raw}\,d\Delta R\,/\,\int B_{raw}\,d\Delta R$'); ax.grid(alpha=.2)
     shapes=[]
     for b in bg:
      x,y,e,widths=arrays(b); norm,_=integral(b); shapes.append(y/norm if norm>0 else np.full(len(y),np.nan))
     ref=shapes[1]; active=(x>=.008)&(x<=.4)
     for j,shape in enumerate(shapes):
      valid=active&np.isfinite(shape)&np.isfinite(ref)&(ref>0); ratio=np.full(len(x),np.nan); ratio[valid]=shape[valid]/ref[valid]
      widths=arrays(bg[j])[3][valid]; residual=ratio[valid]-1
      checks.append(dict(jet_bin=JET_BINS[j],reference_jet_bin=JET_BINS[1],angular_window=[.008,.4],valid_bins=int(sum(valid)),negative_shape_bins=int(sum(active&(shape<0))),max_absolute_ratio_residual=float(max(abs(residual))) if len(residual) else None,width_weighted_rms_ratio_residual=float(np.sqrt(sum(widths*residual**2)/sum(widths))) if len(residual) else None,inference='Central-value diagnostic only; no significance without pairing covariance'))
      label=f'{JET_BINS[j][0]:g}–{JET_BINS[j][1]:g} GeV'; shaxes[0,mi].plot(x[active],shape[active],'.-',lw=1,ms=3,color=COLORS[j],label=label); shaxes[1,mi].plot(x[valid],ratio[valid],'.-',lw=1,ms=3,color=COLORS[j])
      graph(out,tag+f'_{method}_shape_J{j}',x[active],shape[active]); graph(out,tag+f'_{method}_shape_ratio_J{j}',x[valid],ratio[valid])
     shaxes[0,mi].set_title(method+' cone'); shaxes[0,mi].set_ylabel('Unit-area background EEC'); shaxes[0,mi].legend(fontsize=8)
     shaxes[1,mi].set_ylabel('Shape / 80–120 GeV'); shaxes[1,mi].set_xlabel(r'$\Delta R$'); shaxes[1,mi].axhline(1,color='gray',ls='--',lw=1)
     for ax in shaxes[:,mi]: ax.set_xscale('log'); ax.grid(alpha=.2)
     transfer=[]; ax=kaxes[mi]
     if fit.get('valid'):
      lower,upper=fit['support']; positive=bool(np.all(evaluate(fit,np.linspace(lower,upper,201))>0)); fit['positive_over_support']=positive
      for j,mu in enumerate(means):
       d=np.linspace(max(-.10,lower/mu-1),min(.10,upper/mu-1),101); shifted=mu*(1+d)
       numerator=float(evaluate(fit,mu)[0]); denominator=evaluate(fit,shifted); allowed=(denominator>0)&(numerator>0)&(shifted>=lower-1e-8)&(shifted<=upper+1e-8)
       if not positive or sum(allowed)<2:
        transfer.append(dict(jet_bin=JET_BINS[j],valid=False,reason='Nonpositive fitted trend or no supported shift')); continue
       d,shifted,denominator=d[allowed],shifted[allowed],denominator[allowed]; values=numerator/denominator
       gradient=basis(fit,mu)/denominator[:,None]-numerator*basis(fit,shifted)/denominator[:,None]**2
       error=np.sqrt(np.maximum(np.einsum('ij,jk,ik->i',gradient,np.asarray(fit['covariance']),gradient),0))
       label=f'{JET_BINS[j][0]:g}–{JET_BINS[j][1]:g} GeV'; ax.plot(d*100,values,color=COLORS[j],label=label); ax.fill_between(d*100,values-error,values+error,color=COLORS[j],alpha=.1)
       transfer.append(dict(jet_bin=JET_BINS[j],valid=True,relative_pt_shift=d.tolist(),conditional_factor=values.tolist(),error_from_fit_covariance_diagonal_only=error.tolist(),applied=False,final_factor_usable=False,fit_quality_pass=fit['diagnostic_quality_pass']))
       graph(out,tag+f'_{method}_conditional_K_J{j}',d,values,ey=error)
     save_fit(out,tag+f'_{method}_inclusive_over_background',fit)
     ax.set_title(method+' cone'); ax.set_xlabel(r'Assumed relative mean-$p_T$ shift $\delta$ [%]'); ax.set_ylabel(r'$K(\delta)=F(\mu)/F(\mu(1+\delta))$'); ax.axhline(1,color='gray',ls='--',lw=1); ax.axvline(0,color='gray',ls=':',lw=1); ax.grid(alpha=.2)
     if ax.get_legend_handles_labels()[0]: ax.legend(fontsize=8)
     record['methods'][method]=dict(mean_jet_pt=means,mean_jet_pt_error=mean_errors,inclusive_over_background=ratios,ratio_error_diagonal_only=ratio_errors,integrals=integrals,trend_fit=fit,background_shape_checks=checks,conditional_transfer=transfer)
    savepdf(sbfig,f'background_inclusive_over_background_{tag}.pdf','Unnormalized width integrals through FindBin(0.39). Diagonal Sumw2 only; shared-pair covariance unavailable.')
    savepdf(shapefig,f'background_shape_stability_{tag}.pdf','Central-value ratios; covariance unavailable. This tests the scaling-only assumption and does not establish closure.')
    savepdf(kfig,f'background_conditional_transfer_{tag}.pdf','Conditional only: no shift chosen or factor applied. Measured fit support only; bands use incomplete covariance.')
    peaks=[p for p in record['peaks'] if p.get('peak_valid')]
    if len(peaks)>=4:
     fit=polynomial([p['mean_jet_pt'] for p in peaks],[p['peak'] for p in peaks],[p['peak_error_available_covariance'] for p in peaks],2)
     record['raw_peak_vs_mean_fit']=fit; save_fit(out,tag+'_raw_peak_vs_mean',fit)
     fig,ax=plt.subplots(figsize=(6.8,4.8)); ax.errorbar([p['mean_jet_pt'] for p in peaks],[p['peak'] for p in peaks],yerr=[p['peak_error_available_covariance'] for p in peaks],fmt='o',color='black')
     if fit.get('valid'):
      xx=np.linspace(*fit['support'],200); ax.plot(xx,evaluate(fit,xx),color='#c43b33'); ax.text(.98,.95,f"pol2: $\\chi^2$/ndf={fit['chi2']:.1f}/{fit['ndof']}",transform=ax.transAxes,ha='right',va='top',fontsize=9)
     ax.set_title('Raw peak calibration — '+title,fontsize=10); ax.set_xlabel('Mean reconstructed jet $p_T$ [GeV]'); ax.set_ylabel(r'Fitted inclusive EEC peak $\Delta R$'); ax.grid(alpha=.2)
     savepdf(fig,f'background_raw_peak_vs_mean_{tag}.pdf','Raw calibration: full within-jet covariance; interjet peak covariance omitted. No unfolded shift. n=2 diagnostic only.')
    report['channels'].append(record)
   f.Close()
 report['script_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
 out.cd(); ROOT.TObjString(json.dumps(finite(report),sort_keys=True)).Write('derivation_provenance'); out.Close()
 with open(datadir/'background_derivation_inputs.json','w') as handle: json.dump(finite(report),handle,indent=2,allow_nan=False); handle.write('\n')
 print(json.dumps(dict(channels=len(report['channels']),pdfs=len(report['pdfs']),evaluated_factors=False,root=str(datadir/'background_derivation_inputs.root'),json=str(datadir/'background_derivation_inputs.json'))))

if __name__=='__main__': main()
