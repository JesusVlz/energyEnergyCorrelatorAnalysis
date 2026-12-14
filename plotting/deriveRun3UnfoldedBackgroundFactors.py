#!/usr/bin/env python3
"""Iteration-dependent AN7.5.9 derivation with three nominal-weight track cuts.

Entry: deriveRun3BackgroundInputs.py --unfolding-control-dir PATH.
No iteration is selected; numeric factors are diagnostic and not published as
EVALUATED_DATA. Missing/ambiguous/out-of-support fits give undefined factors.
"""
import json
from pathlib import Path
import re
import numpy as np
import matplotlib.pyplot as plt
import ROOT
from deriveRun3BackgroundInputs import (JET_BINS,COLORS,arrays,polynomial,peak_fit,
                                        basis,evaluate,save_fit,graph,finite,footer,
                                        vector,histogram)
THRESHOLDS=(2.,2.5,3.)


def derivative(f,x):
 u=(x-f['center'])/f['scale']
 return float(np.polynomial.polynomial.polyval(u,np.polynomial.polynomial.polyder(f['parameters']))/f['scale'])


def invert_peak(raw,target,mu):
 p=np.asarray(raw['parameters']).copy();p[0]-=target
 roots=np.polynomial.polynomial.polyroots(p);supported=[]
 for r in roots:
  if abs(r.imag)<1e-8:
   x=raw['center']+raw['scale']*float(r.real)
   if raw['support'][0]-1e-8<=x<=raw['support'][1]+1e-8:supported.append(float(x))
 if len(supported)!=1:
  return dict(valid=False,reason='No unique inverse within measured mean-pT support',candidate_effective_mean_pt=supported,target_peak=target,mean_jet_pt=mu)
 effective=supported[0];slope=derivative(raw,effective)
 if abs(slope)<1e-12:return dict(valid=False,reason='Flat raw calibration at inverse')
 return dict(valid=True,mean_jet_pt=mu,effective_mean_pt=effective,relative_pt_shift=(effective-mu)/mu,
             absolute_pt_shift=effective-mu,target_peak=target,raw_calibration_slope=slope)


def infer_shift(raw,unfolded,means):
 result=dict(matches=[],valid=False,raw_calibration_quality_pass=raw.get('diagnostic_quality_pass',False),unfolded_calibration_quality_pass=unfolded.get('diagnostic_quality_pass',False))
 if not raw.get('valid') or not unfolded.get('valid'):
  result['reason']='Raw or unfolded quadratic calibration unavailable with nonzero residual dof';return result
 gr,gu=[],[]
 for j,mu in enumerate(means[:3]):
  match=invert_peak(raw,float(evaluate(unfolded,mu)[0]),mu);match['jet_bin']=JET_BINS[j]
  if match.get('valid'):
   scale=match['raw_calibration_slope']*mu
   rg=-basis(raw,match['effective_mean_pt'])[0]/scale;ug=basis(unfolded,mu)[0]/scale
   gr.append(rg);gu.append(ug)
   variance=float(rg@np.asarray(raw['covariance'])@rg+ug@np.asarray(unfolded['covariance'])@ug)
   match['relative_pt_shift_error_missing_raw_U_cross_covariance']=float(np.sqrt(max(variance,0)))
  result['matches'].append(match)
 result['valid']=all(m.get('valid') for m in result['matches'])
 if not result['valid']:
  result['reason']='At least one reporting jet bin has no unique supported equal-peak inverse';return result
 delta=np.array([m['relative_pt_shift'] for m in result['matches']]);nominal=float(np.mean(delta));minimum,maximum=float(min(delta)),float(max(delta))
 gr,gu=np.asarray(gr),np.asarray(gu)
 dcov=gr@np.asarray(raw['covariance'])@gr.T+gu@np.asarray(unfolded['covariance'])@gu.T
 result['relative_shift_covariance_missing_raw_U_cross_covariance']=dcov.tolist()
 result['constant_relative_shift']=dict(value=nominal,minimum_point=minimum,maximum_point=maximum,
  full_spread_envelope=[minimum,maximum],symmetric_full_spread=max(abs(minimum-nominal),abs(maximum-nominal)),
  error_missing_raw_U_cross_covariance=float(np.sqrt(max(float(np.sum(dcov)/9),0))),
  definition='Unweighted horizontal fit across40–80,80–120,120–160;160–200 is calibration control')
 return result


def raw_calibration(datadir,system,c,threshold,base,out,tag,figdir,pdfs):
 if threshold==2.:return base
 path=datadir/f'{system}_n1_projected.root';f=ROOT.TFile.Open(str(path))
 if not f or f.IsZombie():raise RuntimeError('Cannot open '+str(path))
 jets=vector(f,'JetPtBinEdgesEEC');bins=list(zip(jets[:-1],jets[1:]));track=vector(f,'TrackPtBinEdgesEEC')
 ti=next(i for i,t in enumerate(track[:-1]) if abs(t-threshold)<1e-6)
 jet=f.Get(f'inclusiveJet/inclusiveJetPt_C{c}');jx,jy,je,jw=arrays(jet)
 record=dict(system=system,weight=1,track_pt_min=threshold,track_index=ti,input_file=str(path.resolve()),peaks=[])
 fig,axes=plt.subplots(2,2,figsize=(10,7.5));fig.suptitle(f'Raw inclusive peak fits — {tag}, n=1, track >{threshold:g} GeV',fontsize=12)
 for j,(lo,hi) in enumerate(JET_BINS):
  native=bins.index((lo,hi));h=histogram(f,'SignalConePair',c,ti,native,f'{tag}_T{threshold:g}_raw_J{j}')
  cov=f.Get(f'jetPtUnfoldingCovariance/jetPtUnfoldingCovariance_C{c}T{ti}')
  if not cov:raise RuntimeError('Missing measured covariance '+str(path))
  nc=h.GetNbinsX();widths=arrays(h)[3];offset=native*nc
  matrix=np.array([[cov.GetBinContent(offset+a+1,offset+b+1)/(widths[a]*widths[b])for b in range(nc)]for a in range(nc)])
  used=(jx>=lo)&(jx<hi);counts=jy[used]*jw[used];mu=float(sum(jx[used]*counts)/sum(counts))
  fit=peak_fit(h,matrix);fit.update(jet_bin=[lo,hi],mean_jet_pt=mu,covariance_source=f'jetPtUnfoldingCovariance/jetPtUnfoldingCovariance_C{c}T{ti}',covariance_native_jet_index=native)
  record['peaks'].append(fit);save_fit(out,f'{tag}_T{threshold:g}_raw_peak_J{j}',fit)
  x,y,e,w=arrays(h);norm=float(sum(y*w));active=(x>=.004)&(x<=.20);ax=axes.flat[j]
  jacobian=np.eye(len(y))/norm-np.outer(y,w)/norm**2;shape_errors=np.sqrt(np.maximum(np.diag(jacobian@matrix@jacobian.T),0))
  ax.errorbar(x[active],y[active]/norm,yerr=shape_errors[active],fmt='.',color='black',ms=3)
  if fit.get('valid'):
   xx=np.linspace(*fit['support'],150);ax.plot(xx,evaluate(fit,xx),color='#c43b33');ax.axvspan(*fit['support'],alpha=.07,color='#c43b33')
   if fit.get('peak_valid'):ax.axvline(fit['peak'],color='#2675b9',ls='--')
   ax.text(.03,.05,f"$\\chi^2$/ndf={fit['chi2']:.1f}/{fit['ndof']}",transform=ax.transAxes,fontsize=8)
  ax.set_title(f'{lo:g}–{hi:g} GeV');ax.set_xlabel(r'$\Delta R$');ax.set_ylabel('Unit-area inclusive EEC');ax.grid(alpha=.2)
 points=[p for p in record['peaks'] if p.get('peak_valid')]
 fit=polynomial([p['mean_jet_pt']for p in points],[p['peak']for p in points],[p['peak_error_available_covariance']for p in points],2)
 record['raw_peak_vs_mean_fit']=fit;save_fit(out,f'{tag}_T{threshold:g}_raw_peak_vs_mean',fit)
 footer(fig,'Stored measured covariance and full normalization Jacobian; adaptive cubic windows. Nominal-weight shift derivation input.')
 pdf=f'background_raw_peak_fits_{tag}_T{threshold:g}.pdf';fig.savefig(figdir/pdf);plt.close(fig);pdfs.append(pdf);f.Close();return record


def unfolding_scan(path,raw,out,tag):
 if not path.is_file():return dict(valid=False,reason='Missing unfolding control file',input_file=str(path),iterations=[])
 f=ROOT.TFile.Open(str(path))
 if not f or f.IsZombie():raise RuntimeError('Cannot open '+str(path))
 ns=sorted(int(k.GetName()[1:])for k in f.GetListOfKeys()if re.fullmatch('N[0-9]+',k.GetName()))
 means=[p['mean_jet_pt']for p in raw['peaks']];results=[]
 for n in ns:
  peaks=[]
  for j,(lo,hi) in enumerate(JET_BINS):
   suffix=f'J{lo:.0f}_{hi:.0f}';h=f.Get(f'N{n}/unfoldedDensity_{suffix}');cov=f.Get(f'N{n}/unfoldedCovarianceDensity_{suffix}')
   if not h or not cov:raise RuntimeError(f'Missing {path}:N{n}/{suffix}')
   nc=h.GetNbinsX();matrix=np.array([[cov.GetBinContent(a+1,b+1)for b in range(nc)]for a in range(nc)])
   fit=peak_fit(h,matrix);fit.update(jet_bin=[lo,hi],mean_jet_pt=means[j],covariance_source=f'N{n}/unfoldedCovarianceDensity_{suffix}')
   peaks.append(fit);save_fit(out,f'{tag}_N{n}_unfolded_peak_{suffix}',fit)
  points=[p for p in peaks if p.get('peak_valid')]
  fit=polynomial([p['mean_jet_pt']for p in points],[p['peak']for p in points],[p['peak_error_available_covariance']for p in points],2)
  save_fit(out,f'{tag}_N{n}_unfolded_peak_vs_mean',fit)
  result=infer_shift(raw.get('raw_peak_vs_mean_fit',{}),fit,means)
  result.update(iteration=n,peaks=peaks,unfolded_peak_vs_mean_fit=fit);results.append(result)
 f.Close();return dict(valid=True,input_file=str(path.resolve()),iterations=results)


def factors(bykey,system,cent,result):
 result['factors']={}
 if not result.get('valid'):return
 summary=result['constant_relative_shift'];nominal=summary['value'];minimum=summary['minimum_point'];maximum=summary['maximum_point']
 for weight in (1,2):
  power={}
  for method,components in bykey[(system,cent,weight)]['methods'].items():
   trend=components['trend_fit'];entries=[]
   for j,mu in enumerate(components['mean_jet_pt'][:3]):
    shifted=mu*(1+nominal);valid=trend.get('valid')and trend['support'][0]<=shifted<=trend['support'][1]
    item=dict(jet_bin=JET_BINS[j],mean_jet_pt=mu,shifted_mean_jet_pt=shifted,relative_shift=nominal,valid=bool(valid),final_factor_usable=False,applied=False)
    if valid:
     numerator=float(evaluate(trend,mu)[0]);denominator=float(evaluate(trend,shifted)[0])
     if numerator<=0 or denominator<=0:item.update(valid=False,reason='Nonpositive fitted inclusive/background trend')
     else:
      gradient=basis(trend,mu)[0]/denominator-numerator*basis(trend,shifted)[0]/denominator**2;variance=float(gradient@np.asarray(trend['covariance'])@gradient)
      envelope=[]
      for shift in(minimum,maximum):
       loc=mu*(1+shift)
       if trend['support'][0]<=loc<=trend['support'][1]and float(evaluate(trend,loc)[0])>0:envelope.append(numerator/float(evaluate(trend,loc)[0]))
      item.update(conditional_factor=numerator/denominator,error_from_trend_fit_only=float(np.sqrt(max(variance,0))),full_spread_factor_envelope=[min(envelope),max(envelope)]if len(envelope)==2 else None,calibration_quality_pass=bool(result['raw_calibration_quality_pass']and result['unfolded_calibration_quality_pass']),trend_quality_pass=trend.get('diagnostic_quality_pass',False),shared_raw_U_and_trend_shift_covariance_available=False)
    else:item['reason']='Shifted mean outside measured trend support or trend fit unavailable'
    entries.append(item)
   power[method]=entries
  result['factors'][str(weight)]=power


def derive_iterations(control_dir,datadir,figdir):
 measured=json.loads((datadir/'background_derivation_inputs.json').read_text());bykey={(c['system'],tuple(c['centrality']or[]),c['weight']):c for c in measured['channels']}
 out=ROOT.TFile(str(datadir/'background_iteration_derivation.root'),'RECREATE')
 report=dict(status='ITERATION_DEPENDENT_DIAGNOSTIC_DERIVATION',evaluated_factors=False,source_inputs=str((datadir/'background_derivation_inputs.json').resolve()),source_note=measured['source_note'],peak_weight=1,shared_shift_for_energy_weights=[1,2],track_thresholds_GeV=list(THRESHOLDS),procedure='Cubic raw/U peaks with full available within-jet covariance; quadratic peak-vs-mean fits; unique equal-peak inverse within measured support; unweighted horizontal relative shift across three reporting jets for each track cut; average three horizontal shifts; full spread envelope across nine points',covariance_scope='Available raw/U within-jet covariance propagated through normalized GLS. Shared raw/U, cross-jet peak, cross-track-cut, and background pairing covariance unavailable. Full spread is a method control, not a complete statistical interval.',pending=['No frozen iteration choice','MC complete closure and background-shape stability','Raw/U shared, cross-track-cut and background pairing covariance'],channels=[],pdfs=[],factor_records=[])
 for system,cent,ctag,c in [('OO',(0.,30.),'0-30',0),('OO',(30.,50.),'30-50',1),('OO',(50.,90.),'50-90',2),('pp',(),'-1-100',0)]:
  tag=f'{system}_C{ctag}';title=f'{system}, '+(f'{cent[0]:g}–{cent[1]:g}%'if cent else'inclusive');threshold_scans={}
  for threshold in THRESHOLDS:
   raw=raw_calibration(datadir,system,c,threshold,bykey[(system,cent,1)],out,tag,figdir,report['pdfs'])
   path=control_dir/f'{system}_C{ctag}_n1_T{threshold:g}_DATA_full_response_N1-20.root'
   scan=unfolding_scan(path,raw,out,f'{tag}_T{threshold:g}');scan['raw_calibration']=raw;threshold_scans[str(threshold)]=scan
  channel=dict(system=system,centrality=cent,track_threshold_scans=threshold_scans,iterations=[])
  maps={t:{r['iteration']:r for r in threshold_scans[str(t)]['iterations']}for t in THRESHOLDS}
  # The scan is explicitly bounded to N1..20, including undefined records.
  for n in range(1,21):
   components=[maps[t].get(n)for t in THRESHOLDS]
   result=dict(iteration=n,valid=False,matches=[],factors={},track_cut_average_complete=False)
   if not all(r and r.get('valid')for r in components):
    result['reason']='At least one nominal-weight track-cut control is missing, has an invalid peak fit, or has no unique supported inverse'
    result['track_cut_status']={str(t):dict(valid=bool(r and r.get('valid')),reason=None if r and r.get('valid')else r.get('reason')if r else'Missing iteration')for t,r in zip(THRESHOLDS,components)}
   else:
    point_shifts=[m['relative_pt_shift']for r in components for m in r['matches']];nominal=float(np.mean([r['constant_relative_shift']['value']for r in components]));low,high=float(min(point_shifts)),float(max(point_shifts))
    result.update(valid=True,track_cut_average_complete=True,raw_calibration_quality_pass=all(r['raw_calibration_quality_pass']for r in components),unfolded_calibration_quality_pass=all(r['unfolded_calibration_quality_pass']for r in components),constant_relative_shift=dict(value=nominal,minimum_point=low,maximum_point=high,full_spread_envelope=[low,high],symmetric_full_spread=max(abs(low-nominal),abs(high-nominal)),definition='Mean of unweighted horizontal fits for three track cuts; envelope of all nine reporting-jet/cut points',statistical_error=None,cross_track_covariance_available=False),track_cut_means={str(t):r['constant_relative_shift']['value']for t,r in zip(THRESHOLDS,components)})
    factors(bykey,system,cent,result)
   channel['iterations'].append(result)
  fig,axes=plt.subplots(1,2,figsize=(11,4.8));fig.suptitle('Three-cut equal-peak mean-pT shift — '+title,fontsize=12)
  for i,t in enumerate(THRESHOLDS):
   good=[r for r in maps[t].values()if r.get('valid')]
   if good:
    values={r['iteration']:r['constant_relative_shift']['value']for r in good};xx=list(range(1,21));yy=[values.get(n,np.nan)for n in xx]
    axes[0].plot(xx,100*np.asarray(yy),'.-',color=COLORS[i],label=f'Track >{t:g} GeV');graph(out,tag+f'_relative_shift_T{t:g}',xx,yy)
  valid=[r for r in channel['iterations']if r.get('valid')]
  if valid:
   lookup={r['iteration']:r['constant_relative_shift']for r in valid};xx=np.arange(1,21);yy=np.array([lookup.get(int(n),{}).get('value',np.nan)for n in xx]);low=np.array([lookup.get(int(n),{}).get('minimum_point',np.nan)for n in xx]);high=np.array([lookup.get(int(n),{}).get('maximum_point',np.nan)for n in xx])
   axes[1].plot(xx,100*yy,'o-',ms=3,color='black',label='Mean of three horizontal fits');axes[1].fill_between(xx,100*low,100*high,color='#2675b9',alpha=.18,label='Full spread of nine points');axes[1].errorbar(xx,100*yy,yerr=100*np.vstack((yy-low,high-yy)),fmt='none',ecolor='black',alpha=.3,capsize=2);graph(out,tag+'_constant_relative_shift_three_cuts',xx,yy)
  for ax in axes:
   ax.axhline(0,color='gray',ls='--',lw=1);ax.set_xlabel('Bayesian unfolding iteration N');ax.set_xlim(.5,20.5);ax.set_ylabel('Relative mean-$p_T$ shift [%]');ax.grid(alpha=.2)
   if ax.get_legend_handles_labels()[0]:ax.legend(fontsize=8)
  footer(fig,'Diagnostic only; nominal-weight peaks and three track cuts. No iteration selected. Raw/U and cross-cut covariance unavailable.')
  pdf=f'background_iteration_pt_shift_{tag}.pdf';fig.savefig(figdir/pdf);plt.close(fig);report['pdfs'].append(pdf)
  fig,axes=plt.subplots(2,2,figsize=(11,7.8),sharex=True);fig.suptitle('Iteration-dependent background transfer — '+title,fontsize=12)
  for wi,weight in enumerate((1,2)):
   for mi,method in enumerate(('mixed','perpendicular')):
    ax=axes[wi,mi]
    for j,(lo,hi)in enumerate(JET_BINS[:3]):
     points=[]
     for r in channel['iterations']:
      block=r['factors'].get(str(weight),{}).get(method,[])
      if len(block)>j and block[j].get('valid'):points.append((r['iteration'],block[j]))
     if points:
      values={n:b['conditional_factor']for n,b in points};xx=list(range(1,21));yy=[values.get(n,np.nan)for n in xx];ax.plot(xx,yy,'.-',color=COLORS[j],lw=1,ms=4,label=f'{lo:g}–{hi:g} GeV');graph(out,tag+f'_n{weight}_{method}_K_J{lo:.0f}_{hi:.0f}',xx,yy)
    ax.set_title(f'n={weight}, {method} cone');ax.set_ylabel('Conditional background factor K');ax.set_xlabel('Bayesian unfolding iteration N');ax.set_xlim(.5,20.5);ax.axhline(1,color='gray',ls='--',lw=1);ax.grid(alpha=.2)
    if ax.get_legend_handles_labels()[0]:ax.legend(fontsize=8)
  footer(fig,'No chosen iteration or validated final factor. Three-cut n=1 shift shared with n=2. Within measured fit support only.')
  pdf=f'background_iteration_factors_{tag}.pdf';fig.savefig(figdir/pdf);plt.close(fig);report['pdfs'].append(pdf)
  channel['valid_iterations']=sum(r.get('valid',False)for r in channel['iterations']);report['channels'].append(channel)
 for channel in report['channels']:
  system=channel['system'];cent=tuple(channel['centrality']);label=list(cent)if cent else[-1.,100.]
  for r in channel['iterations']:
   for weight in (1,2):
    for method in('mixed','perpendicular'):
     trend=bykey[(system,cent,weight)]['methods'][method]['trend_fit'];entries=r['factors'].get(str(weight),{}).get(method,[])
     for j,borders in enumerate(JET_BINS[:3]):
      b=entries[j]if len(entries)>j else{};good=b.get('valid',False)
      warnings=['Iteration-dependent diagnostic; no frozen iteration choice','MC complete closure and background-shape validation pending','Shared raw/U, cross-cut and background pairing covariance unavailable']
      if not r.get('track_cut_average_complete'):warnings.append('Three-cut average unavailable')
      if not r.get('raw_calibration_quality_pass',False):warnings.append('At least one raw quadratic peak calibration fails residual quality check')
      if not r.get('unfolded_calibration_quality_pass',False):warnings.append('At least one unfolded quadratic peak calibration fails residual quality check')
      if not trend.get('diagnostic_quality_pass',False):warnings.append('Inclusive/background trend fails diagonal residual quality check')
      if not good:warnings.append(b.get('reason',r.get('reason','No supported factor')))
      report['factor_records'].append(dict(system=system,centrality=label,jet_pt_GeV=list(borders),weight=weight,method=method,iteration=r['iteration'],K=b.get('conditional_factor')if good else None,status='WARNING'if good else'UNDEFINED',warnings=warnings,fit_support=trend.get('support'),relative_shift=b.get('relative_shift'),shift_source_weight=1,track_thresholds_GeV=list(THRESHOLDS),applied=False,final_factor_usable=False))
 out.cd();ROOT.TObjString(json.dumps(finite(report),sort_keys=True)).Write('derivation_provenance');out.Close()
 destination=datadir/'background_iteration_derivation.json';destination.write_text(json.dumps(finite(report),indent=2,allow_nan=False)+'\n')
 print(json.dumps(dict(channels=len(report['channels']),pdfs=len(report['pdfs']),factor_records=len(report['factor_records']),evaluated_factors=False,report=str(destination))))
