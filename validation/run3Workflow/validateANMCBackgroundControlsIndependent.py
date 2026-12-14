#!/usr/bin/env python3
"""Independent arithmetic readback of receipt-bound conditional MC controls.

Reconstruct from native RR cone histograms, stored U covariance and same-fold GG
S0. No producer/factor-lookup kernels are imported. Use a 192-variable primitive
model [U, JC1, JC2, C1C1, C1C2, S0] and chain-rule gradients. The full-statistics
flag describes input exposure; this numerical check never qualifies final physics.
"""
from __future__ import annotations
import argparse
from collections import Counter,defaultdict
from datetime import datetime,timezone
import hashlib,json,math,os
from pathlib import Path
import numpy as np
import ROOT
ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
RTOL=2.e-9
ROUNDING=1024*np.finfo(float).eps
HASH_CACHE={};OPENED={}

def need(ok,message):
    if not ok:raise ValueError(message)

def sha(path):
    path=str(Path(path).resolve())
    if path not in HASH_CACHE:
        p=Path(path);st=p.stat();h=hashlib.sha256()
        with p.open('rb')as stream:
            for block in iter(lambda:stream.read(4*1024**2),b''):h.update(block)
        HASH_CACHE[path]=dict(sha256=h.hexdigest(),bytes=st.st_size,mtime_ns=st.st_mtime_ns)
    return HASH_CACHE[path]['sha256']

def pin(path,digest):need(sha(path)==digest,'Pinned artifact changed: '+str(path))
def reference(path):return dict(path=str(Path(path).resolve()),sha256=sha(path),bytes=HASH_CACHE[str(Path(path).resolve())]['bytes'])
def load(path):return json.loads(Path(path).read_text())
def get(directory,name):
    obj=directory.Get(name);need(bool(obj),'Missing '+directory.GetName()+':'+name);return obj

def absent(directory,name):need(not directory.Get(name),'Unexpected object for undefined quantity: '+name)
def text(directory,name):
    obj=get(directory,name);return str(obj.GetString())if obj.InheritsFrom('TObjString')else str(obj.GetTitle())

def root(path):
    p=str(Path(path).resolve())
    if p not in OPENED:
        f=ROOT.TFile.Open(p,'READ');need(f and not f.IsZombie()and not f.TestBit(ROOT.TFile.kRecovered),'Unreadable ROOT: '+p);OPENED[p]=f
    return OPENED[p]

def vec(histogram):return np.array([histogram.GetBinContent(i)for i in range(1,histogram.GetNbinsX()+1)],dtype=float)
def errors2(histogram):return np.array([histogram.GetBinError(i)**2 for i in range(1,histogram.GetNbinsX()+1)],dtype=float)
def edges(histogram):return np.array([histogram.GetBinLowEdge(i)for i in range(1,histogram.GetNbinsX()+2)],dtype=float)
def matrix(obj):
    if obj.InheritsFrom('TH2'):return np.array([[obj.GetBinContent(i,j)for j in range(1,obj.GetNbinsY()+1)]for i in range(1,obj.GetNbinsX()+1)],dtype=float)
    return np.array([[obj(i,j)for j in range(obj.GetNcols())]for i in range(obj.GetNrows())],dtype=float)
def card(file,key):
    v=get(file,'JCard/'+key);return [float(v.GetMatrixArray()[i])for i in range(v.GetNrows())]

def expected_status(mode):return 'CONDITIONAL_MC_TEST_OF_TRANSFERRED_DATA_K'if mode=='data-transfer'else'CONDITIONAL_MC_TEST_OF_MC_DERIVED_K'

class Comparisons:
    def __init__(self):self.count=0;self.cells=0;self.maximum=0.;self.roundoff_cancellation_cases=0;self.labels=Counter();self.worst_comparison=None
    def arrays(self,actual,expected,label,reference_scale=0.):
        actual=np.asarray(actual,dtype=float);expected=np.asarray(expected,dtype=float)
        need(actual.shape==expected.shape and np.isfinite(actual).all()and np.isfinite(expected).all(),'Invalid array '+label)
        difference=float(np.max(np.abs(actual-expected)))if actual.size else 0.
        scale=max(float(np.max(np.abs(expected)))if expected.size else 0.,np.finfo(float).tiny)
        numerical_floor=ROUNDING*max(float(reference_scale),scale)
        need(difference<=RTOL*scale+numerical_floor,'Independent mismatch '+label+': relative='+str(difference/scale))
        effective_scale=max(scale,numerical_floor/RTOL)
        metric=difference/effective_scale
        if self.worst_comparison is None or metric>self.maximum:self.worst_comparison=dict(label=label,absolute_difference=difference,expected_absolute_scale=scale,uncancelled_reference_scale=float(reference_scale),roundoff_floor=numerical_floor,allowed_absolute_difference=RTOL*scale+numerical_floor,effective_scale_relative_difference=metric)
        self.maximum=max(self.maximum,metric);self.count+=1;self.cells+=actual.size;self.labels[label.rsplit('/',1)[-1]]+=1
        if numerical_floor>RTOL*scale:self.roundoff_cancellation_cases+=1
    def scalar(self,actual,expected,label):self.arrays(np.array([actual]),np.array([expected]),label)
    def summary(self):return dict(array_comparisons=self.count,cells_compared=self.cells,max_effective_scale_relative_difference=self.maximum,roundoff_cancellation_comparisons=self.roundoff_cancellation_cases,worst_comparison=self.worst_comparison)


def validate_report(path):
    report=load(path);mode=report['factor_scope'];need(mode in('data-transfer','mc-derived'),'Unknown factor mode')
    need(report['status']==expected_status(mode),'Factor mode/status differs')
    need(not report['final_full_chain_qualified']and not report['residual_nonclosure_assigned']and not report['formal_chi2_computed'],'Unexpected physics qualification')
    source=report['source_manifest'];pin(source['path'],source['sha256']);source_doc=load(source['path'])
    need(source_doc['scope']==report['scope'],'Source/report exposure scope differs')
    pin(report['projection_report']['path'],report['projection_report']['sha256']);projection=load(report['projection_report']['path'])
    need(projection['source_manifest_sha256']==source['sha256'],'Projection/native-source binding differs')
    pin(report['unfolding_report']['path'],report['unfolding_report']['sha256']);unfolding=load(report['unfolding_report']['path'])
    need(unfolding['projection_report_sha256']==report['projection_report']['sha256']and unfolding['covariance_mode']=='threshold-resolved','Unfolding/projection or covariance mode differs')
    pin(report['factors']['path'],report['factors']['sha256']);factor_doc=load(report['factors']['path']);factor_rows=factor_doc['factor_records']
    if mode=='mc-derived':
        need(factor_doc['factor_scope']=='mc-derived'and factor_doc['projection_report_sha256']==report['projection_report']['sha256'],'MC factor binding differs')
        scans=factor_doc['unfolding_reports'];need(len(scans)==3 and {s['threshold']for s in scans}=={2.,2.5,3.},'MC factor scan thresholds differ')
        for scan in scans:pin(scan['path'],scan['sha256'])
        selected=[s for s in scans if s['threshold']==2.];need(len(selected)==1 and Path(selected[0]['path']).resolve()==Path(report['unfolding_report']['path']).resolve()and selected[0]['sha256']==report['unfolding_report']['sha256'],'T2 factor/consumer report differs')
    pin(report['ROOT_product']['path'],report['ROOT_product']['sha256']);output=root(report['ROOT_product']['path'])
    need(text(output,'StudyStatus')==expected_status(mode)and text(output,'FactorScope')==mode and text(output,'Scope')==report['scope'],'ROOT origin/status/scope differs')
    c=Comparisons();n=32;basis=np.eye(n);statistics=Counter();examples=defaultdict(list);normalization_cases=[];channels=set()
    for r in report['records']:
        label=r['directory'];channels.add((tuple(r['centrality']),r['power'],r['training_fold'],r['validation_fold']))
        need(r['factor_scope']==mode and r['training_fold']!=r['validation_fold'],'Record factor scope/fold differs')
        # An independent relational join, including both physical fold keys only for MC-derived factors.
        matches=[]
        for row in factor_rows:
            common=(row['system']=='OO'and list(row['centrality'])==r['centrality']and list(row['jet_pt_GeV'])==r['jet']and row['weight']==r['power']and row['method']==r['method']and row['iteration']==r['iteration'])
            if common and (mode=='data-transfer'or(row['training_fold']==r['training_fold']and row['validation_fold']==r['validation_fold'])):matches.append(row)
        need(len(matches)<=1,'Repeated source factor row '+label)
        factor=matches[0]if matches else None
        need(factor==r['factor_record'],'Source factor row mismatch '+label)
        if factor is None or factor['K']is None or factor['status']=='UNDEFINED':k=None
        else:
            need(factor['status']=='WARNING'and math.isfinite(factor['K'])and factor['K']>0,'Invalid conditional K '+label);k=float(factor['K'])
        need(k==r['K'],'Applied K differs from its exact source row '+label)
        for file_key,digest_key in [('measured_projection','measured_projection_sha256'),('particle_projection','particle_projection_sha256'),('unfolding_output','unfolding_sha256')]:pin(r[file_key],r[digest_key])
        rr,gg,uf=[root(r[key])for key in ['measured_projection','particle_projection','unfolding_output']]
        need(text(rr,'PhysicalEventFold')==text(gg,'PhysicalEventFold')==r['validation_fold']and text(uf,'ResponseTrainingFold')==r['training_fold'],'Native physical folds differ '+label)
        for f in(rr,gg):c.scalar(get(f,'RawSourceEvents').GetVal(),r['raw_events'],label+'/raw_events')
        need(text(uf,'MeasuredCovarianceMode')=='threshold-resolved','Incorrect measured covariance '+label)
        cent=card(rr,'CentralityBinEdges').index(float(r['centrality'][0]));track=card(rr,'TrackPtBinEdgesEEC').index(float(r['threshold']));jet=card(rr,'JetPtBinEdgesEEC').index(float(r['jet'][0]));stem=f'_C{cent}T{track}J{jet}'
        c.scalar(get(rr,f'exposures/jetCount_C{cent}J{jet}').GetVal(),r['measured_jet_count'],label+'/measured_jet_count');c.scalar(get(gg,f'exposures/jetCount_C{cent}J{jet}').GetVal(),r['particle_jet_count'],label+'/particle_jet_count')
        def native(file,name,suffix=''):return get(file,f'energyEnergyCorrelator/{name}/energyEnergyCorrelator{name}'+stem+suffix)
        signal_cone=native(rr,'SignalConePair');truth_hist=native(gg,'SignalConePair','S0')
        lo,hi=r['jet'];u_hist=get(uf,f'N{r["iteration"]}/unfoldedDensity_J{lo}_{hi}');u=vec(u_hist);cu=matrix(get(uf,f'N{r["iteration"]}/unfoldedCovarianceDensity_J{lo}_{hi}'));truth=vec(truth_hist)
        need(len(u)==n and u_hist.FindBin(.008)==5 and u_hist.FindBin(.39)==27,'Unexpected angular layout '+label)
        angular_edges=edges(u_hist);widths=np.diff(angular_edges);window=np.zeros(n);window[4:27]=widths[4:27]
        for h in(signal_cone,truth_hist):need(np.allclose(edges(h),angular_edges,rtol=0,atol=1.e-12),'Native/unfolded angular axes differ '+label)
        c.arrays(errors2(u_hist),np.diag(cu),label+'/source_U_error_diagonal')
        truth_diagonal=errors2(truth_hist);c.arrays(matrix(get(gg,f'particleSignalCovarianceDensity/particleSignalCovarianceDensity_C{cent}T{track}J{jet}S0')),np.diag(truth_diagonal),label+'/source_S0_own_per_pair_covariance')
        cone='Mixed'if r['method']=='mixed'else'Perpendicular';pair_names=[f'Signal{cone}ConePair',f'SignalSecond{cone}ConePair',f'{cone}ConePair',f'{cone}{cone}ConePair'];components=[native(rr,name)for name in pair_names]
        need(all(np.allclose(edges(h),angular_edges,rtol=0,atol=1.e-12)for h in components),'Native component axes differ '+label)
        component_values=[vec(h)for h in components];component_variance=[errors2(h)for h in components]
        # Primitive vector blocks have a dense U covariance and five independent diagonal blocks.
        diagonal=np.concatenate(component_variance+[truth_diagonal])
        def covariance(gradient):return gradient[:,:n]@cu@gradient[:,:n].T+(gradient[:,n:]*diagonal[None,:])@gradient[:,n:].T
        def linear(blocks):return np.hstack([value*basis for value in blocks])
        gu=linear([1,0,0,0,0,0]);gt=linear([0,0,0,0,0,1]);coefficients=np.array([.5,.5,1.,-1.]);gb=linear([0,*coefficients,0]);raw_b=np.stack(component_values).T@coefficients
        raw=vec(signal_cone);full_raw=math.fsum((raw*widths).tolist());full_u=math.fsum((u*widths).tolist());need(full_raw>0 and full_u>0,'Nonpositive raw/unfolded full range '+label);transfer=full_u/full_raw
        c.scalar(transfer,r['unfolded_over_raw_full_angular_yield'],label+'/fixed_full_angular_transfer');c.scalar(full_raw,r['raw_full_angular_area'],label+'/full_raw_area');c.scalar(full_u,r['unfolded_full_angular_area'],label+'/full_U_area')
        b0=raw_b*transfer;gb0=gb*transfer;before=u-b0;gbefore=gu-gb0;group=get(output,label)
        expected={'inclusive_native':(u,gu),'background_raw_native':(raw_b,gb),'truth_S0_native':(truth,gt),'background_before_native':(b0,gb0),'signal_before_native':(before,gbefore)}
        def normalize(y,gradient):
            area=math.fsum((window*y).tolist())
            if area<=0:return None
            # Differential of y / (window dot y), expressed directly in primitive variables.
            normalized_gradient=(area*gradient-y[:,None]*(window@gradient)[None,:])/area**2
            return y/area,normalized_gradient
        def shared_inclusive_area(y,gradient):
            area=math.fsum((window*u).tolist());need(area>0,'Nonpositive inclusive display area '+label)
            return y/area,(area*gradient-y[:,None]*(window@gu)[None,:])/area**2
        expected['inclusive_display']=normalize(u,gu);expected['background_before_display']=shared_inclusive_area(b0,gb0)
        truth_shape=normalize(truth,gt);need(truth_shape is not None,'Nonpositive same-fold S0 area '+label);expected['truth_S0_shape']=truth_shape
        before_shape=normalize(before,gbefore)
        if before_shape is not None:expected['signal_before_shape']=before_shape
        after_shape=None
        if k is not None:
            after_b=k*b0;ga=k*gb0;after=u-after_b;gafter=gu-ga;expected.update(background_after_native=(after_b,ga),signal_after_native=(after,gafter),background_after_display=shared_inclusive_area(after_b,ga));after_shape=normalize(after,gafter)
            if after_shape is not None:expected['signal_after_shape']=after_shape
        available=(k is not None)
        need(json.loads(text(group,'metadata_json'))==r,'Embedded ROOT/JSON record metadata differs '+label)
        for name,value in [('after_available',available),('before_shape_available',before_shape is not None),('after_shape_available',after_shape is not None)]:
            need(bool(r[name])==value and bool(get(group,name).GetVal())==value,'Availability flag differs '+label+'/'+name)
        if available:c.scalar(get(group,'K').GetVal(),k,label+'/K')
        else:
            statistics['undefined_K']+=1
            for name in ['K','background_after_native','signal_after_native','background_after_display','signal_after_shape','after_over_truth','after_over_before']:
                absent(group,name)
                if name!='K':absent(group,name+'_covariance')
            absent(group,'after_over_truth_support');absent(group,'after_over_before_support')
            if len(examples['undefined_K'])<3:examples['undefined_K'].append(label)
        if before_shape is None or(k is not None and after_shape is None):normalization_cases.append(dict(directory=label,K=k,before_area=math.fsum((window*before).tolist()),after_area=math.fsum((window*after).tolist())if k is not None else None,before_shape_available=before_shape is not None,after_shape_available=after_shape is not None))
        if before_shape is None:
            statistics['nonpositive_before_area']+=1
            for name in ['signal_before_shape','before_over_truth','after_over_before']:absent(group,name);absent(group,name+'_covariance')
            absent(group,'before_over_truth_support');absent(group,'after_over_before_support')
        if k is not None and after_shape is None:
            statistics['numeric_K_nonpositive_after_area']+=1
            for name in ['signal_after_shape','after_over_truth','after_over_before']:absent(group,name);absent(group,name+'_covariance')
            absent(group,'after_over_truth_support');absent(group,'after_over_before_support')
            if len(examples['numeric_K_nonpositive_after_area'])<3:examples['numeric_K_nonpositive_after_area'].append(label)
        for name,(values,gradient)in expected.items():
            cov=covariance(gradient);hist=get(group,name)
            c.arrays(vec(hist),values,label+'/'+name);c.arrays(matrix(get(group,name+'_covariance')),cov,label+'/'+name+'_covariance');c.arrays(errors2(hist),np.diag(cov),label+'/'+name+'_error_diagonal')
            if name.endswith('_shape'):c.scalar(float(window@vec(hist)),1.,label+'/'+name+'_unit_area')
        def ratio(name,numerator,denominator,positive):
            y,gy=numerator;t,gtlocal=denominator;active=t>0 if positive else t!=0;values=np.zeros(n);values[active]=y[active]/t[active]
            first=np.zeros_like(gy);second=np.zeros_like(gtlocal);first[active]=gy[active]/t[active,None];second[active]=-y[active,None]*gtlocal[active]/t[active,None]**2
            gradient=first+second;cov=covariance(gradient);uncancelled=covariance(first)+covariance(second);scale=float(np.max(np.abs(uncancelled)))
            c.arrays(vec(get(group,name)),values,label+'/'+name);c.arrays(matrix(get(group,name+'_covariance')),cov,label+'/'+name+'_covariance',scale);c.arrays(errors2(get(group,name)),np.diag(cov),label+'/'+name+'_error_diagonal',scale);c.arrays(vec(get(group,name+'_support')),active.astype(float),label+'/'+name+'_support')
            statistics[name+'_checked']+=1
        if before_shape is not None:ratio('before_over_truth',before_shape,truth_shape,True)
        if after_shape is not None:ratio('after_over_truth',after_shape,truth_shape,True)
        if before_shape is not None and after_shape is not None:ratio('after_over_before',after_shape,before_shape,False)
        statistics['records']+=1;statistics['numeric_K']+=available
    need(statistics['records']==report['validation']['records']and statistics['numeric_K']==report['validation']['defined_after_records']and statistics['undefined_K']==report['validation']['missing_after_records'],'Aggregate reported availability differs')
    return dict(status='PASS_INDEPENDENT_CONDITIONAL_CONTROL_NUMERICAL_READBACK',factor_scope=mode,scope=report['scope'],full_statistics_input=report['full_statistics'],source_report=reference(path),ROOT_product=report['ROOT_product'],factor_document=report['factors'],source_manifest=report['source_manifest'],records=statistics['records'],channels=len(channels),iterations=report['iterations'],statistics=dict(statistics),examples=dict(examples),nonpositive_normalization_cases=normalization_cases,comparison=c.summary(),interpretation='Arithmetic and explicit conditional covariance/missingness check only; not final physics qualification',final_physics_qualified=False,final_full_chain_qualified=False,residual_nonclosure_assigned=False)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--report',type=Path,action='append',required=True);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args();need(not args.output.exists(),'Choose a fresh independent-proof path')
    try:
        runs=[validate_report(p)for p in args.report]
        for p,state in HASH_CACHE.items():
            st=Path(p).stat();need(st.st_size==state['bytes']and st.st_mtime_ns==state['mtime_ns'],'Pinned input changed during readback: '+p)
        proof=dict(schema_version=1,checked_utc=datetime.now(timezone.utc).isoformat(),status='PASS_INDEPENDENT_BOTH_FACTOR_SCOPES_AND_MISSINGNESS_READBACK'if {r['factor_scope']for r in runs}=={'data-transfer','mc-derived'}else'PASS_INDEPENDENT_CONDITIONAL_CONTROL_READBACK',validator=reference(__file__),ROOT_version=str(ROOT.gROOT.GetVersion()),runs=runs,aggregate=dict(records=sum(r['records']for r in runs),array_comparisons=sum(r['comparison']['array_comparisons']for r in runs),cells_compared=sum(r['comparison']['cells_compared']for r in runs),unique_pinned_files=len(HASH_CACHE),hash_reads_per_unique_file=1),tolerances=dict(relative=RTOL,cancellation_floor_multiplier_of_float64_epsilon=1024,interpretation='Covariance cancellation permits1024eps64 times independently propagated uncancelled marginal scale; ordinary comparisons use their expected value scale'),method=['192-variable primitive vector: U, four separate cone histograms and same-fold S0','Dense U covariance plus independent per-pair diagonal component/S0 blocks under the documented conditional model','Linear cone/subtraction maps followed by primitive-variable normalization and ratio gradients','Common inclusive denominator and before/after shared inputs propagated directly','Source factor relational join with explicit physical folds for MC-derived mode','Exact absence checks for undefined factors and nonpositive normalized signal areas','No producer, factor-lookup, normalization, covariance-cleaning, or ratio kernels imported'],final_physics_qualified=False,final_full_chain_qualified=False,residual_nonclosure_assigned=False)
        args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(json.dumps(proof,indent=2,allow_nan=False)+'\n');print(json.dumps(dict(status=proof['status'],output=str(args.output),aggregate=proof['aggregate'],runs=[dict(factor_scope=r['factor_scope'],statistics=r['statistics'],comparison=r['comparison'])for r in runs]),indent=2))
    finally:
        for f in OPENED.values():f.Close()

if __name__=='__main__':main()
