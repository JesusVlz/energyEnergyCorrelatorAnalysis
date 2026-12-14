#!/usr/bin/env python3
"""Conditional AN7E MC background diagnostics in explicit DATA-transfer/MC-derived factor scopes.

OO only, threshold2, n1/2, opposite response/validation folds and same-validation
GenGen S0. Full mode requires the complete817-source projection/merge chain.
K is a fixed conditional WARNING diagnostic from DATA transfer or a separately
receipt-bound MC derivation; neither mode automatically validates a correction.
--smoke accepts real two-input partial receipts and writes only below /tmp.
No full-chain7F qualification, formal chi2, or nonclosure uncertainty is assigned.
"""
from __future__ import annotations
import argparse
from array import array
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import numpy as np

REPO=Path(__file__).resolve().parents[1]
CENTRALITIES=((0,30),(30,50),(50,90))
JETS=((40,80),(80,120),(120,160))
METHODS=('mixed','perpendicular')
COVARIANCE_SCOPE=('Conditional statistical approximation: fixed response, supplied K and unfolded/raw yield ratio. '
 'Unfolded inclusive same-jet covariance plus independent background component diagonal Sumw2; '
 'same-validation GenGen S0 has per-pair diagonal Sumw2, not inclusive covariance. '
 'U/background, background component, donor reuse, S0/RecoReco, event/cross-jet and training-response '
 'covariances are unavailable. Full normalization Jacobians are propagated; ratio signal/truth '
 'uses independent marginals. Before/after share U and the same background and retain that conditional covariance through direct primitive-input gradients. '
 'Only numerical negative eigenmodes within1e-8 of the covariance-operation scale are projected to zero.')


def need(ok,message):
    if not ok:raise ValueError(message)


def sha(path):
    result=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(4*1024**2),b''):result.update(block)
    return result.hexdigest()


def load(path):return json.loads(Path(path).read_text())
def dump(path,value):Path(path).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
def reference(path):return dict(path=str(Path(path).resolve()),sha256=sha(path))


def covariance_check(cov,reference_scale=None):
    cov=np.asarray(cov,dtype=float)
    need(cov.ndim==2 and cov.shape[0]==cov.shape[1] and np.isfinite(cov).all(),'Invalid covariance shape or cells')
    scale=max(float(np.max(np.abs(cov))),float(reference_scale or 0.),np.finfo(float).tiny)
    need(np.allclose(cov,cov.T,rtol=1.e-8,atol=scale*1.e-10),'Asymmetric covariance')
    symmetric=(cov+cov.T)/2;values,vectors=np.linalg.eigh(symmetric)
    need(values.min()>=-scale*1.e-8,'Indefinite covariance')
    # Remove only tolerated numerical negative eigenmodes, including exact-ratio cancellation.
    return (vectors*np.maximum(values,0.))@vectors.T if values.min()<0 else symmetric


def normalize(y,cov,widths):
    y=np.asarray(y,dtype=float);cov=covariance_check(cov);weights=np.zeros(len(y));weights[4:27]=widths[4:27]
    area=float(weights@y)
    if not np.isfinite(area) or area<=0:return None
    jac=np.eye(len(y))/area-np.outer(y,weights)/area**2
    result=covariance_check(jac@cov@jac.T)
    need(abs(float(weights@(y/area))-1)<1.e-10,'Unit-area normalization failed')
    scale=max(float(np.max(np.abs(result))),np.finfo(float).tiny)
    need(np.max(np.abs(result@weights))<=scale*1.e-8,'Normalization covariance violates its area constraint')
    return dict(values=y/area,covariance=result,jacobian=jac,area=area)


def divide(x,y,cx,cy,cxy=None,positive_denominator=False):
    support=(y>0) if positive_denominator else (y!=0)
    support &= np.isfinite(x)&np.isfinite(y)
    dx=np.zeros(len(x));dy=np.zeros(len(x));out=np.zeros(len(x));out[support]=x[support]/y[support]
    dx[support]=1/y[support];dy[support]=-x[support]/y[support]**2
    left=dx[:,None]*cx*dx[None,:];right=dy[:,None]*cy*dy[None,:];result=left+right
    reference_scale=max(float(np.max(np.abs(left))),float(np.max(np.abs(right))))
    if cxy is not None:
        cross=dx[:,None]*cxy*dy[None,:];result+=cross+cross.T
        reference_scale=max(reference_scale,float(np.max(np.abs(cross))))
    return out,covariance_check(result,reference_scale),support


def common_inclusive_display(component,cov,u,cu,widths,is_inclusive=False):
    weights=np.zeros(len(u));weights[4:27]=widths[4:27];area=float(weights@u)
    need(area>0,'Nonpositive inclusive display normalization')
    if is_inclusive:return normalize(u,cu,widths)
    # B is independent of U under this declared conditional approximation.
    result=cov/area**2+np.outer(component,component)*float(weights@cu@weights)/area**4
    return dict(values=component/area,covariance=covariance_check(result),area=area)


def assess(u,cu,raw,background,background_var,truth,truth_cov,widths,k):
    need(np.isfinite(np.r_[u,raw,background,truth,widths]).all() and (widths>0).all(),'Nonfinite native vector')
    raw_area=float(widths@raw);unfolded_area=float(widths@u)
    need(raw_area>0 and unfolded_area>0,'Nonpositive full-angular inclusive yield')
    transfer=unfolded_area/raw_area
    before_b=background*transfer;cb=np.diag(background_var*transfer**2)
    before_s=u-before_b;cs=covariance_check(cu+cb)
    result=dict(yield_transfer=transfer,raw_area=raw_area,unfolded_area=unfolded_area,
        background_before=before_b,background_before_covariance=cb,signal_before=before_s,signal_before_covariance=cs,
        before_shape=normalize(before_s,cs,widths),truth_shape=normalize(truth,truth_cov,widths),
        inclusive_display=common_inclusive_display(u,cu,u,cu,widths,True),
        background_before_display=common_inclusive_display(before_b,cb,u,cu,widths),after_available=k is not None)
    need(result['truth_shape'] is not None,'Nonpositive same-fold GenGen S0 normalization')
    if result['before_shape'] is not None:
        a=result['before_shape'];t=result['truth_shape'];result['before_over_truth']=divide(a['values'],t['values'],a['covariance'],t['covariance'],positive_denominator=True)
    if k is not None:
        need(np.isfinite(k) and k>0,'Invalid supplied K')
        after_b=before_b*k;after_s=u-after_b;ca=covariance_check(cu+cb*k*k)
        result.update(background_after=after_b,background_after_covariance=cb*k*k,signal_after=after_s,signal_after_covariance=ca,
            after_shape=normalize(after_s,ca,widths),background_after_display=common_inclusive_display(after_b,cb*k*k,u,cu,widths))
        if result['after_shape'] is not None:
            a=result['after_shape'];t=result['truth_shape'];result['after_over_truth']=divide(a['values'],t['values'],a['covariance'],t['covariance'],positive_denominator=True)
            if result['before_shape'] is not None:
                b=result['before_shape'];cross=a['jacobian']@(cu+k*cb)@b['jacobian'].T
                result['after_before_shape_cross_covariance']=cross
                # Propagate the shared primitive U/B inputs before forming covariances.
                # Expanding saved marginal covariances and cross terms loses precision
                # when K is near unity, especially after marginal PSD roundoff cleaning.
                support=(b['values']!=0)&np.isfinite(a['values'])&np.isfinite(b['values'])
                values=np.zeros(len(u));values[support]=a['values'][support]/b['values'][support]
                da=np.zeros(len(u));db=np.zeros(len(u))
                da[support]=1/b['values'][support]
                db[support]=-a['values'][support]/b['values'][support]**2
                ju=da[:,None]*a['jacobian']+db[:,None]*b['jacobian']
                jb=-k*da[:,None]*a['jacobian']-db[:,None]*b['jacobian']
                covariance=covariance_check(ju@cu@ju.T+jb@cb@jb.T)
                result['after_over_before']=(values,covariance,support)
    # This is a deterministic shape-distance diagnostic, never a chi2 or p-value.
    metrics={}
    for stage in ('before','after'):
        item=result.get(stage+'_over_truth')
        if item is None:continue
        y,_,support=item;mask=support.copy();mask[:4]=False;mask[27:]=False
        if mask.any():metrics[stage]=dict(supported_window_bins=int(mask.sum()),rms_ratio_residual=float(np.sqrt(np.mean((y[mask]-1)**2))),max_absolute_ratio_residual=float(np.max(np.abs(y[mask]-1))))
    if set(metrics)=={'before','after'}:
        delta=metrics['after']['rms_ratio_residual']-metrics['before']['rms_ratio_residual']
        metrics['central_value_change']='REDUCED_RMS' if delta<0 else 'INCREASED_RMS' if delta>0 else 'UNCHANGED_RMS'
    result['shape_distance_diagnostic']=metrics
    return result


def truth_background_diagnostic(total,s0,before,after,widths):
    known=np.asarray(total)-np.asarray(s0)
    out=dict(definition='Same-validation particle-level inclusive GenGen minus GenGen S0',
        use='Central-value yield diagnostic only; no independent MC peak/mean fit, no correction assignment, no application to DATA',
        covariance_status='NOT_ASSIGNED_TOTAL_S0_AND_RECO_TRUTH_JOINT_COVARIANCES_UNAVAILABLE',windows={})
    for label,sl in [('full_angular',slice(None)),('AN_bins5_27',slice(4,27))]:
        truth_area=float(widths[sl]@known[sl]);before_area=float(widths[sl]@before[sl])
        out['windows'][label]=dict(known_truth_background_area=truth_area,before_background_area=before_area,
            truth_over_before_background_area=truth_area/before_area if before_area>0 and truth_area>0 else None,
            after_background_area=float(widths[sl]@after[sl])if after is not None else None,
            truth_over_after_background_area=truth_area/float(widths[sl]@after[sl])if after is not None and float(widths[sl]@after[sl])>0 and truth_area>0 else None)
    return out


def pinned_json(path,digest):
    need(sha(path)==digest,'Changed receipt: '+str(path));return load(path)


def verify_source_manifest(source,smoke):
    need(source.get('schema_version')==1,'Unsupported native source schema')
    need(source.get('scope','').startswith('PARTIAL_SMOKE') if smoke else source.get('scope')=='FULL_STATISTICS_RAW_MC','Source scope does not match requested full/smoke mode')
    rows=source.get('records',[]);need(len(rows)==4 and {(x['kind'],x['fold']) for x in rows}=={(k,f)for k in ('RecoReco','GenGen')for f in ('A','B')},'Require raw RecoReco/GenGen A/B')
    for row in rows:
        need(sha(row['file'])==row['sha256'],'Raw nominal ROOT changed')
        proof=pinned_json(row['evidence_file'],row['evidence_sha256'])
        need(proof['status']==('SMOKE_PASS_NO_PUBLICATION' if smoke else 'PASS_SELECTED_NOMINAL'),'Raw merge did not pass requested scope')
        need(proof['kind']==row['kind'] and proof['fold']==row['fold'] and proof['artifact_sha256']==row['sha256'],'Raw source kind/fold/hash differs')
        need(proof['source_files']==row['source_files'] and proof['raw_events']==row['raw_events'],'Raw source exposure differs')
        need(proof['inventory_sha256']==row['source_inventory_sha256'],'Raw inventory binding differs')
        n=2 if smoke else 817
        need(row['source_files']==n,'Smoke requires two real inputs; full mode requires all817')
        sources=proof['provenance']['sources'];need(len(sources)==n and [s['index'] for s in sources]==list(range(n)),'Missing/repeated native source indices')
        need(all(s['fold']==row['fold'] for s in sources),'Source-list fold differs')
        if not smoke:need(row['raw_events']=={'A':49833985,'B':49834015}[row['fold']],'Full physical-fold exposure differs')
    need(len({x['source_inventory_sha256']for x in rows})==1,'RecoReco and GenGen inventories differ')
    for fold in ('A','B'):
        pair=[x for x in rows if x['fold']==fold];need(pair[0]['raw_events']==pair[1]['raw_events'],'RecoReco and GenGen fold exposures differ')
    return {(x['kind'],x['fold']):x for x in rows}


def generator_weight_policy(rawrows):
    auditpath=REPO/'projected/AN_sections_20261201/source_review/mc_inputs.json'
    audit=load(auditpath);entry=audit['known_817_input_evidence'];review=pinned_json(entry['path'],entry['sha256'])
    statement='Run3 stored generator event weights are replaced with unity; cards mark this policy unresolved.'
    need(statement in entry['qualification']and statement in review['qualifications'],'Reviewed generator-weight policy mapping differs')
    inventorypath=REPO/'output/OO_MC_fullchain_merge_20261130_v1/inventory_work/merge_inventory.json'
    need({r['source_inventory_sha256']for r in rawrows.values()}=={sha(inventorypath)},'Generator-policy review does not bind the source inventory')
    inventory=load(inventorypath);cards=[]
    for row in inventory['cards']:
        path=inventorypath.parent/(row['card_id']+'.input')
        need(sha(path)==row['card_sha256'],'Reviewed frozen nominal card changed')
        content=path.read_text()
        need('stored-event-weight policy remains unresolved' in content,'Frozen card generator-policy qualification missing')
        cards.append(dict(card_id=row['card_id'],file=str(path.resolve()),sha256=row['card_sha256'],
            numeric_ReplaceGeneratorWeightsWithUnity_option_present=any(line.split()and line.split()[0]=='ReplaceGeneratorWeightsWithUnity'for line in content.splitlines())))
    return dict(status='UNRESOLVED_PHYSICS_WEIGHTING_POLICY',
        reviewed_behavior='Stored Run3 generator-weight component replaced with unity in the frozen executable; other vertex/activity event weights can remain.',
        descriptive_behavior_label=dict(ReplaceGeneratorWeightsWithUnity=1),
        native_JCard_generator_policy_field='NOT_PERSISTED_IN_REVIEWED_OUTPUTS',
        interpretation='ReplaceGeneratorWeightsWithUnity is a descriptive behavior label, not an asserted native JCard field or numeric option in these frozen source cards.',
        raw_events_are_not_final_weighted_spectrum_qualification=True,final_weighted_spectrum_qualified=False,
        evidence=dict(audit=reference(auditpath),review=dict(path=entry['path'],sha256=entry['sha256']),source_inventory=reference(inventorypath),frozen_cards=cards))


def factor_index(document,scope='data-transfer'):
    if scope=='mc-derived':
        need(document.get('schema_version')==1 and document.get('factor_scope')=='mc-derived' and document.get('status')=='CONDITIONAL_MC_DERIVED_ADJUSTMENT_FACTORS','Not a conditional MC-derived factor document')
    else:need(document.get('factor_scope','data-transfer')=='data-transfer','MC factors cannot be silently transferred as DATA factors')
    out={}
    for row in document['factor_records']:
        key=(row['system'],tuple(row['centrality']),tuple(row['jet_pt_GeV']),int(row['weight']),row['method'],int(row['iteration']))
        if scope=='mc-derived':
            training=row.get('training_fold');validation=row.get('validation_fold')
            need(training in('A','B')and validation in('A','B')and training!=validation,'MC factor requires opposite physical folds')
            need(row.get('origin')=='MC_RAW_UNFOLDED_PEAK_OR_MEAN_FIT','MC factor origin differs')
            key+=(training,validation)
        need(key not in out,'Duplicate factor record');out[key]=row
    return out


def factor_decision(row,scope='data-transfer'):
    label='DATA'if scope=='data-transfer'else'MC_DERIVED'
    if row is None:return None,'MISSING_'+label+'_K'
    status=row.get('status','').upper();need(status in('WARNING','UNDEFINED'),'Only explicit conditional WARNING or UNDEFINED factor status is accepted')
    if status=='UNDEFINED' or row.get('K') is None:return None,'UNDEFINED_'+label+'_K'
    need(2. in row.get('track_thresholds_GeV',[]),'Factor does not cover the requested threshold2')
    k=row['K'];need(isinstance(k,(int,float)) and not isinstance(k,bool) and np.isfinite(k) and k>0,'Nonfinite/nonpositive K')
    return float(k),'CONDITIONAL_'+label+'_WARNING_K'


def verify_mc_factor_bindings(document,projection_path,unfolding_path,smoke):
    need(document.get('projection_report_sha256')==sha(projection_path),'MC factors use a different projection report')
    rows=document.get('unfolding_reports',[])
    need(len(rows)==3 and {r.get('threshold')for r in rows}=={2.,2.5,3.},'MC factors require all three track-threshold unfolding receipts')
    selected=False
    for row in rows:
        receipt=pinned_json(row['path'],row['sha256'])
        need(receipt['status']=='COMPLETE_RECEIPT_BOUND_INCLUSIVE_MC_UNFOLDING' and receipt['covariance_mode']=='threshold-resolved','MC factor scan is not completed threshold-resolved unfolding')
        need(receipt['projection_report_sha256']==sha(projection_path),'MC factor scan uses different projections')
        need(receipt['scope']==('PARTIAL_SMOKE'if smoke else'FULL_STATISTICS_INCLUSIVE_UNFOLDING_ONLY'),'MC factor scan scope differs')
        need(receipt['jobs']and all(j['threshold']==row['threshold']for j in receipt['jobs']),'MC factor scan threshold differs')
        for job in receipt['jobs']:
            need(sha(job['output'])==job['sha256'] and sha(job['verified_receipt'])==job['verified_receipt_sha256'],'MC factor scan ROOT/receipt changed')
        if row['threshold']==2.:selected=Path(row['path']).resolve()==Path(unfolding_path).resolve()and row['sha256']==sha(unfolding_path)
    need(selected,'Selected T2 unfolding must equal the MC factor derivation T2 receipt')


def get(f,path):
    obj=f.Get(path);need(bool(obj),'Missing '+f.GetName()+':'+path);return obj


def text(f,path):
    obj=get(f,path)
    return str(obj.GetString()) if obj.InheritsFrom('TObjString') else str(obj.GetTitle())


def card(f,name):
    v=get(f,'JCard/'+name);return [float(v.GetMatrixArray()[i])for i in range(v.GetNrows())]


def scalar(f,name):
    v=card(f,name);need(len(v)==1,'Nonscalar card '+name);return v[0]


def nominal_guards(f,kind,fold,power,scope,source):
    need(text(f,'PhysicalEventFold')==fold and text(f,'ProjectionScope')==scope,'Projected physical fold/scope differs')
    need(text(f,'ProjectionInputSHA256')==source['sha256'] and get(f,'RawSourceEvents').GetVal()==source['raw_events'],'Projected raw source/exposure differs')
    for key,want in dict(DataType=10,McCorrelationType=0 if kind=='RecoReco'else 3,BackgroundMethods=7 if kind=='RecoReco'else 0,DisableTrackPairEfficiencyCorrection=0 if kind=='RecoReco'else 1,JetRadius=.4,JetAxis=1,JetType=1,Run3JetID=1,Run3JEC=1,JetUncertainty=0,Run3TrackSelection=0,TrackEfficiencyVariation=0,MinPairTrackPt=2,SubeventCut=2,MinTrackPtCut=.5,TrackEtaCut=2.4,MaxTrackPtCut=500,MaxTrackPtRelativeError=.1,VertexMaxDistance=3).items():
        need(np.isclose(scalar(f,key),want,rtol=0,atol=1.e-5),'Non-nominal projected card '+key)
    need(card(f,'WeightExponent')==[float(power)] and text(f,'JCard/Run3TrackSelectionString')=='Nominal','Projected power/track selection differs')


def vector(h):return np.array([h.GetBinContent(i)for i in range(1,h.GetNbinsX()+1)])
def edges(h):return np.array([h.GetBinLowEdge(i)for i in range(1,h.GetNbinsX()+2)])
def errors(h):return np.array([h.GetBinError(i)for i in range(1,h.GetNbinsX()+1)])
def same_axis(left,right):return len(left)==len(right)and np.allclose(left,right,rtol=0,atol=1.e-12)
def matrix(obj,n):
    if obj.InheritsFrom('TH2'):return np.array([[obj.GetBinContent(i+1,j+1)for j in range(n)]for i in range(n)])
    need(obj.GetNrows()==n and obj.GetNcols()==n,'Covariance matrix size differs')
    return np.array([[obj(i,j)for j in range(n)]for i in range(n)])


def write_hist(ROOT,d,name,y,axis,cov=None):
    d.cd();h=ROOT.TH1D(name,'',len(y),array('d',axis));h.SetDirectory(0)
    for i,value in enumerate(y):h.SetBinContent(i+1,float(value));h.SetBinError(i+1,float(np.sqrt(max(0.,cov[i,i])))if cov is not None else 0.)
    h.Write()
    if cov is not None:
        c=ROOT.TMatrixD(len(y),len(y))
        for i in range(len(y)):
            for j in range(len(y)):c[i][j]=float(cov[i,j])
        c.Write(name+'_covariance')


def mkdir(f,path):
    d=f
    for name in path.split('/'):d=d.GetDirectory(name)or d.mkdir(name)
    return d


def validate_product(ROOT,path,records,study_status):
    product=ROOT.TFile.Open(str(path),'READ')
    need(product and not product.IsZombie() and not product.TestBit(ROOT.TFile.kRecovered),'Unreadable saved MC diagnostic')
    checked_histograms=0
    try:
        need(text(product,'StudyStatus')==study_status,'Saved diagnostic status differs')
        for row in records:
            d=get(product,row['directory']);u=get(d,'inclusive_native');axis=edges(u);widths=np.diff(axis)
            need(np.allclose(vector(u),vector(get(d,'background_before_native'))+vector(get(d,'signal_before_native')),rtol=1.e-12,atol=max(np.max(np.abs(vector(u))),1.e-30)*1.e-12),'Saved before decomposition differs')
            if row['after_available']:
                need(np.allclose(vector(u),vector(get(d,'background_after_native'))+vector(get(d,'signal_after_native')),rtol=1.e-12,atol=max(np.max(np.abs(vector(u))),1.e-30)*1.e-12),'Saved after decomposition differs')
                need(np.isclose(get(d,'K').GetVal(),row['K'],rtol=0,atol=0),'Saved K differs')
            else:
                need(not d.Get('K') and not d.Get('background_after_native') and not d.Get('signal_after_native'),'Undefined K created after objects')
            for key in d.GetListOfKeys():
                obj=d.Get(key.GetName())
                if not obj.InheritsFrom('TH1D') or key.GetName().endswith('_support'):continue
                y=vector(obj);cov=covariance_check(matrix(get(d,key.GetName()+'_covariance'),len(y)))
                need(np.isfinite(y).all() and np.allclose(errors(obj)**2,np.diag(cov),rtol=1.e-7,atol=max(np.max(np.abs(cov)),1.e-30)*1.e-10),'Saved histogram errors/covariance differ')
                if key.GetName().endswith('_shape'):need(abs(float(widths[4:27]@y[4:27])-1)<1.e-10,'Saved normalized shape area differs')
                checked_histograms+=1
        return dict(status='PASS_ROOT_READBACK',records=len(records),histograms_and_covariances=checked_histograms,undefined_K_has_no_after_objects=True)
    finally:product.Close()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--projection-report',type=Path)
    parser.add_argument('--unfolding-report',type=Path)
    factor_args=parser.add_mutually_exclusive_group()
    factor_args.add_argument('--data-factors',type=Path,help='DATA-transfer compatibility option; use only with --factor-scope data-transfer')
    factor_args.add_argument('--factors',type=Path,help='Explicit DATA-transfer or receipt-bound MC-derived factors')
    parser.add_argument('--factor-scope',choices=['data-transfer','mc-derived'],default='data-transfer')
    parser.add_argument('--output',type=Path)
    parser.add_argument('--figure-dir',type=Path)
    parser.add_argument('--iterations',type=int,nargs='+',default=[5])
    parser.add_argument('--smoke',action='store_true')
    parser.add_argument('--self-test',action='store_true')
    args=parser.parse_args()
    if args.self_test:self_test();return
    need(not args.data_factors or args.factor_scope=='data-transfer','--data-factors cannot be used for MC-derived factors')
    factors_path=args.factors or args.data_factors
    need(all((args.projection_report,args.unfolding_report,factors_path,args.output)),'Projection/unfolding reports, explicit factors and fresh output are required')
    data_transfer=args.factor_scope=='data-transfer'
    study_status='CONDITIONAL_MC_TEST_OF_TRANSFERRED_DATA_K'if data_transfer else'CONDITIONAL_MC_TEST_OF_MC_DERIVED_K'
    factor_origin='DATA n1 peak-shift diagnostic averaged across2/2.5/3GeV and shared withn2; fixed transfer into MC, not an MC-derived fit'if data_transfer else'Separate same-validation MC raw/unfolded peak-or-mean fit; n1 shift shared withn2 and averaged thresholds remains a conditional proxy'
    pdf_prefix='MCBackgroundAdjustment'if data_transfer else'MCDerivedK_BackgroundAdjustment'
    need(not args.output.exists(),'Use a fresh output directory')
    if args.smoke:
        need(args.output.resolve().is_relative_to(Path('/tmp')),'Partial smoke artifacts must remain below /tmp')
        need(args.figure_dir is None or args.figure_dir.resolve().is_relative_to(Path('/tmp')),'Partial smoke figures cannot be published')
    need(5 in args.iterations and set(args.iterations).issubset({4,5,6}) and len(set(args.iterations))==len(args.iterations),'Use workingN5 with optional4/6, without duplicates')
    projection=load(args.projection_report);unfolding=load(args.unfolding_report)
    need(projection['status']=='COMPLETE_NATIVE_MC_PROJECTION_CORRECTIONS_PENDING','Projection incomplete')
    sourcepath=args.projection_report.parent/'source_manifest.json';source=pinned_json(sourcepath,projection['source_manifest_sha256']);rawrows=verify_source_manifest(source,args.smoke)
    generator_policy=generator_weight_policy(rawrows)
    need(unfolding['status']=='COMPLETE_RECEIPT_BOUND_INCLUSIVE_MC_UNFOLDING','Inclusive unfolding incomplete')
    need(unfolding['projection_report_sha256']==sha(args.projection_report),'Unfolding bound to different projections')
    need(unfolding['covariance_mode']=='threshold-resolved','Use explicitly threshold-resolved cumulative-slice covariance')
    need(unfolding['scope']=='PARTIAL_SMOKE' if args.smoke else unfolding['scope']=='FULL_STATISTICS_INCLUSIVE_UNFOLDING_ONLY','Unfolding full/smoke scope differs')
    products={}
    for row in projection['products']:
        key=(row['kind'],row['fold'],row['power']);need(key not in products,'Duplicate projection product')
        need(sha(row['file'])==row['sha256'],'Projected ROOT changed');raw=rawrows[(row['kind'],row['fold'])]
        need(row['source_files']==raw['source_files'] and row['raw_events']==raw['raw_events'],'Projection exposure differs');products[key]=row
    factors_document=load(factors_path);factors=factor_index(factors_document,args.factor_scope)
    if not data_transfer:verify_mc_factor_bindings(factors_document,args.projection_report,args.unfolding_report,args.smoke)
    jobs=[j for j in unfolding['jobs']if j['system']=='OO' and j['threshold']==2 and j['power']in(1,2)]
    keys={(tuple(j['centrality']),j['power'],j['training_fold'],j['validation_fold'])for j in jobs}
    need(len(keys)==len(jobs),'Duplicate unfolding channel')
    if not args.smoke:need(keys=={(c,p,t,v)for c in CENTRALITIES for p in(1,2)for t,v in(('A','B'),('B','A'))},'Full mode requires all12 reciprocal centrality/power channels')
    need(jobs,'No matching OO threshold2 unfolding channels')
    import ROOT
    ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
    opened={}
    def root(path):
        key=str(Path(path).resolve())
        if key not in opened:
            f=ROOT.TFile.Open(key,'READ');need(f and not f.IsZombie() and not f.TestBit(ROOT.TFile.kRecovered),'Unreadable ROOT input '+key);opened[key]=f
        return opened[key]
    args.output.mkdir(parents=True);partial=args.output/'background_validation.root.partial';out=ROOT.TFile(str(partial),'CREATE');need(out and not out.IsZombie(),'Cannot create MC validation ROOT')
    records=[];max_identity=0.
    try:
        for job in jobs:
            cent=tuple(job['centrality']);power=job['power'];train=job['training_fold'];fold=job['validation_fold']
            need(train in('A','B')and fold in('A','B')and train!=fold,'Require opposite physical folds')
            measured=products[('RecoReco',fold,power)];particle=products[('GenGen',fold,power)]
            need(sha(job['output'])==job['sha256'] and sha(job['verified_receipt'])==job['verified_receipt_sha256'],'Unfolding ROOT/verified receipt changed')
            rr=root(measured['file']);gg=root(particle['file']);uf=root(job['output']);proof=root(job['verified_receipt'])
            for kind,f,row in(('RecoReco',rr,measured),('GenGen',gg,particle)):nominal_guards(f,kind,fold,power,source['scope'],rawrows[(kind,fold)])
            for name,want in {'ReceiptType':'VERIFIED_NATIVE_MC_UNFOLDING_INPUTS_V1','MeasuredSHA256':measured['sha256'],'MeasuredFold':fold,'ResponseFold':train,'ProjectionScope':source['scope'],'ProjectionReportSHA256':sha(args.projection_report),'ProjectionSourceManifestSHA256':projection['source_manifest_sha256'],'RawMCInventorySHA256':rawrows[('RecoReco',fold)]['source_inventory_sha256'],'ResponseManifestSHA256':unfolding['response_manifest_sha256']}.items():need(text(proof,name)==want,'Verified receipt mismatch '+name)
            need(sha(text(proof,'ResponsePath'))==text(proof,'ResponseSHA256'),'Training response bytes changed')
            need(text(rr,'JCard/Run3TrackPairCorrectionFileString')==text(proof,'NominalPairCorrectionFile'),'Fixed nominal pair path differs')
            for name,want in {'ResponseTrainingFold':train,'VerifiedMeasuredSHA256':measured['sha256'],'VerifiedResponseSHA256':text(proof,'ResponseSHA256'),'VerifiedInputReceiptSHA256':job['verified_receipt_sha256'],'MeasuredCovarianceMode':'threshold-resolved'}.items():need(text(uf,name)==want,'Unfolding metadata mismatch '+name)
            need(np.allclose([get(uf,'CentralityLow').GetVal(),get(uf,'CentralityHigh').GetVal()],cent) and get(uf,'EnergyPower').GetVal()==power and get(uf,'TrackThreshold').GetVal()==2,'Unfolding channel metadata differs')
            c=card(rr,'CentralityBinEdges').index(float(cent[0]));t=card(rr,'TrackPtBinEdgesEEC').index(2.)
            need(card(gg,'CentralityBinEdges')==card(rr,'CentralityBinEdges')and card(gg,'JetPtBinEdgesEEC')==card(rr,'JetPtBinEdgesEEC'),'RecoReco/GenGen native layouts differ')
            for iteration in sorted(args.iterations):
                need(job['iterations'][0]<=iteration<=job['iterations'][1],'Requested iteration absent from unfolded study')
                for lo,hi in JETS:
                    j=card(rr,'JetPtBinEdgesEEC').index(float(lo));stem=f'_C{c}T{t}J{j}'
                    def component(name):return get(rr,f'energyEnergyCorrelator/{name}/energyEnergyCorrelator{name}'+stem)
                    raw=component('SignalConePair');truth=get(gg,'energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair'+stem+'S0');truth_total=get(gg,'energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair'+stem)
                    uh=get(uf,f'N{iteration}/unfoldedDensity_J{lo}_{hi}');axis=edges(uh);widths=np.diff(axis);n=len(widths)
                    need(n==32 and uh.FindBin(.008)==5 and uh.FindBin(.39)==27,'Unexpected angular normalization bins')
                    need(same_axis(edges(raw),axis)and same_axis(edges(truth),axis)and same_axis(edges(truth_total),axis),'Native angular axes differ beyond1e-12 (no rebinning is permitted)')
                    u=vector(uh);cu=covariance_check(matrix(get(uf,f'N{iteration}/unfoldedCovarianceDensity_J{lo}_{hi}'),n));need(np.allclose(errors(uh)**2,np.diag(cu),rtol=1.e-7,atol=max(np.max(np.abs(cu)),1.e-30)*1.e-10),'Unfolded errors/covariance differ')
                    ct=covariance_check(matrix(get(gg,f'particleSignalCovarianceDensity/particleSignalCovarianceDensity_C{c}T{t}J{j}S0'),n));need(np.allclose(ct,np.diag(errors(truth)**2),rtol=1.e-10,atol=max(np.max(np.abs(ct)),1.e-30)*1.e-12),'S0 reference must use its own per-pair diagonal, not inclusive covariance')
                    for method,cone,cross in(('mixed','Mixed','MixedMixed'),('perpendicular','Perpendicular','PerpendicularPerpendicular')):
                        names=(f'Signal{cone}ConePair',f'SignalSecond{cone}ConePair',f'{cone}ConePair',f'{cross}ConePair');parts=[component(x)for x in names];coeff=np.array([.5,.5,1.,-1.])
                        need(all(same_axis(edges(h),axis)for h in parts),'Background angular bins differ beyond1e-12')
                        b=sum(a*vector(h)for a,h in zip(coeff,parts));vb=sum(a*a*errors(h)**2 for a,h in zip(coeff,parts))
                        factor_key=('OO',cent,(lo,hi),power,method,iteration)+(()if data_transfer else(train,fold))
                        factor=factors.get(factor_key);k,kstatus=factor_decision(factor,args.factor_scope)
                        result=assess(u,cu,vector(raw),b,vb,vector(truth),ct,widths,k)
                        group=f'OO_C{cent[0]}-{cent[1]}_n{power}/train{train}_validate{fold}/N{iteration}/{method}/J{lo}_{hi}';d=mkdir(out,group)
                        for name,y,cov in [('inclusive_native',u,cu),('background_raw_native',b,np.diag(vb)),('truth_S0_native',vector(truth),ct),('background_before_native',result['background_before'],result['background_before_covariance']),('signal_before_native',result['signal_before'],result['signal_before_covariance'])]:write_hist(ROOT,d,name,y,axis,cov)
                        for name,key in [('inclusive_display','inclusive_display'),('background_before_display','background_before_display'),('signal_before_shape','before_shape'),('truth_S0_shape','truth_shape')]:
                            item=result[key]
                            if item is not None:write_hist(ROOT,d,name,item['values'],axis,item['covariance'])
                        if k is not None:
                            for name,key,ckey in [('background_after_native','background_after','background_after_covariance'),('signal_after_native','signal_after','signal_after_covariance')]:write_hist(ROOT,d,name,result[key],axis,result[ckey])
                            for name,key in [('background_after_display','background_after_display'),('signal_after_shape','after_shape')]:
                                item=result[key]
                                if item is not None:write_hist(ROOT,d,name,item['values'],axis,item['covariance'])
                        for name in('before_over_truth','after_over_truth','after_over_before'):
                            if name in result:
                                y,cov,support=result[name];write_hist(ROOT,d,name,y,axis,cov);write_hist(ROOT,d,name+'_support',support.astype(float),axis)
                        identity=float(np.max(np.abs(u-result['background_before']-result['signal_before']))/max(np.max(np.abs(u)),1.e-30));max_identity=max(max_identity,identity);need(identity<1.e-12,'U=Bbefore+Sbefore identity failed')
                        if k is not None:need(np.allclose(u,result['background_after']+result['signal_after'],rtol=1.e-12,atol=max(np.max(np.abs(u)),1.e-30)*1.e-12),'U=Bafter+Safter identity failed')
                        record=dict(directory=group,centrality=list(cent),power=power,threshold=2,training_fold=train,validation_fold=fold,jet=[lo,hi],iteration=iteration,method=method,K=k,K_status=kstatus,factor_scope=args.factor_scope,factor_record=factor,factor_origin=factor_origin,raw_events=measured['raw_events'],source_files=measured['source_files'],measured_projection=measured['file'],measured_projection_sha256=measured['sha256'],particle_projection=particle['file'],particle_projection_sha256=particle['sha256'],unfolding_output=job['output'],unfolding_sha256=job['sha256'],measured_jet_count=float(get(rr,f'exposures/jetCount_C{c}J{j}').GetVal()),particle_jet_count=float(get(gg,f'exposures/jetCount_C{c}J{j}').GetVal()),jet_exposure_use='Recorded only: independently unit-area signal/truth; no reco/gen jet-count rescaling',generator_weight_policy=generator_policy,nominal_pair_path=text(rr,'JCard/Run3TrackPairCorrectionFileString'),max_native_unfolded_edge_absolute_difference=float(max(np.max(np.abs(edges(raw)-axis)),np.max(np.abs(edges(truth)-axis)))),after_available=k is not None,before_shape_available=result['before_shape']is not None,after_shape_available=k is not None and result['after_shape']is not None,unfolded_over_raw_full_angular_yield=result['yield_transfer'],raw_full_angular_area=result['raw_area'],unfolded_full_angular_area=result['unfolded_area'],shape_distance_diagnostic=result['shape_distance_diagnostic'],particle_truth_background_diagnostic=truth_background_diagnostic(vector(truth_total),vector(truth),result['background_before'],result.get('background_after'),widths),independent_MC_peak_matching_method_evaluated=not data_transfer,pair_map_independence=text(rr,'PairMapIndependence'),background_shape_policy=text(rr,'BackgroundShapePolicy'),truth_covariance_policy=text(gg,'ParticleSignalCovariancePolicy'),covariance_scope=COVARIANCE_SCOPE,final_full_chain_qualified=False,residual_nonclosure_assigned=False)
                        d.cd();ROOT.TObjString(json.dumps(record,allow_nan=False)).Write('metadata_json');ROOT.TParameter(int)('after_available',int(record['after_available'])).Write();ROOT.TParameter(int)('before_shape_available',int(record['before_shape_available'])).Write();ROOT.TParameter(int)('after_shape_available',int(record['after_shape_available'])).Write();ROOT.TParameter('double')('K',k).Write() if k is not None else None
                        records.append(record)
        report=dict(status=study_status,factor_scope=args.factor_scope,factor_origin=factor_origin,generator_weight_policy=generator_policy,scope=source['scope'],study_kind='DATA_K_TRANSFERRED_TO_MC'if data_transfer else'CONDITIONAL_MC_DERIVED_K_PROCEDURE_TEST',independent_MC_peak_matching_method_evaluated=not data_transfer,AN146_method_validation_status='PENDING_SEPARATE_MC_DERIVED_PEAK_OR_MEAN_FIT'if data_transfer else'CONDITIONAL_MC_DERIVED_PROCEDURE_TEST_NOT_FINAL_QUALIFICATION',full_statistics=not args.smoke,working_iteration=5,iterations=sorted(args.iterations),track_threshold=2,powers=sorted({r['power']for r in records}),records=records,factors=reference(factors_path),projection_report=reference(args.projection_report),unfolding_report=reference(args.unfolding_report),source_manifest=reference(sourcepath),implementation_sha256={str(Path(__file__).resolve()):sha(__file__),str(Path(__file__).with_name('drawANMCBackgroundValidation.C').resolve()):sha(Path(__file__).with_name('drawANMCBackgroundValidation.C'))},angular_axis_comparison=dict(absolute_tolerance=1.e-12,relative_tolerance=0.,rebinning_performed=False,reason='Flattened unfolding endpoint subtraction can differ from native edges at floating-point roundoff'),normalization=dict(native_bins=[5,27],requested_DeltaR=[.008,.39],signal='Each signal and S0 truth normalized to own signal area with full Jacobian; negative bins retained',decomposition='U and B share inclusive window denominator; its conditional covariance is propagated',yield_transfer='Bbefore=Braw*(full-angular U area / full-angular raw-inclusive area), fixed; Bafter=K*Bbefore only for numeric conditional WARNING K in the explicit factor scope'),covariance_scope=COVARIANCE_SCOPE,formal_chi2_computed=False,final_full_chain_qualified=False,residual_nonclosure_assigned=False,validation=dict(max_U_B_S_relative_residual=max_identity,records=len(records),defined_after_records=sum(r['after_available']for r in records),missing_after_records=sum(not r['after_available']for r in records)),limitations=[('DATA-derived K is transferred to MC as a conditional WARNING diagnostic; MC closure improvement is not factor qualification or an independent MC-derived adjustment-method validation. DATA and MC jet spectra can differ.'if data_transfer else'MC-derived K is a separate conditional raw/unfolded-fit procedure test. Threshold averaging and n1-derived shifts shared withn2 remain unvalidated approximations; no final correction or uncertainty is assigned.'),'Frozen OO Run3 generator-weight component is replaced with unity and its physics policy remains unresolved. The99.668M raw-event exposure does not qualify a final weighted spectrum.','Pair map A training/B holdout asymmetry is retained; mixed donors may be shared across both folds.','Unsupported K remains missing, never unity. A pre-K control is not a frozen nominal correction.','Residual-shape distances are descriptive central-value diagnostics without formal significance.',('A faithful AN146 procedure test must independently derive analogous K from MC raw/unfolded peak or mean fits; it remains unevaluated.'if data_transfer else'MC fit-quality and unfolding/GenGen comparisons remain conditional on missing joint covariances; no automatic AN146 final qualification.')])
        out.cd();ROOT.TObjString(json.dumps(report,allow_nan=False)).Write('metadata_json');ROOT.TNamed('StudyStatus',report['status']).Write();ROOT.TNamed('FactorScope',args.factor_scope).Write();ROOT.TNamed('CovarianceScope',COVARIANCE_SCOPE).Write();ROOT.TNamed('Scope',source['scope']).Write();out.Close()
        report['validation']['ROOT_readback']=validate_product(ROOT,partial,records,study_status)
        final=args.output/'background_validation.root';need(not final.exists(),'Output exists');partial.rename(final);report['ROOT_product']=reference(final)
        dump(args.output/'report.json',report)
        with (args.output/'coverage.csv').open('w')as stream:
            keys=['centrality','power','training_fold','validation_fold','jet','iteration','method','K','K_status','after_available','before_shape_available','after_shape_available','unfolded_over_raw_full_angular_yield'];writer=csv.DictWriter(stream,fieldnames=keys,extrasaction='ignore');writer.writeheader();writer.writerows(records)
        if args.figure_dir:
            need(not args.figure_dir.exists(),'Use a fresh figure directory');args.figure_dir.mkdir(parents=True)
            canvas=args.output/'canvases.root';macro=Path(__file__).with_name('drawANMCBackgroundValidation.C');log=args.output/'draw.log';arguments=[str(final.resolve()),str(args.figure_dir.resolve()),str(canvas.resolve())]
            cmd=['bash',str(REPO/'validation/run3Workflow/runRootMacro.sh'),str(macro),'drawANMCBackgroundValidation',json.dumps(arguments),str(canvas.resolve()),str(log.resolve()),str(REPO)]
            subprocess.run(cmd,cwd=REPO,check=True)
            channels=sorted({(tuple(r['centrality']),r['power'],r['training_fold'],r['validation_fold'])for r in records})
            pdfs=[args.figure_dir/f'{pdf_prefix}_OO_C{c[0]}-{c[1]}_n{p}_train{t}_validate{v}.pdf'for c,p,t,v in channels]
            need(all(path.is_file()and path.stat().st_size>0 for path in pdfs),'Expected MC diagnostic PDF missing')
            report['rendering']=dict(status='COMPLETE_CONDITIONAL_DIAGNOSTIC_RENDERING',canvas_archive=reference(canvas),PDFs=[reference(path)for path in pdfs],PDF_count=len(pdfs),partial_artifacts_only_below_tmp=args.smoke)
            dump(args.output/'report.json',report)
        print(json.dumps(dict(status=report['status'],scope=source['scope'],records=len(records),defined_after=report['validation']['defined_after_records'],undefined_after=report['validation']['missing_after_records'],root=str(final)),indent=2))
    finally:
        if out.IsOpen():out.Close()
        for f in opened.values():f.Close()


def self_test():
    checks=[]
    def checked(ok,label):need(ok,label);checks.append(label)
    def rejected(call,label):
        try:call()
        except ValueError:checks.append(label);return
        raise AssertionError(label)
    widths=np.full(32,.02);x=np.arange(32);truth=4+np.sin(x*.2);raw=truth+2;u=raw*.9;cu=np.diag(.1+truth*.01);b=np.full(32,1.5);vb=np.full(32,.04);ct=np.diag(truth*.02)
    result=assess(u,cu,raw,b,vb,truth,ct,widths,1.)
    checked(np.allclose(result['after_over_before'][0],1)and np.max(np.abs(result['after_over_before'][1]))<1.e-12,'Identical before/after gives zero conditional ratio variance')
    n=result['before_shape'];weights=np.zeros(32);weights[4:27]=widths[4:27];numeric=np.zeros((32,32));native=result['signal_before']
    for i in range(32):
        step=1.e-5;up=native.copy();down=native.copy();up[i]+=step;down[i]-=step;numeric[:,i]=(up/(weights@up)-down/(weights@down))/(2*step)
    checked(np.allclose(numeric,n['jacobian'],rtol=1.e-8,atol=1.e-9),'Normalization Jacobian agrees with finite differences')
    k=1.17;r=assess(u,cu,raw,b,vb,truth,ct,widths,k);before=r['before_shape'];after=r['after_shape'];ratio=after['values']/before['values'];da=np.diag(1/before['values']);db=np.diag(-after['values']/before['values']**2)
    ju=da@after['jacobian']+db@before['jacobian'];jb=-k*da@after['jacobian']-db@before['jacobian'];expected=ju@cu@ju.T+jb@r['background_before_covariance']@jb.T
    checked(np.allclose(r['after_over_before'][1],expected,rtol=2.e-8,atol=1.e-13),'Before/after ratio covariance agrees with joint U/background Jacobian')
    checked(np.allclose(r['after_over_before'][0],ratio),'Before/after ratio central values agree')
    display=r['background_before_display'];cb=r['background_before_covariance'];area=float(weights@u);ju=-np.outer(r['background_before'],weights)/area**2;expected=cb/area**2+ju@cu@ju.T
    checked(np.allclose(display['covariance'],expected,rtol=1.e-10,atol=1.e-13),'Common inclusive denominator covariance is propagated')
    checked(abs(float(weights@r['truth_shape']['values'])-1)<1.e-12 and abs(float(weights@r['before_shape']['values'])-1)<1.e-12,'Signal and S0 use independent unit areas')
    diagnostic=truth_background_diagnostic(truth+2,truth,b,b*1.2,widths)
    checked(np.isclose(diagnostic['windows']['full_angular']['truth_over_before_background_area'],4/3)and diagnostic['covariance_status'].startswith('NOT_ASSIGNED'),'Known particle-background yield diagnostic remains central-value only')
    checked(abs(r['yield_transfer']-float(widths@u)/float(widths@raw))<1.e-14,'Yield transfer uses the full native angular range')
    missing=assess(u,cu,raw,b,vb,truth,ct,widths,None)
    checked(not missing['after_available']and 'signal_after'not in missing,'Undefined K leaves after signal absent')
    checked(factor_decision(None)==(None,'MISSING_DATA_K'),'Missing factor remains missing')
    checked(factor_decision(dict(status='UNDEFINED',K=None))[0]is None,'Undefined factor remains missing')
    checked(factor_decision(dict(status='WARNING',K=1.1,track_thresholds_GeV=[2.,2.5,3.]))[0]==1.1,'Numeric WARNING K accepted conditionally')
    rejected(lambda:factor_decision(dict(status='EVALUATED',K=1.,track_thresholds_GeV=[2.])),'K status cannot be silently promoted')
    rejected(lambda:factor_decision(dict(status='WARNING',K=1.,track_thresholds_GeV=[2.5,3.])),'K must cover the requested track threshold')
    rejected(lambda:factor_decision(dict(status='WARNING',K=True,track_thresholds_GeV=[2.])),'Boolean K is rejected')
    mcrow=dict(system='OO',centrality=[0,30],jet_pt_GeV=[40,80],weight=1,method='mixed',iteration=5,K=1.1,status='WARNING',track_thresholds_GeV=[2.,2.5,3.],origin='MC_RAW_UNFOLDED_PEAK_OR_MEAN_FIT',training_fold='A',validation_fold='B')
    mcdoc=dict(schema_version=1,factor_scope='mc-derived',status='CONDITIONAL_MC_DERIVED_ADJUSTMENT_FACTORS',factor_records=[mcrow,dict(mcrow,training_fold='B',validation_fold='A')])
    checked(len(factor_index(mcdoc,'mc-derived'))==2,'MC factor primary key preserves opposite fold directions')
    rejected(lambda:factor_index(mcdoc,'data-transfer'),'MC factors cannot be silently used as DATA transfer')
    rejected(lambda:factor_index(dict(mcdoc,factor_records=[dict(mcrow,validation_fold='A')]),'mc-derived'),'Same-fold MC factors are rejected')
    rejected(lambda:factor_decision(dict(status='EVALUATED',K=None)),'Invalid status is rejected even when K is missing')
    rejected(lambda:covariance_check(np.diag([-1.,1.])),'Material indefinite covariance is rejected')
    signed=truth.copy();signed[0]=-1;normalized=normalize(signed,ct,widths)
    checked(normalized['values'][0]<0,'Signed signal bins are retained')
    checked(normalize(-truth,ct,widths)is None,'Nonpositive signal area has no normalized shape')
    denominator=truth.copy();denominator[5]=0;_,cov,support=divide(truth,denominator,ct,ct,positive_denominator=True)
    checked(not support[5]and not np.any(cov[5]),'Unsupported truth-ratio bins are masked')
    rejected(lambda:verify_source_manifest(dict(schema_version=1,scope='FULL_STATISTICS_RAW_MC',records=[]),False),'Incomplete native source coverage is rejected')
    print(json.dumps(dict(status='PASS_SOFTWARE_ONLY',physics_inputs_evaluated=False,checks=checks,check_count=len(checks),physics_pdf_count=0),indent=2))


if __name__=='__main__':main()
