#!/usr/bin/env python3
"""Independent conditional AN146 factors from native OO MC, never DATA aliases.

Require three verified unfolding reports (T2/2.5/3), each with all12 reciprocal
centrality/power channels. Full mode verifies817-source raw/response chains.
--allow-partial accepts real two-source controls and writes only below /tmp.
No PDFs, frozen iteration, evaluated correction or nonclosure assignment.
"""
from __future__ import annotations
import argparse,json
from pathlib import Path
import numpy as np
import ROOT
from deriveRun3BackgroundInputs import (JET_BINS,METHODS,arrays,finite,histogram,
    integral,peak_fit,polynomial,save_fit)
from deriveRun3UnfoldedBackgroundFactors import THRESHOLDS,factors,infer_shift
from prepareANFullchainUnfolding import load,need,pinned,projection_inputs,sha,verify_responses
from produceANMCBackgroundValidation import (card,edges,get,matrix,nominal_guards,
    same_axis,text,verify_source_manifest,generator_weight_policy)

CENTRALITIES=((0,30),(30,50),(50,90))
ORIGIN='MC_RAW_UNFOLDED_PEAK_OR_MEAN_FIT'
CAVEATS=[
 'Conditional MC-derived diagnostic; no frozen iteration or evaluated correction.',
 'The n1 peak shift averaged across track thresholds2/2.5/3 is shared withn2; deriving this proxy does not validate it.',
 'Within-jet inclusive covariance is used; shared raw/U, cross-jet, cross-cut, pairing, donor-reuse and response-statistics covariances remain unavailable.',
 'Quadratic quality failures remain WARNING; unsupported/ambiguous inverses remain UNDEFINED, never unity.',
 'A is pair-map training and B holdout; opposite response folds do not remove this asymmetry.',
 'MC factor derivation does not establish full-chain closure, closure improvement, a DATA correction, or residual nonclosure uncertainty.',
 'Frozen Run3 executable replaces the stored generator event-weight component with unity; cards mark this policy unresolved. Final weighted-spectrum qualification remains false.']


def reference(path):
    path=Path(path).resolve()
    return dict(path=str(path),sha256=sha(str(path)))


def interval(values,low,high):
    found=[i for i in range(len(values)-1)if abs(values[i]-low)<1.e-6 and abs(values[i+1]-high)<1.e-6]
    need(len(found)==1,f'Missing/ambiguous native interval {low}..{high}')
    return found[0]


def threshold_index(values,threshold):
    found=[i for i,v in enumerate(values[:-1])if abs(v-threshold)<1.e-6]
    need(len(found)==1,'Missing/ambiguous native track threshold')
    return found[0]


def jet_means(source,c):
    x,y,_,widths=arrays(get(source,f'inclusiveJet/inclusiveJetPt_C{c}'))
    means=[]
    for lo,hi in JET_BINS:
        used=(x>=lo)&(x<hi);counts=y[used]*widths[used]
        need(np.isfinite(counts).all()and sum(counts)>0,f'Missing native jet exposure C{c}/{lo}..{hi}')
        mu=float(sum(x[used]*counts)/sum(counts));need(lo<=mu<hi,'Mean outside jet interval');means.append(mu)
    return means


def peak_calibration(peaks):
    points=[p for p in peaks if p.get('peak_valid')]
    return polynomial([p['mean_jet_pt']for p in points],[p['peak']for p in points],
                      [p['peak_error_available_covariance']for p in points],2)


def raw_calibration(source,c,threshold,out,name):
    """Reuse the DATA peak kernels with native MC indices/exact threshold slice."""
    jets=card(source,'JetPtBinEdgesEEC');t=threshold_index(card(source,'TrackPtBinEdgesEEC'),threshold)
    means=jet_means(source,c);key=f'jetPtUnfoldingCovarianceThresholdResolved/jetPtUnfoldingCovarianceThresholdResolved_C{c}T{t}'
    cov=get(source,key);peaks=[]
    for k,(lo,hi)in enumerate(JET_BINS):
        j=interval(jets,lo,hi);h=histogram(source,'SignalConePair',c,t,j,name+f'_raw_J{k}')
        n=h.GetNbinsX();need(cov.GetNbinsX()==cov.GetNbinsY()==n*(len(jets)-1),'Raw covariance dimensions differ')
        widths=arrays(h)[3];offset=j*n
        block=np.array([[cov.GetBinContent(offset+a+1,offset+b+1)/(widths[a]*widths[b])for b in range(n)]for a in range(n)])
        need(np.isfinite(block).all(),'Nonfinite raw covariance')
        fit=peak_fit(h,block);fit.update(jet_bin=[lo,hi],mean_jet_pt=means[k],native_jet_index=j,covariance_source=key,
            covariance_units='Exact stored cumulative-threshold count slice divided by both angular widths; full normalization Jacobian')
        peaks.append(fit);save_fit(out,name+f'_raw_peak_J{k}',fit);del h
    fit=peak_calibration(peaks);save_fit(out,name+'_raw_peak_vs_mean',fit)
    return dict(threshold_GeV=threshold,native_centrality_index=c,native_track_index=t,peaks=peaks,raw_peak_vs_mean_fit=fit)


def background_trends(source,c,cent,out,name):
    """Same unnormalized total/background polynomial kernel as the DATA study."""
    jets=card(source,'JetPtBinEdgesEEC');t=threshold_index(card(source,'TrackPtBinEdgesEEC'),2.)
    means=jet_means(source,c);result=dict(mean_jet_pt=means,methods={})
    for method,names in METHODS.items():
        ratios,errors,integrals=[],[],[]
        for k,(lo,hi)in enumerate(JET_BINS):
            j=interval(jets,lo,hi);parts=[histogram(source,p,c,t,j,name+f'_{method}_{k}_{i}')for i,p in enumerate(names)]
            inclusive=histogram(source,'SignalConePair',c,t,j,name+f'_I{k}')
            need(all(same_axis(edges(inclusive),edges(h))for h in parts),'Background angular axes differ')
            bg=parts[0].Clone(name+f'_{method}_B{k}');bg.SetDirectory(0);bg.Scale(.5);bg.Add(parts[1],.5);bg.Add(parts[2]);bg.Add(parts[3],-1.)
            a,ae=integral(inclusive);b,be=integral(bg)
            ratios.append(a/b if b>0 else np.nan);errors.append(float(np.hypot(ae/b,a*be/b**2))if b>0 else np.nan)
            integrals.append(dict(jet_bin=[lo,hi],inclusive=a,inclusive_error=ae,background=b,background_error_diagonal_only=be))
            del parts,inclusive,bg
        fit=polynomial(means,ratios,errors,1 if cent==(50,90)else 2)
        save_fit(out,name+f'_{method}_inclusive_over_background',fit)
        result['methods'][method]=dict(mean_jet_pt=means,inclusive_over_background=ratios,
            ratio_error_diagonal_only=errors,integrals=integrals,trend_fit=fit)
    return result


def unfolded_calibration(source,iteration,raw,out,name):
    peaks=[]
    for j,(lo,hi)in enumerate(JET_BINS):
        suffix=f'J{lo:g}_{hi:g}';h=get(source,f'N{iteration}/unfoldedDensity_{suffix}')
        cov=get(source,f'N{iteration}/unfoldedCovarianceDensity_{suffix}')
        fit=peak_fit(h,matrix(cov,h.GetNbinsX()));fit.update(jet_bin=[lo,hi],mean_jet_pt=raw['peaks'][j]['mean_jet_pt'],
            covariance_source=f'N{iteration}/unfoldedCovarianceDensity_{suffix}')
        peaks.append(fit);save_fit(out,name+f'_N{iteration}_unfolded_peak_{suffix}',fit)
    fit=peak_calibration(peaks);save_fit(out,name+f'_N{iteration}_unfolded_peak_vs_mean',fit)
    result=infer_shift(raw['raw_peak_vs_mean_fit'],fit,[p['mean_jet_pt']for p in raw['peaks']])
    result.update(iteration=iteration,peaks=peaks,unfolded_peak_vs_mean_fit=fit)
    return result


def average_track_cuts(components,iteration):
    """Exact DATA three-horizontal-fit mean and nine-point spread prescription."""
    result=dict(iteration=iteration,valid=False,matches=[],factors={},track_cut_average_complete=False)
    if not all(r.get('valid')for r in components):
        result['reason']='At least one nominal-weight track-cut has an invalid peak fit or no unique supported inverse'
        result['track_cut_status']={str(t):dict(valid=r.get('valid',False),reason=r.get('reason'))for t,r in zip(THRESHOLDS,components)}
        return result
    values=[m['relative_pt_shift']for r in components for m in r['matches']]
    nominal=float(np.mean([r['constant_relative_shift']['value']for r in components]));low,high=float(min(values)),float(max(values))
    result.update(valid=True,track_cut_average_complete=True,
        raw_calibration_quality_pass=all(r['raw_calibration_quality_pass']for r in components),
        unfolded_calibration_quality_pass=all(r['unfolded_calibration_quality_pass']for r in components),
        constant_relative_shift=dict(value=nominal,minimum_point=low,maximum_point=high,full_spread_envelope=[low,high],
            symmetric_full_spread=max(abs(low-nominal),abs(high-nominal)),statistical_error=None,cross_track_covariance_available=False,
            definition='Mean of unweighted horizontal fits for three track cuts; envelope of all nine reporting-jet/cut points'),
        track_cut_means={str(t):r['constant_relative_shift']['value']for t,r in zip(THRESHOLDS,components)})
    return result


def read_reports(paths,projection_hash,response_hash,partial,iterations):
    expected={(c,p,t,v)for c in CENTRALITIES for p in(1,2)for t,v in(('A','B'),('B','A'))}
    studies={};refs=[]
    for path in paths:
        report=load(path)
        need(report['status']=='COMPLETE_RECEIPT_BOUND_INCLUSIVE_MC_UNFOLDING','Unfolding incomplete')
        need(report['projection_report_sha256']==projection_hash and report['response_manifest_sha256']==response_hash,'Unfolding input binding differs')
        need(report['covariance_mode']=='threshold-resolved','Require exact-threshold covariance')
        need(report['scope']==('PARTIAL_SMOKE'if partial else'FULL_STATISTICS_INCLUSIVE_UNFOLDING_ONLY'),'Unfolding scope differs')
        jobs=report['jobs'];thresholds={float(j['threshold'])for j in jobs};need(len(thresholds)==1,'Each report must have one threshold')
        threshold=thresholds.pop();need(threshold in THRESHOLDS and threshold not in studies,'Repeated/unrecognized threshold')
        need(all(j['system']=='OO'for j in jobs),'Only native OO MC supported')
        keys=[(tuple(j['centrality']),j['power'],j['training_fold'],j['validation_fold'])for j in jobs]
        need(len(keys)==12 and set(keys)==expected,'Require all12 unique reciprocal channels at each threshold')
        need(all(j['iterations'][0]<=n<=j['iterations'][1]for j in jobs for n in iterations),'Requested iteration absent')
        studies[threshold]=dict(zip(keys,jobs));refs.append(dict(**reference(path),threshold=threshold))
    need(set(studies)==set(THRESHOLDS),'Require exactly three thresholds2/2.5/3')
    return studies,sorted(refs,key=lambda r:r['threshold'])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--projection-report',type=Path,required=True);p.add_argument('--response-manifest',type=Path,required=True)
    p.add_argument('--unfolding-reports',type=Path,nargs=3,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--iterations',type=int,nargs='+',default=[4,5,6]);p.add_argument('--allow-partial',action='store_true');args=p.parse_args()
    need(not args.output.exists(),'Use a fresh output directory')
    need(args.iterations and len(set(args.iterations))==len(args.iterations)and all(1<=n<=20 for n in args.iterations),'Use unique iterations1..20')
    if args.allow_partial:need(args.output.resolve().is_relative_to(Path('/tmp')),'Partial software products must remain below /tmp')
    ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
    response_document=load(args.response_manifest);responses=verify_responses(response_document)
    projection,sourcepath,_=projection_inputs(args.projection_report,response_document,args.allow_partial)
    source=pinned(str(sourcepath),projection['source_manifest_sha256']);partial=source['scope'].startswith('PARTIAL_SMOKE')
    need(partial==args.allow_partial,'Partial/full mode must match the source manifest explicitly')
    rawrows=verify_source_manifest(source,partial);weight_policy=generator_weight_policy(rawrows);projection_hash=sha(str(args.projection_report))
    studies,reportrefs=read_reports(args.unfolding_reports,projection_hash,sha(str(args.response_manifest)),partial,args.iterations)
    products={}
    for row in projection['products']:
        key=(row['kind'],row['fold'],row['power']);need(key not in products and sha(row['file'])==row['sha256'],'Duplicate/changed native projection')
        raw=rawrows[(row['kind'],row['fold'])]
        need(row['source_files']==raw['source_files']and row['raw_events']==raw['raw_events'],'Projection exposure differs')
        products[key]=row
    need(set(products)=={(k,f,p)for k in('RecoReco','GenGen')for f in('A','B')for p in(1,2)},'Require all8 kind/fold/power projections')
    opened={}
    def root(path):
        key=str(Path(path).resolve())
        if key not in opened:
            f=ROOT.TFile.Open(key,'READ');need(f and not f.IsZombie()and not f.TestBit(ROOT.TFile.kRecovered),'Unreadable ROOT '+key);opened[key]=f
        return opened[key]
    for threshold,study in studies.items():
        for(cent,power,train,fold),job in study.items():
            measured=products[('RecoReco',fold,power)]
            need(sha(job['output'])==job['sha256']and sha(job['verified_receipt'])==job['verified_receipt_sha256'],'Changed unfolded ROOT/receipt')
            rr,uf,proof=root(measured['file']),root(job['output']),root(job['verified_receipt'])
            nominal_guards(rr,'RecoReco',fold,power,source['scope'],rawrows[('RecoReco',fold)])
            response=responses[('OO',train,power)]['record']
            fields=dict(ReceiptType='VERIFIED_NATIVE_MC_UNFOLDING_INPUTS_V1',MeasuredSHA256=measured['sha256'],MeasuredFold=fold,
                ResponseFold=train,ResponseSHA256=response['sha256'],ProjectionScope=source['scope'],ProjectionReportSHA256=projection_hash,
                ProjectionSourceManifestSHA256=projection['source_manifest_sha256'],RawMCInventorySHA256=rawrows[('RecoReco',fold)]['source_inventory_sha256'],
                ResponseManifestSHA256=sha(str(args.response_manifest)),ResponseProjectionReceiptSHA256=response['projection_receipt_sha256'],
                ResponseMergeReceiptSHA256=response['merge_receipt_sha256'],ResponseInventorySHA256=response['inventory_sha256'])
            for name,want in fields.items():need(text(proof,name)==want,'Verified receipt mismatch '+name)
            need(Path(text(proof,'ResponsePath')).resolve()==Path(response['file']).resolve(),'Training response path differs')
            need(text(rr,'JCard/Run3TrackPairCorrectionFileString')==text(proof,'NominalPairCorrectionFile'),'Nominal pair path differs')
            for name,want in dict(ResponseTrainingFold=train,VerifiedMeasuredSHA256=measured['sha256'],VerifiedResponseSHA256=response['sha256'],
                VerifiedInputReceiptSHA256=job['verified_receipt_sha256'],MeasuredCovarianceMode='threshold-resolved').items():need(text(uf,name)==want,'Unfolded metadata mismatch '+name)
            c=interval(card(rr,'CentralityBinEdges'),*cent);need(c==CENTRALITIES.index(cent)+1,'Require native MC C1/2/3')
            need(np.allclose([get(uf,'CentralityLow').GetVal(),get(uf,'CentralityHigh').GetVal()],cent)and get(uf,'EnergyPower').GetVal()==power
                and get(uf,'TrackThreshold').GetVal()==threshold and get(uf,'MeasuredCentralityIndex').GetVal()==c,'Unfolded channel mapping differs')
    args.output.mkdir(parents=True);partialroot=args.output/'fits.root.partial';out=ROOT.TFile(str(partialroot),'CREATE');need(out and not out.IsZombie(),'Cannot create fitted ROOT')
    records=[];channels=[]
    try:
        for train,fold in(('A','B'),('B','A')):
            for cent in CENTRALITIES:
                rr=root(products[('RecoReco',fold,1)]['file']);c=interval(card(rr,'CentralityBinEdges'),*cent)
                tag=f'OO_C{cent[0]}-{cent[1]}_train{train}_validate{fold}';bykey={}
                for power in(1,2):
                    f=root(products[('RecoReco',fold,power)]['file']);bykey[('OO',cent,power)]=background_trends(f,c,cent,out,tag+f'_n{power}')
                    need(np.allclose(bykey[('OO',cent,power)]['mean_jet_pt'],jet_means(rr,c),rtol=0,atol=1.e-12),'Mean jet spectra differ between powers')
                scans={}
                for threshold in THRESHOLDS:
                    name=tag+f'_T{threshold:g}';raw=raw_calibration(rr,c,threshold,out,name);job=studies[threshold][(cent,1,train,fold)];uf=root(job['output'])
                    scans[str(threshold)]=dict(raw_calibration=raw,unfolding_output=reference(job['output']),verified_receipt=reference(job['verified_receipt']),
                        iterations=[unfolded_calibration(uf,n,raw,out,name)for n in sorted(args.iterations)])
                channel=dict(system='OO',centrality=list(cent),native_centrality_index=c,training_fold=train,validation_fold=fold,
                    track_threshold_scans=scans,background_trends={str(p):bykey[('OO',cent,p)]for p in(1,2)},iterations=[])
                maps={t:{r['iteration']:r for r in scans[str(t)]['iterations']}for t in THRESHOLDS}
                for n in sorted(args.iterations):
                    result=average_track_cuts([maps[t][n]for t in THRESHOLDS],n);factors(bykey,'OO',cent,result);channel['iterations'].append(result)
                    for power in(1,2):
                        for method in METHODS:
                            trend=bykey[('OO',cent,power)]['methods'][method]['trend_fit'];blocks=result['factors'].get(str(power),{}).get(method,[])
                            for j,jet in enumerate(JET_BINS[:3]):
                                b=blocks[j]if len(blocks)>j else{};good=bool(b.get('valid'));warnings=list(CAVEATS)
                                if not result['track_cut_average_complete']:warnings.append('Three-cut average unavailable: '+result['reason'])
                                if not result.get('raw_calibration_quality_pass',False):warnings.append('At least one raw quadratic fails residual quality check')
                                if not result.get('unfolded_calibration_quality_pass',False):warnings.append('At least one unfolded quadratic fails residual quality check')
                                if not trend.get('diagnostic_quality_pass',False):warnings.append('Total/background trend fails diagonal residual quality check')
                                if not good:warnings.append(b.get('reason',result.get('reason','No supported factor')))
                                measured=products[('RecoReco',fold,power)]
                                records.append(dict(system='OO',centrality=list(cent),jet_pt_GeV=list(jet),weight=power,method=method,iteration=n,
                                    training_fold=train,validation_fold=fold,origin=ORIGIN,K=b.get('conditional_factor')if good else None,
                                    status='WARNING'if good else'UNDEFINED',warnings=warnings,fit_support=trend.get('support'),relative_shift=b.get('relative_shift'),
                                    shift_source_weight=1,track_thresholds_GeV=list(THRESHOLDS),applied=False,final_factor_usable=False,native_centrality_index=c,
                                    raw_events=measured['raw_events'],source_files=measured['source_files'],measured_projection_sha256=measured['sha256']))
                channels.append(channel)
        keys=[(r['system'],tuple(r['centrality']),tuple(r['jet_pt_GeV']),r['weight'],r['method'],r['iteration'],r['training_fold'],r['validation_fold'])for r in records]
        need(len(set(keys))==len(keys)==72*len(args.iterations),'Missing/duplicate factor keys')
        report=dict(schema_version=1,factor_scope='mc-derived',status='CONDITIONAL_MC_DERIVED_ADJUSTMENT_FACTORS',scope=source['scope'],full_statistics=not partial,
            projection_report_sha256=projection_hash,projection_report=reference(args.projection_report),source_manifest=reference(sourcepath),response_manifest=reference(args.response_manifest),
            unfolding_reports=reportrefs,iterations=sorted(args.iterations),factor_records=records,channels=channels,evaluated_factors=False,n1_shift_shared_with_n2_validated=False,
            full_chain_closure_evaluated=False,residual_nonclosure_assigned=False,covariance_mode='threshold-resolved',shift_source_weight=1,track_thresholds_GeV=list(THRESHOLDS),origin=ORIGIN,
            generator_weight_policy=weight_policy,final_weighted_spectrum_qualified=False,limitations=CAVEATS,procedure='Existing DATA cubic/peak/quadratic/unique-inverse/three-cut-average/factor kernels, independently on validation MC with opposite-fold response.',
            background_formula='0.5*(J-C1+J-C2)+C1-C1-C1-C2, native stabilized Run3 pairings',integration='Regular bins1 through FindBin(0.39), width weighted; unnormalized total/background ratio',
            validation=dict(unfolding_channels_verified=36,factor_records=len(records),numeric_WARNING=sum(r['status']=='WARNING'for r in records),UNDEFINED=sum(r['status']=='UNDEFINED'for r in records),native_centrality_indices=[1,2,3],no_DATA_aliases_or_inputs=True),
            implementation_sha256={str(Path(__file__).resolve()):sha(str(Path(__file__))),**{str(Path(__file__).with_name(n).resolve()):sha(str(Path(__file__).with_name(n)))for n in
                ('deriveRun3BackgroundInputs.py','deriveRun3UnfoldedBackgroundFactors.py','prepareANFullchainUnfolding.py','produceANMCBackgroundValidation.py')}})
        out.cd();ROOT.TNamed('FactorScope','mc-derived').Write();ROOT.TNamed('DerivationStatus',report['status']).Write()
        ROOT.TObjString(json.dumps(finite(report),sort_keys=True,allow_nan=False)).Write('metadata_json');out.Close()
        check=ROOT.TFile.Open(str(partialroot),'READ')
        need(check and not check.IsZombie()and text(check,'FactorScope')=='mc-derived'and json.loads(str(get(check,'metadata_json').GetString()))['factor_records']==finite(records),'Fitted ROOT metadata readback differs');check.Close()
        finalroot=args.output/'fits.root';partialroot.rename(finalroot);report['ROOT_product']=reference(finalroot)
        (args.output/'factors.json').write_text(json.dumps(finite(report),indent=2,allow_nan=False)+'\n')
        print(json.dumps(dict(status=report['status'],scope=source['scope'],output=str((args.output/'factors.json').resolve()),**report['validation'])))
    finally:
        if out.IsOpen():out.Close()
        for f in opened.values():f.Close()


if __name__=='__main__':main()
