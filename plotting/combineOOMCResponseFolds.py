#!/usr/bin/env python3
"""Combine audited independent OO folds in response directories only, on EOS."""
from pathlib import Path
import json
import hashlib
import ROOT
import numpy as np

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
REPO=Path(__file__).resolve().parents[1]
DEST=REPO/'projected/DATA_decomposition_20261130'
DIRS=('jetPtUnfoldingMeasured','jetPtUnfoldingTruth','jetPtUnfoldingResponse','jetPtUnfoldingCovariance',
      'oneDimensionalJetPtUnfoldingMeasured','oneDimensionalJetPtUnfoldingTruth','oneDimensionalJetPtUnfoldingResponse','jetPtResponseMatrix')
FOLD_FIELDS={'MCSplitFold','McSplitFold','Run3MCSplitFold'}


def keymap(directory):
    keys={}
    for key in directory.GetListOfKeys():
        name=key.GetName()
        if name in keys:
            raise RuntimeError(f'Duplicate key cycles in selected directory: {name}')
        keys[name]=key.GetClassName()
    return keys


def card_value(obj):
    if obj.InheritsFrom('TVectorT<float>') or obj.InheritsFrom('TVectorT<double>'):
        return [float(obj.GetMatrixArray()[i]) for i in range(obj.GetNrows())]
    if obj.InheritsFrom('TObjString'):
        return str(obj.GetString())
    return str(ROOT.TBufferJSON.ConvertToJSON(obj))


def axis_signature(axis):
    return dict(title=axis.GetTitle(), edges=[axis.GetBinLowEdge(i) for i in range(1,axis.GetNbins()+2)],
                labels=[axis.GetBinLabel(i) for i in range(1,axis.GetNbins()+1)])


def signature(h):
    return dict(class_name=h.ClassName(), dimension=h.GetDimension(),
                x=axis_signature(h.GetXaxis()),
                y=axis_signature(h.GetYaxis()) if h.GetDimension()>1 else None,
                z=axis_signature(h.GetZaxis()) if h.GetDimension()>2 else None)


def contents(h):
    if h.ClassName() not in ('TH1D','TH2D','TH3D'):
        raise RuntimeError('Unsupported native response class '+h.ClassName())
    return np.frombuffer(h.GetArray(),dtype=np.float64,count=h.GetNcells()).copy()


def variance(h):
    if h.GetSumw2N()==0 and np.count_nonzero(contents(h))==0:
        return np.zeros(h.GetNcells(),dtype=np.float64)
    if h.GetSumw2N()!=h.GetNcells():
        raise RuntimeError('Native Sumw2 missing for nonempty histogram '+h.GetName())
    return np.frombuffer(h.GetSumw2().GetArray(),dtype=np.float64,count=h.GetNcells()).copy()


def nonnegative_audit(residual,reference):
    tolerance=1e-6*np.maximum(reference,1.)
    bad=residual < -tolerance
    return dict(material_negative_bins=int(np.sum(bad)),minimum=float(np.min(residual)),
                material_relative_tolerance=1e-6)


def residual_audit(f):
    result=[]
    # Physical threshold 2 GeV is native T3. Also inspect T2 explicitly.
    for it in (2,3):
        for ic in (1,2,3):
            m=f.Get(f'jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_C{ic}T{it}')
            t=f.Get(f'jetPtUnfoldingTruth/jetPtUnfoldingTruth_C{ic}T{it}')
            h=f.Get(f'jetPtUnfoldingResponse/jetPtUnfoldingResponse_C{ic}T{it}')
            a=contents(h).reshape(h.GetNbinsY()+2,h.GetNbinsX()+2)[1:-1,97:225]
            av=variance(h).reshape(h.GetNbinsY()+2,h.GetNbinsX()+2)[1:-1,97:225]
            mv=contents(m)[97:225];tv=contents(t)[1:-1]
            mvar=variance(m)[97:225];tvar=variance(t)[1:-1]
            audits=dict(fake_yield=nonnegative_audit(mv-a.sum(axis=0),np.maximum(abs(mv),abs(a).sum(axis=0))),
                        miss_yield=nonnegative_audit(tv-a.sum(axis=1),np.maximum(abs(tv),abs(a).sum(axis=1))),
                        fake_variance=nonnegative_audit(mvar-av.sum(axis=0),np.maximum(abs(mvar),abs(av).sum(axis=0))),
                        miss_variance=nonnegative_audit(tvar-av.sum(axis=1),np.maximum(abs(tvar),abs(av).sum(axis=1))))
            if any(x['material_negative_bins'] for x in audits.values()):
                raise RuntimeError(f'Material negative fake/miss residual C{ic}T{it}: {audits}')
            result.append(dict(native_centrality=ic,native_track_threshold_index=it,
                               measured_original_bins=[97,224],measured_jet_acceptance_GeV=[40,200],
                               truth_all_regular_bins_retained=True,flow_bins_excluded_from_residual_model=True,audits=audits))
    return result


def combine(power,sources):
    path=DEST/f'OO_full_response_n{power}.root'
    receipt=DEST/f'OO_full_response_n{power}.sum.json'
    if path.exists() or receipt.exists():
        raise RuntimeError(f'Refusing to overwrite existing response or receipt: {path}')
    src={s['fold']:s for s in sources if s['power']==power}
    if set(src)!={'A','B'} or any(s['projection_receipt_status']!='PASS' for s in src.values()):
        raise RuntimeError('Expected audited PASS sources for both independent folds')
    files={fold:ROOT.TFile.Open(s['path'],'READ') for fold,s in src.items()}
    if any(not f or f.IsZombie() for f in files.values()):
        raise RuntimeError('Cannot open full OO MC sources')
    ca,cb=[files[k].Get('JCard') for k in ('A','B')]
    if keymap(ca)!=keymap(cb):
        raise RuntimeError('A/B JCard keysets/classes mismatch')
    differences={}
    for name in keymap(ca):
        va,vb=card_value(ca.Get(name)),card_value(cb.Get(name))
        if va!=vb:
            differences[name]=dict(A=va,B=vb)
            if name not in FOLD_FIELDS and name!='InputFile':
                raise RuntimeError(f'Unapproved A/B physics/card difference: {name}')
    report=dict(power=power,output=str(path),sources=src,selected_directories=[],card_differences=differences,
                JCard_policy='Copy fold A; preserve all physics fields; only explicit fold field, if present, set to 0 for combined A+B.',
                source_mutations=False,all_native_centralities_retained=True,flow_policy='All underflow/overflow cells retained and added',
                independent_fold_sumw2_policy='Sum native Sumw2 independently; empty all-zero histograms without Sumw2 have exact zero variance; no cross-fold covariance',histograms=[])
    summed=[]
    for directory in DIRS:
        da,db=[files[k].Get(directory) for k in ('A','B')]
        if not da or not db:
            if directory=='jetPtResponseMatrix' and not da and not db:
                continue
            raise RuntimeError(f'Required response directory missing in one/both folds: {directory}')
        ka,kb=keymap(da),keymap(db)
        if ka!=kb:
            raise RuntimeError('Response keysets/classes mismatch: '+directory)
        report['selected_directories'].append(directory)
        for name in ka:
            a,b=da.Get(name),db.Get(name)
            if not a.InheritsFrom('TH1') or signature(a)!=signature(b):
                raise RuntimeError(f'Native histogram axes/class mismatch: {directory}/{name}')
            expected=contents(a)+contents(b)
            expected_var=variance(a)+variance(b)
            if not np.isfinite(expected).all() or not np.isfinite(expected_var).all():
                raise RuntimeError('Nonfinite source response')
            c=a.Clone(name);c.SetDirectory(0);c.Add(b)
            if not np.array_equal(contents(c),expected) or not np.allclose(variance(c),expected_var,rtol=2e-15,atol=0):
                raise RuntimeError('In-memory A+B mismatch')
            summed.append((directory,name,c,expected,expected_var,signature(a)))
    output=ROOT.TFile.Open(str(path),'CREATE')
    if not output or output.IsZombie():
        raise RuntimeError('Cannot create new response export')
    cd=output.mkdir('JCard');cd.cd()
    report['fold_fields_reset_to_zero']=[]
    for name in keymap(ca):
        obj=ca.Get(name).Clone()
        if name in FOLD_FIELDS:
            if not obj.InheritsFrom('TVectorT<float>') or obj.GetNrows()!=1:
                raise RuntimeError('Unexpected explicit fold field type')
            obj.GetMatrixArray()[0]=0
            report['fold_fields_reset_to_zero'].append(name)
        obj.Write(name)
    for directory in report['selected_directories']:
        output.mkdir(directory)
    for directory,name,c,expected,expected_var,sig in summed:
        output.GetDirectory(directory).cd();c.Write(name)
    output.cd()
    ROOT.TObjString(json.dumps(report,sort_keys=True)).Write('CombinedOOResponseProvenance')
    output.Close()
    # Reopen from EOS and independently recompute every cell, including all flows.
    check=ROOT.TFile.Open(str(path),'READ')
    for directory,name,c,expected,expected_var,sig in summed:
        saved=check.Get(directory+'/'+name)
        actual,actual_var=contents(saved),variance(saved)
        if signature(saved)!=sig or not np.array_equal(actual,expected) or not np.allclose(actual_var,expected_var,rtol=2e-15,atol=0):
            raise RuntimeError('EOS readback A+B mismatch: '+directory+'/'+name)
        report['histograms'].append(dict(path=directory+'/'+name,ncells_including_flows=saved.GetNcells(),
                                         class_name=saved.ClassName(),contents_exact_A_plus_B=True,
                                         sumw2_max_relative_residual=float(np.max(abs(actual_var-expected_var)/np.maximum(abs(expected_var),1))),
                                         contents_sha256=hashlib.sha256(actual.tobytes()).hexdigest(),
                                         sumw2_sha256=hashlib.sha256(actual_var.tobytes()).hexdigest()))
    report['fake_miss_audit']=residual_audit(check)
    report['histogram_count']=len(summed)
    report['status']='PASS'
    report['output_size_bytes']=path.stat().st_size
    check.Close()
    for f in files.values():f.Close()
    with receipt.open('x') as handle:
        json.dump(report,handle,indent=2,allow_nan=False);handle.write('\n')
    print(json.dumps(dict(power=power,path=str(path),histograms=len(summed),status='PASS',bytes=path.stat().st_size,
                         card_differences=list(differences),receipt=str(receipt))),flush=True)
    return report


def main():
    readiness=json.loads((DEST/'response_readiness.json').read_text())
    reports=[combine(power,readiness['OO_full_MC_sources']) for power in (1,2)]
    with (DEST/'OO_full_response_sum_receipt.json').open('x') as handle:
        json.dump(dict(status='PASS',responses=[dict(power=r['power'],path=r['output'],histograms=r['histogram_count']) for r in reports]),handle,indent=2)
        handle.write('\n')


if __name__=='__main__':main()
