#!/usr/bin/env python3
"""Section 7D DATA refolding from saved inclusive D'Agostini scans.
Uses the AN2023_081_v13 normalization/ratio-score convention with the Run3
rectangular response, its efficiencies, and fixed-response covariance.
Run inside validation/run3Workflow/offline_runtime.sh from the repository root.
"""
from pathlib import Path
import argparse
import hashlib
import json
import math
import subprocess
from array import array
import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
ROOT.gSystem.Load('libRooUnfold')
ROOT.gInterpreter.Declare('''
#include <RooUnfoldBayes.h>
#include <RooUnfoldResponse.h>
class ANRefoldingBayesCheck : public RooUnfoldBayes {
public:
 ANRefoldingBayesCheck(const RooUnfoldResponse* r,const TH1* h,int n):RooUnfoldBayes(r,h,n,false,false) {}
 TMatrixD DataJacobian() const { Vunfold(); return _dnCidnEj; }
};
''')


def need(ok, message):
    if not ok:
        raise RuntimeError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def obj(source, name):
    value = source.Get(name)
    need(bool(value), f'Missing {name} in {source.GetName()}')
    return value


def vector(source, name):
    v = obj(source, name)
    return np.array([v[i] for i in range(v.GetNrows())], dtype=float)


def hist_values(h):
    return np.array([h.GetBinContent(i + 1) for i in range(h.GetNbinsX())])


def matrix(m):
    view = m.GetMatrixArray()
    return np.asarray(view).reshape(-1)[:m.GetNrows()*m.GetNcols()].reshape(m.GetNrows(), m.GetNcols()).copy()


def save_matrix(values, name):
    m = ROOT.TMatrixD(*values.shape)
    view = m.GetMatrixArray()
    np.asarray(view).reshape(-1)[:values.size] = values.reshape(-1)
    m.Write(name)


def histogram(name, edges, contents, variances=None):
    h = ROOT.TH1D(name, '', len(edges)-1, array('d', edges))
    for i, value in enumerate(contents, 1):
        h.SetBinContent(i, float(value))
        if variances is not None:
            need(variances[i-1] >= -1.e-9 * max(1., abs(variances[i-1])), 'Negative variance')
            h.SetBinError(i, math.sqrt(max(0., variances[i-1])))
    h.Write()
    return h


def named(name, text):
    ROOT.TNamed(name, str(text)).Write()


def relative_difference(a, b):
    return float(np.max(np.abs(a-b)/np.maximum(1., np.maximum(np.abs(a), np.abs(b)))))


def prepare(repo, product, figures):
    inputs = json.loads((product/'inputs.json').read_text())
    target = product/'data_refolding.root'
    need(not target.exists(), 'Numerical output exists; use a fresh product directory')
    output = ROOT.TFile(str(target), 'CREATE')
    report = dict(status='RUNNING', reference=inputs['reference_pdf'], reference_figures=inputs['figures'],
                  method={'forward_model': 'P_ij=A_ij/T_j; refold=P*u_N; full retained truth space, efficiencies included',
                          'fake_handling': 'false, matching saved RooUnfoldBayes3.0.5 scans: raw DATA is fitted with physical response causes; no separate fake subtraction or addition',
                          'normalization': 'Separate count sums in native FindBin(0.008)..FindBin(0.39), equivalent to density width integrals',
                          'score': 'sum((shape_ratio-1)^2/AN_ratio_variance), angular centers in [0.008,0.39]; fixed bin set across N1..20',
                          'AN_ratio_variance': 'Diagonal of P*C_unfolded*P^T and C_measured; normalizers treated as fixed; numerator and denominator treated independently',
                          'scope': 'Inclusive DATA, fixed response, conditional DATA statistics only; shared refolded/measured fluctuations and normalization covariance omitted in AN diagnostic; no calibrated p-values',
                          'OO_policy': 'working N=5; compare4,6; one N across jet bins',
                          'pp_policy': 'candidates5,6,7,8; no selected nominal',
                          'reporting_jet_bins': [[40,80],[80,120],[120,160]],
                          'saved_control_jet_bin': [160,200]}, cases=[], outputs=[])
    report_path = product/'validation.json'
    report_path.write_text(json.dumps(report, indent=2)+'\n')
    metrics = ['system,centrality_low,centrality_high,power,track_threshold,jet_low,jet_high,iteration,AN_diagnostic_chi2,scored_bins,refolded_over_measured_window_yield,max_shape_deviation,max_raw_deviation']
    maxima = dict(recomputed_unfolding_relative_difference=0., recomputed_covariance_relative_difference=0.,
                  RooUnfold_Vfolded_relative_difference=0., training_response_relative_difference=0.,
                  measured_total_relative_difference=0.)
    for case_index, job in enumerate(inputs['jobs'], 1):
        path = Path(job['path'])
        need(sha(path) == job['sha256'], 'Saved input changed: '+str(path))
        source = ROOT.TFile.Open(str(path))
        need(source and not source.IsZombie(), 'Cannot open '+str(path))
        need(obj(source,'Mode').GetTitle() == 'data', 'Expected DATA scan')
        measured = obj(source, 'measuredCounts')
        model_m = obj(source, 'selectedResponseMeasured')
        model_t = obj(source, 'retainedResponseTruth')
        model_a = obj(source, 'selectedResponseMatrix')
        d, t = hist_values(measured), hist_values(model_t)
        nx, ny = len(d), len(t)
        a = np.array([[model_a.GetBinContent(i+1,j+1) for j in range(ny)] for i in range(nx)])
        need(np.all(a >= 0) and np.all(t >= 0), 'Nonpositive response model')
        need(np.all(a[:,t == 0] == 0), 'Response at zero truth support')
        p = np.divide(a, t[None,:], out=np.zeros_like(a), where=t[None,:]>0)
        need(np.all(p.sum(axis=0) <= 1.00005), 'Efficiency greater than unity')
        need(np.all((d == 0) | (p.sum(axis=1) > 0)), 'DATA with no response support')
        cd = matrix(obj(source, 'measuredCovarianceCounts'))
        dr = vector(source, 'DeltaREdges')
        jets = vector(source, 'MeasuredJetPtEdges')
        widths = np.diff(dr)
        ndr = len(widths)
        axis = ROOT.TAxis(ndr, array('d',dr))
        first, last = axis.FindBin(.008), axis.FindBin(.39)
        norm_bins = np.arange(first-1,last)
        centers = (dr[:-1]+dr[1:])/2
        scored = np.flatnonzero((centers >= .008)&(centers <= .39))
        need(nx == ndr*(len(jets)-1), 'Measured flattening mismatch')
        tag = f"{job['system']}_C{job['centrality'][0]:g}-{job['centrality'][1]:g}_n{job['power']}"
        parent = output.GetDirectory(tag) or output.mkdir(tag)
        dest = parent.mkdir(f"T{job['threshold']:g}")
        dest.cd()
        named('InputScan', path)
        named('System', job['system'])
        named('Centrality', '-'.join(f'{x:g}' for x in job['centrality']))
        ROOT.TParameter('int')('Power', job['power']).Write()
        ROOT.TParameter('double')('TrackThreshold', job['threshold']).Write()
        named('NormalizationBinEdges', f'{dr[first-1]:.17g},{dr[last]:.17g}')
        save_matrix(p, 'ForwardProbability')
        save_matrix(cd, 'MeasuredCovarianceCounts')
        measured.Write('MeasuredCounts')
        response = ROOT.RooUnfoldResponse(model_m, model_t, model_a)
        training = np.array([x for x in response.Vfolded(response.Vtruth())])
        need(relative_difference(matrix(response.Mresponse(True)),p)<2.e-12, 'Response probability differs from RooUnfold')
        maxima['training_response_relative_difference'] = max(maxima['training_response_relative_difference'],relative_difference(training, a.sum(axis=1)))
        # An explicit false flag verifies the exact saved algorithm, including its DATA Jacobian.
        check = ROOT.ANRefoldingBayesCheck(response, measured, 5)
        check.SetVerbose(-1)
        check.SetMeasuredCov(obj(source, 'measuredCovarianceCounts'))
        checked_u = hist_values(check.Hunfold(ROOT.RooUnfolding.kCovariance))
        saved_u = hist_values(obj(source, 'N5/unfoldedCounts'))
        checked_cu = matrix(check.Eunfold(ROOT.RooUnfolding.kCovariance))
        saved_cu = matrix(obj(source, 'N5/unfoldedCovarianceCounts'))
        maxima['recomputed_unfolding_relative_difference'] = max(maxima['recomputed_unfolding_relative_difference'], relative_difference(checked_u,saved_u))
        maxima['recomputed_covariance_relative_difference'] = max(maxima['recomputed_covariance_relative_difference'], relative_difference(checked_cu,saved_cu))
        g = matrix(check.DataJacobian())
        need(relative_difference(g @ cd @ g.T,saved_cu) < 2.e-8, 'DATA Jacobian does not reproduce saved covariance')
        jet_products = []
        for low in (40,80,120,160):
            index = next((i for i in range(len(jets)-1) if jets[i] == low and jets[i+1] == low+40),None)
            need(index is not None, 'Missing reporting/control jet interval')
            block = np.arange(index*ndr, (index+1)*ndr)
            dd, vd = d[block], np.diag(cd)[block]
            sd = float(dd[norm_bins].sum())
            need(sd > 0 and np.all(dd[scored] > 0), 'Missing measured support in fixed scored bins')
            sub = dest.mkdir(f'J{low}_{low+40}')
            sub.cd()
            histogram('measuredDensity',dr,dd/widths,vd/widths**2)
            histogram('measuredShape',dr,dd/sd/widths,vd/sd**2/widths**2)
            jet_products.append(dict(low=low, block=block, d=dd, vd=vd, sd=sd, directory=sub, scores=[], yields=[], max_shapes=[]))
        for n in range(1,21):
            u_hist = obj(source,f'N{n}/unfoldedCounts')
            u = hist_values(u_hist)
            cu = matrix(obj(source,f'N{n}/unfoldedCovarianceCounts'))
            f = p @ u
            cf = p @ cu @ p.T
            need(np.all(np.isfinite(f)) and np.all(np.isfinite(cf)), 'Nonfinite folded result')
            maxima['measured_total_relative_difference'] = max(maxima['measured_total_relative_difference'],abs(float(f.sum()-d.sum()))/max(1.,float(d.sum())))
            if n in (1,5,20):
                truth_vector = ROOT.TVectorD(ny)
                for j in range(ny): truth_vector[j]=u[j]
                folded_root = np.array([x for x in response.Vfolded(truth_vector)])
                maxima['RooUnfold_Vfolded_relative_difference'] = max(maxima['RooUnfold_Vfolded_relative_difference'],relative_difference(f,folded_root))
            dest.cd()
            full = dest.mkdir(f'N{n}')
            full.cd()
            histogram('refoldedCounts',np.array([measured.GetXaxis().GetBinLowEdge(i+1) for i in range(nx+1)]),f,np.diag(cf))
            save_matrix(cf,'RefoldedCovarianceCounts')
            for jet in jet_products:
                block = jet['block']
                ff, vf = f[block], np.diag(cf)[block]
                dd, vd, sd = jet['d'], jet['vd'], jet['sd']
                sf = float(ff[norm_bins].sum())
                need(sf > 0, 'Nonpositive folded normalization')
                ratio = np.divide(ff*sd, dd*sf, out=np.zeros(ndr), where=dd>0)
                variance = np.divide((sd/sf)**2*vf + ratio**2*vd, dd**2, out=np.zeros(ndr),where=dd>0)
                raw = np.divide(ff,dd,out=np.zeros(ndr),where=dd>0)
                rawvar = np.divide(vf+raw**2*vd,dd**2,out=np.zeros(ndr),where=dd>0)
                need(np.all(variance[scored]>0), 'Zero variance in fixed scored bin set')
                chi2 = float(np.sum((ratio[scored]-1)**2/variance[scored]))
                jet['directory'].cd()
                sub = jet['directory'].mkdir(f'N{n}')
                sub.cd()
                histogram('refoldedDensity',dr,ff/widths,vf/widths**2)
                histogram('refoldedShape',dr,ff/sf/widths,vf/sf**2/widths**2)
                h_ratio = histogram('shapeRatio',dr,ratio,variance)
                histogram('rawRatio',dr,raw,rawvar)
                # Fixed-unity fit statistic independently checked against ROOT's AN implementation.
                fun = ROOT.TF1('unity_check','1',.008,.39)
                need(abs(h_ratio.Chisquare(fun,'R')-chi2)<1.e-8*max(1.,chi2),'ROOT constant-one score mismatch')
                max_shape = float(np.max(np.abs(ratio[scored]-1)))
                max_raw = float(np.max(np.abs(raw[scored]-1)))
                low = jet['low']
                metrics.append(','.join(map(str,[job['system'],*job['centrality'],job['power'],job['threshold'],low,low+40,n,chi2,len(scored),sf/sd,max_shape,max_raw])))
                jet['scores'].append(chi2)
                jet['yields'].append(sf/sd)
                jet['max_shapes'].append(max_shape)
        case = {**job, 'dimensions':[nx,ny], 'normalization_bins_one_based':[first,last], 'normalization_actual_edges':[float(dr[first-1]),float(dr[last])], 'scored_bins_one_based':(scored+1).tolist(), 'jets':[]}
        for jet in jet_products:
            jet['directory'].cd()
            for name, values in [('chi2Iterations',jet['scores']),('windowYieldIterations',jet['yields'])]:
                graph = ROOT.TGraph(20,array('d',range(1,21)),array('d',values))
                graph.SetName(name)
                graph.Write()
            case['jets'].append(dict(low=jet['low'],high=jet['low']+40,chi2=jet['scores'],window_yield_ratio=jet['yields'],max_shape_deviation=jet['max_shapes']))
        source.Close()
        report['cases'].append(case)
        print(f'AN_REFOLDING {case_index}/24 {tag} T{job["threshold"]:g}',flush=True)
    for key, value in maxima.items():
        need(value < 2.e-8, f'Numerical verification failed: {key}={value}')
    output.cd()
    named('Method',json.dumps(report['method']))
    named('Reference',inputs['reference_pdf'])
    named('Status','Working iteration settings; inclusive DATA refolding diagnostic')
    output.Close()
    (product/'metrics.csv').write_text('\n'.join(metrics)+'\n')
    report['checks']=maxima
    report['source_sha256']={str(repo/'plotting'/name):sha(repo/'plotting'/name) for name in ['produceDataRefoldingAN.py','drawDataRefoldingAN.C','unfoldRun3DataRectangular.C']}
    report['status']='NUMERICS_VALIDATED'
    report_path.write_text(json.dumps(report,indent=2)+'\n')
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--product',default='projected/DATA_refolding_7D_20261201')
    parser.add_argument('--figures',default='figures/OO_pp_DATA_refolding_7D_AN2023_081')
    args=parser.parse_args()
    repo=Path(__file__).resolve().parents[1]
    product=(repo/args.product).resolve()
    figures=(repo/args.figures).resolve()
    report=prepare(repo,product,figures)
    command=['root','-l','-b','-q',f'plotting/drawDataRefoldingAN.C("{product}/data_refolding.root","{figures}","{product}/canvases.root")']
    with (product/'render.log').open('w') as stream:
        subprocess.run(command,cwd=repo,stdout=stream,stderr=subprocess.STDOUT,check=True)
    for system,low,high in [('OO',0,30),('OO',30,50),('OO',50,90),('pp',-1,100)]:
        for power in (1,2):
            pdf=figures/f'DataRefolding_{system}_C{low}-{high}_n{power}.pdf'
            need(pdf.is_file(), 'Missing PDF: '+str(pdf))
            info=subprocess.check_output(['pdfinfo',str(pdf)],text=True)
            pages=int(next(line.split(':',1)[1].strip() for line in info.splitlines() if line.startswith('Pages:')))
            need(pages==3, 'Unexpected page count')
            report['outputs'].append({'path':str(pdf),'pages':pages,'sha256':sha(pdf)})
    bundle=figures/'DataRefolding_7D_review.pdf'
    need(not bundle.exists(), 'Combined review already exists')
    ordered=[figures/f'DataRefolding_{channel}_n{power}.pdf' for power in (1,2) for channel in ('pp_C-1-100','OO_C0-30','OO_C30-50','OO_C50-90')]
    subprocess.run(['pdfunite',*[str(p) for p in ordered],str(bundle)],check=True)
    report['combined_review']={'path':str(bundle),'pages':24,'sha256':sha(bundle),'order':'n1 then n2; pp,OO0–30,OO30–50,OO50–90; within each, track thresholds2,2.5,3'}
    report['status']='COMPLETE_DIAGNOSTIC'
    (product/'validation.json').write_text(json.dumps(report,indent=2)+'\n')
    print('AN_REFOLDING_PASS 8channelPDFs plus24pageReview 24DATAcases 480iterations',flush=True)


if __name__=='__main__':
    main()
