#!/usr/bin/env python3
"""PDF-only, iteration-dependent unfolded OO/pp decomposition controls.

Nine PDFs contain one page for each iteration N=1..20. This does not select an
iteration or qualify a final measurement. Native backing ROOT and JSON files
are stored beside the framework projections, never in the figure directory.
"""
from __future__ import annotations
import argparse
from array import array
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path
from contextlib import ExitStack
import ROOT
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import plotMergedDataDecomposition as measured

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
CENTRALITIES, JET_BINS = measured.CENTRALITIES, measured.JET_BINS
COLORS, COMPONENTS = measured.COLORS, measured.COMPONENTS
LABELS = dict(measured.LABELS, inclusive=r'Unfolded inclusive $U$',
              background_mixed=r'Scaled mixed-cone $B$', background_perpendicular=r'Scaled perpendicular-cone $B$',
              signal_mixed=r'Mixed-cone $U-B$',signal_perpendicular=r'Perpendicular-cone $U-B$')
values, errors, clone = measured.values, measured.errors, measured.clone


def factor_key(record):
    return (record['system'], tuple(record['centrality']), tuple(record['jet_pt_GeV']),
            int(record['weight']), record['method'], int(record['iteration']))


def load_factors(path):
    document = json.loads(path.read_text())
    factors = {}
    for record in document['factor_records']:
        key = factor_key(record)
        if key in factors:
            raise RuntimeError(f'Duplicate factor record: {key}')
        factors[key] = record
    return document, factors


def factor_decision(record):
    if record is None:
        return False, 'missing evaluated factor record'
    if record['status'].upper() == 'UNDEFINED':
        return False, '; '.join(record.get('warnings',[])) or 'factor undefined'
    value = record.get('K')
    if value is None or not np.isfinite(value) or value <= 0:
        return False, 'factor is not finite and positive'
    support=record.get('fit_support')
    if isinstance(support,dict) and any(support.get(k) is False for k in ('valid','inside','in_support','inside_support')):
        return False, 'factor outside evaluated fit support'
    return True, ''


def covariance_array(hist):
    n = hist.GetNbinsX()
    if hist.GetNbinsY()!=n:
        raise RuntimeError('Unfolded angular covariance is not square')
    return np.array([[hist.GetBinContent(i,j) for j in range(1,n+1)] for i in range(1,n+1)])


def matrix_hist(template, name, matrix):
    result=clone(template,name)
    result.Reset()
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            result.SetBinContent(i+1,j+1,float(matrix[i,j]))
    return result


def make_unfolded_panel(raw_panel, unfolded_file, iteration, factors):
    system, weight = raw_panel['system'],raw_panel['weight']
    cent,jet = tuple(raw_panel['centrality']),tuple(raw_panel['jet_bin'])
    prefix=f'N{iteration}/'
    uname=f'unfoldedDensity_J{jet[0]}_{jet[1]}'
    cname=f'unfoldedCovarianceDensity_J{jet[0]}_{jet[1]}'
    u=unfolded_file.Get(prefix+uname)
    cov=unfolded_file.Get(prefix+cname)
    if not u or not cov:
        raise RuntimeError(f'Missing unfolded density/covariance: {unfolded_file.GetName()}:{prefix+uname}')
    u=clone(u,'inclusive_native');cov=clone(cov,'inclusive_covariance_native')
    edges=np.array([u.GetXaxis().GetBinLowEdge(i) for i in range(1,u.GetNbinsX()+2)])
    if not np.allclose(edges,raw_panel['edges'],rtol=0,atol=1e-12):
        raise RuntimeError('Raw/unfolded angular axes differ')
    ucov=covariance_array(cov)
    if not(np.isfinite(values(u,True)).all() and np.isfinite(errors(u,True)).all() and np.isfinite(ucov).all()):
        raise RuntimeError('Nonfinite unfolded distribution/covariance')
    if not np.allclose(ucov,ucov.T,rtol=1e-7,atol=max(float(abs(ucov).max()),1)*1e-12):
        raise RuntimeError('Asymmetric unfolded covariance')
    if not np.allclose(np.diag(ucov),errors(u)**2,rtol=1e-7,atol=max(float(abs(ucov).max()),1)*1e-12):
        raise RuntimeError('Unfolded covariance diagonal differs from errors')
    raw=raw_panel['components']['inclusive']
    raw_area,unfolded_area=float(raw.Integral('width')),float(u.Integral('width'))
    norm=float(u.Integral(4,27,'width'))
    if min(raw_area,unfolded_area,norm)<=0 or not np.isfinite([raw_area,unfolded_area,norm]).all():
        raise RuntimeError('Invalid raw/unfolded common yield normalization')
    yield_ratio=unfolded_area/raw_area
    components={'inclusive':u}
    covariance={'inclusive':cov}
    statuses, factor_metadata, identity = {},{},{}
    for method in ('mixed','perpendicular'):
        record=factors.get((system,cent,jet,weight,method,iteration))
        valid,reason=factor_decision(record)
        statuses[method]=dict(available=valid,status=record['status'] if record else 'UNDEFINED',reason=reason)
        factor_metadata[method]=record
        if not valid:
            continue
        b=clone(raw_panel['components']['background_'+method],'background_'+method+'_native')
        b.Scale(yield_ratio*float(record['K']))
        s=clone(u,'signal_'+method+'_native');s.Add(b,-1)
        components['background_'+method],components['signal_'+method]=b,s
        # Conditional approximation only: U covariance + independent native B diagonal.
        bvar=errors(b)**2
        covariance['background_'+method]=matrix_hist(cov,'background_'+method+'_covariance_approx_native',np.diag(bvar))
        covariance['signal_'+method]=matrix_hist(cov,'signal_'+method+'_covariance_approx_native',ucov+np.diag(bvar))
        r=values(u,True)-values(b,True)-values(s,True)
        relative=float(max(abs(r))/max(float(max(abs(values(u,True)))),1))
        if relative>1e-12:
            raise RuntimeError('U=B+S identity failed')
        identity[method]=dict(max_absolute_residual=float(max(abs(r))),max_relative_residual=relative)
    normalized={}
    component_report={}
    for name,h in components.items():
        if not(np.isfinite(values(h,True)).all() and np.isfinite(errors(h,True)).all()):
            raise RuntimeError('Nonfinite background/signal component')
        normalized[name]=clone(h,name+'_normalized');normalized[name].Scale(1/norm)
        component_report[name]=dict(width_integral_all_regular_bins=float(h.Integral('width')),
                                    width_integral_window=float(h.Integral(4,27,'width')),
                                    negative_regular_bins=(np.flatnonzero(values(h)<0)+1).tolist())
    ratios,ratio_report={},{}
    for kind in ('background','signal'):
        q=np.full(u.GetNbinsX(),np.nan)
        if kind+'_mixed' in components and kind+'_perpendicular' in components:
            den,num=values(components[kind+'_mixed']),values(components[kind+'_perpendicular'])
            good=np.isfinite(num)&np.isfinite(den)&(den>0)
            q[good]=num[good]/den[good]
        ratios[kind]=q
        ratio_report[kind]=dict(masked_native_bins=(np.flatnonzero(~np.isfinite(q))+1).tolist(),
                               central_values=[float(x) if np.isfinite(x) else None for x in q])
    report=dict(identifier=raw_panel['identifier'],system=system,centrality=list(cent),weight=weight,jet_pt_GeV=list(jet),
                iteration=iteration,unfolded_source=unfolded_file.GetName(),unfolded_object=prefix+uname,
                raw_source=raw_panel['report']['source_file'],raw_full_angular_area=raw_area,
                unfolded_full_angular_area=unfolded_area,unfolded_over_raw_full_yield=yield_ratio,
                common_unfolded_window_normalization=norm,normalization_native_bins=[4,27],
                normalization_window_DeltaR=[float(edges[3]),float(edges[27])],
                factors=factor_metadata,method_status=statuses,components=component_report,U_equals_B_plus_S=identity,
                ratios_perpendicular_over_mixed=ratio_report,
                covariance_scope='U full measured-statistical covariance conditional on fixed response; B diagonal native independent-component errors; S approximately U covariance plus B diagonal. Shared raw/U/B covariance, response statistics, K and yield-ratio uncertainties, normalization uncertainty omitted.')
    return dict(identifier=raw_panel['identifier'],system=system,weight=weight,centrality=cent,jet_bin=jet,iteration=iteration,
                edges=edges,components=components,normalized=normalized,covariance=covariance,
                ratios=ratios,statuses=statuses,raw_panel=raw_panel,report=report)


def draw_panel(fig,subplot,p,extra_headroom=1.):
    nested=subplot.subgridspec(3,1,height_ratios=[3.6,1,1],hspace=0.06)
    ax=fig.add_subplot(nested[0]);ab=fig.add_subplot(nested[1],sharex=ax);ass=fig.add_subplot(nested[2],sharex=ax)
    edges=p['edges'];x=0.5*(edges[:-1]+edges[1:]);sel=(x>=0.008)&(x<=edges[27])
    all_values=np.concatenate([values(h)[sel] for h in p['normalized'].values()])
    signed=bool(np.any(all_values<=0))
    if signed:
        positive=all_values[all_values>0];threshold=max(float(np.percentile(positive,15))*0.15,1e-6) if positive.size else 1e-4
        ax.set_yscale('symlog',linthresh=threshold);ax.axhline(0,color='0.6',lw=0.7)
        ax.set_ylim(min(float(all_values.min())*1.4,-threshold),max(float(all_values.max())*3,threshold*10))
    else:
        ax.set_yscale('log');ax.set_ylim(float(all_values.min())*0.5,float(all_values.max())*3)
    if extra_headroom!=1.:
        lower,upper=ax.get_ylim();ax.set_ylim(lower,upper*extra_headroom)
    for name in COMPONENTS:
        if name not in p['normalized']:continue
        h=p['normalized'][name];y,e=values(h),errors(h)
        ax.stairs(y,edges,color=COLORS[name],lw=1.6 if name=='inclusive' else 1.3,
                  linestyle='--' if name.startswith('background') else '-')
        ax.errorbar(x[sel],y[sel],yerr=e[sel],fmt='none',ecolor=COLORS[name],elinewidth=0.6,alpha=0.4,capsize=0)
    label=f"OO {p['centrality'][0]:g}–{p['centrality'][1]:g}%" if p['system']=='OO' else 'pp reference (repeated)'
    ax.text(0.02,0.975,f"{label}, $n={p['weight']}$",transform=ax.transAxes,va='top',fontsize=10,fontweight='bold')
    factor_text=[]
    for method,short in (('mixed','mixed'),('perpendicular','perp')):
        state=p['statuses'][method];record=p['report']['factors'][method]
        factor_text.append(f"{short}: K={record['K']:.4g} [WARNING]" if state['available'] else f'{short}: UNDEFINED; B/S omitted')
    ax.text(0.02,0.90,'   |   '.join(factor_text),transform=ax.transAxes,va='top',fontsize=7.7,color='#9a4f0b')
    if signed:ax.text(0.02,0.83,'Signed bins retained (symmetric log)',transform=ax.transAxes,va='top',fontsize=7.5,color='0.4')
    ax.set_ylabel('EEC / common unfolded integral',fontsize=10)
    for ratio_axis,kind,label in ((ab,'background',r'$B_{\perp}/B_{\rm mixed}$'),(ass,'signal',r'$S_{\perp}/S_{\rm mixed}$')):
        q=p['ratios'][kind];good=sel&np.isfinite(q)
        ratio_axis.axhline(1,color='0.4',lw=0.8,ls=':')
        ratio_axis.plot(x[good],q[good],color='#2465b1',marker='o',ms=2.1,lw=0.9)
        if not good.any():ratio_axis.text(0.5,0.5,'Unavailable: evaluated factor undefined',transform=ratio_axis.transAxes,ha='center',fontsize=7)
        ratio_axis.set_ylabel(label,fontsize=10);ratio_axis.tick_params(axis='y',labelsize=8);ratio_axis.margins(y=0.22)
    for axis in (ax,ab,ass):
        axis.set_xscale('log');axis.set_xlim(0.008,float(edges[27]));axis.grid(alpha=0.13,linewidth=0.6)
        axis.tick_params(direction='in',top=True,right=True)
    ax.tick_params(labelbottom=False);ab.tick_params(labelbottom=False);ass.set_xlabel(r'$\Delta R$',fontsize=11)
    return signed


def save_panel(backing,p):
    iteration=backing.GetDirectory(f"N{p['iteration']}")
    if not iteration:iteration=backing.mkdir(f"N{p['iteration']}")
    directory=iteration.mkdir(p['identifier']);directory.cd()
    for name,h in p['components'].items():
        h.Write();p['normalized'][name].Write()
        by=clone(h,name+'_binYield')
        for ib in range(1,h.GetNbinsX()+1):
            by.SetBinContent(ib,h.GetBinContent(ib)*h.GetBinWidth(ib));by.SetBinError(ib,h.GetBinError(ib)*h.GetBinWidth(ib))
        by.Write()
    for name,h in p['covariance'].items():
        h.Write();c=clone(h,name+'_covariance_normalized');c.Scale(1/p['report']['common_unfolded_window_normalization']**2);c.Write()
    for name,h in p['raw_panel']['components'].items():
        if name=='inclusive' or name.startswith('background'):clone(h,'raw_'+name+'_native').Write()
    for kind,q in p['ratios'].items():
        good=np.isfinite(q);x=0.5*(p['edges'][:-1]+p['edges'][1:])
        if good.any():
            graph=ROOT.TGraph(int(good.sum()),array('d',x[good]),array('d',q[good]))
            graph.SetName(kind+'_ratio_perpendicular_over_mixed_central_values');graph.Write()
    ROOT.TObjString(json.dumps(p['report'],allow_nan=False)).Write('panel_metadata_json')


def extract_n2_controls(metadata, figure_dir):
    """Copy the common-supported N=2 page, without recommending an iteration."""
    n2=[p for p in metadata['panels'] if p['iteration']==2]
    if len(n2)!=24 or not all(s['available'] for p in n2 for s in p['method_status'].values()):
        raise RuntimeError('N=2 control requires both evaluated factors in all 24 panels')
    products=[]
    for scan in metadata['figures']:
        source=Path(scan['path'])
        if hashlib.sha256(source.read_bytes()).hexdigest()!=scan['sha256']:
            raise RuntimeError('Source scan PDF hash differs from receipt')
        target=figure_dir/source.name.replace('unfolded_scan_','unfolded_N2_control_').replace('_N1-20.pdf','.pdf')
        if target.exists():raise RuntimeError('Refusing to overwrite N=2 PDF '+str(target))
        with tempfile.TemporaryDirectory(prefix='eec_n2_pdf_') as temporary:
            pattern=str(Path(temporary)/'page-%d.pdf')
            subprocess.run(['pdfseparate','-f','2','-l','2',str(source),pattern],check=True)
            payload=(Path(temporary)/'page-2.pdf').read_bytes()
            with target.open('xb') as handle:handle.write(payload)
        products.append(dict(path=str(target),iteration=2,pages=1,size_bytes=target.stat().st_size,
                             sha256=hashlib.sha256(payload).hexdigest(),source_pdf=str(source),
                             source_pdf_sha256=scan['sha256'],source_page=2,
                             all_factors_available=True,
                             purpose='Common-supported factor comparison only; no preferred or frozen iteration'))
    return products


def render_n2_controls(metadata, figure_dir, backing=None, replace_existing=False):
    """Render identical native N=2 curves with extra space above their peaks."""
    n2=[p for p in metadata['panels'] if p['iteration']==2]
    if len(n2)!=24 or not all(q['available'] for p in n2 for q in p['method_status'].values()):
        raise RuntimeError('N=2 controls require supported diagnostic factors in every panel')
    own_backing=backing is None
    if own_backing:backing=ROOT.TFile.Open(metadata['backing_root'],'READ')
    lookup={(p['system'],p['weight'],tuple(p['centrality']),tuple(p['jet_pt_GeV'])):p for p in n2}
    old={q['path']:q for q in metadata.get('N2_control_figures',[])}
    products=[]
    plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'xtick.labelsize':9,'ytick.labelsize':9})
    for scan in metadata['figures']:
        source=Path(scan['path'])
        if hashlib.sha256(source.read_bytes()).hexdigest()!=scan['sha256']:raise RuntimeError('Source scan hash changed')
        name=source.name.replace('unfolded_scan_','unfolded_N2_control_').replace('_N1-20.pdf','.pdf')
        target=figure_dir/name
        # Physical bins are already explicitly represented in the source scan filename.
        import re
        match=re.search(r'_C(\d+)-(\d+)_J(\d+)-(\d+)_',source.name)
        if not match:raise RuntimeError('Unexpected scan filename')
        c0,c1,j0,j1=map(int,match.groups());cent=(c0,c1);jet=(j0,j1)
        previous_hash=old.get(str(target),{}).get('sha256')
        if target.exists():
            record=old.get(str(target))
            if not replace_existing or not record or hashlib.sha256(target.read_bytes()).hexdigest()!=record['sha256']:
                raise RuntimeError('Refusing to replace unmatched existing control '+str(target))
            previous_hash=record['sha256']
            import shutil
            archive=Path('/tmp/eec_unfolded_N2_first_layout_20261130');archive.mkdir(exist_ok=True)
            if (archive/target.name).exists():raise RuntimeError('Previous control archive already exists')
            shutil.move(str(target),str(archive/target.name))
        fig=plt.figure(figsize=(14.8,13.7));grid=fig.add_gridspec(2,2,left=0.075,right=0.975,bottom=0.14,top=0.87,wspace=0.21,hspace=0.26)
        panel_ids=[]
        for row,system in enumerate(('OO','pp')):
            for col,weight in enumerate((1,2)):
                report=lookup[system,weight,cent if system=='OO' else (-1,100),jet]
                directory=backing.GetDirectory('N2/'+report['identifier']);normalized={}
                for component in COMPONENTS:
                    hist=directory.Get(component+'_normalized')
                    if not hist:raise RuntimeError('Missing native normalized N=2 component')
                    normalized[component]=clone(hist,component+'_render')
                u=normalized['inclusive'];edges=np.array([u.GetXaxis().GetBinLowEdge(i) for i in range(1,u.GetNbinsX()+2)])
                panel=dict(identifier=report['identifier'],system=system,weight=weight,centrality=tuple(report['centrality']),
                           edges=edges,normalized=normalized,statuses=report['method_status'],report=report,
                           ratios={kind:np.array([float(x) if x is not None else np.nan for x in report['ratios_perpendicular_over_mixed'][kind]['central_values']]) for kind in ('background','signal')})
                draw_panel(fig,grid[row,col],panel,extra_headroom=2.2);panel_ids.append('N2/'+report['identifier'])
        fig.suptitle('Unfolded EEC decomposition — DIAGNOSTIC — iteration N=2',fontsize=17.5,y=0.98,fontweight='bold')
        fig.text(0.5,0.948,rf'OO {cent[0]}–{cent[1]}% + pp reference | ${jet[0]}<p_{{T}}^{{\rm jet}}<{jet[1]}$ GeV | $p_{{T}}^{{\rm track}}>2$ GeV',ha='center',fontsize=12)
        handles=[Line2D([0],[0],color=COLORS[k],lw=1.6,ls='--' if k.startswith('background') else '-',label=LABELS[k]) for k in COMPONENTS]
        fig.legend(handles=handles,loc='center',bbox_to_anchor=(0.5,0.915),ncol=5,frameon=False,fontsize=9,handlelength=2.3,columnspacing=1.4)
        fig.text(0.5,0.091,r'$B_{\rm scaled}=B_{\rm raw}\,[\int U/\int R]_{\rm all\ regular\ bins}\,K(N)$;  $S=U-B_{\rm scaled}$. Common normalization: $\int U\,d\Delta R$ over native bins 4–27.',ha='center',fontsize=9)
        fig.text(0.5,0.071,'WARNING: iteration-dependent background factors; no iteration frozen, no final measurement qualification. N=2 is a common-supported control only.',ha='center',fontsize=8.8,color='#9a4f0b')
        fig.text(0.5,0.043,'Errors: fixed-response U covariance and approximate independent native background errors. Shared raw/U/B covariance, response statistics,\nK/yield-ratio/normalization uncertainties omitted. Ratios: central values only; nonpositive mixed denominators masked.',ha='center',fontsize=8.5,linespacing=1.4,color='0.3')
        fig.savefig(target,format='pdf');plt.close(fig)
        products.append(dict(path=str(target),iteration=2,pages=1,size_bytes=target.stat().st_size,
                             sha256=hashlib.sha256(target.read_bytes()).hexdigest(),source_pdf=str(source),source_pdf_sha256=scan['sha256'],
                             source_page=2,render_method='Rendered from identical N=2 backing distributions, covariance errors and supported diagnostic factors; main-axis upper range multiplied by 2.2',
                             backing_panel_ids=panel_ids,all_factors_available=True,previous_extracted_sha256=previous_hash,
                             purpose='Common-supported factor comparison only; no preferred or frozen iteration'))
    if own_backing:backing.Close()
    return products


def main():
    repo=Path(__file__).resolve().parents[1]
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir',type=Path,default=repo/'projected/DATA_decomposition_20261130')
    parser.add_argument('--figure-dir',type=Path,default=repo/'figures/OO_pp_DATA_decomposition_20261130')
    parser.add_argument('--factors',type=Path)
    parser.add_argument('--extract-n2-only',action='store_true',help='Extract page 2 from completed scans')
    parser.add_argument('--render-n2-only',action='store_true',help='Render N=2 controls from saved native panels with extra peak headroom')
    args=parser.parse_args();args.input_dir=args.input_dir.resolve();args.figure_dir=args.figure_dir.resolve()
    if args.extract_n2_only or args.render_n2_only:
        receipt=args.input_dir/'unfolded_decomposition_scan_validation.json'
        metadata=json.loads(receipt.read_text())
        metadata['uncertainty_scope']=metadata['uncertainty_scope'].replace('approximate diagonal B covariance and S=U+B covariance;', 'approximate diagonal B covariance and signal covariance C_S=C_U+C_B (independent-component approximation);')
        metadata['scaled_background']=metadata['scaled_background'].replace('evaluated K(N)', 'derived diagnostic K(N)')
        if args.render_n2_only:
            metadata['N2_control_figures']=render_n2_controls(metadata,args.figure_dir,replace_existing=True)
        else:
            if metadata.get('N2_control_figures'):raise RuntimeError('N=2 controls already extracted')
            metadata['N2_control_figures']=extract_n2_controls(metadata,args.figure_dir)
        backing=ROOT.TFile.Open(metadata['backing_root'],'UPDATE');backing.cd()
        ROOT.TObjString(json.dumps(metadata,allow_nan=False)).Write('metadata_json',ROOT.TObject.kOverwrite);backing.Close()
        receipt.write_text(json.dumps(metadata,indent=2,allow_nan=False)+'\n')
        print('Extracted nine N=2 diagnostic controls; source page 2 hashes and provenance recorded',flush=True)
        return
    args.factors=args.factors or args.input_dir/'background_iteration_derivation.json'
    factor_document,factors=load_factors(args.factors)
    pdf_paths={(c,j):args.figure_dir/f'unfolded_scan_OO_pp_C{c[0]}-{c[1]}_J{j[0]}-{j[1]}_n1_n2_N1-20.pdf' for c in CENTRALITIES for j in JET_BINS}
    root_path=args.input_dir/'unfolded_decomposition_scan_backing.root';json_path=args.input_dir/'unfolded_decomposition_scan_validation.json'
    collisions=[str(p) for p in [*pdf_paths.values(),root_path,json_path] if p.exists()]
    if collisions:raise RuntimeError('Refusing to overwrite existing files: '+', '.join(collisions))
    raw_files,unfolded_files,raw_panels={},{},{}
    for system in ('OO','pp'):
        for weight in (1,2):
            rf=ROOT.TFile.Open(str(args.input_dir/f'{system}_n{weight}_projected.root'),'READ')
            if not rf or rf.IsZombie():raise RuntimeError('Missing native projection')
            raw_files[system,weight]=rf
            for cent in CENTRALITIES if system=='OO' else ((-1,100),):
                label=f'{system}_C{cent[0]}-{cent[1]}_n{weight}_T2_DATA_full_response_N1-20.root'
                uf=ROOT.TFile.Open(str(args.input_dir/'unfolding_control/data'/label),'READ')
                if not uf or uf.IsZombie():raise RuntimeError('Missing unfolded DATA scan '+label)
                unfolded_files[system,weight,cent]=uf
                for n in range(1,21):
                    for jet in JET_BINS:
                        if not uf.Get(f'N{n}/unfoldedDensity_J{jet[0]}_{jet[1]}'):raise RuntimeError(f'Incomplete unfolded scan: {label},N{n}')
                for jet in JET_BINS:raw_panels[system,weight,cent,jet]=measured.make_panel(rf,system,weight,cent,jet)
    # Validate every expected factor channel exists before opening output products.
    for system,weight,cent,jet in raw_panels:
        for n in range(1,21):
            for method in ('mixed','perpendicular'):
                if (system,cent,jet,weight,method,n) not in factors:raise RuntimeError('Incomplete evaluated factor scan')
    args.figure_dir.mkdir(parents=True,exist_ok=True)
    backing=ROOT.TFile.Open(str(root_path),'CREATE')
    if not backing or backing.IsZombie():raise RuntimeError('Cannot create backing ROOT')
    plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'xtick.labelsize':9,'ytick.labelsize':9})
    panels_report=[];pages_report=[]
    with ExitStack() as stack:
        pdfs={key:stack.enter_context(PdfPages(path)) for key,path in pdf_paths.items()}
        for n in range(1,21):
            current={}
            for key,raw in raw_panels.items():
                system,weight,cent,jet=key
                p=make_unfolded_panel(raw,unfolded_files[system,weight,cent],n,factors)
                current[key]=p;save_panel(backing,p);panels_report.append(p['report'])
            for (cent,jet),pdf in pdfs.items():
                fig=plt.figure(figsize=(14.8,13.7));grid=fig.add_gridspec(2,2,left=0.075,right=0.975,bottom=0.14,top=0.87,wspace=0.21,hspace=0.26)
                signed=[]
                for row,system in enumerate(('OO','pp')):
                    for col,weight in enumerate((1,2)):
                        p=current[system,weight,cent if system=='OO' else (-1,100),jet]
                        if draw_panel(fig,grid[row,col],p):signed.append(p['identifier'])
                fig.suptitle(f'Unfolded EEC decomposition — DIAGNOSTIC — iteration N={n}',fontsize=17.5,y=0.98,fontweight='bold')
                fig.text(0.5,0.948,rf'OO {cent[0]}–{cent[1]}% + pp reference | ${jet[0]}<p_{{T}}^{{\rm jet}}<{jet[1]}$ GeV | $p_{{T}}^{{\rm track}}>2$ GeV',ha='center',fontsize=12)
                handles=[Line2D([0],[0],color=COLORS[k],lw=1.6,ls='--' if k.startswith('background') else '-',label=LABELS[k]) for k in COMPONENTS]
                fig.legend(handles=handles,loc='center',bbox_to_anchor=(0.5,0.915),ncol=5,frameon=False,fontsize=9,handlelength=2.3,columnspacing=1.4)
                fig.text(0.5,0.091,r'$B_{\rm scaled}=B_{\rm raw}\,[\int U/\int R]_{\rm all\ regular\ bins}\,K(N)$;  $S=U-B_{\rm scaled}$. Common normalization: $\int U\,d\Delta R$ over native bins 4–27.',ha='center',fontsize=9)
                fig.text(0.5,0.071,'WARNING: iteration-dependent background factors; no iteration frozen, no final measurement qualification. Undefined factors: corresponding B/S omitted.',ha='center',fontsize=8.8,color='#9a4f0b')
                fig.text(0.5,0.043,'Errors: fixed-response U covariance and approximate independent native background errors. Shared raw/U/B covariance, response statistics,\nK/yield-ratio/normalization uncertainties omitted. Ratios: central values only; nonpositive mixed denominators masked.',ha='center',fontsize=8.5,linespacing=1.4,color='0.3')
                pdf.savefig(fig);plt.close(fig)
                pages_report.append(dict(iteration=n,centrality=list(cent),jet_pt_GeV=list(jet),signed_scale_panels=signed))
            backing.Flush()
            print(f'Saved diagnostic iteration N={n}: nine PDF pages, 24 unique ROOT panels',flush=True)
    products=[dict(path=str(path),pages=20,size_bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest()) for path in pdf_paths.values()]
    metadata=dict(stage='unfolded_iteration_dependent_diagnostics',frozen_iteration=None,final_measurement_qualified=False,
                  iterations=list(range(1,21)),figures=products,backing_root=str(root_path),factor_file=str(args.factors.resolve()),
                  factor_file_sha256=hashlib.sha256(args.factors.read_bytes()).hexdigest(),normalization='Common U Integral(4,27,width)',
                  scaled_background='Braw * [Integral(U,width)/Integral(R,width) over all regular angular bins] * derived diagnostic K(N)',
                  unique_panels=len(panels_report),panels=panels_report,pages=pages_report,
                  uncertainty_scope='Conditional fixed-response U full covariance; approximate diagonal B covariance and signal covariance C_S=C_U+C_B (independent-component approximation); missing shared raw/U/B, response training, K/yield-ratio/normalization terms',
                  validation=dict(all_contents_errors_covariance_finite=True,angular_axes_match=True,U_B_S_relative_tolerance=1e-12,
                                  native_full_U_covariance_retained=True,pdf_count=9,pages_each=20))
    metadata['N2_control_figures']=render_n2_controls(metadata,args.figure_dir,backing=backing)
    backing.cd();ROOT.TObjString(json.dumps(metadata,allow_nan=False)).Write('metadata_json');backing.Close()
    with json_path.open('x') as handle:json.dump(metadata,handle,indent=2,allow_nan=False);handle.write('\n')
    for f in [*raw_files.values(),*unfolded_files.values()]:f.Close()
    print('Completed nine 20-page PDFs and backing ROOT/JSON',flush=True)


if __name__=='__main__':main()
