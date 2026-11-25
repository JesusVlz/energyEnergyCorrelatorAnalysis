#!/usr/bin/env python3
"""Compare the exact six old OO MC closure pages to matching new selections."""
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
os.environ.setdefault('MPLCONFIGDIR', '/tmp/jvelazqu/matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

REPO = Path(__file__).resolve().parents[1]
OUT = REPO/'figures/OOMC_20261120_background/comparison_20261108'
JETS = [(40, 80), (80, 120), (120, 160)]
CHECKS = 0


def close(a, b):
    global CHECKS
    assert math.isfinite(a) and math.isfinite(b) and math.isclose(a,b,rel_tol=2e-10,abs_tol=1e-11), (a,b)
    CHECKS += 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(folder):
    with (folder/'sample_manifest.csv').open() as stream:
        sample = list(csv.DictReader(stream))
    assert len(sample)==1 and sample[0]['mode']=='GenGen'
    sample=sample[0]
    first,last=[int(sample[k]) for k in ['first_normalization_bin','last_normalization_bin']]
    assert (first,last)==(5,27)
    hist={}
    with (folder/'histogram_bins.csv').open() as stream:
        for row in csv.DictReader(stream):
            if row['scale']!='common_total_area': continue
            hist.setdefault(row['histogram'],{})[int(row['bin'])]={k:float(row[k]) for k in ['low_edge','high_edge','content','error']}
    ratios={}
    with (folder/'ratio_bins.csv').open() as stream:
        for row in csv.DictReader(stream):
            ratios.setdefault(row['ratio'],{})[int(row['bin'])]=row
            a,b=row['ratio'].split('_over_');i=int(row['bin'])
            close(float(row['numerator']),hist[a][i]['content'])
            close(float(row['denominator']),hist[b][i]['content'])
            if row['status']=='valid':close(float(row['value']),hist[a][i]['content']/hist[b][i]['content'])
            else:assert hist[b][i]['content']<=0
    areas={name:sum(h[i]['content']*(h[i]['high_edge']-h[i]['low_edge']) for i in range(first,last+1)) for name,h in hist.items()}
    close(areas['T'],1.)
    for i in hist['T']:
        close(hist['T'][i]['content'],hist['PP'][i]['content']+hist['Btrue'][i]['content'])
        for method in ['mix','perp']:
            close(hist['S'+method][i]['content'],hist['T'][i]['content']-hist['B'+method][i]['content'])
    for method in ['mix','perp']:
        f=areas['Btrue']
        close(areas['S'+method]/areas['PP'],1-(areas['B'+method]/f-1)*f/(1-f))
    return dict(folder=folder,sample=sample,hist=hist,ratios=ratios,areas=areas,first=first,last=last)


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    inputs, summary, binrows, pdfs = [],[],[],[]
    figures=[]
    for lo,hi in JETS:
        data={
          'old':load(REPO/f'figures/OO_ppRef_background_20261108/jussi_style/jet{lo}to{hi}'),
          'new':load(REPO/f'figures/OOMC_20261120_background/n1/closure_grid/centrality0to30/jet{lo}to{hi}/track2')}
        for period,d in data.items():
            for name in ['histogram_bins.csv','ratio_bins.csv','sample_manifest.csv']:
                p=d['folder']/name;inputs.append({'period':period,'path':str(p),'sha256':sha(p)})
            row={'jet_low':lo,'jet_high':hi,'production':period,
                 'true_background_fraction':d['areas']['Btrue'],
                 **{f'{a}_over_{b}':d['areas'][a]/d['areas'][b] for a,b in [('Bmix','Btrue'),('Bperp','Btrue'),('Smix','PP'),('Sperp','PP')]}}
            for method in ['mix','perp']:
                for term in ['JC1','JC2','C1C1','C2C2','C1C2']:
                    row[f'{method}_{term}_over_Btrue']=d['areas'][f'{method}_{term}']/d['areas']['Btrue']
            summary.append(row)
        for i in range(5,28):
            for edge in ['low_edge','high_edge']:
                close(data['old']['hist']['T'][i][edge],data['new']['hist']['T'][i][edge])
            for name in ['Bmix_over_Btrue','Bperp_over_Btrue','Smix_over_PP','Sperp_over_PP']:
                old,new=[data[p]['ratios'][name][i] for p in ['old','new']]
                row={'jet_low':lo,'jet_high':hi,'bin':i,'delta_r_low':data['new']['hist']['T'][i]['low_edge'],
                     'delta_r_high':data['new']['hist']['T'][i]['high_edge'],'ratio':name}
                for label,r in [('old',old),('new',new)]:
                    row[label+'_value']=float(r['value']) if r['status']=='valid' else None
                    row[label+'_stored_error']=float(r['error']) if r['status']=='valid' else None
                    row[label+'_status']=r['status']
                row['new_minus_old']=row['new_value']-row['old_value'] if row['new_value'] is not None and row['old_value'] is not None else None
                binrows.append(row)
        for kind in ['background','signal']:
            fig,axes=plt.subplots(2,1,figsize=(8.5,9),sharex=True,gridspec_kw={'height_ratios':[1.3,1]})
            fig.subplots_adjust(left=.11,right=.97,top=.81,bottom=.21,hspace=.25)
            fig.suptitle(f'OO GenGen MC: old vs new {kind} closure\n0–30% centrality, {lo}–{hi} GeV jets, track $p_T>2$ GeV, $n=1$',fontsize=14,y=.98)
            for period in ['old','new']:
                d=data[period]
                for method,color in [('mix','#c62828'),('perp','#1565c0')]:
                    name=('B'+method+'_over_Btrue') if kind=='background' else ('S'+method+'_over_PP')
                    rows=[d['ratios'][name][i] for i in range(5,28)]
                    x=np.array([float(r['x']) for r in rows])
                    y=np.array([float(r['value']) if r['status']=='valid' else np.nan for r in rows])
                    label=f'{period.capitalize()} — '+('mixed cone' if method=='mix' else 'perpendicular cone')
                    for ax in axes:
                        ax.plot(x,y,color=color,linestyle='--' if period=='old' else '-',marker='o' if method=='mix' else 's',
                                markerfacecolor='white' if period=='old' else color,markersize=4,linewidth=1.4,label=label)
            for ax in axes:
                ax.set_xscale('log');ax.set_xlim(.008,.39);ax.axhline(1,color='black',linewidth=.8)
                ax.grid(True,which='major',alpha=.23);ax.set_ylabel('Estimated / true' if kind=='background' else 'Extracted / true')
            if kind=='background':axes[0].set_yscale('log')
            axes[0].set_title('Full central-value range',loc='left',fontsize=10)
            handles,labels=axes[0].get_legend_handles_labels()
            fig.legend(handles,labels,loc='upper center',bbox_to_anchor=(.54,.91),fontsize=9,ncol=2)
            axes[1].set_ylim((.8,1.3) if kind=='background' else (.97,1.02))
            axes[1].set_title('Zoom around closure (out-of-range curves remain visible above)',loc='left',fontsize=9)
            axes[1].set_xlabel(r'$\Delta r$')
            fig.text(.11,.035,'Central values only; original bin errors are retained in comparison_bins.csv.\n'
                     'Old: mixed-cone shape stabilization, ratio ρ = 1 approximation.\n'
                     'New: raw cone shapes, shared-component covariance approximation.\n'
                     'This is a production comparison, not an isolated algorithm-change test.',fontsize=8.3)
            path=OUT/f'jet{lo}to{hi}_{kind}_old_vs_new.pdf'
            fig.savefig(path);figures.append(fig);pdfs.append(path)
    atlas=OUT/'old_vs_new_matched_closure.pdf'
    with PdfPages(atlas) as output:
        for fig in figures:output.savefig(fig);plt.close(fig)
    for name,rows in [('integrated_closure.csv',summary),('comparison_bins.csv',binrows)]:
        with (OUT/name).open('w') as stream:
            w=csv.DictWriter(stream,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for path in pdfs+[atlas]:
        info=subprocess.check_output(['pdfinfo',str(path)],text=True)
        assert int(re.search(r'^Pages:\s+(\d+)',info,re.M)[1])==(6 if path==atlas else 1)
    manifest={'status':'PASS','created_utc':datetime.now(timezone.utc).isoformat(),'selection':{'centrality':[0,30],'track_pt_min':2,'n':1,'jets':JETS},
      'requested_delta_r':[.008,.39],'actual_whole_bin_edges':[data['new']['hist']['T'][5]['low_edge'],data['new']['hist']['T'][27]['high_edge']],
      'integrated_metric':'Ratio of width integrals, not the arithmetic mean of per-bin ratios',
      'inputs':inputs,'checks':CHECKS,'summary':summary,
      'limitations':['Separate productions with differing cards and input pools.','Old mixed-cone pair shapes were stabilized; new curves are raw.',
                     'Stored error models differ and are approximate; no statistical significance assigned.','Original new plots clip ratio display at0.8–1.1; comparison shows full central-value range.'],
      'outputs':[{'path':str(p.relative_to(OUT)),'sha256':sha(p)} for p in pdfs+[atlas]],'source_sha256':sha(Path(__file__))}
    (OUT/'comparison.json').write_text(json.dumps(manifest,indent=2)+'\n')
    shutil.copy2(__file__,OUT/Path(__file__).name)
    (OUT/'README.txt').write_text('Old six-page all_jet_bins.pdf compared with exact new n1/0-30%/track>2 GeV selections.\n'
      'Three jet bins:40-80,80-120,120-160 GeV. Six individual PDFs and a six-page comparison atlas. PDF only.\n'
      'integrated_closure.csv gives ratios of width integrals over the same whole bins used by both source figures.\n'
      'comparison_bins.csv retains every compared central value and its original approximate error; absent old ratios stay masked.\n'
      'Shared full-range axes and a separate unity zoom prevent the newer fixed ratio range from hiding nonclosure.\n'
      'No p-values or joint error significance are inferred; source/card/projection differences must be considered.\n'
      'Reproduce from the repository root: /usr/bin/python3 plotting/compareOOMCBackgroundProductions.py\n')
    print(json.dumps({'status':'PASS','checks':CHECKS,'summary':summary,'output':str(OUT)},indent=2))

if __name__=='__main__':main()
