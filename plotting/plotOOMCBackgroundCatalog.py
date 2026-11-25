#!/usr/bin/env python3
"""Complete, deduplicated OO GenGen background catalog; native inputs remain read-only."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import json
import hashlib
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile

import ROOT
import plotOOMC20261120Background as base
import plotOOMCClosureGrid as grid

REPO=base.REPO
REQUESTS=[.5,1.,1.5,2.,2.5,3.]
EFFECTIVE=[2.,2.5,3.]
JETS=list(zip(grid.JET_EDGES,grid.JET_EDGES[1:]))+[(40,5020)]
ARCHIVE=REPO/'figures/bkup/OOMC_20261120_background'
SOURCE_DIR=REPO/'projected/OOMC_20261120/complete/OO_MC_split_GenGen_allCones_fast/projections/raw'
EXTRA_READS={'Rjet':(1,-1),'Rself':(2,-1),'RPP':(1,0),'RPH':(1,1),'RHP':(1,2),'RHH':(1,3),'RselfHH':(2,3)}
DERIVED={}
for method,pairs in [('mix',(3,5)),('perp',(8,10))]:
    for label,origin in [('PH',1),('HH',3)]:
        for i,pair in enumerate(pairs,1):EXTRA_READS[f'{method}_{label}{i}']=(pair,origin)
    DERIVED[method+'_Javg']={method+'_JC1':.5,method+'_JC2':.5}
    DERIVED[method+'_sameAvg']={method+'_C1C1':.5,method+'_C2C2':.5}
    DERIVED[method+'_negativeCross']={method+'_C1C2':-1.}
    DERIVED[method+'_PHavg']={method+'_PH1':.5,method+'_PH2':.5}
    DERIVED[method+'_HHresidual']={method+'_HH1':.5,method+'_HH2':.5,method+'_C1C2':-1.}
    DERIVED[method+'_HHestimate']={method+'_HH1':.5,method+'_HH2':.5,method+'_C1C2':-1.,method+'_C1C1':.5,method+'_C2C2':.5}
# Use origin-resolved terms for each component test. In particular, perpendicular
# cones need not be pure Hijing: avoid assigning their all-origin terms to HH.
for method,pairs in [('mix',(3,5,4,7,6)),('perp',(8,10,9,12,11))]:
    for component,origin in [('PP',0),('PH',1),('HH',3)]:
        terms={}
        for label,pair,coefficient in zip(['JC1','JC2','C1C1','C2C2','C1C2'],pairs,[.5,.5,.5,.5,-1.]):
            key=f'{method}_{label}_{component}'
            EXTRA_READS[key]=(pair,origin);terms[key]=coefficient
        DERIVED[f'{method}_{component}estimate']=terms

DERIVED['truthSum']={'PP':1.,'PH':1.,'HH':1.}
DERIVED['RoriginSum']={'RPP':1.,'RPH':1.,'RHP':1.,'RHH':1.}

# Each tuple is (identifier, title, upper curves, lower ratios, lower label).
PANELS=[
 ('truth_decomposition','Same-jet truth decomposition',
  [('T','Total',1),('PP','Pythia-Pythia',1),('PH','Pythia-Hijing',2),('HH','Hijing-Hijing',4)],
  [('PP','T','PP / total',1),('PH','T','PH / total',2),('HH','T','HH / total',4)],'Fraction of total'),
 ('mixed_estimator_terms','Mixed-cone signed terms',
  [('Btrue','True background',1),('mix_Javg','0.5 (JC1 + JC2)',2),('mix_sameAvg','0.5 (C1C1 + C2C2)',4),('mix_negativeCross','- C1C2',6),('Bmix','Full mixed estimate',8)],
  [('mix_Javg','Btrue','Jet-cone / truth',2),('mix_sameAvg','Btrue','Same-cone / truth',4),('mix_negativeCross','Btrue','-Cross-cone / truth',6)],'Term / B_{true}'),
 ('perpendicular_estimator_terms','Perpendicular-cone signed terms',
  [('Btrue','True background',1),('perp_Javg','0.5 (JC1 + JC2)',2),('perp_sameAvg','0.5 (C1C1 + C2C2)',4),('perp_negativeCross','- C1C2',6),('Bperp','Full perpendicular estimate',8)],
  [('perp_Javg','Btrue','Jet-cone / truth',2),('perp_sameAvg','Btrue','Same-cone / truth',4),('perp_negativeCross','Btrue','-Cross-cone / truth',6)],'Term / B_{true}'),
 ('PH_component_closure','Pythia-Hijing component',
  [('PH','True Pythia-Hijing',1),('mix_PHestimate','Mixed PH estimate',2),('perp_PHestimate','Perpendicular PH estimate',4),('RPH','Reflected PH (raw)',6)],
  [('mix_PHestimate','PH','Mixed / truth',2),('perp_PHestimate','PH','Perpendicular / truth',4),('RPH','PH','Raw reflected / truth',6)],'Component / truth'),
 ('HH_component_closure','Hijing-Hijing component',
  [('HH','True Hijing-Hijing',1),('mix_HHestimate','Mixed full HH estimate',2),('perp_HHestimate','Perpendicular full HH',4),('RselfHH','Reflected same-cone HH',6)],
  [('mix_HHestimate','HH','Mixed / truth',2),('perp_HHestimate','HH','Perpendicular / truth',4),('RselfHH','HH','Reflected same-cone / truth',6)],'Component / truth'),
 ('jet_cone_symmetry','Jet-cone symmetry',
  [('mix_JC1','Mixed: jet-cone 1',2),('mix_JC2','Mixed: jet-cone 2',6),('perp_JC1','Perpendicular: jet-cone 1',4),('perp_JC2','Perpendicular: jet-cone 2',8)],
  [('mix_JC2','mix_JC1','Mixed: 2 / 1',2),('perp_JC2','perp_JC1','Perpendicular: 2 / 1',4)],'Second cone / first cone'),
 ('same_cone_symmetry','Same-cone symmetry',
  [('mix_C1C1','Mixed: same-cone 1',2),('mix_C2C2','Mixed: same-cone 2',6),('perp_C1C1','Perpendicular: same-cone 1',4),('perp_C2C2','Perpendicular: same-cone 2',8)],
  [('mix_C2C2','mix_C1C1','Mixed: 2 / 1',2),('perp_C2C2','perp_C1C1','Perpendicular: 2 / 1',4)],'Second cone / first cone'),
 ('reflected_raw_diagnostic','Raw reflected (uncalibrated)',
  [('Btrue','True background',1),('Rjet','Jet-reflected pairs (raw)',6),('Rself','Same-reflected pairs (raw)',4)],
  [('Rjet','Btrue','Jet-reflected / true background',6),('Rself','Btrue','Same-reflected / true background',4)],'Raw / B_{true}'),
 ('reflected_origin_decomposition','Reflected origins (uncalibrated)',
  [('Rjet','All jet-reflected pairs',1),('RPP','Pythia-Pythia',2),('RPH','Pythia-Hijing',4),('RHP','Hijing-Pythia',6),('RHH','Hijing-Hijing',8)],
  [('RPP','Rjet','PP / total',2),('RPH','Rjet','PH / total',4),('RHP','Rjet','HP / total',6),('RHH','Rjet','HH / total',8)],'Fraction of total'),
]
FAMILIES=['background_closure','signal_closure']+[p[0] for p in PANELS]


def histpath(pair,c,j,t,suffix=''):
    name=base.PAIRS[pair] if isinstance(pair,int) else pair
    return f'energyEnergyCorrelator/{name}/energyEnergyCorrelator{name}_C{c}T{t}'+(f'J{j}' if j<10 else '')+suffix


def configured_macro():
    source=grid.configure_macro()
    source=base.replace(source,'lower->GetYaxis()->SetRangeUser(0.8,1.1);',
        'lower->GetYaxis()->SetRangeUser(ratioLow-padding,ratioHigh+(ratioLegend?0.32*(ratioHigh-ratioLow):padding));')
    source=source.replace('ratio_range=0.8,1.1','ratio_range=all_visible_points_and_errors')
    source=base.replace(source,'bool negative=false,topLegend=false;','bool negative=false,topLegend=true;')
    source=base.replace(source,'TLegend legend(backgroundPanel?0.60:(many?0.28:0.32),','TLegend legend(0.20,')
    source=base.replace(source,'    kPairNames[pair],kPairNames[pair],sample.cent,sample.track,sample.jet);',
        '    kPairNames[pair],kPairNames[pair],sample.cent,sample.track,sample.jet);\n  if(sample.jet==sample.card->GetNJetPtBinsEEC()) path.ReplaceAll(Form("J%d",sample.jet),"");')
    source=base.replace(source,'s.jet=s.card->FindBinIndexJetPtEEC(jetLow,jetHigh); s.track=',
        's.jet=s.card->FindBinIndexJetPtEEC(jetLow,jetHigh);\n  if(s.jet<0 && jetLow==40. && jetHigh==5020.) s.jet=s.card->GetNJetPtBinsEEC();\n  s.track=')
    source=base.replace(source,'s.jet<s.card->GetNJetPtBinsEEC() && s.track>=0','s.jet<=s.card->GetNJetPtBinsEEC() && s.track>=0')
    extra=[]
    for name,(pair,origin) in EXTRA_READS.items():extra.append(f'  read(s,"{name}",{pair},{origin});')
    for name,terms in DERIVED.items():
        first,*rest=list(terms.items())
        extra.append(f'  clone(s.raw,*s.raw.at("{first[0]}"),"{name}",{first[1]});')
        for key,coefficient in rest:extra.append(f'  s.raw.at("{name}")->Add(s.raw.at("{key}").get(),{coefficient});')
    extra.append('  for(int b=0;b<s.raw.at("Rjet")->GetNcells();++b) require(std::abs(s.raw.at("Rjet")->GetBinContent(b)-s.raw.at("RoriginSum")->GetBinContent(b))<=1.e-7*std::max(1.,std::abs(s.raw.at("Rjet")->GetBinContent(b))),"Reflected origin sum mismatch");')
    source=base.replace(source,'  s.totalArea=area(*s.raw.at("T"));','\n'.join(extra)+'\n  s.totalArea=area(*s.raw.at("T"));')
    start=source.index('  if(output.trackMin+1.e-6<output.effectivePairPtMin) {')
    end=source.index('  for(const auto& curve:curves) legend.AddEntry',start)
    source=source[:start]+'''  legend.AddEntry((TObject*)nullptr,Form("Effective pair floor: %g GeV, n = %.0f",output.effectivePairPtMin,output.weightExponent),"");
  if(output.effectivePairPtMin==2.) legend.AddEntry((TObject*)nullptr,"Requests: 0.5 / 1 / 1.5 / 2 GeV","");
'''+source[end:]
    # Each diagnostic keeps the validated draw/ratio implementation and shared normalization.
    lines=['void catalogPanels(Output& out,Sample& mc,double rho) {',
           '  const TString heading="Pythia+Hijing OO 5.36 TeV";',
           '  const TString centrality=Form("Cent: %.0f#minus%.0f%%",mc.centLow,mc.centHigh);']
    for family,title,curves,ratios,ylabel in PANELS:
        cs=','.join('{mc.h('+json.dumps(key)+'),'+json.dumps(label)+f',{color},kOpenSquare}}' for key,label,color in curves)
        rs=','.join('{mc.h('+json.dumps(a)+'),mc.h('+json.dumps(b)+'),'+json.dumps(a+'_over_'+b)+f',{color},kOpenSquare,'+json.dumps(label)+',rho}' for a,b,label,color in ratios)
        lines.append('  draw(out,mc.id+'+json.dumps('_'+family)+',heading,centrality+'+json.dumps('; '+title)+',"Common total-area normalization; histogram errors; approximate shared-component ratio covariance",{'+cs+'},{'+rs+'},"EEC (common total area)",'+json.dumps(ylabel)+');')
    lines.append('}')
    source=base.replace(source,'} // namespace OOppJussi','\n'.join(lines)+'\n\n} // namespace OOppJussi')
    source=base.replace(source,'    closurePanels(out,*oomc,sameSampleRho);','    closurePanels(out,*oomc,sameSampleRho);\n    catalogPanels(out,*oomc,sameSampleRho);')
    start=source.index('    std::string command="pdfunite";')
    end=source.index('    out.root->Write();',start)
    source=source[:start]+source[end:]
    return source


def check_aliases(source):
    count=0
    for c in range(5):
        for j in range(11):
            for pair in base.PAIRS:
                for suffix in grid.SUFFIXES:
                    reference=base.get(source,histpath(pair,c,j,3,suffix))
                    expected=[(reference.GetBinContent(b),reference.GetBinError(b)) for b in range(reference.GetNcells())]
                    for t in [0,1,2]:
                        actual=base.get(source,histpath(pair,c,j,t,suffix))
                        base.require(expected==[(actual.GetBinContent(b),actual.GetBinError(b)) for b in range(actual.GetNcells())],f'Low-threshold alias mismatch {c}/{j}/{t}/{pair}/{suffix}')
                        count+=reference.GetNcells()
    return count


def integrated_input(source,target):
    out=base.opened(target,'RECREATE');card=out.mkdir('JCard')
    for key in base.get(source,'JCard').GetListOfKeys():
        card.cd()
        if key.GetName()=='CentralityBinEdges':
            v=ROOT.TVectorT('float')(1,2);v[1],v[2]=0.,100.;v.Write(key.GetName())
        else:key.ReadObj().Write(key.GetName())
    out.cd();base.get(source,'nEvents').Write('nEvents')
    ROOT.TNamed('DerivedSelection','Exact raw C1+C2+C3+C4 sum; all native jet selections and distinct effective pair thresholds 2,2.5,3 GeV; requested lower thresholds alias 2 GeV.').Write()
    root=out.mkdir('energyEnergyCorrelator')
    for pair in base.PAIRS:
        dest=root.mkdir(pair)
        for t in [3,4,5]:
            for j in range(11):
                for suffix in grid.SUFFIXES:
                    parts=[base.get(source,histpath(pair,c,j,t,suffix)) for c in range(1,5)]
                    h=parts[0].Clone(histpath(pair,0,j,t,suffix).split('/')[-1]);h.SetDirectory(0)
                    for p in parts[1:]:h.Add(p)
                    for b in range(h.GetNcells()):
                        base.close(h.GetBinContent(b),sum(p.GetBinContent(b) for p in parts),'integrated centrality contents')
                        base.close(h.GetBinError(b)**2,sum(p.GetBinError(b)**2 for p in parts),'integrated centrality errors')
                    dest.cd();h.Write()
    out.Close()


def inspect_selection(source,c,j,t):
    hs=[base.get(source,histpath(0,c,j,t,s)) for s in grid.SUFFIXES]
    for b in range(hs[0].GetNcells()):
        base.close(hs[0].GetBinContent(b),sum(hs[k].GetBinContent(b) for k in [1,2,4]),'truth decomposition contents')
        base.close(hs[0].GetBinError(b)**2,sum(hs[k].GetBinError(b)**2 for k in [1,2,4]),'truth decomposition errors')
        base.close(hs[2].GetBinContent(b),hs[3].GetBinContent(b),'same-jet S1/S2 duplicate')
    area=hs[0].Integral(hs[0].FindBin(.0081),hs[0].FindBin(.3899),'width')
    if area>0:return 'populated',area
    base.close(area,0.,'empty area')
    for pair in base.PAIRS:
        for suffix in grid.SUFFIXES:
            h=base.get(source,histpath(pair,c,j,t,suffix))
            base.require(all(h.GetBinContent(b)==0. and h.GetBinError(b)==0. for b in range(h.GetNcells())),'Unexpected nonempty subthreshold pairing')
    return 'empty',area


def empty_pdf(row,folder):
    canvas=ROOT.TCanvas('empty_selection','',800,800)
    text=ROOT.TLatex();text.SetNDC();text.SetTextFont(42);text.SetTextSize(.031)
    low,high=row['centrality'];jl,jh=row['jet_pt'];floor=row['effective_pair_pt_min']
    lines=['Pythia+Hijing OO 5.36 TeV, GenGen, R = 0.4',f'Centrality {low}#minus{high}%, n = {row["weight_exponent"]}',f'{jl} < jet p_{{T}} < {jh} GeV',f'Effective pair floor: {floor:g} GeV',
           'Requested thresholds: '+', '.join(f'{v:g}' for v in row['requested_track_thresholds'])+' GeV',
           'Empty selection: production jet p_{T} > 40 GeV',
           'All stored pairing contents and errors are zero.',
           'No normalization, ratio, or closure is defined.']
    for i,line in enumerate(lines):text.DrawLatex(.08,.91-.085*i,line)
    canvas.SaveAs(str(folder/'empty_selection.pdf'));canvas.Close()
    (folder/'empty_selection.json').write_text(json.dumps(row,indent=2)+'\n')


def expected_histograms(numeric,source):
    expected={}
    for key in base.get(numeric,'OO_MC/source_histogram_paths').GetListOfKeys():
        h=base.get(source,key.ReadObj().GetTitle())
        expected[key.GetName()]=[(h.GetBinContent(b),h.GetBinError(b)**2) for b in range(h.GetNcells())]
    derived={}
    for method in ['mix','perp']:
        derived['B'+method]={method+'_JC1':.5,method+'_JC2':.5,method+'_C1C1':.5,method+'_C2C2':.5,method+'_C1C2':-1.}
        derived['S'+method]={'T':1.,**{k:-v for k,v in derived['B'+method].items()}}
    derived['Btrue']={'PH':1.,'HH':1.}
    derived.update(DERIVED)
    for name,terms in derived.items():
        expected[name]=[(sum(coef*expected[k][b][0] for k,coef in terms.items()),sum(coef**2*expected[k][b][1] for k,coef in terms.items())) for b in range(len(expected['T']))]
    return expected


def validate_numeric(folder,source,row):
    f=base.opened(folder/'numerical_histograms.root');expected=expected_histograms(f,source)
    total=base.get(f,'OO_MC/raw/T');first,last=total.FindBin(.0081),total.FindBin(.3899)
    def area(name):return sum(expected[name][b][0]*total.GetBinWidth(b) for b in range(first,last+1))
    for level in ['raw','common_total_area','unit_signal_area']:
        for key in base.get(f,'OO_MC/'+level).GetListOfKeys():
            h=key.ReadObj();name=key.GetName();scale=1. if level=='raw' else area('T' if level=='common_total_area' else name)
            for b,(value,variance) in enumerate(expected[name]):
                base.close(h.GetBinContent(b),value/scale,'saved histogram contents')
                base.close(h.GetBinError(b),math.sqrt(variance)/scale,'saved histogram errors')
    for name,wanted in [('weight_exponent',row['weight_exponent']),('track_pt_min',row['effective_pair_pt_min']),('effective_pair_pt_min',row['effective_pair_pt_min']),('production_min_pair_track_pt',2.),('jet_index',row['jet_index']),('centrality_index',row['centrality_index'])]:base.close(base.get(f,'OO_MC/'+name).GetVal(),wanted,'selection '+name)
    points={};limits={};summary=[]
    for key in base.get(f,'canvases').GetListOfKeys():
        canvas=key.ReadObj();pads=[o for o in canvas.GetListOfPrimitives() if o.InheritsFrom('TPad')]
        base.require(len(pads)==2,'Expected split canvas')
        lower=pads[1];frames=[o for o in lower.GetListOfPrimitives() if o.InheritsFrom('TH1')]
        base.require(len(frames)>=1,'Expected ratio frame')
        base.require(all((h.GetMinimum(),h.GetMaximum())==(frames[0].GetMinimum(),frames[0].GetMaximum()) for h in frames),'Ratio frame copies disagree')
        limits[key.GetName()]=(frames[0].GetMinimum(),frames[0].GetMaximum())
        canvas.Close()
    with (folder/'ratio_bins.csv').open() as stream:
        for entry in csv.DictReader(stream):
            a,sa,b,sb=[float(entry[k]) for k in ['numerator','numerator_error','denominator','denominator_error']]
            ak,bk=entry['ratio'].split('_over_');bin_index=int(entry['bin'])
            ah,bh=[base.get(f,'OO_MC/common_total_area/'+k) for k in [ak,bk]]
            for value,wanted in [(a,ah.GetBinContent(bin_index)),(sa,ah.GetBinError(bin_index)),(b,bh.GetBinContent(bin_index)),(sb,bh.GetBinError(bin_index))]:base.close(value,wanted,'ratio inputs')
            covariance=min(sa*sa,sb*sb);base.close(float(entry['covariance']),covariance,'ratio covariance')
            if b<=0:base.require(entry['status']=='masked_nonpositive_denominator','Nonpositive denominator must be masked');continue
            ratio=a/b;variance=(sa*sa+ratio*ratio*sb*sb-2*ratio*covariance)/(b*b)
            base.require(variance>=-1.e-12,'Invalid ratio variance');error=math.sqrt(max(0.,variance))
            base.close(float(entry['value']),ratio,'ratio value');base.close(float(entry['error']),error,'ratio error')
            name='ratios/'+entry['figure']+'/'+entry['ratio'];graph=base.get(f,name);point=points.get(name,0)
            base.close(graph.GetPointY(point),ratio,'ratio graph value');base.close(graph.GetErrorY(point),error,'ratio graph error');points[name]=point+1
            x=float(entry['x']);low,high=limits[entry['figure']]
            if .008<=x<=.39:base.require(low<=ratio-error+1.e-10 and high>=ratio+error-1.e-10,'Visible ratio/error clipped')
    for name,count in points.items():base.close(base.get(f,name).GetN(),count,'ratio graph count')
    # Exact baseline values from the archived validated closure wherever the old coverage exists.
    cl,ch=row['centrality'];jl,jh=row['jet_pt'];power=row['weight_exponent'];track=row['effective_pair_pt_min']
    old=ARCHIVE/f'n{power}'/('closure_grid' if power==1 and row['jet_index']<10 else 'closure')/f'centrality{cl}to{ch}/jet{jl}to{jh}'
    if power==1 and row['jet_index']<10:old=old/f'track{grid.token(track)}'
    baseline=old/'histogram_bins.csv'
    if baseline.exists() and (power==1 and row['jet_index']<10 or track==2.):
        with baseline.open() as stream:
            for entry in csv.DictReader(stream):
                h=base.get(f,'OO_MC/'+entry['scale']+'/'+entry['histogram']);b=int(entry['bin'])
                base.close(h.GetBinContent(b),float(entry['content']),'archived baseline contents')
                base.close(h.GetBinError(b),float(entry['error']),'archived baseline errors')
        summary.append({'path':str(baseline),'sha256':base.digest(baseline)})
    row['raw_integrals_in_normalization_domain']={name:area(name) for name in ['T','PP','PH','HH','Btrue','Bmix','Bperp','Smix','Sperp','Rjet','Rself']}
    row['integral_ratios']={a+'_over_'+b:(area(a)/area(b) if area(b)>0. else None) for a,b in [('Bmix','Btrue'),('Bperp','Btrue'),('Smix','PP'),('Sperp','PP'),('Rjet','Btrue')]}
    f.Close();return summary,limits


def pages(path):
    text=subprocess.check_output(['pdfinfo',str(path)],text=True,stderr=subprocess.DEVNULL)
    return int(re.search(r'^Pages:\s+(\d+)',text,re.M)[1])


def write_reflected_qa(output):
    """Stored reflected-cone jet contamination QA; independent of EEC weight power."""
    catalog=json.loads((output/'manifest.json').read_text())
    base.require(catalog.get('status') in ['PASS','UPDATING_REFLECTED_QA'],'Reflected QA requires a completed background catalog')
    catalog['status']='UPDATING_REFLECTED_QA';(output/'manifest.json').write_text(json.dumps(catalog,indent=2)+'\n')
    destination=output/'reflected_cone_qa';destination.mkdir(exist_ok=True)
    sources={n:base.opened(SOURCE_DIR/f'n{n}_processed.root') for n in [1,2]}
    archive=REPO/'projected/OOMC_20261120/provenance/new_gengen_input_audit/controls/analysis_payload.tar.gz'
    with tarfile.open(archive,'r:gz') as bundle:code=bundle.extractfile('analysis/src/EECAnalyzer.cxx').read()
    code_sha=hashlib.sha256(code).hexdigest()
    base.require(code_sha=='2e0eb103eb83db222c917025d55bd85a39de958aeb36795d817b3681733475f7','Frozen runtime source identity mismatch')
    base.require(b'if(reflectedConeJetPt < 25) continue;' in code and b'fhJetPtInReflectedCone->Fill(fillerReflectedConeQA, fTotalEventWeight)' in code,'Reflected QA source semantics mismatch')
    (output/'provenance/frozen_EECAnalyzer.cxx').write_bytes(code)
    metadata={'status':'RUNNING','source_paths':{n:str(SOURCE_DIR/f'n{n}_processed.root') for n in [1,2]},
        'source_sha256':{n:base.digest(SOURCE_DIR/f'n{n}_processed.root') for n in [1,2]},
        'quantity':'Stored event-weighted counts; no bin-width or per-jet rescaling.',
        'scope':'Reflected-cone generator jets with pT>=25 GeV and DeltaR<=0.4, around selected signal jets with pT>40 GeV; native centrality bins and their raw 0-100% sum.',
        'deduplication':'n1 and n2 QA histogram contents and errors verified exactly identical; rendered once.',
        'frozen_runtime_source':{'archive':str(archive),'member':'analysis/src/EECAnalyzer.cxx','sha256':code_sha,'snapshot':'provenance/frozen_EECAnalyzer.cxx'},
        'source_code_evidence':'EECAnalyzer.cxx reflected-cone QA loop applies pT>=25 GeV and fTotalEventWeight; EECHistogramManager projects without bin-width normalization.',
        'histograms':[],'contamination_fractions':[]}
    root=base.opened(destination/'numerical_histograms.root','RECREATE')
    bins=[];pdfs=[];items=[]
    for variable,label in [('jetNumberInReflectedCone','Number of jets in reflected cone'),('jetPtInReflectedCone','Jet p_{T} in reflected cone (GeV)')]:
        for c in range(5):
            a=base.get(sources[1],f'reflectedConeQA/{variable}_C{c}');b=base.get(sources[2],f'reflectedConeQA/{variable}_C{c}')
            base.require([(a.GetBinContent(i),a.GetBinError(i)) for i in range(a.GetNcells())]==[(b.GetBinContent(i),b.GetBinError(i)) for i in range(b.GetNcells())],'QA differs between n1 and n2')
            if c==0:base.require(all(a.GetBinContent(i)==0 and a.GetBinError(i)==0 for i in range(a.GetNcells())),'Nonempty sentinel QA')
        for centrality in base.CENTRALITIES:
            c=0 if centrality==(0,100) else base.CENTRALITIES.index(centrality)+1
            indices=list(range(1,5)) if c==0 else [c];cl,ch=centrality
            name=f'{variable}_centrality{cl}to{ch}'
            parts=[base.get(sources[1],f'reflectedConeQA/{variable}_C{i}') for i in indices]
            histogram=parts[0].Clone(name);histogram.SetDirectory(0)
            for part in parts[1:]:histogram.Add(part)
            for i in range(histogram.GetNcells()):
                base.close(histogram.GetBinContent(i),sum(p.GetBinContent(i) for p in parts),'QA contents')
                base.close(histogram.GetBinError(i)**2,sum(p.GetBinError(i)**2 for p in parts),'QA squared errors')
                bins.append([variable,cl,ch,i,histogram.GetBinLowEdge(i),histogram.GetBinLowEdge(i+1),histogram.GetBinContent(i),histogram.GetBinError(i)])
            if variable=='jetPtInReflectedCone':base.require(histogram.GetBinContent(0)==0.,'Unexpected below-range reflected-jet content')
            total=histogram.Integral(0,histogram.GetNbinsX()+1)
            base.require(total>0,'Unexpected empty reflected-cone QA selection')
            canvas=ROOT.TCanvas(name,name,800,700);canvas.SetLeftMargin(.16);canvas.SetRightMargin(.05);canvas.SetTopMargin(.30);canvas.SetBottomMargin(.13)
            ROOT.gStyle.SetOptStat(0);histogram.SetStats(False);histogram.SetTitle('');histogram.SetLineColor(ROOT.kAzure+2);histogram.SetMarkerColor(ROOT.kAzure+2);histogram.SetMarkerStyle(20)
            histogram.GetXaxis().SetTitle(label);histogram.GetXaxis().SetTitleOffset(1.35);histogram.GetYaxis().SetTitle('Weighted entries per bin');histogram.GetYaxis().SetTitleOffset(1.7)
            canvas.SetLogy(True)
            if variable=='jetPtInReflectedCone':canvas.SetLogx(True)
            histogram.Draw('E1 HIST')
            text=ROOT.TLatex();text.SetNDC();text.SetTextFont(42);text.SetTextSize(.033)
            for y,line in [(.94,'Pythia+Hijing OO 5.36 TeV, GenGen'),(.89,f'Centrality {cl}#minus{ch}%, R = 0.4'),(.84,'Reflected-cone jets: p_{T} #geq 25 GeV'),(.79,'Selected signal jets: p_{T} > 40 GeV'),(.74,'Identical n = 1 and n = 2 QA; no EEC track cut applied')]:text.DrawLatex(.17,y,line)
            path=destination/(name+'.pdf');canvas.SaveAs(str(path));root.cd();histogram.Write(name);canvas.Write('canvas_'+name);canvas.Close()
            row={'path':str(path.relative_to(output)),'family':'reflected_cone_qa','pages':1,'sha256':base.digest(path),'bytes':path.stat().st_size,'centrality':list(centrality),'variable':variable}
            items.append(row);pdfs.append(path);metadata['histograms'].append({'variable':variable,'centrality':list(centrality),'source_indices':indices,'pdf':row['path'],'weighted_total':total})
            if variable=='jetNumberInReflectedCone':
                zero=histogram.GetBinContent(histogram.FindFixBin(0.));positive=histogram.Integral(histogram.FindFixBin(1.),histogram.GetNbinsX()+1)
                base.close(zero+positive,total,'QA zero/nonzero partition')
                metadata['contamination_fractions'].append({'centrality':list(centrality),'weighted_selected_cones':total,'weighted_cones_with_jet_pt_ge25':positive,'fraction_with_jet_pt_ge25':positive/total})
    root.cd();ROOT.TNamed('provenance',json.dumps({k:v for k,v in metadata.items() if k!='status'})).Write();root.Close()
    for n,f in sources.items():f.Close();base.require(base.digest(SOURCE_DIR/f'n{n}_processed.root')==metadata['source_sha256'][n],'QA native input changed')
    with (destination/'histogram_bins.csv').open('w') as stream:
        writer=csv.writer(stream);writer.writerow(['histogram','centrality_low','centrality_high','bin','low_edge','high_edge','content','error']);writer.writerows(bins)
    with (destination/'contamination_fractions.csv').open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(metadata['contamination_fractions'][0]));writer.writeheader();writer.writerows(metadata['contamination_fractions'])
    combined=destination/'reflected_cone_qa_all_centralities.pdf';base.assemble(pdfs,combined)
    items.append({'path':str(combined.relative_to(output)),'family':'reflected_cone_qa','pages':len(pdfs),'sha256':base.digest(combined),'bytes':combined.stat().st_size,'combined':True})
    metadata.update(status='PASS',checks=dict(base.CHECKS),individual_pdfs=len(pdfs),combined_pages=len(pdfs),finished_utc=datetime.now(timezone.utc).isoformat(),numerical_root_sha256=base.digest(destination/'numerical_histograms.root'),numeric_csv_sha256=base.digest(destination/'histogram_bins.csv'))
    (destination/'manifest.json').write_text(json.dumps(metadata,indent=2)+'\n')
    artifacts=json.loads((output/'artifacts.json').read_text());artifacts=[a for a in artifacts if a['family']!='reflected_cone_qa'];artifacts.extend(items);(output/'artifacts.json').write_text(json.dumps(artifacts,indent=2)+'\n')
    manifest=json.loads((output/'manifest.json').read_text());manifest.update(status='PASS',finished_utc=datetime.now(timezone.utc).isoformat(),reflected_cone_qa={'status':'PASS','manifest':'reflected_cone_qa/manifest.json','individual_pdf_count':len(pdfs),'combined_pdf':str(combined.relative_to(output))},total_individual_pdf_count=manifest['individual_pdf_count']+len(pdfs),driver_sha256=base.digest(__file__))
    (output/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');shutil.copy2(__file__,output/'provenance'/Path(__file__).name)
    readme=output/'README.txt';note='\nReflected-cone contamination QA is in reflected_cone_qa/reflected_cone_qa_all_centralities.pdf (10 pages). The stored weighted jet multiplicity and jet-pT distributions are identical for n1/n2 and rendered once; exact bins/errors and weighted contamination fractions are saved alongside. The contamination jets satisfy pT>=25 GeV, independently of the EEC track cut.\n\nRecommended first review: n1/background_closure_all_centralities.pdf, n1/signal_closure_all_centralities.pdf, n1/truth_decomposition_all_centralities.pdf, and the corresponding n2 atlases (120 pages each). The reflected-cone QA atlas above has 10 pages. Other families and the complete background omnibus are listed in artifacts.json.\n'
    if note not in readme.read_text():readme.write_text(readme.read_text()+note)
    print('PASS: 10 reflected-cone QA PDFs and 10-page QA atlas; n1/n2 equality verified',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=REPO/'figures/OOMC/background')
    parser.add_argument('--workers',type=int,default=6)
    parser.add_argument('--reuse-renders',action='store_true')
    parser.add_argument('--qa-only',action='store_true',help='Add/refresh reflected QA on a completed catalog')
    parser.add_argument('--smoke',action='store_true',help='Two populated examples in the given output directory')
    args=parser.parse_args();out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    provenance=out/'provenance';provenance.mkdir(exist_ok=True)
    ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
    if args.qa_only:
        write_reflected_qa(out);return
    macro=provenance/'plotOOppJussiComparison.C';new_macro=configured_macro();same_macro=macro.exists() and macro.read_text()==new_macro;macro.write_text(new_macro)
    for path in [Path(__file__),Path(base.__file__),Path(grid.__file__),REPO/'plotting/plotOOppJussiComparison.C',REPO/'plotting/EECHistogramManager.cxx',REPO/'plotting/EECBackgroundScale.cxx']:
        target=provenance/('original_'+path.name if path.name=='plotOOppJussiComparison.C' else path.name);shutil.copy2(path,target)
    inputs={};handles={};derived={};aliases={};baselines=[];jobs=[];canonical=[];requested=[]
    metadata={'status':'RUNNING','started_utc':datetime.now(timezone.utc).isoformat(),'mode':'GenGen','source_events':99668000,
        'weight_exponents':[1,2],'jet_edges_GeV':grid.JET_EDGES,'includes_native_jet_integrated_slot':True,
        'requested_track_thresholds_GeV':REQUESTS,'distinct_effective_pair_thresholds_GeV':EFFECTIVE,'production_min_pair_track_pt':2.,
        'centralities':base.CENTRALITIES,'formats':['pdf'],'background_methods':7,'families':FAMILIES,
        'normalization':'One common raw same-jet-total width integral, requested Delta r [0.008,0.39], whole stored bins. No background stabilization or separate shape rescaling.',
        'ratio_errors':'Inherited shared-component approximation Cov(A,B)=min(Var(A),Var(B)); not measured event covariance. Marginal errors use independent linear terms. Signed numerators retained; nonpositive denominators masked.',
        'ratio_display':'Autoscale to all finite visible ratio points and their error bars; no fixed narrow closure window.',
        'reflected_policy':'Uncalibrated raw yield/origin diagnostics only. Existing EECBackgroundScale tables support PbPb/pp, not OO; no scaled reflected subtraction or validated reflected closure is claimed.',
        'reference_note':'/eos/home-j/jvelazqu/HIN/Plan/AN2023_081_v13.pdf; sections 7.2-7.4 and 8.1 are conceptual references, not OO calibration constants.',
        'archived_baseline':str(ARCHIVE),'low_threshold_policy':'Requests 0.5, 1, 1.5 GeV alias 2 GeV only after exact equality of all source pairing contents/errors, including flow cells. Canonical PDFs label the effective floor; index.csv retains every requested threshold.'}
    (out/'manifest.json').write_text(json.dumps(metadata,indent=2)+'\n')
    env=os.environ.copy();env['ROOT_INCLUDE_PATH']=str(REPO/'plotting')+':'+env.get('ROOT_INCLUDE_PATH','')
    for power in [1,2]:
        path=SOURCE_DIR/f'n{power}_processed.root';source=base.opened(path);handles[power]=source
        for name,value in [('MinPairTrackPt',2.),('MinJetPtCut',40.),('MaxJetPtCut',5020.),('McCorrelationType',3.),('BackgroundMethods',7.),('MixingDonorIsPureBackground',1.),('WeightExponent',float(power))]:base.require(grid.vector(source,name)==[value],'Unexpected '+name)
        base.require(grid.vector(source,'JetPtBinEdgesEEC')==grid.JET_EDGES,'Unexpected native jet edges')
        base.require(grid.vector(source,'CentralityBinEdges')==[-1,0,30,50,90,100],'Unexpected native centrality edges')
        base.require(grid.vector(source,'TrackPtBinEdgesEEC')[:6]==REQUESTS,'Unexpected native track thresholds')
        base.close(base.get(source,'nEvents').GetBinContent(1),99668000,'source exposure')
        inputs[power]={'path':str(path),'sha256':base.digest(path),'bytes':path.stat().st_size}
        aliases[power]=check_aliases(source)
        target=provenance/f'centrality0to100_n{power}.root';integrated_input(source,target);derived[power]=base.opened(target)
        for centrality in base.CENTRALITIES:
            cl,ch=centrality;c=0 if centrality==(0,100) else base.CENTRALITIES.index(centrality)+1
            selected=derived[power] if c==0 else source;selected_path=target if c==0 else path
            for track in EFFECTIVE:
                t=REQUESTS.index(track);calls=[]
                for j,(jl,jh) in enumerate(JETS):
                    if args.smoke and (centrality!=(0,30) or j!=3 or track!=2.):continue
                    relative=Path(f'n{power}/centrality{cl}to{ch}/jet{jl}to{jh}/track{grid.token(track)}');folder=out/relative;folder.mkdir(parents=True,exist_ok=True)
                    status,area=inspect_selection(selected,c,j,t)
                    row={'id':str(relative),'weight_exponent':power,'centrality':list(centrality),'centrality_index':c,'jet_pt':[jl,jh],'jet_index':j,'native_jet_integrated':j==10,'effective_pair_pt_min':track,'production_min_pair_track_pt':2.,'requested_track_thresholds':[v for v in REQUESTS if max(v,2.)==track],'track_index':t,'status':status,'raw_total_area':area,'folder':str(relative),'source':str(selected_path),'pdfs':{}}
                    canonical.append(row)
                    for request in row['requested_track_thresholds']:requested.append({'weight_exponent':power,'centrality':list(centrality),'jet_pt':[jl,jh],'native_jet_integrated':j==10,'requested_track_pt_min':request,'effective_pair_pt_min':track,'production_min_pair_track_pt':2.,'canonical_selection':str(relative),'status':status})
                    if status=='empty':empty_pdf(row,folder)
                    else:calls.append(f'plotOOppJussiComparison({json.dumps(str(selected_path))},{json.dumps(str(folder))},{jl},{jh},-1.,{cl},{ch},{track});')
                    (folder/'selection_metadata.json').write_text(json.dumps(row,indent=2)+'\n')
                if calls:
                    name=f'batch_n{power}_c{cl}to{ch}_t{grid.token(track)}';wrapper=provenance/(name+'.C');wrapper.write_text('#include "plotOOppJussiComparison.C"\nvoid '+name+'(){\n'+'\n'.join(calls)+'\n}\n');log=provenance/(name+'.log')
                    reusable=args.reuse_renders and same_macro and log.exists() and log.read_text().count(f'figures={len(FAMILIES)}')==len(calls) and 'FAILED' not in log.read_text() and 'Error in <' not in log.read_text()
                    if not reusable:jobs.append((['root','-l','-b','-q',str(wrapper)],REPO,log,env))
        print(f'Prepared n={power}; exact low-threshold alias cells: {aliases[power]}',flush=True)
    print(f'Rendering {len(jobs)} batches; {len(canonical)} distinct selections',flush=True)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures=[pool.submit(base.run,*job) for job in jobs]
        for i,future in enumerate(as_completed(futures),1):future.result();print(f'Rendered {i}/{len(futures)} batches',flush=True)
    canonical.sort(key=lambda r:(r['weight_exponent'],base.CENTRALITIES.index(tuple(r['centrality'])),r['jet_index'],r['effective_pair_pt_min']))
    requested.sort(key=lambda r:(r['weight_exponent'],base.CENTRALITIES.index(tuple(r['centrality'])),JETS.index(tuple(r['jet_pt'])),r['requested_track_pt_min']))
    artifacts=[];atlas={power:{family:[] for family in FAMILIES+['empty_selections','all_background_diagnostics']} for power in [1,2]}
    for i,row in enumerate(canonical,1):
        folder=out/row['folder'];power=row['weight_exponent'];selected=derived[power] if row['centrality_index']==0 else handles[power]
        if row['status']=='populated':
            refs,limits=validate_numeric(folder,selected,row);baselines.extend(refs);row['ratio_display_ranges']=limits
            names=[(family,folder/f'OO_MC_{family}.pdf') for family in FAMILIES]
        else:names=[('empty_selections',folder/'empty_selection.pdf')]
        for family,path in names:
            base.require(path.exists() and pages(path)==1,'Missing one-page diagnostic '+str(path))
            item={'path':str(path.relative_to(out)),'family':family,'pages':1,'sha256':base.digest(path),'bytes':path.stat().st_size,'selection':row['id']}
            artifacts.append(item);row['pdfs'][family]=item['path'];atlas[power][family].append(path);atlas[power]['all_background_diagnostics'].append(path)
        (folder/'selection_metadata.json').write_text(json.dumps(row,indent=2)+'\n')
        if i%30==0:print(f'Validated {i}/{len(canonical)} selections',flush=True)
    all_pages=[]
    for power,families in atlas.items():
        for family,paths in families.items():
            if not paths:continue
            path=out/f'n{power}'/(family+'_all_centralities.pdf');base.assemble(paths,path)
            artifacts.append({'path':str(path.relative_to(out)),'family':family,'pages':len(paths),'sha256':base.digest(path),'bytes':path.stat().st_size,'combined':True})
        all_pages.extend(families['all_background_diagnostics'])
    combined=out/'all_background_diagnostics.pdf';base.assemble(all_pages,combined)
    artifacts.append({'path':combined.name,'family':'all_background_diagnostics','pages':len(all_pages),'sha256':base.digest(combined),'bytes':combined.stat().st_size,'combined':True})
    for power in [1,2]:
        handles[power].Close();derived[power].Close();base.require(base.digest(inputs[power]['path'])==inputs[power]['sha256'],'Native source changed')
    base.require(not list(out.rglob('*.png')),'Unexpected PNG output')
    for request in requested:
        row=next(r for r in canonical if r['id']==request['canonical_selection']);request['pdfs']=row['pdfs']
    metadata.update(status='PASS',finished_utc=datetime.now(timezone.utc).isoformat(),inputs=inputs,canonical_selections=canonical,
        requested_selection_count=len(requested),canonical_selection_count=len(canonical),populated_selection_count=sum(r['status']=='populated' for r in canonical),
        empty_selection_count=sum(r['status']=='empty' for r in canonical),individual_pdf_count=len(all_pages),combined_pages=len(all_pages),
        exact_low_threshold_alias_cells=aliases,checks=base.CHECKS,archived_baseline_tables=baselines,
        driver_sha256=base.digest(__file__),macro_sha256=base.digest(macro),drawing_library_sha256=base.digest(REPO/'plotting/DrawingClasses.so'),
        derived_inputs={power:{'path':str(provenance/f'centrality0to100_n{power}.root'),'sha256':base.digest(provenance/f'centrality0to100_n{power}.root')} for power in [1,2]})
    (out/'manifest.json').write_text(json.dumps(metadata,indent=2)+'\n');(out/'artifacts.json').write_text(json.dumps(artifacts,indent=2)+'\n');(out/'requested_selections.json').write_text(json.dumps(requested,indent=2)+'\n')
    with (out/'index.csv').open('w') as stream:
        fields=['weight_exponent','centrality','jet_pt','native_jet_integrated','requested_track_pt_min','effective_pair_pt_min','production_min_pair_track_pt','canonical_selection','status','pdfs'];writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader();writer.writerows(requested)
    with (out/'integral_summary.csv').open('w') as stream:
        writer=csv.writer(stream);writer.writerow(['selection','metric','value'])
        for row in canonical:
            for group in ['raw_integrals_in_normalization_domain','integral_ratios']:
                for metric,value in row.get(group,{}).items():writer.writerow([row['id'],metric,value])
    (out/'README.txt').write_text('Complete OOMC GenGen background catalog: n=1 and n=2, five centralities, all ten native finite jet bins plus inclusive 40-5020 GeV.\nProduction exposure: 99,668,000 events. All source ROOT files remain read only.\nRequested track thresholds 0.5, 1, 1.5, 2, 2.5, 3 GeV are all indexed. Global MinPairTrackPt=2 GeV makes the first four thresholds exactly identical; the index maps them to one explicitly labeled effective 2 GeV plot set. Real below 2 GeV pairs require reprocessing.\nPopulated selections have eleven individual PDF diagnostics: mixed/perpendicular background and signal closure, same-jet truth decomposition, both signed estimator term decompositions, PH and HH component tests, jet-cone and same-cone symmetry, and raw reflected yield/origin diagnostics.\nReflected plots are uncalibrated: the existing scaling tables cover PbPb/pp and do not validate OO subtraction. Separate PH and HP origins are retained for jet-reflected pairs. Same-jet projected S1 already includes both orders; S2 is not added.\nAll finite visible ratio values and error bars are included in dynamically chosen axes; the old 0.8-1.1 clipping is removed. Display domain is Delta r 0.008-0.39; full native bins and flow cells are retained in ROOT/CSV numerical outputs.\nAll plotted components share the raw same-jet total integral in the closure domain; backgrounds are not stabilized or independently normalized. Ratio uncertainty is the inherited shared-component approximation, not measured event covariance.\nEmpty selections below production MinJetPtCut=40 GeV have explicit status PDFs; no closure is fabricated. The full atlas includes each distinct physical selection once.\nSee index.csv for every request, artifacts.json for PDFs, manifest.json for exact selections/checks/source hashes, and each selection numerical_histograms.root,histogram_bins.csv,ratio_bins.csv.\n')
    (out/'REPRODUCE.txt').write_text('From the repository root:\nfigures/OO_ppRef_background_20261108/run_in_cmssw.sh python3 plotting/plotOOMCBackgroundCatalog.py --workers 6\nOptional --reuse-renders is available and still validates every numeric result.\n')
    if not args.smoke:write_reflected_qa(out)
    print(f'PASS: {len(requested)} requested selections map to {len(canonical)} distinct selections; {len(all_pages)} individual PDFs',flush=True)

if __name__=='__main__':main()
