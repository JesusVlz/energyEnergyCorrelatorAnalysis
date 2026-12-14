#!/usr/bin/env python3
"""Prepare fresh, explicitly threshold-resolved DATA covariance diagnostics.

The producer lineage of the user-supplied DATA remains unverified. This selects
one native stored threshold slice, tests central-value projection identity, and
preserves all historical products; it does not certify covariance semantics.
Run with validation/run3Workflow/offline_runtime.sh. Default stage: prepare.
"""
import argparse
from array import array
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import tempfile
import time

REPO=Path(__file__).resolve().parents[1]
SCOPE='Explicit threshold-resolved covariance; DATA producer lineage unverified'
PAIRS=('SignalConePair','SignalReflectedConePair','ReflectedConePair','SignalMixedConePair','MixedConePair','SignalSecondMixedConePair','MixedMixedConePair','SecondMixedConePair','SignalPerpendicularConePair','PerpendicularConePair','SignalSecondPerpendicularConePair','PerpendicularPerpendicularConePair','SecondPerpendicularConePair')


def need(value,message):
    if not value:raise RuntimeError(message)


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb')as f:
        for b in iter(lambda:f.read(8*1024**2),b''):h.update(b)
    return h.hexdigest()


def save(path,value):
    Path(path).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')


def root():
    import ROOT
    ROOT.gROOT.SetBatch(True);ROOT.TH1.AddDirectory(False)
    return ROOT


def open_root(path,mode='READ'):
    ROOT=root();f=ROOT.TFile.Open(str(path),mode)
    need(f and not f.IsZombie()and not f.TestBit(ROOT.TFile.kRecovered),'Unreadable ROOT: '+str(path))
    return f


def keys(directory,allow_cycles=False):
    result={}
    for k in directory.GetListOfKeys():
        name=str(k.GetName())
        if name in result:
            need(allow_cycles,'Unexpected multiple key cycles: '+name)
            if k.GetCycle()<=result[name].GetCycle():continue
        result[name]=k
    return result


def card_value(obj):
    if obj.InheritsFrom('TObjString'):return str(obj.GetString())
    need(obj.InheritsFrom('TVectorT<float>')or obj.InheritsFrom('TVectorT<double>'),'Unsupported JCard entry')
    return [float(obj(i))for i in range(obj.GetLwb(),obj.GetUpb()+1)]


def card(f):
    ROOT=root();d=f.GetDirectory('JCard');need(d,'Missing JCard');result={}
    for name,key in keys(d,True).items():
        obj=key.ReadObj()
        if not d.GetList().FindObject(obj):ROOT.SetOwnership(obj,True)
        result[name]=card_value(obj);del obj
    return result


def reset(h):
    for i in range(h.GetNdimensions()):h.GetAxis(i).SetRange(0,0)


def edges(axis):return [float(axis.GetBinLowEdge(i))for i in range(1,axis.GetNbins()+2)]


def arrays(h):
    return ([float(h.GetBinContent(i))for i in range(h.GetNcells())],
            [float(h.GetBinError(i))for i in range(h.GetNcells())])


def compare_hist(got,expected,label):
    need(got.GetDimension()==expected.GetDimension()and got.GetNcells()==expected.GetNcells(),'Histogram dimensions differ: '+label)
    ga=[got.GetXaxis(),got.GetYaxis(),got.GetZaxis()][:got.GetDimension()]
    ea=[expected.GetXaxis(),expected.GetYaxis(),expected.GetZaxis()][:expected.GetDimension()]
    need(all(edges(a)==edges(b)for a,b in zip(ga,ea)),'Histogram axes differ: '+label)
    maximum=0.
    for lhs,rhs in zip(arrays(got),arrays(expected)):
        for a,b in zip(lhs,rhs):
            need(math.isfinite(a)and math.isfinite(b),'Nonfinite projected histogram: '+label)
            difference=abs(a-b)/max(1.,abs(a),abs(b));maximum=max(maximum,difference)
    need(maximum<=2.e-12,'Direct native DATA projection differs: '+label+' maximum_relative_difference='+str(maximum))
    return maximum


def eec_project(h,c,t,w,p,j=None):
    reset(h)
    for axis,lo,hi in [(2,t+1,h.GetAxis(2).GetNbins()+1),(3,c+1,c+1),(4,p+1,p+1),(6,w,w)]:h.GetAxis(axis).SetRange(lo,hi)
    if j is not None:h.GetAxis(1).SetRange(j+1,j+1)
    p=h.Projection(0,'E');p.SetDirectory(0);p.Scale(1.,'width');return p


def covariance(h,c,t,w,cumulative=False):
    reset(h)
    for axis,lo,hi in [(2,t+1,h.GetAxis(2).GetNbins()+1 if cumulative else t+1),(3,c+1,c+1),(4,w,w)]:h.GetAxis(axis).SetRange(lo,hi)
    p=h.Projection(1,0,'E');p.SetDirectory(0);return p


def noncov_fingerprint(f):
    """All pre-existing TH1 cells/errors/axes outside the changed covariance dir."""
    h=hashlib.sha256();count=cells=0
    def visit(d,prefix=''):
        nonlocal count,cells
        for name,key in sorted(keys(d).items()):
            if not prefix and name in('jetPtUnfoldingCovariance','JCard'):continue
            obj=key.ReadObj();path=prefix+name
            if obj.InheritsFrom('TDirectory'):visit(obj,path+'/')
            elif obj.InheritsFrom('TH1'):
                count+=1;cells+=obj.GetNcells();h.update(path.encode());h.update(str(obj.ClassName()).encode())
                for a in [obj.GetXaxis(),obj.GetYaxis(),obj.GetZaxis()][:obj.GetDimension()]:
                    for x in edges(a):h.update(struct.pack('!d',x))
                for i in range(obj.GetNcells()):h.update(struct.pack('!dd',obj.GetBinContent(i),obj.GetBinError(i)))
            del obj
    visit(f);return {'histograms':count,'cells':cells,'sha256_contents_errors_axes':h.hexdigest()}


def copy_card(source,target):
    ROOT=root();target.cd()
    for key in sorted(source.GetListOfKeys(),key=lambda k:(k.GetName(),k.GetCycle())):
        obj=key.ReadObj();need(obj.Write(key.GetName())>0,'Raw JCard copy failed');del obj


def compare_source(source,old,power,system,jet_lows=(40.,80.,120.),compare_jet_spectra=False):
    source_card,old_card=card(source),card(old)
    for key in ('DataType','JetRadius','JetAxis','JetType','Run3JetID','Run3JEC','JetUncertainty','JetPtWeight','JetPtBinEdgesEEC','TrackPtBinEdgesEEC','CentralityBinEdges','MinPairTrackPt','TrackEfficiencyVariation','DisableTrackPairEfficiencyCorrection','Run3TrackSelection','Run3TrackSelectionString','Run3TrackPairCorrectionFileString'):
        need(key in source_card and key in old_card and source_card[key]==old_card[key],'Physical projected/raw card mismatch: '+key)
    need(old_card['WeightExponent']==[float(power)],'Projected power differs')
    power_bin=source_card['WeightExponent'].index(float(power))+1
    h=source.Get('energyEnergyCorrelator');need(h and h.GetNdimensions()==7,'Missing native DATA nominal EEC')
    pairs=keys(old.GetDirectory('energyEnergyCorrelator'))
    need(set(pairs)<=set(PAIRS),'Unmapped pairing directory')
    tracks=old_card['TrackPtBinEdgesEEC'];thresholds=[tracks.index(t)for t in (2.,2.5,3.)]
    jets=old_card['JetPtBinEdgesEEC'];report_indices=[jets.index(t)for t in jet_lows]
    comparisons=[];maximum=0.;cells=0
    for c in range(len(old_card['CentralityBinEdges'])-1):
        for t in thresholds:
            for pair in pairs:
                p=PAIRS.index(pair)
                inclusive=eec_project(h,c,t,power_bin,p)
                for j in report_indices:
                    direct=eec_project(h,c,t,power_bin,p,j)
                    stabilized=False
                    if p in (2,4,6,7):
                        lo,hi=direct.FindBin(.008),direct.FindBin(.39);target=direct.Integral(lo,hi,'width')
                        if target>0:
                            area=inclusive.Integral(lo,hi,'width');need(area>0,'Nonpositive stabilization shape')
                            direct=inclusive.Clone();direct.SetDirectory(0);direct.Scale(target/area);stabilized=True
                    name=f'energyEnergyCorrelator/{pair}/energyEnergyCorrelator{pair}_C{c}T{t}J{j}'
                    saved=old.Get(name);need(saved,'Missing existing nominal projected EEC: '+name)
                    difference=compare_hist(direct,saved,name);maximum=max(maximum,difference);cells+=saved.GetNcells()
                    comparisons.append({'centrality_index':c,'track_index':t,'jet_index':j,'pairing':pair,'stabilized':stabilized,'maximum_relative_difference':difference})
                    del direct
                del inclusive
    reset(h)
    jet_spectra=[]
    if compare_jet_spectra:
        native_jet=source.Get('inclusiveJet');need(native_jet,'Missing native jet exposure')
        for c in range(len(old_card['CentralityBinEdges'])-1):
            reset(native_jet);centrality_axis=3 if native_jet.GetNdimensions()==4 else 4;native_jet.GetAxis(centrality_axis).SetRange(c+1,c+1)
            direct=native_jet.Projection(0,'E');direct.SetDirectory(0);direct.Scale(1.,'width')
            name=f'inclusiveJet/inclusiveJetPt_C{c}';saved=old.Get(name);need(saved,'Missing existing mean-pT spectrum')
            difference=compare_hist(direct,saved,name);jet_spectra.append({'centrality_index':c,'path':name,'cells_and_errors_checked':saved.GetNcells(),'maximum_relative_difference':difference});del direct
        reset(native_jet)
    return {'system':system,'power':power,'status':'PASS_DIRECT_NATIVE_PROJECTION_IDENTITY','comparisons':comparisons,'histograms':len(comparisons),'cells_and_errors_checked':cells,'maximum_relative_difference':maximum,'reporting_jet_indices':report_indices,'jet_spectrum_comparisons':jet_spectra,'track_indices':thresholds,'background_stabilization':'Native manager: pairing2/4/6/7 all-jet shapes, width integral FindBin(.008)..FindBin(.39)','raw_card':source_card,'old_projected_card':old_card,'power_bin_one_based':power_bin}


def scan_jobs(destination,projections):
    audit=json.loads((REPO/'projected/DATA_decomposition_20261130/response_readiness.json').read_text())
    jobs=[];macro=REPO/'plotting/unfoldRun3DataRectangular.C';hashes={}
    def cached_sha(path):
        key=str(path)
        if key not in hashes:hashes[key]=sha(path)
        return hashes[key]
    for system,low,high in [('OO',0,30),('OO',30,50),('OO',50,90),('pp',-1,100)]:
        for power in (1,2):
            measured=projections[(system,power)]
            response=(REPO/f'projected/DATA_decomposition_20261130/OO_full_response_n{power}.root')if system=='OO'else Path(audit['pp_responses'][f'n{power}']['path'])
            need(response.is_file(),'Missing existing full response: '+str(response))
            for threshold in (2.,2.5,3.):
                name=f'{system}_C{low:g}-{high:g}_n{power}_T{threshold:g}_DATA_full_response_N1-20'
                target=destination/'unfolding_control/data'/(name+'.root');log=destination/'unfolding_control/data/logs'/(name+'.log')
                spec=['data',str(measured),str(response),str(target),low,high,power,threshold,20,1]
                jobs.append({'name':name,'system':system,'centrality':[low,high],'power':power,'threshold':threshold,'measured':str(measured),'measured_sha256':cached_sha(measured),'response':str(response),'response_sha256':cached_sha(response),'arguments':spec,'path':str(target),'log':str(log)})
    return {'schema_version':1,'status':'PREPARED_24_DIAGNOSTIC_SCANS_NOT_RUN','scope':SCOPE,'macro':str(macro),'macro_sha256':sha(macro),'jobs':jobs}


def prepare(args):
    ROOT=root();need(not args.output.exists(),'Use a fresh DATA diagnostic directory')
    audit=json.loads(args.audit.read_text());need(audit['nominal_DATA_present'],'Nominal DATA audit missing')
    args.output.mkdir(parents=True);report_path=args.output/'preparation.json'
    report={'schema_version':1,'status':'RUNNING_COMPARISON','scope':SCOPE,'statistical_covariance_semantics_certified':False,'data_audit':str(args.audit.resolve()),'data_audit_sha256':sha(args.audit),'code_sha256':sha(__file__),'products':[],'comparisons':[],'no_historical_products_modified':True}
    save(report_path,report)
    originals=[];projections={};sources={}
    try:
        # Compare every requested system/power/centrality/track/reporting-jet/pairing BEFORE creating any new projection.
        for row in audit['sources']:
            system=row['system'];stage=Path(row['local_stage']);need(stage.is_file(),'Audited local stage absent; re-audit exact source, do not substitute: '+str(stage))
            need(stage.stat().st_size==row['size_bytes']and sha(stage)==row['sha256'],'Audited DATA source bytes changed')
            source=open_root(stage);need(str(source.GetUUID().AsString())==row['root_uuid'],'Audited DATA UUID changed');sources[system]=(source,row)
            need(card(source)=={k:v['value']for k,v in row['jcard'].items()},'Audited raw DATA JCard changed')
            for power in (1,2):
                path=REPO/f'projected/DATA_decomposition_20261130/{system}_n{power}_projected_with_provenance.root'
                old=open_root(path);before_sha=sha(path)
                comparison=compare_source(source,old,power,system,(40.,80.,120.,160.),True)
                comparison.update(existing_projection=str(path),existing_projection_sha256=before_sha,noncov_fingerprint=noncov_fingerprint(old))
                report['comparisons'].append(comparison);originals.append((system,power,path,before_sha,old,comparison))
                save(report_path,report);print(f'LATEST_DATA_EEC_MATCH {system} n{power} histograms={comparison["histograms"]}',flush=True)
        report['status']='ALL_REQUESTED_EEC_VALUES_ERRORS_AXES_MATCH';save(report_path,report)
        old_bytes=sum(p.stat().st_size for _,_,p,_,_,_ in originals)
        need(shutil.disk_usage('/tmp').free>2*old_bytes+512*1024**2,'Insufficient local scratch for four required copies')
        with tempfile.TemporaryDirectory(prefix='AN-latest-data-cov-')as scratch:
            for system,power,path,before_sha,old,comparison in originals:
                source,row=sources[system];native=source.Get('jetPtUnfoldingCovariance');need(native and native.GetNdimensions()==5,'Missing native count covariance')
                target=args.output/f'{system}_n{power}_projected.root';local=Path(scratch)/target.name
                shutil.copyfile(path,local);need(sha(local)==before_sha,'Projected scratch copy differs')
                f=open_root(local,'UPDATE');covdir=f.GetDirectory('jetPtUnfoldingCovariance');need(covdir,'Projected covariance directory missing')
                legacy=f.mkdir('legacySummedThresholdCovariance');need(legacy,'Legacy covariance directory exists unexpectedly')
                exact=f.mkdir('jetPtUnfoldingCovarianceThresholdResolved');need(exact,'Exact covariance directory exists unexpectedly')
                covariance_records=[]
                for name,key in keys(covdir).items():
                    match=re.fullmatch(r'jetPtUnfoldingCovariance_C(\d+)T(\d+)',name);need(match,'Unmapped covariance key: '+name)
                    c,t=map(int,match.groups());previous=key.ReadObj();legacy.cd();need(previous.Write(name)>0,'Cannot preserve legacy covariance')
                    one=covariance(native,c,t,comparison['power_bin_one_based'])
                    summed=covariance(native,c,t,comparison['power_bin_one_based'],True)
                    # The canonical consumer path is replaced only in this fresh copy.
                    need(edges(one.GetXaxis())==edges(previous.GetXaxis())and edges(one.GetYaxis())==edges(previous.GetYaxis()),'Exact covariance native layout differs')
                    finite=[float(one.GetBinContent(i))for i in range(one.GetNcells())];need(all(math.isfinite(v)for v in finite),'Nonfinite exact covariance')
                    legacy_distance=max(abs(previous.GetBinContent(i)-summed.GetBinContent(i))/max(1.,abs(previous.GetBinContent(i)),abs(summed.GetBinContent(i)))for i in range(previous.GetNcells()))
                    raw_distance=max(abs(previous.GetBinContent(i)-one.GetBinContent(i))/max(1.,abs(previous.GetBinContent(i)),abs(one.GetBinContent(i)))for i in range(previous.GetNcells()))
                    covdir.cd();one.SetName(name);need(one.Write(name,ROOT.TObject.kOverwrite)>0,'Exact covariance replacement failed')
                    exact.cd();need(one.Write(name)>0,'Exact covariance explicit copy failed')
                    covariance_records.append({'name':name,'centrality_index':c,'track_index':t,'native_threshold_axis_bin_one_based':t+1,'native_power_axis_bin_one_based':comparison['power_bin_one_based'],'normal_bins':one.GetNbinsX(),'maximum_relative_legacy_vs_native_summed_difference':legacy_distance,'maximum_relative_legacy_vs_exact_difference':raw_distance,'explicit_count_units_no_width_scaling':True})
                    del previous,one,summed
                f.cd();copy_card(source.GetDirectory('JCard'),f.mkdir('LatestRawSourceJCard'));f.cd()
                ROOT.TNamed('LatestDataCovarianceScope',SCOPE).Write()
                ROOT.TNamed('CovarianceThresholdProjection','Select exactly axis2 bin(t+1) from stored native covariance; no sum over higher threshold slices; producer lineage not certified').Write()
                ROOT.TNamed('CovarianceUnits','Weighted count second moments; no angular width scaling').Write()
                ROOT.TNamed('LatestDataSourceURL',row['source_url']).Write();ROOT.TNamed('LatestDataSourceSHA256',row['sha256']).Write();ROOT.TNamed('LatestDataSourceUUID',row['root_uuid']).Write()
                ROOT.TObjString(json.dumps(row['status_and_producer_metadata'],sort_keys=True)).Write('LatestDataSourceStatusMetadata')
                ROOT.TNamed('OriginalProjection',str(path)).Write();ROOT.TNamed('OriginalProjectionSHA256',before_sha).Write();f.Close()
                check=open_root(local);need(card(check)==card(old),'Projected nominal JCard changed')
                # Ignore only explicitly added histogram copies during the unchanged-content audit.
                # Compare every original non-covariance histogram by its original path.
                fingerprint=noncov_fingerprint(old);hashcheck=hashlib.sha256();histograms=cells=0
                def visit_original(d,prefix=''):
                    nonlocal histograms,cells
                    for name,key in sorted(keys(d).items()):
                        if not prefix and name in('jetPtUnfoldingCovariance','JCard'):continue
                        obj=key.ReadObj();namepath=prefix+name
                        if obj.InheritsFrom('TDirectory'):visit_original(obj,namepath+'/')
                        elif obj.InheritsFrom('TH1'):
                            got=check.Get(namepath);need(got,'Missing retained histogram');compare_hist(got,obj,namepath);histograms+=1;cells+=obj.GetNcells()
                        del obj
                visit_original(old)
                for rec in covariance_records:
                    c,t=rec['centrality_index'],rec['track_index'];ref=covariance(native,c,t,comparison['power_bin_one_based'])
                    got=check.Get('jetPtUnfoldingCovariance/'+rec['name']);compare_hist(got,ref,'exact/'+rec['name'])
                    compare_hist(check.Get('legacySummedThresholdCovariance/'+rec['name']),old.Get('jetPtUnfoldingCovariance/'+rec['name']),'legacy/'+rec['name'])
                    del ref
                check.Close();need(not target.exists(),'Fresh target exists');shutil.copyfile(local,target);need(sha(target)==sha(local),'Fresh projection transfer differs')
                product={'system':system,'power':power,'file':str(target),'sha256':sha(target),'source_raw_sha256':row['sha256'],'source_raw_uuid':row['root_uuid'],'original_projection':str(path),'original_projection_sha256':before_sha,'unchanged_non_covariance_histograms':histograms,'unchanged_non_covariance_cells':cells,'covariance_projections':covariance_records,'scope':SCOPE}
                report['products'].append(product);projections[(system,power)]=target;save(report_path,report)
                print(f'LATEST_DATA_COVARIANCE_COPY {system} n{power} matrices={len(covariance_records)}',flush=True)
        for _,_,path,before_sha,old,_ in originals:need(sha(path)==before_sha,'Historical source projection changed')
        manifest=scan_jobs(args.output,projections);save(args.output/'scan_manifest.json',manifest)
        report['status']='PREPARED_FOUR_FRESH_COVARIANCE_PROJECTIONS_24_SCANS_NOT_RUN';report['scan_manifest_sha256']=sha(args.output/'scan_manifest.json');save(report_path,report)
    except Exception as e:
        report['status']='FAILED_STOPPED_NO_SCAN_STARTED';report['error']=str(e);save(report_path,report);raise
    finally:
        for _,_,_,_,old,_ in originals:old.Close()
        for source,row in sources.values():source.Close()


def scans(args):
    manifest_path=args.output/'scan_manifest.json';manifest=json.loads(manifest_path.read_text())
    need(sha(manifest['macro'])==manifest['macro_sha256'],'Unfolding macro changed')
    (args.output/'unfolding_control/data/logs').mkdir(parents=True,exist_ok=True)
    for i,job in enumerate(manifest['jobs'],1):
        need(sha(job['measured'])==job['measured_sha256']and sha(job['response'])==job['response_sha256'],'Scan input bytes changed')
        output=Path(job['path']);log=Path(job['log']);receipt=log.with_suffix('.receipt.json')
        if receipt.exists()and output.exists():
            saved=json.loads(receipt.read_text());need(saved['output_sha256']==sha(output)and saved['arguments']==job['arguments']and saved['macro_sha256']==manifest['macro_sha256'],'Existing scan receipt differs');job['sha256']=sha(output);job['status']='COMPLETE';continue
        need(not output.exists(),'Unreceipted scan exists; preserve it and use a fresh run')
        command=['bash',str(REPO/'validation/run3Workflow/runRootMacro.sh'),manifest['macro'],'unfoldRun3DataRectangular',json.dumps(job['arguments']),str(output),str(log),str(REPO)]
        print(f'LATEST_DATA_SCAN {i}/24 {job["name"]}',flush=True)
        with log.with_suffix('.driver.log').open('w')as stream:subprocess.run(command,cwd=REPO,stdout=stream,stderr=subprocess.STDOUT,check=True)
        save(receipt,{'arguments':job['arguments'],'macro_sha256':manifest['macro_sha256'],'output_sha256':sha(output),'scope':SCOPE})
        job['sha256']=sha(output);job['status']='COMPLETE';save(manifest_path,manifest)
    manifest['status']='COMPLETE_24_DIAGNOSTIC_SCANS';save(manifest_path,manifest)
    product=args.output/'7D';need(not product.exists(),'7D input directory already exists');product.mkdir()
    template=json.loads((REPO/'projected/DATA_refolding_7D_20261201/inputs.json').read_text())
    jobs=[{k:j[k]for k in ('name','system','centrality','power','threshold','path','sha256')}for j in manifest['jobs']]
    save(product/'inputs.json',{'jobs':jobs,'reference_pdf':template['reference_pdf'],'figures':template['figures'],'scope':SCOPE,'preparation':str(args.output/'preparation.json')})


def render(args):
    product=args.output/'7D';need((product/'inputs.json').is_file(),'Run the24 scans before rendering');need(not args.figures.exists(),'Use a fresh figures directory');args.figures.mkdir(parents=True)
    specification=importlib.util.spec_from_file_location('an_refolding_producer',REPO/'plotting/produceDataRefoldingAN.py');module=importlib.util.module_from_spec(specification);specification.loader.exec_module(module)
    report=module.prepare(REPO,product,args.figures);report['scope']=SCOPE;report['statistical_covariance_semantics_certified']=False
    ROOT=root();backing=open_root(product/'data_refolding.root','UPDATE');backing.cd();ROOT.TNamed('LatestDataCovarianceScope',SCOPE).Write();backing.Close()
    source=REPO/'plotting/drawDataRefoldingAN.C';text=source.read_text().replace('void drawDataRefoldingAN(','void drawANLatestDataRefolding(')
    old='Inclusive DATA consistency check. Fixed-response DATA errors; raw yields and 160#font[122]{-}200 GeV control stored in backing products.'
    new='Explicit single threshold slice for DATA errors; DATA producer lineage unverified. Conditional diagnostic.'
    need(old in text,'Existing AN renderer footer changed');text=text.replace(old,new)
    renderer=product/'drawANLatestDataRefolding.C';renderer.write_text(text)
    command=['root','-l','-b','-q',f'{renderer}("{product}/data_refolding.root","{args.figures}","{product}/canvases.root")']
    environment=os.environ.copy();environment['ROOT_INCLUDE_PATH']=str(REPO/'plotting')+':'+environment.get('ROOT_INCLUDE_PATH','')
    with(product/'render.log').open('w')as stream:subprocess.run(command,cwd=REPO,stdout=stream,stderr=subprocess.STDOUT,check=True,env=environment)
    ordered=[args.figures/f'DataRefolding_{channel}_n{power}.pdf'for power in(1,2)for channel in('pp_C-1-100','OO_C0-30','OO_C30-50','OO_C50-90')]
    for pdf in ordered:
        need(pdf.is_file(),'Missing fresh AN PDF');info=subprocess.check_output(['pdfinfo',str(pdf)],text=True);need(int(next(l.split(':',1)[1]for l in info.splitlines()if l.startswith('Pages:')))==3,'Expectedthree threshold pages')
    bundle=args.figures/'DataRefolding_7D_review.pdf';subprocess.run(['pdfunite',*[str(p)for p in ordered],str(bundle)],check=True)
    report.update(status='COMPLETE_EXPLICIT_THRESHOLD_DIAGNOSTIC',outputs=[{'path':str(p),'sha256':sha(p),'pages':3}for p in ordered],combined_review={'path':str(bundle),'sha256':sha(bundle),'pages':24},derived_renderer={'source':str(source),'source_sha256':sha(source),'derived':str(renderer),'derived_sha256':sha(renderer),'only_changes':'Function name and final scope footer'})
    report['render_pipeline_code_sha256']=sha(__file__)
    save(product/'validation.json',report)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--stage',choices=['prepare','scans','render','all'],default='prepare');p.add_argument('--audit',type=Path,default=REPO/'projected/AN_sections_20261201/source_review/latest_data_inputs.json');p.add_argument('--output',type=Path,default=REPO/'projected/AN_latest_DATA_20261201');p.add_argument('--figures',type=Path,default=REPO/'figures/AN_latest_DATA_20261201_7D');a=p.parse_args();a.output=a.output.resolve();a.figures=a.figures.resolve()
    if a.stage in('prepare','all'):prepare(a)
    if a.stage in('scans','all'):scans(a)
    if a.stage in('render','all'):render(a)

if __name__=='__main__':main()
