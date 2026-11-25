#!/usr/bin/env python3
"""Freeze an explicit OO file list and card catalog into an independent campaign."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import datetime as dt
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile

from prepareOOMC import ARCH, CMSSW, build_snapshot, sha256, timestamp, veto_map_payload_files
from prepareRun3MC import eos_url

REPO=Path(__file__).resolve().parents[1]


def initialize_root():
    global ROOT
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.gEnv.SetValue('TFile.Recover',0)


def inventory(path):
    path=Path(path)
    before=path.stat()
    handle=ROOT.TFile.Open(str(path),'READ')
    if not handle or handle.IsZombie() or handle.TestBit(ROOT.TFile.kRecovered):raise ValueError('Unreadable input '+str(path))
    try:
        tree=handle.Get('hiEvtAnalyzer/HiTree')
        if not tree:raise ValueError('Missing event tree '+str(path))
        entries=int(tree.GetEntries())
        if entries<=0:raise ValueError('Empty event tree '+str(path))
        for name in ('run','lumi','evt','weight'):
            if not tree.GetBranch(name):raise ValueError('Missing '+name+' in '+str(path))
        result=dict(path=str(path),url=eos_url(path),size_bytes=before.st_size,mtime_ns=before.st_mtime_ns,
                    entries=entries,root_uuid=str(handle.GetUUID().AsString()))
    finally:handle.Close()
    after=path.stat()
    if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns):raise ValueError('Input changed during inventory')
    return result


def lines(path):
    return [v for line in Path(path).read_text().splitlines() if (v:=line.split('#',1)[0].strip())]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-list',type=Path,required=True)
    parser.add_argument('--cards',type=Path,required=True)
    parser.add_argument('--target',type=Path,required=True)
    parser.add_argument('--output-base',type=Path,required=True)
    parser.add_argument('--stage',type=Path,required=True)
    parser.add_argument('--max-jobs',type=int,default=100)
    args=parser.parse_args()
    if args.max_jobs<1:parser.error('Positive job limit required')
    if any(args.target.iterdir()):raise ValueError('Control target is not empty')
    if args.stage.exists():raise ValueError('Use a fresh staging directory')
    args.stage.mkdir(parents=True)
    tag=timestamp().strftime('new_mc_%Y%m%d_%H%M%S')
    output=args.output_base/'OOMC'/tag
    if output.exists():raise ValueError('Output namespace already exists')
    catalog=json.loads((args.cards/'catalog.json').read_text())
    paths=lines(args.input_list)
    if len(paths)!=len(set(paths)) or not paths:raise ValueError('Empty/duplicate input list')
    if any(not p.startswith('/eos/cms/store/group/phys_top/gkrintir/HiForest/OO2025/MC/') or not p.endswith('.root') for p in paths):
        raise ValueError('Unexpected signal namespace')
    print('Inventorying',len(paths),'explicit signal files',flush=True)
    with ProcessPoolExecutor(max_workers=4,initializer=initialize_root) as pool:
        inputs=list(pool.map(inventory,paths))
    donor_paths=list(dict.fromkeys(p for record in catalog['mixing_pools'].values() for p in lines(REPO/record['path'])))
    with ProcessPoolExecutor(max_workers=2,initializer=initialize_root) as pool:
        donor_items=list(pool.map(inventory,donor_paths))
    donor_map={i['path']:i for i in donor_items}
    configurations=[];blocked=[]
    for record in catalog['cards']:
        source=args.cards/record['path']
        if sha256(source)!=record['sha256']:raise ValueError('Card changed since catalog: '+str(source))
        if record['required_tokens']:
            blocked.append({'card':record['path'],'reason':'qualified pair payload required','tokens':record['required_tokens']})
            continue
        settings={key:value.split() for key,value in record['settings'].items()}
        producer='native'
        if record['role']=='pair_derivation':producer='pairs' if settings['McCorrelationType']==['0'] else 'paired_alias'
        elif record['role']=='strict_benchmark':producer='strict'
        elif record['role'] in ('unfolding_response','truth_guard_comparison','correlation_closure'):producer='folded'
        donors=[];mixing=settings.get('MixingFileList',[None])[0]
        if mixing:
            donors=[donor_map[p] for p in lines(REPO/mixing)]
            if producer=='strict':
                # The analyzer reads only the fixed prefix. Stage complete files
                # covering that same prefix; the configured pool cap is unchanged.
                remaining=int(settings['OOClosureMaxPoolEvents'][0]);prefix=[]
                for item in donors:
                    if remaining<=0:break
                    prefix.append(item);remaining-=item['entries']
                if remaining>0:raise ValueError('Insufficient strict donor prefix')
                donors=prefix
        memory=12000 if producer=='pairs' else (8000 if donors or producer=='folded' or int(settings['FilledHistograms'][0])&256 else 4000)
        disk=80000 if producer=='pairs' else (20000 if producer=='folded' else 12000)
        cid=source.name.removesuffix('.input')
        config=dict(id=cid,source_card=str(source),card='cards/OO/'+record['path'],card_sha256=record['sha256'],
                    settings=settings,role=record['role'],producer=producer,submit_enabled=producer!='paired_alias',
                    donors=donors,mixing_list=mixing,memory_mb=memory,disk_mb=disk,
                    output_url=eos_url(output/cid))
        if producer=='pairs':config['paired_card']=cid.replace('_RecoReco','_RecoGen')
        if producer=='paired_alias':config['produced_by']=cid.replace('_RecoGen','_RecoReco')
        configurations.append(config)
    for row in catalog['unfolding_templates']:
        blocked.append({'card':row['path'],'reason':'projected fold products and split evidence required','tokens':row['required_tokens']})
    enabled=[c for c in configurations if c['submit_enabled']]
    manifest=dict(schema_version=1,tag=tag,created_at=dt.datetime.now(dt.timezone.utc).isoformat(),
                  production_root=str(args.target),output_root=str(output),max_active_jobs=args.max_jobs,
                  source_list=str(args.input_list),source_list_sha256=sha256(args.input_list),
                  source_catalog_sha256=sha256(args.cards/'catalog.json'),
                  sample_namespace='OO2025_QCD_dijet_pThat15_event_weighted_OO4cProd_prod_v1',
                  inputs=inputs,configurations=configurations,blocked_templates=blocked,
                  jobs=len(enabled)*len(inputs),source_entries=sum(i['entries'] for i in inputs),
                  cmssw_base=CMSSW,scram_arch=ARCH,
                  limitations=['Run-3 generator factor remains unity as configured; varying stored event weights are not applied.',
                               'Strict NH cards retain policy 0 and their 10000-signal/100000-pool benchmark limits.',
                               'Pair tables and downstream unfolding remain separate; unresolved templates are not queued.',
                               'Source-event A/B folds use one new production namespace across response and correlation cards.',
                               'The pair exporter runs RecoReco and RecoGen together; alias cards do not duplicate event processing.',
                               'Scheduler completion does not establish physics closure.'])
    runtime=args.stage/'analysis';runtime.mkdir()
    def copy_file(source,relative):
        target=runtime/relative;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(source,target)
    for name in ('Makefile','eecAnalysis.cxx'):copy_file(REPO/name,name)
    for path in (REPO/'src').iterdir():
        if path.is_file() and path.suffix in ('.h','.cxx'):copy_file(path,path.relative_to(REPO))
    for path in (REPO/'trackCorrectionTables/OO2025').iterdir():
        if path.is_file() and path.suffix=='.root':copy_file(path,path.relative_to(REPO))
    copy_file(REPO/'jetEnergyCorrections/OO2025/Prompt25HIOO_V1_MC_L2Relative_AK4PF.txt','jetEnergyCorrections/OO2025/Prompt25HIOO_V1_MC_L2Relative_AK4PF.txt')
    for relative in veto_map_payload_files(REPO,{c['id']:Path(c['source_card']).read_text() for c in configurations}):copy_file(REPO/relative,relative)
    for row in catalog['mixing_pools'].values():copy_file(REPO/row['path'],row['path'])
    for config in configurations:copy_file(Path(config['source_card']),config['card'])
    for folder in ('validation/run3Pairs','validation/run3Unfolding/batch'):
        for path in (REPO/folder).iterdir():
            if path.is_file() and path.suffix=='.py':copy_file(path,path.relative_to(REPO))
    for name in ('new_oomc_worker.py','run3_mc_worker.py','frozen_input.py'):copy_file(REPO/'condor'/name,'condor/'+name)
    (runtime/'output').mkdir()
    commit=subprocess.run(['git','rev-parse','HEAD'],cwd=REPO,text=True,capture_output=True,check=True).stdout.strip()
    manifest['git_commit']=commit
    main_source=runtime/'eecAnalysis.cxx';main_source.write_text(main_source.read_text().replace('GITHASHHERE',commit+'-new-oomc'))
    manifest['source_sha256']={str(p.relative_to(runtime)):sha256(p) for p in runtime.rglob('*') if p.is_file()}
    print('Building frozen executable; log:',args.stage/'build.log',flush=True)
    build_snapshot(runtime,Path(CMSSW),ARCH,2,args.stage/'build.log',optimize=True)
    manifest['runtime_sha256']={str(p.relative_to(runtime)):sha256(p) for p in runtime.rglob('*') if p.is_file()}
    (runtime/'campaign.json').write_text(json.dumps(manifest,indent=2)+'\n')
    (args.stage/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps({'status':'BUILT_PENDING_SMOKE_TESTS','stage':str(args.stage),'tag':tag,'jobs':manifest['jobs'],
                      'enabled_configurations':len(enabled),'covered_cards':len(configurations),'blocked_templates':len(blocked),
                      'inputs':len(inputs),'events':manifest['source_entries'],'output_root':str(output)}),flush=True)

if __name__=='__main__':main()
