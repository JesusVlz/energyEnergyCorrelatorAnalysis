#!/usr/bin/env python3
"""Batch-only complete U0 merge, projection, and existing closure workflow.

No forest loop or alternative physics implementation. All expected receipts and
original identity ledgers are verified before the existing ROOT merger runs.
"""
import argparse
import copy
import csv
import datetime as dt
import json
import math
from pathlib import Path
import shlex
import subprocess
import sys
import tarfile
from urllib.parse import urlsplit

from mergeRun3MC import (require, digest, write_json, eos_url, transfer, publish,
                        normalize_v6_artifact, audit_v6_ledgers, merge_card)

REPO = Path(__file__).resolve().parents[1]


def get_verified(artifact, destination):
    transfer(artifact['url'], destination)
    require(destination.stat().st_size == artifact.get('size_bytes', artifact.get('size')) and
            digest(destination) == artifact['sha256'], 'Artifact changed: '+artifact['url'])
    return destination


def build_plan(manifest, config, work, phase='production'):
    require(phase == 'production', 'Full closure cannot use pilots')
    require(config['family'] == 'U0' and config['producer'] == 'folded', 'Expected native U0 folds')
    require(config['settings']['MaxEventsPerFile'] == ['0'], 'Capped production')
    require(config['settings'].get('DoublePrecisionCovariance') == ['1'], 'Float covariance production')
    expected_inputs = manifest['samples'][config['sample']]['inputs']
    shards = manifest['samples'][config['sample']]['shards']
    require(config['job_count'] == len(shards), 'Shard count differs')
    require([item for shard in shards for item in shard] == expected_inputs, 'Incomplete frozen file coverage')
    require(len({item['url'] for item in expected_inputs}) == len(expected_inputs), 'Duplicate frozen files')
    records = {'A': [], 'B': []}
    audit_records, ledgers, provenance = [], [], []
    cache = work/'receipt_inputs'; cache.mkdir()
    evidence = work/'evidence'; evidence.mkdir()
    for index in range(config['job_count']):
        receipt_url = config['output_url']+'/production/job%05d.run.json'%index
        receipt = cache/('job%05d.json'%index)
        transfer(receipt_url, receipt)
        data = json.loads(receipt.read_text())
        for fold in records:
            entry = normalize_v6_artifact(data, config, manifest, index, fold)
            entry.update(receipt_path='/'+urlsplit(receipt_url).path.lstrip('/'), receipt_sha256=digest(receipt))
            records[fold].append(entry)
        bundle = get_verified(records['A'][-1]['bundleartifact'], cache/('job%05d.tar.gz'%index))
        audited = copy.deepcopy(records['A'][-1]); audited['bundleartifact']['path'] = str(bundle)
        audit_records.append(audited)
        # Read only explicitly named original ledger members; never extract a tree.
        with tarfile.open(bundle, 'r:gz') as archive:
            names = archive.getnames()
            require(len(names) == len(set(names)), 'Duplicate archive member')
            for i in range(len(shards[index])):
                info = json.load(archive.extractfile('artifacts/fold%d.json'%i))
                payload = archive.extractfile('artifacts/event_identity%d.csv.gz'%i).read()
                path = evidence/('job%05d_input%d.csv.gz'%(index,i)); path.write_bytes(payload)
                require(digest(path) == info['ledger_sha256'], 'Changed physical-event ledger')
                ledgers.append(dict(path=str(path.resolve()), sha256=digest(path)))
                provenance.append(info)
        print('RECEIPT', config['id'], index+1, '/', config['job_count'], flush=True)
    audit = audit_v6_ledgers(audit_records, config, work)
    require(audit['events'] == [sum(sum(row['source_entries']) for row in records[fold]) for fold in ('A','B')],
            'Merged fold counts differ from original event identities')
    configs=[]
    for fold, rows in records.items():
        identity=config['id']+'__'+fold
        target=Path(manifest['output_root'])/'merged_full'/config['sample']/identity
        configs.append(dict(id=identity,source_config_id=config['id'],fold=fold,sample=config['sample'],status='COMPLETE',
            card=str(REPO/config['card']),card_sha256=config['card_sha256'],expected_shards=config['job_count'],
            included_shards=list(range(config['job_count'])),missing_shards=[],unreceipted_shards=[],inputs=rows,identity_audit=audit,
            output_path=str(target/(identity+'.root')),report_path=str(target/(identity+'.merge.json')),
            expected_totals={key:math.fsum(row['expected_totals'][key] for row in rows)
                             for key in ('all_events','inclusive_jet_entries','eec_entries')}))
    plan=dict(schema_version=2,profile='preapproval-v6',campaign=manifest['tag'],archive_sha256=manifest['archive_sha256'],
        production_root=manifest['production_root'],production_manifest_sha256=digest(REPO/'full_manifest.json'),
        output_root=str(Path(manifest['output_root'])/'merged_full'),partial_outputs_authorized=False,
        configurations=configs,blocked=[],limitations=manifest['limitations'],
        tool_sha256={name:digest(REPO/'condor'/name) for name in
                     ('mergeRun3MC.py','merge_root.py','merge_data_worker.py','run3_mc_worker.py','frozen_input.py')})
    write_json(work/'plan.json',plan)
    return plan,ledgers,provenance,audit


def command(args, log, accepted=(0,)):
    with Path(log).open('w') as stream:
        result=subprocess.run(list(map(str,args)),cwd=REPO,stdout=stream,stderr=subprocess.STDOUT)
    require(result.returncode in accepted, 'Command failed (%d), see %s'%(result.returncode,log))
    return result.returncode


def root_macro(macro, args, library, log):
    expression=macro+'('+','.join(json.dumps(x) for x in args)+')'
    return command(['root','-l','-b','-q','-e','gSystem->Load('+json.dumps(str(library))+');gSystem->Load("libRooUnfold");',expression],log)


def project_and_scan(manifest, config, work, plan, ledgers, provenance, audit):
    products=work/'products'; products.mkdir()
    paths={}
    library=work/'standardManager.so'
    sources=[REPO/'plotting'/(name+'.cxx') for name in ('EECHistogramManager','EECCard','AlgorithmLibrary',
        'EECBackgroundScale','EECSignalToBackgroundUnfoldingScale','EECUnfoldConfiguration')]
    sources += [REPO/'src/ConfigurationCard.cxx', REPO/'src/EECHistograms.cxx']
    flags=shlex.split(subprocess.check_output(['root-config','--cflags','--libs'],text=True))
    command(['g++','-shared','-fPIC','-O2','-I'+str(REPO),*sources,*flags,'-lEG','-o',library],work/'projector_build.log')
    for c in plan['configurations']:
        report=json.loads((work/(c['id']+'.result.json')).read_text())
        raw=get_verified(report['artifact'],products/(c['fold']+'_raw.root'))
        from run3_mc_worker import validate_v6_product
        validate_v6_product(raw, (REPO/config['card']).read_text())
        for power in (1,2):
            dest=products/(c['fold']+'_n%d.root'%power)
            command([sys.executable,REPO/'validation/run3Unfolding/project_response.py',raw,dest,'--power',power,
                '--mask',106496,'--scratch',work/('project_'+c['fold']+'_n%d'%power),'--library',library],
                work/('project_'+c['fold']+'_n%d.log'%power))
            paths[c['fold'],power]=dest
    activity=list(map(float,config['settings']['CentralityBinEdges']))
    scopes=[(-1.,100.,'integrated')] if 'integrated' in config['id'] else (
        [(0.,30.,'0_30'),(30.,50.,'30_50'),(50.,90.,'50_90')] if config['sample']=='OOMC' else [(-1.,100.,'inclusive')])
    system='OO' if config['sample']=='OOMC' else 'pp'
    it=list(map(float,config['settings']['TrackPtBinEdgesEEC'])).index(2.)
    channels=[]
    for power in (1,2):
        evidence=work/'evidence'/('split_n%d.json'%power)
        write_json(evidence,dict(product_sha256={key:digest(paths[fold,power]) for key,fold in [('train','A'),('validation','B')]},
            ledgers=ledgers,skim_provenance=provenance,identity_audit=audit,embedding_source_reuse='NOT_PROVEN',
            scope='COMPLETE_FROZEN_PRODUCTION',source_config=config['id'],archive_sha256=manifest['archive_sha256']))
        for lo,hi,label in scopes:
            cid=system+'_'+label+'_n'+str(power); ic=activity.index(lo)
            keys={name:name+'/'+name+'_C%dT%d'%(ic,it) for name in
                  ('jetPtUnfoldingMeasured','jetPtUnfoldingTruth','jetPtUnfoldingResponse')}
            keys['one_dimensional_response']='oneDimensionalJetPtUnfoldingResponse/oneDimensionalJetPtUnfoldingResponse_C%d'%ic
            channels.append(dict(id=cid,system=system,profile='preapproval-v6',activity=[lo,hi],power=power,particle_pt=2,
                train=str(paths['A',power]),validation=str(paths['B',power]),split_evidence=str(evidence),
                truth_definition='response_marginal',root_keys=keys,fold_directions=['A_to_B','B_to_A'],
                qualification='DIAGNOSTIC_ONLY',input_phase='COMPLETE_PRODUCTION',raw_fold_events=audit['events'],
                fake_scales={'A_to_B':audit['events'][1]/audit['events'][0],'B_to_A':audit['events'][0]/audit['events'][1]}))
    write_json(work/'channels.json',dict(schema_version=1,profile='preapproval-v6',delta_r_region=[.008,.39],channels=channels))
    jet_status=[]
    for c in channels:
        output=work/'response_figures'/c['id'];output.mkdir(parents=True)
        root_macro('validation/preapproval/plotResponseInputs.C',[c['train'],str(output),*c['activity']],library,output/'plots.log')
        root_macro('plotting/auditRun3UnfoldingSupport.C',[c['train'],c['validation'],str(output),*c['activity']],library,output/'support.log')
        if c['power']==1:
            output=work/'jet_pt'/c['id'].removesuffix('_n1');output.mkdir(parents=True)
            root_macro('plotting/studyRun3JetPtClosure.C',[c['train'],c['validation'],str(output),*c['activity'],
                c['fake_scales']['A_to_B'],c['fake_scales']['B_to_A']],library,output/'scan.log')
            rows=list(csv.DictReader((output/'jet_pt_status.csv').open()))
            require(len(rows)==2, 'Missing jet-pT fold direction')
            jet_status.extend([dict(row,channel=c['id']) for row in rows])
    scan=command([sys.executable,REPO/'validation/run3Unfolding/run3_study.py','scan','--manifest',work/'channels.json',
        '--output',work/'scan_results','--drawing-library',library],work/'scan.log',accepted=(0,2))
    for c in channels:
        source=work/'scan_results'/c['id']/'unfolding_scan.root'
        if not source.exists():continue
        dest=work/'closure_figures'/c['id'];dest.mkdir(parents=True)
        label=c['id'].replace('_',' ')+('; Jet ID off' if c['system']=='pp' else '')
        for j,(lo,hi) in enumerate([(10,20),(20,30),(30,40),(40,80),(80,120),(120,160)],1):
            for macro,stem in [('plotRun3IterationClosure','ratios_chi2'),('plotRun3EECIterationSpectra','spectra')]:
                out=dest/(stem+'_%d_%d'%(lo,hi))
                root_macro('plotting/'+macro+'.C',[str(source),str(out),label,j,lo,hi],library,out.with_suffix('.log'))
    statuses=list(csv.DictReader((work/'scan_results/channel_status.csv').open()))
    return dict(scan_exit_code=scan,jet_pt_status=jet_status,workflow_exit_code=2 if scan or any(row['status']=='BLOCKED' for row in jet_status) else 0,channels=statuses,qualification='DIAGNOSTIC_ONLY; joint closure covariance and other physics checks remain separate')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--config',required=True);a=p.parse_args()
    require(not str(REPO).startswith(('/eos/','/afs/')), 'Run the full merge and scans in batch scratch')
    manifest=json.loads((REPO/'full_manifest.json').read_text())
    config=next(c for c in manifest['configurations'] if c['id']==a.config)
    work=REPO/'full_results'/config['id'];work.mkdir(parents=True,exist_ok=False)
    plan,ledgers,provenance,audit=build_plan(manifest,config,work)
    for c in plan['configurations']:merge_card(work,c['id'])
    result=project_and_scan(manifest,config,work,plan,ledgers,provenance,audit)
    result.update(status='FULL_SAMPLE_SCAN_COMPLETED' if result['workflow_exit_code']==0 else 'FULL_SAMPLE_SCAN_BLOCKED',config=config['id'],campaign=manifest['tag'],
        archive_sha256=manifest['archive_sha256'],full_file_count=len(manifest['samples'][config['sample']]['inputs']),
        identity_audit=audit,utc=dt.datetime.now(dt.timezone.utc).isoformat())
    write_json(work/'closure_status.json',result)
    destination=Path(manifest['output_root'])/'closure_full'/config['id']
    for path in sorted((work/'products').glob('[AB]_n[12].root')):publish(path,destination/'projected'/path.name)
    archive=work.parent/(config['id']+'.tar.gz')
    with tarfile.open(archive,'w:gz') as bundle:
        for path in sorted(work.iterdir()):
            if path.name not in ('receipt_inputs','standardManager.so'):bundle.add(path,arcname=path.name)
    publish(archive,destination/'closure_results.tar.gz')
    result['artifact']=dict(url=eos_url(destination/'closure_results.tar.gz'),sha256=digest(archive),size_bytes=archive.stat().st_size)
    write_json(work/'closure_receipt.json',result);publish(work/'closure_receipt.json',destination/'closure_receipt.json')
    print(json.dumps(result),flush=True)
    # A failed scientific support gate remains visible, while publishing diagnostics.
    return result['workflow_exit_code']


if __name__=='__main__':sys.exit(main())
