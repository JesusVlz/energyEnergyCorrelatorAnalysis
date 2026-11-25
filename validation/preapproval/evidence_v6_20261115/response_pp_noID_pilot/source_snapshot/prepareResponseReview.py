#!/usr/bin/env python3
"""Index byte-validated existing response products and original ledgers; no events."""
import argparse,csv,gzip,hashlib,json,shlex,sys,tarfile
from pathlib import Path,PurePosixPath
from urllib.parse import urlsplit
REPO=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(REPO/'condor'))
from manageRun3MC import verify,v6_receipt,sha256

def local(url):return Path('/'+urlsplit(url).path.lstrip('/'))
def save(path,obj):path.write_text(json.dumps(obj,indent=2)+'\n')
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--campaign',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--phase',choices=('pilot','production'),default='pilot');p.add_argument('--shard',type=int,default=0);p.add_argument('--sample',choices=('OOMC','ppMC'));p.add_argument('--projection-index',type=Path);a=p.parse_args()
    projection_index=json.loads(a.projection_index.read_text()) if a.projection_index else {}
    manifest=verify(a.campaign);a.output.mkdir(parents=True,exist_ok=False);channels=[];products=[];commands=['#!/bin/bash','set -eo pipefail','source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh']
    for config in manifest['configurations']:
        if config['family']!='U0' or (a.sample and config['sample']!=a.sample):continue
        receipt=v6_receipt(a.campaign,manifest,config,a.phase,a.shard)
        if receipt is None:continue
        row=a.output/config['id'];row.mkdir();artifacts={item['name']:item for item in receipt['artifacts']}
        bundle=local(artifacts['artifacts.tar.gz']['url']);ledgers=[];provenance=[]
        with tarfile.open(bundle,'r:gz') as archive:
            members=archive.getmembers();names=[m.name for m in members]
            if len(names)!=len(set(names)) or any(PurePosixPath(m.name).is_absolute() or '..' in PurePosixPath(m.name).parts or not(m.isfile() or m.isdir()) for m in members):raise ValueError('Unsafe artifact archive')
            for i,_ in enumerate(receipt['inputs']):
                info=json.load(archive.extractfile('artifacts/fold%d.json'%i));payload=archive.extractfile('artifacts/event_identity%d.csv.gz'%i).read()
                if hashlib.sha256(payload).hexdigest()!=info['ledger_sha256']:raise ValueError('Ledger hash differs from skim provenance')
                target=row/('event_identity%d.csv.gz'%i);target.write_bytes(payload);save(row/('fold%d.json'%i),info)
                ledgers.append(dict(path=str(target.resolve()),sha256=sha256(target)));provenance.append(info)
        raw={v['fold']:next(item for item in receipt['artifacts'] if item['name']==v['fold']+'_raw.root') for v in receipt['validation']}
        jet_edges=list(map(float,config['settings']['JetPtBinEdgesEEC']));track_edges=list(map(float,config['settings']['TrackPtBinEdgesEEC']));it=track_edges.index(2.)
        activity=list(map(float,config['settings']['CentralityBinEdges']))
        scopes=[(-1.,100.,'integrated')] if 'integrated' in config['id'] else ([(0.,30.,'0_30'),(30.,50.,'30_50'),(50.,90.,'50_90')] if config['sample']=='OOMC' else [(-1.,100.,'inclusive')])
        for power in (1,2):
            paths={}
            for fold in ('A','B'):
                projections=[x for x in receipt['projections'] if x['input_sha256']==raw[fold]['sha256'] and x['projected_power']==power]
                if len(projections)==1:
                    artifact=next(item for item in receipt['artifacts'] if item['sha256']==projections[0]['output_sha256']);paths[fold]=local(artifact['url'])
                elif not projections and raw[fold]['sha256']+':'+str(power) in projection_index:
                    entry=projection_index[raw[fold]['sha256']+':'+str(power)];pr=json.loads(Path(entry['receipt']).read_text())
                    paths[fold]=Path(entry['output'])
                    if Path(pr['input'])!=local(raw[fold]['url']) or pr['power']!=power or pr['output_sha256']!=sha256(paths[fold]):raise ValueError('Derived projection identity mismatch')
                    if sha256(local(raw[fold]['url']))!=raw[fold]['sha256']:raise ValueError('Raw response hash changed')
                    projections=[pr];artifact=dict(name=paths[fold].name,url='file://'+str(paths[fold]),sha256=pr['output_sha256'],derivation_receipt=entry['receipt'])
                else:raise ValueError('Ambiguous/missing per-fold power; supply a verified projection index for raw production shards')
                products.append(dict(config=config['id'],phase=a.phase,shard=a.shard,fold=fold,power=power,raw=raw[fold],projected=artifact,projection=projections[0],receipt_path=str(local(config['output_url']+'/'+a.phase+'/job%05d.run.json'%a.shard))))
            evidence=row/('split_n%d.json'%power)
            save(evidence,dict(product_sha256={'train':sha256(paths['A']),'validation':sha256(paths['B'])},ledgers=ledgers,skim_provenance=provenance,embedding_source_reuse='NOT_PROVEN',scope=('PILOT: capped entries' if a.phase=='pilot' else 'PARTIAL PRODUCTION DIAGNOSTIC: complete entries of one shard; not full campaign')+'; shard '+str(a.shard),processed_expected=receipt['processed_expected']))
            for lo,hi,label in scopes:
                system='OO' if config['sample']=='OOMC' else 'pp';cid=system+'_'+label+'_n'+str(power);ic=activity.index(lo)
                keys={name:name+'/'+name+'_C%dT%d'%(ic,it) for name in ('jetPtUnfoldingMeasured','jetPtUnfoldingTruth','jetPtUnfoldingResponse')}
                keys.update(one_dimensional_response='oneDimensionalJetPtUnfoldingResponse/oneDimensionalJetPtUnfoldingResponse_C%d'%ic)
                channels.append(dict(id=cid,system=system,profile='preapproval-v6',activity=[lo,hi],power=power,particle_pt=2,train=str(paths['A']),validation=str(paths['B']),split_evidence=str(evidence.resolve()),truth_definition='response_marginal',root_keys=keys,fold_directions=['A_to_B','B_to_A'],qualification='DIAGNOSTIC_ONLY',input_phase=a.phase,input_shard=a.shard,processed_expected=receipt['processed_expected']))
                out=a.output/'figures'/cid
                expression='validation/preapproval/plotResponseInputs.C('+','.join([json.dumps(str(paths['A'])),json.dumps(str(out)),str(lo),str(hi)])+')'
                library=str(REPO/'validation/preapproval/evidence_v6_20261115/runtime/standardManager.so')
                commands.append('root -l -b -q -e '+shlex.quote('gSystem->Load('+json.dumps(library)+');')+' '+shlex.quote(expression)+' > '+shlex.quote(str(row/(cid+'_plots.log')))+' 2>&1')
    save(a.output/'products.json',dict(campaign=manifest['tag'],archive_sha256=manifest['archive_sha256'],products=products,jet_bins=[5,10,20,30,40,80,120,160,200,300,500,5020],reported_bins=[[10,20],[20,30],[30,40],[40,80],[80,120],[120,160]],status='OUTPUT_VALIDATED_'+a.phase.upper()+'_SHARD_PRODUCTS',shard=a.shard))
    save(a.output/'channels.json',dict(schema_version=1,profile='preapproval-v6',delta_r_region=[.008,.39],channels=channels))
    (a.output/'plot_inputs.sh').write_text('\n'.join(commands)+'\n')
    print(json.dumps(dict(channels=len(channels),fold_power_products=len(products),output=str(a.output))))
if __name__=='__main__':main()
