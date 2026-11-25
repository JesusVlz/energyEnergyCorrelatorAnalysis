#!/usr/bin/env python3
"""Project completed OO merges and retain both fold and inclusive products."""
import argparse
import concurrent.futures
import datetime as dt
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

from mergeNewOOMC import digest, publish, save

REPO = Path(__file__).resolve().parents[1]


def merge_path(output, unit):
    return output/unit['scope']/unit['card_id']/'merged'/(unit['id']+'.root')


def execute(command, log):
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open('w') as stream:
        subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)


def combine(left, right, args):
    if left['indices'] != right['indices'] or left['card_id'] != right['card_id']:
        raise ValueError('Fold source selections differ')
    records=[]
    for unit in (left,right):
        path=merge_path(args.output,unit)
        receipt=json.loads(path.with_suffix('.merge.json').read_text())
        records.append(dict(path=str(path),sha256=receipt['artifact']['sha256'],
            size_bytes=path.stat().st_size,expected_totals=receipt['validation']['expected_totals'],
            fold=unit['fold'],receipt_path=str(path.with_suffix('.merge.json')),
            receipt_sha256=digest(path.with_suffix('.merge.json'))))
    unit={k:v for k,v in left.items() if k!='records'}
    unit.update(id=left['card_id']+'__all',fold='all',artifact='A+B.root',records=records,
        expected_totals={k:sum(r['expected_totals'][k] for r in records)
            for k in ('all_events','inclusive_jet_entries','eec_entries')})
    unit.update(processed_events=unit['expected_totals']['all_events'],input_count=2,
        input_bytes=sum(r['size_bytes'] for r in records),bundle_bytes=0,
        parent_artifact_count=2,derived_from_units=[left['id'],right['id']],
        source_file_count=len(left['indices']))
    if unit['expected_totals']['all_events'] != unit['source_events']:
        raise ValueError('A+B event coverage differs from original forest coverage')
    inventory=args.output/'provenance'/(unit['id']+'.inventory.json')
    if inventory.exists():
        if json.loads(inventory.read_text()) != {'units':[unit]}:
            raise ValueError('Changed inclusive merge inventory')
    else:
        save(inventory,{'units':[unit]})
    command=[sys.executable,str(REPO/'condor/mergeNewOOMC.py'),'--inventory',str(inventory),
        '--work',str(args.work/'combined'),'--output',str(args.output),'--unit',unit['id'],
        '--batch-size','2']
    execute(command,args.output/'logs'/(unit['id']+'.merge.log'))
    return unit


def project_unit(unit,args):
    source=merge_path(args.output,unit)
    merged=json.loads(source.with_suffix('.merge.json').read_text())
    if (merged.get('status')!='PASS' or merged['unit_id']!=unit['id'] or
            merged['card_id']!=unit['card_id'] or merged['scope']!=unit['scope'] or
            merged['artifact']['sha256']!=digest(source)):
        raise ValueError('Projection input differs from authoritative merge receipt')
    for key in ('all_events','inclusive_jet_entries','eec_entries'):
        if merged['validation']['expected_totals'][key]!=unit['expected_totals'][key]:
            raise ValueError('Projection input coverage differs from inventory')
    target=args.output/unit['scope']/unit['card_id']/'projections'/unit['fold']
    if (target/'projection.json').exists():
        result=json.loads((target/'projection.json').read_text())
        # The dedicated projector owns validation and immutable output hashes.
        if result.get('status') != 'PASS':
            raise ValueError('Existing projection is not validated: '+str(target))
        expected_powers=[1] if int(unit['settings']['FilledHistograms'][0])==67 else [1,2]
        if result['eec_mode']!='raw' or [p['power'] for p in result['products']]!=expected_powers:
            raise ValueError('Existing projection mode/powers differ')
        if result['input_sha256'] != digest(source):
            raise ValueError('Existing projection input differs')
        for product in result['products']:
            if product['library_sha256']!=digest(args.library):
                raise ValueError('Existing projection library differs')
            if digest(product['path']) != product['sha256']:
                raise ValueError('Existing projected product differs')
        return dict(unit=unit['id'],status='PASS',directory=str(target),reused=True)
    memory=Path('/dev/shm')/('jvelazqu_oomc_projection_'+str(os.getuid()))
    use_memory=shutil.disk_usage('/dev/shm').free>4*1024**3
    if use_memory:
        memory.mkdir(exist_ok=True)
    local=(memory if use_memory else args.work/'projections')/unit['id']
    if local.exists():
        quarantine=args.work/'failed_projections'/(unit['id']+'.'+str(time.time_ns()))
        quarantine.parent.mkdir(parents=True,exist_ok=True)
        shutil.move(str(local),str(quarantine))
    command=(["env", "TMPDIR="+str(memory)] if use_memory else []) + [sys.executable,str(REPO/'condor/projectNewOOMC.py'),'--input',str(source),
        '--output-dir',str(local),'--category','auto','--eec-mode','raw','--library',str(args.library)]
    execute(command,args.output/'logs'/(unit['id']+'.projection.log'))
    result=json.loads((local/'projection.json').read_text())
    if result.get('status') != 'PASS':
        raise ValueError('Projection validation failed')
    if target.exists():
        raise ValueError('Uncommitted projection destination exists')
    for product in result['products']:
        product['staging_path']=product['path']
        product['path']=str(target/Path(product['path']).name)
        product['standard_projection_receipt']=str(target/Path(product['standard_projection_receipt']).relative_to(local))
    result['publication']='Local ROOT updates and validation, followed by hash-verified directory publication'
    save(local/'projection.json',result)
    temporary=target.with_name(target.name+'.partial')
    temporary.parent.mkdir(parents=True,exist_ok=True)
    if temporary.exists():
        temporary.rename(temporary.with_name(temporary.name+'.interrupted.'+str(time.time_ns())))
    shutil.copytree(local,temporary)
    for product in result['products']:
        if digest(temporary/Path(product['path']).name) != product['sha256']:
            raise ValueError('Projected publication checksum differs')
    temporary.rename(target)
    shutil.rmtree(local)
    return dict(unit=unit['id'],status='PASS',directory=str(target),reused=False)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inventory',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--library',type=Path,required=True)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--status-file',default='projection_status.json')
    p.add_argument('--merge-status-file',default='merge_status.json')
    args=p.parse_args()
    for name in ('inventory','output','work','library'):
        setattr(args,name,getattr(args,name).resolve())
    original=json.loads(args.inventory.read_text())['units']
    tasks={u['id']:dict(unit=u,parents=[u]) for u in original}
    for left in original:
        if left['fold']=='A':
            right=next(u for u in original if u['card_id']==left['card_id'] and u['fold']=='B')
            tasks[left['card_id']+'__all']=dict(unit=None,parents=[left,right])
    pending=set(tasks)
    results=[]
    def run_task(task):
        unit=task['unit'] if task['unit'] else combine(*task['parents'],args)
        return project_unit(unit,args)
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        running={}
        while pending or running:
            for uid,future in list(running.items()):
                if future.done():
                    try:
                        result=future.result()
                    except Exception as error:
                        result=dict(unit=uid,status='FAILED',error=str(error))
                    results.append(result)
                    print(json.dumps(result),flush=True)
                    del running[uid]
                    save(args.output/args.status_file,results)
            for uid in sorted(pending):
                if len(running)>=args.workers: break
                task=tasks[uid]
                if all(merge_path(args.output,u).with_suffix('.merge.json').exists() for u in task['parents']):
                    running[uid]=pool.submit(run_task,task)
                    pending.remove(uid)
            merge_status=args.output/args.merge_status_file
            if pending and merge_status.exists():
                failures={r['unit'] for r in json.loads(merge_status.read_text()) if r['returncode']}
                for uid in sorted(pending):
                    if any(u['id'] in failures for u in tasks[uid]['parents']):
                        results.append(dict(unit=uid,status='BLOCKED_BY_MERGE'))
                        pending.remove(uid)
            if pending or running: time.sleep(5)
    save(args.output/args.status_file,results)
    if any(r['status']!='PASS' for r in results):
        raise SystemExit('Some projections require inspection')
    print('ALL_PROJECTIONS_VALIDATED',len(results),flush=True)


if __name__=='__main__':
    main()
