#!/usr/bin/env python3
"""Condor stages: global raw-count training, independent holdout, final ROOT review.

Reuses the existing scientific reducers. Never applies candidate maps to physics
production or treats operational completion as a closure qualification.
"""
import argparse,json,shutil,subprocess,sys,tarfile
from pathlib import Path
from urllib.parse import urlsplit
from reduceRun3PairExports import digest,fetch,extract
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'validation/run3Pairs'))
import batch_pairs as batch
import pair_counts as core

def source(record,work):
    work.mkdir(parents=True,exist_ok=True)
    receipt=work/'receipt.json';fetch(record['receipt_url'],receipt,record['receipt_sha256'])
    r=json.loads(receipt.read_text())
    if r['job_sha256']!=record['job_sha256'] or r['status']!=record['expected_status']:raise ValueError('Stage receipt identity mismatch')
    artifact=work/'artifact.tar.gz';fetch(r['artifact']['url'],artifact,r['artifact']['sha256'])
    return r,artifact

def counts(record,work,destination,holdout_only=False):
    r,archive=source(record,work)
    tasks=r['tasks'];expected=[]
    for task in tasks:
        prefix=f"counts/{task['system']}_{task['file_index']:03d}"
        expected.extend(prefix+suffix for suffix in (['.holdout.jsonl.gz'] if holdout_only else ['.counts.json.gz','.holdout.jsonl.gz','.identities.bin.gz','.receipt.json']))
    extract(archive,destination,expected);archive.unlink()
    return tasks

def training(record,work,destination):
    r,archive=source(record,work);extract(archive,destination,['products/training.json.gz']);archive.unlink()
    return destination/'products/training.json.gz'

def publish(job,jobpath,products,extra):
    artifact=Path('result.tar.gz')
    with tarfile.open(artifact,'w:gz') as archive:archive.add(products,arcname='products')
    output=job['output_url'];remote=urlsplit(output.rsplit('/',1)[0])
    subprocess.run(['xrdfs','root://'+remote.netloc,'mkdir','-p','/'+remote.path.lstrip('/')],check=True)
    subprocess.run(['xrdcp','--nopbar','--cksum','adler32','--posc',str(artifact),output+'.tar.gz'],check=True)
    r=dict(status={'train':'TRAINING_COMPLETE_CANDIDATE','validate':'HOLDOUT_SHARD_COMPLETE','finalize':'FULL_PAIR_DIAGNOSTICS_COMPLETE_NOT_QUALIFIED'}[job['stage']],job_sha256=digest(jobpath),stage=job['stage'],artifact=dict(url=output+'.tar.gz',sha256=digest(artifact),bytes=artifact.stat().st_size),qualification='NOT_QUALIFIED; finite-training-map uncertainty pending; normalized-shape boundary requirement preserved',**extra)
    Path('receipt.json').write_text(json.dumps(r,indent=2)+'\n')
    subprocess.run(['xrdcp','--nopbar','--cksum','adler32','--posc','receipt.json',output+'.json'],check=True)
    print(json.dumps(r),flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('job',type=Path);a=p.parse_args();job=json.loads(a.job.read_text())
    work=Path('stage_work');work.mkdir();products=work/'products';products.mkdir()
    core.configure_profile('preapproval-v6');extra={}
    if job['stage']=='train':
        tasks=[]
        for i,record in enumerate(job['counts']):tasks.extend(counts(record,work/f'fetch_{i}',work))
        tasks.sort(key=lambda t:t['file_index'])
        if [t['input_identity'] for t in tasks]!=job['expected_inputs'] or len({t['file_index'] for t in tasks})!=len(tasks):raise ValueError('Full frozen file inventory mismatch')
        manifest=products/'tasks.json';batch.write_json(manifest,dict(profile='preapproval-v6',tasks=tasks))
        result=batch.merge_training(manifest,work/'counts',job['system'],products/'training.json.gz',work/'identities.sqlite')
        subprocess.run([sys.executable,str(BASE/'validation/run3Pairs/batch_plot.py'),str(products/'training.json.gz'),str(products/'tables'),'--tables-only'],check=True)
        table=next((products/'tables').glob('trackPairEfficiencyCorrection_*.root'))
        curves=products/'pairEfficiency';curves.mkdir()
        for activity in range(4 if job['system']=='OO' else 1):
            for jet in range(-1,11):
                prefix=curves/f"C{activity}_{'independent' if jet<0 else 'J'+str(jet)}_pt6_8_3_4"
                args=','.join([json.dumps(str(table)),json.dumps(str(prefix)),json.dumps(job['system']),json.dumps(job['working_point']),str(activity),str(jet),json.dumps('Candidate; full training sample')])
                subprocess.run(['root','-l','-b','-q',str(BASE/'plotting/plotRun3PairEfficiency.C')+'('+args+')'],check=True)
        extra=dict(event_counts=result['event_counts'],identity_audit=result['identity_audit'],training_sha256=digest(products/'training.json.gz'),tasks=len(tasks))
    elif job['stage']=='validate':
        trained=training(job['training'],work/'train_input',work/'train')
        tasks=counts(job['counts'],work/'count_input',work,True)
        for task in tasks:
            prefix=f"{task['system']}_{task['file_index']:03d}"
            batch.validate_cache(work/'counts'/(prefix+'.holdout.jsonl.gz'),trained,products/(prefix+'.validation.json.gz'))
        extra=dict(prefixes=[f"{t['system']}_{t['file_index']:03d}" for t in tasks],training_sha256=digest(trained))
    elif job['stage']=='finalize':
        trained=training(job['training'],work/'train_input',work/'train');validation=work/'validation'
        expected=set(s['prefix'] for s in batch.read_json(trained)['shards']);seen=set()
        for i,record in enumerate(job['validation']):
            r,archive=source(record,work/f'validation_{i}')
            if r['training_sha256']!=digest(trained) or seen.intersection(r['prefixes']):raise ValueError('Validation training/coverage mismatch')
            seen.update(r['prefixes']);extract(archive,validation,['products/'+prefix+'.validation.json.gz' for prefix in r['prefixes']]);archive.unlink()
        if seen!=expected:raise ValueError('Incomplete holdout inventory')
        result=batch.merge_validation(trained,validation/'products',products/'candidate.json.gz')
        subprocess.run([sys.executable,str(BASE/'validation/run3Pairs/batch_plot.py'),str(products/'candidate.json.gz'),str(products/'closure'),'--absolute-only'],check=True)
        extra=dict(event_counts=result['event_counts'],shape_status=result['shape_status'],unsupported_holdout_bins=len(result['unsupported_holdout_bins']),training_sha256=digest(trained))
    else:raise ValueError('Unknown stage')
    publish(job,a.job,products,extra)
if __name__=='__main__':main()
