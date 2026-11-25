#!/usr/bin/env python3
"""Count receipt-bound native pair exports with the existing batch reducer.

Runs in Condor scratch; never reads forests or submits jobs. Keeps raw training
counts, independent holdout caches and exact raw identities for global reduction.
"""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import sys
import tarfile


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()


def fetch(url,path,checksum):
    subprocess.run(['xrdcp','--nopbar','--cksum','adler32','--posc',url,str(path)],check=True)
    if digest(path)!=checksum:raise ValueError('Input checksum mismatch: '+url)


def extract(archive_path,destination,expected):
    with tarfile.open(archive_path,'r:gz') as archive:
        members={}
        for member in archive:
            path=PurePosixPath(member.name)
            if path.is_absolute() or '..' in path.parts or not(member.isfile() or member.isdir()) or member.name in members:
                raise ValueError('Unsafe or duplicate export bundle member')
            members[member.name]=member
        if not set(expected)<=set(members):raise ValueError('Missing receipt-bound export members')
        for name in expected:
            member=members[name]
            if not member.isfile():raise ValueError('Expected export file')
            target=destination/name;target.parent.mkdir(parents=True,exist_ok=True)
            with archive.extractfile(member) as src,target.open('xb') as dst:shutil.copyfileobj(src,dst)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('job',type=Path);a=p.parse_args()
    job=json.loads(a.job.read_text());base=Path(__file__).resolve().parents[1]
    work=Path('pair_work');work.mkdir();counts=work/'counts';counts.mkdir()
    receipt_path=work/'native_receipt.json';fetch(job['receipt_url'],receipt_path,job['receipt_sha256'])
    receipt=json.loads(receipt_path.read_text())
    if receipt['status']!='PASS' or receipt['job_sha256']!=job['source_job_sha256'] or receipt['card_id']!=job['config']:
        raise ValueError('Native receipt identity mismatch')
    if receipt['phase']!='production' or receipt['processed_expected']!=sum(receipt['source_entries']):
        raise ValueError('Count stage requires complete uncapped source files')
    if len(receipt['inputs'])!=len(receipt['source_entries']) or receipt['inputs']!=job['inputs']:
        raise ValueError('Exact source inventory mismatch')
    if receipt['archive_sha256']!=job['source_archive_sha256']:
        raise ValueError('Source archive changed')
    bundle=next(x for x in receipt['artifacts'] if x['name']=='artifacts.tar.gz')
    archive=work/'exports.tar.gz';fetch(bundle['url'],archive,bundle['sha256'])
    names=[dict(jsonl=f'artifacts/pairs{i}.jsonl',metadata=f'artifacts/pairs{i}.jsonl.metadata.json',
        raw_ledger=f'artifacts/pairs{i}.native/reco.jsonl.events.jsonl') for i in range(len(receipt['inputs']))]
    exports=work/'exports';extract(archive,exports,[name for row in names for name in row.values()])
    tasks=[]
    for i,(inp,row,entries) in enumerate(zip(receipt['inputs'],names,receipt['source_entries'])):
        tasks.append(dict(system=job['system'],input=inp['path'],file_index=inp['index'],
            sample_namespace=job['namespace'],entry_limit=entries,input_identity=inp,
            preparation_version='preapproval-v6',native_export_sha256={k:digest(exports/v) for k,v in row.items()},
            scope='COMPLETE_FROZEN_SOURCE_FILE',source_receipt_sha256=job['receipt_sha256'],
            source_archive_sha256=receipt['archive_sha256'],working_point=job['working_point']))
    manifest=work/'tasks.json';manifest.write_text(json.dumps(dict(profile='preapproval-v6',tasks=tasks),indent=2)+'\n')
    for i,row in enumerate(names):
        cmd=[sys.executable,str(base/'validation/run3Pairs/batch_worker.py'),'--manifest',str(manifest),
             '--task-index',str(i),'--output-dir',str(counts),'--scratch',str(work/'scratch'),
             '--export-jsonl',str(exports/row['jsonl']),'--metadata',str(exports/row['metadata']),
             '--raw-ledger',str(exports/row['raw_ledger'])]
        with (counts/f'input{i}.log').open('w') as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    receipts=[json.loads(p.read_text()) for p in sorted(counts.glob('*.receipt.json'))]
    if len(receipts)!=len(tasks) or sum(r['event_counts']['raw'] for r in receipts)!=receipt['processed_expected']:
        raise ValueError('Reduced source coverage differs')
    shutil.copy2(manifest,counts/'tasks.json')
    artifact=work/'counts.tar.gz'
    with tarfile.open(artifact,'w:gz') as archive:archive.add(counts,arcname='counts')
    output=job['output_url'];remote=output.rsplit('/',1)[0]
    from urllib.parse import urlsplit
    parsed=urlsplit(remote);subprocess.run(['xrdfs','root://'+parsed.netloc,'mkdir','-p','/'+parsed.path.lstrip('/')],check=True)
    subprocess.run(['xrdcp','--nopbar','--cksum','adler32','--posc',str(artifact),output+'.tar.gz'],check=True)
    result=dict(status='COUNTS_COMPLETE_NOT_NORMALIZED',job_sha256=digest(a.job),source_receipt_sha256=job['receipt_sha256'],
        source_job_sha256=job['source_job_sha256'],tasks=tasks,event_counts=[r['event_counts'] for r in receipts],
        artifact=dict(url=output+'.tar.gz',sha256=digest(artifact),bytes=artifact.stat().st_size),
        reducer_sha256=digest(base/'validation/run3Pairs/batch_pairs.py'),
        core_sha256=digest(base/'validation/run3Pairs/pair_counts.py'))
    result_path=work/'receipt.json';result_path.write_text(json.dumps(result,indent=2)+'\n')
    subprocess.run(['xrdcp','--nopbar','--cksum','adler32','--posc',str(result_path),output+'.json'],check=True)
    print(json.dumps(result),flush=True)


if __name__=='__main__':main()
