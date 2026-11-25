#!/usr/bin/env python3
"""Run every frozen pp configuration for one input, with per-card checkpoints."""
import argparse
import datetime as dt
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import time
from types import SimpleNamespace
import uuid
import zlib


def sha256(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def now():return dt.datetime.now(dt.timezone.utc).isoformat()


class SharedInputError(RuntimeError):pass


class InputCache:
    """A private cache for one batch job; no shared writable production cache."""
    def __init__(self,path,check,download):
        self.path=Path(path).absolute();self.path.mkdir(parents=True,exist_ok=True)
        self.check=check;self.download=download

    def stage(self,record,destination):
        try:
            key=hashlib.sha256(json.dumps(record,sort_keys=True).encode()).hexdigest()
            cached=self.path/(key+'.root');proof=self.path/(key+'.json')
            before=self.check(record['url'],record)
            if cached.exists() or proof.exists():
                if not (cached.is_file() and proof.is_file()):raise ValueError('Incomplete shared-input cache')
                saved=json.loads(proof.read_text())
                if (saved['input']!=record or cached.stat().st_size!=record['size_bytes']
                        or sha256(cached)!=saved['sha256']):raise ValueError('Shared-input cache differs from frozen source')
                print('CACHE_REUSE',record['url'],flush=True)
            else:
                temporary=self.path/(key+'.'+uuid.uuid4().hex+'.partial')
                try:
                    self.download(record,temporary)
                    saved=dict(input=record,sha256=sha256(temporary),created_utc=now())
                    temporary.chmod(0o444)
                    temporary.replace(cached)
                    proof.write_text(json.dumps(saved,sort_keys=True)+'\n')
                    proof.chmod(0o444)
                finally:
                    if temporary.exists():temporary.unlink()
                print('CACHE_STAGED',record['url'],flush=True)
            after=self.check(record['url'],record)
            if before!=after:raise ValueError('Remote source changed while using cache')
            Path(destination).symlink_to(cached)
            return dict(before=before,after=after)
        except Exception as error:
            raise SharedInputError(str(error)) from error


def validate_receipt(receipt,config,index,manifest,archive_sha256):
    expected=dict(campaign=manifest['tag'],card_id=config['id'],index=index,
                  input=manifest['inputs'][index],archive_sha256=archive_sha256,card_sha256=config['card_sha256'])
    identity=hashlib.sha256(json.dumps(expected,sort_keys=True).encode()).hexdigest()
    roots={'A.root','B.root'} if config['producer']=='folded' else ({'pairs.native__reco.root','pairs.native__gen.root'} if config['producer']=='pairs' else {'raw.root'})
    artifacts=receipt.get('artifacts',[])
    if (receipt.get('status')!='PASS' or receipt.get('job_sha256')!=identity or receipt.get('smoke_events')!=0
            or receipt.get('source_entries')!=manifest['inputs'][index]['entries']
            or len(artifacts)!=len(roots)+1 or {a['name'] for a in artifacts}!=roots|{'artifacts.tar.gz'}):
        raise ValueError('Incomplete or mismatched production receipt')
    reports=receipt.get('validation',[])
    if config['producer']=='folded' and {r.get('fold') for r in reports}!={'A','B'}:
        raise ValueError('Missing folded validation')
    if config['producer']=='pairs' and {r.get('card_id') for r in reports}!={config['id'],config['paired_card']}:
        raise ValueError('Missing paired validation')
    if not reports:raise ValueError('Missing native validation')


def card_process(args):
    """Load the unchanged frozen worker; replace only its local staging adapter."""
    sys.path.insert(0,str(Path.cwd()/'condor'))
    import new_ppmc_worker as worker
    from frozen_input import check_source_identity
    cache=InputCache(args.cache,check_source_identity,worker.stage)
    worker.stage=cache.stage
    namespace=SimpleNamespace(card_id=args.card_id,index=args.index,archive_sha256=args.archive_sha256,
                              smoke=args.smoke,work=str(Path(args.work).absolute()),cache=None)
    try:
        worker.run(namespace)
        work=Path(namespace.work)
        selected=work/('local_validation.json' if args.smoke else ('previous.json' if (work/'previous.json').exists() else 'result.run.json'))
        receipt=json.loads(selected.read_text())
        manifest=json.loads((Path.cwd()/'campaign.json').read_text())
        config=next(c for c in manifest['configurations'] if c['id']==args.card_id)
        if not args.smoke:validate_receipt(receipt,config,args.index,manifest,args.archive_sha256)
        result=dict(card_id=args.card_id,status='PASS',outcome='SMOKE' if args.smoke else ('REUSED' if selected.name=='previous.json' else 'PRODUCED'),
                    receipt_url=config['output_url']+'/job%05d.run.json'%args.index,
                    receipt_sha256=sha256(selected),job_sha256=receipt['job_sha256'],
                    artifacts=receipt.get('artifacts',[]),validated_utc=now())
        (work/'grouped_card_result.json').write_text(json.dumps(result,indent=2)+'\n')
        return 0
    except Exception as error:
        print('CARD_ERROR',type(error).__name__,str(error),flush=True)
        for log in sorted((Path(args.work)/'artifacts').rglob('*.log')):
            print('FAILED_NATIVE_LOG',log,flush=True)
            print(''.join(log.read_text(errors='replace').splitlines(keepends=True)[-60:]),flush=True)
        return 86 if isinstance(error,SharedInputError) else 1


def run_sequence(configs,execute,report_path,initial):
    """Continue independent cards after an isolated failure; fail the group."""
    report={**initial,'cards':[],'status':'RUNNING'}
    def save():Path(report_path).write_text(json.dumps(report,indent=2)+'\n')
    save()
    for config in configs:
        row=execute(config)
        report['cards'].append(row);save()
        if row.get('fatal'):break
    report['completed_cards']=sum(c.get('status')=='PASS' for c in report['cards'])
    report['status']='PASS' if len(report['cards'])==len(configs) and report['completed_cards']==len(configs) else 'FAILED'
    report['finished_utc']=now();save()
    return report


def upload(source,url,copy_func,xrd_path):
    subprocess.run(['xrdcp','--retry','3','--cksum','adler32','--posc',str(source),url],check=True)
    host,path=xrd_path(url)
    result=subprocess.run(['xrdfs',host,'query','checksum',path],capture_output=True,text=True,check=True)
    checksum=1
    with Path(source).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):checksum=zlib.adler32(block,checksum)
    if result.stdout.split()[-1].lower().lstrip('0')!=('%08x'%(checksum & 0xffffffff)).lstrip('0'):
        raise ValueError('Grouped artifact upload checksum differs')


def publish(report,work,group,index,helpers):
    prefix=group['group_output_url']+'/job%05d'%index
    attempt=prefix+'/attempt_'+uuid.uuid4().hex
    host,directory=helpers.xrd_path(attempt)
    subprocess.run(['xrdfs',host,'mkdir','-p',directory],check=True)
    bundle=work/'group_logs.tar.gz'
    with tarfile.open(bundle,'w:gz',compresslevel=1) as archive:archive.add(work/'logs',arcname='logs')
    log_url=attempt+'/logs.tar.gz'
    upload(bundle,log_url,helpers.copy,helpers.xrd_path)
    report['group_log_artifact']=dict(url=log_url,sha256=sha256(bundle),size_bytes=bundle.stat().st_size)
    selected=work/'group_result.json';selected.write_text(json.dumps(report,indent=2)+'\n')
    upload(selected,attempt+'/run.json',helpers.copy,helpers.xrd_path)
    if report['status']=='PASS':
        canonical=prefix+'.run.json'
        if helpers.remote_exists(canonical):
            target=work/'previous_group.json';helpers.copy(canonical,target)
            previous=json.loads(target.read_text())
            def products(data):return [(c['card_id'],c['job_sha256'],c['receipt_sha256']) for c in data['cards']]
            if previous.get('status')!='PASS' or previous.get('group_manifest_sha256')!=report['group_manifest_sha256'] or products(previous)!=products(report):
                raise ValueError('Conflicting completed grouped receipt')
        else:
            upload(selected,canonical,helpers.copy,helpers.xrd_path)
            target=work/'group_readback.json';helpers.copy(canonical,target)
            if target.read_bytes()!=selected.read_bytes():raise ValueError('Grouped receipt readback mismatch')
        print('GROUP_SUCCESS',canonical,flush=True)
    else:print('GROUP_FAILED_REPORT',attempt+'/run.json',flush=True)


def group_process(args):
    start=Path.cwd();master=start/'analysis'
    group=json.loads((start/'grouping.json').read_text())
    if sha256(Path(__file__))!=group['driver_sha256']:raise ValueError('Grouped driver differs')
    if sha256(master/'campaign.json')!=group['analysis_manifest_sha256']:raise ValueError('Frozen analysis manifest differs')
    manifest=json.loads((master/'campaign.json').read_text())
    if not 0<=args.index<len(manifest['inputs']):raise ValueError('Invalid source index')
    for path,digest in manifest['runtime_sha256'].items():
        if sha256(master/path)!=digest:raise ValueError('Frozen runtime differs: '+path)
    configs=[c for c in manifest['configurations'] if c['submit_enabled']]
    if [c['id'] for c in configs]!=group['configuration_ids']:raise ValueError('Configuration coverage differs')
    if args.cards:
        if not args.smoke:raise ValueError('Card subsets are only permitted for local smoke checks')
        requested=args.cards.split(',')
        if len(set(requested))!=len(requested) or set(requested)-{c['id'] for c in configs}:raise ValueError('Invalid smoke cards')
        configs=[next(c for c in configs if c['id']==name) for name in requested]
    work=Path(args.work).absolute() if args.work else start/'group_job'
    work.mkdir(parents=True,exist_ok=False);(work/'logs').mkdir()
    cache=Path(args.cache).absolute() if args.cache else work/'input_cache'
    if args.cache and not args.smoke:raise ValueError('External caches are only permitted for smoke checks')
    initial=dict(group=group['tag'],original_campaign=manifest['tag'],source_index=args.index,
                 source_input=manifest['inputs'][args.index],group_manifest_sha256=sha256(start/'grouping.json'),
                 analysis_archive_sha256=group['archive_sha256'],driver_sha256=group['driver_sha256'],
                 expected_cards=len(configs),started_utc=now(),smoke_events=args.smoke)
    def execute(config):
        cid=config['id'];home=work/cid
        shutil.copytree(master,home/'analysis')
        command=[sys.executable,str(Path(__file__).resolve()),'_card',cid,str(args.index),group['archive_sha256'],
                 '--cache',str(cache),'--work',str(home/'work'),'--smoke',str(args.smoke)]
        log=work/'logs'/(cid+'.log');started=time.monotonic()
        print('CARD_START',cid,now(),flush=True)
        with log.open('w') as stream:
            result=subprocess.run(command,cwd=home/'analysis',stdout=stream,stderr=subprocess.STDOUT)
        receipt=home/'work/grouped_card_result.json'
        if result.returncode==0 and receipt.exists():
            row=json.loads(receipt.read_text())
        else:
            row=dict(card_id=cid,status='FAILED',exit_code=result.returncode,fatal=result.returncode==86)
            print(''.join(log.read_text(errors='replace').splitlines(keepends=True)[-80:]),flush=True)
        row['wall_seconds']=round(time.monotonic()-started,3)
        row['log_sha256']=sha256(log)
        # Per-card publication and readback have finished before successful cleanup.
        # Failed partial products are never selected by a PASS receipt; their logs remain.
        shutil.rmtree(home)
        print('CARD_FINISH',cid,row['status'],row.get('outcome',''),row['wall_seconds'],flush=True)
        return row
    report=run_sequence(configs,execute,work/'group_result.json',initial)
    if args.smoke:
        print(json.dumps(dict(status='GROUP_SMOKE_'+report['status'],cards=report['completed_cards'],work=str(work))),flush=True)
    else:
        sys.path.insert(0,str(master/'condor'))
        import run3_mc_worker as helpers
        publish(report,work,group,args.index,helpers)
    return 0 if report['status']=='PASS' else 1


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='mode',required=True)
    group=sub.add_parser('group');group.add_argument('index',type=int);group.add_argument('--smoke',type=int,default=0);group.add_argument('--cards');group.add_argument('--work');group.add_argument('--cache')
    card=sub.add_parser('_card');card.add_argument('card_id');card.add_argument('index',type=int);card.add_argument('archive_sha256');card.add_argument('--cache',required=True);card.add_argument('--work',required=True);card.add_argument('--smoke',type=int,default=0)
    args=parser.parse_args()
    if args.smoke<0:parser.error('Negative smoke count')
    return card_process(args) if args.mode=='_card' else group_process(args)

if __name__=='__main__':sys.exit(main())
