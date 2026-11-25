#!/usr/bin/env python3
"""Resume ready native/paired-export v6 companions as independent Condor jobs.

Reuse frozen workers, cards, pilot checks, receipt validation and controller lock.
Only explicit all-at-once authorization overrides the original queue budget.
"""
import argparse
import datetime as dt
import fcntl
import json
from pathlib import Path
import re
import subprocess
import uuid

from manageRun3MC import verify, v6_receipt, parse_submission
from parallelFullClosure import no_active, campaign_constraint, SCHEDD
from mergeRun3MC import digest, require, write_json


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def description(original, folder, items, token):
    require(original.count('queue 1') == 1, 'Expected frozen one-process submit template')
    for key, value in {'log':str(folder/'logs/jobs.$(ClusterId).log'),
                       'output':str(folder/'logs/job.$(ClusterId).$(ProcId).out'),
                       'error':str(folder/'logs/job.$(ClusterId).$(ProcId).err')}.items():
        original, count = re.subn(r'^'+key+r'\s*=.*$',key+' = '+value,original,flags=re.M)
        require(count == 1, 'Missing/duplicate submit field '+key)
    require(not re.search(r'(?im)^\s*(max_materialize|max_idle|concurrency_limits)\s*=', original), 'Unexpected queue throttle')
    return original.replace('queue 1', '+EECRun3Attempt = "$(attempt)"\n'+
        '+EECCompanionIntent = "'+token+'"\nqueue shard,attempt from '+str(items))


def terminal_failure(root, prior):
    require('cluster' in prior and 'proc' in prior, 'Unresolved previous submission intent')
    result = subprocess.run(['condor_history','-name',SCHEDD,
        str(prior['cluster'])+'.'+str(prior['proc']),'-json','-match','1'],
        capture_output=True,text=True,check=True,timeout=45)
    ads = json.loads(result.stdout or '[]')
    require(len(ads)==1 and (ads[0].get('JobStatus')==3 or
        (ads[0].get('JobStatus')==4 and (ads[0].get('ExitBySignal') or
         isinstance(ads[0].get('ExitCode'),int) and ads[0]['ExitCode']!=0))),
        'Previous job not proven failed/removed; no duplicate submission')
    return {k:ads[0].get(k) for k in ('ClusterId','ProcId','JobStatus','ExitCode','ExitBySignal')}


def prepare(root, configs, authorized):
    require(authorized, 'Explicit all-at-once authorization required')
    with (root/'.v6_controller.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        manifest=verify(root); state=json.loads((root/'v6_submissions.json').read_text())
        selected=[c for c in manifest['configurations'] if c['id'] in configs]
        require({c['id'] for c in selected}==set(configs), 'Unknown/duplicate configuration selection')
        require(all(c['submit_enabled'] and c['family'] in ('G0','Q0','P0') and
            c['producer'] in ('native','pair_export') for c in selected), 'Only ready G0/Q0/P0 companions')
        require(not any(c['id'] in manifest.get('production_blocks',{}) for c in selected), 'Input-blocked configuration')
        no_active(campaign_constraint(manifest))
        folder=root/('parallel_companions_'+uuid.uuid4().hex[:12]);folder.mkdir();(folder/'logs').mkdir()
        groups=[]; validated=[]
        for config in selected:
            require(v6_receipt(root,manifest,config,'pilot',0) is not None, 'Missing validated pilot '+config['id'])
            jobs=[]
            for shard in range(config['job_count']):
                logical=config['id']+':production:'+str(shard)
                receipt=v6_receipt(root,manifest,config,'production',shard)
                if receipt:
                    path=Path(manifest['output_root'])/config['sample']/config['id']/'production'/('job%05d.run.json'%shard)
                    validated.append(dict(logical=logical,path=str(path),sha256=digest(path)));continue
                prior=state['jobs'].get(logical)
                evidence=terminal_failure(root,prior) if prior else None
                jobs.append(dict(logical=logical,card_id=config['id'],phase='production',shard=shard,
                    attempt=uuid.uuid4().hex,previous=prior,terminal_failure=evidence))
            token=uuid.uuid4().hex; items=folder/(config['id']+'.items')
            items.write_text(''.join('%d %s\n'%(j['shard'],j['attempt']) for j in jobs))
            text=description((root/config['sample']/config['id']/'production.sub').read_text(),folder,items,token)
            sub=folder/(config['id']+'.sub');sub.write_text(text)
            if jobs:
                ads=folder/(config['id']+'.ads')
                subprocess.run(['condor_submit','-name',SCHEDD,'-dry-run',str(ads),str(sub)],check=True,capture_output=True,text=True,timeout=90)
                content=ads.read_text()
                require(len(re.findall(r'^ProcId\s*=\s*\d+\s*$',content,re.M))==len(jobs),'Dry-run job count mismatch')
                require(all(j['attempt'] in content and j['logical'] in content for j in jobs),'Dry-run identity mismatch')
            groups.append(dict(config=config['id'],intent=token,jobs=jobs,submit=str(sub),status='PREPARED'))
        index=dict(status='PREPARED',created_utc=now(),root=str(root),archive_sha256=manifest['archive_sha256'],
            manifest_sha256=digest(root/'manifest.json'),previous_state_sha256=digest(root/'v6_submissions.json'),
            authorization='User authorized all remaining shards in parallel; fixed finite set below.',
            concurrent_job_budget=sum(len(g['jobs']) for g in groups),groups=groups,validated=validated,
            controller_sha256={str(Path(__file__).parent/name):digest(Path(__file__).parent/name)
                for name in ('parallelRun3Companions.py','manageRun3MC.py','parallelFullClosure.py','mergeRun3MC.py')},
            file_sha256={p.name:digest(p) for p in folder.iterdir() if p.is_file()})
        write_json(folder/'index.json',index)
        print(json.dumps(dict(folder=str(folder),pending=index['concurrent_job_budget'],reused=len(validated))),flush=True)
        return folder


def submit(root, folder):
    with (root/'.v6_controller.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        manifest=verify(root); index=json.loads((folder/'index.json').read_text())
        require(index['status']=='PREPARED','Submission already attempted; reconcile receipts/intents')
        require(index['manifest_sha256']==digest(root/'manifest.json') and
            index['previous_state_sha256']==digest(root/'v6_submissions.json'),'Campaign state changed')
        for name,checksum in index['controller_sha256'].items():require(digest(Path(name))==checksum,'Controller changed')
        for name,checksum in index['file_sha256'].items():require(digest(folder/name)==checksum,'Prepared control changed')
        for row in index['validated']:require(digest(row['path'])==row['sha256'],'Validated receipt changed')
        no_active(campaign_constraint(manifest))
        statepath=root/'v6_submissions.json';state=json.loads(statepath.read_text())
        def save():
            temp=statepath.with_suffix('.companions.tmp');write_json(temp,state);temp.replace(statepath)
            write_json(folder/'index.json',index)
        index['status']='SUBMISSION_INTENT'
        for group in index['groups']:
            for job in group['jobs']:
                record={k:job[k] for k in ('attempt','phase','shard','card_id')}
                record.update(status='INTENT',utc=now(),parallel_index=str(folder/'index.json'))
                if job['previous']:record['previous_attempts']=[job['previous']]
                state['jobs'][job['logical']]=record
        save()
        for group in index['groups']:
            if not group['jobs']:group['status']='ALREADY_COMPLETE';save();continue
            try:
                result=subprocess.run(['condor_submit','-name',SCHEDD,'-terse',group['submit']],cwd=root,capture_output=True,text=True,timeout=120)
                group.update(returncode=result.returncode,stdout=result.stdout,stderr=result.stderr);save()
                require(result.returncode==0,'Condor submission failed; intent retained')
                cluster,count=parse_submission(result.stdout)
                require(count==len(group['jobs']),'Accepted process count differs')
                for proc,job in enumerate(group['jobs']):state['jobs'][job['logical']].update(status='SUBMITTED',cluster=cluster,proc=proc)
                group.update(status='SUBMITTED',cluster=cluster,processes=count);save()
                print(group['config'],cluster,count,flush=True)
            except BaseException:
                index['status']='UNRESOLVED_SUBMISSION';save();raise
        index.update(status='SUBMITTED',submitted_utc=now());save()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=('prepare','submit'))
    p.add_argument('--root',type=Path,required=True);p.add_argument('--configs');p.add_argument('--folder',type=Path)
    p.add_argument('--all-at-once-authorized',action='store_true');a=p.parse_args()
    if a.command=='prepare':
        require(bool(a.configs),'Explicit config list required');prepare(a.root,a.configs.split(','),a.all_at_once_authorized)
    else:
        require(a.folder is not None,'Prepared folder required');submit(a.root,a.folder)
