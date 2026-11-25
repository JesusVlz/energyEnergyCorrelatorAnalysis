#!/usr/bin/env python3
"""Validate, explicitly submit, or inspect a prepared R4 MC production."""
import argparse
import datetime as dt
import hashlib
import json
import os
import re
import uuid
from pathlib import Path
import subprocess
import tempfile


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def verify(root):
    manifest = json.loads((root / 'manifest.json').read_text())
    if str(root) != manifest['production_root']:
        raise ValueError('Use the installed production directory: ' + manifest['production_root'])
    if sha256(root / 'analysis_payload.tar.gz') != manifest['archive_sha256']:
        raise ValueError('Payload changed after preparation')
    for config in manifest['configurations']:
        if sha256(root / config['card']) != config['card_sha256']:
            raise ValueError('Reviewed card changed: ' + config['id'])
    for relative, checksum in manifest.get('control_sha256', {}).items():
        if sha256(root / relative) != checksum:
            raise ValueError('Submission/worker controls changed: ' + relative)
    return manifest


def parse_submission(stdout):
    match = re.fullmatch(r'(\d+)\.(\d+)(?:\s*-\s*(\d+)\.(\d+))?', stdout.strip())
    if not match:
        raise ValueError('Unrecognized scheduler response: ' + stdout)
    cluster, first = int(match[1]), int(match[2])
    last_cluster = int(match[3]) if match[3] else cluster
    last = int(match[4]) if match[4] else first
    if last_cluster != cluster or first != 0 or last < first:
        raise ValueError('Unexpected scheduler job range: ' + stdout)
    return cluster, last - first + 1


def v6_receipt(root, manifest, config, phase, shard):
    """Accept only a frozen-job receipt and byte-verified published artifacts."""
    from urllib.parse import urlsplit
    def local(url):
        parsed=urlsplit(url)
        if parsed.scheme!='root' or parsed.netloc!='eoscms.cern.ch':
            raise ValueError('Unexpected artifact endpoint')
        path=Path('/'+parsed.path.lstrip('/'))
        if not path.is_relative_to(manifest['output_root']):raise ValueError('Artifact outside campaign')
        return path
    path=local(config['output_url']+'/'+phase+'/job%05d.run.json'%shard)
    if not path.exists():return None
    data=json.loads(path.read_text())
    key='pilot_card_sha256' if phase=='pilot' else 'card_sha256'
    job=dict(campaign=manifest['tag'],card_id=config['id'],phase=phase,shard=shard,
             archive_sha256=manifest['archive_sha256'],card_sha256=config[key],
             inputs=manifest['samples'][config['sample']]['shards'][shard])
    identity=hashlib.sha256(json.dumps(job,sort_keys=True).encode()).hexdigest()
    if data.get('status')!='PASS' or data.get('job_sha256')!=identity:
        raise ValueError('Receipt does not validate this frozen job: '+str(path))
    if not data.get('validation') or not data.get('artifacts'):raise ValueError('Empty validation receipt')
    checksum=sha256(path)
    cache=root/'validation'/'receipts'/('%s_%s_%05d.json'%(config['id'],phase,shard))
    cached=json.loads(cache.read_text()) if cache.exists() else {}
    # Recheck immutable sizes/mtime every invocation; hash all bytes on first admission.
    stats={}
    artifact_hashes=set()
    for item in data['artifacts']:
        p=local(item['url']);stat=p.stat();stats[item['url']]=[stat.st_size,stat.st_mtime_ns]
        if stat.st_size!=item['size']:raise ValueError('Published artifact size mismatch')
        if cached.get('receipt_sha256')!=checksum or cached.get('artifact_stats',{}).get(item['url'])!=stats[item['url']]:
            if sha256(p)!=item['sha256']:raise ValueError('Published artifact hash mismatch: '+str(p))
        artifact_hashes.add(item['sha256'])
    if phase=='pilot' and config['family']!='Q0':
        by_raw={}
        for projection in data.get('projections',[]):
            if projection.get('status')!='METADATA_VALIDATED':raise ValueError('Projection not validated')
            if projection.get('input_sha256') not in artifact_hashes or projection.get('output_sha256') not in artifact_hashes:
                raise ValueError('Projection is not tied to published raw/output bytes')
            if projection.get('library_sha256')!=manifest['build']['projector_sha256']:
                raise ValueError('Projection library differs from frozen build')
            by_raw.setdefault(projection['input_sha256'],set()).add(projection['projected_power'])
        if len(by_raw)!=len(data['validation']) or any(powers!={1,2} for powers in by_raw.values()):
            raise ValueError('Pilot lacks both verified powers for every raw product')
    cache.parent.mkdir(parents=True,exist_ok=True)
    cache.write_text(json.dumps(dict(status='OUTPUT_VALIDATED',receipt_sha256=checksum,artifact_stats=stats,job_sha256=identity),indent=2)+'\n')
    return data


def v6_scheduler(command, constraint):
    result=subprocess.run([command,'-constraint',constraint,'-json'],capture_output=True,text=True,check=True,timeout=120)
    return json.loads(result.stdout.strip() or '[]')


def v6_main(args, root, manifest):
    import fcntl
    for c in manifest['configurations']:
        if sha256(root/c['pilot_card'])!=c['pilot_card_sha256']:raise ValueError('Pilot card changed: '+c['id'])
    constraint='EECRun3Campaign == "%s"'%manifest['archive_sha256'][:16]
    configurations=[c for c in manifest['configurations'] if c['submit_enabled']]
    priority={family:i for i,family in enumerate(('Q0','G0','U0','P0','B1','V0','V1','F0','V2','F1'))}
    configurations.sort(key=lambda c:(priority.get(c['family'],99),c['id']))
    if args.families:
        requested=set(args.families.split(','))
        unknown=requested-{c['family'] for c in manifest['configurations']}
        if unknown:raise ValueError('Unknown families: '+str(unknown))
        configurations=[c for c in configurations if c['family'] in requested]
    if getattr(args,'configs',None):
        requested=set(args.configs.split(','))
        unknown=requested-{c['id'] for c in configurations}
        if unknown:raise ValueError('Unknown or unselected configurations: '+str(unknown))
        configurations=[c for c in configurations if c['id'] in requested]
    disabled=set(manifest.get('superseded_families',[]))
    configurations=[c for c in configurations if c['family'] not in disabled]
    if args.command=='plan':
        print(json.dumps(dict(archive_sha256=manifest['archive_sha256'],production_root=manifest['production_root'],output_root=manifest['output_root'],max_active_jobs=manifest['max_active_jobs'],pilot_events_per_file=1000,production_events_per_file=0,configurations=[{k:c[k] for k in ('id','family','sample','job_count','memory_mb','disk_mb','producer','status')} for c in configurations]),indent=2));return
    if args.command=='validate' or args.dry_run:
        for config in configurations:
            for phase in ('pilot','production'):
                description=root/config['sample']/config['id']/(phase+'.sub')
                with tempfile.TemporaryDirectory(prefix='eec-v6-dryrun-') as tmp:
                    ad=Path(tmp)/'job.ads'
                    result=subprocess.run(['condor_submit','-dry-run',str(ad),'-append','shard = 0','-append','attempt = dryrun',str(description)],cwd=root,capture_output=True,text=True)
                    if result.returncode:raise RuntimeError(result.stdout+result.stderr)
                    text=ad.read_text()
                    if len(re.findall(r'^ProcId\s*=\s*0\s*$',text,re.M))!=1 or re.search(r'^ProcId\s*=\s*[1-9]',text,re.M):
                        raise ValueError('Submit description does not create exactly one process')
                    if config['id']+':'+phase+':0' not in text:raise ValueError('Wrong logical identity in dry-run')
        report=dict(status='PREFLIGHT_PASS',configurations=len(configurations),phases=['pilot','production'],submitted=False,archive_sha256=manifest['archive_sha256'])
        (root/'validation').mkdir(exist_ok=True)
        (root/'validation/submission_validation.json').write_text(json.dumps(report,indent=2)+'\n')
        print(json.dumps(report,indent=2));return
    statepath=root/'v6_submissions.json'
    with (root/'.v6_controller.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        state=json.loads(statepath.read_text()) if statepath.exists() else dict(archive_sha256=manifest['archive_sha256'],jobs={})
        if state['archive_sha256']!=manifest['archive_sha256']:raise ValueError('Controller state has another archive')
        queue=v6_scheduler('condor_q',constraint)
        active={ad.get('EECV6LogicalJob'):ad for ad in queue}
        available=max(0,manifest['max_active_jobs']-len(queue))
        if getattr(args,'max_submit',None) is not None:
            if args.max_submit<1:raise ValueError('--max-submit must be positive')
            available=min(available,args.max_submit)
        def save():
            temp=statepath.with_suffix('.json.tmp')
            with temp.open('w') as stream:
                json.dump(state,stream,indent=2);stream.write('\n');stream.flush();os.fsync(stream.fileno())
            temp.replace(statepath)
        summary=dict(active=len(queue),max_active_jobs=manifest['max_active_jobs'],submitted_now=[],jobs={},blocked_cards=[dict(id=c['id'],reason=c['status']) for c in manifest['configurations'] if not c['submit_enabled']])
        if args.command not in ('status','submit-ready','submit','pilot-submit','production-submit','resubmit-failed'):
            raise ValueError('Use validate, status, or submit-ready for v6')
        validation=root/'validation/submission_validation.json'
        if args.command!='status':
            if not validation.exists() or json.loads(validation.read_text()).get('archive_sha256')!=manifest['archive_sha256']:
                raise ValueError('Run campaign.sh validate before submission')
        # Admit every pilot before filling remaining capacity with full production.
        for phase in ('pilot','production'):
            if args.command=='pilot-submit' and phase!='pilot':continue
            if args.command=='production-submit' and phase!='production':continue
            for config in configurations:
                if args.pilot_only and phase=='production':continue
                pilot=None
                if phase=='production':
                    reason=manifest.get('production_blocks',{}).get(config['id'])
                    if reason:
                        summary['jobs'][config['id']+':production']=dict(status='BLOCKED_INPUT',reason=reason);continue
                    pilot=v6_receipt(root,manifest,config,'pilot',0)
                    if not pilot:
                        summary['jobs'][config['id']+':production']='BLOCKED_PILOT';continue
                for shard in range(1 if phase=='pilot' else config['job_count']):
                    logical='%s:%s:%d'%(config['id'],phase,shard)
                    prior=state['jobs'].get(logical)
                    if logical in active:
                        ad=active[logical]
                        summary['jobs'][logical]=dict(status='ACTIVE',cluster=ad['ClusterId'],proc=ad['ProcId'],job_status=ad['JobStatus'],hold_reason=ad.get('HoldReason'))
                        continue
                    if prior:
                        receipt=v6_receipt(root,manifest,config,phase,shard)
                        if receipt:summary['jobs'][logical]='OUTPUT_VALIDATED';continue
                        history_command=['condor_history']
                        if 'cluster' in prior:history_command.append(str(prior['cluster'])+'.'+str(prior.get('proc',0)))
                        else:history_command+=['-constraint',constraint+' && EECRun3Attempt == "'+prior['attempt']+'"']
                        history_command+=['-json','-match','1']
                        result=subprocess.run(history_command,capture_output=True,text=True,check=True,timeout=60)
                        ads=json.loads(result.stdout.strip() or '[]')
                        failed=bool(ads) and all(a.get('JobStatus')==3 or (a.get('JobStatus')==4 and (a.get('ExitBySignal') or (isinstance(a.get('ExitCode'),int) and a['ExitCode']!=0))) for a in ads)
                        summary['jobs'][logical]=dict(status='FAILED' if failed else 'UNRESOLVED',history=[{k:a.get(k) for k in ('ClusterId','ProcId','JobStatus','ExitCode','ExitBySignal','HoldReason')} for a in ads])
                        if args.command!='resubmit-failed' or not failed:continue
                    elif args.command=='resubmit-failed':continue
                    if args.command=='status' or available<=0:
                        summary['jobs'][logical]='READY';continue
                    # Check for a pre-existing successful receipt before creating new intent.
                    if v6_receipt(root,manifest,config,phase,shard):summary['jobs'][logical]='OUTPUT_VALIDATED';continue
                    attempt=uuid.uuid4().hex
                    record=dict(status='INTENT',attempt=attempt,phase=phase,shard=shard,card_id=config['id'],utc=dt.datetime.now(dt.timezone.utc).isoformat())
                    if prior:record['previous_attempts']=prior.get('previous_attempts',[])+[{k:v for k,v in prior.items() if k!='previous_attempts'}]
                    state['jobs'][logical]=record;save()
                    description=root/config['sample']/config['id']/(phase+'.sub')
                    command=['condor_submit','-terse','-append','shard = '+str(shard),'-append','attempt = '+attempt,'-append','+EECRun3Attempt = "'+attempt+'"',str(description)]
                    try:
                        result=subprocess.run(command,cwd=root,capture_output=True,text=True,timeout=120)
                        record.update(command=command,returncode=result.returncode,stdout=result.stdout,stderr=result.stderr);save()
                        if result.returncode:raise RuntimeError(result.stderr)
                        cluster,count=parse_submission(result.stdout)
                        if count!=1:raise ValueError('Expected precisely one worker process')
                        record.update(status='SUBMITTED',cluster=cluster,proc=0);save()
                        available-=1;summary['submitted_now'].append(dict(logical=logical,cluster=cluster,proc=0));summary['jobs'][logical]='SUBMITTED'
                        print('%s: submitted %d.0'%(logical,cluster),flush=True)
                    except BaseException as error:
                        record.update(status='UNRESOLVED',error=repr(error));save();raise
        (root/'status_latest.json').write_text(json.dumps(summary,indent=2)+'\n')
        from collections import Counter
        counts=Counter(value if isinstance(value,str) else value['status'] for value in summary['jobs'].values())
        print(json.dumps(dict(active=len(queue),submitted_now=summary['submitted_now'],counts=counts,blocked_cards=len(summary['blocked_cards']),details=str(root/'status_latest.json')),indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('validate', 'plan', 'pilot-submit', 'production-submit', 'resubmit-failed', 'submit', 'submit-ready', 'status'))
    parser.add_argument('--dry-run', action='store_true')
    parser.add_argument('--families', help='Optional comma-separated v6 families')
    parser.add_argument('--configs', help='Optional comma-separated v6 configuration IDs')
    parser.add_argument('--max-submit', type=int, help='Bound new submissions in this invocation; campaign limit still applies')
    parser.add_argument('--pilot-only', action='store_true',
                        help='Submit only initial shards; do not later submit an overlapping full campaign')
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    manifest = verify(root)
    if manifest.get('profile')=='preapproval-v6':return v6_main(args,root,manifest)
    token = manifest['archive_sha256'][:16]
    constraint = 'EECRun3Campaign == "%s"' % token
    if args.command == 'status':
        subprocess.run(['condor_q', '-constraint', constraint, '-af',
                        'ClusterId', 'ProcId', 'EECRun3Card', 'JobStatus', 'HoldReason'], check=True)
        return
    if args.command == 'validate' or args.dry_run:
        validation = root / 'validation'
        validation.mkdir(exist_ok=True)
        for c in manifest['configurations']:
            folder = root / c['sample'] / c['id']
            for mode in ('jobs', 'pilot', 'remaining'):
                with tempfile.NamedTemporaryFile(prefix='eec-condor-dryrun-', suffix='.ads', delete=False) as temp:
                    target = Path(temp.name)
                result = subprocess.run(['condor_submit', '-dry-run', str(target),
                                         str(folder / (mode + '.sub'))],
                                        cwd=root, capture_output=True, text=True)
                target.unlink(missing_ok=True)
                if result.returncode:
                    raise RuntimeError(result.stdout + result.stderr)
        expected_dag = ''.join('JOB J_{id} {sample}/{id}/jobs.sub\n'.format(**c)
                               for c in manifest['configurations'])
        if (root / 'campaign.dag').read_text() != expected_dag:
            raise ValueError('Optional DAG must contain all independent queues')
        report = {'status': 'PASS', 'submitted': False,
                  'configurations': len(manifest['configurations']),
                  'jobs': sum(c['job_count'] for c in manifest['configurations']),
                  'archive_sha256': manifest['archive_sha256'],
                  'checked_utc': dt.datetime.now(dt.timezone.utc).isoformat()}
        (validation / 'submission_validation.json').write_text(json.dumps(report, indent=2) + '\n')
        print(json.dumps(report, indent=2))
        return
    existing = subprocess.run(['condor_q', '-constraint', constraint, '-json'],
                              capture_output=True, text=True, check=True)
    if json.loads(existing.stdout.strip() or '[]'):
        raise ValueError('Jobs for this frozen campaign already exist')
    receipt = root / 'submission.json'
    record = {'status': 'SUBMISSION_STARTED', 'mode': 'independent_clusters',
              'pilot_only': args.pilot_only, 'archive_sha256': manifest['archive_sha256'],
              'output_root': manifest['output_root'], 'attempt_id': uuid.uuid4().hex,
              'started_utc': dt.datetime.now(dt.timezone.utc).isoformat(),
              'expected_jobs': sum(1 if args.pilot_only else c['job_count']
                                   for c in manifest['configurations']),
              'clusters': []}
    # Exclusive creation is both a lock and a permanent duplicate-submission guard.
    # An interrupted submission must be reconciled in queue AND history first.
    with receipt.open('x') as f:
        json.dump(record, f, indent=2)
        f.flush()
        os.fsync(f.fileno())
    def save():
        temporary = receipt.with_suffix('.json.tmp')
        with temporary.open('w') as f:
            json.dump(record, f, indent=2)
            f.write('\n')
            f.flush()
            os.fsync(f.fileno())
        temporary.replace(receipt)
    for config in manifest['configurations']:
        count = 1 if args.pilot_only else config['job_count']
        description = root / config['sample'] / config['id'] / (
            'pilot.sub' if args.pilot_only else 'jobs.sub')
        attempt = {'card': config['id'], 'sample': config['sample'],
                   'expected_jobs': count, 'status': 'SUBMISSION_STARTED'}
        record['clusters'].append(attempt)
        save()
        try:
            result = subprocess.run(
                ['condor_submit', '-terse', '-append',
                 '+EECRun3Attempt = "' + record['attempt_id'] + '"', str(description)],
                cwd=root, capture_output=True, text=True)
            attempt.update(returncode=result.returncode, stdout=result.stdout,
                           stderr=result.stderr)
            save()
            if result.returncode:
                raise RuntimeError('condor_submit returned nonzero')
            cluster, jobs = parse_submission(result.stdout)
            if jobs != count:
                raise ValueError('Scheduler process count differs from planned count')
            attempt.update(status='SUBMITTED', cluster_id=cluster, submitted_jobs=jobs)
            save()
            print('%s: cluster %s, %s jobs' % (config['id'], cluster, jobs), flush=True)
        except BaseException as error:
            attempt['status'] = 'UNCERTAIN_RECONCILE_QUEUE_AND_HISTORY'
            attempt['error'] = repr(error)
            record['status'] = 'PARTIAL_OR_UNCERTAIN_REVIEW'
            save()
            raise
    record.update(status='SUBMITTED',
                  submitted_jobs=sum(c['submitted_jobs'] for c in record['clusters']),
                  completed_utc=dt.datetime.now(dt.timezone.utc).isoformat())
    save()
    print('Submitted %s independent jobs in %s clusters.' % (
        record['submitted_jobs'], len(record['clusters'])), flush=True)


if __name__ == '__main__':
    main()
