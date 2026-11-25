#!/usr/bin/env python3
"""Prepare a drain-gated recovery DAG, retaining frozen physics and valid shards."""
import argparse
import datetime as dt
import fcntl
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time
import uuid

from manageRun3MC import verify, v6_receipt
from mergeRun3MC import digest, require, write_json

REPO = Path(__file__).resolve().parents[1]


def parse_graph(target):
    with tempfile.TemporaryDirectory(prefix='eec-recovery-parse-') as temporary:
        scratch = Path(temporary)
        graph = (target/'full_closure.dag').read_text().replace(str(target/'node_status.txt'), str(scratch/'node_status.txt'))
        (scratch/'full_closure.dag').write_text(graph)
        env = dict(os.environ, _CONDOR_DAGMAN_LOG=str(scratch/'parser.log'), _CONDOR_DAGMAN_USE_STRICT='0')
        result = subprocess.run(['condor_dagman', '-p', '0', '-f', '-l', str(scratch), '-Dag',
            str(scratch/'full_closure.dag'), '-DumpRescue', '-Lockfile', str(scratch/'parse.lock')],
            cwd=scratch, env=env, capture_output=True, text=True, timeout=60)
        if (scratch/'parser.log').exists():
            shutil.copy2(scratch/'parser.log', target/'parser_validation.log')
        require(result.returncode == 0, 'Recovery graph rejected: '+result.stdout+result.stderr)


def prepare(root, previous, name, audit_path):
    manifest = verify(root)
    old = json.loads((previous/'dag_index.json').read_text())
    audit = json.loads(audit_path.read_text())
    require(re.fullmatch('[A-Za-z0-9_]+', name), 'Unsafe recovery directory')
    require(old['status'] == 'SUBMITTED' and old['production_root'] == str(root), 'Wrong previous DAG')
    require((previous/'full_closure.dag.halt').exists(), 'Previous DAG must first be draining')
    require(old['manifest_sha256'] == digest(root/'manifest.json') == audit['manifest_sha256'], 'Manifest differs')
    require(audit['dag_cluster'] == old['dag_cluster'] and audit['status'] == 'ALL_PUBLISHED_RECEIPTS_AUDITED',
            'Unbound receipt audit')
    require(old['archive_sha256'] == manifest['archive_sha256'] == audit['archive_sha256'], 'Payload differs')
    require(digest(previous/'workflow.tar.gz') == old['workflow_sha256'], 'Downstream workflow changed')
    for name_, expected in old['file_sha256'].items():
        require(digest(previous/name_) == expected, 'Previous control changed: '+name_)
    configs = {c['id']: c for c in manifest['configurations']}
    jobs = {row['node']: dict(row) for row in old['jobs']}
    reused = set()
    # Recheck each receipt and its remote bytes locally before writing DONE.
    # Later successful drain outputs are reused by the frozen native worker's
    # ALREADY_COMPLETE path, which verifies their hashes without a forest loop.
    for row in audit['jobs']:
        job = jobs[row['node']]
        require(row['status'] == 'OUTPUT_VALIDATED' and job['card_id'] == row['card_id'] and
                job['shard'] == row['shard'] and job['attempt'] == row['attempt'], 'Audit node differs')
        c = configs[job['card_id']]
        data = v6_receipt(root, manifest, c, 'production', job['shard'])
        receipt = Path(manifest['output_root'])/c['sample']/c['id']/'production'/('job%05d.run.json'%job['shard'])
        require(data is not None and digest(receipt) == row['receipt_sha256'] and
                data['job_sha256'] == row['job_sha256'], 'Audited receipt changed')
        prefix = c['output_url']+'/production/job%05d/attempt_'%job['shard']+job['attempt']+'/'
        require(all(a['url'].startswith(prefix) for a in data['artifacts']), 'Audited attempt differs')
        require(job['node'] not in reused, 'Duplicate audited node')
        reused.add(job['node'])
    target = root/name
    target.mkdir(exist_ok=False)
    (target/'logs').mkdir()
    token = uuid.uuid4().hex
    for job in jobs.values():
        job['previous_attempt'] = job['attempt']
        job['reuse_verified'] = job['node'] in reused
        if not job['reuse_verified']:
            job['attempt'] = uuid.uuid4().hex
    for filename in ('workflow.tar.gz', 'run_downstream.sh'):
        shutil.copy2(previous/filename, target/filename)
    for filename in ('fullClosureRecoveryGate.py', 'recoverFullClosureDAG.py'):
        shutil.copy2(REPO/'condor'/filename, target/filename)
    shutil.copy2(previous/'dag_index.json', target/'previous_dag_index.json')
    shutil.copy2(audit_path, target/'receipt_audit.json')
    for config in configs:
        for suffix in ('.sub', '_closure.sub'):
            text = (previous/(config+suffix)).read_text().replace(str(previous), str(target)).replace(old['dag_id'], token)
            (target/(config+suffix)).write_text(text)
    lines = []
    for line in (previous/'full_closure.dag').read_text().splitlines():
        if line.startswith('SCRIPT POST '):
            continue
        line = line.replace(str(previous), str(target))
        parts = line.split()
        if parts and parts[0] == 'VARS' and parts[1] in jobs:
            line = re.sub(r'attempt="[a-f0-9]{32}"', 'attempt="'+jobs[parts[1]]['attempt']+'"', line)
        if parts and parts[0] == 'JOB' and parts[1] in reused:
            line += ' DONE'
        lines.append(line)
    (target/'gate.sub').write_text('universe = vanilla\nexecutable = /usr/bin/true\nqueue 1\n')
    lines += ['JOB RECOVERY_DRAIN '+str(target/'gate.sub')+' NOOP',
        'SCRIPT DEFER 75 60 DEBUG '+str(target/'gate.log')+' ALL PRE RECOVERY_DRAIN /usr/bin/python3 '+
        str(target/'fullClosureRecoveryGate.py')+' '+str(target)]
    # Include closure nodes explicitly: a configuration whose leaves are all
    # DONE must still wait for the ownership gate before it can merge.
    productive = [row['node'] for row in jobs.values() if not row['reuse_verified']]
    productive += ['C%d_CLOSURE'%i for i in range(len(configs))]
    lines.append('PARENT RECOVERY_DRAIN CHILD '+' '.join(productive))
    (target/'full_closure.dag').write_text('\n'.join(lines)+'\n')
    plan = dict(production_root=str(root), previous_path=str(previous), previous_dag_id=old['dag_id'],
        previous_cluster=old['dag_cluster'], previous_total_nodes=old['production_nodes']+old['closure_nodes'],
        archive_sha256=old['archive_sha256'], max_jobs=old['max_jobs'], reused_nodes=len(reused),
        deadline_epoch=time.time()+24*3600, state_snapshot=str(target/'controller_state_at_handoff.json'),
        reason='Schedd has no /eos/cms mount; remove lxplus filesystem POST, retain worker and complete-only downstream audits')
    write_json(target/'recovery.json', plan)
    parse_graph(target)
    index = dict(status='PREPARED_NOT_SUBMITTED', path=str(target), dag_id=token, production_root=str(root),
        manifest_sha256=old['manifest_sha256'], archive_sha256=old['archive_sha256'], workflow_sha256=old['workflow_sha256'],
        production_nodes=len(jobs), closure_nodes=old['closure_nodes'], gate_nodes=1,
        max_jobs=old['max_jobs'], reserved_external_workers=12-old['max_jobs'], reused_nodes=len(reused),
        jobs=list(jobs.values()), file_sha256={str(p.relative_to(target)):digest(p) for p in target.iterdir() if p.is_file()})
    write_json(target/'dag_index.json', index)
    print(json.dumps({k:index[k] for k in ('status','path','dag_id','reused_nodes','max_jobs')}), flush=True)
    return target


def submit(target):
    indexpath = target/'dag_index.json'
    index = json.loads(indexpath.read_text())
    plan = json.loads((target/'recovery.json').read_text())
    root = Path(index['production_root'])
    with (root/'.v6_controller.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        verify(root)
        require(index['status'] == 'PREPARED_NOT_SUBMITTED', 'Already submitted/unresolved recovery')
        for name, expected in index['file_sha256'].items():
            require(digest(target/name) == expected, 'Recovery control changed: '+name)
        statepath = root/'v6_submissions.json'
        state = json.loads(statepath.read_text())
        require(state['full_closure_dag']['dag_id'] == plan['previous_dag_id'], 'Old ownership changed')
        require('pending_full_closure_recovery' not in state, 'Another recovery already pending')
        state['pending_full_closure_recovery'] = dict(dag_id=index['dag_id'], path=str(target), status='INTENT')
        write_json(statepath, state)
        index['status'] = 'SUBMISSION_INTENT'
        write_json(indexpath, index)
        cmd = ['condor_submit_dag', '-AutoRescue', '0', '-MaxJobs', str(index['max_jobs']), '-MaxIdle', str(index['max_jobs']),
            '-MaxPre', '1', '-MaxPost', '1', '-Batch-Name', 'FullClosure_recovery', '-Append',
            '+EECFullClosureDAG = "'+index['dag_id']+'"', str(target/'full_closure.dag')]
        # The PRE gate cannot hand off ownership until this lock is released.
        result = subprocess.run(cmd, cwd=target, capture_output=True, text=True, timeout=90)
        index.update(submit_command=cmd, submit_returncode=result.returncode, submit_stdout=result.stdout,
            submit_stderr=result.stderr, status='WAITING_FOR_DRAIN' if result.returncode == 0 else 'SUBMISSION_UNRESOLVED')
        match = re.search(r'submitted to cluster (\d+)', result.stdout)
        if match:
            index['dag_cluster'] = int(match.group(1))
        write_json(indexpath, index)
        state['pending_full_closure_recovery'].update(status=index['status'], dag_cluster=index.get('dag_cluster'))
        write_json(statepath, state)
        print(result.stdout+result.stderr, flush=True)
        require(result.returncode == 0 and match, 'Recovery submission unresolved; inspect existing intent before retry')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--production-root', type=Path, required=True)
    p.add_argument('--previous', default='full_dag_v4')
    p.add_argument('--name', default='full_dag_v5')
    p.add_argument('--audit', type=Path)
    p.add_argument('--submit-prepared', action='store_true')
    args = p.parse_args()
    if args.submit_prepared:
        submit(args.production_root/args.name)
    else:
        require(args.audit is not None, 'Receipt audit is required')
        prepare(args.production_root, args.production_root/args.previous, args.name, args.audit)


if __name__ == '__main__':
    main()
