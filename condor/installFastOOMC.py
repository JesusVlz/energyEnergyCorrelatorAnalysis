#!/usr/bin/env python3
"""Install frozen OO continuation controls and validate Condor expansion before submission."""
import argparse
import collections
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def install(stage, resume=False):
    repo = Path(__file__).resolve().parents[1]
    plan = json.loads((stage / 'continuation.json').read_text())
    manifest = json.loads((stage / 'manifest.json').read_text())
    assert plan['old_workers_quiesced'] and plan['reused_tasks'] + len(plan['tasks']) == plan['expected_analysis_tasks']
    types = {c['id']: c['producer'] for c in manifest['configurations']}
    tasks = {t['task_id']: t for t in plan['tasks']}
    assigned = []
    for job in plan['jobs']:
        assert 1 <= len(job['task_ids']) <= 4
        assert len({tasks[t]['input_index'] for t in job['task_ids']}) == 1
        if any(types[tasks[t]['card_id']] == 'pairs' for t in job['task_ids']):
            assert len(job['task_ids']) == 1
        assigned.extend(job['task_ids'])
    assert len(assigned) == len(set(assigned)) == len(tasks)
    target, output = Path(plan['production_root']), Path(plan['output_root'])
    assert not output.exists(), 'Output destination already exists; inspect before retry'
    if resume:
        assert target.is_dir() and not any((target / n).exists() for n in ('submission_intent.json', 'submission_receipt.json', 'control_sha256.json'))
        assert sha(target / 'manifest.json') == sha(stage / 'manifest.json'), 'Cannot resume another campaign'
    else:
        assert not target.exists(), 'Control destination already exists; inspect before retry'
    target.mkdir(parents=True, exist_ok=resume)
    (target / 'logs').mkdir(exist_ok=resume)
    names = ['manifest.json', 'continuation.json', 'original_manifest.json', 'original_grouping.json',
             'reuse_audit.json', 'completion_plan.json', 'analysis_payload.tar.gz', 'controls.tar.gz',
             'archive.sha256', 'fast_oomc_worker.py', 'grouped_oomc_worker.py', 'jobs.tsv', 'jobs.sub',
             'run_job.sh', 'README.txt']
    for name in names:
        shutil.copy2(stage / name, target / name)
    for name in ['statusFastOOMC.py', 'submitFastOOMC.py', 'prepareFastOOMC.py', 'installFastOOMC.py']:
        shutil.copy2(repo / 'condor' / name, target / name)
        names.append(name)
    if (repo / 'condor/auditOOMCReuse.py').is_file():
        shutil.copy2(repo / 'condor/auditOOMCReuse.py', target / 'auditOOMCReuse.py')
        names.append('auditOOMCReuse.py')
    shutil.copytree(stage / 'validation', target / 'validation', dirs_exist_ok=resume)
    for name, driver in [('status.sh', 'statusFastOOMC.py'), ('submit.sh', 'submitFastOOMC.py')]:
        path = target / name
        path.write_text('#!/bin/bash\nset -euo pipefail\nexec python3 ' + str(target / driver) + ' ' + str(target) + ' "$@"\n')
        path.chmod(0o755)
        names.append(name)
    result = subprocess.run(['condor_submit', '-dry-run', str(target / 'validation/condor_dryrun.ads'), 'jobs.sub'],
                            cwd=target, capture_output=True, text=True)
    (target / 'validation/condor_dryrun.log').write_text(result.stdout + result.stderr)
    result.check_returncode()
    ads = (target / 'validation/condor_dryrun.ads').read_text()
    values = lambda key: [int(x) for x in re.findall(r'^' + key + r'\s*=\s*(\d+)\s*$', ads, re.M)]
    procs = values('ProcId')
    assert procs == list(range(len(plan['jobs']))), (len(procs), len(plan['jobs']))
    assert set(values('RequestCpus')) == {1}
    # Uniform attributes occur once in the cluster ad and are inherited by every proc.
    def expanded(key):
        rows = values(key)
        return rows * len(plan['jobs']) if len(rows) == 1 else rows
    assert expanded('RequestMemory') == [j['memory_mb'] for j in plan['jobs']]
    assert expanded('RequestDisk') == [j['disk_mb'] * 1024 for j in plan['jobs']]
    assert re.search(r'^OnExitRemove\s*=.*NumJobCompletions', ads, re.M)
    check = dict(status='PASS', jobs=len(procs), remaining_executions=len(plan['tasks']),
                 reused_executions=plan['reused_tasks'], request_cpus=1,
                 memory_mb_counts=dict(collections.Counter(j['memory_mb'] for j in plan['jobs'])),
                 disk_mb_counts=dict(collections.Counter(j['disk_mb'] for j in plan['jobs'])),
                 flavour='tomorrow', max_retries=2, application_concurrency_limit=None)
    (target / 'validation/submission_validation.json').write_text(json.dumps(check, indent=2) + '\n')
    names.append('validation/submission_validation.json')
    (target / 'control_sha256.json').write_text(json.dumps({name: sha(target / name) for name in names}, indent=2) + '\n')
    output.mkdir(parents=True)
    for name in ['manifest.json', 'continuation.json', 'completion_plan.json', 'reuse_audit.json', 'README.txt']:
        shutil.copy2(target / name, output / name)
    print(json.dumps(dict(status='INSTALLED_AND_VALIDATED', production=str(target), outputs=str(output),
                         **{k: v for k, v in check.items() if k != 'status'}), indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', type=Path)
    parser.add_argument('--resume-install', action='store_true', help='Resume an inspected partial install before controls were frozen or submitted')
    args = parser.parse_args()
    install(args.stage.resolve(), args.resume_install)
