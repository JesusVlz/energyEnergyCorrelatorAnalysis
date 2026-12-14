#!/usr/bin/env python3
"""Replace the low-pT DAG by the unchanged pair stages; defer all corrected MC."""
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import subprocess
import time

BASE = Path('/afs/cern.ch/user/j/jvelazqu/condor/production/OOMC/OO_LowPt05_99M_20261130_v2')
OLD_DAG = 9828481
REPORT = Path(__file__).resolve().parents[1] / 'output/OO_LowPt05_99M_20261130_v2'


def save(path, value):
    path.write_text(json.dumps(value, indent=2) + '\n')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(command):
    return subprocess.run(command, cwd=BASE, capture_output=True, text=True, timeout=25)


def old_jobs():
    result = run(['condor_q', '-constraint', f'ClusterId == {OLD_DAG} || DAGManJobId == {OLD_DAG}',
                  '-json', '-attributes', 'ClusterId,ProcId,JobStatus,DAGManJobId,EECLowPtOOMCStage,EECLowPtOOMCIndex'])
    result.check_returncode()
    return json.loads(result.stdout) if result.stdout.strip() else []


def main():
    intent_path = BASE / 'pair_only.submission_intent.json'
    if intent_path.exists():
        raise RuntimeError('Pair-only submission already attempted; reconcile receipt before retry')
    source = BASE / 'campaign.dag'
    lines = []
    for line in source.read_text().splitlines():
        if re.match(r'^(JOB|VARS|RETRY) M[0-9]{4}\b', line):
            continue
        if line.startswith('PARENT QUALIFY CHILD '):
            continue
        if line.startswith('NODE_STATUS_FILE '):
            line = 'NODE_STATUS_FILE pair_only.nodes.status 30 ALWAYS-UPDATE'
        lines.append(line)
    jobs = [line.split()[1] for line in lines if line.startswith('JOB ')]
    if (len(jobs) != 1637 or any(name.startswith('M') for name in jobs)
            or set(jobs) != ({f'C{i:04d}' for i in range(817)} | {f'V{i:04d}' for i in range(817)}
                             | {'TRAIN','FINAL','QUALIFY'})):
        raise ValueError('Unexpected pair-only DAG stages')
    target = BASE / 'pair_only.dag'
    if target.exists():
        raise RuntimeError('Pair-only DAG already exists; reconcile before retry')
    target.write_text('\n'.join(lines) + '\n')
    archive_record = json.loads((BASE / 'archive.sha256.json').read_text())
    if sha(BASE / 'analysis_payload.tar.gz') != archive_record['sha256']:
        raise ValueError('Original frozen runtime checksum changed')
    command = ['condor_submit_dag','-maxjobs','200','-maxidle','200',
               '-batch-name','OO_LowPt05_99M_20261130_v2_PairOnly','pair_only.dag']
    intent = {'created_utc': datetime.now(timezone.utc).isoformat(),
              'reason':'User requested finishing the pair table first; corrected MC omitted from active DAG.',
              'old_dag':OLD_DAG,'old_jobs':old_jobs(),'original_dag_sha256':sha(source),
              'pair_only_dag_sha256':sha(target),'unchanged_archive_sha256':archive_record['sha256'],
              'worker_nodes':1637,'count_nodes':817,'train_nodes':1,'holdout_nodes':817,
              'finalize_nodes':1,'qualify_nodes':1,'mc_nodes':0,
              'preservation':'Reuse immutable v2 runtime/campaign and published completions via checkpoint; preserve all outputs.',
              'command':command}
    save(intent_path, intent)
    removal = run(['condor_rm','-reason','Finish and qualify low-pT pair table before corrected MC',
                   '-constraint',f'ClusterId == {OLD_DAG} || DAGManJobId == {OLD_DAG}'])
    save(BASE / 'pair_only.old_dag_removal.json', {'returncode':removal.returncode,
         'stdout':removal.stdout,'stderr':removal.stderr})
    removal.check_returncode()
    deadline = time.monotonic() + 120
    while old_jobs():
        if time.monotonic() > deadline:
            raise RuntimeError('Old DAG/workers still present; no replacement submitted')
        time.sleep(2)
    print('OLD_DAG_AND_WORKERS_REMOVED; SUBMITTING_PAIR_ONLY', flush=True)
    result = run(command)
    match = re.search(r'submitted to cluster (\d+)', result.stdout)
    receipt = {**intent,'submitted_utc':datetime.now(timezone.utc).isoformat(),
               'returncode':result.returncode,'stdout':result.stdout,'stderr':result.stderr,
               'pair_only_dag_cluster':int(match.group(1)) if match else None}
    save(BASE / 'pair_only.submission_receipt.json', receipt)
    save(REPORT / 'pair_only.submission_receipt.json', receipt)
    print(json.dumps(receipt,indent=2), flush=True)
    result.check_returncode()
    if not match:
        raise RuntimeError('Uncertain submission acknowledgement; do not resubmit blindly')


if __name__ == '__main__':
    main()
