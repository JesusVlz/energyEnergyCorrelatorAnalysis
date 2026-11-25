#!/usr/bin/env python3
"""AFS-only, bounded ownership handoff after a prior DAG has fully drained."""
import datetime as dt
import fcntl
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

DEFER = 75


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, data):
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(data, indent=2) + '\n')
    temporary.replace(path)


def queue_snapshot():
    # condor_q defaults to this user's jobs. Scheduler failures are never empty.
    result = subprocess.run(['condor_q', '-json', '-attributes',
        'ClusterId,ProcId,JobUniverse,JobStatus,DAGManJobId,EECFullClosureDAG,EECRun3Campaign'],
        capture_output=True, text=True, timeout=30, check=True)
    rows = json.loads(result.stdout)
    require(isinstance(rows, list) and all(isinstance(row, dict) and 'ClusterId' in row for row in rows),
            'Malformed queue response')
    return rows


def admission(plan, metrics, rows, recovery):
    """Pure admission decision; only exact terminal evidence admits a handoff."""
    require(str(metrics.get('dagman_id')) == str(plan['previous_cluster']), 'Wrong terminal DAG identity')
    require(metrics.get('end_time', 0) > 0 and metrics.get('exitcode') in (0, 1, 2), 'DAG is not terminal')
    require(metrics.get('total_nodes') == plan['previous_total_nodes'], 'Terminal graph differs')
    require(any(row['ClusterId'] == recovery['dag_cluster'] and row.get('JobUniverse') == 7 and
                row.get('EECFullClosureDAG') == recovery['dag_id'] for row in rows),
            'Queue does not identify this recovery controller; wrong or incomplete schedd response')
    if any(row['ClusterId'] == plan['previous_cluster'] or
           row.get('DAGManJobId') == plan['previous_cluster'] or
           row.get('EECFullClosureDAG') == plan['previous_dag_id'] for row in rows):
        return 'Previous DAG or its workers still queued'
    workers = [row for row in rows if row.get('JobUniverse') == 5]
    if any(row.get('EECRun3Campaign') == plan['archive_sha256'][:16] for row in workers):
        return 'Campaign still has active workers'
    if len(workers) > 12 - plan['max_jobs']:
        return 'Global twelve-worker budget has insufficient free capacity'
    return None


def handoff(state, plan, index):
    """Return an updated ledger only if its existing ownership is unambiguous."""
    require(state['archive_sha256'] == plan['archive_sha256'], 'Controller payload changed')
    owner = state['full_closure_dag']
    if owner['dag_id'] == index['dag_id']:
        require(owner.get('recovered_from') == plan['previous_dag_id'] and
                owner.get('dag_cluster') == index['dag_cluster'] and owner.get('path') == index['path'],
                'Unbound repeated handoff')
        for job in index['jobs']:
            current = state['jobs'][job['logical']]
            require(current.get('dag_id') == index['dag_id'] and current.get('attempt') == job['attempt'],
                    'Changed intent after handoff')
        return state
    require(owner['dag_id'] == plan['previous_dag_id'] and owner['dag_cluster'] == plan['previous_cluster'],
            'Another DAG owns production')
    require(state.get('pending_full_closure_recovery', {}).get('dag_id') == index['dag_id'],
            'Missing recovery submission intent')
    for job in index['jobs']:
        previous = state['jobs'][job['logical']]
        require(previous.get('dag_id') == plan['previous_dag_id'] and
                previous.get('attempt') == job['previous_attempt'], 'Production intent changed')
    # Keep the complete previous job records in the immutable state snapshot.
    state.setdefault('retired_full_closure_dags', []).append(dict(owner,
        reason='Drained after EOS-mount-dependent POST failure; frozen products retained',
        state_snapshot=plan['state_snapshot']))
    for job in index['jobs']:
        state['jobs'][job['logical']] = dict(job, dag_id=index['dag_id'],
            status='OUTPUT_VALIDATED' if job['reuse_verified'] else 'DAG_PENDING')
    state['full_closure_dag'] = dict(dag_id=index['dag_id'], path=index['path'],
        status='RECOVERY_ACTIVE', dag_cluster=index['dag_cluster'], recovered_from=plan['previous_dag_id'])
    state.pop('pending_full_closure_recovery')
    return state


def gate(target):
    plan = json.loads((target/'recovery.json').read_text())
    require(time.time() <= plan['deadline_epoch'], 'Drain/recovery deadline exceeded; manual review required')
    root = Path(plan['production_root'])
    index = json.loads((target/'dag_index.json').read_text())
    require(digest(root/'manifest.json') == index['manifest_sha256'], 'Frozen manifest changed')
    for name, expected in index['file_sha256'].items():
        require(digest(target/name) == expected, 'Recovery control changed: '+name)
    metrics_path = Path(plan['previous_path'])/'full_closure.dag.metrics'
    if not metrics_path.exists():
        print('DEFER: previous DAG has not written terminal metrics', flush=True)
        return DEFER
    metrics = json.loads(metrics_path.read_text())
    if not isinstance(index.get('dag_cluster'), int):
        print('DEFER: recovery submission identity not yet recorded', flush=True)
        return DEFER
    try:
        rows = queue_snapshot()
    except (subprocess.SubprocessError, json.JSONDecodeError, OSError) as error:
        print('DEFER: scheduler query failed: '+str(error), flush=True)
        return DEFER
    reason = admission(plan, metrics, rows, index)
    if reason:
        print('DEFER: '+reason, flush=True)
        return DEFER
    with (root/'.v6_controller.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        # Submission may have completed while this PRE waited for the lock.
        index = json.loads((target/'dag_index.json').read_text())
        require(isinstance(index.get('dag_cluster'), int), 'Recovery scheduler identity unresolved')
        statepath = root/'v6_submissions.json'
        state = json.loads(statepath.read_text())
        if state['full_closure_dag']['dag_id'] != index['dag_id']:
            snapshot = Path(plan['state_snapshot'])
            updated = handoff(json.loads(json.dumps(state)), plan, index)
            if snapshot.exists():
                require(json.loads(snapshot.read_text()) == state, 'Conflicting interrupted handoff snapshot')
            else:
                write_json(snapshot, state)
            write_json(statepath, updated)
        else:
            handoff(state, plan, index)
        evidence = dict(status='HANDOFF_COMPLETE', utc=dt.datetime.now(dt.timezone.utc).isoformat(),
            previous_metrics=metrics, queue=rows, previous_dag_id=plan['previous_dag_id'],
            dag_id=index['dag_id'], reused_nodes=plan['reused_nodes'], max_jobs=plan['max_jobs'])
        write_json(target/'handoff.json', evidence)
    print('HANDOFF_COMPLETE: previous DAG and all its workers are absent; production may resume', flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(gate(Path(sys.argv[1])))
