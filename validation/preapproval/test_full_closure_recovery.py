"""Recovery safety: active jobs, unknown queue state, budgets and ownership."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'condor'))
import fullClosureRecoveryGate as gate


class RecoveryAdmission(unittest.TestCase):
    def setUp(self):
        self.plan = dict(previous_cluster=100, previous_dag_id='old', previous_total_nodes=837,
            archive_sha256='a'*64, max_jobs=8, state_snapshot='/test/snapshot.json')
        self.metrics = dict(dagman_id='100', end_time=123, exitcode=1, total_nodes=837)
        self.index = dict(dag_id='new', path='/test/new', dag_cluster=200,
            jobs=[dict(logical='U0:production:0', node='C0_S00000', previous_attempt='old_attempt',
                       attempt='new_attempt', reuse_verified=False)])
        self.self_row = dict(ClusterId=200, JobUniverse=7, EECFullClosureDAG='new')
        self.state = dict(archive_sha256='a'*64,
            full_closure_dag=dict(dag_id='old', dag_cluster=100),
            pending_full_closure_recovery=dict(dag_id='new'),
            jobs={'U0:production:0':dict(dag_id='old', attempt='old_attempt')})

    def test_active_old_controller_or_child_blocks(self):
        for row in (dict(ClusterId=100, JobUniverse=7), dict(ClusterId=101, DAGManJobId=100),
                    dict(ClusterId=102, EECFullClosureDAG='old')):
            with self.subTest(row=row):
                self.assertIsNotNone(gate.admission(self.plan, self.metrics, [self.self_row,row], self.index))

    def test_unrelated_workers_cannot_exceed_total_budget(self):
        rows = [dict(ClusterId=300+i, JobUniverse=5) for i in range(5)]
        self.assertIsNotNone(gate.admission(self.plan, self.metrics, [self.self_row]+rows, self.index))
        self.assertIsNone(gate.admission(self.plan, self.metrics, [self.self_row]+rows[:4], self.index))

    def test_other_same_campaign_worker_blocks_even_with_free_slots(self):
        rows = [dict(ClusterId=400, JobUniverse=5, EECRun3Campaign='a'*16)]
        self.assertIsNotNone(gate.admission(self.plan, self.metrics, [self.self_row]+rows, self.index))

    def test_wrong_schedd_or_missing_own_controller_cannot_admit(self):
        for rows in ([], [dict(self.self_row, EECFullClosureDAG='other')],
                     [dict(self.self_row, ClusterId=999)]):
            with self.subTest(rows=rows), self.assertRaisesRegex(ValueError,'this recovery controller'):
                gate.admission(self.plan, self.metrics, rows, self.index)

    def test_repeated_handoff_requires_exact_new_owner(self):
        updated=gate.handoff(copy.deepcopy(self.state), self.plan, self.index)
        updated['full_closure_dag']['dag_cluster']=999
        with self.assertRaisesRegex(ValueError,'Unbound repeated'):
            gate.handoff(updated, self.plan, self.index)

    def test_stale_terminal_file_never_admits(self):
        for key, value in [('dagman_id','99'),('total_nodes',1),('end_time',0),('exitcode',None)]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                gate.admission(self.plan, dict(self.metrics, **{key:value}), [self.self_row], self.index)

    def test_scheduler_failure_or_empty_output_is_not_an_empty_queue(self):
        with patch.object(gate.subprocess, 'run', side_effect=subprocess.TimeoutExpired('condor_q',30)):
            with self.assertRaises(subprocess.TimeoutExpired):
                gate.queue_snapshot()
        with patch.object(gate.subprocess, 'run', return_value=subprocess.CompletedProcess([],0,stdout='')):
            with self.assertRaises(json.JSONDecodeError):
                gate.queue_snapshot()

    def test_verified_done_and_pending_keep_attempt_lineage(self):
        for done in (False, True):
            index = copy.deepcopy(self.index)
            index['jobs'][0]['reuse_verified'] = done
            updated = gate.handoff(copy.deepcopy(self.state), self.plan, index)
            self.assertEqual(updated['full_closure_dag']['dag_id'], 'new')
            job = updated['jobs']['U0:production:0']
            self.assertEqual(job['previous_attempt'], 'old_attempt')
            self.assertEqual(job['status'], 'OUTPUT_VALIDATED' if done else 'DAG_PENDING')
            self.assertEqual(updated, gate.handoff(copy.deepcopy(updated), self.plan, index))

    def test_competing_owner_or_changed_attempt_cannot_transfer(self):
        for change in ('owner','attempt','intent'):
            state = copy.deepcopy(self.state)
            if change == 'owner':state['full_closure_dag']['dag_id'] = 'competitor'
            if change == 'attempt':state['jobs']['U0:production:0']['attempt'] = 'other'
            if change == 'intent':state.pop('pending_full_closure_recovery')
            original = copy.deepcopy(state)
            with self.subTest(change=change), self.assertRaises(ValueError):
                gate.handoff(state, self.plan, self.index)
            self.assertEqual(state, original)

    def test_expired_deadline_fails_before_any_scheduler_call(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp)
            (target/'recovery.json').write_text(json.dumps(dict(deadline_epoch=time.time()-1)))
            with patch.object(gate, 'queue_snapshot') as queue, self.assertRaisesRegex(ValueError,'deadline'):
                gate.gate(target)
            queue.assert_not_called()


if __name__ == '__main__':
    unittest.main()
