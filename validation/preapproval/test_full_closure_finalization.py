"""Complete-config closure submission: durable intents and independent admission."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'condor'))
import submitFullClosureFinalization as final


class Finalization(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name);self.target=self.root/'parallel';self.target.mkdir()
        self.owner=dict(parallel_id='owner',path=str(self.target),status='SUBMITTED')
        self.state=dict(full_closure_parallel=self.owner,jobs={'OO:production:0':{},'OO:production:1':{}})
        (self.root/'v6_submissions.json').write_text(json.dumps(self.state))
        (self.target/'parallel_index.json').write_text(json.dumps(dict(parallel_id='owner',archive_sha256='a',manifest_sha256='hash',workflow_sha256='hash',file_sha256={})))
        self.manifest=dict(archive_sha256='a',tag='test',output_root=str(self.root/'outputs'),configurations=[dict(id='OO',job_count=2),dict(id='pp',job_count=5)])
        self.audit=self.root/'audit.json';self.audit.write_text(json.dumps(dict(archive_sha256='a',manifest_sha256='hash',groups=[dict(card_id='OO')])))
        self.rows=[dict(shard=i,receipt_sha256='receipt',artifacts=[]) for i in range(2)]

    def invoke(self, scheduler, dependency_error=None):
        with patch.object(final,'verify',return_value=self.manifest),patch.object(final,'digest',return_value='hash'),patch.object(final,'dependencies',side_effect=dependency_error,return_value=self.rows),patch.object(final,'no_active',return_value={'status':'EMPTY'}),patch.object(final.subprocess,'run',side_effect=scheduler):
            final.submit(self.root,self.audit,['OO'])

    def test_ready_oo_submits_without_waiting_for_pp_and_intent_precedes_call(self):
        def scheduler(command,**kwargs):
            current=json.loads((self.root/'v6_submissions.json').read_text())
            self.assertEqual(current['full_closure_parallel']['closure_jobs']['OO']['status'],'INTENT')
            self.assertIn('+EECClosureIntent = ',str(command))
            return subprocess.CompletedProcess(command,0,stdout='123.0',stderr='')
        self.invoke(scheduler)
        state=json.loads((self.root/'v6_submissions.json').read_text())
        self.assertEqual(state['full_closure_parallel']['closure_jobs']['OO']['cluster'],123)
        self.assertNotIn('pp:full_closure:0',state['jobs'])
        self.assertTrue(all(state['jobs']['OO:production:'+str(i)]['status']=='OUTPUT_VALIDATED' for i in range(2)))

    def test_missing_dependency_prevents_submission(self):
        calls=[]
        with self.assertRaisesRegex(ValueError,'Missing'):
            self.invoke(lambda *a,**kw:calls.append(a),ValueError('Missing dependency'))
        self.assertFalse(calls)
        self.assertFalse((self.target/'finalization/OO.json').exists())

    def test_lost_ack_persists_uncertainty_and_cannot_resubmit(self):
        with self.assertRaises(subprocess.TimeoutExpired):
            self.invoke(lambda *a,**kw:(_ for _ in ()).throw(subprocess.TimeoutExpired('condor_submit',90)))
        state=json.loads((self.root/'v6_submissions.json').read_text())
        self.assertEqual(state['full_closure_parallel']['closure_jobs']['OO']['status'],'SUBMISSION_UNRESOLVED')
        calls=[]
        with self.assertRaisesRegex(ValueError,'Existing closure intent'):
            self.invoke(lambda *a,**kw:calls.append(a))
        self.assertFalse(calls)

    def test_rejects_more_than_one_acknowledged_process(self):
        with self.assertRaisesRegex(ValueError,'exactly one'):
            self.invoke(lambda *a,**kw:subprocess.CompletedProcess([],0,stdout='123.0 - 123.1',stderr=''))
        state=json.loads((self.root/'v6_submissions.json').read_text())
        self.assertEqual(state['jobs']['OO:full_closure:0']['status'],'SUBMISSION_UNRESOLVED')

    def test_duplicate_audited_shards_cannot_satisfy_dependencies(self):
        config=dict(id='OO',job_count=2,sample='OOMC')
        audited=dict(card_id='OO',status='ALL_CANONICAL_RECEIPTS_AND_ARTIFACTS_VERIFIED',shards=[dict(shard=0),dict(shard=0)])
        with self.assertRaisesRegex(ValueError,'duplicate'):
            final.dependencies(self.root,{},config,audited)


if __name__=='__main__':unittest.main()
