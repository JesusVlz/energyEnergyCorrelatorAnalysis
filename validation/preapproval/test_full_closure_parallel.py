"""Fail-closed completed-output reuse and independent submission regressions."""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'condor'))
import fullClosureReuse as reuse
import parallelFullClosure as parallel
import run3_mc_worker as worker
from mergeRun3MC import normalize_v6_artifact


class Reuse(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.base=Path(self.temp.name)/'analysis';self.base.mkdir()
        card='MaxEventsPerFile 0\n';(self.base/'card.input').write_text(card)
        self.config=dict(id='U0',sample='OOMC',card='card.input',card_sha256=worker.sha256(self.base/'card.input'),
            submit_enabled=True,producer='folded',settings={'MaxEventsPerFile':['0']},output_url='root://eoscms.cern.ch//eos/cms/test/OOMC/U0')
        self.manifest=dict(profile='preapproval-v6',tag='TEST',archive_sha256='a'*64,output_root='/eos/cms/test',
            configurations=[self.config],samples={'OOMC':{'shards':[[dict(url='root://input/file.root')]]}})
        (self.base/'campaign.json').write_text(json.dumps(self.manifest))
        self.args=argparse.Namespace(card_id='U0',shard=0,archive_sha256='a'*64,phase='production',attempt='c'*32)
        identity=dict(campaign='TEST',card_id='U0',phase='production',shard=0,archive_sha256='a'*64,
            card_sha256=self.config['card_sha256'],inputs=self.manifest['samples']['OOMC']['shards'][0])
        self.url=self.config['output_url']+'/production/job00000.run.json'
        self.record=dict(identity,status='PASS',job_sha256=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest(),
            source_entries=[10],processed_expected=10,validation=[dict(fold=fold,coverage=dict(source_entries=[5],expected_events=5,
            processed_events=5,histogram_entries={'inclusiveJet':2,'energyEnergyCorrelator':4})) for fold in ('A','B')],artifacts=[])
        self.storage={}
        for name in ('artifacts.tar.gz','A_raw.root','B_raw.root'):
            url=self.config['output_url']+'/production/job00000/attempt_'+'b'*32+'/'+name
            content=name.encode();self.storage[url]=content
            self.record['artifacts'].append(dict(name=name,url=url,size=len(content),sha256=hashlib.sha256(content).hexdigest()))
        self.copies=[]

    def run_reuse(self, copy_hook=None):
        self.storage[self.url]=json.dumps(self.record).encode()
        def cp(url,path):
            # Exactly the no-overwrite behavior that exposed the original bug.
            self.assertFalse(path.exists(),'xrdcp would fail with file exists')
            self.copies.append((url,path))
            content=self.storage[url]
            if copy_hook:content=copy_hook(url,path,content)
            path.write_bytes(content)
        with patch.object(worker,'remote_exists',return_value=True),patch.object(worker,'copy',side_effect=cp):
            return reuse.reuse(self.args,self.base,worker,normalize_v6_artifact)

    def test_multiple_artifacts_reuse_without_overwrite_and_with_original_lineage(self):
        result=self.run_reuse()
        self.assertEqual(result['status'],'ALREADY_COMPLETE')
        self.assertEqual(result['source_attempt'],'attempt_'+'b'*32)
        self.assertEqual(result['requested_attempt'],'c'*32)
        self.assertEqual(len(self.copies),5)
        self.assertTrue(result['canonical_unchanged'])

    def test_only_definite_absence_returns_none(self):
        with patch.object(worker,'remote_exists',return_value=False),patch.object(worker,'copy') as cp:
            self.assertIsNone(reuse.reuse(self.args,self.base,worker,normalize_v6_artifact));cp.assert_not_called()
        with patch.object(worker,'remote_exists',side_effect=RuntimeError('network')):
            with self.assertRaisesRegex(RuntimeError,'network'):reuse.reuse(self.args,self.base,worker,normalize_v6_artifact)

    def test_corrupt_artifact_fails(self):
        with self.assertRaisesRegex(ValueError,'checksum'):
            self.run_reuse(lambda url,path,content: b'X'*len(content) if path.name=='artifact_1' else content)

    def test_receipt_change_fails(self):
        with self.assertRaisesRegex(ValueError,'changed during reuse'):
            self.run_reuse(lambda url,path,content:content+b' ' if path.name=='after.json' else content)

    def test_missing_or_duplicate_artifacts_fail(self):
        original=copy.deepcopy(self.record)
        for artifacts in (original['artifacts'][:2],original['artifacts']+[original['artifacts'][0]]):
            self.record=dict(original,artifacts=artifacts)
            with self.assertRaisesRegex(ValueError,'artifact'):self.run_reuse()

    def test_wrong_identity_and_incomplete_folds_fail(self):
        original=copy.deepcopy(self.record)
        self.record['job_sha256']='0'*64
        with self.assertRaisesRegex(ValueError,'digest'):self.run_reuse()
        self.record=original;self.record['source_entries']=[11];self.record['processed_expected']=11
        with self.assertRaisesRegex(ValueError,'A/B coverage'):self.run_reuse()

    def test_runtime_native_reuse_regression(self):
        # Execute the native entry point with frozen checks satisfied; no input
        # staging can occur because a valid prior receipt exists.
        self.manifest['runtime_sha256']={};self.config['card_sha256']=worker.sha256(self.base/'card.input')
        self.manifest['configurations']=[self.config]
        identity=dict(campaign='TEST',card_id='U0',phase='production',shard=0,archive_sha256='a'*64,
            card_sha256=self.config['card_sha256'],inputs=self.manifest['samples']['OOMC']['shards'][0])
        self.record['job_sha256']=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
        self.storage[self.url]=json.dumps(self.record).encode()
        def cp(url,path):
            self.assertFalse(path.exists());path.write_bytes(self.storage[url])
        with patch.object(worker,'remote_exists',return_value=True),patch.object(worker,'copy',side_effect=cp),patch.object(worker,'stage',side_effect=AssertionError('Forest access forbidden')):
            worker.run_v6(self.args,self.base,self.manifest)


class Submission(unittest.TestCase):
    def test_queue_empty_requires_positive_scheduler_evidence(self):
        for rc,text in ((0,''),(1,''),(0,'Total for query: 0 jobs;'),(0,'-- Schedd: bigbird28.cern.ch\nTotal for query: 1 jobs;')):
            with patch.object(parallel,'run',return_value=subprocess.CompletedProcess([],rc,stdout=text,stderr='')):
                with self.assertRaises(ValueError):parallel.no_active('test')
        with patch.object(parallel,'run',return_value=subprocess.CompletedProcess([],0,stdout='-- Schedd: bigbird28.cern.ch\nTotal for query: 0 jobs;',stderr='')):
            self.assertIn('stdout',parallel.no_active('test'))

    def test_wrapper_falls_through_only_for_exit_ten(self):
        # Run the generated branch in a tiny shell fixture: no CVMFS or forests.
        needle='exec python3 condor/run3_mc_worker.py "$eec_card" "$eec_shard" "$eec_sha" "${4:-historical}" "${5:-legacy}"'
        generated=parallel.wrapper(needle,'f'*64)
        generated=generated[generated.index('set +e'):].replace(needle,'echo ORIGINAL_WORKER')
        generated=generated.replace('python3 "$eec_scratch/fullClosureReuse.py" "$eec_card" "$eec_shard" "$eec_sha" "${4:-historical}" "${5:-legacy}"','(exit "$PREFLIGHT_RESULT")')
        import os
        for status in (0,1,10,54):
            result=subprocess.run(['bash','-c',generated],env=dict(os.environ,PREFLIGHT_RESULT=str(status)),capture_output=True,text=True)
            self.assertEqual('ORIGINAL_WORKER' in result.stdout,status==10)
            self.assertEqual(result.returncode,0 if status in (0,10) else status)

    def test_uncertain_submission_cannot_be_retried(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);target=root/'flat';target.mkdir()
            (target/'parallel_index.json').write_text(json.dumps({'status':'SUBMISSION_UNRESOLVED'}))
            with patch.object(parallel,'verify',return_value={}),patch.object(parallel,'run') as call:
                with self.assertRaisesRegex(ValueError,'uncertain'):parallel.submit(root,target)
                call.assert_not_called()


if __name__=='__main__':unittest.main()
