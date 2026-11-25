"""End-to-end fixture for read-only continuation coverage and conflict detection."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from urllib.parse import urlsplit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import statusFastPPMC as status


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True);path.write_text(json.dumps(data, indent=2)+'\n')
    return status.sha256(path)


class StatusFixture(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.base=Path(self.temp.name);self.controls=self.base/'controls';self.controls.mkdir()
        self.url=lambda tag: 'root://eosuser.cern.ch//eos/user/test/'+tag
        self.local=lambda url: self.base/'eos'/urlsplit(url).path.lstrip('/')
        self.old=dict(tag='old',source_entries=30,inputs=[dict(entries=10),dict(entries=20)],configurations=[dict(id='native',producer='native',submit_enabled=True,card_sha256='card',output_url=self.url('old/native'))])
        self.new={**self.old,'tag':'new','configurations':[{**self.old['configurations'][0],'output_url':self.url('new/native')}]}
        old_sha=write(self.controls/'original_manifest.json',self.old);new_sha=write(self.controls/'manifest.json',self.new)
        grouping=dict(archive_sha256='oldarchive',analysis_manifest_sha256=old_sha)
        group_sha=write(self.controls/'original_grouping.json',grouping)
        self.oldrow=dict(index=0,card_id='native',status='PASS',source_entries=10,original_runtime_manifest_sha256=old_sha,receipt_url=self.url('old/native/job00000.run.json'),artifacts=[dict(full_sha256_verified=True)])
        audit=dict(status='PASS',original_manifest_sha256=old_sha,archive_sha256='oldarchive',tasks=[self.oldrow]);audit_sha=write(self.controls/'reuse_audit.json',audit)
        self.plan=dict(tag='new',old_workers_quiesced=True,analysis_manifest_sha256=new_sha,archive_sha256='newarchive',
            original_manifest=dict(path='original_manifest.json',sha256=old_sha),original_grouping=dict(path='original_grouping.json',sha256=group_sha),
            reuse_audit=dict(path='reuse_audit.json',sha256=audit_sha),tasks=[dict(task_id=0,input_index=1,card_id='native')],jobs=[dict(job_id=0,task_ids=[0])],bundle_output_url=self.url('new/continuation'))
        write(self.controls/'continuation.json',self.plan)
        self.completion=dict(tag='new',expected_tasks=2,original_products=[self.oldrow],new_products=[dict(task_id=0,input_index=1,card_id='native',receipt_url=self.url('new/native/job00001.run.json'))])
        write(self.controls/'completion_plan.json',self.completion)
        self.patch=patch.object(status,'local_url',self.local);self.patch.start()

    def tearDown(self):self.patch.stop();self.temp.cleanup()

    def add_deferred_audit_record(self, row_status='DEFERRED'):
        audit=status.load(self.controls/'reuse_audit.json')
        audit['status']='PASS_WITH_DEFERRED_CHECKS'
        audit['tasks'].append(dict(index=1,card_id='native',status=row_status,reason='Explicit artifact I/O deferral'))
        self.plan['reuse_audit']['sha256']=write(self.controls/'reuse_audit.json',audit)
        write(self.controls/'continuation.json',self.plan)

    def receipt(self,index=1):
        config=self.new['configurations'][0]
        fields=dict(campaign='new',card_id='native',index=index,input=self.new['inputs'][index],archive_sha256='newarchive',card_sha256='card')
        result=dict(fields,status='PASS',job_sha256=hashlib.sha256(json.dumps(fields,sort_keys=True).encode()).hexdigest(),smoke_events=0,source_entries=self.new['inputs'][index]['entries'],runtime_manifest_sha256=self.plan['analysis_manifest_sha256'],validation=[dict(coverage=dict(source_entries=[self.new['inputs'][index]['entries']],processed_events=self.new['inputs'][index]['entries'],expected_events=self.new['inputs'][index]['entries']),contract=dict(mode=0))],artifacts=[])
        for name in ['raw.root','artifacts.tar.gz']:
            url=config['output_url']+'/job%05d/attempt_'%index+'a'*32+'/'+name;path=self.local(url);path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(name.encode())
            result['artifacts'].append(dict(name=name,url=url,size_bytes=path.stat().st_size,sha256=status.sha256(path)))
        path=self.local(config['output_url']+'/job%05d.run.json'%index);write(path,result)
        return path,result

    def collect(self,**kw):return status.collect(self.controls,with_condor=False,**kw)

    def test_missing_is_running_then_full_valid_receipt_completes(self):
        result=self.collect();self.assertEqual((result['status'],result['completed_tasks'],result['missing_tasks']),('RUNNING',1,1))
        self.receipt();result=self.collect(verify_sha=True)
        self.assertEqual((result['status'],result['completed_tasks'],result['new_completed']),('COMPLETE',2,1))
        self.assertEqual(result['per_card'][0]['source_events'],30)
        self.assertFalse(self.local(self.oldrow['receipt_url']).exists()) # old audited data are never reread

    def test_missing_work_without_active_condor_jobs_is_not_running(self):
        with patch.object(status,'queue_status',return_value=dict(available=True,counts={},jobs=[])):
            result=status.collect(self.controls,with_condor=True)
        self.assertEqual((result['status'],result['queue_activity']),('INCOMPLETE','NO_ACTIVE_JOBS'))
        with patch.object(status,'queue_status',return_value=dict(available=True,counts={'IDLE':1},jobs=[])):
            self.assertEqual(status.collect(self.controls,with_condor=True)['status'],'RUNNING')

    def test_truncated_coverage_and_artifact_corruption_fail(self):
        path,receipt=self.receipt();receipt['validation'][0]['coverage']['processed_events']=19;write(path,receipt)
        self.assertEqual(self.collect()['status'],'FAILED')
        path,receipt=self.receipt();self.local(receipt['artifacts'][0]['url']).write_bytes(b'bad')
        self.assertEqual(self.collect()['status'],'FAILED')

    def test_new_output_for_original_selection_is_a_conflict(self):
        self.receipt(index=0)
        result=self.collect();self.assertEqual(result['status'],'FAILED');self.assertGreater(result['invalid_or_conflicting_records'],0)

    def test_bound_pass_receipt_cannot_disappear_as_ordinary_pending_work(self):
        path,receipt=self.receipt();digest=status.sha256(path);path.unlink()
        row=dict(task_id=0,input_index=1,card_id='native',status='PASS',outcome='PRODUCED',producer_manifest_sha256=self.plan['analysis_manifest_sha256'],producer_archive_sha256='newarchive',receipt_url=self.url('new/native/job00001.run.json'),receipt_sha256=digest)
        write(self.local(self.plan['bundle_output_url']+'/job00000.run.json'),dict(status='PASS',job_id=0,plan_sha256=status.sha256(self.controls/'continuation.json'),tasks=[row]))
        self.assertEqual(self.collect()['status'],'FAILED')

    def test_completion_selection_cannot_duplicate_task(self):
        self.completion['new_products'].append(self.completion['new_products'][0]);write(self.controls/'completion_plan.json',self.completion)
        with self.assertRaises(ValueError):self.collect()

    def test_deferred_original_is_pending_until_verified(self):
        self.add_deferred_audit_record()
        result=self.collect()
        self.assertEqual((result['status'],result['original_reused'],result['original_audit_deferred'],result['missing_tasks']),('RUNNING',1,1,1))

    def test_audit_failures_cannot_masquerade_as_deferrals(self):
        self.add_deferred_audit_record(row_status='FAILED')
        with self.assertRaises(ValueError):self.collect()

    def test_deferred_original_fallback_from_bound_bundle_is_counted(self):
        self.add_deferred_audit_record()
        task_key=(1,'native');old_config=self.old['configurations'][0];item=self.old['inputs'][1]
        path,receipt=self.receipt()
        # Convert a valid native receipt to the original producer, with original artifacts.
        path.unlink();receipt.update(campaign='old',archive_sha256='oldarchive',runtime_manifest_sha256=self.plan['original_manifest']['sha256'])
        fields={k:receipt[k] for k in ['campaign','card_id','index','input','archive_sha256','card_sha256']};receipt['job_sha256']=hashlib.sha256(json.dumps(fields,sort_keys=True).encode()).hexdigest()
        for artifact in receipt['artifacts']:
            previous=self.local(artifact['url']);artifact['url']=artifact['url'].replace('/new/','/old/');target=self.local(artifact['url']);target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(previous.read_bytes())
        url=old_config['output_url']+'/job00001.run.json';digest=write(self.local(url),receipt)
        row=dict(task_id=0,input_index=1,card_id='native',status='PASS',outcome='REUSED_ORIGINAL',producer_manifest_sha256=self.plan['original_manifest']['sha256'],producer_archive_sha256='oldarchive',receipt_url=url,receipt_sha256=digest)
        write(self.local(self.plan['bundle_output_url']+'/job00000.run.json'),dict(status='PASS',job_id=0,plan_sha256=status.sha256(self.controls/'continuation.json'),tasks=[row]))
        result=self.collect();self.assertEqual((result['status'],result['original_fallback'],result['new_completed']),('COMPLETE',1,0))


if __name__=='__main__':unittest.main()
