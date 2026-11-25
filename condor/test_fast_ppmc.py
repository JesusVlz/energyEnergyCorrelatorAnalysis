"""Meaningful continuation guards: physics identity, unique writers, cache and reuse."""
import copy
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast_ppmc_worker as fast
from new_ppmc_worker import validate_previous_receipt


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fixtures():
    old = dict(tag='original', output_root='/old', system='pp', profile='preapproval-v6', sample_namespace='unchanged',
        inputs=[dict(url='root://input/one', entries=12), dict(url='root://input/two', entries=16)], source_entries=28,
        source_list_sha256='list', source_catalog_sha256='catalog',
        configurations=[dict(id='native', card='cards/native.input', card_sha256='card', producer='native', submit_enabled=True,
                             output_url='root://host//old/original/native')],
        runtime_sha256={'eecAnalysis':'old-binary', 'src/CovarianceHelper.cxx':'old-source', 'condor/new_ppmc_worker.py':'helper',
                        'condor/run3_mc_worker.py':'helper2','condor/frozen_input.py':'helper3'})
    new = copy.deepcopy(old); new.update(tag='fast', output_root='/new')
    new['configurations'][0]['output_url']='root://host//new/fast/native'
    new['runtime_sha256'].update({'eecAnalysis':'new-binary','src/CovarianceHelper.cxx':'new-source'})
    changes={k:dict(old_sha256=old['runtime_sha256'][k],new_sha256=new['runtime_sha256'][k],reason='Exact covariance optimization') for k in ('eecAnalysis','src/CovarianceHelper.cxx')}
    plan=dict(schema_version=1,tag='fast',runtime_changes=changes,old_workers_quiesced=True,bundle_output_url='root://host//new/fast/continuation',
        tasks=[dict(task_id=0,input_index=0,card_id='native')],jobs=[dict(job_id=0,task_ids=[0])])
    grouping=dict(tag='original',archive_sha256='old-archive')
    return plan,old,new,grouping


class PlanGuards(unittest.TestCase):
    def test_unchanged_physics_and_explicit_runtime_lineage(self):
        plan,old,new,g=fixtures();fast.validate_plan(plan,old,new,g)
        for mutate in [lambda: new.update(sample_namespace='different'),
                       lambda: new['configurations'][0].update(card_sha256='changed'),
                       lambda: new['runtime_sha256'].update({'src/ForestReader.cxx':'undeclared'}),
                       lambda: plan.update(old_workers_quiesced=False)]:
            plan,old,new,g=fixtures();mutate()
            with self.assertRaises(ValueError):fast.validate_plan(plan,old,new,g)
        plan,old,new,g=fixtures();plan['old_workers_quiesced']=False
        fast.validate_plan(plan,old,new,g,smoke=True)

    def test_unique_writers_and_complete_job_assignment(self):
        for mode in ['duplicate_identity','duplicate_assignment','missing_assignment','mixed_input','oversized']:
            plan,old,new,g=fixtures()
            if mode=='duplicate_identity':plan['tasks'].append(dict(task_id=1,input_index=0,card_id='native'));plan['jobs'][0]['task_ids'].append(1)
            if mode=='duplicate_assignment':plan['jobs'].append(dict(job_id=1,task_ids=[0]))
            if mode=='missing_assignment':plan['tasks'].append(dict(task_id=1,input_index=1,card_id='native'))
            if mode=='mixed_input':plan['tasks'].append(dict(task_id=1,input_index=1,card_id='native'));plan['jobs'][0]['task_ids'].append(1)
            if mode=='oversized':plan['jobs'][0]['task_ids']=[0]*5
            with self.subTest(mode=mode),self.assertRaises(ValueError):fast.validate_plan(plan,old,new,g)

    def test_helpers_and_correction_payloads_cannot_change_even_when_declared(self):
        for path in ['condor/new_ppmc_worker.py','cards/native.input','trackCorrectionTables/map.root']:
            plan,old,new,g=fixtures();new['runtime_sha256'][path]='changed'
            plan['runtime_changes'][path]=dict(old_sha256=old['runtime_sha256'].get(path),new_sha256='changed',reason='attempt')
            with self.subTest(path=path),self.assertRaises(ValueError):fast.validate_plan(plan,old,new,g)


class CacheGuards(unittest.TestCase):
    def test_private_cache_stages_once_and_rejects_corruption(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);data=b'input-data';record=dict(url='root://source/data',size_bytes=len(data));calls=[]
            def stage(item,target):calls.append(item);Path(target).write_bytes(data)
            cache=fast.InputCache(root/'cache',lambda url,item:{'size':len(data)},stage)
            cache.stage(record,root/'first');cache.stage(record,root/'second')
            self.assertEqual(len(calls),1);self.assertTrue((root/'second').is_symlink())
            cached=next((root/'cache').glob('*.root'));cached.chmod(0o644);cached.write_bytes(b'corrupted!')
            with self.assertRaises(fast.SharedInputError):cache.stage(record,root/'third')

    def test_remote_identity_change_is_fatal(self):
        with tempfile.TemporaryDirectory() as tmp:
            sequence=iter([{'mtime':1},{'mtime':2}]);record=dict(url='root://source/data',size_bytes=3)
            cache=fast.InputCache(Path(tmp)/'cache',lambda url,item:next(sequence),lambda item,target:Path(target).write_bytes(b'123'))
            with self.assertRaises(fast.SharedInputError):cache.stage(record,Path(tmp)/'input')


class OriginalReuse(unittest.TestCase):
    def make(self):
        plan,old,new,g=fixtures();task=plan['tasks'][0];config=old['configurations'][0];prefix=config['output_url']+'/job00000'
        fields=dict(campaign=old['tag'],card_id=config['id'],index=0,input=old['inputs'][0],archive_sha256=g['archive_sha256'],card_sha256=config['card_sha256'])
        receipt=dict(fields,status='PASS',job_sha256=digest(json.dumps(fields,sort_keys=True).encode()),smoke_events=0,source_entries=12,
                     runtime_manifest_sha256='old-manifest',validation=[dict(coverage={'processed_events':12},contract={'mode':0})],artifacts=[])
        files={}
        for name,data in [('raw.root',b'root-data'),('artifacts.tar.gz',b'logs')]:
            url=prefix+'/attempt_unique/'+name;files[url]=data
            receipt['artifacts'].append(dict(name=name,url=url,size_bytes=len(data),sha256=digest(data)))
        url=prefix+'.run.json'
        def get_worker():
            files[url]=json.dumps(receipt).encode()
            return SimpleNamespace(remote_exists=lambda source:source in files,copy=lambda source,target:Path(target).write_bytes(files[source]),validate_previous_receipt=validate_previous_receipt)
        return old,g,task,receipt,files,get_worker

    def test_original_pass_keeps_original_binary_identity(self):
        old,g,task,receipt,files,worker=self.make()
        with tempfile.TemporaryDirectory() as tmp:
            result=fast.original_checkpoint(worker(),old,'old-manifest',g,task,Path(tmp)/'verify')
        self.assertEqual(result['outcome'],'REUSED_ORIGINAL')
        self.assertEqual(result['producer_archive_sha256'],'old-archive')
        self.assertEqual(result['producer_executable_sha256'],'old-binary')

    def test_bad_manifest_or_artifact_fails_instead_of_recomputing(self):
        for mode in ['manifest','truncated','foreign_url']:
            old,g,task,receipt,files,worker=self.make()
            if mode=='manifest':receipt['runtime_manifest_sha256']='new-manifest'
            if mode=='truncated':files[receipt['artifacts'][0]['url']]=b'bad'
            if mode=='foreign_url':receipt['artifacts'][0]['url']='root://other/elsewhere'
            with tempfile.TemporaryDirectory() as tmp,self.subTest(mode=mode),self.assertRaises(ValueError):
                fast.original_checkpoint(worker(),old,'old-manifest',g,task,Path(tmp)/'verify')

    def test_only_definite_absence_allows_new_work(self):
        old,g,task,receipt,files,make=self.make();worker=make();worker.remote_exists=lambda source:False
        with tempfile.TemporaryDirectory() as tmp:self.assertIsNone(fast.original_checkpoint(worker,old,'old-manifest',g,task,Path(tmp)/'verify'))
        def failure(source):raise RuntimeError('authentication unavailable')
        worker.remote_exists=failure
        with tempfile.TemporaryDirectory() as tmp,self.assertRaises(RuntimeError):fast.original_checkpoint(worker,old,'old-manifest',g,task,Path(tmp)/'verify')


if __name__=='__main__':unittest.main()
