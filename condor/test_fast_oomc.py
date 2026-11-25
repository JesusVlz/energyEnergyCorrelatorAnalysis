"""OO continuation identity, strict exposure, shared donors and selected-task guards."""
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
import fast_oomc_worker as fast


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fixtures():
    old = dict(tag='original', output_root='/old', sample_namespace='unchanged',
        inputs=[dict(url='root://input/one', entries=12000), dict(url='root://input/two', entries=16000)], source_entries=28000,
        source_list_sha256='list', source_catalog_sha256='catalog', configurations=[],
        runtime_sha256={'eecAnalysis':'old-binary', 'src/CovarianceHelper.cxx':'old-source', 'condor/new_oomc_worker.py':'helper',
                        'condor/run3_mc_worker.py':'helper2', 'condor/frozen_input.py':'helper3'})
    for kind in ('native', 'folded', 'pairs', 'strict'):
        config = dict(id=kind, card='cards/'+kind+'.input', card_sha256='card', producer=kind, submit_enabled=True,
                      output_url='root://host//old/original/'+kind, settings={'MaxEventsPerFile':['0']}, donors=[])
        if kind == 'pairs': config['paired_card'] = 'gen'
        if kind == 'strict':
            config['settings'].update(OOClosureMaxSignalEvents=['10000'], OOClosureMaxPoolEvents=['100000'])
            config['donors'] = [dict(url='root://donor/a', entries=120000)]
        old['configurations'].append(config)
    new = copy.deepcopy(old); new.update(tag='fast', output_root='/new')
    for config in new['configurations']:config['output_url']='root://host//new/fast/'+config['id']
    new['runtime_sha256'].update({'eecAnalysis':'new-binary','src/CovarianceHelper.cxx':'new-source'})
    changes={k:dict(old_sha256=old['runtime_sha256'][k],new_sha256=new['runtime_sha256'][k],reason='Exact covariance optimization') for k in ('eecAnalysis','src/CovarianceHelper.cxx')}
    plan=dict(schema_version=1,tag='fast',runtime_changes=changes,old_workers_quiesced=True,bundle_output_url='root://host//new/fast/continuation',
        tasks=[dict(task_id=0,input_index=0,card_id='native')],jobs=[dict(job_id=0,task_ids=[0])])
    grouping=dict(tag='separate_grouped_tag', original_campaign='original', archive_sha256='old-archive')
    return plan,old,new,grouping


def receipt(manifest, config, *, smoke=0, archive='old-archive', manifest_sha='old-manifest'):
    item = manifest['inputs'][0]
    result=dict(campaign=manifest['tag'], card_id=config['id'], index=0, input=item, archive_sha256=archive, card_sha256=config['card_sha256'])
    result['job_sha256']=digest(json.dumps(result,sort_keys=True).encode())
    result.update(status='PASS',source_entries=item['entries'],smoke_events=smoke,runtime_manifest_sha256=manifest_sha)
    expected=fast.expected_processed(config,item['entries'],smoke)
    def coverage(count, sources):return dict(processed_events=count, expected_events=count, source_entries=sources)
    if config['producer']=='folded':
        half=expected//2
        result['validation']=[dict(fold=label,coverage=coverage(count,[count])) for label,count in [('A',half),('B',expected-half)]]
    elif config['producer']=='pairs':
        result['validation']=[dict(card_id=card,coverage=coverage(expected,[item['entries']])) for card in [config['id'],config['paired_card']]]
    else:
        cov=coverage(expected,[item['entries']]); result['validation']=[dict(coverage=cov)]
        if config['producer']=='strict':
            cov.update(strict_global_event_cap=smoke or 10000, expected_truncation_marks=2,signal_truncated=True,
                ledgers=dict(pool_entries=2000 if smoke else 100000, selected_signals=100,matched_signals=90,matched_jets=99,contribution_rows=300),
                histogram_entries={'inclusiveJet':99})
    if not smoke:
        result['artifacts']=[dict(name=name,url=config['output_url']+'/job00000/attempt_'+32*'a'+'/'+name,size_bytes=4,sha256=digest(b'data')) for name in sorted(fast.expected_roots(config)|{'artifacts.tar.gz'})]
    return result


class PlanGuards(unittest.TestCase):
    def test_group_tag_and_selected_subset_preserve_all_configs(self):
        plan,old,new,g=fixtures(); plan['selected_card_ids']=['native'];fast.validate_plan(plan,old,new,g)
        self.assertEqual(fast.selected_cards(plan,new),{'native'})
        plan['selected_card_ids']=['strict']
        with self.assertRaises(ValueError):fast.validate_plan(plan,old,new,g)

    def test_physics_and_helper_changes_rejected(self):
        for change in ('namespace','donors','card','helper','undeclared'):
            plan,old,new,g=fixtures()
            if change=='namespace':new['sample_namespace']='different'
            if change=='donors':new['configurations'][-1]['donors'][0]['entries']=110000
            if change=='card':new['configurations'][0]['settings']['MaxEventsPerFile']=['1000']
            if change in ('helper','undeclared'):
                path='condor/new_oomc_worker.py' if change=='helper' else 'src/Other.cxx'
                new['runtime_sha256'][path]='changed'
                if change=='helper':plan['runtime_changes'][path]=dict(old_sha256='helper',new_sha256='changed',reason='no')
            with self.subTest(change=change),self.assertRaises(ValueError):fast.validate_plan(plan,old,new,g)

    def test_unique_assignment_pair_singleton_and_quiescence(self):
        for change in ('pair_bundle','duplicate_task','duplicate_job','not_quiesced'):
            plan,old,new,g=fixtures()
            if change=='pair_bundle':plan['tasks'].append(dict(task_id=1,input_index=0,card_id='pairs'));plan['jobs'][0]['task_ids'].append(1)
            if change=='duplicate_task':plan['tasks'].append(dict(task_id=1,input_index=0,card_id='native'));plan['jobs'][0]['task_ids'].append(1)
            if change=='duplicate_job':plan['jobs'].append(dict(job_id=1,task_ids=[0]))
            if change=='not_quiesced':plan['old_workers_quiesced']=False
            with self.subTest(change=change),self.assertRaises(ValueError):fast.validate_plan(plan,old,new,g)
        fast.validate_plan(plan,old,new,g,smoke=True)


class ReceiptGuards(unittest.TestCase):
    def test_all_producers_full_and_smoke(self):
        _,old,_,_=fixtures()
        for config in old['configurations']:
            for smoke in (0,1000):
                with self.subTest(producer=config['producer'],smoke=smoke):
                    fast.validate_receipt(receipt(old,config,smoke=smoke),config,0,old,'old-manifest','old-archive',smoke=smoke)

    def test_strict_caps_and_ledgers_cannot_be_treated_as_full_signal(self):
        _,old,_,_=fixtures();config=old['configurations'][-1]
        for change in ('cap','marks','pool','jets','fullsource'):
            r=receipt(old,config);cov=r['validation'][0]['coverage']
            if change=='cap':cov['strict_global_event_cap']=12000
            if change=='marks':cov['expected_truncation_marks']=0
            if change=='pool':cov['ledgers']['pool_entries']=99999
            if change=='jets':cov['ledgers']['matched_jets']=98
            if change=='fullsource':cov.update(expected_events=12000,processed_events=12000)
            with self.subTest(change=change),self.assertRaises(ValueError):fast.validate_receipt(r,config,0,old,'old-manifest','old-archive')

    def test_runtime_missing_populations_and_mixed_attempts_rejected(self):
        _,old,_,_=fixtures();config=old['configurations'][2]
        for change in ('runtime','identity','missinggen','truncated','mixedattempt'):
            r=receipt(old,config)
            if change=='runtime':r['runtime_manifest_sha256']='new-manifest'
            if change=='identity':r['campaign']='fast'
            if change=='missinggen':r['validation'].pop()
            if change=='truncated':r['validation'][0]['coverage']['processed_events']=11999
            if change=='mixedattempt':r['artifacts'][0]['url']=r['artifacts'][0]['url'].replace(32*'a',32*'b')
            with self.subTest(change=change),self.assertRaises(ValueError):fast.validate_receipt(r,config,0,old,'old-manifest','old-archive')

    def test_required_matched_response_metadata(self):
        _,old,_,_=fixtures();config=old['configurations'][0]
        config.update(require_matched_jet_response=True);config['settings']['CentralityBinEdges']=['0','30','100']
        r=receipt(old,config);cov=r['validation'][0]['coverage']
        with self.assertRaises(ValueError):fast.validate_receipt(r,config,0,old,'old-manifest','old-archive')
        cov['histogram_entries']={'jetPtClosure':10,'inclusiveJet':10}
        cov['matched_jet_response']=dict(status='PASS',dimensions=7,centrality_axis=3,centrality_edges=[0.,30.,100.],closure_entries=10,inclusive_jet_entries=10)
        fast.validate_receipt(r,config,0,old,'old-manifest','old-archive')
        cov['matched_jet_response']['centrality_edges']=[0.,50.,100.]
        with self.assertRaises(ValueError):fast.validate_receipt(r,config,0,old,'old-manifest','old-archive')

    def test_original_reuse_hashes_every_artifact(self):
        plan,old,_,g=fixtures();config=old['configurations'][0];r=receipt(old,config)
        calls=[]
        def copy_file(url,target):
            calls.append(url);Path(target).write_bytes(json.dumps(r).encode() if url.endswith('.run.json') else b'data')
        worker=SimpleNamespace(remote_exists=lambda url:True,copy=copy_file)
        with tempfile.TemporaryDirectory() as tmp:
            out=fast.original_checkpoint(worker,old,'old-manifest',g,plan['tasks'][0],Path(tmp)/'verify')
            self.assertEqual(out['producer_manifest_sha256'],'old-manifest');self.assertEqual(len(calls),3)
        r['artifacts'][0]['sha256']='0'*64
        with tempfile.TemporaryDirectory() as tmp,self.assertRaises(ValueError):fast.original_checkpoint(worker,old,'old-manifest',g,plan['tasks'][0],Path(tmp)/'verify')

    def test_only_definite_absence_allows_fallback_work(self):
        plan,old,_,g=fixtures();worker=SimpleNamespace(remote_exists=lambda url:False)
        with tempfile.TemporaryDirectory() as tmp:self.assertIsNone(fast.original_checkpoint(worker,old,'sha',g,plan['tasks'][0],Path(tmp)/'verify'))
        def unavailable(url):raise RuntimeError('authentication unavailable')
        worker.remote_exists=unavailable
        with tempfile.TemporaryDirectory() as tmp,self.assertRaises(RuntimeError):fast.original_checkpoint(worker,old,'sha',g,plan['tasks'][0],Path(tmp)/'verify')


class CacheGuards(unittest.TestCase):
    def test_shared_signal_and_donor_stage_once_and_detect_corruption(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);calls=[]
            def stage(record,target):calls.append(record['url']);Path(target).write_bytes(b'data')
            cache=fast.InputCache(root/'cache',lambda url,r:dict(size=4),stage)
            for iteration in range(2):
                for source in ('signal','donor'):
                    cache.stage(dict(url='root://host/'+source,size_bytes=4),root/(source+str(iteration)))
            self.assertEqual(len(calls),2)
            cached=next((root/'cache').glob('*.root'));cached.chmod(0o644);cached.write_bytes(b'bad!')
            source=json.loads(cached.with_suffix('.json').read_text())['input']
            with self.assertRaises(fast.SharedInputError):cache.stage(source,root/'third')


if __name__=='__main__':unittest.main()
