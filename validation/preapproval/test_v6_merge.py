"""Receipt admission regressions; no forest events or artificial physics results."""
import copy,hashlib,json,sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'condor'))
from mergeRun3MC import normalize_v6_artifact
class MergeAdmission(unittest.TestCase):
    def fixture(self):
        config=dict(id='U0',sample='OOMC',settings={'MaxEventsPerFile':['0']},card_sha256='b'*64)
        inputs=[{'url':'root://eosuser.cern.ch//eos/user/example/input.root'}]
        manifest=dict(tag='test',archive_sha256='a'*64,output_root='/eos/cms/store/group/test',samples={'OOMC':{'shards':[inputs]}})
        identity=dict(campaign='test',card_id='U0',phase='production',shard=0,archive_sha256='a'*64,card_sha256='b'*64,inputs=inputs)
        reports=[dict(fold=f,coverage=dict(source_entries=[n],processed_events=n,expected_events=n,histogram_entries={'inclusiveJet':2,'energyEnergyCorrelator':4})) for f,n in [('A',3),('B',4)]]
        prefix='root://eoscms.cern.ch//eos/cms/store/group/test/OOMC/U0/production/job00000/attempt_'+'c'*32+'/'
        record=dict(identity,status='PASS',job_sha256=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest(),validation=reports,artifacts=[dict(name=n,url=prefix+n,size=10,sha256='d'*64) for n in ('A_raw.root','B_raw.root','artifacts.tar.gz')])
        return record,config,manifest
    def test_exact_fold_counts_and_production_identity(self):
        r,c,m=self.fixture();self.assertEqual(normalize_v6_artifact(r,c,m,0,'A')['expected_totals']['all_events'],3)
        r['phase']='pilot'
        with self.assertRaises(ValueError):normalize_v6_artifact(r,c,m,0,'A')
    def test_mixed_attempt_missing_fold_and_partial_coverage_rejected(self):
        r,c,m=self.fixture();r['artifacts'][0]['url']=r['artifacts'][0]['url'].replace('c'*32,'e'*32)
        with self.assertRaises(ValueError):normalize_v6_artifact(r,c,m,0,'A')
        r,c,m=self.fixture();r['validation'].pop()
        with self.assertRaises(ValueError):normalize_v6_artifact(r,c,m,0,'A')
        r,c,m=self.fixture();r['validation'][0]['coverage']['processed_events']=2
        with self.assertRaises(ValueError):normalize_v6_artifact(r,c,m,0,'A')
if __name__=='__main__':unittest.main()
