"""Complete-coverage/fold admission tests; synthetic metadata, no forest events."""
import copy,csv,gzip,hashlib,io,json,shutil,sys,tarfile,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT/'condor'),str(ROOT/'validation/run3Pairs')]
import fullClosureWorker as worker
from pair_counts import event_key

class FullClosureAdmission(unittest.TestCase):
    def fixture(self,root,duplicate=False):
        inputs=[dict(url='root://eosuser.cern.ch//eos/user/test/input%d.root'%i) for i in range(2)]
        config=dict(id='U0',sample='OOMC',family='U0',producer='folded',job_count=2,card='cards/test.input',card_sha256='b'*64,
            settings={'MaxEventsPerFile':['0'],'DoublePrecisionCovariance':['1']},
            output_url='root://eoscms.cern.ch//eos/cms/store/group/test/OOMC/U0')
        manifest=dict(tag='test',archive_sha256='a'*64,output_root='/eos/cms/store/group/test',production_root='/afs/test',limitations=[],
            samples={'OOMC':dict(inputs=inputs,shards=[[x] for x in inputs])})
        mapping={}
        for shard,item in enumerate(inputs):
            rows=[];counts=[0,0]
            for entry in range(4):
                event=entry+(0 if duplicate else 10*shard)
                key=event_key(dict(sample='OO',sample_namespace='test',id=(1,1,event)));fold=key%2
                rows.append(dict(run=1,lumi=1,event=event,event_key=key,fold=fold,source_entry=entry,fold_entry=counts[fold]));counts[fold]+=1
            stream=io.StringIO();out=csv.DictWriter(stream,fieldnames=list(rows[0]));out.writeheader();out.writerows(rows)
            data=gzip.compress(stream.getvalue().encode())
            info=dict(input=item['url'],input_entries=4,processed_entries=4,fold_entries=counts,sample_namespace='test',ledger_sha256=hashlib.sha256(data).hexdigest())
            bundle=root/('bundle%d.tar.gz'%shard)
            with tarfile.open(bundle,'w:gz') as tar:
                for name,payload in [('artifacts/fold0.json',json.dumps(info).encode()),('artifacts/event_identity0.csv.gz',data)]:
                    member=tarfile.TarInfo(name);member.size=len(payload);tar.addfile(member,io.BytesIO(payload))
            prefix=config['output_url']+'/production/job%05d/attempt_'%shard+'c'*32+'/'
            artifacts=[dict(name=name,url=prefix+name,size=10,sha256='d'*64) for name in ('A_raw.root','B_raw.root')]
            artifacts.append(dict(name='artifacts.tar.gz',url=prefix+'artifacts.tar.gz',size=bundle.stat().st_size,sha256=worker.digest(bundle)))
            mapping[prefix+'artifacts.tar.gz']=bundle
            identity=dict(campaign='test',card_id='U0',phase='production',shard=shard,archive_sha256='a'*64,card_sha256='b'*64,inputs=[item])
            reports=[dict(fold=fold,coverage=dict(source_entries=[n],processed_events=n,expected_events=n,
                histogram_entries={'inclusiveJet':1,'energyEnergyCorrelator':2})) for fold,n in zip(('A','B'),counts)]
            receipt=dict(identity,status='PASS',job_sha256=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest(),validation=reports,artifacts=artifacts)
            path=root/('receipt%d.json'%shard);path.write_text(json.dumps(receipt));mapping[config['output_url']+'/production/job%05d.run.json'%shard]=path
        repo=root/'repo';(repo/'condor').mkdir(parents=True);(repo/'full_manifest.json').write_text(json.dumps(manifest))
        for name in ('mergeRun3MC.py','merge_root.py','merge_data_worker.py','run3_mc_worker.py','frozen_input.py'):(repo/'condor'/name).write_text('fixture')
        work=root/'work';work.mkdir()
        return manifest,config,mapping,repo,work

    def run_plan(self,fixture):
        manifest,config,mapping,repo,work=fixture
        with patch.object(worker,'REPO',repo),patch.object(worker,'transfer',side_effect=lambda url,dest:shutil.copy2(mapping[url],dest)):
            return worker.build_plan(manifest,config,work)

    def test_complete_two_folds_original_identities(self):
        with tempfile.TemporaryDirectory() as tmp:
            plan,ledgers,provenance,audit=self.run_plan(self.fixture(Path(tmp)))
            self.assertEqual(audit['events'],[4,4]);self.assertEqual(len(ledgers),2)
            self.assertEqual([c['fold'] for c in plan['configurations']],['A','B'])
            self.assertTrue(all(c['included_shards']==[0,1] and not c['missing_shards'] for c in plan['configurations']))

    def test_missing_shard_never_produces_merge_plan(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=self.fixture(Path(tmp));del f[2][f[1]['output_url']+'/production/job00001.run.json']
            with self.assertRaises(KeyError):self.run_plan(f)
            self.assertFalse((f[4]/'plan.json').exists())

    def test_published_bundle_checksum_mismatch_blocks_merge(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=self.fixture(Path(tmp))
            bundle=next(path for url,path in f[2].items() if url.endswith('artifacts.tar.gz'))
            bundle.write_bytes(bundle.read_bytes()+b'changed after publication')
            with self.assertRaisesRegex(ValueError,'Artifact changed'):
                self.run_plan(f)
            self.assertFalse((f[4]/'plan.json').exists())

    def test_receipt_from_different_frozen_job_blocks_merge(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=self.fixture(Path(tmp))
            path=f[2][f[1]['output_url']+'/production/job00000.run.json']
            receipt=json.loads(path.read_text());receipt['card_sha256']='e'*64
            path.write_text(json.dumps(receipt))
            with self.assertRaisesRegex(ValueError,'Wrong v6 production identity'):
                self.run_plan(f)
            self.assertFalse((f[4]/'plan.json').exists())

    def test_reused_physical_events_across_files_block_merge(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=self.fixture(Path(tmp),duplicate=True)
            with self.assertRaisesRegex(ValueError,'Duplicated physical event'):self.run_plan(f)
            self.assertFalse((f[4]/'plan.json').exists())

    def test_float_or_capped_campaign_is_rejected(self):
        for key,value in [('DoublePrecisionCovariance',['0']),('MaxEventsPerFile',['1000'])]:
            with self.subTest(key=key),tempfile.TemporaryDirectory() as tmp:
                f=self.fixture(Path(tmp));f[1]['settings'][key]=value
                with self.assertRaises(ValueError):self.run_plan(f)

if __name__=='__main__':unittest.main()
