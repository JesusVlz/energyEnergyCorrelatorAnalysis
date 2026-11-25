"""Meaningful admission regressions with synthetic published artifacts, no events."""
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'condor'))
from manageRun3MC import v6_receipt
class Admission(unittest.TestCase):
    def test_wrapper_accepts_five_frozen_submit_arguments(self):
        import subprocess
        wrapper=Path(__file__).resolve().parents[2]/'condor/runRun3MCJob.sh'
        with tempfile.TemporaryDirectory() as tmp:
            result=subprocess.run(['bash',str(wrapper),'Q0','0','a'*64,'pilot','b'*32],cwd=tmp,capture_output=True,text=True)
        self.assertNotEqual(result.returncode,64)
        self.assertNotIn('Usage:',result.stderr)
        self.assertIn('analysis_payload.tar.gz',result.stderr)

    def test_stale_or_partial_projection_cannot_admit_production(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);out=root/'outputs';out.mkdir()
            url='root://eoscms.cern.ch/'+str(out)
            config=dict(id='G0',family='G0',output_url=url,sample='OOMC',pilot_card_sha256='card')
            manifest=dict(tag='test',archive_sha256='archive',output_root=str(out),samples={'OOMC':{'shards':[[{'url':'input'}]]}},build={'projector_sha256':'lib'})
            job=dict(campaign='test',card_id='G0',phase='pilot',shard=0,archive_sha256='archive',card_sha256='card',inputs=[{'url':'input'}])
            folder=out/'pilot';folder.mkdir()
            receipt=folder/'job00000.run.json'
            hashes={};artifacts=[]
            for name in ('raw','n1','n2'):
                path=folder/name;path.write_text(name);digest=hashlib.sha256(name.encode()).hexdigest();hashes[name]=digest
                artifacts.append(dict(url='root://eoscms.cern.ch/'+str(path),size=path.stat().st_size,sha256=digest))
            data=dict(job,status='PASS',job_sha256=hashlib.sha256(json.dumps(job,sort_keys=True).encode()).hexdigest(),artifacts=artifacts,validation=[{}],projections=[])
            def projection(power):return dict(status='METADATA_VALIDATED',input_sha256=hashes['raw'],output_sha256=hashes['n'+str(power)],projected_power=power,library_sha256='lib')
            data['projections']=[projection(1)];receipt.write_text(json.dumps(data))
            with self.assertRaises(ValueError):v6_receipt(root,manifest,config,'pilot',0)
            data['projections'].append(projection(2));receipt.write_text(json.dumps(data))
            self.assertEqual(v6_receipt(root,manifest,config,'pilot',0)['status'],'PASS')
            (folder/'n2').write_text('bad')
            with self.assertRaises(ValueError):v6_receipt(root,manifest,config,'pilot',0)
            (folder/'n2').write_text('n2');data['job_sha256']='stale';receipt.write_text(json.dumps(data))
            with self.assertRaises(ValueError):v6_receipt(root,manifest,config,'pilot',0)
if __name__=='__main__':unittest.main()
