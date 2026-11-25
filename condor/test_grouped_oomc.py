import json
from pathlib import Path
import tempfile
import unittest
from grouped_oomc_worker import InputCache,SharedInputError,run_sequence,validate_receipt

class GroupedChecks(unittest.TestCase):
    def test_reuses_verified_cache_and_rejects_corruption(self):
        with tempfile.TemporaryDirectory() as name:
            p=Path(name);calls=[];record=dict(url='root://host//source',size_bytes=4,mtime_ns=100)
            def check(url,r):return dict(size_bytes=4,mtime_seconds=0)
            def download(r,target):calls.append(r);target.write_bytes(b'data')
            cache=InputCache(p/'cache',check,download)
            cache.stage(record,p/'one.root');cache.stage(record,p/'two.root')
            self.assertEqual(len(calls),1);self.assertTrue((p/'one.root').is_symlink())
            (p/'one.root').unlink();self.assertEqual((p/'two.root').read_bytes(),b'data')
            target=(p/'two.root').resolve();target.chmod(0o644);target.write_bytes(b'BAD!')
            with self.assertRaises(SharedInputError):cache.stage(record,p/'three.root')

    def test_failure_does_not_starve_independent_cards(self):
        with tempfile.TemporaryDirectory() as name:
            visited=[]
            def run(c):
                visited.append(c['id'])
                return dict(card_id=c['id'],status='FAILED' if c['id']=='b' else 'PASS')
            report=run_sequence([dict(id=x) for x in 'abc'],run,Path(name)/'report.json',{})
            self.assertEqual(visited,list('abc'));self.assertEqual(report['status'],'FAILED');self.assertEqual(report['completed_cards'],2)

    def test_shared_input_failure_stops_group(self):
        with tempfile.TemporaryDirectory() as name:
            visited=[]
            def run(c):visited.append(c['id']);return dict(card_id=c['id'],status='FAILED',fatal=True)
            report=run_sequence([dict(id=x) for x in 'abc'],run,Path(name)/'report.json',{})
            self.assertEqual(visited,['a']);self.assertEqual(report['status'],'FAILED')

    def test_pass_without_products_cannot_be_reused(self):
        with self.assertRaises(ValueError):
            validate_receipt(dict(status='PASS'),dict(id='a',card_sha256='x',producer='native'),0,dict(tag='t',inputs=[dict(entries=1)]),'a'*64)

if __name__=='__main__':unittest.main()
