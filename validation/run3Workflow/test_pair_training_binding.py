"""Artifact identity and bounded extraction tests; no Python EEC calculations."""
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import tarfile
import tempfile
import unittest
MODULE=Path(__file__).with_name('audit_pair_training_binding.py')
spec=importlib.util.spec_from_file_location('pair_binding',MODULE);binding=importlib.util.module_from_spec(spec);spec.loader.exec_module(binding)
class TrainingBindingTests(unittest.TestCase):
 def test_checked_receipt_rejects_change(self):
  with tempfile.TemporaryDirectory() as tmp:
   p=Path(tmp)/'receipt.json';p.write_text('{"status":"recorded"}')
   self.assertEqual(binding.read_checked(p,binding.digest(p))['status'],'recorded')
   with self.assertRaises(ValueError):binding.read_checked(p,'0'*64)
 def test_endpoint_scope(self):
  good='root://eoscms.cern.ch//eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/exact/result.tar.gz'
  self.assertTrue(str(binding.mounted_path(good)).endswith('exact/result.tar.gz'))
  for url in [good.replace('eoscms','other'),good+'?token=ignored',good.replace('/jvelazqu/','/another_user/'),good.replace('/exact/','/../')]:
   with self.assertRaises(ValueError):binding.mounted_path(url)
 def test_exact_member_no_links_or_traversal(self):
  with tempfile.TemporaryDirectory() as tmp:
   p=Path(tmp);archive=p/'artifact.tar.gz'
   with tarfile.open(archive,'w:gz') as tar:
    info=tarfile.TarInfo('products/tasks.json');data=b'{"tasks":[]}';info.size=len(data);tar.addfile(info,io.BytesIO(data))
    link=tarfile.TarInfo('products/link');link.type=tarfile.SYMTYPE;link.linkname='/etc/passwd';tar.addfile(link)
   binding.member(archive,'products/tasks.json',p/'tasks.json');self.assertEqual((p/'tasks.json').read_bytes(),data)
   with self.assertRaises(ValueError):binding.member(archive,'products/link',p/'link')
   with self.assertRaises(KeyError):binding.member(archive,'../tasks.json',p/'outside')
if __name__=='__main__':unittest.main()
