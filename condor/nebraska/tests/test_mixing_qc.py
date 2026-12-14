"""Operational regression tests; generated fixtures only, no forest access."""
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import check_mixing_pilot as qc
from payload_contract import canonical


class PilotChecks(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='eec-qc-test-')
        self.addCleanup(self.tmp.cleanup)
        self.work = Path(self.tmp.name)
        self.card = ('DataType 9\nBackgroundMethods 6\nMixingMaxWideningStep 2\n'
                     'MixingFileList mixingFileList/test.txt\n'
                     'MixingLookupTable mixingFileList/test.txt.lookup.tsv\n')
        (self.work/'card.input').write_text(self.card)
        (self.work/'payload-contract.json').write_text(json.dumps(dict(data_type=9,background_methods=6)))
        self.log = self.work/'analysis.txt'
        self.text = ('EECAnalyzer: Loaded prebuilt mixing lookup table mixingFileList/test.txt.lookup.tsv '
                     '(10 donor events across 2 files; 0 donor ROOT files opened at startup).\n'
                     'MixingLookup summary: requests=5 matched=4 widened=1 maxWideningStep=1 '
                     'failed=1 skippedUnmatchedJets=1 duplicatePhysicalSkipped=0\n')
        self.log.write_text(self.text)

    def run_check(self):
        result = {}
        with patch.object(qc,'urls',return_value=['donor']), patch.object(qc,'audit_lookup',return_value={
            'rows':10,'files':2,'signal_ids_checked':1000,'signal_donor_overlap_rows':1}):
            qc.check(self.work,self.log,result)
        return result

    def test_pass_records_losses_and_overlap(self):
        result=self.run_check()
        self.assertEqual(result['status'],'PASS')
        self.assertEqual(result['failure_ratio'],0.2)
        self.assertEqual(result['lookup_audit']['signal_donor_overlap_rows'],1)

    def test_invalid_logs_fail(self):
        variants = [
            self.text.replace('matched=4','matched=0'),
            self.text.replace('requests=5','requests=0'),
            self.text.replace('maxWideningStep=1','maxWideningStep=3'),
            self.text.replace('skippedUnmatchedJets=1','skippedUnmatchedJets=0'),
            self.text.replace('widened=1','widened=5'),
            self.text.replace('10 donor events','11 donor events'),
            self.text.replace('mixing lookup table mixingFileList/test.txt.lookup.tsv','mixing lookup table wrong.tsv'),
            self.text + 'falling back to single-handle metadata scan\n',
            self.text + self.text,
            self.text.splitlines()[0]+'\n',
        ]
        for text in variants:
            with self.subTest(text=text):
                self.log.write_text(text)
                with self.assertRaises(ValueError): self.run_check()

    def test_contract_mismatch(self):
        (self.work/'payload-contract.json').write_text('{"data_type":11,"background_methods":6}')
        with self.assertRaises(ValueError): self.run_check()

    def test_nonmixing_card(self):
        (self.work/'card.input').write_text('DataType 9\nBackgroundMethods 0\n')
        (self.work/'payload-contract.json').write_text('{"data_type":9,"background_methods":0}')
        self.assertEqual(self.run_check()['status'],'NOT_REQUESTED')

    def test_oo_and_pp_paths(self):
        for name in ['L1_object_data_1.root','HiForestMiniAOD_1.root']:
            path='/store/user/test/'+name
            self.assertEqual(canonical('root://xrootd-local.unl.edu:1094/'+path),path)
        for url in ['root://wrong//store/user/test/HiForestMiniAOD_1.root',
                    'root://xrootd-local.unl.edu//store/user/../test/HiForestMiniAOD_1.root']:
            with self.assertRaises(ValueError): canonical(url)


if __name__=='__main__': unittest.main()
