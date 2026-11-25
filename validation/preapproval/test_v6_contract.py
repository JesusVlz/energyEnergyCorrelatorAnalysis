"""Submission-contract regressions; no event loops or physics estimates."""
import sys
import tempfile
import unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'cards'))
from build_r4_catalog import validate, parse
from preapproval_v6 import expanded, EDGES

BASELINE=Path('/afs/cern.ch/user/j/jvelazqu/condor/production/manifest.json')
class Contract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _,cls.rows=expanded(BASELINE)
    def test_full_family_population(self):
        from collections import Counter
        self.assertEqual(Counter(r['family'] for r in self.rows),dict(G0=3,Q0=3,U0=3,B1=2,V0=9,V1=9,V2=9,F0=9,F1=9,P0=6,P1=6))
    def test_family_semantics_and_caps(self):
        expected={'G0':(3,31,0),'Q0':(0,3,1),'U0':(1,147,0),'B1':(1,31,0),'P0':(0,23,1),'P1':(1,23,1),'V0':(0,23,1),'V1':(1,23,1),'V2':(0,23,1),'F0':(0,31,0),'F1':(0,31,0)}
        for row in self.rows:
            c=parse(row['text']); p=parse(row['pilot_text'])
            self.assertEqual(tuple(int(c[k]) for k in ('McCorrelationType','FilledHistograms','SkipCovarianceMatrix')),expected[row['family']])
            self.assertEqual(c['JetPtBinEdgesEEC'],EDGES)
            self.assertEqual(c['MaxEventsPerFile'],'0'); self.assertEqual(p['MaxEventsPerFile'],'1000')
            self.assertEqual({k:v for k,v in c.items() if k!='MaxEventsPerFile'},{k:v for k,v in p.items() if k!='MaxEventsPerFile'})
            self.assertEqual(c['MatchJets'],'0')
            if row['system']=='pp':
                self.assertEqual(c['Run3UsePpL1FastJet'],'0');self.assertEqual(c['BackgroundMethods'],'0');self.assertNotIn('MixingFileList',c)
            if row['family'] in ('F1','V2'): self.assertTrue(row['card'].endswith('.input.in'))
    def test_reject_wrong_modes_edges_and_pp_background(self):
        for row,key,value in [(next(r for r in self.rows if r['family']=='U0'),'McCorrelationType','3'),(self.rows[0],'JetPtBinEdgesEEC','5 10 20 40 80 120 160 200 300 500 5020'),(next(r for r in self.rows if r['system']=='pp'),'Run3UsePpL1FastJet','1')]:
            c=parse(row['text']);c[key]=value
            with self.assertRaises(ValueError):validate(c,'preapproval-v6')
    def test_pp_jet_id_off_is_explicit_and_does_not_change_oo(self):
        _, rows=expanded(BASELINE,pp_jet_id_off=True)
        for before,after in zip(self.rows,rows):
            a=parse(before['text']); b=parse(after['text'])
            if before['system']=='OO':
                self.assertEqual(before,after)
            else:
                self.assertEqual(a['Run3JetID'],'1');self.assertEqual(b['Run3JetID'],'0')
                self.assertTrue(after['id'].endswith('_noJetID'))
                for key in ('ApplyJetVeto','Run3JEC','Run3UsePpL1FastJet','MinMaxTrackPtFraction','MaxMaxTrackPtFraction'):
                    self.assertEqual(a[key],b[key])
                self.assertNotEqual(before['card_sha256'],after['card_sha256'])
                self.assertEqual(parse(after['pilot_text'])['Run3JetID'],'0')
    def test_card_has_real_pair_export_contract(self):
        for row in self.rows:
            if row['family'] in ('P0','P1'):
                c=parse(row['text']);self.assertIn('PairExportFile',c);self.assertEqual(c['PairExportNamespace'],row['namespace']);self.assertEqual(c['MaxJetPtCut'],'5020')
if __name__=='__main__':unittest.main()
