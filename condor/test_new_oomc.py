"""Production guards for paired-card fidelity and strict cap accounting."""
import sys
from pathlib import Path
import unittest
from unittest.mock import Mock, patch
from types import SimpleNamespace
sys.path.insert(0,str(Path(__file__).resolve().parent))
from new_oomc_worker import (replace, validate_matched_jet_response,
                            validate_matched_response_values, validate_strict, verify_effective)

class NewOOMCGuards(unittest.TestCase):
    def check_caps(self,source,pool,per_file,expected,marks):
        text=f'OOClosureMaxSignalEvents 10000\nOOClosureMaxPoolEvents 100000\nMaxEventsPerFile {per_file}\n'
        with patch('new_oomc_worker.validate_root',return_value={}) as validator:
            validate_strict(Path('output.root'),text,source,pool)
        self.assertEqual(validator.call_args.kwargs,dict(expected_total=expected,expected_truncated=marks))

    def test_signal_and_pool_are_both_counted_as_truncation(self):
        self.check_caps(108000,120000,0,10000,2)

    def test_per_file_cap_can_further_limit_global_cap(self):
        self.check_caps(108000,120000,5000,5000,3)

    def test_source_or_pool_at_limit_is_not_truncated(self):
        self.check_caps(8000,100000,10000,8000,0)

    def test_pair_export_cannot_silently_change_selection(self):
        verify_effective('JetRadius 0.4\nRun3TrackSelection Nominal\n','JetRadius 0.4000\nRun3TrackSelection Nominal\n')
        with self.assertRaises(ValueError):
            verify_effective('Run3TrackSelection Nominal\n','Run3TrackSelection Loose\n')


class MatchedJetResponseGuards(unittest.TestCase):
    card = ('MatchJets 1\nFilledHistograms 67\nMcCorrelationType 0\n'
            'BackgroundMethods 0\nCentralityBinEdges -1 0 30 50 90 100\n')
    edges = [-1, 0, 30, 50, 90, 100]

    def validate(self, closure=12, inclusive=12, dimensions=7, edges=None, **kwargs):
        return validate_matched_response_values(self.card, closure, inclusive,
                                                dimensions, self.edges if edges is None else edges,
                                                **kwargs)

    def test_matched_response_counts_and_axes_are_retained(self):
        report = self.validate(require_nonempty=True)
        self.assertEqual(report['closure_entries'], 12)
        self.assertEqual(report['inclusive_jet_entries'], 12)
        self.assertEqual(report['centrality_edges'], self.edges)
        self.assertEqual(report['centrality_axis'], 3)
        self.assertFalse(report['empty_selected_jets'])
        integrated = replace(self.card, 'CentralityBinEdges', '-1 100')
        self.assertEqual(validate_matched_response_values(integrated, 12, 12, 7, [-1, 100])['status'], 'PASS')

    def test_original_empty_closure_bug_is_rejected(self):
        with self.assertRaisesRegex(ValueError, 'entries differ'):
            self.validate(closure=0)
        for key, value in [('MatchJets', 0), ('FilledHistograms', 3),
                           ('McCorrelationType', 1), ('BackgroundMethods', 4)]:
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                validate_matched_response_values(replace(self.card, key, value), 12, 12, 7, self.edges)
        with self.assertRaisesRegex(ValueError, 'strict mixing'):
            validate_matched_response_values(self.card+'OOClosurePilot 1\n', 12, 12, 7, self.edges)

    def test_empty_full_file_is_explicit_but_empty_smoke_is_rejected(self):
        report = self.validate(closure=0, inclusive=0)
        self.assertTrue(report['empty_selected_jets'])
        with self.assertRaisesRegex(ValueError, 'smoke sample'):
            self.validate(closure=0, inclusive=0, require_nonempty=True)

    def test_wrong_axes_and_invalid_entries_fail(self):
        for kwargs in ({'dimensions': 6}, {'edges': [-1, 100]},
                       {'edges': [-1, 0, 30, 60, 90, 100]},
                       {'closure': float('nan')}, {'inclusive': -1}, {'closure': 1.5}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                self.validate(**kwargs)

    def test_root_wrapper_reads_centrality_axis_and_closes_on_failure(self):
        axis = Mock()
        axis.GetNbins.return_value = len(self.edges) - 1
        axis.GetBinLowEdge.side_effect = lambda i: self.edges[i-1]
        closure = Mock()
        closure.GetEntries.return_value = 12
        closure.GetNdimensions.return_value = 7
        closure.GetAxis.return_value = axis
        inclusive = Mock()
        inclusive.GetEntries.return_value = 12
        handle = Mock()
        handle.IsZombie.return_value = False
        handle.TestBit.return_value = False
        handle.Get.side_effect = {'jetPtClosure': closure, 'inclusiveJet': inclusive}.get
        root = SimpleNamespace(TFile=SimpleNamespace(Open=Mock(return_value=handle), kRecovered=1))
        with patch.dict(sys.modules, ROOT=root):
            self.assertEqual(validate_matched_jet_response('out.root', self.card)['closure_entries'], 12)
            closure.GetAxis.assert_called_once_with(3)
            handle.Close.assert_called_once()
            closure.GetEntries.return_value = 0
            with self.assertRaisesRegex(ValueError, 'entries differ'):
                validate_matched_jet_response('out.root', self.card)
            self.assertEqual(handle.Close.call_count, 2)

if __name__=='__main__':unittest.main()
