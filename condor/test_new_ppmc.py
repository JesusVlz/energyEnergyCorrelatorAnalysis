"""Guard the pp-only low-pT execution and complete retry checkpoints."""
import copy
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from new_ppmc_worker import replace, validate_pp_config, validate_previous_receipt, verify_effective

REPO = Path(__file__).resolve().parents[1]


class NewPPMCGuards(unittest.TestCase):
    def setUp(self):
        self.manifest = {'system': 'pp', 'profile': 'preapproval-v6'}
        self.config = {'id': 'reco', 'paired_card': 'gen', 'producer': 'native',
                       'donors': [], 'mixing_list': None}
        self.card = (REPO / 'cards/R4/pp/pairs/pp_Nominal_RecoReco.input').read_text()

    def test_low_pt_export_cannot_revert_to_historical_scope(self):
        validate_pp_config(self.manifest, self.config, self.card)
        for setting, value in [('MinJetPtCut', 40), ('JetPtBinEdgesEEC', '40 80 120 160'),
                               ('FirstUnfoldedJetPtBin', 4), ('DataType', 11), ('Run3UsePpL1FastJet', 1)]:
            with self.subTest(setting=setting), self.assertRaises(ValueError):
                validate_pp_config(self.manifest, self.config, replace(self.card, setting, value))
        with self.assertRaises(ValueError):
            validate_pp_config({**self.manifest, 'profile': 'historical'}, self.config, self.card)

    def test_pp_cannot_stage_mixing_even_with_background_disabled(self):
        cases = [({**self.config, 'donors': [{'url': 'root://pool/input.root'}]}, self.card),
                 ({**self.config, 'mixing_list': 'pool.txt'}, self.card),
                 (self.config, self.card + '\nMixingFileList pool.txt\n'),
                 (self.config, replace(self.card, 'BackgroundMethods', 4)),
                 (self.config, self.card + '\nOOClosurePilot 1\n')]
        for config, text in cases:
            with self.subTest(config=config), self.assertRaises(ValueError):
                validate_pp_config(self.manifest, config, text)
        validate_pp_config(self.manifest, self.config, replace(self.card, 'BackgroundMethods', 3))

    def test_guard_sensitivity_and_matched_jet_diagnostics_are_retained(self):
        for relative in ('response/ppRef_MC_inclusive_truthGuard10.input',
                         'jet-qa/ppRef_MC_inclusive_jetResponse_matchedJets.input',
                         'tracking-closure/ppRef_MC_Tight_RecoReco_preliminaryPairOn.input'):
            validate_pp_config(self.manifest, self.config, (REPO/'cards/R4/pp'/relative).read_text())
        with self.assertRaises(ValueError):
            verify_effective(self.card, replace(self.card, 'Run3TrackSelection', 'Loose'))

    def test_retry_rejects_incomplete_pair_or_fold_products(self):
        config = {**self.config, 'producer': 'pairs'}
        good = dict(status='PASS', job_sha256='identity', smoke_events=0, source_entries=12,
                    runtime_manifest_sha256='manifest',
                    artifacts=[{'name': name} for name in ('artifacts.tar.gz', 'pairs.native__reco.root', 'pairs.native__gen.root')],
                    validation=[dict(card_id=key, coverage={'processed_events': 12}, contract={'mode': mode})
                                for mode, key in enumerate(('reco', 'gen'))])
        validate_previous_receipt(good, config, {'entries': 12}, 'identity', 'manifest')
        for key, value in [('artifacts', good['artifacts'][:-1]), ('validation', good['validation'][:-1]),
                           ('runtime_manifest_sha256', 'changed'), ('smoke_events', 100)]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                validate_previous_receipt({**good, key: value}, config, {'entries': 12}, 'identity', 'manifest')
        folded = copy.deepcopy(good)
        folded['artifacts'] = [{'name': name} for name in ('artifacts.tar.gz', 'A.root', 'B.root')]
        folded['validation'] = [dict(fold=label, coverage={'processed_events': 6}, contract={'mode': 1}) for label in ('A', 'B')]
        config['producer'] = 'folded'
        validate_previous_receipt(folded, config, {'entries': 12}, 'identity', 'manifest')
        folded['validation'][1]['fold'] = 'A'
        with self.assertRaises(ValueError):
            validate_previous_receipt(folded, config, {'entries': 12}, 'identity', 'manifest')


if __name__ == '__main__':
    unittest.main()
