#!/usr/bin/env python3
"""Checks for R4 input coverage, event caps, and queue separation."""
from pathlib import Path
import unittest
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from prepareRun3MC import shard_inputs, tracking_payload, submission, eos_url, parallel_dag
from run3_mc_worker import expected_events, settings
from manageRun3MC import parse_submission


class CampaignTests(unittest.TestCase):
    def test_eos_endpoint_matches_namespace(self):
        self.assertEqual(eos_url(Path('/eos/cms/store/group/phys_heavyions/condor_out')),
                         'root://eoscms.cern.ch//eos/cms/store/group/phys_heavyions/condor_out')
        self.assertTrue(eos_url(Path('/eos/user/j/jvelazqu/Foresting')).startswith(
            'root://eosuser.cern.ch/'))
        with self.assertRaises(ValueError):
            eos_url(Path('/tmp/outputs'))

    def test_all_cards_are_independent(self):
        dag = parallel_dag([dict(id='card_a', sample='OOMC'), dict(id='card_b', sample='ppMC')])
        self.assertEqual(dag.splitlines(), ['JOB J_card_a OOMC/card_a/jobs.sub',
                                           'JOB J_card_b ppMC/card_b/jobs.sub'])
        self.assertNotIn('PARENT', dag)

    def test_submission_count_and_ambiguous_response(self):
        self.assertEqual(parse_submission('123.0 - 123.499\n'), (123, 500))
        self.assertEqual(parse_submission('124.0\n'), (124, 1))
        for response in ('', '123.0 - 124.499', '123.1 - 123.9', 'ERROR'):
            with self.assertRaises(ValueError):
                parse_submission(response)

    def test_two_file_shards_cover_odd_inventory_once(self):
        inputs = [{'index': i} for i in range(333)]
        shards = shard_inputs(inputs, 2)
        self.assertEqual(len(shards), 167)
        self.assertEqual([x for shard in shards for x in shard], inputs)
        self.assertEqual(len(shards[-1]), 1)
        self.assertEqual([x for shard in shards[:1] + shards[1:] for x in shard], inputs)

    def test_event_limit_is_per_file_not_per_job(self):
        self.assertEqual(expected_events([30000, 7000], 10000), 17000)
        self.assertEqual(expected_events([30000, 7000], 0), 37000)

    def test_duplicate_physics_setting_is_rejected(self):
        with self.assertRaises(ValueError):
            settings('Run3JEC 1\nRun3JEC 0\n')

    def test_selection_specific_run3_tables(self):
        for selection in ('Nominal', 'Loose', 'Tight'):
            self.assertIn('OO2025/', tracking_payload('OOMC', selection))
            self.assertIn('pp2024/', tracking_payload('ppMC', selection))
            self.assertIn('_' + selection + '_', tracking_payload('OOMC', selection))
            self.assertIn('_' + selection + '_', tracking_payload('ppMC', selection))

    def test_submit_uses_frozen_payload_and_pilot_indices(self):
        config = dict(sample='OOMC', id='OO_MC_integrated_truthGuard5',
                      memory_mb=8000, disk_mb=12000)
        text = submission(config, Path('/afs/example/production'), 'a' * 64, 'pilot.tsv')
        self.assertIn('pilot.tsv', text)
        self.assertIn('OO_MC_integrated_truthGuard5 $(shard) ' + 'a' * 64, text)
        self.assertNotIn('getenv', text)
        self.assertIn('logs/jobs.$(ClusterId).log', text)


if __name__ == '__main__':
    unittest.main()
