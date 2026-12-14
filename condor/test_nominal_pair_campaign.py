#!/usr/bin/env python3
"""Exercise the new stage handoffs against the established scientific reducer."""
from pathlib import Path
import json
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'validation/run3Pairs'))
import batch_pairs as batch
import pair_counts as physics
from test_batch_pairs import BatchTest
import nominal_pair_worker as worker


class NominalPipelineTest(unittest.TestCase):
    def test_cli_dispatches_file_and_global_stages_with_correct_arguments(self):
        # The production failure occurred in main(), after the directly tested
        # stage functions had passed. Exercise that actual CLI boundary.
        import contextlib
        import io
        for stage, index in [('count', 0), ('train', -1), ('validate', 0), ('finalize', -1)]:
            with self.subTest(stage=stage), tempfile.TemporaryDirectory() as temporary:
                base = Path(temporary)
                campaign = {'source_files': 1}
                (base / 'campaign.json').write_text(json.dumps(campaign))
                work = base / 'work'
                with patch.object(worker, 'BASE', base), patch.object(worker, stage, autospec=True, return_value={}) as function, patch.object(sys, 'argv', ['worker', stage, str(index), '--work', str(work), '--local-only']), contextlib.redirect_stdout(io.StringIO()):
                    worker.main()
                args = [campaign, worker.digest(base / 'campaign.json')]
                if stage in ('count', 'validate'):
                    args.append(index)
                args.extend([work, work / 'products'])
                if stage == 'count':
                    args.append(0)
                function.assert_called_once_with(*args)
                self.assertEqual(json.loads((work / 'local_result.json').read_text())['status'], 'PASS')

    def test_shards_global_training_distributed_holdout_and_final_table(self):
        physics.configure_profile('historical')
        with tempfile.TemporaryDirectory(prefix='nominal-pair-pipeline-') as temporary:
            root = Path(temporary)
            original = root / 'original'
            original.mkdir()
            original_manifest, events = BatchTest().fixtures(original)
            old_tasks = batch.read_json(original_manifest)['tasks']
            tasks = []
            receipts = {}
            campaign = {'tag': 'synthetic', 'profile': 'historical', 'source_files': 3, 'source_events': 33,
                        'generator_weight_policy': 'synthetic test'}
            campaign_hash = 'test-bound-campaign'
            def artifact(path):
                return {'name': path.name, 'url': str(path), 'bytes': path.stat().st_size, 'sha256': worker.digest(path)}
            for index, old_task in enumerate(old_tasks):
                task = {**old_task, 'file_index': index}
                tasks.append(task)
                folder = root / 'source' / worker.prefix(index)
                folder.mkdir(parents=True)
                batch.train(Path(task['input']), folder / worker.prefix(index), original / f'ledger{index}.jsonl', task=task)
                receipts['count', index] = {'task': task, 'smoke_events': 0,
                    'artifacts': [artifact(p) for p in folder.iterdir()]}
            batch.write_json(root / 'tasks.json', {'tasks': tasks})
            def checked(c, h, stage, index, directory):
                self.assertEqual(c, campaign)
                self.assertEqual(h, campaign_hash)
                return receipts[stage, index]
            def fetch(url, target, checksum=None, size=None):
                target = Path(target)
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(url, target)
                if checksum is not None and worker.digest(target) != checksum:
                    raise ValueError('changed artifact')
                if size is not None and target.stat().st_size != size:
                    raise ValueError('changed size')
                return target
            def stage(name):
                folder = root / name
                folder.mkdir()
                products = folder / 'products'
                products.mkdir()
                return folder, products
            with patch.object(worker, 'BASE', root), patch.object(worker, 'checked_receipt', checked), patch.object(worker, 'fetch', fetch):
                folder, products = stage('global_train')
                trained_receipt = worker.train(campaign, campaign_hash, folder, products)
                self.assertEqual(trained_receipt['event_counts']['raw'], 33)
                receipts['train', -1] = {**trained_receipt, 'artifacts': [artifact(p) for p in products.iterdir()]}
                trained = batch.read_json(products / 'training.json.gz')
                direct = physics.run(events, min_pairs=10)
                for family in ['map', 'jet_independent_map']:
                    BatchTest().assert_numbers(batch.unrows(trained[family]), batch.unrows(direct[family]))
                for index in range(3):
                    folder, products = stage('validate' + str(index))
                    info = worker.validate(campaign, campaign_hash, index, folder, products)
                    receipts['validate', index] = {**info, 'artifacts': [artifact(p) for p in products.iterdir()]}
                folder, products = stage('final')
                info = worker.finalize(campaign, campaign_hash, folder, products)
                final = batch.read_json(products / 'candidate.json.gz')
                self.assertEqual(info['event_counts']['raw'], 33)
                self.assertTrue((products / 'trackPairEfficiencyCorrection_OO_Nominal.root').is_file())
                BatchTest().assert_numbers([r for r in direct['holdout_spectra'] if r['key'][0] == 'OO'], final['holdout_spectra'])
                # A changed remote holdout artifact must fail before validation.
                records = receipts['count', 0]['artifacts']
                row = next(r for r in records if r['name'].endswith('.holdout.jsonl.gz'))
                Path(row['url']).write_bytes(Path(row['url']).read_bytes() + b'changed')
                folder, products = stage('tampered_validation')
                with self.assertRaisesRegex(ValueError, 'changed artifact'):
                    worker.validate(campaign, campaign_hash, 0, folder, products)


if __name__ == '__main__':
    unittest.main()
