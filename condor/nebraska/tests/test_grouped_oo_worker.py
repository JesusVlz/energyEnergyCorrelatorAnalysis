"""Synthetic local worker fixtures: no ROOT, forests, scheduler or credentials."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import tarfile
import tempfile
import types
import unittest
from unittest.mock import patch

sys.dont_write_bytecode = True
WORKER_PATH = Path(__file__).resolve().parents[1] / 'grouped_oo_worker_v2.py'
SPEC = importlib.util.spec_from_file_location('grouped_oo_empty_test_worker', WORKER_PATH)
worker = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(worker)
TREES = ['hiEvtAnalyzer/HiTree', 'akCs4PFJetAnalyzer/t', 'PbPbTracks/trackTree',
         'hltanalysis/HltTree', 'skimanalysis/HltTree']


def probe_text(entries):
    if entries:
        return ''.join(f'READ_ONE_ENTRY {tree} entries={entries}\n' for tree in TREES) + \
            f'SIGNAL_IDENTITIES_EXPORTED count={entries}\n'
    return ''.join(f'EMPTY_TREE_SCHEMA_OK {tree} entries=0\n' for tree in TREES) + \
        'EMPTY_FOREST_SCHEMA_VERIFIED\nSIGNAL_IDENTITIES_EXPORTED count=0\n'


class GroupedEmptyWorkerTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix='oo-empty-worker-',
                                                    dir=os.environ.get('EEC_TEST_TMPDIR'))
        self.addCleanup(self.temporary.cleanup)
        self.base = Path(self.temporary.name)
        self.old_path = sys.path[:]
        self.addCleanup(lambda: sys.path.__setitem__(slice(None), self.old_path))

    def execute_fixture(self, entries, bad_probe=None, zero_ids=False, stray_root=False):
        fixture = self.base / 'fixture'
        fixture.mkdir()
        urls = ['root://xrootd-local.unl.edu:1094//store/user/test/HiForest/'
                f'OO2025/DATA/IonPhysics1/production/0000/L1_object_data_{i}.root'
                for i in range(len(entries))]
        inputs = '\n'.join(urls) + '\n'
        (self.base / 'inputs.txt').write_text(inputs)
        (fixture / 'inputs.txt').write_text(inputs)
        pair = 'trackCorrectionTables/OO2025/pair/nominal.root'
        (fixture / pair).parent.mkdir(parents=True)
        (fixture / pair).write_bytes(b'frozen-pair-fixture')
        pair_sha = worker.digest(fixture / pair)
        card = dict(DataType='9', McCorrelationType='0', MinJetPtCut='40', MaxJetPtCut='200',
                    JetPtBinEdgesEEC='40 80 120 160 200', FirstUnfoldedJetPtBin='0',
                    LastUnfoldedJetPtBin='3', MinPairTrackPt='2', MaxEventsPerFile='0',
                    DisableTrackPairEfficiencyCorrection='0', Run3TrackSelection='Nominal',
                    Run3TrackPairCorrectionFile=pair, BackgroundMethods='6')
        (fixture / 'card.input').write_text(''.join(key + ' ' + value + '\n' for key, value in card.items()))
        (fixture / 'payload-contract.json').write_text(json.dumps(
            dict(data_type=9, background_methods=6, sha256={pair: pair_sha})))
        members = ['inputs.txt', pair, 'card.input', 'payload-contract.json']
        (fixture / 'SHA256SUMS').write_text(''.join(
            f'{worker.digest(fixture / name)}  {name}\n' for name in members))
        with tarfile.open(self.base / 'payload.tar.gz', 'w:gz') as archive:
            archive.add(fixture, arcname='analysis')
        config = dict(schema_version=1, campaign='empty_guard_test', expected_files=len(entries),
                      payload_file='payload.tar.gz', payload_sha256=worker.digest(self.base / 'payload.tar.gz'),
                      inputs_sha256=worker.digest(self.base / 'inputs.txt'), pair_path=pair,
                      pair_sha256=pair_sha, analysis_timeout_seconds=10800)
        (self.base / 'grouped-config.json').write_text(json.dumps(config))
        args = types.SimpleNamespace(campaign='empty_guard_test', attempt='42.0',
                                     config_sha256=worker.digest(self.base / 'grouped-config.json'))
        contract = types.ModuleType('payload_contract')
        contract.card_values = lambda path: dict(line.split(None, 1) for line in path.read_text().splitlines())
        contract.urls = lambda path: path.read_text().splitlines()
        calls = []
        with patch.object(worker.Path, 'cwd', return_value=self.base):
            instance = worker.Worker(args)

        def runtime(name, arguments, timeout, log):
            calls.append(name)
            log.write_text('fixture runtime\n')
            if name.startswith('probe_'):
                index = int(name.split('_')[1])
                text = probe_text(entries[index])
                if bad_probe and index == 0:
                    if bad_probe == 'open_failure':
                        raise RuntimeError('probe failed: corrupt or unreadable forest')
                    if bad_probe == 'missing_tree':
                        text = text.replace('EMPTY_TREE_SCHEMA_OK hltanalysis/HltTree entries=0\n', '')
                    elif bad_probe == 'missing_schema_proof':
                        text = text.replace('EMPTY_FOREST_SCHEMA_VERIFIED\n', '')
                    elif bad_probe == 'inconsistent_counts':
                        text = text.replace('entries=0', 'entries=1', 1)
                log.write_text(text)
                ids = '# run\tlumi\tevent\n' + ''.join(
                    f'1 1 {index * 100 + entry}\n' for entry in range(entries[index]))
                if zero_ids and index == 0:
                    ids += '1 1 999\n'
                (instance.analysis / 'signal_ids.tsv').write_text(ids)
                if stray_root:
                    (instance.analysis / 'histograms.partial.root').write_text('unexpected fixture output')
            elif name == 'analysis':
                self.assertEqual(instance.env['EEC_DIRECT_FOREST_ENTRIES'], str(sum(entries)))
                (instance.analysis / 'histograms.partial.root').write_bytes(b'positive-output-fixture')
            elif name == 'mixing_histograms':
                (instance.analysis / 'mixing-histograms.json').write_text('{"status":"PASS"}')
            elif name == 'output_qc':
                (instance.results / 'output-qc.json').write_text('{"status":"PASS"}')

        def run(name, command, timeout, log, cwd=None):
            calls.append(name)
            log.write_text('strict QC fixture\n')
            (instance.results / 'mixing-qc.json').write_text('{"status":"PASS"}')

        code = 1
        error = None
        with patch.object(worker, 'site_gate', return_value=dict(site='T2_US_Nebraska', source='test-fixture')), \
                patch.dict(sys.modules, {'payload_contract': contract}), \
                patch.object(instance, 'runtime', side_effect=runtime), \
                patch.object(instance, 'run', side_effect=run):
            try:
                code = instance.execute()
            except (ValueError, RuntimeError) as caught:
                error = caught
            finally:
                instance.finish(code)
        return instance, code, error, calls

    def test_all_empty_finishes_zero_with_bound_coverage_and_no_analyzer(self):
        instance, code, error, calls = self.execute_fixture([0, 0])
        self.assertIsNone(error)
        self.assertEqual(code, 0)
        self.assertEqual(calls, ['runtime', 'probe_0', 'probe_1'])
        status = json.loads((instance.results / 'status.json').read_text())
        self.assertEqual(status['status'], 'VERIFIED_EMPTY_INPUT_COVERAGE')
        self.assertEqual(status['stage'], status['status'])
        self.assertEqual(status['exit_code'], 0)
        self.assertFalse(status['ordinary_eec_success'])
        self.assertFalse(status['analyzer_invoked'])
        self.assertFalse(status['histogram_output'])
        path = instance.results / status['coverage_artifact']
        self.assertEqual(status['coverage_sha256'], worker.digest(path))
        coverage = json.loads(path.read_text())
        self.assertEqual(coverage['expected_files'], coverage['verified_empty_files'])
        self.assertEqual(coverage['verified_empty_files'], 2)
        self.assertEqual(coverage['total_entries'], coverage['unique_physical_ids'])
        self.assertEqual(coverage['total_entries'], 0)
        self.assertEqual(coverage['inputs_sha256'], worker.digest(instance.results / 'inputs.txt'))
        self.assertEqual(coverage['config_sha256'], worker.digest(instance.results / 'grouped-config.json'))
        self.assertEqual(coverage['probe_summary_sha256'], worker.digest(instance.results / 'probe-summary.json'))
        self.assertEqual(coverage['site_evidence']['site'], 'T2_US_Nebraska')
        self.assertTrue(all(record['empty_schema_verified'] for record in coverage['files']))
        manifest = json.loads((instance.results / 'manifest.json').read_text())
        self.assertEqual(manifest['status']['status'], status['status'])
        self.assertEqual(manifest['artifacts'][path.name]['sha256'], worker.digest(path))
        self.assertFalse((instance.results / 'histograms.root').exists())
        self.assertFalse((instance.analysis / 'histograms.partial.root').exists())

    def test_single_empty_tail_can_finish_without_physics_output(self):
        instance, code, error, calls = self.execute_fixture([0])
        self.assertIsNone(error)
        self.assertEqual(code, 0)
        self.assertEqual(calls, ['runtime', 'probe_0'])
        self.assertEqual(instance.status['verified_empty_files'], 1)
        self.assertFalse((instance.results / 'histograms.root').exists())

    def test_mixed_empty_and_positive_preserves_analysis_and_all_strict_qc(self):
        instance, code, error, calls = self.execute_fixture([0, 2])
        self.assertIsNone(error)
        self.assertEqual(code, 0)
        self.assertEqual(instance.status['status'], 'SUCCESS')
        self.assertEqual(calls, ['runtime', 'probe_0', 'probe_1', 'analysis', 'mixing_qc',
                                 'output_probe', 'mixing_histograms', 'output_qc'])
        self.assertEqual(instance.provenance['synchronized_empty_files'], 1)
        self.assertTrue((instance.results / 'histograms.root').is_file())
        self.assertFalse((instance.results / 'empty-input-coverage.json').exists())

    def test_incomplete_empty_schema_proof_still_fails(self):
        instance, code, error, calls = self.execute_fixture([0], bad_probe='missing_tree')
        self.assertIsInstance(error, ValueError)
        self.assertEqual(code, 1)
        self.assertEqual(instance.status['status'], 'FAIL')
        self.assertNotIn('analysis', calls)
        self.assertFalse((instance.results / 'empty-input-coverage.json').exists())

    def test_missing_schema_marker_still_fails(self):
        instance, code, error, calls = self.execute_fixture([0], bad_probe='missing_schema_proof')
        self.assertIsInstance(error, ValueError)
        self.assertEqual(code, 1)
        self.assertNotIn('analysis', calls)
        self.assertFalse((instance.results / 'empty-input-coverage.json').exists())

    def test_inconsistent_zero_tree_counts_still_fail(self):
        instance, code, error, calls = self.execute_fixture([0], bad_probe='inconsistent_counts')
        self.assertIsInstance(error, ValueError)
        self.assertEqual(code, 1)
        self.assertNotIn('analysis', calls)
        self.assertFalse((instance.results / 'empty-input-coverage.json').exists())

    def test_corrupt_forest_probe_still_fails(self):
        instance, code, error, calls = self.execute_fixture([0], bad_probe='open_failure')
        self.assertIsInstance(error, RuntimeError)
        self.assertEqual(code, 1)
        self.assertEqual(instance.status['status'], 'FAIL')
        self.assertNotIn('analysis', calls)
        self.assertFalse((instance.results / 'empty-input-coverage.json').exists())

    def test_empty_probe_with_nonempty_identity_export_still_fails(self):
        instance, code, error, calls = self.execute_fixture([0], zero_ids=True)
        self.assertIsInstance(error, ValueError)
        self.assertEqual(code, 1)
        self.assertNotIn('analysis', calls)
        self.assertFalse((instance.results / 'empty-input-coverage.json').exists())

    def test_empty_completion_rejects_unexpected_physics_output(self):
        instance, code, error, calls = self.execute_fixture([0], stray_root=True)
        self.assertIsInstance(error, ValueError)
        self.assertEqual(code, 1)
        self.assertNotIn('analysis', calls)
        self.assertFalse((instance.results / 'empty-input-coverage.json').exists())


if __name__ == '__main__':
    unittest.main()
