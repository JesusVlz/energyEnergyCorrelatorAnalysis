#!/usr/bin/env python3
"""Check future OO factory handling of proven zero-event groups without ROOT."""
import importlib.util
import io
import json
import os
from contextlib import redirect_stdout
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch


REPOSITORY = Path(__file__).resolve().parent.parent
NEBRASKA = REPOSITORY / 'condor/nebraska'
WRAPPERS = ['run_oo_ion0_recovery_v3.py', 'run_oo_ion1_campaign_v2.py',
            'run_oo_ion2_campaign_v2.py', 'run_oo_ion3_campaign_v2.py']
TREES = ['hiEvtAnalyzer/HiTree', 'akCs4PFJetAnalyzer/t', 'PbPbTracks/trackTree',
         'hltanalysis/HltTree', 'skimanalysis/HltTree']


def load(name):
    spec = importlib.util.spec_from_file_location(name.replace('.', '_'), NEBRASKA / name)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + '\n')


class EmptyFixture:
    def __init__(self, wrapper, results, selected, config_path=None):
        self.wrapper, self.results, self.selected = wrapper, results, selected
        self.campaign, self.attempt = 'test_oo_empty', '123.4'
        results.mkdir()
        (results / 'inputs.txt').write_text('\n'.join(selected) + '\n')
        self.config = dict(campaign=self.campaign, expected_files=len(selected),
                           inputs_sha256=wrapper.digest(results / 'inputs.txt'), pair_sha256='a' * 64)
        if config_path is None:
            write_json(results / 'grouped-config.json', self.config)
        else:
            (results / 'grouped-config.json').write_bytes(config_path.read_bytes())
            self.config = json.loads(config_path.read_text())
        self.config_sha = wrapper.digest(results / 'grouped-config.json')
        self.site = dict(site='T2_US_Nebraska', source='_CONDOR_MACHINE_AD.GLIDEIN_CMSSite')
        write_json(results / 'site-evidence.json', self.site)
        (results / 'signal_ids.tsv').write_text('# run\tlumi\tevent\n')
        self.records = []
        for i, url in enumerate(selected):
            directory = results / 'probes' / ('%02d' % i)
            directory.mkdir(parents=True)
            (directory / 'probe.txt').write_text(
                ''.join('EMPTY_TREE_SCHEMA_OK ' + tree + ' entries=0\n' for tree in TREES)
                + 'EMPTY_FOREST_SCHEMA_VERIFIED\nSIGNAL_IDENTITIES_EXPORTED count=0\n')
            (directory / 'signal_ids.tsv').write_text('# run\tlumi\tevent\n')
            self.records.append(dict(index=i, url=url, forest_entries=0, empty_schema_verified=True,
                probe_classification='SYNCHRONIZED_EMPTY_SCHEMA_VERIFIED',
                probe_log_sha256=wrapper.digest(directory / 'probe.txt'),
                signal_ids_sha256=wrapper.digest(directory / 'signal_ids.tsv')))
        self.coverage = dict(status='VERIFIED_EMPTY_INPUT_COVERAGE', campaign=self.campaign,
            attempt=self.attempt, expected_files=len(selected), verified_empty_files=len(selected),
            total_entries=0, unique_physical_ids=0, analyzer_invoked=False, ordinary_eec_success=False,
            histogram_output=False, inputs_sha256=self.config['inputs_sha256'], config_sha256=self.config_sha,
            pair_sha256=self.config['pair_sha256'], worker_sha256=wrapper.WORKER_SHA256,
            site_evidence=self.site, files=self.records)
        self.state = dict(status='VERIFIED_EMPTY_INPUT_COVERAGE', stage='VERIFIED_EMPTY_INPUT_COVERAGE',
            exit_code=0, campaign=self.campaign, attempt=self.attempt, config_sha256=self.config_sha,
            verified_empty_files=len(selected), total_forest_entries=0, analyzer_invoked=False,
            ordinary_eec_success=False, histogram_output=False, coverage_artifact='empty-input-coverage.json')
        self.seal()

    def seal(self):
        results, digest = self.results, self.wrapper.digest
        write_json(results / 'probe-summary.json', dict(status='PASS', completed_files=len(self.selected),
            total_entries=0, unique_physical_ids=0, files=self.records))
        self.coverage['probe_summary_sha256'] = digest(results / 'probe-summary.json')
        write_json(results / 'empty-input-coverage.json', self.coverage)
        self.state['coverage_sha256'] = digest(results / 'empty-input-coverage.json')
        write_json(results / 'status.json', self.state)
        artifacts = {str(path.relative_to(results)):dict(bytes=path.stat().st_size, sha256=digest(path))
                     for path in results.rglob('*') if path.is_file() and path.name != 'manifest.json'}
        write_json(results / 'manifest.json', dict(status=self.state,
            provenance=dict(worker_sha256=self.wrapper.WORKER_SHA256,
                            config_verified_sha256=self.config_sha, config=self.config), artifacts=artifacts))

    def verify(self, worker):
        return self.wrapper.verified_empty_coverage(self.results, self.state, self.campaign,
            self.attempt, self.config_sha, self.selected, worker)


class EmptyCoverageTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.worker = load('grouped_oo_worker_v2.py')
        cls.wrappers = [load(name) for name in WRAPPERS]

    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory(prefix='eec-oo-empty-test-',
                                                  dir=os.environ.get('EEC_TEST_TMPDIR'))
        self.base = Path(self.scratch.name)

    def tearDown(self):
        self.scratch.cleanup()

    def selected(self, stream, count):
        return ['root://xrootd-local.unl.edu:1094//store/user/test/HiForest/OO2025/DATA/'
                'IonPhysics%d/test/0000/L1_object_data_%d.root' % (stream, i + 1) for i in range(count)]

    def fixture(self):
        return EmptyFixture(self.wrappers[1], self.base / 'results', self.selected(1, 10))

    def test_complete_zero_proof_needs_no_root(self):
        fixture = self.fixture()
        self.assertEqual(fixture.verify(self.worker)['total_entries'], 0)

    def test_checksum_tampering_is_rejected(self):
        fixture = self.fixture()
        (fixture.results / 'probes/00/probe.txt').write_text('corrupt\n')
        with self.assertRaises(ValueError): fixture.verify(self.worker)

    def test_manifest_artifact_alteration_is_rejected(self):
        fixture = self.fixture()
        path = fixture.results / 'manifest.json'
        manifest = json.loads(path.read_text())
        manifest['artifacts']['empty-input-coverage.json']['sha256'] = 'f' * 64
        write_json(path, manifest)
        with self.assertRaises(ValueError): fixture.verify(self.worker)

    def test_incomplete_native_schema_rejected_even_with_consistent_hashes(self):
        fixture = self.fixture()
        path = fixture.results / 'probes/00/probe.txt'
        path.write_text(path.read_text().replace('EMPTY_TREE_SCHEMA_OK hltanalysis/HltTree entries=0\n', ''))
        fixture.records[0]['probe_log_sha256'] = fixture.wrapper.digest(path)
        fixture.seal()
        with self.assertRaises(ValueError): fixture.verify(self.worker)

    def test_nonempty_identity_export_is_rejected(self):
        fixture = self.fixture()
        (fixture.results / 'signal_ids.tsv').write_text('1\t2\t3\n')
        fixture.seal()
        with self.assertRaises(ValueError): fixture.verify(self.worker)

    def test_wrong_input_mapping_is_rejected(self):
        fixture = self.fixture()
        fixture.records[0]['url'] = self.selected(2, 1)[0]
        fixture.seal()
        with self.assertRaises(ValueError): fixture.verify(self.worker)

    def test_unexpected_root_is_rejected(self):
        fixture = self.fixture()
        (fixture.results / 'histograms.root').write_bytes(b'not accepted physics output')
        fixture.seal()
        with self.assertRaises(ValueError): fixture.verify(self.worker)

    def run_factory(self, wrapper, stream, outcome):
        base = self.base / ('factory_' + str(stream))
        base.mkdir()
        selected = self.selected(stream, 2)
        (base / 'campaign-inputs.txt').write_text('\n'.join(selected) + '\n')
        (base / 'payload.tar.gz').write_bytes(b'fake payload; extraction is mocked')
        template = dict(schema_version=1, campaign='test_oo_empty', payload_file='payload.tar.gz',
                        payload_sha256=wrapper.digest(base / 'payload.tar.gz'), pair_sha256='a' * 64)
        write_json(base / 'grouped-config.template.json', template)
        proof_worker = SimpleNamespace(site_gate=lambda _:dict(site='T2_US_Nebraska'),
                                     parse_forest_probe=self.worker.parse_forest_probe)

        def derive(_base, child, inputs, _worker):
            manifest = child / 'payload-files.sha256'
            manifest.write_text('test-only mock manifest\n')
            return dict(effective_payload_sha256='b' * 64,
                        selected_inputs_sha256=wrapper.digest(base / 'campaign-inputs.txt')), manifest

        def execute_worker(_command, cwd, **_kwargs):
            results = cwd / 'results'
            if outcome == 'empty':
                EmptyFixture(wrapper, results, selected, cwd / 'grouped-config.json')
            else:
                results.mkdir()
                write_json(results / 'status.json', dict(status='SUCCESS', exit_code=0))
                write_json(results / 'manifest.json', {})
                if outcome != 'missing_root':
                    (results / 'histograms.root').write_bytes(b'mocked native-validated ROOT output')
                    inside = [1 if outcome == 'unsupported_weight' else 0, 1, 0, 0, 0]
                    write_json(results / 'output-qc.json', dict(status='PASS', lookup_kind_order=
                        ['underflow_unknown', 'jet', 'inclusive_fallback', 'explicit_inclusive', 'overflow_unknown'],
                        lookup_kind_eec_weight_intersecting_dr_0p008_0p4=inside,
                        lookup_kind_eec_weight_all=inside))
            return SimpleNamespace(returncode=0)

        with patch.object(wrapper, 'verify_bundle'), patch.object(wrapper, 'load_worker', return_value=proof_worker), \
             patch.object(wrapper, 'derive_payload', side_effect=derive), \
             patch.object(wrapper.subprocess, 'run', side_effect=execute_worker), redirect_stdout(io.StringIO()):
            code = wrapper.execute(base, 'test_oo_empty', '123.4', 0, 'c' * 64)
        return code, json.loads((base / 'results_0/factory-execution.json').read_text())

    def test_all_four_factories_complete_empty_tail_groups_without_root_qc(self):
        for stream, wrapper in enumerate(self.wrappers):
            with self.subTest(stream=stream):
                code, report = self.run_factory(wrapper, stream, 'empty')
                self.assertEqual(code, 0)
                self.assertEqual(report['status'], 'VERIFIED_EMPTY_INPUT_COVERAGE')
                self.assertFalse(report['ordinary_eec_success'])
                self.assertFalse(report['physics_output_expected'])
                self.assertIn('empty-input-coverage.json', report['artifacts'])
                self.assertNotIn('support_window_qc', report)

    def test_positive_groups_keep_support_qc(self):
        for stream, wrapper in enumerate(self.wrappers):
            with self.subTest(stream=stream):
                code, report = self.run_factory(wrapper, stream, 'positive')
                self.assertEqual(code, 0)
                self.assertEqual(report['status'], 'SUCCESS')
                self.assertEqual(report['support_window_qc'], 'PASS')

    def test_ordinary_success_without_root_still_fails(self):
        code, report = self.run_factory(self.wrappers[1], 1, 'missing_root')
        self.assertEqual(code, 1)
        self.assertEqual(report['status'], 'FAIL')

    def test_positive_unknown_weight_still_fails(self):
        code, report = self.run_factory(self.wrappers[1], 1, 'unsupported_weight')
        self.assertEqual(code, 1)
        self.assertEqual(report['status'], 'FAIL')


if __name__ == '__main__':
    unittest.main()
