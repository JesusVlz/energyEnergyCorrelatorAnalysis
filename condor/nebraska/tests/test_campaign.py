"""Generated fixtures only: no scheduler, ROOT, proxy, or forest access."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import run_campaign as worker
import prepare_campaign

HERE = Path(worker.__file__).resolve().parent
PREFIX = ('root://xrootd-local.unl.edu:1094//store/user/test/HiForest/'
          'OO2025/DATA/IonPhysics0/production/123/0000/')


class CampaignTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='eec-campaign-test-')
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.urls = [PREFIX + f'L1_object_data_{i}.root' for i in (1, 2)]
        seed = self.base / 'fixture'
        seed.mkdir()
        for name, value in {'card.input': 'DataType 9\nMaxEventsPerFile 0\n',
                            'inputs.txt': self.urls[0]+'\n',
                            'timeout-seconds.txt': '21600\n',
                            'physics-fixture.txt': 'unchanged\n'}.items():
            (seed / name).write_text(value)
        (seed / 'SHA256SUMS').write_text(''.join(
            f'{worker.digest(p)}  ./{p.name}\n' for p in sorted(seed.iterdir())))
        with tarfile.open(self.base / 'payload.tar.gz', 'w:gz') as archive:
            archive.add(seed, arcname='.')
        (self.base / 'campaign-inputs.txt').write_text('\n'.join(self.urls)+'\n')
        (self.base / 'run_eec.sh').write_text('# mocked worker\n')
        for name in ('run_campaign.py', 'check_full_file.C'):
            shutil.copy2(HERE / name, self.base / name)
        self.rehash()

    def rehash(self):
        names = ('payload.tar.gz', 'campaign-inputs.txt', 'run_eec.sh', 'run_campaign.py', 'check_full_file.C')
        (self.base / 'bundle.sha256').write_text(''.join(
            f'{worker.digest(self.base/name)}  {name}\n' for name in names))
        self.expected = worker.digest(self.base / 'bundle.sha256')

    def fake_run(self, args, cwd, **kwargs):
        cwd = Path(cwd)
        if args[0] == 'bash':
            work = cwd / 'work'
            work.mkdir()
            with tarfile.open(cwd / 'payload.tar.gz') as archive:
                archive.extractall(work)
            self.assertEqual((work/'inputs.txt').read_text().strip(), self.urls[1])
            self.assertEqual((work/'physics-fixture.txt').read_text(), 'unchanged\n')
            worker.verify_manifest(work, work/'SHA256SUMS')
            result = cwd/'results'
            result.mkdir()
            (result/'signal_ids.tsv').write_text('# ids\n1 2 3\n1 2 4\n1 2 5\n')
            (result/'probe.txt').write_text('READ_ONE_ENTRY hiEvtAnalyzer/HiTree entries=3\n')
            (result/'test_42.0.root').write_text('mock output, not ROOT\n')
        else:
            self.assertEqual(kwargs['env']['EEC_WORKDIR'], str(cwd))
            (cwd/'full-file-qc.json').write_text('{"status":"PASS","read_events":3}\n')
        return subprocess.CompletedProcess(args, 0)

    def test_second_input_isolated_and_frozen(self):
        with patch.object(worker.subprocess, 'run', side_effect=self.fake_run) as run:
            self.assertEqual(worker.execute(self.base, 'test', '42.0', 1, self.expected), 0)
        report = json.loads((self.base/'results_1/campaign-execution.json').read_text())
        self.assertEqual(report['signal_input'], self.urls[1])
        self.assertEqual(report['expected_entries'], 3)
        self.assertEqual(report['status'], 'SUCCESS')
        self.assertNotEqual(report['seed_payload_sha256'], report['effective_payload_sha256'])
        self.assertEqual(run.call_count, 2)
        self.assertTrue((self.base/'results_1/test_42.0.root').is_file())

    def test_tampered_bundle_stops_before_worker(self):
        (self.base/'payload.tar.gz').write_bytes(b'tampered')
        with patch.object(worker.subprocess, 'run') as run:
            self.assertNotEqual(worker.execute(self.base, 'test', '42.0', 1, self.expected), 0)
        run.assert_not_called()
        self.assertFalse((self.base/'single-file-run').exists())

    def test_invalid_input_indices(self):
        for index in (-1, 2):
            with self.assertRaises(ValueError):
                worker.select_input(self.base/'campaign-inputs.txt', index, 9)

    def test_wrong_dataset_and_unsafe_paths(self):
        for url in (self.urls[0].replace('IonPhysics0', 'IonPhysics1'),
                    self.urls[0].replace('/production/', '/../'),
                    self.urls[0].replace('xrootd-local.unl.edu', 'example.com')):
            with self.assertRaises(ValueError): worker.validate_input(url, 9)
        with self.assertRaises(ValueError): worker.validate_input(self.urls[0], 11)

    def test_pp_signal_streams_accept_hardprobes_and_reject_donor(self):
        prefix = PREFIX.replace('OO2025/DATA/IonPhysics0', 'ppref2024/DATA/PPRefHardProbes1')
        url = prefix + 'HiForestMiniAOD_1.root'
        for stream in range(5):
            signal = url.replace('HardProbes1', f'HardProbes{stream}')
            self.assertEqual(worker.validate_input(signal, 11), signal)
        for stream in ('PPRefZeroBiasPlusForward1', 'PPRefHardProbes5', 'PPRefHardProbes10'):
            with self.assertRaises(ValueError):
                worker.validate_input(url.replace('PPRefHardProbes1', stream), 11)
        with self.assertRaises(ValueError): worker.validate_input(url, 9)
        manifest = self.base/'pp-inputs.txt'
        manifest.write_text(url+'\n'+url.replace('HardProbes1', 'HardProbes0')+'\n')
        with self.assertRaises(ValueError): worker.select_input(manifest, 1, 11)

    def test_hardprobes1_uses_selected_full_file_with_frozen_payload(self):
        self.urls = [url.replace('OO2025/DATA/IonPhysics0', 'ppref2024/DATA/PPRefHardProbes1')
                        .replace('L1_object_data_', 'HiForestMiniAOD_') for url in self.urls]
        (self.base/'campaign-inputs.txt').write_text('\n'.join(self.urls)+'\n')
        fixture = self.base/'fixture'
        (fixture/'card.input').write_text('DataType 11\nMaxEventsPerFile 0\n')
        (fixture/'SHA256SUMS').write_text(''.join(
            f'{worker.digest(p)}  ./{p.name}\n' for p in sorted(fixture.iterdir()) if p.name!='SHA256SUMS'))
        with tarfile.open(self.base/'payload.tar.gz', 'w:gz') as archive:
            archive.add(fixture, arcname='.')
        self.rehash()
        with patch.object(worker.subprocess, 'run', side_effect=self.fake_run):
            self.assertEqual(worker.execute(self.base, 'test', '42.0', 1, self.expected), 0)

    def test_worker_failure_preserves_exit_and_diagnostic(self):
        def fail(args, cwd, **kwargs):
            result=Path(cwd)/'results'
            result.mkdir()
            (result/'diagnostic-failed.root').write_text('partial fixture')
            return subprocess.CompletedProcess(args, 134)
        with patch.object(worker.subprocess, 'run', side_effect=fail):
            self.assertEqual(worker.execute(self.base, 'test', '42.0', 1, self.expected), 134)
        self.assertTrue((self.base/'results_1/diagnostic-failed.root').exists())
        self.assertFalse((self.base/'results_1/test_42.0.root').exists())

    def test_incomplete_identity_export_is_rejected(self):
        def incomplete(args, cwd, **kwargs):
            completed=self.fake_run(args,cwd,**kwargs)
            (Path(cwd)/'results/probe.txt').write_text('READ_ONE_ENTRY hiEvtAnalyzer/HiTree entries=4\n')
            return completed
        with patch.object(worker.subprocess, 'run', side_effect=incomplete) as run:
            self.assertNotEqual(worker.execute(self.base, 'test', '42.0', 1, self.expected), 0)
        self.assertEqual(run.call_count, 1)

    def prepare_seed(self):
        shutil.copy2(self.base/'fixture/card.input', self.base/'card.input')
        for name in ('source.sha256', 'provenance.txt', 'payload-files.sha256'):
            (self.base/name).write_text('mock provenance\n')
        (self.base/'payload-contract.json').write_text('{"data_type":9}\n')
        (self.base/'operational-limits.json').write_text('{"analysis_timeout_seconds":21600}\n')
        names=('payload.tar.gz','card.input','run_eec.sh','source.sha256','provenance.txt',
               'payload-files.sha256','payload-contract.json','operational-limits.json')
        (self.base/'frozen.sha256').write_text(''.join(
            f'{worker.digest(self.base/name)}  {name}\n' for name in names))

    def test_factory_excludes_completed_first_file_and_limits_materialization(self):
        self.prepare_seed()
        out=self.base/'array'
        report=prepare_campaign.prepare(self.base,self.base/'campaign-inputs.txt',out,1,12)
        self.assertEqual(report['full_dataset_files'],2)
        self.assertEqual(report['queued_files'],1)
        self.assertEqual((out/'job-indices.txt').read_text(),'1\n')
        submit=(out/'job.sub').read_text()
        self.assertIn('max_materialize = 12\n',submit)
        self.assertIn('transfer_output_files = results_$(input_index)\n',submit)
        self.assertIn('queue input_index from job-indices.txt\n',submit)
        self.assertNotIn('queue 1\n',submit)
        worker.verify_manifest(out,out/'bundle.sha256')

    def test_duplicate_manifest_rejected_before_creating_factory(self):
        self.prepare_seed()
        (self.base/'campaign-inputs.txt').write_text((self.urls[0]+'\n')*2)
        out=self.base/'array'
        with self.assertRaises(ValueError):
            prepare_campaign.prepare(self.base,self.base/'campaign-inputs.txt',out,1,12)
        self.assertFalse(out.exists())

    def test_production_resources_and_mixed_dataset_rejection(self):
        self.prepare_seed()
        out=self.base/'scaled'
        report=prepare_campaign.prepare(self.base,self.base/'campaign-inputs.txt',out,0,120,20,2)
        self.assertEqual(report['request_cpus'],2)
        submit=(out/'job.sub').read_text()
        for line in ('max_materialize = 120\n','max_idle = 20\n','request_cpus = 2\n'):
            self.assertIn(line,submit)
        self.assertEqual((out/'job-indices.txt').read_text(),'0\n1\n')
        for limits in ((0,20,2),(120,0,2),(120,20,0)):
            with self.assertRaises(ValueError):
                prepare_campaign.prepare(self.base,self.base/'campaign-inputs.txt',self.base/'bad',0,*limits)
        (self.base/'card.input').write_text('DataType 11\nMaxEventsPerFile 0\n')
        frozen=self.base/'frozen.sha256'
        frozen.write_text(''.join(f'{worker.digest(self.base/name)}  {name}\n'
                                  for _,name in (line.split(maxsplit=1) for line in frozen.read_text().splitlines())))
        pp=PREFIX.replace('OO2025/DATA/IonPhysics0','ppref2024/DATA/PPRefHardProbes1')+'HiForestMiniAOD_1.root'
        (self.base/'campaign-inputs.txt').write_text(pp+'\n'+pp.replace('HardProbes1','HardProbes0')+'\n')
        bad=self.base/'mixed'
        with self.assertRaisesRegex(ValueError,'mixes datasets'):
            prepare_campaign.prepare(self.base,self.base/'campaign-inputs.txt',bad,0,120,20,2)
        self.assertFalse(bad.exists())


if __name__ == '__main__': unittest.main()
