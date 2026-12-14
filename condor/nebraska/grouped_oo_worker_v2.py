#!/usr/bin/env python3
"""Nebraska OO worker v2: probe 1-10 full forests with explicit synchronized-zero schema QA."""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import signal
import socket
import subprocess
import sys
import tarfile
import time
import traceback
from datetime import datetime, timezone

SHA = re.compile(r'[a-f0-9]{64}')
CAMPAIGN = re.compile(r'[A-Za-z0-9_-]+')
ATTEMPT = re.compile(r'[0-9]+\.[0-9]+')
EXPECTED_FILES = 10


def utc():
    return datetime.now(timezone.utc).isoformat()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def atomic_json(path, value):
    temporary = path.with_name(path.name + '.tmp')
    with temporary.open('w') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def site_gate(scratch):
    """Read actual matched-machine evidence before opening or extracting payloads."""
    name = os.environ.get('_CONDOR_MACHINE_AD', '')
    require(name and Path(name).is_file(), 'Actual _CONDOR_MACHINE_AD is missing')
    require(Path(name).stat().st_size < 1024 * 1024, 'Unexpected machine ClassAd size')
    text = Path(name).read_text()
    matches = re.findall(r'^\s*GLIDEIN_CMSSite\s*=\s*"([^"\n]+)"\s*$', text, re.M)
    require(matches == ['T2_US_Nebraska'], 'Matched machine is not uniquely T2_US_Nebraska')
    require(not str(scratch).startswith(('/afs/', '/eos/')), 'Worker scratch must be local, not AFS/EOS')
    return dict(source='_CONDOR_MACHINE_AD.GLIDEIN_CMSSite', site=matches[0],
                hostname=socket.getfqdn(), execution_mode='condor_grouped')


def safe_extract(archive, destination):
    require(not destination.exists(), 'Refusing to reuse an existing work directory')
    destination.mkdir()
    with tarfile.open(archive, 'r:gz') as stream:
        members = stream.getmembers()
        require(members and len(members) < 10000, 'Unexpected payload member count')
        total = 0
        names = set()
        for member in members:
            path = PurePosixPath(member.name)
            require(not path.is_absolute() and '..' not in path.parts and '\\' not in member.name,
                    'Unsafe archive member: ' + member.name)
            require(path.parts and path.parts[0] == 'analysis', 'Payload must use analysis/ prefix')
            require(member.isdir() or member.isfile(), 'Archive links/special files are forbidden')
            require(str(path) not in names, 'Repeated archive member: ' + member.name)
            names.add(str(path))
            total += member.size
        require(total < 2 * 1024**3, 'Unexpected expanded payload size')
        stream.extractall(destination, members=members)
    analysis = destination / 'analysis'
    require(analysis.is_dir(), 'Missing extracted analysis directory')
    return analysis


def verify_payload(analysis):
    records = []
    for line in (analysis / 'SHA256SUMS').read_text().splitlines():
        match = re.fullmatch(r'([a-f0-9]{64}) [ *](.+)', line)
        require(match is not None, 'Malformed payload checksum manifest')
        expected, name = match.groups()
        relative = PurePosixPath(name)
        require(not relative.is_absolute() and '..' not in relative.parts and '\\' not in name,
                'Unsafe checksum path')
        path = analysis.joinpath(*relative.parts)
        require(path.is_file() and not path.is_symlink(), 'Missing payload file: ' + name)
        actual = digest(path)
        require(actual == expected, 'Payload checksum mismatch: ' + name)
        records.append(dict(path=name, sha256=actual, bytes=path.stat().st_size))
    require(records, 'Empty payload checksum manifest')
    return records


def expected_file_count(config):
    count = config.get('expected_files', EXPECTED_FILES)
    require(type(count) is int and 1 <= count <= EXPECTED_FILES,
            'expected_files must be an integer from 1 through 10')
    return count


def parse_forest_probe(text):
    """Accept positive reads or an explicit synchronized-zero OO schema proof."""
    trees = ['hiEvtAnalyzer/HiTree', 'akCs4PFJetAnalyzer/t', 'PbPbTracks/trackTree',
             'hltanalysis/HltTree', 'skimanalysis/HltTree']
    positive = re.findall(r'^READ_ONE_ENTRY (\S+) entries=(\d+)$', text, re.M)
    empty = re.findall(r'^EMPTY_TREE_SCHEMA_OK (\S+) entries=(\d+)$', text, re.M)
    verified = re.findall(r'^EMPTY_FOREST_SCHEMA_VERIFIED(?:[ \t]+[^\n]*)?$', text, re.M)
    exported = re.findall(r'^SIGNAL_IDENTITIES_EXPORTED count=(\d+)$', text, re.M)
    if empty:
        require(not positive and len(empty) == 5 and [row[0] for row in empty] == trees
                and all(int(row[1]) == 0 for row in empty) and len(verified) == 1
                and exported == ['0'], 'Incomplete synchronized-empty OO schema proof')
        return dict(entries=0, classification='SYNCHRONIZED_EMPTY_SCHEMA_VERIFIED',
                    empty_schema_verified=True, required_trees=trees)
    require(not verified and len(positive) == 5 and [row[0] for row in positive] == trees,
            'Incomplete positive OO forest probe')
    counts = [int(row[1]) for row in positive]
    require(len(set(counts)) == 1 and counts[0] > 0 and exported == [str(counts[0])],
            'Positive probe entries and identity export differ')
    return dict(entries=counts[0], classification='POSITIVE_FULL_FOREST',
                empty_schema_verified=False, required_trees=trees)


class Worker:
    def __init__(self, args):
        self.args = args
        self.scratch = Path.cwd().resolve()
        self.results = self.scratch / 'results'
        self.results.mkdir(exist_ok=True)
        require(not any(self.results.iterdir()), 'Refusing to overwrite existing results')
        self.analysis = None
        self.deadline = time.monotonic() + 19800
        self.env = os.environ.copy()
        self.status = dict(status='RUNNING', stage='STARTING', execution_mode='condor_grouped',
                           hostname=socket.getfqdn(), campaign=args.campaign, attempt=args.attempt,
                           config_sha256=args.config_sha256, started_utc=utc())
        self.provenance = {}
        self.stage('SITE_UNVERIFIED')

    def stage(self, name):
        self.status.update(stage=name, updated_utc=utc())
        atomic_json(self.results / 'status.json', self.status)

    def run(self, name, command, timeout, log, cwd=None):
        remaining = int(self.deadline - time.monotonic() - 30)
        require(remaining > 0, 'Worker wall-time budget exhausted')
        limit = min(timeout, remaining)
        log.parent.mkdir(parents=True, exist_ok=True)
        event = dict(stage=name, command=command, cwd=str(cwd or self.analysis),
                     timeout_seconds=limit, started_utc=utc(), log=str(log.relative_to(self.results)))
        start = time.monotonic()
        with log.open('w') as output:
            process = subprocess.Popen(command, cwd=cwd or self.analysis, env=self.env,
                                       stdin=subprocess.DEVNULL, stdout=output,
                                       stderr=subprocess.STDOUT, start_new_session=True)
            try:
                code = process.wait(timeout=limit)
            except BaseException:
                try:
                    os.killpg(process.pid, signal.SIGTERM)
                    process.wait(timeout=30)
                except (ProcessLookupError, subprocess.TimeoutExpired):
                    try:
                        os.killpg(process.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    process.wait()
                event.update(finished_utc=utc(), elapsed_seconds=time.monotonic()-start,
                             exit_code=process.returncode, interrupted=True)
                with (self.results / 'commands.jsonl').open('a') as events:
                    events.write(json.dumps(event) + '\n')
                raise
        event.update(finished_utc=utc(), elapsed_seconds=time.monotonic()-start, exit_code=code)
        with (self.results / 'commands.jsonl').open('a') as events:
            events.write(json.dumps(event) + '\n')
        if code:
            raise RuntimeError(name + ' failed with exit code ' + str(code))

    def runtime(self, name, arguments, timeout, log):
        self.run(name, ['bash', 'runtime.sh'] + arguments, timeout, log)

    def execute(self):
        evidence = site_gate(self.scratch)
        atomic_json(self.results / 'site-evidence.json', evidence)
        self.provenance['site_evidence'] = evidence
        self.stage('CONFIG_INVALID')
        require(SHA.fullmatch(self.args.config_sha256), 'Invalid expected config SHA256')
        config_path = self.scratch / 'grouped-config.json'
        require(digest(config_path) == self.args.config_sha256, 'Frozen config SHA256 mismatch')
        config = json.loads(config_path.read_text())
        require(config.get('schema_version') == 1 and config.get('campaign') == self.args.campaign,
                'Grouped config identity/schema mismatch')
        expected_files = expected_file_count(config)
        payload_file = config['payload_file']
        require(re.fullmatch(r'[A-Za-z0-9_.-]+\.tar\.gz', payload_file) and '..' not in payload_file,
                'Unsafe payload filename')
        for key in ('payload_sha256', 'inputs_sha256', 'pair_sha256'):
            require(isinstance(config.get(key), str) and SHA.fullmatch(config[key]), 'Invalid config ' + key)
        pair_path = config['pair_path']
        require(re.fullmatch(r'trackCorrectionTables/[A-Za-z0-9_./-]+\.root', pair_path)
                and '..' not in pair_path, 'Unsafe pair table path')
        timeout = config.get('analysis_timeout_seconds', 10800)
        require(type(timeout) is int and 0 < timeout <= 10800, 'Invalid analysis timeout')
        require(digest(self.scratch / payload_file) == config['payload_sha256'], 'Payload archive SHA256 mismatch')
        input_path = self.scratch / 'inputs.txt'
        require(digest(input_path) == config['inputs_sha256'], 'Frozen configured input-list SHA256 mismatch')
        lines = input_path.read_text().splitlines()
        require(len(lines) == expected_files and all(x and x == x.strip() for x in lines),
                'Input count differs from hash-bound expected_files or a URL is empty/modified')
        require(len(set(lines)) == expected_files, 'Repeated input forest URL')
        shutil.copyfile(config_path, self.results / 'grouped-config.json')
        shutil.copyfile(input_path, self.results / 'inputs.txt')
        self.provenance.update(config=config, worker_sha256=digest(__file__),
                               config_verified_sha256=self.args.config_sha256)
        self.stage('PAYLOAD_INVALID')
        self.analysis = safe_extract(self.scratch / payload_file, self.scratch / 'work')
        atomic_json(self.results / 'payload-check.json', dict(status='PASS', files=verify_payload(self.analysis)))
        sys.path.insert(0, str(self.analysis))
        from payload_contract import card_values, urls
        require(len(urls(input_path)) == expected_files, 'Unqualified Nebraska forest list')
        card = card_values(self.analysis / 'card.input')
        expected = dict(DataType='9', McCorrelationType='0', MinJetPtCut='40', MaxJetPtCut='200',
                        JetPtBinEdgesEEC='40 80 120 160 200', FirstUnfoldedJetPtBin='0',
                        LastUnfoldedJetPtBin='3', MinPairTrackPt='2', MaxEventsPerFile='0',
                        DisableTrackPairEfficiencyCorrection='0', Run3TrackSelection='Nominal',
                        Run3TrackPairCorrectionFile=pair_path)
        for key, value in expected.items():
            require(card.get(key) == value, 'Unexpected active card ' + key)
        require(card.get('OOClosurePilot', '0') == '0', 'OOClosurePilot disables the required correction')
        background = int(card['BackgroundMethods'])
        require(background == 6, 'This fixed pilot requires the existing mixed and perpendicular background modes')
        contract = json.loads((self.analysis / 'payload-contract.json').read_text())
        require(contract.get('data_type') == 9 and contract.get('background_methods') == background,
                'Payload card/contract mismatch')
        require(contract.get('sha256', {}).get(pair_path) == config['pair_sha256'],
                'Pair checksum differs from prepared contract')
        require(digest(self.analysis / pair_path) == config['pair_sha256'], 'Pair payload SHA256 mismatch')
        self.provenance['embedded_inputs_sha256'] = digest(self.analysis / 'inputs.txt')
        require(self.provenance['embedded_inputs_sha256'] == config['inputs_sha256'],
                'Embedded and transferred input lists differ')
        atomic_json(self.results / 'preflight.json', dict(status='PASS', expected_files=expected_files,
                    required_card=expected, pair_sha256=config['pair_sha256'], background_methods=background,
                    execution_mode='condor_grouped'))
        self.env.update(EEC_WORKDIR=str(self.analysis), EEC_DIRECT_PAIR_PATH=pair_path,
                        EEC_DIRECT_PAIR_SHA256=config['pair_sha256'],
                        EEC_PILOT_EXPECTED_FILES=str(expected_files), EEC_PILOT_EXECUTION_MODE='condor_grouped',
                        EEC_DIRECT_REPORT=str(self.results / 'output-qc.json'),
                        XRD_CONNECTIONWINDOW='30', XRD_REQUESTTIMEOUT='30',
                        XRD_STREAMTIMEOUT='30', XRD_REDIRECTLIMIT='4')
        if not self.env.get('X509_USER_PROXY'):
            proxy = Path.home() / '.credentials/cms.proxy'
            if proxy.is_file():
                self.env['X509_USER_PROXY'] = str(proxy)
        self.stage('RUNTIME_FAILED')
        self.runtime('runtime', ['bash', '-c',
            'set -e; printf "CMSSW=%s\\nSCRAM_ARCH=%s\\n" "$CMSSW_VERSION" "$SCRAM_ARCH"; '
            'root-config --version; g++ --version; ldd ./eecAnalysis'],
            120, self.results / 'runtime.txt')
        require('not found' not in (self.results / 'runtime.txt').read_text(), 'Missing runtime shared library')
        all_ids = set()
        records = []
        aggregate = self.analysis / 'all_signal_ids.tsv'
        with aggregate.open('w') as combined:
            combined.write('# run\tlumi\tevent\n')
            for index, url in enumerate(lines):
                self.stage('FOREST_PROBE_' + str(index))
                directory = self.results / 'probes' / ('%02d' % index)
                directory.mkdir(parents=True)
                (self.analysis / 'inputs.txt').write_text(url + '\n')
                self.runtime('probe_' + str(index), ['root', '-l', '-b', '-q', 'probe_forest.C(false)'],
                             600, directory / 'probe.txt')
                text = (directory / 'probe.txt').read_text()
                proof = parse_forest_probe(text)
                expected_entries = proof['entries']
                ids = self.analysis / 'signal_ids.tsv'
                count = 0
                with ids.open() as stream:
                    for line in stream:
                        if not line.strip() or line.startswith('#'):
                            continue
                        fields = line.split()
                        require(len(fields) == 3, 'Malformed probe identity')
                        key = tuple(int(x) for x in fields)
                        require(key[0] > 0 and key[1] > 0 and 0 <= key[2] < 2**64,
                                'Invalid physical signal identity')
                        require(key not in all_ids, 'Overlapping physical signal identities across forest inputs')
                        all_ids.add(key)
                        combined.write('%d\t%d\t%d\n' % key)
                        count += 1
                require(count == expected_entries, 'Signal IDs do not cover full forest ' + str(index))
                shutil.move(str(ids), directory / 'signal_ids.tsv')
                records.append(dict(index=index, url=url, forest_entries=count,
                                    signal_ids_sha256=digest(directory / 'signal_ids.tsv'),
                                    empty_schema_verified=proof['empty_schema_verified'],
                                    probe_classification=proof['classification'],
                                    probe_log_sha256=digest(directory / 'probe.txt')))
                atomic_json(self.results / 'probe-summary.json',
                            dict(status='RUNNING', completed_files=len(records), files=records,
                                 total_entries=sum(r['forest_entries'] for r in records)))
        total = sum(r['forest_entries'] for r in records)
        require(len(records) == expected_files and len(all_ids) == total, 'Incomplete grouped identity coverage')
        del all_ids
        aggregate.replace(self.analysis / 'signal_ids.tsv')
        shutil.copyfile(self.analysis / 'signal_ids.tsv', self.results / 'signal_ids.tsv')
        shutil.copyfile(input_path, self.analysis / 'inputs.txt')
        self.env['EEC_DIRECT_FOREST_ENTRIES'] = str(total)
        atomic_json(self.results / 'probe-summary.json', dict(status='PASS', completed_files=expected_files,
                    files=records, total_entries=total, unique_physical_ids=total))
        empty_files = sum(record['empty_schema_verified'] for record in records)
        self.provenance.update(total_forest_entries=total, expected_files=expected_files,
                               synchronized_empty_files=empty_files, input_qa_policy='OO_SCHEMA_V2')
        if total == 0:
            require(empty_files == expected_files,
                    'Zero-entry completion requires a verified empty schema for every input')
            require(not (self.analysis / 'histograms.partial.root').exists()
                    and not (self.results / 'histograms.root').exists(),
                    'Verified-empty completion must not contain physics histogram output')
            coverage = dict(status='VERIFIED_EMPTY_INPUT_COVERAGE',
                            campaign=self.args.campaign, attempt=self.args.attempt,
                            expected_files=expected_files, verified_empty_files=empty_files,
                            total_entries=0, unique_physical_ids=0, analyzer_invoked=False,
                            ordinary_eec_success=False, histogram_output=False,
                            inputs_sha256=config['inputs_sha256'],
                            config_sha256=self.args.config_sha256,
                            pair_sha256=config['pair_sha256'], worker_sha256=digest(__file__),
                            probe_summary_sha256=digest(self.results / 'probe-summary.json'),
                            site_evidence=evidence, files=records)
            coverage_path = self.results / 'empty-input-coverage.json'
            atomic_json(coverage_path, coverage)
            self.status.update(status='VERIFIED_EMPTY_INPUT_COVERAGE', exit_code=0,
                               verified_empty_files=empty_files, total_forest_entries=0,
                               analyzer_invoked=False, ordinary_eec_success=False,
                               histogram_output=False, coverage_artifact=coverage_path.name,
                               coverage_sha256=digest(coverage_path), finished_utc=utc())
            self.stage('VERIFIED_EMPTY_INPUT_COVERAGE')
            return 0
        self.stage('ANALYSIS_FAILED')
        self.runtime('analysis', ['./eecAnalysis', 'inputs.txt', 'card.input',
                     'histograms.partial.root', '4', 'true', '1'], timeout, self.results / 'analysis.txt')
        require(digest(self.analysis / pair_path) == config['pair_sha256'], 'Pair payload changed during analysis')
        self.stage('MIXING_QC_FAILED')
        self.run('mixing_qc', [sys.executable, 'check_mixing_pilot.py', '--work', str(self.analysis),
                 '--log', str(self.results / 'analysis.txt'), '--report', str(self.results / 'mixing-qc.json')],
                 600, self.results / 'mixing-qc.log')
        self.stage('OUTPUT_INVALID')
        self.runtime('output_probe', ['root', '-l', '-b', '-q', 'probe_forest.C(true)'],
                     180, self.results / 'output-check.txt')
        if background == 6:
            self.stage('MIXING_HISTOGRAMS_FAILED')
            self.runtime('mixing_histograms', ['root', '-l', '-b', '-q', 'check_mixing_output.C()'],
                         600, self.results / 'mixing-output-check.txt')
            shutil.copyfile(self.analysis / 'mixing-histograms.json', self.results / 'mixing-histograms.json')
        self.stage('OUTPUT_QC_FAILED')
        self.runtime('output_qc', ['root', '-l', '-b', '-q', 'check_direct_pilot.C()'],
                     600, self.results / 'output-qc.log')
        shutil.move(str(self.analysis / 'histograms.partial.root'), self.results / 'histograms.root')
        self.status.update(status='SUCCESS', stage='SUCCESS', exit_code=0, finished_utc=utc())
        return 0

    def finish(self, code):
        if code and self.analysis and (self.analysis / 'histograms.partial.root').is_file():
            shutil.copyfile(self.analysis / 'histograms.partial.root', self.results / 'diagnostic-failed.root')
        self.status.update(exit_code=code, finished_utc=utc())
        if code:
            self.status['status'] = 'FAIL'
        atomic_json(self.results / 'status.json', self.status)
        artifacts = {}
        # Only this worker's newly generated, local results directory is enumerated.
        for path in sorted(self.results.rglob('*')):
            if path.is_file() and path.name != 'manifest.json':
                artifacts[str(path.relative_to(self.results))] = dict(bytes=path.stat().st_size, sha256=digest(path))
        atomic_json(self.results / 'manifest.json', dict(
            status=self.status, provenance=self.provenance, artifacts=artifacts,
            physics_closure='NOT_ASSESSED_BY_EXECUTION_CHECKS'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign')
    parser.add_argument('attempt')
    parser.add_argument('config_sha256')
    args = parser.parse_args()
    require(CAMPAIGN.fullmatch(args.campaign) and ATTEMPT.fullmatch(args.attempt), 'Invalid campaign/attempt')
    worker = Worker(args)

    def interrupted(signum, frame):
        raise RuntimeError('Worker interrupted by signal ' + str(signum))

    signal.signal(signal.SIGTERM, interrupted)
    code = 1
    try:
        code = worker.execute()
    except Exception as error:
        worker.status.update(error=type(error).__name__ + ': ' + str(error))
        (worker.results / 'error.txt').write_text(traceback.format_exc())
        print(worker.status['error'], file=sys.stderr)
    finally:
        worker.finish(code)
    return code


if __name__ == '__main__':
    raise SystemExit(main())
