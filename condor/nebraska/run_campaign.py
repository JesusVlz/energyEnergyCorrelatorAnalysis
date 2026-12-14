#!/usr/bin/env python3
"""Select one immutable signal input and run the verified single-file worker."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def safe_path(name):
    p = Path(name)
    if p.is_absolute() or '..' in p.parts:
        raise ValueError('Unsafe bundle path: ' + name)
    return p


def verify_manifest(directory, manifest, executable=None):
    seen = set()
    for line in manifest.read_text().splitlines():
        expected, name = line.split(maxsplit=1)
        relative = safe_path(name)
        if relative in seen:
            raise ValueError('Duplicate checksum entry: ' + name)
        seen.add(relative)
        path = executable if name == 'run_campaign.py' and executable else directory / relative
        if path.is_symlink() or digest(path) != expected:
            raise ValueError('Checksum mismatch: ' + name)
    return seen


def input_dataset(url, data_type):
    datasets = {9: ('OO2025/DATA/IonPhysics0',),
                11: tuple(f'ppref2024/DATA/PPRefHardProbes{i}' for i in range(5))}
    if data_type not in datasets:
        raise ValueError('Unsupported signal data type')
    allowed = '|'.join(re.escape(name) for name in datasets[data_type])
    pattern = (r'root://xrootd-local\.unl\.edu:1094//store/user/[A-Za-z0-9_-]+/HiForest/'
               + '(?P<dataset>' + allowed + ')'
               + r'/[A-Za-z0-9_./-]+/(?:L1_object_data|HiForestMiniAOD)_[0-9]+\.root')
    match = re.fullmatch(pattern, url)
    if not match or any(x in ('.', '..') for x in url.split('/')):
        raise ValueError('Unsafe or wrong-dataset signal input')
    return match.group('dataset')


def validate_input(url, data_type):
    input_dataset(url, data_type)
    return url


def select_input(manifest, index, data_type):
    rows = manifest.read_text().splitlines()
    if index < 0 or index >= len(rows):
        raise ValueError('Input index outside frozen manifest')
    if input_dataset(rows[index], data_type) != input_dataset(rows[0], data_type):
        raise ValueError('Signal manifest mixes datasets')
    return validate_input(rows[index], data_type)


def execute(base, campaign, attempt, index, expected_bundle):
    if not re.fullmatch(r'[A-Za-z0-9_-]+', campaign) or not re.fullmatch(r'\d+\.\d+', attempt):
        raise ValueError('Invalid campaign/job identity')
    if index < 0 or not re.fullmatch(r'[a-f0-9]{64}', expected_bundle):
        raise ValueError('Invalid index or bundle digest')
    result = base / f'results_{index}'
    result.mkdir(exist_ok=True)
    report = dict(status='STARTING', campaign=campaign, job=attempt, input_index=index,
                  bundle_sha256=expected_bundle)
    run = base / 'single-file-run'
    code = 1
    try:
        if digest(base / 'bundle.sha256') != expected_bundle:
            raise ValueError('Bundle manifest checksum mismatch')
        members = verify_manifest(base, base / 'bundle.sha256', Path(__file__).resolve())
        required = {'payload.tar.gz', 'campaign-inputs.txt', 'run_eec.sh',
                    'run_campaign.py', 'check_full_file.C'}
        if {str(p) for p in members} != required:
            raise ValueError('Unexpected bundle membership')
        report.update(seed_payload_sha256=digest(base / 'payload.tar.gz'),
                      input_manifest_sha256=digest(base / 'campaign-inputs.txt'),
                      worker_sha256=digest(base / 'run_eec.sh'))
        seed = base / 'seed'
        seed.mkdir()
        with tarfile.open(base / 'payload.tar.gz') as archive:
            for member in archive.getmembers():
                safe_path(member.name)
                if not (member.isdir() or member.isfile()):
                    raise ValueError('Nonregular payload member')
            archive.extractall(seed)
        verify_manifest(seed, seed / 'SHA256SUMS')
        card = {}
        for line in (seed / 'card.input').read_text().splitlines():
            fields = line.split('#', 1)[0].split()
            if fields:
                if fields[0] in card:
                    raise ValueError('Duplicate card key')
                card[fields[0]] = ' '.join(fields[1:])
        if card.get('MaxEventsPerFile') != '0':
            raise ValueError('Campaign requires unlimited events per file')
        url = select_input(base / 'campaign-inputs.txt', index, int(card['DataType']))
        report['signal_input'] = url
        (result / 'inputs.txt').write_text(url + '\n')
        (seed / 'inputs.txt').write_text(url + '\n')
        # Only the selected signal list changes; all physics/runtime files stay frozen.
        hashes = []
        for line in (seed / 'SHA256SUMS').read_text().splitlines():
            old, name = line.split(maxsplit=1)
            current = digest(seed / safe_path(name))
            if Path(name) != Path('inputs.txt') and current != old:
                raise ValueError('Unexpected payload modification: ' + name)
            hashes.append(f'{current}  {name}\n')
        (seed / 'SHA256SUMS').write_text(''.join(hashes))
        (result / 'effective-payload-files.sha256').write_text(''.join(hashes))
        run.mkdir()
        with tarfile.open(run / 'payload.tar.gz', 'w:gz') as archive:
            archive.add(seed, arcname='.')
        report['effective_payload_sha256'] = digest(run / 'payload.tar.gz')
        report['status'] = 'RUNNING_SINGLE_FILE_WORKER'
        code = subprocess.run(['bash', str(base / 'run_eec.sh'), 'pilot', campaign,
                               attempt, report['effective_payload_sha256']], cwd=run).returncode
        if code:
            raise RuntimeError('Single-file worker failed')
        ids = run / 'results/signal_ids.tsv'
        with ids.open() as stream:
            expected_entries = sum(1 for line in stream if line.strip() and not line.startswith('#'))
        probe = (run / 'results/probe.txt').read_text()
        counts = re.findall(r'^READ_ONE_ENTRY .* entries=(\d+)$', probe, re.M)
        if not counts or any(int(n) != expected_entries for n in counts) or expected_entries <= 0:
            raise ValueError('Signal identity export does not cover the full forest')
        work = run / 'work'
        shutil.copy2(base / 'check_full_file.C', work / 'check_full_file.C')
        output = run / 'results' / f'{campaign}_{attempt}.root'
        expression = f'check_full_file.C({json.dumps(str(output))},{expected_entries})'
        with (run / 'results/full-file-check.txt').open('w') as log:
            code = subprocess.run(['timeout', '-k', '10', '180', 'bash', 'runtime.sh',
                                   'root', '-l', '-b', '-q', expression], cwd=work,
                                  env=dict(os.environ, EEC_WORKDIR=str(work)),
                                  stdout=log, stderr=subprocess.STDOUT).returncode
        if (work / 'full-file-qc.json').exists():
            shutil.move(str(work / 'full-file-qc.json'), str(run / 'results/full-file-qc.json'))
        if code:
            raise RuntimeError('Full-file event coverage check failed')
        qc = json.loads((run / 'results/full-file-qc.json').read_text())
        if qc['status'] != 'PASS' or qc['read_events'] != expected_entries:
            raise ValueError('Full-file QA does not confirm every input event')
        report.update(status='SUCCESS', expected_entries=expected_entries)
        code = 0
    except Exception as error:
        report.update(status='FAILED', error=type(error).__name__ + ': ' + str(error))
        code = code if 0 < code < 256 else 1
    finally:
        if (run / 'results').is_dir():
            for path in (run / 'results').iterdir():
                shutil.move(str(path), str(result / path.name))
        report['exit_code'] = code
        (result / 'campaign-execution.json').write_text(json.dumps(report, indent=2) + '\n')
        print(json.dumps(report), flush=True)
    return code


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign')
    parser.add_argument('attempt')
    parser.add_argument('index', type=int)
    parser.add_argument('bundle_sha256')
    args = parser.parse_args()
    raise SystemExit(execute(Path.cwd(), args.campaign, args.attempt, args.index, args.bundle_sha256))
