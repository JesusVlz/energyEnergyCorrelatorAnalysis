#!/usr/bin/env python3
"""Grouped Nebraska HTCondor worker for Run-3 low-pT OO and pp ZeroBias DATA campaigns.

Verifies actual T2_US_Nebraska execution from _CONDOR_MACHINE_AD before extracting
any payload or opening any HiForest, validates frozen SHA-256 bundle/payload hashes,
runs a single-process ROOT preflight across the group's forests (handling OO
synchronized-empty CRAB lumisection files cleanly), executes eecAnalysis with
DoublePrecisionCovariance=1, verifies output integrity + THnSparseD covariance +
100% event coverage, and stages compact outputs under out/.
"""
import argparse
import gzip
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

SHA_RE = re.compile(r'^[a-f0-9]{64}$')
CAMPAIGN_RE = re.compile(r'^[A-Za-z0-9_-]+$')
ATTEMPT_RE = re.compile(r'^[0-9]+\.[0-9]+$')

LOAD_PREFIX = 'EECAnalyzer: Loaded prebuilt mixing lookup table '
LOAD_RE = re.compile(
    re.escape(LOAD_PREFIX)
    + r'(?P<path>\S+) \((?P<events>\d+) donor events across '
    + r'(?P<files>\d+) files; 0 donor ROOT files opened at startup\)\.'
)
SUMMARY_PREFIX = 'MixingLookup summary:'
SUMMARY_RE = re.compile(
    re.escape(SUMMARY_PREFIX)
    + r' requests=(?P<requests>\d+) matched=(?P<matched>\d+)'
    + r' widened=(?P<widened>\d+) maxWideningStep=(?P<maxWideningStep>\d+)'
    + r' failed=(?P<failed>\d+) skippedUnmatchedJets=(?P<skippedUnmatchedJets>\d+)'
    + r' duplicatePhysicalSkipped=(?P<duplicatePhysicalSkipped>\d+)'
)


def utc() -> str:
    return datetime.now(timezone.utc).isoformat()


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def atomic_json(path: Path, value: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    with temporary.open('w') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    temporary.replace(path)


def site_gate(scratch: Path) -> dict:
    """Verify actual T2_US_Nebraska worker ClassAd before reading any forest."""
    if os.environ.get('EEC_LOCAL_SELFTEST_SKIP_SITE_GATE') == '1':
        return dict(
            source='EEC_LOCAL_SELFTEST_SKIP_SITE_GATE',
            site='LOCAL_SELFTEST',
            hostname=socket.getfqdn(),
            execution_mode='local_selftest',
        )
    name = os.environ.get('_CONDOR_MACHINE_AD', '')
    require(bool(name) and Path(name).is_file(), 'Actual _CONDOR_MACHINE_AD is missing')
    require(Path(name).stat().st_size < 1024 * 1024, 'Unexpected machine ClassAd size')
    text = Path(name).read_text(errors='replace')
    matches = re.findall(r'^\s*GLIDEIN_CMSSite\s*=\s*"([^"\n]+)"\s*$', text, re.M)
    require(matches == ['T2_US_Nebraska'], f'Matched machine is not uniquely T2_US_Nebraska: {matches}')
    require(not str(scratch).startswith(('/afs/', '/eos/')), 'Worker scratch must be local, not AFS/EOS')
    return dict(
        source='_CONDOR_MACHINE_AD.GLIDEIN_CMSSite',
        site=matches[0],
        hostname=socket.getfqdn(),
        execution_mode='condor_grouped_lowpt',
    )


def safe_path(name: str) -> PurePosixPath:
    rel = PurePosixPath(name)
    require(
        bool(rel.parts) and not rel.is_absolute() and '..' not in rel.parts and '\\' not in name,
        'Unsafe relative path: ' + name,
    )
    return rel


def verify_bundle(base: Path, expected_bundle_sha: str, worker_path: Path) -> dict:
    require(bool(SHA_RE.fullmatch(expected_bundle_sha)), 'Invalid expected bundle SHA256')
    manifest = base / 'bundle.sha256'
    require(manifest.is_file() and digest(manifest) == expected_bundle_sha, 'Bundle manifest SHA256 mismatch')
    records = {}
    for line in manifest.read_text().splitlines():
        if not line.strip():
            continue
        match = re.fullmatch(r'([a-f0-9]{64}) [ *](.+)', line)
        require(match is not None, 'Malformed bundle.sha256 line')
        expected, name = match.groups()
        rel = safe_path(name)
        require(str(rel) not in records, 'Duplicate bundle entry: ' + name)
        target = worker_path if str(rel) == 'grouped_lowpt_worker.py' else base / str(rel)
        require(target.is_file() and not target.is_symlink(), 'Missing bundle member: ' + name)
        actual = digest(target)
        require(actual == expected, f'Bundle member checksum mismatch: {name}')
        records[str(rel)] = actual
    required = {
        'payload.tar.gz',
        'campaign-inputs.txt.gz',
        'campaign-config.json',
        'grouped_lowpt_worker.py',
    }
    require(set(records) == required, f'Unexpected bundle membership: {sorted(records)}')
    return records


def safe_extract(archive: Path, destination: Path) -> Path:
    require(not destination.exists(), 'Refusing to reuse existing work directory')
    destination.mkdir(parents=True)
    with tarfile.open(archive, 'r:gz') as stream:
        members = stream.getmembers()
        require(bool(members) and len(members) < 10000, 'Unexpected payload member count')
        total = 0
        seen = set()
        for member in members:
            rel = safe_path(member.name)
            require(rel.parts[0] == 'analysis', 'Payload archive must use analysis/ root prefix')
            require(member.isdir() or member.isfile(), 'Links/special files forbidden in payload')
            require(str(rel) not in seen, 'Repeated archive member: ' + member.name)
            seen.add(str(rel))
            total += member.size
        require(total < 2 * 1024**3, 'Unexpected expanded payload size')
        stream.extractall(destination, members=members)
    analysis = destination / 'analysis'
    require(analysis.is_dir(), 'Missing extracted analysis/ directory')
    return analysis


def verify_payload(analysis: Path) -> int:
    manifest = analysis / 'SHA256SUMS'
    require(manifest.is_file(), 'Missing analysis/SHA256SUMS')
    checked = 0
    for line in manifest.read_text().splitlines():
        if not line.strip():
            continue
        match = re.fullmatch(r'([a-f0-9]{64}) [ *](.+)', line)
        require(match is not None, 'Malformed payload SHA256SUMS entry')
        expected, name = match.groups()
        rel = safe_path(name)
        target = analysis.joinpath(*rel.parts)
        require(target.is_file() and not target.is_symlink(), 'Missing payload file: ' + name)
        require(digest(target) == expected, 'Payload file SHA256 mismatch: ' + name)
        checked += 1
    require(checked > 0, 'Empty payload SHA256SUMS')
    return checked


def validate_url(url: str, data_type: int) -> None:
    if data_type == 9:
        pattern = (
            r'root://xrootd-local\.unl\.edu:1094//store/user/[A-Za-z0-9_-]+/HiForest/'
            r'OO2025/DATA/IonPhysics[0-9]+/[A-Za-z0-9_./-]+/'
            r'(?:L1_object_data|HiForestMiniAOD)_[0-9]+\.root'
        )
    elif data_type == 11:
        pattern = (
            r'root://xrootd-local\.unl\.edu:1094//store/user/[A-Za-z0-9_-]+/HiForest/'
            r'ppref2024/DATA/PPRefZeroBiasPlusForward[0-9]+/[A-Za-z0-9_./-]+/'
            r'(?:L1_object_data|HiForestMiniAOD)_[0-9]+\.root'
        )
    else:
        raise ValueError(f'Unsupported DataType {data_type}')
    require(
        bool(re.fullmatch(pattern, url)) and not any(part in ('.', '..') for part in url.split('/')),
        f'Unsafe or unexpected signal input URL for DataType={data_type}: {url}',
    )


def select_group(manifest_path: Path, group_index: int, group_size: int, data_type: int):
    with gzip.open(manifest_path, 'rt', encoding='utf-8') as gz_stream:
        rows = [line.strip() for line in gz_stream if line.strip()]
    require(bool(rows) and len(rows) == len(set(rows)), 'Empty or duplicate URLs in campaign-inputs.txt.gz')
    group_count = (len(rows) + group_size - 1) // group_size
    require(0 <= group_index < group_count, f'group_index {group_index} out of range 0..{group_count - 1}')
    start = group_index * group_size
    selected = rows[start : start + group_size]
    require(
        1 <= len(selected) <= group_size and (len(selected) == group_size or group_index == group_count - 1),
        'Invalid group slice length',
    )
    for url in selected:
        validate_url(url, data_type)
    return selected, start, len(rows), group_count


def run_cmd(command: list[str], cwd: Path, env: dict, timeout_sec: int, log_path: Path) -> int:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open('w') as log_stream:
        proc = subprocess.Popen(
            command,
            cwd=str(cwd),
            env=env,
            stdin=subprocess.DEVNULL,
            stdout=log_stream,
            stderr=subprocess.STDOUT,
            start_new_session=True,
        )
        try:
            return proc.wait(timeout=timeout_sec)
        except BaseException:
            try:
                os.killpg(proc.pid, signal.SIGTERM)
                proc.wait(timeout=20)
            except (ProcessLookupError, subprocess.TimeoutExpired):
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                proc.wait()
            raise


def check_mixing_log(log_path: Path, expected_lookup: str, max_widening_bound: int) -> dict:
    text = log_path.read_text(errors='replace')
    require('falling back to single-handle metadata scan' not in text, 'Fallback donor scan detected')
    lines = text.splitlines()
    load_lines = [ln for ln in lines if ln.startswith(LOAD_PREFIX)]
    require(len(load_lines) == 1, f'Expected 1 mixing lookup load line, got {len(load_lines)}')
    loaded_match = LOAD_RE.fullmatch(load_lines[0].strip())
    require(loaded_match is not None, f'Malformed mixing lookup load line: {load_lines[0]}')
    loaded = loaded_match.groupdict()
    require(loaded['path'] == expected_lookup, f"Loaded lookup {loaded['path']} != {expected_lookup}")

    sum_lines = [ln for ln in lines if ln.startswith(SUMMARY_PREFIX)]
    require(len(sum_lines) == 1, f'Expected 1 MixingLookup summary line, got {len(sum_lines)}')
    sum_match = SUMMARY_RE.fullmatch(sum_lines[0].strip())
    require(sum_match is not None, f'Malformed MixingLookup summary line: {sum_lines[0]}')
    counters = {k: int(v) for k, v in sum_match.groupdict().items()}
    require(counters['requests'] == counters['matched'] + counters['failed'], 'Inconsistent mixing request counters')
    require(counters['skippedUnmatchedJets'] == counters['failed'], 'Inconsistent skippedUnmatchedJets counter')
    require(counters['widened'] <= counters['matched'], 'widened exceeds matched')
    require(counters['maxWideningStep'] <= max_widening_bound, 'maxWideningStep exceeds configured bound')
    if counters['requests'] > 0:
        require(counters['matched'] > 0, 'Zero matched mixing requests despite positive requests')
    return dict(
        donor_events=int(loaded['events']),
        donor_files=int(loaded['files']),
        counters=counters,
    )


def execute_group(campaign: str, attempt: str, group_index: int, bundle_sha256: str) -> int:
    require(bool(CAMPAIGN_RE.fullmatch(campaign)), 'Invalid campaign identifier')
    require(bool(ATTEMPT_RE.fullmatch(attempt)), 'Invalid Condor attempt identifier')
    require(group_index >= 0, 'Negative group_index')

    scratch = Path.cwd().resolve()
    out_dir = scratch / f'results_{group_index}'
    out_dir.mkdir(exist_ok=True)
    summary_path = out_dir / f'group_{group_index:05d}.summary.json'
    root_out_path = out_dir / f'group_{group_index:05d}.root'

    t0 = time.monotonic()
    deadline = t0 + 17400  # 4h50m internal deadline inside 5h periodic_hold
    summary = dict(
        status='STARTING',
        stage='INIT',
        campaign=campaign,
        attempt=attempt,
        group_index=group_index,
        bundle_sha256=bundle_sha256,
        started_utc=utc(),
    )

    try:
        summary['site_evidence'] = site_gate(scratch)
        summary['stage'] = 'VERIFY_BUNDLE'
        worker_path = Path(__file__).resolve()
        bundle_hashes = verify_bundle(scratch, bundle_sha256, worker_path)
        config = json.loads((scratch / 'campaign-config.json').read_text())
        require(config.get('campaign') == campaign, 'campaign-config.json campaign mismatch')
        data_type = int(config['data_type'])
        group_size = int(config['group_size'])
        pair_path = str(config['pair_path'])
        pair_sha256 = str(config['pair_sha256'])
        expected_lookup = str(config['mixing_lookup_table'])
        max_widening = int(config.get('mixing_max_widening_step', 2))
        analysis_timeout = int(config.get('analysis_timeout_seconds', 14400))
        jet_eta_cut = float(config.get('jet_eta_cut', 2.0))

        selected, start_idx, full_files, full_groups = select_group(
            scratch / 'campaign-inputs.txt.gz', group_index, group_size, data_type
        )
        summary.update(
            data_type=data_type,
            group_size_configured=group_size,
            expected_files=len(selected),
            input_start_index=start_idx,
            input_end_index_exclusive=start_idx + len(selected),
            full_dataset_files=full_files,
            full_dataset_groups=full_groups,
            bundle_member_sha256=bundle_hashes,
        )

        summary['stage'] = 'EXTRACT_PAYLOAD'
        analysis = safe_extract(scratch / 'payload.tar.gz', scratch / 'work')
        checked_files = verify_payload(analysis)
        require(digest(analysis / pair_path) == pair_sha256, 'Extracted pair table SHA256 mismatch')
        summary['payload_files_verified'] = checked_files

        (analysis / 'group_inputs.txt').write_text('\n'.join(selected) + '\n')

        env = os.environ.copy()
        env.update(
            EEC_WORKDIR=str(analysis),
            XRD_CONNECTIONWINDOW='120',
            XRD_REQUESTTIMEOUT='300',
            XRD_STREAMTIMEOUT='180',
            XRD_TIMEOUTRESOLUTION='5',
            XRD_CONNECTIONRETRY='5',
            XRD_REDIRECTLIMIT='8',
        )
        if not env.get('X509_USER_PROXY'):
            for candidate in (
                scratch / os.environ.get('X509_USER_PROXY', ''),
                Path.home() / '.credentials/cms.proxy',
            ):
                if candidate.is_file():
                    env['X509_USER_PROXY'] = str(candidate)
                    break

        summary['stage'] = 'RUNTIME_CHECK'
        rc = run_cmd(
            [
                'bash',
                'runtime.sh',
                'bash',
                '-c',
                'set -e; printf "CMSSW=%s\\nSCRAM_ARCH=%s\\n" "$CMSSW_VERSION" "$SCRAM_ARCH"; '
                'root-config --version; ldd ./eecAnalysis',
            ],
            cwd=analysis,
            env=env,
            timeout_sec=180,
            log_path=scratch / 'runtime.log',
        )
        require(rc == 0, f'runtime.sh check failed with exit code {rc}')
        require('not found' not in (scratch / 'runtime.log').read_text(errors='replace'), 'Missing shared library in ldd')

        summary['stage'] = 'EEC_ANALYSIS'
        remaining = max(300, int(deadline - time.monotonic() - 180))
        rc = run_cmd(
            [
                'bash',
                'runtime.sh',
                './eecAnalysis',
                'group_inputs.txt',
                'card.input',
                'histograms.partial.root',
                '4',
                'true',
                str(group_index),
            ],
            cwd=analysis,
            env=env,
            timeout_sec=min(analysis_timeout, remaining),
            log_path=scratch / 'analysis.log',
        )
        if rc != 0:
            tail = '\n'.join((scratch / 'analysis.log').read_text(errors='replace').splitlines()[-40:])
            raise RuntimeError(f'eecAnalysis failed (rc={rc}):\n{tail}')

        require(digest(analysis / pair_path) == pair_sha256, 'Pair table modified during execution')

        summary['stage'] = 'MIXING_LOG_QC'
        summary['mixing'] = check_mixing_log(scratch / 'analysis.log', expected_lookup, max_widening)

        summary['stage'] = 'OUTPUT_ROOT_QC'
        expected_opened = len(selected)
        rc = run_cmd(
            [
                'bash',
                'runtime.sh',
                'root',
                '-l',
                '-b',
                '-q',
                f'verify_group_output.C("histograms.partial.root","output_qc.json",{data_type},{expected_opened},-1LL,{jet_eta_cut:.6g})',
            ],
            cwd=analysis,
            env=env,
            timeout_sec=600,
            log_path=scratch / 'output_qc.log',
        )
        if rc != 0:
            tail = '\n'.join((scratch / 'output_qc.log').read_text(errors='replace').splitlines()[-30:])
            raise RuntimeError(f'verify_group_output.C failed (rc={rc}):\n{tail}')

        output_qc = json.loads((analysis / 'output_qc.json').read_text())
        require(output_qc.get('status') == 'PASS', f'Output QC status not PASS: {output_qc}')
        require(output_qc.get('covariance_class') == 'THnSparseT<TArrayD>',
                f"Expected THnSparseD covariance, got {output_qc.get('covariance_class')}")

        shutil.move(str(analysis / 'histograms.partial.root'), str(root_out_path))
        root_bytes = root_out_path.stat().st_size
        root_sha = digest(root_out_path)
        summary.update(
            status='SUCCESS',
            stage='SUCCESS',
            analyzer_invoked=True,
            histogram_output=True,
            root_file=root_out_path.name,
            root_bytes=root_bytes,
            root_sha256=root_sha,
            output_qc=output_qc,
            exit_code=0,
            elapsed_seconds=round(time.monotonic() - t0, 2),
            finished_utc=utc(),
        )
        atomic_json(summary_path, summary)
        print(json.dumps(summary), flush=True)
        return 0

    except Exception as exc:
        err_text = traceback.format_exc()
        (out_dir / f'group_{group_index:05d}.error.txt').write_text(err_text)
        summary.update(
            status='FAIL',
            error=f'{type(exc).__name__}: {exc}',
            exit_code=1,
            elapsed_seconds=round(time.monotonic() - t0, 2),
            finished_utc=utc(),
        )
        atomic_json(summary_path, summary)
        print(summary['error'], file=sys.stderr, flush=True)
        return 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign')
    parser.add_argument('attempt')
    parser.add_argument('group_index', type=int)
    parser.add_argument('bundle_sha256')
    args = parser.parse_args()

    def handle_sigterm(signum, _frame):
        raise RuntimeError(f'Worker interrupted by signal {signum}')

    signal.signal(signal.SIGTERM, handle_sigterm)
    return execute_group(args.campaign, args.attempt, args.group_index, args.bundle_sha256)


if __name__ == '__main__':
    raise SystemExit(main())
