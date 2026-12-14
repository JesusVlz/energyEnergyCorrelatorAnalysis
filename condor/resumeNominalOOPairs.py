#!/usr/bin/env python3
"""Resume only nominal-pair postprocessing, preserving the original count payload."""
import argparse
from datetime import datetime, timezone
import difflib
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile

REPO = Path(__file__).resolve().parents[1]


def sha(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()


def save(path, data):
    Path(path).write_text(json.dumps(data, indent=2) + '\n')


def run(command, folder, log, env=None):
    result = subprocess.run(command, cwd=folder, capture_output=True, text=True, env=env)
    Path(log).write_text(result.stdout + result.stderr)
    result.check_returncode()
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('production', type=Path)
    parser.add_argument('--count-audit', type=Path, required=True)
    parser.add_argument('--tests', type=Path, required=True)
    parser.add_argument('--name', default='postprocess_v1')
    parser.add_argument('--submit', action='store_true')
    args = parser.parse_args()
    original = args.production.resolve()
    campaign = json.loads((original / 'manifest.json').read_text())
    audit = json.loads(args.count_audit.read_text())
    if (audit['status'] != 'ALL_COUNTS_COMPLETE' or audit['source_files'] != 817 or audit['event_counts']['raw'] != 99668000
            or audit['campaign_sha256'] != sha(original / 'manifest.json')):
        raise ValueError('Full original count exposure is not verified')
    if 'OK' not in args.tests.read_text() or 'FAILED' in args.tests.read_text():
        raise ValueError('Recovery tests did not pass')
    expected_archive = json.loads((original / 'control_sha256.json').read_text())['analysis_payload.tar.gz']
    archive = original / 'analysis_payload.tar.gz'
    if sha(archive) != expected_archive:
        raise ValueError('Original frozen payload changed')
    recovery = original / args.name
    recovery.mkdir(exist_ok=False)
    (recovery / 'logs').mkdir()
    (recovery / 'validation').mkdir()
    patch = REPO / 'condor/nominal_pair_worker.py'
    shutil.copy2(patch, recovery / patch.name)
    with tarfile.open(archive, 'r:gz') as handle:
        old_worker = handle.extractfile('analysis/condor/nominal_pair_worker.py').read()
    difference = ''.join(difflib.unified_diff(old_worker.decode().splitlines(True), patch.read_text().splitlines(True),
                            fromfile='original/nominal_pair_worker.py', tofile='recovery/nominal_pair_worker.py'))
    (recovery / 'worker.patch').write_text(difference)
    manifest = {'schema': 'OO-nominal-pairs-postprocess-overlay-v1', 'created_utc': datetime.now(timezone.utc).isoformat(),
        'source_campaign': campaign['tag'], 'source_campaign_sha256': audit['campaign_sha256'],
        'original_payload': str(archive), 'original_payload_sha256': expected_archive,
        'original_worker_sha256': hashlib.sha256(old_worker).hexdigest(), 'processing_worker_sha256': sha(patch),
        'repair': 'Correct global train/finalize CLI argument dispatch; preserve all scientific reducers, count products, source tasks and event folds. Record processing-worker hash in newly published receipts.',
        'source_files': 817, 'event_counts': audit['event_counts'], 'count_audit_sha256': sha(args.count_audit),
        'stages': {'train': 1, 'validate': 817, 'finalize': 1}, 'count_jobs_submitted': 0,
        'output_root': campaign['output_root'], 'max_active_jobs': 200}
    save(recovery / 'postprocess_manifest.json', manifest)
    shutil.copy2(args.count_audit, recovery / 'validation/count-audit.json')
    shutil.copy2(args.tests, recovery / 'validation/tests.log')
    wrapper = '\n'.join(['#!/bin/bash', 'set -Eeuo pipefail',
        'export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1',
        'worker_start="$PWD"', f'echo "{expected_archive}  analysis_payload.tar.gz" | sha256sum --check --status',
        f'echo "{sha(patch)}  nominal_pair_worker.py" | sha256sum --check --status',
        'tar -xzf analysis_payload.tar.gz', 'cp nominal_pair_worker.py analysis/condor/nominal_pair_worker.py',
        'source /cvmfs/cms.cern.ch/cmsset_default.sh', 'export SCRAM_ARCH=' + campaign['scram_arch'],
        'cd ' + campaign['cmssw_base'], 'worker_runtime=$(scram runtime -sh)', 'eval "$worker_runtime"',
        'cd "$worker_start/analysis"', 'exec python3 condor/nominal_pair_worker.py "$1" "$2"', ''])
    (recovery / 'run.sh').write_text(wrapper)
    (recovery / 'run.sh').chmod(0o755)
    submit = (original / 'stage.sub').read_text().replace(str(original), str(recovery))
    submit = re.sub(r'^transfer_input_files = .*$', f'transfer_input_files = {archive},{recovery / patch.name},{recovery / "postprocess_manifest.json"}', submit, flags=re.M)
    submit = submit.replace('queue 1', '+EECNominalPairRecovery = "' + args.name + '"\nqueue 1')
    (recovery / 'stage.sub').write_text(submit)
    dag = ['NODE_STATUS_FILE postprocess.nodes.status 30 ALWAYS-UPDATE']
    def node(name, stage, index, memory, disk, flavour):
        dag.extend([f'JOB {name} stage.sub', f'VARS {name} stage="{stage}" index="{index}" memory="{memory}" disk="{disk}" flavour="{flavour}"', f'RETRY {name} 1'])
    node('TRAIN', 'train', -1, 8000, 160000, 'tomorrow')
    validation = []
    for index in range(817):
        name = f'V{index:04d}'
        node(name, 'validate', index, 4000, 4000, 'workday')
        validation.append(name)
    node('FINAL', 'finalize', -1, 8000, 16000, 'workday')
    dag.extend(['PARENT TRAIN CHILD ' + ' '.join(validation), 'PARENT ' + ' '.join(validation) + ' CHILD FINAL'])
    (recovery / 'postprocess.dag').write_text('\n'.join(dag) + '\n')
    for stage, index, memory, disk, flavour in [('train', -1, 8000, 160000, 'tomorrow'), ('validate', 0, 4000, 4000, 'workday'), ('finalize', -1, 8000, 16000, 'workday')]:
        run(['condor_submit', '-dry-run', str(recovery / f'validation/{stage}.ads'), 'stage.sub',
             f'stage={stage}', f'index={index}', f'memory={memory}', f'disk={disk}', f'flavour={flavour}'], recovery, recovery / f'validation/{stage}.dryrun.log')
    with tempfile.TemporaryDirectory(prefix='eec-nominal-postprocess-parse-') as temporary:
        local = Path(temporary)
        (local / 'postprocess.dag').write_text((recovery / 'postprocess.dag').read_text().replace(' stage.sub', ' ' + str(recovery / 'stage.sub')))
        run(['condor_dagman', '-p', '0', '-f', '-l', '.', '-Dag', 'postprocess.dag', '-Lockfile', 'parser.lock', '-DryRun', '-DumpRescue', '-AutoRescue', '0'],
            local, recovery / 'validation/parser.log', {**os.environ, '_CONDOR_DAGMAN_USE_STRICT': '0', '_CONDOR_DAGMAN_STARTUP_CYCLE_DETECT': 'True'})
    run(['condor_submit_dag', '-no_submit', '-maxjobs', '200', '-maxidle', '200', '-batch-name', campaign['tag'] + '_' + args.name,
         '-append', '+EECNominalPairCampaign = "' + campaign['tag'] + '"', '-append', '+EECNominalPairRecovery = "' + args.name + '"', 'postprocess.dag'], recovery, recovery / 'validation/dag-prepare.log')
    save(recovery / 'validation/preflight.json', {'status': 'PASS', 'source_files': 817, 'raw_events': 99668000, 'nodes': 819, 'count_jobs': 0})
    save(recovery / 'control_sha256.json', {name: sha(recovery / name) for name in ['nominal_pair_worker.py', 'postprocess_manifest.json', 'run.sh', 'stage.sub', 'postprocess.dag', 'postprocess.dag.condor.sub']})
    if args.submit:
        active = subprocess.run(['condor_q', '-constraint', 'EECNominalPairCampaign == "' + campaign['tag'] + '"', '-json'], capture_output=True, text=True, check=True)
        if json.loads(active.stdout.strip() or '[]'):
            raise ValueError('Source campaign is already active; refusing overlapping recovery')
        with (recovery / 'submission_intent.json').open('x') as stream:
            json.dump({'command': ['condor_submit', '-terse', 'postprocess.dag.condor.sub'], 'created_utc': datetime.now(timezone.utc).isoformat()}, stream)
            stream.flush()
            os.fsync(stream.fileno())
        submitted = subprocess.run(['condor_submit', '-terse', 'postprocess.dag.condor.sub'], cwd=recovery, capture_output=True, text=True)
        match = re.fullmatch(r'\s*(\d+)\.0(?:\s*-\s*\1\.0)?\s*', submitted.stdout)
        receipt = {'returncode': submitted.returncode, 'stdout': submitted.stdout, 'stderr': submitted.stderr,
            'dag_cluster': int(match.group(1)) if match and submitted.returncode == 0 else None,
            'source_events': 99668000, 'count_jobs': 0, 'downstream_jobs': 819}
        save(recovery / 'submission_receipt.json', receipt)
        print(json.dumps({'production': str(recovery), **receipt}, indent=2), flush=True)
        if submitted.returncode or receipt['dag_cluster'] is None:
            raise RuntimeError('Uncertain submission; inspect durable intent before retry')
    else:
        print('PREPARED', recovery)


if __name__ == '__main__':
    main()
