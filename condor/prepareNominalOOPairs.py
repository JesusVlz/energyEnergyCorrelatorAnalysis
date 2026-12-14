#!/usr/bin/env python3
"""Prepare, install and submit a frozen 99M-event OO nominal-pair-only DAG."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tarfile

from prepareOOMC import ARCH, CMSSW, build_snapshot, veto_map_payload_files, timestamp

REPO = Path(__file__).resolve().parents[1]
SOURCE = REPO / 'projected/OOMC_20261120/provenance/input_audit/production_manifest.json'
PRODUCTION = Path('/afs/cern.ch/user/j/jvelazqu/condor/production/OOMC')
OUTPUT = Path('/eos/user/j/jvelazqu/HIN/eec-outputs/OOMC')


def sha(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()


def save(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')


def load(path):
    return json.loads(Path(path).read_text())


def executable(path, text):
    path.write_text(text)
    path.chmod(0o755)


def prepare(args):
    stage = args.stage.resolve()
    stage.mkdir(parents=True, exist_ok=False)
    source = load(args.inventory)
    inputs = source['inputs']
    if len(inputs) != 817 or sum(r['entries'] for r in inputs) != 99668000:
        raise ValueError('Expected the exact 817-file / 99,668,000-event OO sample')
    if len({r['path'] for r in inputs}) != len(inputs) or len({r['root_uuid'] for r in inputs}) != len(inputs):
        raise ValueError('Duplicate source paths or ROOT UUIDs')
    tag = args.tag or timestamp().strftime('OO_NominalPairs_99M_%Y%m%d_%H%M%S')
    if not re.fullmatch(r'[A-Za-z0-9_.-]+', tag):
        raise ValueError('Invalid campaign tag')
    production, output = args.production_root / tag, args.output_root / tag
    if production.exists() or output.exists():
        raise ValueError('Use a new production/output namespace')
    snapshot = stage / 'analysis'
    snapshot.mkdir()
    def copy(relative):
        relative = Path(relative)
        target = snapshot / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO / relative, target)
    for name in ['Makefile', 'eecAnalysis.cxx', 'condor/nominal_pair_worker.py', 'condor/frozen_input.py']:
        copy(name)
    for path in (REPO / 'src').iterdir():
        if path.is_file() and path.suffix in ('.h', '.cxx'):
            copy(path.relative_to(REPO))
    for name in ['pair_counts.py', 'batch_pairs.py', 'batch_plot.py', 'plot_closure.py', 'preparation_contract.py', 'export_forest.py']:
        copy('validation/run3Pairs/' + name)
    for relative in [
        'trackCorrectionTables/OO2025/Eff_OO_2025_Hijing_MB_Centrality_fromHihfpf_NoPU_3D_Nominal_Official_18Nov2025.root',
        'trackCorrectionTables/trackPairEfficiencyCorrection_pp2017_32DeltaRBins_2023-07-11.root',
        'jetEnergyCorrections/OO2025/Prompt25HIOO_V1_MC_L2Relative_AK4PF.txt', 'plotting/JDrawer.h']:
        copy(relative)
    card = REPO / 'cards/R4/OO/pairs/OO_Nominal_RecoReco.input'
    for relative in veto_map_payload_files(REPO, {'Nominal': card.read_text()}):
        copy(relative)
    (snapshot / 'cards').mkdir()
    # Exporter's explicit preapproval-v6 profile supplies the wider migration
    # domain; nominal tracking/Jet ID/JEC/veto and event weights are retained.
    text = re.sub(r'^DebugLevel\s+.*$', 'DebugLevel 0', card.read_text(), flags=re.M)
    (snapshot / 'cards/nominal.input').write_text(text)
    tasks = [dict(system='OO', input=row['path'], file_index=index, sample_namespace=source['sample_namespace'],
                  entry_limit=row['entries'], input_identity=row, preparation_version='preapproval-v6',
                  scope='COMPLETE_FROZEN_SOURCE_FILE', working_point='Nominal') for index, row in enumerate(inputs)]
    save(snapshot / 'tasks.json', {'profile': 'preapproval-v6', 'tasks': tasks})
    commit = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=REPO, text=True).strip()
    main = snapshot / 'eecAnalysis.cxx'
    main.write_text(main.read_text().replace('GITHASHHERE', commit + '-nominal-pairs-99M'))
    build_snapshot(snapshot, Path(CMSSW), ARCH, 2, stage / 'build.log', optimize=True)
    runtime_files = {str(p.relative_to(snapshot)): sha(p) for p in snapshot.rglob('*') if p.is_file()}
    campaign = dict(schema='OO-nominal-pairs-only-v1', tag=tag, created_utc=datetime.now(timezone.utc).isoformat(),
        production_root=str(production), output_root=str(output), output_url='root://eosuser.cern.ch/' + str(output),
        source_manifest=str(args.inventory), source_manifest_sha256=sha(args.inventory),
        source_files=817, source_events=99668000, sample_namespace=source['sample_namespace'],
        profile='preapproval-v6', nominal_only=True, task_manifest_sha256=sha(snapshot / 'tasks.json'),
        jet_export_range_GeV=[10, 5020], pair_pt_min_exclusive_GeV=2,
        pair_correction_during_derivation='DISABLED', min_raw_pairs_per_cell_and_control=10,
        training_holdout_policy='Existing FNV1a physical-event namespace/run/lumi/event modulo 2; independent holdout retained.',
        generator_weight_policy='Existing native generator factor unity; stored forest weight retained separately; native vz/OO centrality fits.',
        stages=['count', 'train', 'validate', 'finalize'], max_active_jobs=200,
        output_policy='Compact counts/identity/holdout shards; native JSONL and ROOT remain in worker scratch. Final candidate is not installed automatically.',
        cmssw_base=CMSSW, scram_arch=ARCH, git_commit=commit, runtime_sha256=runtime_files)
    save(snapshot / 'campaign.json', campaign)
    save(stage / 'manifest.json', campaign)
    shutil.copy2(REPO / 'condor/prepareNominalOOPairs.py', stage / 'prepareNominalOOPairs.py')
    shutil.copy2(REPO / 'condor/prepareOOMC.py', stage / 'prepareOOMC.py')
    print(json.dumps({'status': 'BUILT_PENDING_SMOKE', 'stage': str(stage), 'production': str(production), 'output': str(output),
                      'source_files': 817, 'source_events': 99668000, 'binary_sha256': sha(snapshot / 'eecAnalysis')}, indent=2), flush=True)


def install(args):
    stage = args.stage.resolve()
    campaign = load(stage / 'manifest.json')
    snapshot = stage / 'analysis'
    for relative, checksum in campaign['runtime_sha256'].items():
        if sha(snapshot / relative) != checksum:
            raise ValueError('Frozen runtime changed: ' + relative)
    smoke = load(stage / 'smoke/local_result.json')
    if smoke.get('status') != 'PASS' or smoke.get('smoke_events', 0) < 1000 or smoke['event_counts']['raw'] != smoke['smoke_events']:
        raise ValueError('Successful >=1000-event nominal native/count smoke required')
    production, output = Path(campaign['production_root']), Path(campaign['output_root'])
    production.mkdir(parents=True, exist_ok=False)
    (production / 'logs').mkdir()
    (production / 'validation').mkdir()
    output.mkdir(parents=True, exist_ok=False)
    for relative in ['count', 'train', 'validate', 'finalize']:
        (output / relative).mkdir()
    archive = stage / 'analysis_payload.tar.gz'
    with tarfile.open(archive, 'w:gz', compresslevel=6) as handle:
        handle.add(snapshot, arcname='analysis')
    checksum = sha(archive)
    for name in ['analysis_payload.tar.gz', 'manifest.json', 'prepareNominalOOPairs.py', 'prepareOOMC.py', 'build.log']:
        shutil.copy2(stage / name, production / name)
    shutil.copy2(stage / 'smoke/local_result.json', production / 'validation/smoke.json')
    for path in (stage / 'smoke/products').iterdir():
        if path.suffix in ('.json', '.input'):
            shutil.copy2(path, production / 'validation' / path.name)
    # The whole transferred archive is verified before any worker code executes.
    executable(production / 'run.sh', '\n'.join([
        '#!/bin/bash', 'set -Eeuo pipefail',
        'export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1',
        'worker_start="$PWD"',
        'echo ' + shlex.quote(checksum + '  analysis_payload.tar.gz') + ' | sha256sum --check --status',
        'tar -xzf analysis_payload.tar.gz', 'source /cvmfs/cms.cern.ch/cmsset_default.sh',
        'export SCRAM_ARCH=' + ARCH, 'cd ' + shlex.quote(CMSSW),
        'worker_runtime=$(scram runtime -sh)', 'eval "$worker_runtime"', 'cd "$worker_start/analysis"',
        'exec python3 condor/nominal_pair_worker.py "$1" "$2"', '']))
    submit = f'''universe = vanilla
initialdir = {production}
executable = {production}/run.sh
arguments = $(stage) $(index)
log = {production}/logs/workers.log
output = {production}/logs/$(stage).$(index).$(ClusterId).$(ProcId).out
error = {production}/logs/$(stage).$(index).$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {production}/analysis_payload.tar.gz
transfer_output_files = ""
request_cpus = 1
request_memory = $(memory)MB
request_disk = $(disk)MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "$(flavour)"
+JobBatchName = "{campaign['tag']}"
+EECNominalPairCampaign = "{campaign['tag']}"
+EECNominalPairStage = "$(stage)"
+EECNominalPairIndex = $(index)
+EECNominalPairSourceManifest = "{campaign['source_manifest_sha256']}"
on_exit_remove = True
notification = Never
queue 1
'''
    (production / 'stage.sub').write_text(submit)
    dag = ['# Nominal OO pair table only; no response, mixing or variation production.',
           'NODE_STATUS_FILE campaign.nodes.status 30 ALWAYS-UPDATE']
    count_nodes, validation_nodes = [], []
    def node(name, kind, index, memory, disk, flavour):
        dag.extend([f'JOB {name} stage.sub', f'VARS {name} stage="{kind}" index="{index}" memory="{memory}" disk="{disk}" flavour="{flavour}"',
                    f'RETRY {name} 1'])
    for index in range(817):
        name = f'C{index:04d}'
        node(name, 'count', index, 4000, 30000, 'workday')
        count_nodes.append(name)
    node('TRAIN', 'train', -1, 8000, 160000, 'tomorrow')
    dag.append('PARENT ' + ' '.join(count_nodes) + ' CHILD TRAIN')
    for index in range(817):
        name = f'V{index:04d}'
        node(name, 'validate', index, 4000, 4000, 'workday')
        validation_nodes.append(name)
    dag.append('PARENT TRAIN CHILD ' + ' '.join(validation_nodes))
    node('FINAL', 'finalize', -1, 8000, 16000, 'workday')
    dag.append('PARENT ' + ' '.join(validation_nodes) + ' CHILD FINAL')
    (production / 'campaign.dag').write_text('\n'.join(dag) + '\n')
    # Validate one submit ad per stage and parse the complete DAG independently.
    for kind, index, memory, disk, flavour in [('count', 0, 4000, 30000, 'workday'), ('train', -1, 8000, 160000, 'tomorrow'), ('validate', 0, 4000, 4000, 'workday'), ('finalize', -1, 8000, 16000, 'workday')]:
        command = ['condor_submit', '-dry-run', str(production / f'validation/{kind}.ads'), 'stage.sub',
                   f'stage={kind}', f'index={index}', f'memory={memory}', f'disk={disk}', f'flavour={flavour}']
        run = subprocess.run(command, cwd=production, capture_output=True, text=True)
        (production / f'validation/{kind}.dryrun.log').write_text(run.stdout + run.stderr)
        run.check_returncode()
        ads = (production / f'validation/{kind}.ads').read_text()
        if not re.search(r'^RequestCpus\s*=\s*1$', ads, re.M):
            raise ValueError('Unexpected CPU request in dry-run ad')
    run = subprocess.run(['condor_submit_dag', '-no_submit', '-maxjobs', '200', '-maxidle', '200',
                          '-batch-name', campaign['tag'], '-append', '+EECNominalPairCampaign = "' + campaign['tag'] + '"', 'campaign.dag'],
                         cwd=production, capture_output=True, text=True)
    (production / 'validation/dag_prepare.log').write_text(run.stdout + run.stderr)
    run.check_returncode()
    checks = {'status': 'PASS', 'count_jobs': 817, 'training_jobs': 1, 'validation_jobs': 817, 'finalization_jobs': 1,
              'total_stage_jobs': 1636, 'source_events': 99668000, 'max_active_jobs': 200,
              'archive_sha256': checksum, 'smoke': smoke}
    save(production / 'validation/submission_validation.json', checks)
    save(production / 'control_sha256.json', {name: sha(production / name) for name in
         ['manifest.json', 'analysis_payload.tar.gz', 'prepareNominalOOPairs.py', 'prepareOOMC.py', 'run.sh', 'stage.sub', 'campaign.dag', 'campaign.dag.condor.sub', 'validation/submission_validation.json']})
    shutil.copy2(production / 'manifest.json', output / 'manifest.json')
    executable(production / 'submit.sh', '#!/bin/bash\nset -euo pipefail\nexec python3 ' + shlex.quote(str(production / 'prepareNominalOOPairs.py')) + ' submit ' + shlex.quote(str(production)) + '\n')
    executable(production / 'status.sh', '#!/bin/bash\nset -euo pipefail\ncondor_q -constraint ' + shlex.quote('EECNominalPairCampaign == "' + campaign['tag'] + '"') + ' -af ClusterId ProcId JobStatus EECNominalPairStage EECNominalPairIndex\n')
    print(json.dumps({'status': 'INSTALLED_VALIDATED_NOT_SUBMITTED', 'production': str(production), 'output': str(output), 'jobs': 1636}, indent=2))


def submit(args):
    production = args.production.resolve()
    for name, expected in load(production / 'control_sha256.json').items():
        if sha(production / name) != expected:
            raise ValueError('Frozen submission control changed: ' + name)
    manifest = load(production / 'manifest.json')
    constraint = 'Owner == "jvelazqu" && (EECNominalPairCampaign =!= UNDEFINED || EECFastOOMC == "oomc_fast_20261121")'
    active = subprocess.run(['condor_q', '-constraint', constraint, '-json'], capture_output=True, text=True, check=True)
    if json.loads(active.stdout.strip() or '[]'):
        raise ValueError('Potential overlapping OO nominal work is active; reconcile before submission')
    validation = load(production / 'validation/submission_validation.json')
    if validation.get('status') != 'PASS':
        raise ValueError('Submission validation is missing')
    for name in ('full-dag-check.json', 'storage-probe.json'):
        if load(production / 'validation' / name).get('status') != 'PASS':
            raise ValueError('Required submission check did not pass: ' + name)
    intent = {'tag': manifest['tag'], 'created_utc': datetime.now(timezone.utc).isoformat(),
              'command': ['condor_submit', '-terse', 'campaign.dag.condor.sub']}
    with (production / 'submission_intent.json').open('x') as stream:
        json.dump(intent, stream, indent=2)
        stream.write('\n')
        stream.flush()
        os.fsync(stream.fileno())
    run = subprocess.run(intent['command'], cwd=production, capture_output=True, text=True)
    (production / 'submission.stdout').write_text(run.stdout)
    (production / 'submission.stderr').write_text(run.stderr)
    match = re.fullmatch(r'\s*(\d+)\.0(?:\s*-\s*\1\.0)?\s*', run.stdout)
    receipt = {'tag': manifest['tag'], 'returncode': run.returncode, 'stdout': run.stdout, 'stderr': run.stderr,
               'dag_cluster': int(match.group(1)) if run.returncode == 0 and match else None,
               'submitted_utc': datetime.now(timezone.utc).isoformat(), 'count_jobs': 817, 'events': 99668000}
    save(production / 'submission_receipt.json', receipt)
    print(json.dumps(receipt, indent=2), flush=True)
    if run.returncode or receipt['dag_cluster'] is None:
        raise RuntimeError('Submission acknowledgement uncertain; reconcile intent with scheduler before retry')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    p = commands.add_parser('prepare')
    p.add_argument('--stage', type=Path, required=True)
    p.add_argument('--tag')
    p.add_argument('--inventory', type=Path, default=SOURCE)
    p.add_argument('--production-root', type=Path, default=PRODUCTION)
    p.add_argument('--output-root', type=Path, default=OUTPUT)
    p = commands.add_parser('install')
    p.add_argument('stage', type=Path)
    p = commands.add_parser('submit')
    p.add_argument('production', type=Path)
    args = parser.parse_args()
    globals()[args.command](args)


if __name__ == '__main__':
    main()
