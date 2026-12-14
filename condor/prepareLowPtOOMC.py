#!/usr/bin/env python3
"""Freeze and submit low-pT pair derivation followed by corrected OO MC.

The 0.5-GeV minimum retains the 0.5, 1 and 2-GeV EEC thresholds in one run.
Only this new runtime snapshot is changed; existing campaigns/tables are intact.
"""
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tarfile

REPO = Path(__file__).resolve().parents[1]
TAG = 'OO_LowPt05_99M_20261130_v2'
SOURCE = Path('/afs/cern.ch/user/j/jvelazqu/condor/production/OOMC/new_mc/oomc_fullchain_20261130')
PAIR_SOURCE = Path('/afs/cern.ch/user/j/jvelazqu/condor/production/OOMC/OO_NominalPairs_99M_20261126_v1')
CONTROL = Path('/afs/cern.ch/user/j/jvelazqu/condor/production/OOMC') / TAG
PAIR_OUTPUT = Path('/eos/user/j/jvelazqu/HIN/eec-outputs/OOMC') / TAG
MC_OUTPUT = Path('/eos/user/j/jvelazqu/HIN/eec-outputs/newOOMC') / TAG
STAGE = Path('/tmp') / TAG


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024**2), b''):
            h.update(block)
    return h.hexdigest()


def save(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')


def replace(path, old, new, count=1):
    text = path.read_text()
    if text.count(old) != count:
        raise ValueError('Unexpected frozen source context: ' + str(path) + ': ' + old[:80])
    path.write_text(text.replace(old, new))


def card_setting(text, key, value):
    text, n = re.subn(r'^' + re.escape(key) + r'\s+.*$', key + ' ' + str(value), text, flags=re.M)
    return text if n else text + key + ' ' + str(value) + '\n'


def main():
    for path in (STAGE, CONTROL, PAIR_OUTPUT, MC_OUTPUT):
        if path.exists():
            raise ValueError('Use a fresh campaign namespace: ' + str(path))
    STAGE.mkdir()
    # Both archives are explicit frozen project runtimes, not filesystem trees.
    for archive in (PAIR_SOURCE / 'analysis_payload.tar.gz', SOURCE / 'fw_payload.tar.gz'):
        with tarfile.open(archive, 'r:gz') as bundle:
            bundle.extractall(STAGE, filter='data')
    analysis = STAGE / 'analysis'
    # Use the established native executable for BOTH derivation and corrected MC.
    # Refresh exact Python orchestration and source provenance within the snapshot.
    for name in ('nominal_pair_worker.py', 'frozen_input.py', 'lowPtOOMCWorker.py', 'lowPtPairStreaming.py'):
        shutil.copy2(REPO / 'condor' / name, analysis / 'condor' / name)
    for name in ('pair_counts.py', 'batch_pairs.py', 'batch_plot.py', 'plot_closure.py',
                 'preparation_contract.py', 'export_forest.py'):
        shutil.copy2(REPO / 'validation/run3Pairs' / name, analysis / 'validation/run3Pairs' / name)
    for path in (REPO / 'src').iterdir():
        if path.is_file() and path.suffix in ('.h', '.cxx'):
            shutil.copy2(path, analysis / 'src' / path.name)
    for name in ('OOEventIdentity.h',):
        if not (analysis / 'src' / name).is_file():
            raise ValueError('Required identity code missing')
    counts = analysis / 'validation/run3Pairs/pair_counts.py'
    replace(counts, 'PT=(2.,3.,4.,6.,8.,12.,20.,50.,100.,500.)',
            'PT=(.5,1.,2.,3.,4.,6.,8.,12.,20.,50.,100.,500.)')
    replace(counts, "VERSION='run3-an751-v6-32dr-lowpt'", "VERSION='run3-an751-v6-32dr-pt0p5'")
    replace(counts, "and 2 < track['pt']", "and PT[0] < track['pt']")
    replace(counts, "'track_pt_min_exclusive': 2.", "'track_pt_min_exclusive': PT[0]")
    exporter = analysis / 'validation/run3Pairs/export_forest.py'
    replace(exporter, "'MinPairTrackPt': 2,", "'MinPairTrackPt': 0.5,")
    replace(exporter, "'system': args.system, 'tracking_contract': contract,",
            "'system': args.system, 'tracking_contract': contract, 'pair_pt_min_exclusive_GeV': 0.5,")
    worker = analysis / 'condor/nominal_pair_worker.py'
    replace(worker, "or settings['MinJetPtCut'] != ['10'] or settings['MaxJetPtCut'] != ['5020']):",
            "or settings['MinJetPtCut'] != ['10'] or settings['MaxJetPtCut'] != ['5020']\n"
            "                or settings['MinPairTrackPt'] != ['0.5'] or settings['MinTrackPtCut'] != ['0.5']):")
    replace(worker, "    inputs = work / 'inputs'\n    inputs.mkdir()\n    def stage(index):\n        return stage_count(campaign, campaign_hash, index, inputs / prefix(index))",
            "    from lowPtPairStreaming import install_streaming, stage_count as streamed_stage_count\n"
            "    install_streaming()\n"
            "    inputs = work / 'inputs'\n    inputs.mkdir()\n    def stage(index):\n"
            "        return streamed_stage_count(campaign, campaign_hash, index, inputs / prefix(index))")
    replace(worker, "('.counts.json.gz', '.holdout.jsonl.gz', '.identities.bin.gz', '.receipt.json')",
            "('.counts.json.gz', '.holdout.jsonl.gz', '.identities.bin.gz', '.receipt.json', '.streamed_holdout.json')")
    replace(worker, "    table_products(result, products)\n    return {'event_counts': result['event_counts'], 'identity_audit': result['identity_audit'],",
            "    table_products(result, products)\n"
            "    save(products / 'streamed_holdout_verification.json', {\n"
            "        'status': 'FULL_BYTES_SIZE_AND_SHA256_VERIFIED_BEFORE_DELETION',\n"
            "        'records': [load(p) for p in sorted(merged.glob('*.streamed_holdout.verified.json'))]})\n"
            "    return {'event_counts': result['event_counts'], 'identity_audit': result['identity_audit'],")
    # Frozen source inputs and same physical namespace define all stages' folds.
    inputs = json.loads((SOURCE / 'inputs.json').read_text())
    old = json.loads((PAIR_SOURCE / 'manifest.json').read_text())
    if len(inputs) != 817 or sum(x['entries'] for x in inputs) != 99668000:
        raise ValueError('Wrong frozen source coverage')
    namespace = old['sample_namespace']
    tasks = [dict(system='OO', input=row['path'], file_index=i, sample_namespace=namespace,
                  entry_limit=row['entries'], input_identity=row, preparation_version='preapproval-v6',
                  scope='COMPLETE_FROZEN_SOURCE_FILE', working_point='Nominal') for i, row in enumerate(inputs)]
    save(analysis / 'tasks.json', {'profile': 'preapproval-v6', 'tasks': tasks})
    shutil.copy2(SOURCE / 'inputs.json', analysis / 'inputs.json')
    shutil.copy2(SOURCE / 'donors.json', analysis / 'donors.json')
    (analysis / 'mc_cards').mkdir(exist_ok=True)
    relative_table = 'trackCorrectionTables/OO2025/pair/' + TAG + '/trackPairEfficiencyCorrection_OO_Nominal.root'
    card_ids = []
    for original in ('OO_MC_split_Nominal_allCones', 'OO_MC_split_GenGen'):
        card_id = original + '_TrackPt05'
        card_ids.append(card_id)
        text = (SOURCE / (original + '.input')).read_text()
        text = card_setting(text, 'MinPairTrackPt', '0.5')
        text = card_setting(text, 'MinTrackPtCut', '0.5')
        text = card_setting(text, 'TrackPtBinEdgesEEC', '0.5 1 1.5 2 2.5 3 3.5 4 300')
        if 'Nominal_allCones' in original:
            # The native constructor opens the pair file even when weighting is
            # disabled. Derivation must retain the existing shipped startup map;
            # only corrected MC may reference the not-yet-derived low-pT map.
            nominal = card_setting(text, 'DisableTrackPairEfficiencyCorrection', 1)
            nominal = card_setting(nominal, 'BackgroundMethods', 0)
            startup_pair = next(line.split()[1] for line in nominal.splitlines()
                                if line.startswith('Run3TrackPairCorrectionFile '))
            if not (analysis / startup_pair).is_file():
                raise ValueError('Derivation startup pair file is absent: ' + startup_pair)
            (analysis / 'cards/nominal.input').write_text(nominal)
            text = card_setting(text, 'Run3TrackPairCorrectionFile', relative_table)
        (analysis / 'mc_cards' / (card_id + '.input')).write_text(text)
    compact = analysis / 'condor/fullchain_lowpt_worker.py'
    shutil.copy2(SOURCE / 'worker.py', compact)
    replace(compact, 'HIN/eec-outputs/newOOMC"', 'HIN/eec-outputs/newOOMC/' + TAG + '"')
    replace(compact, 'cards = ["OO_MC_split_Nominal_allCones", "OO_MC_split_GenGen"]',
            'cards = ' + json.dumps(card_ids))
    replace(compact, '            "status": "PASS",\n            "card_id": card_name,',
            '            "status": "PASS",\n'
            '            "campaign_sha256": sha256(analysis / "campaign.json"),\n'
            '            "qualified_pair_sha256": json.loads((analysis / "qualification_staged.json").read_text())["qualified_pair_sha256"],\n'
            '            "qualification_receipt_sha256": json.loads((analysis / "qualification_staged.json").read_text())["qualification_receipt_sha256"],\n'
            '            "effective_card_sha256": sha256(eff_card),\n'
            '            "track_pt_min_exclusive_GeV": 0.5,\n'
            '            "card_id": card_name,')
    runtime_files = {str(p.relative_to(analysis)): sha(p) for p in analysis.rglob('*') if p.is_file()}
    campaign = dict(old)
    campaign.update(tag=TAG, created_utc=datetime.now(timezone.utc).isoformat(),
        production_root=str(CONTROL), output_root=str(PAIR_OUTPUT),
        output_url='root://eosuser.cern.ch/' + str(PAIR_OUTPUT),
        mc_output_url='root://eosuser.cern.ch/' + str(MC_OUTPUT),
        mc_cards=card_ids, mc_pair_table_relative=relative_table,
        source_manifest=str(SOURCE / 'inputs.json'), source_manifest_sha256=sha(SOURCE / 'inputs.json'),
        task_manifest_sha256=sha(analysis / 'tasks.json'), sample_namespace=namespace,
        pair_pt_min_exclusive_GeV=.5, pair_pt_edges_GeV=[.5,1.,2.,3.,4.,6.,8.,12.,20.,50.,100.,500.],
        stored_EEC_track_thresholds_GeV=[.5,1.,2.], runtime_sha256=runtime_files,
        native_binary_sha256=sha(analysis / 'eecAnalysis'), max_active_jobs=200,
        stages=['count','train','validate','finalize','qualify','mc'],
        training_holdout_policy='FNV1a namespaced physical identity modulo2; A/hash0 trains, B/hash1 independent holdout.',
        output_policy='New MC-only namespace; no replacement or installation of existing data-correction tables.',
        qualification_policy='Supported observed holdout signal contributions for40–160GeV,0–90%,native bins intersecting0.008–0.4; not a declaration of final residual closure.',
        recovery_of='OO_LowPt05_99M_20261130_v1',
        recovery_reason='v1 count startup attempted to open future table despite disabled pair weights; v2 derivation keeps the shipped startup map with weights disabled.',
        pre_submission_native_pilot='NOT_RUN; card initialization fix checked against known successful frozen runtime',
        lowpt_resource_note='O(N^2) full-event counts; longer CPU/disk allocation. Global train streams and hashes holdout caches one-at-a-time.')
    save(analysis / 'campaign.json', campaign)
    CONTROL.mkdir()
    (CONTROL / 'logs').mkdir()
    archive = CONTROL / 'analysis_payload.tar.gz'
    with tarfile.open(archive, 'w:gz', compresslevel=6) as bundle:
        bundle.add(analysis, arcname='analysis')
    archive_sha = sha(archive)
    save(CONTROL / 'manifest.json', campaign)
    save(CONTROL / 'archive.sha256.json', {'sha256': archive_sha, 'bytes': archive.stat().st_size})
    wrapper = '''#!/bin/bash
set -eo pipefail
export XrdSecPROTOCOL=krb5,unix
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
eec_lowpt_start="$PWD"
echo 'ARCHIVE_SHA  analysis_payload.tar.gz' | sha256sum -c -
tar -xzf analysis_payload.tar.gz
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
cd /cvmfs/cms.cern.ch/el9_amd64_gcc12/cms/cmssw/CMSSW_15_0_11
eec_lowpt_runtime=$(scram runtime -sh)
eval "$eec_lowpt_runtime"
cd "$eec_lowpt_start"
case "$1" in
  mc|qualify) exec python3 analysis/condor/lowPtOOMCWorker.py "$1" "$2" --work "$eec_lowpt_start/lowpt_control" ;;
  *) cd analysis; exec python3 condor/nominal_pair_worker.py "$1" "$2" ;;
esac
'''.replace('ARCHIVE_SHA', archive_sha)
    (CONTROL / 'run.sh').write_text(wrapper)
    (CONTROL / 'run.sh').chmod(0o755)
    (CONTROL / 'stage.sub').write_text(f'''universe = vanilla
initialdir = {CONTROL}
executable = {CONTROL}/run.sh
arguments = $(stage) $(index)
log = {CONTROL}/logs/workers.log
output = {CONTROL}/logs/$(stage).$(index).$(ClusterId).$(ProcId).out
error = {CONTROL}/logs/$(stage).$(index).$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {archive}
transfer_output_files = ""
request_cpus = 1
request_memory = $(memory)MB
request_disk = $(disk)MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "$(flavour)"
+JobBatchName = "{TAG}"
+EECLowPtOOMCCampaign = "{TAG}"
+EECLowPtOOMCStage = "$(stage)"
+EECLowPtOOMCIndex = $(index)
notification = Never
queue 1
''')
    dag = ['NODE_STATUS_FILE campaign.nodes.status 30 ALWAYS-UPDATE']
    def node(name, stage, index, memory, disk, flavour):
        dag.extend([f'JOB {name} stage.sub',
            f'VARS {name} stage="{stage}" index="{index}" memory="{memory}" disk="{disk}" flavour="{flavour}"',
            f'RETRY {name} 1'])
    counts_nodes, validation_nodes, mc_nodes = [], [], []
    for i in range(817):
        name = f'C{i:04d}';counts_nodes.append(name)
        node(name,'count',i,8000,100000,'nextweek')
    node('TRAIN','train',-1,12000,120000,'nextweek')
    dag.append('PARENT ' + ' '.join(counts_nodes) + ' CHILD TRAIN')
    for i in range(817):
        name=f'V{i:04d}';validation_nodes.append(name)
        node(name,'validate',i,8000,16000,'nextweek')
    dag.append('PARENT TRAIN CHILD ' + ' '.join(validation_nodes))
    node('FINAL','finalize',-1,16000,32000,'tomorrow')
    dag.append('PARENT ' + ' '.join(validation_nodes) + ' CHILD FINAL')
    node('QUALIFY','qualify',-1,8000,8000,'workday')
    dag.append('PARENT FINAL CHILD QUALIFY')
    for i in range(817):
        name=f'M{i:04d}';mc_nodes.append(name)
        node(name,'mc',i,8000,30000,'nextweek')
    dag.append('PARENT QUALIFY CHILD ' + ' '.join(mc_nodes))
    (CONTROL / 'campaign.dag').write_text('\n'.join(dag) + '\n')
    # This is the real submission, without a local native pilot or dry run.
    command = ['condor_submit_dag','-maxjobs','200','-maxidle','200',
               '-batch-name',TAG,'campaign.dag']
    intent = {'created_utc':datetime.now(timezone.utc).isoformat(),'command':command,
              'count_jobs':817,'training_jobs':1,'holdout_jobs':817,'finalize_jobs':1,
              'support_gate_jobs':1,'corrected_MC_jobs':817,'total_jobs':2454,
              'source_events':99668000,'archive_sha256':archive_sha}
    save(CONTROL / 'submission_intent.json', intent)
    print('SUBMITTING_LOWPT_PAIR_THEN_CORRECTED_MC', flush=True)
    result = subprocess.run(command,cwd=CONTROL,capture_output=True,text=True)
    (CONTROL / 'submission.stdout').write_text(result.stdout)
    (CONTROL / 'submission.stderr').write_text(result.stderr)
    match = re.search(r'submitted to cluster (\d+)', result.stdout)
    receipt = {**intent,'returncode':result.returncode,'stdout':result.stdout,'stderr':result.stderr,
        'dag_cluster':int(match.group(1)) if match else None,'control_directory':str(CONTROL),
        'pair_output':str(PAIR_OUTPUT),'MC_output':str(MC_OUTPUT),
        'submitted_utc':datetime.now(timezone.utc).isoformat()}
    save(CONTROL / 'submission_receipt.json', receipt)
    report_dir=REPO/'output'/TAG
    report_dir.mkdir(exist_ok=False)
    save(report_dir/'submission_receipt.json',receipt)
    shutil.copy2(CONTROL/'manifest.json',report_dir/'manifest.json')
    print(json.dumps(receipt,indent=2),flush=True)
    result.check_returncode()
    if receipt['dag_cluster'] is None:
        raise RuntimeError('Submission acknowledgement uncertain; do not retry without reconciliation')


if __name__ == '__main__':
    main()
