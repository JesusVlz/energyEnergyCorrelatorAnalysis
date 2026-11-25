#!/usr/bin/env python3
"""Freeze independent per-card Condor merges and retain validated prior results."""
import argparse
import datetime as dt
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile

from mergeRun3MC import prepare, require, digest, write_json, publish, eos_url, transfer


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--production-root', type=Path, required=True)
    parser.add_argument('--name', required=True)
    args = parser.parse_args()
    require(args.name.replace('_', '').isalnum(), 'Unsafe merge name')
    root = args.production_root / args.name
    root.mkdir(exist_ok=False)
    payload = root / 'payload'
    payload.mkdir()
    (payload / 'cards').mkdir()
    (root / 'logs').mkdir()
    source = Path(__file__).resolve().parent
    is_v6=json.loads((args.production_root/'manifest.json').read_text()).get('profile')=='preapproval-v6'
    plan = prepare(args.production_root, payload, not is_v6, 'merged_' + args.name)
    if not plan['configurations']:
        print(json.dumps(dict(status='PENDING_COMPLETE_PRODUCTION',plan=str(payload/'plan.json'))));return
    for name in plan['tool_sha256']:
        shutil.copyfile(source / name, payload / name)
    for config in plan['configurations']:
        card = Path('cards') / (config['id'] + '.input')
        shutil.copyfile(config['card'], payload / card)
        config['card'] = str(card)
    plan['merge_attempt'] = args.name
    if not is_v6:
        plan['limitations'] = [*plan['limitations'],
            'ppRef outputs are PARTIAL. Missing shards include deterministic Jet ID failures; available shards may not represent the full sample. No missing-event extrapolation is applied.']
    write_json(payload / 'plan.json', plan)
    plan_hash = digest(payload / 'plan.json')
    old_root = Path(json.loads((args.production_root / 'manifest.json').read_text())['output_root']) / 'merged'
    reused, pending = [], []
    # Reuse only a validated output whose exact frozen leaf membership matches.
    for config in plan['configurations']:
        old_report = old_root / config['sample'] / config['id'] / Path(config['report_path']).name
        if not old_report.exists():
            pending.append(config)
            continue
        previous = json.loads(old_report.read_text())
        require(previous['validation_status'] == 'PASS' and
                previous['campaign'] == plan['campaign'] and
                previous['archive_sha256'] == plan['archive_sha256'] and
                previous['card_sha256'] == config['card_sha256'] and
                previous['status'] == config['status'] and
                previous['included_shards'] == config['included_shards'] and
                previous['missing_shards'] == config['missing_shards'] and
                previous['leaf_inputs'] == config['inputs'] and
                previous['expected_totals'] == config['expected_totals'],
                'Previous merge differs from frozen inputs: ' + config['id'])
        with tempfile.TemporaryDirectory(prefix='eec-reuse-') as temporary:
            scratch = Path(temporary)
            artifact = scratch / Path(config['output_path']).name
            transfer(previous['artifact']['url'], artifact)
            require(artifact.stat().st_size == previous['artifact']['size_bytes'] and
                    digest(artifact) == previous['artifact']['sha256'], 'Old merge checksum differs')
            report = dict(previous)
            report['artifact'] = dict(previous['artifact'], path=config['output_path'], url=eos_url(config['output_path']))
            report['reuse_plan_sha256'] = plan_hash
            report['relocation'] = {'original_report': str(old_report), 'original_report_sha256': digest(old_report),
                                    'original_artifact': previous['artifact'], 'root_provenance_preserved': True}
            receipt = scratch / Path(config['report_path']).name
            write_json(receipt, report)
            publish(artifact, config['output_path'])
            publish(receipt, config['report_path'])
        reused.append(config['id'])
        print('REUSED', config['id'], flush=True)
    archive = root / 'merge_payload.tar.gz'
    with tarfile.open(archive, 'w:gz') as bundle:
        for path in sorted(payload.rglob('*')):
            if path.is_file():
                bundle.add(path, arcname=str(path.relative_to(payload)))
    archive_hash = digest(archive)
    (root / 'merge_payload.tar.gz.sha256').write_text(archive_hash + '  merge_payload.tar.gz\n')
    shutil.copyfile(source / 'runRun3MCMerge.sh', root / 'run_merge.sh')
    (root / 'run_merge.sh').chmod(0o755)
    (root / 'cards.tsv').write_text(''.join(c['id']+'\n' for c in pending))
    submit = f'''universe = vanilla
initialdir = {root}
executable = {root}/run_merge.sh
arguments = $(card) {archive_hash}
log = {root}/logs/merges.$(ClusterId).log
output = {root}/logs/merge.$(ClusterId).$(ProcId).out
error = {root}/logs/merge.$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {archive}
transfer_output_files = ""
request_cpus = 1
request_memory = 8000MB
request_disk = 12000MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "workday"
+JobBatchName = "EEC_MC_card_merges_{args.name}"
+EECMergeAttempt = "{args.name}"
+EECMergePlan = "{plan_hash}"
+EECRun3Card = "$(card)"
+EECRun3Campaign = "{plan['archive_sha256'][:16]}"
on_exit_hold = (ExitBySignal == True) || (ExitCode != 0)
queue card from {root}/cards.tsv
'''
    (root / 'jobs.sub').write_text(submit)
    subprocess.run(['condor_submit', '-dry-run', str(root / 'dryrun.ads'), str(root / 'jobs.sub')], check=True)
    index = {'status': 'PREPARED', 'campaign': plan['campaign'], 'merge_attempt': args.name,
             'plan_sha256': plan_hash, 'payload_sha256': archive_hash,
             'output_root': plan['output_root'], 'independent_jobs': len(pending), 'reused_cards': reused,
             'cards': [{k: c[k] for k in ('id', 'sample', 'status', 'included_shards', 'missing_shards',
                                        'expected_shards', 'output_path', 'report_path')} for c in plan['configurations']]}
    write_json(root / 'merge_index.json', index)
    publish(payload / 'plan.json', Path(plan['output_root']) / 'merge_plan.json')
    publish(root / 'merge_index.json', Path(plan['output_root']) / 'merge_index.json')
    print(json.dumps({'prepared': str(root), 'pending': len(pending), 'reused': len(reused),
                      'output_root': plan['output_root']}), flush=True)


if __name__ == '__main__':
    main()
