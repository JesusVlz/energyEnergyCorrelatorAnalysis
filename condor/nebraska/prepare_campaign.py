#!/usr/bin/env python3
"""Freeze a one-forest-per-job CMS Connect factory. Does not submit jobs."""
import argparse
import json
from pathlib import Path
import shutil
import tarfile

from payload_contract import card_values
from run_campaign import digest, input_dataset, safe_path, validate_input, verify_manifest


def prepare(seed, manifest, out, start_index, max_active, max_idle=2, request_cpus=1):
    seed, manifest, out = seed.resolve(), manifest.resolve(), out.resolve()
    if out.exists():
        raise ValueError('Campaign directory already exists')
    if any(type(value) is not int or value < 1 for value in (max_active, max_idle, request_cpus)):
        raise ValueError('Materialization, idle, and CPU limits must be positive integers')
    verify_manifest(seed, seed / 'frozen.sha256')
    card = card_values(seed / 'card.input')
    if card.get('MaxEventsPerFile') != '0':
        raise ValueError('Seed must process full files')
    rows = manifest.read_text().splitlines()
    if not 0 <= start_index < len(rows) or len(rows) != len(set(rows)):
        raise ValueError('Empty selection, invalid start index, or duplicate signal forest')
    for url in rows:
        validate_input(url, int(card['DataType']))
    datasets = {input_dataset(url, int(card['DataType'])) for url in rows}
    if len(datasets) != 1:
        raise ValueError('Signal manifest mixes datasets')
    # The first-file validation and remaining-file factory share the same payload.
    with tarfile.open(seed / 'payload.tar.gz') as archive:
        for member in archive.getmembers():
            safe_path(member.name)
            if not (member.isfile() or member.isdir()):
                raise ValueError('Unsupported seed payload member')
        payload_card = archive.extractfile('./card.input').read()
        if payload_card != (seed / 'card.input').read_bytes():
            raise ValueError('Seed card differs from its packaged card')
    out.mkdir()
    (out / 'logs').mkdir()
    here = Path(__file__).resolve().parent
    for name in ('payload.tar.gz', 'run_eec.sh', 'card.input', 'source.sha256',
                 'provenance.txt', 'payload-contract.json', 'payload-files.sha256',
                 'operational-limits.json'):
        shutil.copy2(seed / name, out / name)
    for name in ('run_campaign.py', 'check_full_file.C'):
        shutil.copy2(here / name, out / name)
    (out / 'run_campaign.py').chmod(0o700)
    (out / 'campaign-inputs.txt').write_text('\n'.join(rows) + '\n')
    (out / 'job-indices.txt').write_text(''.join(f'{i}\n' for i in range(start_index, len(rows))))
    names = ('payload.tar.gz', 'campaign-inputs.txt', 'run_eec.sh', 'run_campaign.py', 'check_full_file.C')
    (out / 'bundle.sha256').write_text(''.join(f'{digest(out / name)}  {name}\n' for name in names))
    bundle_sha = digest(out / 'bundle.sha256')
    if not all(c.isalnum() or c in '_-' for c in out.name):
        raise ValueError('Unsafe campaign name')
    proxy = Path.home() / '.credentials/cms.proxy'
    submit = f'''universe = vanilla
executable = run_campaign.py
arguments = {out.name} $(ClusterId).$(ProcId) $(input_index) {bundle_sha}
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = payload.tar.gz,campaign-inputs.txt,run_eec.sh,check_full_file.C,bundle.sha256
transfer_output_files = results_$(input_index)
output = logs/job.$(ClusterId).$(ProcId).out
error = logs/job.$(ClusterId).$(ProcId).err
log = logs/cluster.$(ClusterId).log
getenv = False
+DESIRED_Sites = "T2_US_Nebraska"
requirements = (TARGET.GLIDEIN_CMSSite =?= "T2_US_Nebraska")
+ProjectName = "cms.org.cern"
+REQUIRED_OS = "rhel9"
+EECCampaign = "{out.name}"
+EECInputIndex = $(input_index)
+EECInputManifestSHA256 = "{digest(out / 'campaign-inputs.txt')}"
+EECFullDatasetFiles = {len(rows)}
request_cpus = {request_cpus}
request_memory = 4000 MB
request_disk = 6000 MB
use_x509userproxy = true
x509userproxy = {proxy}
periodic_hold = (JobStatus == 2) && ((time() - JobCurrentStartDate) > 25200)
on_exit_hold = (ExitBySignal == True) || (ExitCode != 0)
on_exit_hold_reason = "EEC full-file job failed; inspect retained diagnostics before retrying"
job_machine_attrs = GLIDEIN_CMSSite
job_machine_attrs_history_length = 1
notification = Never
max_materialize = {max_active}
max_idle = {max_idle}
queue input_index from job-indices.txt
'''
    (out / 'job.sub').write_text(submit)
    report = dict(campaign=out.name, seed=str(seed), full_dataset_files=len(rows),
                  first_queued_index=start_index, queued_files=len(rows)-start_index,
                  max_materialize=max_active, max_idle=max_idle, request_cpus=request_cpus,
                  signal_dataset=next(iter(datasets)), bundle_sha256=bundle_sha,
                  source_sha256=digest(out / 'source.sha256'),
                  input_manifest_sha256=digest(out / 'campaign-inputs.txt'),
                  mode='one full signal forest per job; existing strict pilot QC retained',
                  zero_statistics_policy='No signal/mixing activity remains a held QC failure requiring review.',
                  retry_policy=f'No automatic application retry. Held jobs remain unresolved; {max_idle} held/idle jobs can stop further materialization.',
                  submission_status='NOT_SUBMITTED',
                  required_release_check='Validate the first full forest, including all input events, or record explicit authorization for immediate bulk submission.')
    (out / 'campaign.json').write_text(json.dumps(report, indent=2) + '\n')
    (out / 'submission-inputs.sha256').write_text(''.join(
        f'{digest(out / name)}  {name}\n' for name in ('job.sub', 'job-indices.txt', 'bundle.sha256')))
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('seed', type=Path)
    parser.add_argument('manifest', type=Path)
    parser.add_argument('out', type=Path)
    parser.add_argument('--start-index', type=int, default=1)
    parser.add_argument('--max-active', type=int, required=True)
    parser.add_argument('--max-idle', type=int, default=2)
    parser.add_argument('--request-cpus', type=int, default=1)
    args = parser.parse_args()
    print(json.dumps(prepare(args.seed, args.manifest, args.out, args.start_index, args.max_active,
                             args.max_idle, args.request_cpus), indent=2))
