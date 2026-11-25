#!/usr/bin/env python3
"""Prepare the complete R4 OO/ppRef MC campaign; never submit or delete jobs."""
import argparse
import json
import math
from pathlib import Path
import re
import shlex
import shutil
import sys
import tarfile
import tempfile

from prepareOOMC import (ARCH, CMSSW, build_snapshot, card_settings, discover_inputs,
                        git_output, ignore_build_products, sha256, timestamp,
                        veto_map_payload_files, write_executable)

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'crab'))
from submitRun3MCComplete import cards as campaign_cards
from run3_crab import card_for, files_for

LIMITATIONS = [
    'Configured Run-3 JEC, tracking efficiency/fake/secondary/multiple-reconstruction corrections, jet ID/veto and event weights are retained.',
    'Residual pair correction is OFF; pair-preparation cards are inputs for later qualified maps, not final corrected spectra.',
    'Pair-preparation cards retain their 10000-event PER FILE cap; core cards read all entries.',
    'pp L1FastJet, unsupported JER/response smearing and data-only JEC residuals are not applied to MC.',
    'Run-3 generator/cross-section factor remains unity as in the analyzer; this production does not establish cross-section stitching.',
    'OO mixed cones use the existing four-file HIJING pool and legacy matcher, not strict reserved-donor closure.',
    'The 33 studies reuse signals; they are not independent training/validation folds. Unfolding and final subtraction are downstream.',
]


def eos_url(path):
    path = Path(path)
    if path.is_relative_to('/eos/cms'):
        host = 'eoscms.cern.ch'
    elif path.is_relative_to('/eos/user') or path.is_relative_to('/eos/home-j'):
        host = 'eosuser.cern.ch'
    else:
        raise ValueError('Unsupported EOS namespace: ' + str(path))
    return 'root://' + host + '/' + str(path)


def parallel_dag(configurations):
    return ''.join('JOB J_{id} {sample}/{id}/jobs.sub\n'.format(**c)
                   for c in configurations)


def tracking_payload(sample, selection):
    if sample == 'OOMC':
        return ('trackCorrectionTables/OO2025/Eff_OO_2025_Hijing_MB_'
                'Centrality_fromHihfpf_NoPU_3D_%s_Official_18Nov2025.root') % selection
    return 'trackCorrectionTables/pp2024/Eff_ppref_2024_Pythia_QCD_pThat15_NopU_2D_%s_Official.root' % selection


def shard_inputs(inputs, size):
    if size < 1:
        raise ValueError('Files per job must be positive')
    return [inputs[i:i + size] for i in range(0, len(inputs), size)]


def plan(repo, output, tag, files_per_job):
    samples, configurations, texts = {}, [], {}
    for sample, crab_sample in [('OOMC', 'oo-mc'), ('ppMC', 'ppref-mc')]:
        inputs = discover_inputs(Path('/eos/user/j/jvelazqu/Foresting') / sample, sample)
        selected = sum(campaign_cards(crab_sample), [])
        baseline = files_for(crab_sample, 1, 1, card_for(crab_sample, selected[0])[1])
        if set(baseline) != {item['url'] for item in inputs}:
            raise ValueError('EOS inventory differs from the CRAB input list: ' + sample)
        samples[sample] = {'inputs': inputs, 'shards': shard_inputs(inputs, files_per_job)}
        for choice in selected:
            path, scalar = card_for(crab_sample, choice)
            text = path.read_text()
            values = card_settings(text)
            if values['Run3JEC'] != ['1'] or values['ApplyJetVeto'] != ['1']:
                raise ValueError('Expected enabled Run-3 corrections: ' + path.name)
            tracking = tracking_payload(sample, values['Run3TrackSelection'][0])
            jec = ('jetEnergyCorrections/OO2025/Prompt25HIOO_V1_MC_L2Relative_AK4PF.txt'
                   if sample == 'OOMC' else
                   'jetEnergyCorrections/pp2024/Prompt24HIpp_V2_MC_L2Relative_AK4PF.txt')
            donors, mixing = [], None
            if int(values['BackgroundMethods'][0]) & 4:
                mixing = values['MixingFileList'][0]
                for line in (repo / mixing).read_text().splitlines():
                    line = line.split('#', 1)[0].strip()
                    if line:
                        source = Path(line)
                        stat = source.stat()
                        donors.append({'path': str(source), 'url': eos_url(source),
                                       'size_bytes': stat.st_size, 'mtime_ns': stat.st_mtime_ns})
                if not donors or len({p['url'] for p in donors}) != len(donors):
                    raise ValueError('Missing/duplicate mixing donors')
            for relative in (tracking, jec, values['JetVetoMapFile'][0]):
                if not (repo / relative).is_file():
                    raise ValueError('Missing correction payload: ' + relative)
            mask = int(values['FilledHistograms'][0])
            memory = 8000 if mask & (64 | 128 | 256) or donors else 4000
            largest_shard = max(sum(i['size_bytes'] for i in shard)
                                for shard in samples[sample]['shards'])
            disk = math.ceil((largest_shard + sum(i['size_bytes'] for i in donors)) / 2**20) + 6000
            config = {'id': path.stem, 'sample': sample, 'source_card': choice,
                      'card': 'cards/' + path.name, 'card_sha256': sha256(path),
                      'settings': values, 'tracking_payload': tracking, 'jec_payload': jec,
                      'donors': donors, 'mixing_list': mixing, 'memory_mb': memory,
                      'disk_mb': disk, 'job_count': len(samples[sample]['shards']),
                      'output_url': eos_url(output / sample / path.stem)}
            texts[path.stem] = text
            configurations.append(config)
    veto_map_payload_files(repo, texts)
    return {'schema_version': 1, 'tag': tag, 'created_at': timestamp().isoformat(),
            'files_per_job': files_per_job, 'samples': samples,
            'configurations': configurations, 'limitations': LIMITATIONS,
            'cmssw_base': CMSSW, 'scram_arch': ARCH}


def submission(config, target, checksum, rows_name):
    folder = target / config['sample'] / config['id']
    return f'''# Frozen R4 card {config['id']}; CERN credentials are provided by the batch service.
universe = vanilla
initialdir = {folder}
executable = {target}/run_job.sh
arguments = {config['id']} $(shard) {checksum}
log = {folder}/logs/jobs.$(ClusterId).log
output = {folder}/logs/job.$(ClusterId).$(ProcId).out
error = {folder}/logs/job.$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {target}/analysis_payload.tar.gz
transfer_output_files = ""
request_cpus = 1
request_memory = {config['memory_mb']}MB
request_disk = {config['disk_mb']}MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "workday"
+JobBatchName = "{config['id']}"
+EECRun3Campaign = "{checksum[:16]}"
+EECRun3Card = "{config['id']}"
+EECRun3Sample = "{config['sample']}"
+EECRun3Shard = $(shard)
max_retries = 2
queue shard from {folder}/{rows_name}
'''


def prepare_v6(args):
    """Extend the existing frozen runner using the reviewed baseline inventory."""
    import subprocess
    sys.path.insert(0, str(REPO/'cards'))
    from preapproval_v6 import write_catalog
    root=args.prepare_root.absolute(); target=args.target_root.absolute()
    if target.parent != Path('/afs/cern.ch/user/j/jvelazqu/condor/production'):
        raise ValueError('v6 requires a NEW child of the existing production root')
    if root.exists() and any(root.iterdir()): raise ValueError('Use a new preparation directory')
    if target.exists(): raise ValueError('Campaign control destination already exists')
    output=args.output_base/args.tag
    if output.exists(): raise ValueError('Durable output namespace already exists')
    root.mkdir(parents=True,exist_ok=True)
    catalog=write_catalog(root,args.baseline_manifest,args.pp_jet_id_off)
    old=json.loads(args.baseline_manifest.read_text())
    mixing=next(c for c in old['configurations'] if c['id']=='OO_MC_integrated_allCones_HIJING_A')
    samples={name:dict(inputs=value['inputs'],shards=shard_inputs(value['inputs'],args.files_per_job)) for name,value in old['samples'].items()}
    configs=[]
    requested=set(args.families.split(',')) if args.families else None
    if requested and requested-{r['family'] for r in catalog['cards']}:raise ValueError('Unknown family selection')
    for row in catalog['cards']:
        if requested and row['family'] not in requested:continue
        if args.samples and row['sample'] not in args.samples.split(','):continue
        c=dict(row); values=c['settings']; sample=c['sample']
        c.update(tracking_payload=tracking_payload(sample,c['working_point']),
            jec_payload='jetEnergyCorrections/OO2025/Prompt25HIOO_V1_MC_L2Relative_AK4PF.txt' if sample=='OOMC' else 'jetEnergyCorrections/pp2024/Prompt24HIpp_V2_MC_L2Relative_AK4PF.txt',
            donors=mixing['donors'] if int(values['BackgroundMethods'][0])&4 else [],
            mixing_list=values.get('MixingFileList',[None])[0],
            memory_mb=8000, disk_mb=24000, cpus=1,
            job_count=len(samples[sample]['shards']), output_url=eos_url(output/sample/c['id']))
        for path in (c['tracking_payload'],c['jec_payload'],values['JetVetoMapFile'][0]):
            if not (REPO/path).is_file(): raise ValueError('Missing correction payload: '+path)
        c['payload_sha256']={path:sha256(REPO/path) for path in (c['tracking_payload'],c['jec_payload'],values['JetVetoMapFile'][0])}
        c['submit_enabled']=not c['card'].endswith('.in') and c['family']!='P1'
        if c['family']=='P1':
            c['alias_of']=c['id'].replace('_RecoGen','_RecoReco')
            c['status']='PAIRED_EXPORT_CONTRACT'
        configs.append(c)
    commit=git_output(REPO,'rev-parse','HEAD'); status=git_output(REPO,'status','--porcelain')
    campaign=dict(schema_version=2,profile='preapproval-v6',tag=args.tag,pp_jet_id_off=args.pp_jet_id_off,
        created_at=timestamp().isoformat(), git_commit=commit,git_status=status.splitlines(),
        baseline_manifest=str(args.baseline_manifest),baseline_manifest_sha256=sha256(args.baseline_manifest),
        cmssw_base=CMSSW,scram_arch=ARCH,production_root=str(target),output_root=str(output),
        files_per_job=args.files_per_job, max_active_jobs=args.max_active_jobs,
        pilot_events_per_file=1000,production_events_per_file=0,samples=samples,configurations=configs,
        aliases=catalog['aliases'],limitations=[LIMITATIONS[i] for i in (0,1,3,4,5)]+[
            'v6 supersedes historical card caps/modes: G0 is GenGen, pp backgrounds are OFF, production reads full declared files.',
            'Physical folds and pair support/qualification are explicit downstream requirements; scheduler success is not physics qualification.',
            'Source retention, pThat/filter and calibration support below 40 GeV require the worker and physics audits.',
            'Native covariance stores within-jet second moments, not full shared-event/donor/training covariance.'])
    if args.pp_jet_id_off:
        campaign['limitations'].append('Explicit pp MC override: Run3JetID=0, including the veto Jet ID predicate. TrackMax, JEC and remaining veto pT/EM predicates stay active; OO defaults are unchanged.')
    (root/'local_changes.patch').write_text(git_output(REPO,'diff','--binary','HEAD'))
    with tempfile.TemporaryDirectory(prefix='eec-v6-build-',dir='/tmp') as scratch:
        snapshot=Path(scratch)/'analysis';snapshot.mkdir()
        for name in ('Makefile','eecAnalysis.cxx'):shutil.copy2(REPO/name,snapshot/name)
        for source in REPO.glob('card*.input'):shutil.copy2(source,snapshot/source.name)
        for name in ('src','jetEnergyCorrections','jetVetoMaps','trackCorrectionTables','mixingFileList'):
            shutil.copytree(REPO/name,snapshot/name,ignore=ignore_build_products)
        for folder in ('condor','crab','cards','plotting','validation/run3Pairs','validation/run3Unfolding','validation/run3Unfolding/batch','validation/preapproval'):
            destination=snapshot/folder;destination.mkdir(parents=True,exist_ok=True)
            for source in (REPO/folder).iterdir():
                if source.is_file() and (source.suffix in ('.py','.h','.cxx','.C','.sh') or source.name=='Makefile'):
                    shutil.copy2(source,destination/source.name)
        for name in ('cards','pilot_cards'):
            shutil.copytree(root/name,snapshot/name,dirs_exist_ok=True)
        shutil.copy2(REPO/'cards/R4/response/OO_MC_integrated_truthGuard5.input',snapshot/'cards/historical_response.input')
        main=snapshot/'eecAnalysis.cxx';main.write_text(main.read_text().replace('GITHASHHERE',commit+('-dirty' if status else '')))
        # Build using the same CMSSW/SCRAM environment as the historical workers.
        build_snapshot(snapshot,Path(CMSSW),ARCH,args.build_jobs,root/'build.log',optimize=True,keep_objects=True)
        commands=['set -eo pipefail','source /cvmfs/cms.cern.ch/cmsset_default.sh',
            'export SCRAM_ARCH='+shlex.quote(ARCH),'cd '+shlex.quote(CMSSW),
            'eval "$(scram runtime -sh)"','cd '+shlex.quote(str(snapshot)),
            'bash validation/preapproval/checkSoftware.sh']
        with (root/'software_checks.log').open('w') as log:
            log.write('\n'.join(commands)+'\n');log.flush()
            result=subprocess.run(['bash','--noprofile','--norc','-c','\n'.join(commands)],stdout=log,stderr=subprocess.STDOUT)
        if (snapshot/'software_evidence').exists():shutil.copytree(snapshot/'software_evidence',root/'software_evidence')
        if result.returncode:raise RuntimeError('Software checks failed; inspect '+str(root/'software_evidence'))
        campaign['source_sha256']={p.relative_to(snapshot).as_posix():sha256(p) for p in sorted(snapshot.rglob('*')) if p.is_file() and p.suffix in ('.py','.sh','.cxx','.h','.C','.input','.in','.txt')}
        for p in snapshot.rglob('*.o'):p.unlink()
        for p in snapshot.rglob('__pycache__'):shutil.rmtree(p)
        campaign['runtime_sha256']={p.relative_to(snapshot).as_posix():sha256(p) for p in sorted(snapshot.rglob('*')) if p.is_file()}
        campaign['build']=dict(binary_sha256=sha256(snapshot/'eecAnalysis'),projector_sha256=sha256(snapshot/'plotting/standardManager.so'),software_status='PASS')
        (snapshot/'campaign.json').write_text(json.dumps(campaign,indent=2)+'\n')
        with tarfile.open(root/'analysis_payload.tar.gz','w:gz') as archive:archive.add(snapshot,arcname='analysis')
    checksum=sha256(root/'analysis_payload.tar.gz');campaign['archive_sha256']=checksum
    (root/'analysis_payload.tar.gz.sha256').write_text(checksum+'  analysis_payload.tar.gz\n')
    shutil.copy2(REPO/'condor/runRun3MCJob.sh',root/'run_job.sh');(root/'run_job.sh').chmod(0o755)
    shutil.copy2(REPO/'condor/manageRun3MC.py',root/'manage.py')
    write_executable(root/'campaign.sh','#!/bin/bash\nset -euo pipefail\neec_dir=$(cd -- "$(dirname -- "$0")" && pwd -P)\nexec python3 "$eec_dir/manage.py" "$@"\n')
    for c in configs:
        if not c['submit_enabled']:continue
        folder=root/c['sample']/c['id'];folder.mkdir(parents=True);(folder/'logs').mkdir()
        for phase in ('pilot','production'):
            description=submission(c,target,checksum,'unused.tsv')
            description=description.replace('arguments = '+c['id']+' $(shard) '+checksum,'arguments = '+c['id']+' $(shard) '+checksum+' '+phase+' $(attempt)')
            description=description.replace('max_retries = 2','max_retries = 0\n+EECV6Phase = "'+phase+'"\n+EECV6LogicalJob = "'+c['id']+':'+phase+':$(shard)"')
            description=description[:description.index('queue shard from')]+'queue 1\n'
            (folder/(phase+'.sub')).write_text(description)
    (root/'card_catalog.json').write_text(json.dumps(dict(catalog,cards=configs),indent=2)+'\n')
    campaign['control_sha256']={p.relative_to(root).as_posix():sha256(p) for p in sorted(root.rglob('*')) if p.is_file() and p.suffix in ('.sub','.sh','.py')}
    (root/'manifest.json').write_text(json.dumps(campaign,indent=2)+'\n')
    print(json.dumps(dict(status='PREPARED_NOT_SUBMITTED',root=str(root),target=str(target),archive_sha256=checksum,configs=len(configs),max_active_jobs=args.max_active_jobs)),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepare-root', type=Path, required=True,
                        help='New empty directory to write; /tmp staging is supported')
    parser.add_argument('--target-root', type=Path,
                        default=Path('/afs/cern.ch/user/j/jvelazqu/condor/production'))
    parser.add_argument('--tag', default=timestamp().strftime('Run3MC_R4_%Y%m%d_%H%M%S'))
    parser.add_argument('--output-base', type=Path,
                        default=Path('/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu'))
    parser.add_argument('--files-per-job', type=int, default=2)
    parser.add_argument('--build-jobs', type=int, default=2)
    parser.add_argument('--list-only', action='store_true')
    parser.add_argument('--profile', choices=('historical','preapproval-v6'), default='historical')
    parser.add_argument('--baseline-manifest', type=Path, default=Path('/afs/cern.ch/user/j/jvelazqu/condor/production/manifest.json'))
    parser.add_argument('--max-active-jobs', type=int, default=12)
    parser.add_argument('--pp-jet-id-off', action='store_true', help='Explicit pp MC Jet ID-off study; OO and historical defaults unchanged')
    parser.add_argument('--samples', choices=('OOMC','ppMC','OOMC,ppMC'), help='Freeze only these v6 samples')
    parser.add_argument('--families', help='For v6, freeze only these comma-separated families')
    args = parser.parse_args()
    if not re.fullmatch('[A-Za-z0-9_]+', args.tag):
        parser.error('Tag must contain letters, numbers and underscores')
    if not str(args.target_root).startswith('/afs/') or any(
            c.isspace() for c in str(args.target_root)):
        parser.error('Target must be an absolute AFS path without whitespace')
    if args.profile != 'preapproval-v6' and (args.pp_jet_id_off or args.samples):parser.error('Sample/Jet-ID overrides require preapproval-v6')
    if args.profile == 'preapproval-v6':
        if args.max_active_jobs < 1: parser.error('Positive finite concurrency required')
        return prepare_v6(args)
    root = args.prepare_root.absolute()
    output = args.output_base / args.tag
    campaign = plan(REPO, output, args.tag, args.files_per_job)
    print(json.dumps({'tag': args.tag, 'configurations': len(campaign['configurations']),
                      'jobs': sum(c['job_count'] for c in campaign['configurations']),
                      'inputs': {k: len(v['inputs']) for k, v in campaign['samples'].items()}}),
          flush=True)
    if args.list_only:
        return
    if root.exists() and any(root.iterdir()):
        raise ValueError('Preparation directory must be empty: ' + str(root))
    if output.exists():
        raise ValueError('Output namespace already exists: ' + str(output))
    root.mkdir(parents=True, exist_ok=True)
    commit = git_output(REPO, 'rev-parse', 'HEAD')
    status = git_output(REPO, 'status', '--porcelain')
    campaign.update(git_commit=commit, git_status=status.splitlines(), prepared_only=True,
                    production_root=str(args.target_root), output_root=str(output))
    with tempfile.TemporaryDirectory(prefix='eec-r4-build-', dir='/tmp') as scratch:
        snapshot = Path(scratch) / 'analysis'
        snapshot.mkdir()
        for name in ('Makefile', 'eecAnalysis.cxx'):
            shutil.copy2(REPO / name, snapshot / name)
        for name in ('src', 'jetEnergyCorrections', 'jetVetoMaps',
                     'trackCorrectionTables', 'mixingFileList'):
            shutil.copytree(REPO / name, snapshot / name, ignore=ignore_build_products)
        (snapshot / 'condor').mkdir()
        for name in ('run3_mc_worker.py', 'frozen_input.py'):
            shutil.copy2(REPO / 'condor' / name, snapshot / 'condor' / name)
        (snapshot / 'cards').mkdir()
        (root / 'cards').mkdir()
        for config in campaign['configurations']:
            source = REPO / config['source_card']
            shutil.copy2(source, snapshot / config['card'])
            shutil.copy2(source, root / config['card'])
        main_source = snapshot / 'eecAnalysis.cxx'
        main_source.write_text(main_source.read_text().replace(
            'GITHASHHERE', commit + ('-dirty' if status else '')))
        campaign['source_sha256'] = {p.relative_to(snapshot).as_posix(): sha256(p)
                                     for p in sorted(snapshot.rglob('*')) if p.is_file()}
        print('Building once in local scratch; log:', root / 'build.log', flush=True)
        build_snapshot(snapshot, Path(CMSSW), ARCH, args.build_jobs,
                       root / 'build.log', optimize=True)
        campaign['build'] = {'compiler': 'g++ -O2', 'cmssw_base': CMSSW,
                             'scram_arch': ARCH, 'binary_sha256': sha256(snapshot / 'eecAnalysis')}
        campaign['runtime_sha256'] = {p.relative_to(snapshot).as_posix(): sha256(p)
                                      for p in sorted(snapshot.rglob('*')) if p.is_file()}
        (snapshot / 'campaign.json').write_text(json.dumps(campaign, indent=2) + '\n')
        with tarfile.open(root / 'analysis_payload.tar.gz', 'w:gz') as archive:
            archive.add(snapshot, arcname='analysis')
    checksum = sha256(root / 'analysis_payload.tar.gz')
    campaign['archive_sha256'] = checksum
    (root / 'analysis_payload.tar.gz.sha256').write_text(checksum + '  analysis_payload.tar.gz\n')
    shutil.copy2(REPO / 'condor/runRun3MCJob.sh', root / 'run_job.sh')
    (root / 'run_job.sh').chmod(0o755)
    shutil.copy2(REPO / 'condor/manageRun3MC.py', root / 'manage.py')
    write_executable(root / 'submit.sh', '#!/bin/bash\nset -euo pipefail\n'
                     'eec_dir=$(cd -- "$(dirname -- "$0")" && pwd -P)\n'
                     'exec python3 "$eec_dir/manage.py" submit "$@"\n')
    write_executable(root / 'status.sh', '#!/bin/bash\nset -euo pipefail\n'
                     'eec_dir=$(cd -- "$(dirname -- "$0")" && pwd -P)\n'
                     'exec python3 "$eec_dir/manage.py" status "$@"\n')
    write_executable(root / 'prepare.sh', '#!/bin/bash\nset -euo pipefail\nexec python3 ' +
                     shlex.quote(str(REPO / 'condor/prepareRun3MC.py')) + ' "$@"\n')
    for config in campaign['configurations']:
        folder = root / config['sample'] / config['id']
        folder.mkdir(parents=True)
        (folder / 'logs').mkdir()
        indices = list(range(config['job_count']))
        for name, rows in [('all.tsv', indices), ('pilot.tsv', indices[:1]), ('remaining.tsv', indices[1:])]:
            (folder / name).write_text('\n'.join(map(str, rows)) + '\n')
        for name, rows in [('jobs.sub', 'all.tsv'), ('pilot.sub', 'pilot.tsv'), ('remaining.sub', 'remaining.tsv')]:
            (folder / name).write_text(submission(config, args.target_root, checksum, rows))
    (root / 'campaign.dag').write_text(parallel_dag(campaign['configurations']))
    table = ['sample\tcard\tjobs\tmode\tbackgrounds\ttrack_selection\tmax_events_per_file\tmemory_mb\tdisk_mb']
    for c in campaign['configurations']:
        v = c['settings']
        table.append('\t'.join(map(str, [c['sample'], c['id'], c['job_count'],
                    v['McCorrelationType'][0], v['BackgroundMethods'][0],
                    v['Run3TrackSelection'][0], v['MaxEventsPerFile'][0],
                    c['memory_mb'], c['disk_mb']])))
    (root / 'campaign.tsv').write_text('\n'.join(table) + '\n')
    readme = REPO / 'condor/RUN3_MC.md'
    shutil.copy2(readme, root / 'README.md')
    campaign['control_sha256'] = {p.relative_to(root).as_posix(): sha256(p)
                                  for p in sorted(root.rglob('*'))
                                  if p.is_file() and (p.suffix in ('.sub', '.tsv', '.sh', '.py', '.dag'))}
    (root / 'manifest.json').write_text(json.dumps(campaign, indent=2) + '\n')
    print('Prepared only:', root, flush=True)
    print('Archive SHA256:', checksum, flush=True)


if __name__ == '__main__':
    main()
