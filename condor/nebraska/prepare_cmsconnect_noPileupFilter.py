#!/usr/bin/env python3
"""Run ON CMS Connect (login.uscms.org) to:
  1. Copy ~/EECFW/energyEnergyCorrelatorAnalysis -> ~/EECFW_noPileupFilter/energyEnergyCorrelatorAnalysis
  2. Disable the OO pileupVertexFilter cut in HighForestReader.cxx, GeneratorLevelForestReader.cxx,
     and condor/nebraska/preflight_group.C (keeping ~/EECFW nominal completely untouched)
  3. Compile eecAnalysis in ~/EECFW_noPileupFilter/energyEnergyCorrelatorAnalysis under CMSSW_15_0_11
  4. Build & dry-run ~/EECFW_noPileupFilter/campaigns/nebraska_oo_noPileupFilter_lowpt05_eta2p0_cent100_20261205
     (5,988 parallel jobs @ 50 forests/job across all 299,384 OO forests, priority=0 so it runs
     automatically right after nominal OO priority=10 and pp ZeroBias priority=5)
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile


def require(ok: bool, msg: str) -> None:
    if not ok:
        raise RuntimeError(msg)


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


OLD_SNIPPET = """      fSkimTree->SetBranchStatus("pileupVertexFilter", 1);
      fSkimTree->SetBranchAddress("pileupVertexFilter", &fPileupFilterBit, &fPileupFilterBranch);"""

NEW_SNIPPET = """      //fSkimTree->SetBranchStatus("pileupVertexFilter", 1);
      //fSkimTree->SetBranchAddress("pileupVertexFilter", &fPileupFilterBit, &fPileupFilterBranch);
      fPileupFilterBit = 1; // No pile-up filter for OO"""


def patch_no_pileup_filter(dst_repo: Path) -> None:
    hfr = dst_repo / 'src/HighForestReader.cxx'
    hfr_text = hfr.read_text()
    if NEW_SNIPPET not in hfr_text:
        count = hfr_text.count(OLD_SNIPPET)
        require(count == 2, f'Expected 2 OO pileupVertexFilter blocks in HighForestReader.cxx, found {count}')
        hfr_text = hfr_text.replace(OLD_SNIPPET, NEW_SNIPPET)
        hfr.write_text(hfr_text)

    glfr = dst_repo / 'src/GeneratorLevelForestReader.cxx'
    glfr_text = glfr.read_text()
    if NEW_SNIPPET not in glfr_text:
        count = glfr_text.count(OLD_SNIPPET)
        require(count == 1, f'Expected 1 OOMC pileupVertexFilter block in GeneratorLevelForestReader.cxx, found {count}')
        glfr_text = glfr_text.replace(OLD_SNIPPET, NEW_SNIPPET)
        glfr.write_text(glfr_text)

    preflight = dst_repo / 'condor/nebraska/preflight_group.C'
    pf_text = preflight.read_text()
    old_pf = 'schema[4].second.insert(schema[4].second.end(), {"OOpfCoincFilterPF2Th4", "pileupVertexFilter"});'
    new_pf = 'schema[4].second.insert(schema[4].second.end(), {"OOpfCoincFilterPF2Th4"});'
    if old_pf in pf_text:
        pf_text = pf_text.replace(old_pf, new_pf)
        preflight.write_text(pf_text)
    require(new_pf in pf_text, 'Failed updating preflight_group.C for noPileupFilter')

    # Verify zero active (uncommented) pileupVertexFilter bindings remain in HighForestReader.cxx
    active_lines = [
        ln for ln in hfr.read_text().splitlines()
        if 'pileupVertexFilter' in ln and not ln.lstrip().startswith('//')
    ]
    require(not active_lines, f'Active pileupVertexFilter lines remain in HighForestReader.cxx: {active_lines}')


def write_deterministic_tar_gz(source_dir: Path, archive_path: Path, prefix: str = 'analysis') -> None:
    with gzip.GzipFile(filename='', mode='wb', fileobj=archive_path.open('wb'), mtime=0) as gz:
        with tarfile.open(mode='w', fileobj=gz, format=tarfile.PAX_FORMAT) as tar:
            root_info = tarfile.TarInfo(name=prefix)
            root_info.type = tarfile.DIRTYPE
            root_info.mode = 0o755
            root_info.mtime = 0
            tar.addfile(root_info)
            seen_dirs = {prefix}
            for file_path in sorted(p for p in source_dir.rglob('*') if p.is_file()):
                rel = file_path.relative_to(source_dir).as_posix()
                parts = rel.split('/')
                for depth in range(1, len(parts)):
                    dname = prefix + '/' + '/'.join(parts[:depth])
                    if dname not in seen_dirs:
                        dinfo = tarfile.TarInfo(name=dname)
                        dinfo.type = tarfile.DIRTYPE
                        dinfo.mode = 0o755
                        dinfo.mtime = 0
                        tar.addfile(dinfo)
                        seen_dirs.add(dname)
                finfo = tarfile.TarInfo(name=f'{prefix}/{rel}')
                finfo.size = file_path.stat().st_size
                finfo.mode = 0o755 if os.access(file_path, os.X_OK) else 0o644
                finfo.mtime = 0
                with file_path.open('rb') as fstream:
                    tar.addfile(finfo, fstream)


def render_condor_sub(
    campaign: str,
    bundle_sha256: str,
    x509_proxy: str,
    priority: int = 0,
    batch_name: str = 'oo_noPileup_lowpt05_eta2p0',
) -> str:
    return f"""universe = vanilla
batch_name = {batch_name}
executable = run_grouped_lowpt.sh
arguments = {campaign} $(ClusterId).$(ProcId) $(group_index) {bundle_sha256}
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = bundle.sha256,campaign-config.json,campaign-inputs.txt.gz,grouped_lowpt_worker.py,payload.tar.gz
transfer_output_files = results_$(group_index)
output = logs/job.$(ClusterId).$(ProcId).g$(group_index).out
error = logs/job.$(ClusterId).$(ProcId).g$(group_index).err
log = logs/job.$(ClusterId).log
getenv = False
+DESIRED_Sites = "T2_US_Nebraska"
requirements = (TARGET.GLIDEIN_CMSSite =?= "T2_US_Nebraska")
+ProjectName = "cms.org.cern"
+REQUIRED_OS = "rhel9"
use_x509userproxy = True
x509userproxy = {x509_proxy}
request_cpus = 2
request_memory = 4000
request_disk = 6000000
max_retries = 1
periodic_hold = (JobStatus == 2) && ((time() - JobCurrentStartDate) > 18000)
periodic_hold_reason = "EEC grouped lowpt worker exceeded 18000s wall-clock limit"
on_exit_hold = (ExitBySignal == True) || (ExitCode != 0)
on_exit_hold_reason = strcat("EEC grouped lowpt worker failed after retry: ExitBySignal=", string(ExitBySignal), " ExitCode=", string(ExitCode))
+EECCampaign = "{campaign}"
priority = {priority}
max_idle = 1000
queue group_index from group-indices.txt
"""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--src-repo', type=Path, default=Path.home() / 'EECFW/energyEnergyCorrelatorAnalysis')
    parser.add_argument('--dst-repo', type=Path, default=Path.home() / 'EECFW_noPileupFilter/energyEnergyCorrelatorAnalysis')
    parser.add_argument(
        '--inputs-gz',
        type=Path,
        default=Path.home() / 'EECFW/campaigns/nebraska_oo_lowpt05_eta2p0_cent100_20261205/campaign-inputs.txt.gz',
    )
    parser.add_argument(
        '--campaign-out',
        type=Path,
        default=Path.home() / 'EECFW_noPileupFilter/campaigns/nebraska_oo_noPileupFilter_lowpt05_eta2p0_cent100_20261205',
    )
    parser.add_argument(
        '--x509-proxy',
        type=str,
        default=str(Path.home() / '.credentials/cms.proxy'),
    )
    parser.add_argument('--priority', type=int, default=0)
    parser.add_argument(
        '--card-rel',
        type=str,
        default='cards/R4/lowpt_eta2p0_cent100_20261205/OO_Data_lowpt05_eta2p0_cent0to100.input',
    )
    parser.add_argument('--jet-eta', type=str, default='2.0')
    parser.add_argument('--batch-name', type=str, default='oo_noPileup_lowpt05_eta2p0')
    args = parser.parse_args()

    src_repo = args.src_repo.resolve()
    dst_repo = args.dst_repo.resolve()
    inputs_gz = args.inputs_gz.resolve()
    out_dir = args.campaign_out.resolve()
    campaign_name = out_dir.name

    require(src_repo.is_dir(), f'Missing nominal source repo on CMS Connect: {src_repo}')
    require(inputs_gz.is_file(), f'Missing OO campaign-inputs.txt.gz: {inputs_gz}')

    dst_repo.parent.mkdir(parents=True, exist_ok=True)
    rsync_cmd = [
        'rsync',
        '-a',
        '--delete',
        '--exclude=.git',
        '--exclude=projected',
        '--exclude=figures',
        '--exclude=output',
        '--exclude=archive',
        '--exclude=*.o',
        '--exclude=eecAnalysis',
        '--exclude=buildMixingLookupTable',
        f'{src_repo}/',
        f'{dst_repo}/',
    ]
    require(subprocess.run(rsync_cmd).returncode == 0, 'rsync to EECFW_noPileupFilter failed')

    patch_no_pileup_filter(dst_repo)

    # Compile eecAnalysis directly inside dst_repo under CMSSW_15_0_11
    nebraska_dir = dst_repo / 'condor/nebraska'
    build_log = dst_repo / 'build_noPileupFilter.log'
    env = os.environ.copy()
    env['EEC_WORKDIR'] = str(dst_repo)
    with build_log.open('w') as log_stream:
        rc = subprocess.run(
            [
                'bash',
                str(nebraska_dir / 'runtime.sh'),
                'bash',
                '-c',
                'set -e; make clean >/dev/null 2>&1 || true; make -j4 eecAnalysis; ldd ./eecAnalysis',
            ],
            env=env,
            stdout=log_stream,
            stderr=subprocess.STDOUT,
            timeout=600,
        ).returncode
    require(rc == 0, f'eecAnalysis compilation failed in {dst_repo}; see {build_log}')
    require('not found' not in build_log.read_text(errors='replace'), f'Missing shared lib in {build_log}')
    compiled_exe = dst_repo / 'eecAnalysis'
    require(compiled_exe.is_file(), 'Compiled eecAnalysis binary missing in EECFW_noPileupFilter')

    # Package campaign directory
    if out_dir.exists() and (out_dir / 'submission.attempted').is_file():
        print(json.dumps(dict(status='ALREADY_SUBMITTED', campaign=campaign_name, out_dir=str(out_dir))))
        return 0
    if out_dir.exists():
        shutil.rmtree(out_dir)
    (out_dir / 'logs').mkdir(parents=True)

    card_path = dst_repo / args.card_rel
    sys.path.insert(0, str(nebraska_dir))
    import payload_contract  # noqa: E402

    vals = payload_contract.card_values(card_path)
    require(vals.get('DoublePrecisionCovariance') == '1', 'Expected DoublePrecisionCovariance 1')
    require(vals.get('JetEtaCut') == args.jet_eta, f'Expected JetEtaCut {args.jet_eta}')
    require(vals.get('CentralityBinEdges') == '0 30 50 90 100', 'Expected CentralityBinEdges 0 30 50 90 100')

    runtime_files_txt = out_dir / 'runtime-files.txt'
    contract_json = out_dir / 'payload-contract.json'
    rc = subprocess.run(
        [
            sys.executable,
            str(nebraska_dir / 'payload_contract.py'),
            str(dst_repo),
            str(card_path),
            '--files-out',
            str(runtime_files_txt),
            '--report',
            str(contract_json),
        ]
    ).returncode
    require(rc == 0, 'payload_contract.py failed in EECFW_noPileupFilter')

    contract = json.loads(contract_json.read_text())
    pair_path = vals['Run3TrackPairCorrectionFile']
    pair_sha256 = contract['sha256'][pair_path]

    with gzip.open(inputs_gz, 'rt', encoding='utf-8') as gz:
        urls = [ln.strip() for ln in gz if ln.strip()]
    group_size = 50
    group_count = (len(urls) + group_size - 1) // group_size
    tail_size = len(urls) - (group_count - 1) * group_size
    shutil.copy2(inputs_gz, out_dir / 'campaign-inputs.txt.gz')
    (out_dir / 'group-indices.txt').write_text('\n'.join(str(i) for i in range(group_count)) + '\n')

    with tempfile.TemporaryDirectory(prefix='eec-nopu-stage-') as tmp_str:
        stage = Path(tmp_str) / 'stage'
        (stage / 'src').mkdir(parents=True)
        shutil.copy2(compiled_exe, stage / 'eecAnalysis')
        os.chmod(stage / 'eecAnalysis', 0o755)
        shutil.copy2(card_path, stage / 'card.input')
        for helper in ('runtime.sh', 'preflight_group.C', 'verify_group_output.C'):
            shutil.copy2(nebraska_dir / helper, stage / helper)
        os.chmod(stage / 'runtime.sh', 0o755)
        for hdr in ('Run3JetSelectionInputs.h', 'Run3JetBranchValidation.h'):
            shutil.copy2(dst_repo / 'src' / hdr, stage / 'src' / hdr)
        shutil.copy2(contract_json, stage / 'payload-contract.json')

        for rel_str in [ln.strip() for ln in runtime_files_txt.read_text().splitlines() if ln.strip()]:
            src_f = dst_repo / rel_str
            dst_f = stage / rel_str
            dst_f.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src_f, dst_f)

        sha_lines = [
            f'{digest(fpath)}  {fpath.relative_to(stage).as_posix()}\n'
            for fpath in sorted(p for p in stage.rglob('*') if p.is_file())
        ]
        (stage / 'SHA256SUMS').write_text(''.join(sha_lines))
        shutil.copy2(stage / 'SHA256SUMS', out_dir / 'payload-files.sha256')
        write_deterministic_tar_gz(stage, out_dir / 'payload.tar.gz', prefix='analysis')

    shutil.copy2(card_path, out_dir / 'card.input')
    shutil.copy2(nebraska_dir / 'grouped_lowpt_worker.py', out_dir / 'grouped_lowpt_worker.py')
    shutil.copy2(nebraska_dir / 'run_grouped_lowpt.sh', out_dir / 'run_grouped_lowpt.sh')
    os.chmod(out_dir / 'grouped_lowpt_worker.py', 0o755)
    os.chmod(out_dir / 'run_grouped_lowpt.sh', 0o755)

    cfg = dict(
        schema_version=1,
        campaign=campaign_name,
        variant='OO_noPileupFilter',
        data_type=9,
        group_size=group_size,
        total_forest_files=len(urls),
        total_groups=group_count,
        final_group_files=tail_size,
        jet_eta_cut=float(args.jet_eta),
        centrality_bin_edges='0 30 50 90 100',
        min_track_pt=0.5,
        min_pair_track_pt=0.5,
        double_precision_covariance=1,
        pileup_vertex_filter_applied=False,
        pair_path=pair_path,
        pair_sha256=pair_sha256,
        mixing_lookup_table=vals['MixingLookupTable'],
        mixing_max_widening_step=int(vals['MixingMaxWideningStep']),
        analysis_timeout_seconds=14400,
    )
    (out_dir / 'campaign-config.json').write_text(json.dumps(cfg, indent=2) + '\n')

    bundle_members = ['campaign-config.json', 'campaign-inputs.txt.gz', 'grouped_lowpt_worker.py', 'payload.tar.gz']
    bundle_manifest = out_dir / 'bundle.sha256'
    bundle_manifest.write_text(''.join(f'{digest(out_dir / m)}  {m}\n' for m in bundle_members))
    bundle_sha256 = digest(bundle_manifest)

    (out_dir / 'job.sub').write_text(
        render_condor_sub(
            campaign_name,
            bundle_sha256,
            args.x509_proxy,
            priority=args.priority,
            batch_name=args.batch_name,
        )
    )

    native_submit = '/usr/bin/condor_submit' if Path('/usr/bin/condor_submit').is_file() else (shutil.which('condor_submit') or 'condor_submit')
    dry_ad = out_dir / 'dryrun.ad'
    rc = subprocess.run(
        [native_submit, '-dry-run', str(dry_ad), '-maxjobs', '2', '-single-cluster', 'job.sub'],
        cwd=str(out_dir),
    ).returncode
    require(rc == 0 and dry_ad.is_file() and dry_ad.stat().st_size > 0, 'condor_submit -dry-run failed for noPileupFilter campaign')
    dry_ad.unlink(missing_ok=True)

    summary = dict(
        status='READY_TO_SUBMIT',
        campaign=campaign_name,
        dst_repo=str(dst_repo),
        campaign_out=str(out_dir),
        forest_files=len(urls),
        total_jobs=group_count,
        priority=args.priority,
        eecAnalysis_sha256=digest(compiled_exe),
        payload_sha256=digest(out_dir / 'payload.tar.gz'),
        bundle_sha256=bundle_sha256,
    )
    (out_dir / 'prepare-summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
