#!/usr/bin/env python3
"""Build and offline-validate parallel Nebraska HTCondor bundles for:
  1. OO 2025 DATA (IonPhysics0-59, 299,384 forests -> 5,988 jobs @ 50 forests/job)
  2. ppRef 2024 ZeroBiasPlusForward1 DATA (8,814 forests -> 882 jobs @ 10 forests/job)

Both campaigns enforce:
  - Updated lowpt05 track-pair efficiency tables (MinTrackPtCut=0.5, MinPairTrackPt=0.5)
  - JetEtaCut = 2.0 (|eta_jet| < 2.0)
  - CentralityBinEdges = 0 30 50 90 100 (OO) / -1 100 (pp)
  - DoublePrecisionCovariance = 1 (THnSparseD jetPtUnfoldingCovariance)
  - CMSSW_15_0_11 (el9_amd64_gcc12) binary compiled in clean local /tmp scratch
  - CMS Connect -> T2_US_Nebraska HTCondor submit files verified via condor_submit -dry-run
"""
import argparse
import gzip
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

NEBRASKA_ENDPOINT = 'root://xrootd-local.unl.edu:1094'


def require(ok: bool, msg: str) -> None:
    if not ok:
        raise RuntimeError(msg)


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def normalize_url(raw: str) -> str:
    s = raw.strip()
    require(bool(s), 'Empty line in forest manifest')
    if s.startswith('/store/'):
        return f'{NEBRASKA_ENDPOINT}/{s}'
    require(s.startswith(f'{NEBRASKA_ENDPOINT}//store/'), f'Unexpected URL prefix: {s}')
    return s


def build_eec_binary(repo: Path, nebraska_dir: Path, build_root: Path, log_path: Path) -> Path:
    build_dir = build_root / 'build'
    (build_dir / 'src').mkdir(parents=True)
    shutil.copy2(repo / 'Makefile', build_dir / 'Makefile')
    shutil.copy2(repo / 'eecAnalysis.cxx', build_dir / 'eecAnalysis.cxx')
    for hdr in sorted((repo / 'src').glob('*.h')):
        shutil.copy2(hdr, build_dir / 'src' / hdr.name)
    for cxx in sorted((repo / 'src').glob('*.cxx')):
        shutil.copy2(cxx, build_dir / 'src' / cxx.name)

    env = os.environ.copy()
    env['EEC_WORKDIR'] = str(build_dir)
    cmd = [
        'bash',
        str(nebraska_dir / 'runtime.sh'),
        'bash',
        '-c',
        'set -e; root-config --version; g++ --version; make -j4; ldd ./eecAnalysis',
    ]
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open('w') as log_stream:
        rc = subprocess.run(
            cmd, env=env, stdout=log_stream, stderr=subprocess.STDOUT, timeout=600
        ).returncode
    require(rc == 0, f'CMSSW_15_0_11 build failed (rc={rc}); inspect {log_path}')
    build_log = log_path.read_text(errors='replace')
    require('not found' not in build_log, f'Missing shared library in ldd; inspect {log_path}')
    exe = build_dir / 'eecAnalysis'
    require(exe.is_file(), 'Compiled eecAnalysis binary missing')
    return exe


def write_deterministic_tar_gz(source_dir: Path, archive_path: Path, prefix: str = 'analysis') -> None:
    with gzip.GzipFile(filename='', mode='wb', fileobj=archive_path.open('wb'), mtime=0) as gz:
        with tarfile.open(mode='w', fileobj=gz, format=tarfile.PAX_FORMAT) as tar:
            root_info = tarfile.TarInfo(name=prefix)
            root_info.type = tarfile.DIRTYPE
            root_info.mode = 0o755
            root_info.uid = 0
            root_info.gid = 0
            root_info.uname = ''
            root_info.gname = ''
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
                        dinfo.uid = 0
                        dinfo.gid = 0
                        dinfo.uname = ''
                        dinfo.gname = ''
                        dinfo.mtime = 0
                        tar.addfile(dinfo)
                        seen_dirs.add(dname)

                finfo = tarfile.TarInfo(name=f'{prefix}/{rel}')
                finfo.size = file_path.stat().st_size
                finfo.mode = 0o755 if os.access(file_path, os.X_OK) else 0o644
                finfo.uid = 0
                finfo.gid = 0
                finfo.uname = ''
                finfo.gname = ''
                finfo.mtime = 0
                with file_path.open('rb') as fstream:
                    tar.addfile(finfo, fstream)


def render_condor_sub(
    campaign: str,
    batch_name: str,
    bundle_sha256: str,
    max_idle: int,
    priority: int = 0,
    x509_proxy_path: str = '/home/jesus.corral/.credentials/cms.proxy',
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
x509userproxy = {x509_proxy_path}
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
max_idle = {max_idle}
queue group_index from group-indices.txt
"""


def package_one_campaign(
    *,
    repo: Path,
    nebraska_dir: Path,
    compiled_exe: Path,
    campaign_name: str,
    batch_name: str,
    card_path: Path,
    forest_list_path: Path,
    group_size: int,
    max_idle: int,
    priority: int,
    expected_data_type: int,
    expected_centrality: str,
    out_dir: Path,
) -> dict:
    if out_dir.exists():
        shutil.rmtree(out_dir)
    (out_dir / 'logs').mkdir(parents=True)

    sys.path.insert(0, str(nebraska_dir))
    import payload_contract  # noqa: E402

    vals = payload_contract.card_values(card_path)
    require(int(vals['DataType']) == expected_data_type, f'Unexpected DataType in {card_path}')
    require(vals.get('JetEtaCut') == '2.0', f'Expected JetEtaCut 2.0 in {card_path}')
    require(vals.get('MinTrackPtCut') == '0.5', f'Expected MinTrackPtCut 0.5 in {card_path}')
    require(vals.get('MinPairTrackPt') == '0.5', f'Expected MinPairTrackPt 0.5 in {card_path}')
    require(vals.get('DoublePrecisionCovariance') == '1', f'Expected DoublePrecisionCovariance 1 in {card_path}')
    require(vals.get('CentralityBinEdges') == expected_centrality,
            f"Expected CentralityBinEdges '{expected_centrality}' in {card_path}, got '{vals.get('CentralityBinEdges')}'")
    require(vals.get('MaxEventsPerFile') == '0', f'Expected MaxEventsPerFile 0 in {card_path}')

    runtime_files_txt = out_dir / 'runtime-files.txt'
    contract_json = out_dir / 'payload-contract.json'
    rc = subprocess.run(
        [
            sys.executable,
            str(nebraska_dir / 'payload_contract.py'),
            str(repo),
            str(card_path),
            '--files-out',
            str(runtime_files_txt),
            '--report',
            str(contract_json),
        ],
        check=False,
    ).returncode
    require(rc == 0, f'payload_contract.py failed for {card_path}')

    contract = json.loads(contract_json.read_text())
    pair_path = vals['Run3TrackPairCorrectionFile']
    pair_sha256 = contract['sha256'][pair_path]

    # Normalize & validate forest list
    raw_lines = [ln for ln in forest_list_path.read_text().splitlines() if ln.strip()]
    urls = [normalize_url(ln) for ln in raw_lines]
    require(len(urls) == len(set(urls)), f'Duplicate URLs found in {forest_list_path}')
    group_count = (len(urls) + group_size - 1) // group_size
    tail_size = len(urls) - (group_count - 1) * group_size

    # Write compressed campaign-inputs.txt.gz (deterministic mtime=0)
    inputs_gz = out_dir / 'campaign-inputs.txt.gz'
    with gzip.GzipFile(filename='', mode='wb', fileobj=inputs_gz.open('wb'), compresslevel=9, mtime=0) as gz:
        gz.write(('\n'.join(urls) + '\n').encode('utf-8'))

    # Write group-indices.txt (0 .. group_count-1)
    (out_dir / 'group-indices.txt').write_text('\n'.join(str(i) for i in range(group_count)) + '\n')

    # Stage payload directory in /tmp
    with tempfile.TemporaryDirectory(prefix='eec-lowpt-payload-') as tmp_str:
        payload_stage = Path(tmp_str) / 'stage'
        (payload_stage / 'src').mkdir(parents=True)
        shutil.copy2(compiled_exe, payload_stage / 'eecAnalysis')
        os.chmod(payload_stage / 'eecAnalysis', 0o755)
        shutil.copy2(card_path, payload_stage / 'card.input')
        for helper in ('runtime.sh', 'preflight_group.C', 'verify_group_output.C'):
            shutil.copy2(nebraska_dir / helper, payload_stage / helper)
        os.chmod(payload_stage / 'runtime.sh', 0o755)
        for hdr in ('Run3JetSelectionInputs.h', 'Run3JetBranchValidation.h'):
            shutil.copy2(repo / 'src' / hdr, payload_stage / 'src' / hdr)
        shutil.copy2(contract_json, payload_stage / 'payload-contract.json')

        for rel_str in [ln.strip() for ln in runtime_files_txt.read_text().splitlines() if ln.strip()]:
            src_file = repo / rel_str
            require(src_file.is_file(), f'Missing runtime payload file: {src_file}')
            dst_file = payload_stage / rel_str
            dst_file.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src_file, dst_file)

        sha_lines = []
        for fpath in sorted(p for p in payload_stage.rglob('*') if p.is_file()):
            rel = fpath.relative_to(payload_stage).as_posix()
            sha_lines.append(f'{digest(fpath)}  {rel}\n')
        (payload_stage / 'SHA256SUMS').write_text(''.join(sha_lines))
        shutil.copy2(payload_stage / 'SHA256SUMS', out_dir / 'payload-files.sha256')

        write_deterministic_tar_gz(payload_stage, out_dir / 'payload.tar.gz', prefix='analysis')

    shutil.copy2(card_path, out_dir / 'card.input')
    shutil.copy2(nebraska_dir / 'grouped_lowpt_worker.py', out_dir / 'grouped_lowpt_worker.py')
    shutil.copy2(nebraska_dir / 'run_grouped_lowpt.sh', out_dir / 'run_grouped_lowpt.sh')
    os.chmod(out_dir / 'grouped_lowpt_worker.py', 0o755)
    os.chmod(out_dir / 'run_grouped_lowpt.sh', 0o755)

    campaign_cfg = dict(
        schema_version=1,
        campaign=campaign_name,
        data_type=expected_data_type,
        group_size=group_size,
        total_forest_files=len(urls),
        total_groups=group_count,
        final_group_files=tail_size,
        jet_eta_cut=2.0,
        centrality_bin_edges=expected_centrality,
        min_track_pt=0.5,
        min_pair_track_pt=0.5,
        double_precision_covariance=1,
        pair_path=pair_path,
        pair_sha256=pair_sha256,
        mixing_lookup_table=vals['MixingLookupTable'],
        mixing_max_widening_step=int(vals['MixingMaxWideningStep']),
        analysis_timeout_seconds=14400,
    )
    (out_dir / 'campaign-config.json').write_text(json.dumps(campaign_cfg, indent=2) + '\n')

    bundle_members = [
        'campaign-config.json',
        'campaign-inputs.txt.gz',
        'grouped_lowpt_worker.py',
        'payload.tar.gz',
    ]
    bundle_lines = [f'{digest(out_dir / name)}  {name}\n' for name in sorted(bundle_members)]
    bundle_manifest = out_dir / 'bundle.sha256'
    bundle_manifest.write_text(''.join(bundle_lines))
    bundle_sha256 = digest(bundle_manifest)

    job_sub_text = render_condor_sub(
        campaign=campaign_name,
        batch_name=batch_name,
        bundle_sha256=bundle_sha256,
        max_idle=max_idle,
        priority=priority,
    )
    (out_dir / 'job.sub').write_text(job_sub_text)

    # Validate offline HTCondor submit syntax using local lxplus X509 proxy for PEM parsing
    condor_submit = shutil.which('condor_submit') or '/usr/bin/condor_submit'
    dry_ad = out_dir / 'offline-dryrun.ad'
    local_proxy = Path(os.environ.get('X509_USER_PROXY', f'/tmp/x509up_u{os.getuid()}'))
    syntax_sub = out_dir / '.syntax-check.sub'
    syntax_sub.write_text(
        render_condor_sub(
            campaign=campaign_name,
            batch_name=batch_name,
            bundle_sha256=bundle_sha256,
            max_idle=max_idle,
            priority=priority,
            x509_proxy_path=str(local_proxy) if local_proxy.is_file() else '/home/jesus.corral/.credentials/cms.proxy',
        )
    )
    try:
        dry_proc = subprocess.run(
            [condor_submit, '-dry-run', str(dry_ad), '-maxjobs', '2', '-single-cluster', '.syntax-check.sub'],
            cwd=str(out_dir),
            capture_output=True,
            text=True,
            timeout=60,
        )
    finally:
        syntax_sub.unlink(missing_ok=True)
    require(
        dry_proc.returncode == 0 and dry_ad.is_file() and dry_ad.stat().st_size > 0,
        f'condor_submit -dry-run failed for {campaign_name}:\n{dry_proc.stdout}\n{dry_proc.stderr}',
    )
    ad_clusters = re.findall(r'^ProcId\s*=\s*(\d+)', dry_ad.read_text(), re.M)
    dry_ad.unlink(missing_ok=True)

    return dict(
        campaign=campaign_name,
        out_dir=str(out_dir),
        forest_files=len(urls),
        group_size=group_size,
        total_jobs=group_count,
        final_group_files=tail_size,
        max_idle=max_idle,
        priority=priority,
        payload_bytes=(out_dir / 'payload.tar.gz').stat().st_size,
        inputs_gz_bytes=inputs_gz.stat().st_size,
        payload_sha256=digest(out_dir / 'payload.tar.gz'),
        bundle_sha256=bundle_sha256,
        pair_path=pair_path,
        pair_sha256=pair_sha256,
        dryrun_proc_count=len(ad_clusters),
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--repo',
        type=Path,
        default=Path('/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis'),
    )
    parser.add_argument(
        '--out-root',
        type=Path,
        default=Path('/afs/cern.ch/user/j/jvelazqu/EEC_Nebraska_condor/lowpt05_eta2p0_cent100_20261205'),
    )
    parser.add_argument(
        '--oo-manifest',
        type=Path,
        default=Path('/afs/cern.ch/user/j/jvelazqu/EEC_Nebraska_condor/OOForestFiles.txt'),
    )
    parser.add_argument(
        '--ppzb-manifest',
        type=Path,
        default=Path('/afs/cern.ch/user/j/jvelazqu/EEC_Nebraska_condor/DATA/PPRefZeroBiasPlusForward1.candidates.txt'),
    )
    args = parser.parse_args()

    repo = args.repo.resolve()
    nebraska_dir = repo / 'condor' / 'nebraska'
    out_root = args.out_root.resolve()
    out_root.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix='eec-cmssw15-build-') as build_tmp:
        exe = build_eec_binary(
            repo=repo,
            nebraska_dir=nebraska_dir,
            build_root=Path(build_tmp),
            log_path=out_root / 'cmssw15_build.log',
        )

        oo_summary = package_one_campaign(
            repo=repo,
            nebraska_dir=nebraska_dir,
            compiled_exe=exe,
            campaign_name='nebraska_oo_lowpt05_eta2p0_cent100_20261205',
            batch_name='oo_lowpt05_eta2p0_cent100',
            card_path=repo / 'cards/R4/lowpt_eta2p0_cent100_20261205/OO_Data_lowpt05_eta2p0_cent0to100.input',
            forest_list_path=args.oo_manifest.resolve(),
            group_size=50,
            max_idle=1000,
            priority=10,
            expected_data_type=9,
            expected_centrality='0 30 50 90 100',
            out_dir=out_root / 'nebraska_oo_lowpt05_eta2p0_cent100_20261205',
        )

        ppzb_summary = package_one_campaign(
            repo=repo,
            nebraska_dir=nebraska_dir,
            compiled_exe=exe,
            campaign_name='nebraska_ppZB_lowpt05_eta2p0_20261205',
            batch_name='ppZB_lowpt05_eta2p0',
            card_path=repo / 'cards/R4/lowpt_eta2p0_cent100_20261205/pp_Data_ZeroBiasPlusForward1_lowpt05_eta2p0.input',
            forest_list_path=args.ppzb_manifest.resolve(),
            group_size=10,
            max_idle=400,
            priority=5,
            expected_data_type=11,
            expected_centrality='-1 100',
            out_dir=out_root / 'nebraska_ppZB_lowpt05_eta2p0_20261205',
        )

    full_report = dict(
        status='READY_TO_SUBMIT',
        submission_order=[
            'nebraska_oo_lowpt05_eta2p0_cent100_20261205',
            'nebraska_ppZB_lowpt05_eta2p0_20261205',
        ],
        oo=oo_summary,
        pp_zerobias=ppzb_summary,
    )
    (out_root / 'campaigns-summary.json').write_text(json.dumps(full_report, indent=2) + '\n')
    print(json.dumps(full_report, indent=2))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
