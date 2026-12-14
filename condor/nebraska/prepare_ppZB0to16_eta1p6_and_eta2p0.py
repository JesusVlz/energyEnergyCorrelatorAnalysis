#!/usr/bin/env python3
"""Build and offline-validate parallel Nebraska HTCondor bundles for the refreshed
ppRef 2024 ZeroBiasPlusForward0..16 DATA manifest across two JetEtaCut campaigns:
  1. nebraska_ppZB0to16_lowpt05_eta1p6_20261208  (|eta_jet| < 1.6)
  2. nebraska_ppZB0to16_lowpt05_eta2p0_20261208  (|eta_jet| < 2.0)

Both campaigns enforce:
  - Sanitized lowpt05 track-pair efficiency table (N_eff >= 10 support mask)
  - Fixed TrackPairEfficiencyCorrector (kinematic guard + physical [0.2, 5.0] bounds)
  - MinTrackPtCut = 0.5, MinPairTrackPt = 0.5
  - DoublePrecisionCovariance = 1 (THnSparseD jetPtUnfoldingCovariance)
  - CMSSW_15_0_11 (el9_amd64_gcc12) binary compiled in clean local /tmp scratch
  - CMS Connect -> T2_US_Nebraska HTCondor submit files verified via condor_submit -dry-run
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

THIS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(THIS_DIR))
import payload_contract  # noqa: E402
from prepare_lowpt_campaigns import (  # noqa: E402
    build_eec_binary,
    digest,
    normalize_url,
    render_condor_sub,
    require,
    write_deterministic_tar_gz,
)
import gzip
import os
import re


def package_pp_eta_campaign(
    *,
    repo: Path,
    nebraska_dir: Path,
    compiled_exe: Path,
    campaign_name: str,
    batch_name: str,
    card_path: Path,
    forest_list_path: Path,
    expected_jet_eta: str,
    group_size: int,
    max_idle: int,
    priority: int,
    out_dir: Path,
) -> dict:
    if out_dir.exists():
        shutil.rmtree(out_dir)
    (out_dir / "logs").mkdir(parents=True)

    vals = payload_contract.card_values(card_path)
    require(int(vals["DataType"]) == 11, f"Expected DataType 11 in {card_path}")
    require(vals.get("JetEtaCut") == expected_jet_eta, f"Expected JetEtaCut {expected_jet_eta} in {card_path}")
    require(vals.get("MinTrackPtCut") == "0.5", f"Expected MinTrackPtCut 0.5 in {card_path}")
    require(vals.get("MinPairTrackPt") == "0.5", f"Expected MinPairTrackPt 0.5 in {card_path}")
    require(vals.get("DoublePrecisionCovariance") == "1", f"Expected DoublePrecisionCovariance 1 in {card_path}")
    require(vals.get("CentralityBinEdges") == "-1 100", f"Expected CentralityBinEdges '-1 100' in {card_path}")
    require(vals.get("MaxEventsPerFile") == "0", f"Expected MaxEventsPerFile 0 in {card_path}")

    runtime_files_txt = out_dir / "runtime-files.txt"
    contract_json = out_dir / "payload-contract.json"
    rc = subprocess.run(
        [
            sys.executable,
            str(nebraska_dir / "payload_contract.py"),
            str(repo),
            str(card_path),
            "--files-out",
            str(runtime_files_txt),
            "--report",
            str(contract_json),
        ],
        check=False,
    ).returncode
    require(rc == 0, f"payload_contract.py failed for {card_path}")

    contract = json.loads(contract_json.read_text())
    pair_path = vals["Run3TrackPairCorrectionFile"]
    pair_sha256 = contract["sha256"][pair_path]

    raw_lines = [ln for ln in forest_list_path.read_text().splitlines() if ln.strip()]
    urls = [normalize_url(ln) for ln in raw_lines]
    require(len(urls) == len(set(urls)), f"Duplicate URLs found in {forest_list_path}")
    group_count = (len(urls) + group_size - 1) // group_size
    tail_size = len(urls) - (group_count - 1) * group_size

    inputs_gz = out_dir / "campaign-inputs.txt.gz"
    with gzip.GzipFile(filename="", mode="wb", fileobj=inputs_gz.open("wb"), compresslevel=9, mtime=0) as gz:
        gz.write(("\n".join(urls) + "\n").encode("utf-8"))

    (out_dir / "group-indices.txt").write_text("\n".join(str(i) for i in range(group_count)) + "\n")

    with tempfile.TemporaryDirectory(prefix="eec-ppzb0to16-payload-") as tmp_str:
        payload_stage = Path(tmp_str) / "stage"
        (payload_stage / "src").mkdir(parents=True)
        shutil.copy2(compiled_exe, payload_stage / "eecAnalysis")
        os.chmod(payload_stage / "eecAnalysis", 0o755)
        shutil.copy2(card_path, payload_stage / "card.input")
        for helper in ("runtime.sh", "preflight_group.C", "verify_group_output.C"):
            shutil.copy2(nebraska_dir / helper, payload_stage / helper)
        os.chmod(payload_stage / "runtime.sh", 0o755)
        for hdr in ("Run3JetSelectionInputs.h", "Run3JetBranchValidation.h"):
            shutil.copy2(repo / "src" / hdr, payload_stage / "src" / hdr)
        shutil.copy2(contract_json, payload_stage / "payload-contract.json")

        for rel_str in [ln.strip() for ln in runtime_files_txt.read_text().splitlines() if ln.strip()]:
            src_file = repo / rel_str
            require(src_file.is_file(), f"Missing runtime payload file: {src_file}")
            dst_file = payload_stage / rel_str
            dst_file.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src_file, dst_file)

        sha_lines = []
        for fpath in sorted(p for p in payload_stage.rglob("*") if p.is_file()):
            rel = fpath.relative_to(payload_stage).as_posix()
            sha_lines.append(f"{digest(fpath)}  {rel}\n")
        (payload_stage / "SHA256SUMS").write_text("".join(sha_lines))
        shutil.copy2(payload_stage / "SHA256SUMS", out_dir / "payload-files.sha256")

        write_deterministic_tar_gz(payload_stage, out_dir / "payload.tar.gz", prefix="analysis")

    shutil.copy2(card_path, out_dir / "card.input")
    shutil.copy2(nebraska_dir / "grouped_lowpt_worker.py", out_dir / "grouped_lowpt_worker.py")
    shutil.copy2(nebraska_dir / "run_grouped_lowpt.sh", out_dir / "run_grouped_lowpt.sh")
    os.chmod(out_dir / "grouped_lowpt_worker.py", 0o755)
    os.chmod(out_dir / "run_grouped_lowpt.sh", 0o755)

    campaign_cfg = dict(
        schema_version=1,
        campaign=campaign_name,
        data_type=11,
        group_size=group_size,
        total_forest_files=len(urls),
        total_groups=group_count,
        final_group_files=tail_size,
        jet_eta_cut=float(expected_jet_eta),
        centrality_bin_edges="-1 100",
        min_track_pt=0.5,
        min_pair_track_pt=0.5,
        double_precision_covariance=1,
        pair_path=pair_path,
        pair_sha256=pair_sha256,
        mixing_lookup_table=vals["MixingLookupTable"],
        mixing_max_widening_step=int(vals["MixingMaxWideningStep"]),
        analysis_timeout_seconds=14400,
    )
    (out_dir / "campaign-config.json").write_text(json.dumps(campaign_cfg, indent=2) + "\n")

    bundle_members = [
        "campaign-config.json",
        "campaign-inputs.txt.gz",
        "grouped_lowpt_worker.py",
        "payload.tar.gz",
    ]
    bundle_lines = [f"{digest(out_dir / name)}  {name}\n" for name in sorted(bundle_members)]
    bundle_manifest = out_dir / "bundle.sha256"
    bundle_manifest.write_text("".join(bundle_lines))
    bundle_sha256 = digest(bundle_manifest)

    job_sub_text = render_condor_sub(
        campaign=campaign_name,
        batch_name=batch_name,
        bundle_sha256=bundle_sha256,
        max_idle=max_idle,
        priority=priority,
    )
    (out_dir / "job.sub").write_text(job_sub_text)

    condor_submit = shutil.which("condor_submit") or "/usr/bin/condor_submit"
    dry_ad = out_dir / "offline-dryrun.ad"
    local_proxy = Path(os.environ.get("X509_USER_PROXY", f"/tmp/x509up_u{os.getuid()}"))
    syntax_sub = out_dir / ".syntax-check.sub"
    syntax_sub.write_text(
        render_condor_sub(
            campaign=campaign_name,
            batch_name=batch_name,
            bundle_sha256=bundle_sha256,
            max_idle=max_idle,
            priority=priority,
            x509_proxy_path=str(local_proxy) if local_proxy.is_file() else "/home/jesus.corral/.credentials/cms.proxy",
        )
    )
    try:
        dry_proc = subprocess.run(
            [condor_submit, "-dry-run", str(dry_ad), "-maxjobs", "2", "-single-cluster", ".syntax-check.sub"],
            cwd=str(out_dir),
            capture_output=True,
            text=True,
            timeout=60,
        )
    finally:
        syntax_sub.unlink(missing_ok=True)
    require(
        dry_proc.returncode == 0 and dry_ad.is_file() and dry_ad.stat().st_size > 0,
        f"condor_submit -dry-run failed for {campaign_name}:\n{dry_proc.stdout}\n{dry_proc.stderr}",
    )
    ad_clusters = re.findall(r"^ProcId\s*=\s*(\d+)", dry_ad.read_text(), re.M)
    dry_ad.unlink(missing_ok=True)

    return dict(
        campaign=campaign_name,
        jet_eta_cut=float(expected_jet_eta),
        out_dir=str(out_dir),
        forest_files=len(urls),
        group_size=group_size,
        total_jobs=group_count,
        final_group_files=tail_size,
        max_idle=max_idle,
        priority=priority,
        payload_bytes=(out_dir / "payload.tar.gz").stat().st_size,
        inputs_gz_bytes=inputs_gz.stat().st_size,
        payload_sha256=digest(out_dir / "payload.tar.gz"),
        bundle_sha256=bundle_sha256,
        pair_path=pair_path,
        pair_sha256=pair_sha256,
        dryrun_proc_count=len(ad_clusters),
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repo",
        type=Path,
        default=Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis"),
    )
    parser.add_argument(
        "--out-root",
        type=Path,
        default=Path("/afs/cern.ch/user/j/jvelazqu/EEC_Nebraska_condor/lowpt05_ppZB0to16_eta1p6_eta2p0_20261208"),
    )
    parser.add_argument(
        "--ppzb-manifest",
        type=Path,
        default=Path(
            "/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/signalFileList/pp_ZeroBiasPlusForward0to16_Nebraska.txt"
        ),
    )
    parser.add_argument("--group-size", type=int, default=25)
    parser.add_argument("--max-idle", type=int, default=1000)
    args = parser.parse_args()

    repo = args.repo.resolve()
    nebraska_dir = repo / "condor" / "nebraska"
    out_root = args.out_root.resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    manifest = args.ppzb_manifest.resolve()
    require(manifest.is_file(), f"Missing manifest: {manifest}")

    with tempfile.TemporaryDirectory(prefix="eec-cmssw15-ppzb0to16-") as build_tmp:
        exe = build_eec_binary(
            repo=repo,
            nebraska_dir=nebraska_dir,
            build_root=Path(build_tmp),
            log_path=out_root / "cmssw15_build.log",
        )

        eta2p0_summary = package_pp_eta_campaign(
            repo=repo,
            nebraska_dir=nebraska_dir,
            compiled_exe=exe,
            campaign_name="nebraska_ppZB0to16_lowpt05_eta2p0_20261208",
            batch_name="ppZB0to16_lowpt05_eta2p0",
            card_path=repo / "cards/R4/lowpt_ppZB0to16_20261208/pp_Data_ZeroBiasPlusForward0to16_lowpt05_eta2p0.input",
            forest_list_path=manifest,
            expected_jet_eta="2.0",
            group_size=args.group_size,
            max_idle=args.max_idle,
            priority=10,
            out_dir=out_root / "nebraska_ppZB0to16_lowpt05_eta2p0_20261208",
        )

        eta1p6_summary = package_pp_eta_campaign(
            repo=repo,
            nebraska_dir=nebraska_dir,
            compiled_exe=exe,
            campaign_name="nebraska_ppZB0to16_lowpt05_eta1p6_20261208",
            batch_name="ppZB0to16_lowpt05_eta1p6",
            card_path=repo / "cards/R4/lowpt_ppZB0to16_20261208/pp_Data_ZeroBiasPlusForward0to16_lowpt05_eta1p6.input",
            forest_list_path=manifest,
            expected_jet_eta="1.6",
            group_size=args.group_size,
            max_idle=args.max_idle,
            priority=10,
            out_dir=out_root / "nebraska_ppZB0to16_lowpt05_eta1p6_20261208",
        )

    full_report = dict(
        status="READY_TO_SUBMIT",
        manifest=str(manifest),
        submission_order=[
            "nebraska_ppZB0to16_lowpt05_eta2p0_20261208",
            "nebraska_ppZB0to16_lowpt05_eta1p6_20261208",
        ],
        pp_zerobias_0to16_eta2p0=eta2p0_summary,
        pp_zerobias_0to16_eta1p6=eta1p6_summary,
    )
    (out_root / "campaigns-summary.json").write_text(json.dumps(full_report, indent=2) + "\n")
    print(json.dumps(full_report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
