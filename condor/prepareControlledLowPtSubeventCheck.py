#!/usr/bin/env python3
"""Prepare, submit, merge, and project the controlled low-pT OO/ppRef Subevent=0 vs Subevent=2 Condor check.

On every embedded OOMC shard (2 files/shard = 409 shards across the 817-file embedded OOMC sample),
each Condor worker stages the shard ONCE to local worker scratch and runs BOTH:
  1. cardEECOOMC_lowpt_signalResponse.input    (UnfoldingResponseSubeventCut = 0, WritePythiaPriorCompanion = 1)
  2. cardEECOOMC_lowpt_inclusiveControl.input  (UnfoldingResponseSubeventCut = 2, WritePythiaPriorCompanion = 1)
on the EXACT same events, jet acceptance, RejectEmbeddedOutlierJets=0, CentralityBinEdges (0 30 50 90),
and [20, 240] GeV 6-coefficient Run3JetPtWeightLogPoly. Because WritePythiaPriorCompanion=1 is enabled,
each card produces both the data-matched weighted response (jobNNNNN.root) and the generator-weight-only
companion (jobNNNNN_pythiaPrior.root) in a single pass.

Optionally also prepares/runs cardEECpp5v36TeVMC_lowpt_signalResponse.input (--include-pp) if a fresh
ppRef pure-signal low-pT response is desired alongside the existing ppMC response.

Modes:
  1) Prepare (and dry-run validate):
       python3 condor/prepareControlledLowPtSubeventCheck.py prepare \
         --control-dir /afs/cern.ch/user/$USER/condor/oo_subevent0_vs_2_check \
         --eos-out /eos/user/${USER:0:1}/$USER/HIN/eec-outputs/oo_subevent0_vs_2_check
  2) Submit to HTCondor:
       /afs/cern.ch/user/$USER/condor/oo_subevent0_vs_2_check/submit.sh
  3) Merge full + even/odd (halfA/halfB) shards and project n=1,2 responses via projectEEChistograms.C:
       python3 condor/prepareControlledLowPtSubeventCheck.py merge-and-project \
         --control-dir /afs/cern.ch/user/$USER/condor/oo_subevent0_vs_2_check \
         --projected-root /path/to/workspace/projected
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile


REPO = Path(__file__).resolve().parents[1]
DEFAULT_OOMC_DIR = Path("/eos/cms/store/group/phys_top/gkrintir/HiForest/OO2025/MC")
DEFAULT_PPMC_DIR = Path("/eos/user/j/jvelazqu/Foresting/ppMC")
CMSSW_PATH = "/cvmfs/cms.cern.ch/el9_amd64_gcc12/cms/cmssw/CMSSW_15_0_11"
SCRAM_ARCH = "el9_amd64_gcc12"
PROJECT_MASK = 40963  # 1 (events) + 2 (inclusiveJet) + 8192 (2D unfolding) + 32768 (1D jet-pT response)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def eos_xrootd_url(path: Path) -> str:
    s = str(path)
    if s.startswith("root://"):
        return s
    if s.startswith("/eos/cms/"):
        return f"root://eoscms.cern.ch/{s}"
    if s.startswith("/eos/user/") or s.startswith("/eos/home-"):
        return f"root://eosuser.cern.ch/{s}"
    if s.startswith("/store/"):
        return f"root://eoscms.cern.ch//eos/cms{s}"
    raise ValueError(f"Unsupported input path (provide /eos/... or root://... URL): {s}")


def read_card_kv(card_path: Path) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for raw in card_path.read_text().splitlines():
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        toks = line.split()
        out[toks[0]] = toks[1:]
    return out


def verify_controlled_oo_cards(sig_card: Path, inc_card: Path) -> None:
    sig = read_card_kv(sig_card)
    inc = read_card_kv(inc_card)
    if set(sig.keys()) != set(inc.keys()):
        raise ValueError("Signal and inclusive control cards do not have identical key sets")
    for k in sorted(sig.keys()):
        if k in ("SubeventCut", "UnfoldingResponseSubeventCut"):
            if sig[k] != ["0"] or inc[k] != ["2"]:
                raise ValueError(f"Expected Subevent 0 vs 2 on {k}, got {sig[k]} vs {inc[k]}")
        elif sig[k] != inc[k]:
            raise ValueError(f"Controlled card mismatch on {k}: {sig[k]} != {inc[k]}")
    if sig.get("WritePythiaPriorCompanion") != ["1"] or sig.get("JetPtWeight") != ["2"]:
        raise ValueError("Controlled cards must enable JetPtWeight 2 and WritePythiaPriorCompanion 1")


def collect_input_urls(input_list: Path | None, default_dir: Path) -> list[str]:
    if input_list is not None:
        lines = [
            ln.split("#", 1)[0].strip()
            for ln in input_list.read_text().splitlines()
            if ln.split("#", 1)[0].strip()
        ]
        if not lines:
            raise ValueError(f"Empty input list: {input_list}")
        return [eos_xrootd_url(Path(p)) if not p.startswith("root://") else p for p in lines]
    if not default_dir.is_dir():
        raise FileNotFoundError(
            f"Default EOS directory {default_dir} not mounted here; pass --oomc-list <file_of_paths_or_urls.txt>"
        )
    files = sorted(p for p in default_dir.rglob("*.root") if p.is_file())
    if not files:
        raise ValueError(f"No .root files found under {default_dir}")
    return [eos_xrootd_url(p) for p in files]


def shard_list(items: list[str], files_per_job: int) -> list[list[str]]:
    return [items[i : i + files_per_job] for i in range(0, len(items), files_per_job)]


def build_payload_tarball(repo: Path, dst_tar: Path) -> str:
    exe = repo / "eecAnalysis"
    if not exe.is_file():
        raise FileNotFoundError(
            f"Compiled {exe} not found. Run `make` inside a CMSSW_15_0_11 shell before `prepare`."
        )
    needed = [
        "eecAnalysis",
        "cardEECOOMC_lowpt_signalResponse.input",
        "cardEECOOMC_lowpt_inclusiveControl.input",
        "cardEECpp5v36TeVMC_lowpt_signalResponse.input",
        "jetVetoMaps",
        "jetEnergyCorrections",
        "trackCorrectionTables",
    ]
    with tarfile.open(dst_tar, "w:gz") as tf:
        for rel in needed:
            src = repo / rel
            if not src.exists():
                raise FileNotFoundError(f"Missing required runtime asset: {src}")
            tf.add(src, arcname=f"analysis/{rel}")
    return sha256_file(dst_tar)


def write_executable(path: Path, content: str) -> None:
    path.write_text(content)
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def cmd_prepare(args: argparse.Namespace) -> None:
    control_dir: Path = args.control_dir.resolve()
    eos_out: Path = args.eos_out.resolve()
    if control_dir.exists() and any(control_dir.iterdir()):
        raise FileExistsError(f"Control directory must be new/empty: {control_dir}")
    if eos_out.exists() and any(eos_out.iterdir()):
        raise FileExistsError(f"EOS output directory must be new/empty: {eos_out}")

    sig_card = REPO / "cardEECOOMC_lowpt_signalResponse.input"
    inc_card = REPO / "cardEECOOMC_lowpt_inclusiveControl.input"
    verify_controlled_oo_cards(sig_card, inc_card)

    oo_urls = collect_input_urls(args.oomc_list, DEFAULT_OOMC_DIR)
    oo_shards = shard_list(oo_urls, args.files_per_job)

    pp_shards: list[list[str]] = []
    if args.include_pp:
        pp_urls = collect_input_urls(args.ppmc_list, DEFAULT_PPMC_DIR)
        pp_shards = shard_list(pp_urls, args.files_per_job)

    control_dir.mkdir(parents=True, exist_ok=True)
    (control_dir / "logs").mkdir(exist_ok=True)
    (control_dir / "shards_oo").mkdir(exist_ok=True)

    payload_tar = control_dir / "analysis_payload.tar.gz"
    payload_sha = build_payload_tarball(REPO, payload_tar)
    eos_out_url = eos_xrootd_url(eos_out) if str(eos_out).startswith("/eos/") else str(eos_out)

    for idx, urls in enumerate(oo_shards):
        (control_dir / "shards_oo" / f"shard_{idx:05d}.txt").write_text("\n".join(urls) + "\n")
    (control_dir / "oo_shard_ids.txt").write_text(
        "\n".join(f"{idx:05d}" for idx in range(len(oo_shards))) + "\n"
    )

    if pp_shards:
        (control_dir / "shards_pp").mkdir(exist_ok=True)
        for idx, urls in enumerate(pp_shards):
            (control_dir / "shards_pp" / f"shard_{idx:05d}.txt").write_text("\n".join(urls) + "\n")
        (control_dir / "pp_shard_ids.txt").write_text(
            "\n".join(f"{idx:05d}" for idx in range(len(pp_shards))) + "\n"
        )

    worker_sh = f"""#!/bin/bash
set -Eeuo pipefail
MODE="$1"
SHARD="$2"
PAYLOAD_SHA="$3"
EOS_OUT_URL="$4"

SCRATCH="$(pwd -P)"
printf '%s  analysis_payload.tar.gz\\n' "$PAYLOAD_SHA" | sha256sum -c -
WORK="$(mktemp -d "$SCRATCH/eec_ctrl.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
tar -xzf analysis_payload.tar.gz -C "$WORK"

# Stage input HiForests ONCE to local worker disk so Subevent=0 and Subevent=2 read identical local bytes
mkdir -p "$WORK/inputs" "$WORK/out"
LOCAL_LIST="$WORK/local_inputs.txt"
: > "$LOCAL_LIST"
i=0
while IFS= read -r url; do
  [ -z "$url" ] && continue
  dst="$WORK/inputs/in_$(printf '%03d' "$i").root"
  xrdcp -f -s "$url" "$dst"
  echo "$dst" >> "$LOCAL_LIST"
  i=$((i + 1))
done < "shard_${{SHARD}}.txt"

set +u
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH={SCRAM_ARCH}
cd {CMSSW_PATH}
eval "$(scram runtime -sh)"
set -u

cd "$WORK/analysis"
if [ "$MODE" = "OO_PAIRED" ]; then
  ./eecAnalysis "$LOCAL_LIST" cardEECOOMC_lowpt_signalResponse.input "$WORK/out/oo_sig_job${{SHARD}}.root" 1 true
  ./eecAnalysis "$LOCAL_LIST" cardEECOOMC_lowpt_inclusiveControl.input "$WORK/out/oo_inc_job${{SHARD}}.root" 1 true
  for f in \\
    "oo_sig_job${{SHARD}}.root" \\
    "oo_sig_job${{SHARD}}_pythiaPrior.root" \\
    "oo_inc_job${{SHARD}}.root" \\
    "oo_inc_job${{SHARD}}_pythiaPrior.root"; do
    test -s "$WORK/out/$f"
    if [[ "$EOS_OUT_URL" == root://* ]]; then
      xrdcp -f -s "$WORK/out/$f" "${{EOS_OUT_URL}}/OOMC_shards/$f"
    else
      mkdir -p "${{EOS_OUT_URL}}/OOMC_shards"
      cp -f "$WORK/out/$f" "${{EOS_OUT_URL}}/OOMC_shards/$f"
    fi
  done
elif [ "$MODE" = "PP_SIGNAL" ]; then
  ./eecAnalysis "$LOCAL_LIST" cardEECpp5v36TeVMC_lowpt_signalResponse.input "$WORK/out/pp_sig_job${{SHARD}}.root" 1 true
  for f in "pp_sig_job${{SHARD}}.root" "pp_sig_job${{SHARD}}_pythiaPrior.root"; do
    test -s "$WORK/out/$f"
    if [[ "$EOS_OUT_URL" == root://* ]]; then
      xrdcp -f -s "$WORK/out/$f" "${{EOS_OUT_URL}}/ppMC_shards/$f"
    else
      mkdir -p "${{EOS_OUT_URL}}/ppMC_shards"
      cp -f "$WORK/out/$f" "${{EOS_OUT_URL}}/ppMC_shards/$f"
    fi
  done
else
  echo "Unknown mode: $MODE" >&2
  exit 64
fi
"""
    write_executable(control_dir / "run_worker.sh", worker_sh)

    oo_sub = f"""universe = vanilla
initialdir = {control_dir}
executable = {control_dir}/run_worker.sh
arguments = OO_PAIRED $(shard) {payload_sha} {eos_out_url}
log = {control_dir}/logs/oo_paired.$(ClusterId).log
output = {control_dir}/logs/oo_paired.$(ClusterId).$(shard).out
error = {control_dir}/logs/oo_paired.$(ClusterId).$(shard).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {control_dir}/analysis_payload.tar.gz,{control_dir}/shards_oo/shard_$(shard).txt
transfer_output_files = ""
request_cpus = 1
request_memory = 6000MB
request_disk = 18000MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "{args.job_flavour}"
+JobBatchName = "EEC_OO_Subevent0vs2_Controlled"
max_retries = 2
queue shard from {control_dir}/oo_shard_ids.txt
"""
    (control_dir / "oo_paired.sub").write_text(oo_sub)

    submit_lines = [
        "#!/bin/bash",
        "set -Eeuo pipefail",
        f'cd "{control_dir}"',
        'condor_submit "$@" oo_paired.sub',
    ]
    if pp_shards:
        pp_sub = f"""universe = vanilla
initialdir = {control_dir}
executable = {control_dir}/run_worker.sh
arguments = PP_SIGNAL $(shard) {payload_sha} {eos_out_url}
log = {control_dir}/logs/pp_signal.$(ClusterId).log
output = {control_dir}/logs/pp_signal.$(ClusterId).$(shard).out
error = {control_dir}/logs/pp_signal.$(ClusterId).$(shard).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {control_dir}/analysis_payload.tar.gz,{control_dir}/shards_pp/shard_$(shard).txt
transfer_output_files = ""
request_cpus = 1
request_memory = 4000MB
request_disk = 14000MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "{args.job_flavour}"
+JobBatchName = "EEC_pp_Subevent0_Signal"
max_retries = 2
queue shard from {control_dir}/pp_shard_ids.txt
"""
        (control_dir / "pp_signal.sub").write_text(pp_sub)
        submit_lines.append('condor_submit "$@" pp_signal.sub')

    write_executable(control_dir / "submit.sh", "\n".join(submit_lines) + "\n")

    manifest = {
        "repo_head": subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True).strip(),
        "payload_sha256": payload_sha,
        "files_per_job": args.files_per_job,
        "oo_file_count": len(oo_urls),
        "oo_shard_count": len(oo_shards),
        "pp_shard_count": len(pp_shards),
        "eos_out": str(eos_out),
        "eos_out_url": eos_out_url,
        "cards": {
            "oo_signal": {"file": sig_card.name, "sha256": sha256_file(sig_card)},
            "oo_inclusive_control": {"file": inc_card.name, "sha256": sha256_file(inc_card)},
        },
    }
    (control_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(
        f"[prepare] Ready in {control_dir}: {len(oo_shards)} paired OO shards ({len(oo_urls)} files). "
        f"Dry-run with `{control_dir}/submit.sh -dry-run /tmp/dry.ad`, then submit with `{control_dir}/submit.sh`."
    )


def run_hadd(target: Path, inputs: list[Path]) -> None:
    missing = [str(p) for p in inputs if not p.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing {len(missing)} shard outputs (first: {missing[0]})")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="hadd_ctrl_") as td:
        tmp_out = Path(td) / target.name
        subprocess.run(["hadd", "-f", "-k", str(tmp_out), *[str(p) for p in inputs]], check=True)
        shutil.copy2(tmp_out, target)


def run_project_macro(raw_merged: Path, dst_projected: Path, power: int) -> None:
    dst_projected.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="proj_ctrl_") as td:
        tmp_out = Path(td) / dst_projected.name
        macro = f'plotting/projectEEChistograms.C("{raw_merged}","{tmp_out}",{PROJECT_MASK},{power})'
        subprocess.run(["root", "-l", "-b", "-q", macro], cwd=REPO, check=True)
        shutil.copy2(tmp_out, dst_projected)


def cmd_merge_and_project(args: argparse.Namespace) -> None:
    control_dir: Path = args.control_dir.resolve()
    manifest = json.loads((control_dir / "manifest.json").read_text())
    eos_out = Path(manifest["eos_out"])
    n_oo = int(manifest["oo_shard_count"])
    oo_shard_dir = eos_out / "OOMC_shards"
    merged_dir = eos_out / "merged"
    proj_root: Path = args.projected_root.resolve()

    subprocess.run(["make", "-C", str(REPO / "plotting")], check=True)

    for prefix, sub_dir_name in [
        ("oo_sig", "MC_responses_signal"),
        ("oo_inc", "MC_responses_inclusiveControl"),
    ]:
        dm_all = [oo_shard_dir / f"{prefix}_job{i:05d}.root" for i in range(n_oo)]
        dm_even = [oo_shard_dir / f"{prefix}_job{i:05d}.root" for i in range(0, n_oo, 2)]
        dm_odd = [oo_shard_dir / f"{prefix}_job{i:05d}.root" for i in range(1, n_oo, 2)]
        py_all = [oo_shard_dir / f"{prefix}_job{i:05d}_pythiaPrior.root" for i in range(n_oo)]

        m_dm = merged_dir / f"{prefix}_wgen_dataMatched_merged.root"
        m_ha = merged_dir / f"{prefix}_wgen_dataMatched_halfA_merged.root"
        m_hb = merged_dir / f"{prefix}_wgen_dataMatched_halfB_merged.root"
        m_py = merged_dir / f"{prefix}_wgen_pythiaPrior_merged.root"

        print(f"[merge] Merging {prefix} ({n_oo} shards: {len(dm_even)} halfA + {len(dm_odd)} halfB)...", flush=True)
        run_hadd(m_dm, dm_all)
        run_hadd(m_ha, dm_even)
        run_hadd(m_hb, dm_odd)
        run_hadd(m_py, py_all)

        out_proj = proj_root / sub_dir_name
        for pwr in (1, 2):
            run_project_macro(m_dm, out_proj / f"OO_lowpt_wgen_dataMatched_n{pwr}.root", pwr)
            run_project_macro(m_py, out_proj / f"OO_lowpt_wgen_pythiaPrior_n{pwr}.root", pwr)
        run_project_macro(m_ha, out_proj / "OO_lowpt_wgen_dataMatched_halfA_n1.root", 1)
        run_project_macro(m_hb, out_proj / "OO_lowpt_wgen_dataMatched_halfB_n1.root", 1)

        # If ppMC was not re-run in this campaign, copy existing vacuum ppMC responses from reference MC dir
        src_pp_dir = args.reference_mc_dir.resolve() if args.reference_mc_dir else (proj_root / "MC_responses")
        if int(manifest.get("pp_shard_count", 0)) == 0 and src_pp_dir.is_dir():
            for pp_file in src_pp_dir.glob("pp_lowpt_wgen_*.root"):
                dst_pp = out_proj / pp_file.name
                if not dst_pp.exists():
                    shutil.copy2(pp_file, dst_pp)

    n_pp = int(manifest.get("pp_shard_count", 0))
    if n_pp > 0:
        pp_shard_dir = eos_out / "ppMC_shards"
        dm_all = [pp_shard_dir / f"pp_sig_job{i:05d}.root" for i in range(n_pp)]
        dm_even = [pp_shard_dir / f"pp_sig_job{i:05d}.root" for i in range(0, n_pp, 2)]
        dm_odd = [pp_shard_dir / f"pp_sig_job{i:05d}.root" for i in range(1, n_pp, 2)]
        py_all = [pp_shard_dir / f"pp_sig_job{i:05d}_pythiaPrior.root" for i in range(n_pp)]

        m_dm = merged_dir / "pp_sig_wgen_dataMatched_merged.root"
        m_ha = merged_dir / "pp_sig_wgen_dataMatched_halfA_merged.root"
        m_hb = merged_dir / "pp_sig_wgen_dataMatched_halfB_merged.root"
        m_py = merged_dir / "pp_sig_wgen_pythiaPrior_merged.root"

        run_hadd(m_dm, dm_all)
        run_hadd(m_ha, dm_even)
        run_hadd(m_hb, dm_odd)
        run_hadd(m_py, py_all)

        for sub_dir_name in ("MC_responses_signal", "MC_responses_inclusiveControl"):
            out_proj = proj_root / sub_dir_name
            for pwr in (1, 2):
                run_project_macro(m_dm, out_proj / f"pp_lowpt_wgen_dataMatched_n{pwr}.root", pwr)
                run_project_macro(m_py, out_proj / f"pp_lowpt_wgen_pythiaPrior_n{pwr}.root", pwr)
            run_project_macro(m_ha, out_proj / "pp_lowpt_wgen_dataMatched_halfA_n1.root", 1)
            run_project_macro(m_hb, out_proj / "pp_lowpt_wgen_dataMatched_halfB_n1.root", 1)

    print(
        f"[merge-and-project] Projected responses written to:\n"
        f"  - {proj_root / 'MC_responses_signal'}\n"
        f"  - {proj_root / 'MC_responses_inclusiveControl'}"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_prep = sub.add_parser("prepare", help="Create Condor control directory & payload tarball")
    p_prep.add_argument("--control-dir", type=Path, required=True)
    p_prep.add_argument("--eos-out", type=Path, required=True)
    p_prep.add_argument("--oomc-list", type=Path, default=None, help="Optional file list overriding default OOMC EOS dir")
    p_prep.add_argument("--ppmc-list", type=Path, default=None, help="Optional file list overriding default ppMC EOS dir")
    p_prep.add_argument("--include-pp", action="store_true", help="Also submit pure-signal ppRef MC shards")
    p_prep.add_argument("--files-per-job", type=int, default=2)
    p_prep.add_argument("--job-flavour", default="workday")
    p_prep.set_defaults(func=cmd_prepare)

    p_mp = sub.add_parser("merge-and-project", help="Merge completed shards (full + halfA/halfB) and run projectEEChistograms.C")
    p_mp.add_argument("--control-dir", type=Path, required=True)
    p_mp.add_argument("--projected-root", type=Path, required=True, help="Target projected/ directory")
    p_mp.add_argument("--reference-mc-dir", type=Path, default=None, help="Optional read-only MC_responses dir for ppMC fallback")
    p_mp.set_defaults(func=cmd_merge_and_project)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
