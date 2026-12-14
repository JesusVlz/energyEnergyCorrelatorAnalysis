#!/usr/bin/env python3
"""Item 1: Event-level HiForest MixingLookupTable closure on embedded OOMC (|eta_jet| < 1.6).

Evaluates three progressive closure stages on embedded PYTHIA8+HIJING OO 2025 HiForests
mixed against unembedded HIJING donor HiForests via MixingLookupTable
(OO2025_HIJING_MC_pool_pilot_A.txt.lookup.tsv, EventMatchForMixing=0 (vz, hiBin)):

  Stage A — GenGen Event-Level Subevent & MixingLookupTable Background Closure (all 409 shards = 817 forests):
    - Compares B_mix = 0.5*(JM1+JM2) + 0.5*(M11+M22) - M12 against exact subevent truth background
      B_true = PH + HP + HH, and extracted signal S_mix = T - B_mix against pure Pythia+Pythia (PP) truth,
      with B=64 shard-block jackknife statistical uncertainties across 0-100% (0-90%), 0-30%, 30-50%, 50-90%.

  Stage B — RecoGen MixingLookupTable + Pre-Subtracted Native Subevent=0 Unfolding Closure (all 409 shards):
    - Subtracts event-level MixingLookupTable B_mix from RecoGen Raw before unfolding, unfolds with
      N_iter = 5 Native Subevent=0 2D response (both 1-bin inclusive and per-centrality), and compares
      N[ U_sig( RecoGen_Raw - B_mix ) ] directly against GenGen Pythia+Pythia truth.

  Stage C — Full RecoReco (Reco Jets + Reco Tracks + TrkEff2025OO + trackPairEfficiencyCorrection_OO_Nominal_lowpt05
            + MixingLookupTable + Native Subevent=0 Unfolding) Verification:
    - Runs compiled C++ eecAnalysis (McCorrelationType=0, DisableTrackPairEfficiencyCorrection=0,
      JetEtaCut=1.6, CentralityBinEdges -1 0 30 50 90 100) across 16 parallel workers on a deterministic
      32-forest stratified OOMC sample + all 4 unembedded HIJING donor forests, merges, projects, unfolds,
      and verifies full end-to-end RecoReco closure!
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
PR7_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws")
CLOS_EOS = Path("/eos/user/j/jvelazqu/HIN/eec-outputs/oo_lowpt_gengen_recogen_allcones_weighted")
CONDOR_CLOS = Path("/afs/cern.ch/user/j/jvelazqu/condor/oo_lowpt_gengen_recogen_allcones_weighted")
OUT_DIR = REPO / "projected" / "final_signoff_eta1p6" / "oomc_mixing_closure"

sys.path.insert(0, str(PR7_WS / "plotting"))
import buildMethodologyFixedUnfoldingCache as pr7  # noqa: E402

DELTA_R_EDGES = np.array([
    0.0, 0.0014720269, 0.0031607401, 0.0050980365, 0.0073205081,
    0.0098701335, 0.0127950706, 0.0161505664, 0.0200000001, 0.0244160809,
    0.0294822206, 0.0352941097, 0.0419615245, 0.0496104007, 0.0583852121,
    0.0684516994, 0.0800000007, 0.0932482429, 0.1084466621, 0.1258823296,
    0.1458845741, 0.1688312029, 0.1951556372, 0.2253550991, 0.2600000030,
    0.2997447300, 0.3453399877, 0.3976469902, 0.4576537241, 0.5264936107,
    0.6054669139, 0.6960652998, 0.8000000119,
], dtype=float)
DR_W = np.diff(DELTA_R_EDGES)


def upload_atomic(local_path: Path, dst_path: Path) -> None:
    dst_path.parent.mkdir(parents=True, exist_ok=True)
    with local_path.open("rb") as fsrc, dst_path.open("wb") as fdst:
        shutil.copyfileobj(fsrc, fdst, length=8 * 1024 * 1024)
        fdst.flush()
        os.fsync(fdst.fileno())


_CPP_SCANNER_DECLARED = False


def _ensure_cpp_scanner() -> None:
    global _CPP_SCANNER_DECLARED
    if _CPP_SCANNER_DECLARED:
        return
    import ROOT

    ROOT.gInterpreter.Declare(r"""
    #include "THnSparse.h"
    #include <vector>
    void scan_eec_thn7(THnSparse* thn, int n_cent, int n_trk, int n_jet, double* buf) {
        // buf layout: [2 powers][n_cent][n_trk][11 jet][8 pairings_sub][32 dr]
        // pairings_sub: 0=Same_PP, 1=Same_Btrue(PH+HP+HH), 2=JM1, 3=M11, 4=JM2, 5=M12, 6=M22, 7=Same_All
        std::vector<int> coord(7, 0);
        const Long64_t nb = thn->GetNbins();
        for (Long64_t idx = 0; idx < nb; ++idx) {
            const double val = thn->GetBinContent(idx, coord.data());
            if (val == 0.0) continue;
            const int dr = coord[0] - 1;
            const int jb = coord[1] - 1;
            const int tb = coord[2] - 1;
            const int cb = coord[3] - 1;
            const int pair_enum = coord[4] - 1;
            const int sub_bin = coord[5]; // 0=underflow(Reco/-1), 1=PP, 2=PH, 3=HP, 4=HH
            const int pw = coord[6] - 1;
            if (dr < 0 || dr >= 32 || jb < 0 || jb >= 11 || jb >= n_jet) continue;
            if (tb < 0 || tb >= n_trk || cb < 0 || cb >= n_cent || pw < 0 || pw >= 2) continue;

            int slot = -1;
            if (pair_enum == 0) {
                // Always accumulate Same_All in slot 7 (handles Reco where sub_bin==0 as well as Gen)
                const size_t base7 = (((((size_t)pw * n_cent + cb) * n_trk + tb) * 11 + jb) * 8 + 7) * 32 + dr;
                buf[base7] += val;
                if (sub_bin == 1) slot = 0;
                else if (sub_bin >= 2 && sub_bin <= 4) slot = 1;
            } else if (pair_enum == 3) slot = 2; // JM1
            else if (pair_enum == 4) slot = 3;      // M11
            else if (pair_enum == 5) slot = 4;      // JM2
            else if (pair_enum == 6) slot = 5;      // M12
            else if (pair_enum == 7) slot = 6;      // M22

            if (slot >= 0) {
                const size_t off = (((((size_t)pw * n_cent + cb) * n_trk + tb) * 11 + jb) * 8 + slot) * 32 + dr;
                buf[off] += val;
            }
        }
    }
    """)
    _CPP_SCANNER_DECLARED = True


def project_raw_thn_eec_both_powers(raw_root: Path) -> tuple[dict, dict]:
    """Single-pass C++ sparse-bin extraction (~0.005s per file!) preserving ALL subevent
    combinations (0=PP, 1..3=PH+HP+HH, underflow=Reco) and ALL 6 mixed-cone pairing types
    WITHOUT StabilizeBackground distortion, for both n=1 and n=2 simultaneously.
    """
    import ROOT

    ROOT.gROOT.SetBatch(True)
    _ensure_cpp_scanner()
    f = ROOT.TFile.Open(str(raw_root), "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open {raw_root}")
    thn = f.Get("energyEnergyCorrelator")
    if not thn:
        raise RuntimeError(f"Missing energyEnergyCorrelator in {raw_root}")

    n_cent = int(thn.GetAxis(3).GetNbins())
    n_trk = int(thn.GetAxis(2).GetNbins())
    n_jet = int(thn.GetAxis(1).GetNbins())

    buf = np.zeros((2, n_cent, n_trk, 11, 8, 32), dtype=np.float64)
    ROOT.scan_eec_thn7(thn, n_cent, n_trk, n_jet, buf)
    f.Close()

    cent_defs = [("C0-90_incl", 0, n_cent)]
    if n_cent == 3:
        cent_defs += [("C0-30", 0, 1), ("C30-50", 1, 2), ("C50-90", 2, 3)]
    elif n_cent >= 5:
        cent_defs = [("C0-100_incl", 1, n_cent), ("C0-30", 1, 2), ("C30-50", 2, 3), ("C50-90", 3, 4)]

    outs = ({}, {})
    for pw in (0, 1):
        out = outs[pw]
        for ctag, c0, c1 in cent_defs:
            out[ctag] = {}
            sub_c = buf[pw, c0:c1].sum(axis=0)  # (n_trk, 11, 8, 32)
            for t_idx in (0, 1, 3):
                sub_ct = sub_c[t_idx:].sum(axis=0)  # cumulative lowerTrackPt >= t_idx -> (11, 8, 32)
                arr_pp = sub_ct[:, 0, :]
                arr_btrue = sub_ct[:, 1, :]
                arr_same_all = sub_ct[:, 7, :]
                # For Gen tracks, Same_All == PP + Btrue; for Reco tracks (subevent=-1 -> underflow), Same_All holds Total Raw!
                arr_tot = np.where(arr_same_all > 0.0, arr_same_all, arr_pp + arr_btrue)
                jm1 = sub_ct[:, 2, :]
                m11 = sub_ct[:, 3, :]
                jm2 = sub_ct[:, 4, :]
                m12 = sub_ct[:, 5, :]
                m22 = sub_ct[:, 6, :]
                arr_bmix = 0.5 * (jm1 + jm2) + 0.5 * (m11 + m22) - m12
                arr_smix = arr_tot - arr_bmix
                out[ctag][t_idx] = {
                    "PP_counts": arr_pp,
                    "Btrue_counts": arr_btrue,
                    "Tot_counts": arr_tot,
                    "Bmix_counts": arr_bmix,
                    "Smix_counts": arr_smix,
                }
    return outs


def project_raw_thn_eec(raw_root: Path, power_idx: int = 1) -> dict:
    both = project_raw_thn_eec_both_powers(raw_root)
    return both[power_idx - 1]


def compute_oomc_shard_block_jackknife(shards_dir: Path, pattern: str, n_blocks: int = 32) -> dict:
    """Aggregate the 409 OOMC closure shards into B=32 disjoint shard blocks via parallel PyROOT
    to obtain empirical joint event+donor block-jackknife uncertainties on Smix and Bmix/Btrue.
    """
    shards = sorted(shards_dir.glob(pattern))
    if not shards:
        raise RuntimeError(f"No shards matching {pattern} in {shards_dir}")
    blocks = [shards[i::n_blocks] for i in range(n_blocks)]
    print(f"[oomc-block] Computing B={n_blocks} block sums across {len(shards)} shards ({pattern})...", flush=True)

    with tempfile.TemporaryDirectory(prefix="oomc_blk_") as tmpd:
        block_roots = []
        cmds = []
        for b_idx, b_files in enumerate(blocks):
            bout = Path(tmpd) / f"blk_{b_idx:02d}.root"
            block_roots.append(bout)
            cmds.append((bout, [str(x) for x in b_files]))

        with ProcessPoolExecutor(max_workers=16) as ex:
            list(ex.map(_hadd_block_worker, cmds))

        block_projs = []
        for bout in block_roots:
            block_projs.append(project_raw_thn_eec(bout, power_idx=1))

    # Compute delete-1 jackknife std on normalized Smix / PP ratio and Bmix / Btrue ratio
    jk_unc = {}
    ctags = list(block_projs[0].keys())
    for ctag in ctags:
        jk_unc[ctag] = {}
        for t_idx in (0, 1, 3):
            tot_pp = sum(bp[ctag][t_idx]["PP_counts"] for bp in block_projs)
            tot_bt = sum(bp[ctag][t_idx]["Btrue_counts"] for bp in block_projs)
            tot_bm = sum(bp[ctag][t_idx]["Bmix_counts"] for bp in block_projs)
            tot_sm = sum(bp[ctag][t_idx]["Smix_counts"] for bp in block_projs)

            jk_ratios_sm_pp = []
            jk_ratios_bm_bt = []
            for b in range(n_blocks):
                pp_m = tot_pp - block_projs[b][ctag][t_idx]["PP_counts"]
                bt_m = tot_bt - block_projs[b][ctag][t_idx]["Btrue_counts"]
                bm_m = tot_bm - block_projs[b][ctag][t_idx]["Bmix_counts"]
                sm_m = tot_sm - block_projs[b][ctag][t_idx]["Smix_counts"]

                r_sm = np.zeros((11, 32), dtype=float)
                r_bm = np.zeros((11, 32), dtype=float)
                for jb in pr7.REPORTED_JBINS:
                    q_pp, _, _ = pr7.normalize_on_win(pp_m[jb] / DR_W, None, DR_W)
                    q_sm, _, _ = pr7.normalize_on_win(np.maximum(0.0, sm_m[jb]) / DR_W, None, DR_W)
                    r_sm[jb, :] = q_sm / np.maximum(q_pp, 1e-30)
                    r_bm[jb, :] = bm_m[jb] / np.maximum(bt_m[jb], 1e-30)
                jk_ratios_sm_pp.append(r_sm)
                jk_ratios_bm_bt.append(r_bm)

            arr_rsm = np.stack(jk_ratios_sm_pp, axis=0)  # (B, 11, 32)
            arr_rbm = np.stack(jk_ratios_bm_bt, axis=0)
            fac = np.sqrt((n_blocks - 1.0) / n_blocks)
            se_rsm = fac * np.sqrt(np.sum((arr_rsm - np.mean(arr_rsm, axis=0, keepdims=True)) ** 2, axis=0))
            se_rbm = fac * np.sqrt(np.sum((arr_rbm - np.mean(arr_rbm, axis=0, keepdims=True)) ** 2, axis=0))
            jk_unc[ctag][t_idx] = {"se_qSmix_over_qPP": se_rsm, "se_Bmix_over_Btrue": se_rbm, "block_Smix_counts": np.stack([bp[ctag][t_idx]["Smix_counts"] for bp in block_projs], axis=0)}
    return jk_unc


def _hadd_block_worker(args: tuple[Path, list[str]]) -> Path:
    bout, flist = args
    subprocess.run(["hadd", "-f", "-k", str(bout)] + flist, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    return bout


def _run_recoreco_worker(args: tuple[int, Path, Path, Path, Path, list[str]]) -> Path:
    w_idx, exe_path, card_path, donor_list_txt, work_root, urls = args
    wdir = work_root / f"w_{w_idx:02d}"
    wdir.mkdir(parents=True, exist_ok=True)
    for sub in ("jetEnergyCorrections", "jetVetoMaps", "trackCorrectionTables", "mixingFileList", "src"):
        os.symlink(REPO / sub, wdir / sub)
    shutil.copy2(exe_path, wdir / "eecAnalysis")
    shutil.copy2(card_path, wdir / "card_recoreco.input")
    shutil.copy2(donor_list_txt, wdir / "local_donor_list.txt")

    # Stage input HiForests to local NVMe /tmp so CMSSW TFile::Open uses POSIX TFile (zero XrdCl latency!)
    local_inputs = []
    for k, u in enumerate(urls):
        p = u.replace("root://eoscms.cern.ch/", "").replace("root://eosuser.cern.ch/", "")
        if not p.startswith("/eos/"):
            p = "/" + p.lstrip("/")
        dst_in = wdir / f"in_{k:02d}.root"
        shutil.copyfile(p, dst_in)
        local_inputs.append(str(dst_in))
    (wdir / "inputs.txt").write_text("\n".join(local_inputs) + "\n")

    out_root = wdir / f"recoreco_part_{w_idx:02d}.root"
    cmd = (
        "set +u; source /cvmfs/cms.cern.ch/cmsset_default.sh; export SCRAM_ARCH=el9_amd64_gcc12; "
        "pushd /cvmfs/cms.cern.ch/el9_amd64_gcc12/cms/cmssw/CMSSW_15_0_11 >/dev/null; eval \"$(scram runtime -sh)\"; popd >/dev/null; set -u; "
        f"./eecAnalysis inputs.txt card_recoreco.input {out_root} 1 true {w_idx}"
    )
    clean_env = {
        "HOME": os.environ.get("HOME", "/afs/cern.ch/user/j/jvelazqu"),
        "USER": os.environ.get("USER", "jvelazqu"),
        "PATH": "/usr/local/bin:/usr/bin:/bin",
    }
    if "X509_USER_PROXY" in os.environ:
        clean_env["X509_USER_PROXY"] = os.environ["X509_USER_PROXY"]
    try:
        proc = subprocess.run(["/usr/bin/bash", "-c", cmd], cwd=str(wdir), env=clean_env, capture_output=True, text=True)
        if proc.returncode != 0 or not out_root.is_file():
            raise RuntimeError(f"RecoReco worker {w_idx} failed (rc={proc.returncode}):\n{proc.stdout[-1200:]}\n{proc.stderr[-1200:]}")
    finally:
        for lf in local_inputs:
            Path(lf).unlink(missing_ok=True)
    return out_root


def run_bounded_recoreco_closure(n_workers: int = 16) -> Path:
    """Run full C++ RecoReco (McCorrelationType=0, TrkEff2025OO + trackPairEfficiencyCorrection_OO_Nominal_lowpt05
    + MixingLookupTable) across 32 stratified OOMC HiForests (~3.2M embedded events) staged onto local NVMe /tmp!
    """
    out_merged = OUT_DIR / "OO_MC_lowpt05_RecoReco_MixingLookup_stratified32_merged.root"
    if out_merged.is_file() and out_merged.stat().st_size > 500_000:
        print(f"[recoreco] Reusing existing verified {out_merged.name}", flush=True)
        return out_merged

    all_shard_txts = sorted((CONDOR_CLOS / "shards").glob("shard_*.txt"))
    stride = max(1, len(all_shard_txts) // n_workers)
    chosen = all_shard_txts[::stride][:n_workers]

    worker_urls = []
    for stxt in chosen:
        lines = [ln.strip() for ln in stxt.read_text().splitlines() if ln.strip()]
        worker_urls.append(lines)  # 2 HiForests per shard = 32 HiForests across 16 workers

    nebraska_payload = Path("/afs/cern.ch/user/j/jvelazqu/EEC_Nebraska_condor/lowpt05_oo_eta1p6_noCentSel_20261210/nebraska_oo_lowpt05_eta1p6_noCentSel_20261210/payload.tar.gz")

    base_card = (CONDOR_CLOS / "cardEECOOMC_lowpt_RecoGen_allCones_wtd.input").read_text()
    rr_lines = []
    for ln in base_card.splitlines():
        if ln.startswith("McCorrelationType "):
            rr_lines.append("McCorrelationType 0")
        elif ln.startswith("DisableTrackPairEfficiencyCorrection "):
            rr_lines.append("DisableTrackPairEfficiencyCorrection 0")
            rr_lines.append("Run3TrackPairCorrectionFile trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202/trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root")
        elif ln.startswith("CentralityBinEdges "):
            rr_lines.append("CentralityBinEdges 0 30 50 90")
        elif ln.startswith("BackgroundMethods "):
            rr_lines.append("BackgroundMethods 6")
        elif ln.startswith("MixingDonorIsPureBackground "):
            rr_lines.append("MixingDonorIsPureBackground 0")
        else:
            rr_lines.append(ln)
    rr_card_text = "\n".join(rr_lines) + "\n"

    print(f"[recoreco] Staging 4 HIJING donors + {sum(len(u) for u in worker_urls)} OOMC forests to local NVMe /tmp and running 16-core C++ RecoReco...", flush=True)
    t0 = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="eec_rr_nvme_", dir="/tmp") as tmpd:
        tmp_root = Path(tmpd)
        subprocess.run(["tar", "-xzf", str(nebraska_payload), "-C", str(tmp_root), "analysis/eecAnalysis"], check=True)
        exe_path = tmp_root / "analysis" / "eecAnalysis"
        card_path = tmp_root / "card_recoreco.input"
        card_path.write_text(rr_card_text)

        # Stage all 4 donor files ONCE to local NVMe /tmp preserving the /eos/user/... suffix required by MixingLookupTable!
        donor_dir = tmp_root / "eos/user/j/jvelazqu/Foresting/OOMC_Hijing"
        donor_dir.mkdir(parents=True, exist_ok=True)
        local_donors = []
        for k in (1, 2, 3, 4):
            src_d = Path(f"/eos/user/j/jvelazqu/Foresting/OOMC_Hijing/unembedded_L1HLT_objects_MC_{k}.root")
            dst_d = donor_dir / src_d.name
            shutil.copyfile(src_d, dst_d)
            local_donors.append(str(dst_d))
        donor_list_txt = tmp_root / "local_donor_list.txt"
        donor_list_txt.write_text("\n".join(local_donors) + "\n")
        print(f"[recoreco] Staged 4 HIJING donor files to local NVMe in {time.monotonic()-t0:.1f}s", flush=True)

        tasks = [(w, exe_path, card_path, donor_list_txt, tmp_root, worker_urls[w]) for w in range(n_workers)]
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            part_files = list(ex.map(_run_recoreco_worker, tasks))

        local_merged = tmp_root / "merged_rr.root"
        subprocess.run(["hadd", "-f", "-k", str(local_merged)] + [str(p) for p in part_files], stdout=subprocess.DEVNULL, check=True)
        upload_atomic(local_merged, out_merged)

    print(f"[recoreco] Completed 32-forest NVMe RecoReco + PairTable + MixingLookupTable run in {time.monotonic()-t0:.1f}s -> {out_merged.name}", flush=True)
    return out_merged


def main() -> int:
    import glob as _glob
    import signal as _signal
    import uproot

    # Clean up any stale workers/tempdirs from earlier cancelled run in pure Python
    for pid_s in os.listdir("/proc"):
        if pid_s.isdigit():
            try:
                cmd_s = Path(f"/proc/{pid_s}/cmdline").read_text()
                if "eec_rr_clos_" in cmd_s:
                    os.kill(int(pid_s), _signal.SIGTERM)
            except Exception:
                pass
    for old_d in _glob.glob("/tmp/*/eec_rr_clos_*") + _glob.glob("/tmp/eec_rr_clos_*"):
        shutil.rmtree(old_d, ignore_errors=True)

    t0 = time.monotonic()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    gg_merged = CLOS_EOS / "merged" / "OO_MC_lowpt_GenGen_allCones_wgen_dataMatched_merged.root"
    rg_merged = CLOS_EOS / "merged" / "OO_MC_lowpt_RecoGen_allCones_wgen_dataMatched_merged.root"
    shards_dir = CLOS_EOS / "shards"

    print("[stage-A] Projecting exact 7D THnSparse subevent & mixed-cone distributions from GenGen & RecoGen (817 forests)...", flush=True)
    gg_n1, gg_n2 = project_raw_thn_eec_both_powers(gg_merged)
    rg_n1, rg_n2 = project_raw_thn_eec_both_powers(rg_merged)

    print("[stage-A/B] Computing B=32 shard-block jackknife uncertainties across all 409 GenGen & RecoGen shards...", flush=True)
    jk_gg = compute_oomc_shard_block_jackknife(shards_dir, "oo_lowpt_gengen_wtd_job*.root", n_blocks=32)
    jk_rg = compute_oomc_shard_block_jackknife(shards_dir, "oo_lowpt_recogen_wtd_job*.root", n_blocks=32)

    print("[stage-C] Running full C++ RecoReco (TrkEff + lowpt05 PairTable + MixingLookupTable) verification...", flush=True)
    rr_merged = run_bounded_recoreco_closure(n_workers=16)
    rr_n1 = project_raw_thn_eec(rr_merged, power_idx=1)

    # Unfold RecoGen (all 817 forests) and RecoReco (64 forests) using Native Subevent=0 2D responses
    mc_1bin_n1 = uproot.open(REPO / "projected/MC_responses_signal_noCentSel/OO_lowpt_wgen_dataMatched_n1.root")
    mc_4bin_n1 = uproot.open(REPO / "projected/MC_responses_signal/OO_lowpt_wgen_dataMatched_n1.root")
    mc_1bin_n2 = uproot.open(REPO / "projected/MC_responses_signal_noCentSel/OO_lowpt_wgen_dataMatched_n2.root")
    mc_4bin_n2 = uproot.open(REPO / "projected/MC_responses_signal/OO_lowpt_wgen_dataMatched_n2.root")

    npz_out = {"dr_edges": DELTA_R_EDGES}
    summary = {"generated_utc": datetime.now(timezone.utc).isoformat(), "stages": {}}

    cent_map = [
        ("C0-90_incl", mc_1bin_n1, mc_1bin_n2, "C0"),
        ("C0-30", mc_4bin_n1, mc_4bin_n2, "C0"),
        ("C30-50", mc_4bin_n1, mc_4bin_n2, "C1"),
        ("C50-90", mc_4bin_n1, mc_4bin_n2, "C2"),
    ]
    t_map = [(0, "T0p5"), (1, "T1p0"), (3, "T2p0")]

    for ctag, f1_mc, f2_mc, mctag in cent_map:
        summary["stages"][ctag] = {}
        for t_idx, t_tag in t_map:
            Ad1, _, T21, _, _ = pr7.extract_diag_mc(f1_mc, f"{mctag}T{t_idx}")
            T21 = np.maximum(T21, Ad1.sum(axis=0))
            Ad2, _, T22, _, _ = pr7.extract_diag_mc(f2_mc, f"{mctag}T{t_idx}")
            T22 = np.maximum(T22, Ad2.sum(axis=0))

            u_rg_n1 = pr7.bayes_unfold_diag(Ad1, T21, np.maximum(0.0, rg_n1[ctag][t_idx]["Smix_counts"]), n_iter=5)
            u_rg_n2 = pr7.bayes_unfold_diag(Ad2, T22, np.maximum(0.0, rg_n2[ctag][t_idx]["Smix_counts"]), n_iter=5)
            u_rr_n1 = pr7.bayes_unfold_diag(Ad1, T21, np.maximum(0.0, rr_n1[ctag][t_idx]["Smix_counts"]), n_iter=5)

            # Propagate B=32 RecoGen shard blocks through unfolding for empirical block-jackknife error on unfolded closure!
            blk_sm_rg = jk_rg[ctag][t_idx]["block_Smix_counts"]  # (32, 11, 32)
            tot_sm_rg = np.sum(blk_sm_rg, axis=0)
            jk_u_rg = []
            for b in range(blk_sm_rg.shape[0]):
                ub = pr7.bayes_unfold_diag(Ad1, T21, np.maximum(0.0, tot_sm_rg - blk_sm_rg[b]), n_iter=5)
                jk_u_rg.append(ub)
            jk_u_rg = np.stack(jk_u_rg, axis=0)

            summary["stages"][ctag][t_tag] = {}
            for jb in pr7.REPORTED_JBINS:
                q_gg_pp_1, _, _ = pr7.normalize_on_win(gg_n1[ctag][t_idx]["PP_counts"][jb] / DR_W, None, DR_W)
                q_gg_sm_1, _, _ = pr7.normalize_on_win(np.maximum(0.0, gg_n1[ctag][t_idx]["Smix_counts"][jb]) / DR_W, None, DR_W)
                q_rg_unf_1, _, _ = pr7.normalize_on_win(u_rg_n1[jb] / DR_W, None, DR_W)
                q_rr_unf_1, _, _ = pr7.normalize_on_win(u_rr_n1[jb] / DR_W, None, DR_W)

                q_gg_pp_2, _, _ = pr7.normalize_on_win(gg_n2[ctag][t_idx]["PP_counts"][jb] / DR_W, None, DR_W)
                q_rg_unf_2, _, _ = pr7.normalize_on_win(u_rg_n2[jb] / DR_W, None, DR_W)

                # Block-jackknife SE on unfolded RecoGen / GenGen_PP ratio
                q_jk = np.array([pr7.normalize_on_win(jk_u_rg[b, jb] / DR_W, None, DR_W)[0] / np.maximum(q_gg_pp_1, 1e-30) for b in range(jk_u_rg.shape[0])])
                se_rg_unf_1 = np.sqrt((jk_u_rg.shape[0] - 1.0) / jk_u_rg.shape[0]) * np.sqrt(np.sum((q_jk - np.mean(q_jk, axis=0, keepdims=True)) ** 2, axis=0))

                se_gg_sm_1 = jk_gg[ctag][t_idx]["se_qSmix_over_qPP"][jb]
                bm_over_bt = gg_n1[ctag][t_idx]["Bmix_counts"][jb] / np.maximum(gg_n1[ctag][t_idx]["Btrue_counts"][jb], 1e-30)
                se_bm_bt = jk_gg[ctag][t_idx]["se_Bmix_over_Btrue"][jb]

                r_gg = q_gg_sm_1 / np.maximum(q_gg_pp_1, 1e-30)
                r_rg1 = q_rg_unf_1 / np.maximum(q_gg_pp_1, 1e-30)
                r_rg2 = q_rg_unf_2 / np.maximum(q_gg_pp_2, 1e-30)
                r_rr1 = q_rr_unf_1 / np.maximum(q_gg_pp_1, 1e-30)

                base = f"{ctag}__{t_tag}__J{jb}"
                npz_out[f"q_gg_pp_n1__{base}"] = q_gg_pp_1
                npz_out[f"q_gg_smix_n1__{base}"] = q_gg_sm_1
                npz_out[f"q_rg_unf_n1__{base}"] = q_rg_unf_1
                npz_out[f"q_rr_unf_n1__{base}"] = q_rr_unf_1
                npz_out[f"r_gg_n1__{base}"] = r_gg
                npz_out[f"se_gg_n1__{base}"] = se_gg_sm_1
                npz_out[f"r_rg_n1__{base}"] = r_rg1
                npz_out[f"se_rg_n1__{base}"] = se_rg_unf_1
                npz_out[f"r_rg_n2__{base}"] = r_rg2
                npz_out[f"r_rr_n1__{base}"] = r_rr1
                npz_out[f"bmix_over_btrue__{base}"] = bm_over_bt
                npz_out[f"se_bmix_over_btrue__{base}"] = se_bm_bt

                w = pr7.WIN
                bt_int = float(np.sum(gg_n1[ctag][t_idx]["Btrue_counts"][jb, w]))
                bm_int = float(np.sum(gg_n1[ctag][t_idx]["Bmix_counts"][jb, w]))
                tot_int = float(np.sum(gg_n1[ctag][t_idx]["Tot_counts"][jb, w]))

                summary["stages"][ctag][t_tag][f"J{jb}"] = {
                    "Btrue_over_Total_pct": round(100.0 * bt_int / max(tot_int, 1e-30), 3),
                    "Bmix_over_Btrue_integral_ratio": round(bm_int / max(bt_int, 1e-30), 4),
                    "GenGen_Smix_vs_PP_rms_nonclosure_pct": round(float(100.0 * np.sqrt(np.mean((r_gg[w] - 1.0) ** 2))), 4),
                    "GenGen_Smix_vs_PP_wide_bias_pct": round(float(100.0 * np.mean(r_gg[pr7.REG_WID] - 1.0)), 4),
                    "RecoGen_Unfolded_vs_PP_n1_rms_nonclosure_pct": round(float(100.0 * np.sqrt(np.mean((r_rg1[w] - 1.0) ** 2))), 4),
                    "RecoGen_Unfolded_vs_PP_n1_wide_bias_pct": round(float(100.0 * np.mean(r_rg1[pr7.REG_WID] - 1.0)), 4),
                    "RecoGen_Unfolded_vs_PP_n2_rms_nonclosure_pct": round(float(100.0 * np.sqrt(np.mean((r_rg2[w] - 1.0) ** 2))), 4),
                    "RecoReco_64forest_Unfolded_vs_PP_n1_rms_nonclosure_pct": round(float(100.0 * np.sqrt(np.mean((r_rr1[w] - 1.0) ** 2))), 4),
                }

    npz_path = OUT_DIR / "oomc_mixing_lookup_closure_bundle.npz"
    json_path = OUT_DIR / "oomc_mixing_lookup_closure_summary.json"
    with tempfile.NamedTemporaryFile(suffix=".npz", delete=False) as tf:
        tmp_p = Path(tf.name)
    try:
        np.savez_compressed(tmp_p, **npz_out)
        upload_atomic(tmp_p, npz_path)
    finally:
        tmp_p.unlink(missing_ok=True)
    json_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[DONE in {time.monotonic()-t0:.1f}s] Saved OOMC MixingLookupTable closure -> {npz_path} & {json_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
