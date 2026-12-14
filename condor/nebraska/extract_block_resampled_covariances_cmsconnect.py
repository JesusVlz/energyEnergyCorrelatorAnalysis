#!/usr/bin/env python3
"""Run ON CMS Connect (cmscon.hep.wisc.edu) to aggregate the 5,910 completed shard ROOT files of
nebraska_oo_lowpt05_eta1p6_cent100_20261208 and 4,001 completed shard ROOT files of
nebraska_ppZB0to16_lowpt05_eta1p6_20261208 into B=50 disjoint (signal + donor-window) blocks,
extracting unnormalized block vectors (Raw, JM1, JM2, M11, M22, M12) across n=1,2, T0..T4,
jet bins 0..10, and Delta-r bins 0..31 so we compute the EXACT empirical joint event/donor
block-resampled covariance matrices Sigma_block(Raw - B_mix) on real |eta_jet| < 1.6 DATA!
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import glob
import json
import os
from pathlib import Path
import subprocess
import tempfile
import time

import numpy as np

N_BLOCKS = 50


def hadd_one_block(args: tuple[str, int, list[str], str]) -> tuple[str, int, dict]:
    import ROOT

    ROOT.gROOT.SetBatch(True)
    sys_key, b_idx, flist, tmp_dir = args
    bout = Path(tmp_dir) / f"{sys_key}_blk_{b_idx:02d}.root"
    subprocess.run(["hadd", "-f", "-k", str(bout)] + flist, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

    f = ROOT.TFile.Open(str(bout), "READ")
    thn = f.Get("energyEnergyCorrelator")
    ev_cov = f.Get("eventQA/eventCoverage")
    sel_ev = float(ev_cov.Integral(0, ev_cov.GetNbinsX() + 1, 4, 4)) if ev_cov else 0.0

    n_cent = thn.GetAxis(3).GetNbins()
    n_trk = thn.GetAxis(2).GetNbins()
    n_jet = min(thn.GetAxis(1).GetNbins(), 11)

    # Centrality slices: for OO (4 bins), record C0..C3 (and sum gives 1-bin noCentSel!); for pp (1 bin), C0
    pairings = [("Raw", 0), ("JM1", 3), ("M11", 4), ("JM2", 5), ("M12", 6), ("M22", 7)]
    # shape: (2 powers, n_cent, 5 trk thresholds, 11 jet bins, 6 pairings, 32 dr bins)
    arr = np.zeros((2, n_cent, 5, 11, 6, 32), dtype=np.float64)

    for p_idx in (1, 2):
        for c_idx in range(n_cent):
            for t_idx in range(5):
                for jb in range(2, n_jet):
                    for pk_i, (_, penum) in enumerate(pairings):
                        for ax in range(7):
                            thn.GetAxis(ax).SetRange(0, 0)
                        thn.GetAxis(1).SetRange(jb + 1, jb + 1)
                        thn.GetAxis(2).SetRange(t_idx + 1, n_trk)
                        thn.GetAxis(3).SetRange(c_idx + 1, c_idx + 1)
                        thn.GetAxis(4).SetRange(penum + 1, penum + 1)
                        thn.GetAxis(6).SetRange(p_idx, p_idx)
                        hp = thn.Projection(0)
                        arr[p_idx - 1, c_idx, t_idx, jb, pk_i, :] = [hp.GetBinContent(i) for i in range(1, 33)]
                        del hp
    f.Close()
    bout.unlink(missing_ok=True)
    return sys_key, b_idx, {"selected_events": sel_ev, "n_files": len(flist), "arr": arr}


def process_campaign(sys_key: str, camp_dir: Path, tmp_dir: str) -> tuple[np.ndarray, np.ndarray, int]:
    shards = sorted(
        str(p)
        for p in camp_dir.glob("results_*/group_*.root")
        if p.is_file() and p.stat().st_size > 1024
    )
    if len(shards) < N_BLOCKS:
        raise RuntimeError(f"Expected >= {N_BLOCKS} shards in {camp_dir}, found {len(shards)}")
    # Interleaved striding (shards[b::N_BLOCKS]) distributes run periods uniformly across all B=50 blocks
    # while keeping each shard's (signal group + active donor-file hash window) intact inside one block!
    blocks = [shards[b::N_BLOCKS] for b in range(N_BLOCKS)]
    tasks = [(sys_key, b, blocks[b], tmp_dir) for b in range(N_BLOCKS)]

    t0 = time.monotonic()
    print(f"[{sys_key}] Aggregating {len(shards)} shards into B={N_BLOCKS} blocks on 10 workers...", flush=True)
    results = [None] * N_BLOCKS
    with ProcessPoolExecutor(max_workers=10) as ex:
        for _, b_idx, rec in ex.map(hadd_one_block, tasks):
            results[b_idx] = rec

    stacked = np.stack([r["arr"] for r in results], axis=0)  # (B, 2, n_cent, 5, 11, 6, 32)
    ev_per_block = np.array([r["selected_events"] for r in results], dtype=np.float64)
    print(f"[{sys_key}] Done in {time.monotonic()-t0:.1f}s (total sel events = {ev_per_block.sum():,.0f})", flush=True)
    return stacked, ev_per_block, len(shards)


def main() -> int:
    home = Path.home()
    oo_dir = home / "EECFW/campaigns/nebraska_oo_lowpt05_eta1p6_cent100_20261208"
    pp_dir = home / "EECFW/campaigns/nebraska_ppZB0to16_lowpt05_eta1p6_20261208"
    out_dir = home / "EECFW/merged"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_npz = out_dir / "block_resampled_eta1p6_DATA_B50.npz"

    with tempfile.TemporaryDirectory(prefix="blk_cov_eta1p6_") as tmp_dir:
        oo_arr, oo_ev, oo_n = process_campaign("OO_eta1p6", oo_dir, tmp_dir)
        pp_arr, pp_ev, pp_n = process_campaign("pp_eta1p6", pp_dir, tmp_dir)

    np.savez_compressed(
        out_npz,
        n_blocks=np.array([N_BLOCKS]),
        oo_shards=np.array([oo_n]),
        pp_shards=np.array([pp_n]),
        oo_block_events=oo_ev,
        pp_block_events=pp_ev,
        oo_blocks=oo_arr,
        pp_blocks=pp_arr,
    )
    print(f"SAVED_NPZ {out_npz} ({out_npz.stat().st_size} bytes)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
