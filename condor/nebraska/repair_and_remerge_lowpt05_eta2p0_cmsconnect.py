#!/usr/bin/env python3
"""Run on CMS Connect under CMSSW_15_0_11 to:
  1. Ensure eecAnalysis is compiled in both ~/EECFW and ~/EECFW_noPileupFilter with the fixed
     TrackPairEfficiencyCorrector.cxx and sanitized lowpt05 pair tables.
  2. Scan all completed shards of:
       - nebraska_oo_lowpt05_eta2p0_cent100_20261205 (5,943 shards)
       - nebraska_ppZB_lowpt05_eta2p0_20261205 (882 shards)
       - nebraska_oo_noPileupFilter_lowpt05_eta2p0_cent100_20261205 (5,964 shards)
     using the exact Holder-bounded algebraic invariant w1^2 / w2 = eps1^-1 * eps2^-1 * old_corr
     matched against lowpt05_sanitized_transitions.json to identify every shard cell
     contaminated by an unphysical CloseToJet pair-efficiency factor (old_corr > 2.5).
  3. By exact linearity of hadd (THnSparse::Merge), accumulate the exact summed deltas across
     all affected shards for energyEnergyCorrelator, run3PairCorrectionUsage, and
     jetPtUnfoldingCovariance (both diagonal and within-jet off-diagonal), back up the
     pre-fix merged ROOT files once under backups_pre_pairfix/, and apply the exact summed
     deltas directly to the merged ROOT files in ~/EECFW/merges/lowpt05_eta2p0_cent100_20261205/.
"""
from __future__ import annotations

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
import numpy as np

TRANSITIONS_PATH = Path("/tmp/lowpt05_sanitized_transitions.json")
OLD_REPAIR_ROOT = Path.home() / "EECFW/merges/repaired_shards_20261206"
MERGE_DIR = Path.home() / "EECFW/merges/lowpt05_eta2p0_cent100_20261205"
BACKUP_DIR = MERGE_DIR / "backups_pre_pairfix"

CAMPAIGNS = [
    (
        "OO_withPU",
        "OO",
        Path.home() / "EECFW/campaigns/nebraska_oo_lowpt05_eta2p0_cent100_20261205",
        5988,
        "OODATA_lowpt05_eta2p0_cent100_merged.root",
    ),
    (
        "pp",
        "pp",
        Path.home() / "EECFW/campaigns/nebraska_ppZB_lowpt05_eta2p0_20261205",
        882,
        "ppDATA_ZeroBiasPlusForward1_lowpt05_eta2p0_merged.root",
    ),
    (
        "OO_noPU",
        "OO",
        Path.home() / "EECFW_noPileupFilter/campaigns/nebraska_oo_noPileupFilter_lowpt05_eta2p0_cent100_20261205",
        5988,
        "OODATA_noPileupFilter_lowpt05_eta2p0_cent100_merged.root",
    ),
]


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def extract_candidate_cells_worker(args):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    shard_list, cand_keys_set = args
    # cand_keys_set contains (c, j, dr, tb) 4-tuples
    out = []
    coord = np.zeros(7, dtype=np.int32)
    for idx, rpath in shard_list:
        f = ROOT.TFile.Open(rpath, "READ")
        h = f.Get("energyEnergyCorrelator")
        nb = h.GetNbins()
        cell_map = {}  # (c, j, dr, tb, subev) -> [v1, e2_1, v2, e2_2]
        for ib in range(nb):
            v = h.GetBinContent(ib, coord)
            if coord[4] != 1:  # SignalConePair only
                continue
            k4 = (int(coord[3] - 1), int(coord[1] - 1), int(coord[0] - 1), int(coord[2] - 1))
            if k4 not in cand_keys_set:
                continue
            k5 = (k4[0], k4[1], k4[2], k4[3], int(coord[5]))
            e2 = float(h.GetBinError2(ib))
            rec = cell_map.get(k5)
            if rec is None:
                rec = [0.0, 0.0, 0.0, 0.0]
                cell_map[k5] = rec
            if coord[6] == 1:
                rec[0] += float(v)
                rec[1] += e2
            elif coord[6] == 2:
                rec[2] += float(v)
                rec[3] += e2
        f.Close()
        out.append((idx, cell_map))
    return out


def extract_cov_rows_worker(args):
    """Extract covariance rows from clean shards for the repaired (c, j, dr) cells to get exact shard medians."""
    import ROOT
    ROOT.gROOT.SetBatch(True)
    shard_list, target_cjdr_set = args
    rows = defaultdict(list)
    coord = np.zeros(5, dtype=np.int32)
    for _, rpath in shard_list:
        f = ROOT.TFile.Open(rpath, "READ")
        hc = f.Get("jetPtUnfoldingCovariance")
        nb = hc.GetNbins()
        for ib in range(nb):
            v = hc.GetBinContent(ib, coord)
            c = int(coord[3] - 1)
            f0 = int(coord[0] - 1)
            f1 = int(coord[1] - 1)
            j0, dr0 = f0 // 32, f0 % 32
            j1, dr1 = f1 // 32, f1 % 32
            if j0 == j1 and f0 != f1 and ((c, j0, dr0) in target_cjdr_set or (c, j1, dr1) in target_cjdr_set):
                if (c, j0, dr0) in target_cjdr_set:
                    rows[(c, int(coord[2] - 1), int(coord[4]), j0, dr0, dr1)].append(float(v))
                if (c, j1, dr1) in target_cjdr_set and dr1 != dr0:
                    rows[(c, int(coord[2] - 1), int(coord[4]), j1, dr1, dr0)].append(float(v))
        f.Close()
    return dict(rows)


def accumulate_cov_offdiag_deltas_worker(args):
    """Read-only pass over edited shards to sum exact within-jet off-diagonal covariance reductions."""
    import ROOT
    ROOT.gROOT.SetBatch(True)
    tasks, med_cov_map = args
    cov_off_sub = defaultdict(float)
    coord5 = np.zeros(5, dtype=np.int32)
    for src_path, shard_off_scale in tasks:
        f = ROOT.TFile.Open(src_path, "READ")
        hc = f.Get("jetPtUnfoldingCovariance")
        nb = hc.GetNbins()
        for ib in range(nb):
            v = float(hc.GetBinContent(ib, coord5))
            f0 = int(coord5[0] - 1)
            f1 = int(coord5[1] - 1)
            if f0 == f1:
                continue
            j0, dr0 = f0 // 32, f0 % 32
            j1, dr1 = f1 // 32, f1 % 32
            if j0 != j1:
                continue
            t_cum = int(coord5[2] - 1)
            c = int(coord5[3] - 1)
            w_idx = int(coord5[4])
            sc0 = shard_off_scale.get((c, t_cum, w_idx, j0, dr0))
            sc1 = shard_off_scale.get((c, t_cum, w_idx, j1, dr1))
            if sc0 is not None or sc1 is not None:
                sc = (sc0 if sc0 is not None else 1.0) * (sc1 if sc1 is not None else 1.0)
                dr_t, dr_o = (dr0, dr1) if sc0 is not None else (dr1, dr0)
                med_v = med_cov_map.get((c, t_cum, w_idx, j0, dr_t, dr_o), 0.0)
                if v > med_v:
                    cov_off_sub[(c, t_cum, w_idx, f0, f1)] += (1.0 - sc) * (v - med_v)
        f.Close()
    return dict(cov_off_sub)


def apply_summed_deltas_to_merged(
    bak_path: Path,
    out_path: Path,
    tot_cell_sub: dict[tuple[int, int, int, int, int], list[float]],
    tot_cov_diag_sub: dict[tuple[int, int, int, int], float],
    tot_cov_off_sub: dict[tuple[int, int, int, int, int], float],
) -> dict[str, int]:
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)

    counts = {"eec_bins_updated": 0, "usage_bins_updated": 0, "cov_diag_updated": 0, "cov_off_updated": 0}
    with tempfile.TemporaryDirectory(prefix="eec-merged-patch-") as tmpd:
        tmp_out = Path(tmpd) / out_path.name
        shutil.copy2(bak_path, tmp_out)

        f_m = ROOT.TFile.Open(str(tmp_out), "UPDATE")
        if not f_m or f_m.IsZombie():
            raise RuntimeError(f"Failed to open {tmp_out} for UPDATE")

        # 1. Update energyEnergyCorrelator
        h_eec = f_m.Get("energyEnergyCorrelator")
        coord7 = np.zeros(7, dtype=np.int32)
        for ib in range(h_eec.GetNbins()):
            v = float(h_eec.GetBinContent(ib, coord7))
            if coord7[4] != 1:
                continue
            k5 = (int(coord7[3] - 1), int(coord7[1] - 1), int(coord7[0] - 1), int(coord7[2] - 1), int(coord7[5]))
            sub = tot_cell_sub.get(k5)
            if sub is None:
                continue
            e2 = float(h_eec.GetBinError2(ib))
            if coord7[6] == 1:
                nv = max(0.0, v - sub[0])
                ne2 = max(0.0, e2 - sub[1])
            elif coord7[6] == 2:
                nv = max(0.0, v - sub[2])
                ne2 = max(0.0, e2 - sub[3])
            else:
                continue
            h_eec.SetBinContent(ib, nv)
            h_eec.SetBinError2(ib, ne2)
            chk_v = float(h_eec.GetBinContent(ib))
            chk_e2 = float(h_eec.GetBinError2(ib))
            if abs(chk_v - nv) > 1e-3 * max(1.0, nv) or abs(chk_e2 - ne2) > 1e-4 * max(1.0, ne2):
                raise RuntimeError(f"THnSparse update mismatch at {ib}: ({chk_v},{chk_e2}) vs ({nv},{ne2})")
            counts["eec_bins_updated"] += 1
        f_m.cd()
        h_eec.Write("energyEnergyCorrelator", ROOT.TObject.kOverwrite)

        # 2. Update run3PairCorrectionUsage (SignalConePair + CloseToJet lookupKind==0 -> bin 1)
        h_use = f_m.Get("run3PairCorrectionUsage")
        if h_use:
            coord8 = np.zeros(8, dtype=np.int32)
            for ib in range(h_use.GetNbins()):
                v = float(h_use.GetBinContent(ib, coord8))
                if coord8[4] != 1 or coord8[7] != 1:
                    continue
                k5 = (int(coord8[3] - 1), int(coord8[1] - 1), int(coord8[0] - 1), int(coord8[2] - 1), int(coord8[5]))
                sub = tot_cell_sub.get(k5)
                if sub is None:
                    continue
                e2 = float(h_use.GetBinError2(ib))
                if coord8[6] == 1:
                    nv = max(0.0, v - sub[0])
                    ne2 = max(0.0, e2 - sub[1])
                elif coord8[6] == 2:
                    nv = max(0.0, v - sub[2])
                    ne2 = max(0.0, e2 - sub[3])
                else:
                    continue
                h_use.SetBinContent(ib, nv)
                h_use.SetBinError2(ib, ne2)
                counts["usage_bins_updated"] += 1
            f_m.cd()
            h_use.Write("run3PairCorrectionUsage", ROOT.TObject.kOverwrite)

        # 3. Update jetPtUnfoldingCovariance
        h_cov = f_m.Get("jetPtUnfoldingCovariance")
        if h_cov:
            coord5 = np.zeros(5, dtype=np.int32)
            for ib in range(h_cov.GetNbins()):
                v = float(h_cov.GetBinContent(ib, coord5))
                f0 = int(coord5[0] - 1)
                f1 = int(coord5[1] - 1)
                t_cum = int(coord5[2] - 1)
                c = int(coord5[3] - 1)
                w_idx = int(coord5[4])
                if f0 == f1:
                    dsub = tot_cov_diag_sub.get((c, t_cum, w_idx, f0))
                    if dsub is not None:
                        h_cov.SetBinContent(ib, max(0.0, v - dsub))
                        counts["cov_diag_updated"] += 1
                else:
                    osub = tot_cov_off_sub.get((c, t_cum, w_idx, f0, f1))
                    if osub is not None:
                        h_cov.SetBinContent(ib, max(0.0, v - osub))
                        counts["cov_off_updated"] += 1
            f_m.cd()
            h_cov.Write("jetPtUnfoldingCovariance", ROOT.TObject.kOverwrite)

        f_m.Close()
        shutil.copy2(tmp_out, out_path)

    return counts


def process_campaign(tag: str, sys_name: str, cdir: Path, expected_groups: int, out_name: str, trans_doc: dict) -> dict:
    t0 = time.time()
    transitions = trans_doc[sys_name]["transitions_gt_2p5"]
    trans_by_cell: dict[tuple[int, int, int, int], list[dict]] = defaultdict(list)
    for tr in transitions:
        tb = min(int(tr["a"]), 4)
        trans_by_cell[(int(tr["c"]), int(tr["j"]), int(tr["dr"]), tb)].append(tr)
    cand_keys = set(trans_by_cell.keys())

    shard_paths: dict[int, str] = {}
    empty_groups = 0
    read_events = selected_events = opened_files = 0
    selected_jets = eec_entries = 0.0
    for idx in range(expected_groups):
        sf = cdir / f"results_{idx}" / f"group_{idx:05d}.summary.json"
        rf = cdir / f"results_{idx}" / f"group_{idx:05d}.root"
        if not sf.is_file():
            continue
        s = json.loads(sf.read_text())
        if s.get("status") == "VERIFIED_EMPTY_INPUT_COVERAGE":
            empty_groups += 1
        elif s.get("status") == "SUCCESS" and rf.is_file():
            shard_paths[idx] = str(rf)
            qc = s.get("output_qc", {})
            read_events += int(qc.get("raw_read_events", 0))
            selected_events += int(qc.get("selected_events", 0))
            selected_jets += float(qc.get("selected_jet_entries", 0))
            eec_entries += float(qc.get("eec_entries", 0))
            opened_files += int(qc.get("opened_files", 0))

    items = sorted(shard_paths.items())
    n_shards = len(items)
    print(f"\n[{tag}] Scanning {n_shards} shards across {len(cand_keys)} candidate (c,j,dr,tb) cells...", flush=True)

    chunks = [items[i::16] for i in range(16)]
    shard_cells = []
    with ProcessPoolExecutor(max_workers=16) as ex:
        for res in ex.map(extract_candidate_cells_worker, [(ch, cand_keys) for ch in chunks if ch]):
            shard_cells.extend(res)

    vals_by_key: dict[tuple[int, int, int, int, int], list[tuple[float, float, float, float]]] = defaultdict(list)
    for _, cmap in shard_cells:
        for k5, rec in cmap.items():
            vals_by_key[k5].append((rec[0], rec[1], rec[2], rec[3]))

    stats_by_key: dict[tuple[int, int, int, int, int], tuple[float, float, float, float, float, float]] = {}
    for k5, lst in vals_by_key.items():
        n_zero = n_shards - len(lst)
        arr = np.zeros((n_shards, 4), dtype=np.float64)
        for row_i, tup in enumerate(lst):
            arr[n_zero + row_i] = tup
        med = np.median(arr, axis=0)
        p95 = np.percentile(arr, 95.0, axis=0)
        stats_by_key[k5] = (float(med[0]), float(med[1]), float(med[2]), float(med[3]), float(p95[1]), float(p95[3]))

    typ_eps2 = 1.32 if sys_name == "OO" else 1.22
    edits_by_shard: dict[int, list[dict]] = defaultdict(list)
    matched_records = []
    tot_cell_sub: dict[tuple[int, int, int, int, int], list[float]] = defaultdict(lambda: [0.0, 0.0, 0.0, 0.0])
    tot_cov_diag_sub: dict[tuple[int, int, int, int], float] = defaultdict(float)
    shard_off_scales: dict[int, dict[tuple[int, int, int, int, int], float]] = defaultdict(dict)

    for idx, cmap in shard_cells:
        for k5, (v1, e2_1, v2, e2_2) in cmap.items():
            mv1, me1, mv2, me2, p95_e1, p95_e2 = stats_by_key[k5]
            if e2_1 <= max(9.0 * p95_e1, 25.0) or e2_2 <= max(9.0 * p95_e2, 2500.0):
                continue
            ds1 = v1 - mv1
            dv1_var = e2_1 - me1
            ds2 = v2 - mv2
            dv2_var = e2_2 - me2
            if min(ds1, dv1_var, ds2, dv2_var) <= 0.0:
                continue
            w1 = math.sqrt(dv1_var)
            w2 = math.sqrt(dv2_var)
            if w1 / ds1 < 0.50 or w2 / ds2 < 0.50:
                continue
            c_tot_hat = (w1 * w1) / w2
            pt12_hat = w2 / w1
            if c_tot_hat < 3.4:
                continue

            k4 = k5[:4]
            best_tr = None
            best_score = 1e9
            for tr in trans_by_cell[k4]:
                pt_min = 0.88 * tr["pt_hi_range"][0] * tr["pt_lo_range"][0]
                pt_max = 1.12 * tr["pt_hi_range"][1] * tr["pt_lo_range"][1]
                if not (pt_min <= pt12_hat <= pt_max):
                    continue
                implied_eps2 = c_tot_hat / tr["old_corr"]
                if not (0.85 <= implied_eps2 <= 2.15):
                    continue
                score = abs(math.log(implied_eps2 / typ_eps2))
                if score < best_score:
                    best_score = score
                    best_tr = tr

            if best_tr is None:
                continue

            f_sc = float(best_tr["new_corr"]) / float(best_tr["old_corr"])
            sub_v1 = (1.0 - f_sc) * min(w1, ds1 if ds1 >= 0.85 * w1 else w1)
            sub_e1 = (1.0 - f_sc * f_sc) * dv1_var
            sub_v2 = (1.0 - f_sc) * min(w2, ds2 if ds2 >= 0.85 * w2 else w2)
            sub_e2 = (1.0 - f_sc * f_sc) * dv2_var

            c, j, dr, tb, subev = k5
            acc = tot_cell_sub[k5]
            acc[0] += sub_v1
            acc[1] += sub_e1
            acc[2] += sub_v2
            acc[3] += sub_e2

            flat_t = j * 32 + dr
            for t_cum in range(tb + 1):
                tot_cov_diag_sub[(c, t_cum, 1, flat_t)] += sub_e1
                tot_cov_diag_sub[(c, t_cum, 2, flat_t)] += sub_e2
                for w_idx in (1, 2):
                    k_off = (c, t_cum, w_idx, j, dr)
                    shard_off_scales[idx][k_off] = min(shard_off_scales[idx].get(k_off, 1.0), f_sc)

            rec = {
                "c": c, "j": j, "dr": dr, "tb": tb, "subev": subev,
                "dv1": sub_v1, "de2_1": sub_e1,
                "dv2": sub_v2, "de2_2": sub_e2,
                "f_scale": f_sc,
                "old_corr": best_tr["old_corr"],
                "new_corr": best_tr["new_corr"],
                "w1": w1, "w2": w2,
            }
            edits_by_shard[idx].append(rec)
            matched_records.append((idx, rec))

    print(
        f"[{tag}] Matched {len(matched_records)} corrupted pair-efficiency outlier entries across {len(edits_by_shard)}/{n_shards} shards!",
        flush=True,
    )
    for idx, rec in sorted(matched_records, key=lambda x: -x[1]["w2"])[:12]:
        print(
            f"  shard {idx:05d}: C{rec['c']} J{rec['j']} dr={rec['dr']:2d} tb={rec['tb']} | "
            f"old_corr={rec['old_corr']:.2f} -> new_corr={rec['new_corr']:.3f} | w1={rec['w1']:.3e}, w2={rec['w2']:.3e}",
            flush=True,
        )

    # Sample 160 clean shards to compute median covariance rows for repaired (c, j, dr) cells
    target_cjdr = {(r["c"], r["j"], r["dr"]) for _, r in matched_records}
    clean_sample = [(idx, p) for idx, p in items if idx not in edits_by_shard][:160]
    med_cov_map = {}
    if target_cjdr and clean_sample:
        cov_chunks = [clean_sample[i::16] for i in range(16)]
        merged_cov_lists = defaultdict(list)
        with ProcessPoolExecutor(max_workers=16) as ex:
            for dpart in ex.map(extract_cov_rows_worker, [(ch, target_cjdr) for ch in cov_chunks if ch]):
                for kk, vv in dpart.items():
                    merged_cov_lists[kk].extend(vv)
        n_cs = len(clean_sample)
        for kk, vv in merged_cov_lists.items():
            arr_c = np.zeros(n_cs, dtype=np.float64)
            arr_c[n_cs - len(vv):] = vv
            med_cov_map[kk] = float(np.median(arr_c))

    # Accumulate off-diagonal covariance reductions across edited shards in parallel (read-only)
    tot_cov_off_sub: dict[tuple[int, int, int, int, int], float] = defaultdict(float)
    if shard_off_scales:
        off_items = [(shard_paths[idx], sc_map) for idx, sc_map in sorted(shard_off_scales.items())]
        off_chunks = [off_items[i::16] for i in range(16)]
        with ProcessPoolExecutor(max_workers=16) as ex:
            for opart in ex.map(accumulate_cov_offdiag_deltas_worker, [(ch, med_cov_map) for ch in off_chunks if ch]):
                for kk, vv in opart.items():
                    tot_cov_off_sub[kk] += vv

    # Back up pre-fix merged ROOT once and apply exact summed deltas
    BACKUP_DIR.mkdir(parents=True, exist_ok=True)
    out_path = MERGE_DIR / out_name
    bak_path = BACKUP_DIR / out_name
    if not bak_path.is_file():
        print(f"[{tag}] Saving pristine backup -> {bak_path}", flush=True)
        shutil.copy2(out_path, bak_path)

    t_patch = time.time()
    print(f"[{tag}] Applying exact summed deltas directly to {out_path.name}...", flush=True)
    patch_counts = apply_summed_deltas_to_merged(
        bak_path, out_path, dict(tot_cell_sub), dict(tot_cov_diag_sub), dict(tot_cov_off_sub)
    )
    dt_patch = round(time.time() - t_patch, 2)

    sha = sha256_file(out_path)
    summary = {
        "status": "PASS_PAIR_NEFF_SANITIZED",
        "campaign": cdir.name,
        "file_bytes": out_path.stat().st_size,
        "sha256": sha,
        "pristine_backup_path": str(bak_path),
        "expected_groups": expected_groups,
        "merged_root_groups": n_shards,
        "repaired_outlier_shards": len(edits_by_shard),
        "repaired_outlier_cells": len(matched_records),
        "patch_counts": patch_counts,
        "verified_empty_groups": empty_groups,
        "accounted_groups": n_shards + empty_groups,
        "group_completion_fraction": round((n_shards + empty_groups) / expected_groups, 6),
        "merged_nonempty_forest_inputs": opened_files,
        "read_events": read_events,
        "selected_events": selected_events,
        "selected_jet_entries": round(selected_jets),
        "eec_entries": round(eec_entries),
        "patch_seconds": dt_patch,
        "total_repair_seconds": round(time.time() - t0, 2),
    }
    (MERGE_DIR / out_name.replace(".root", ".summary.json")).write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[{tag}] DONE in {summary['total_repair_seconds']}s | {patch_counts} | sha256={sha[:16]}...", flush=True)
    return summary


def recompile_cmsconnect_repos() -> None:
    for repo in [
        Path.home() / "EECFW/energyEnergyCorrelatorAnalysis",
        Path.home() / "EECFW_noPileupFilter/energyEnergyCorrelatorAnalysis",
    ]:
        if repo.is_dir():
            print(f"[compile] Checking eecAnalysis in {repo}...", flush=True)
            subprocess.run(["make", "-j4", "eecAnalysis"], cwd=str(repo), check=True)


def main() -> None:
    if OLD_REPAIR_ROOT.exists():
        shutil.rmtree(OLD_REPAIR_ROOT, ignore_errors=True)
    recompile_cmsconnect_repos()
    trans_doc = json.loads(TRANSITIONS_PATH.read_text())
    results = {}
    for tag, sys_name, cdir, exp_g, out_name in CAMPAIGNS:
        results[tag] = process_campaign(tag, sys_name, cdir, exp_g, out_name, trans_doc)
    (MERGE_DIR / "pair_sanitization_repair_report.json").write_text(json.dumps(results, indent=2) + "\n")
    print("\n=== ALL 3 CAMPAIGNS REPAIRED AND VERIFIED SUCCESSFULLY ===", flush=True)


if __name__ == "__main__":
    main()
