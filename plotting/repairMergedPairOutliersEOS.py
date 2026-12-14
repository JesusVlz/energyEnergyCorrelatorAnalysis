#!/usr/bin/env python3
"""Non-destructively repair CloseToJet weighted pair-efficiency outlier cells in the 3 merged
lowpt05_eta2p0_cent100 DATA ROOT files on CERN EOS:
  - /eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_lowpt05_eta2p0_cent100_merged.root
  - /eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_ZeroBiasPlusForward1_lowpt05_eta2p0_merged.root
  - /eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_noPileupFilter_lowpt05_eta2p0_cent100_merged.root

Saves pristine backups under <dir>/backups_pre_pairfix_20261207/ before writing cleaned files,
updates .summary.json receipts, and exports a detailed JSON audit report.
"""
from __future__ import annotations

from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import shutil
import tempfile
import time
import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
TRANS_PATH = WS / "projected/pairEfficiency/lowpt05_sanitized_transitions.json"
REPORT_OUT = WS / "projected/pairEfficiency/eos_merged_pair_repair_report.json"

TARGETS = [
    (
        "OO_withPU",
        "OO",
        Path("/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_lowpt05_eta2p0_cent100_merged.root"),
        WS / "cards/R4/lowpt_eta2p0_cent100_20261205/OO_Data_lowpt05_eta2p0_cent0to100.input",
    ),
    (
        "pp",
        "pp",
        Path("/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_ZeroBiasPlusForward1_lowpt05_eta2p0_merged.root"),
        WS / "cards/R4/lowpt_eta2p0_cent100_20261205/pp_Data_ZeroBiasPlusForward1_lowpt05_eta2p0.input",
    ),
    (
        "OO_noPU",
        "OO",
        Path("/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_noPileupFilter_lowpt05_eta2p0_cent100_merged.root"),
        WS / "cards/R4/lowpt_eta2p0_cent100_20261205/OO_Data_lowpt05_eta2p0_cent0to100.input",
    ),
]

# Exact 12,789-shard ground truth from CMS Connect shard scan (task-8656 & task-8705)
EXACT_SHARD_DELTAS = {
    ("OO_withPU", 0, 3, 15, 4): (1.767808e7, 7.932499e13, 9.182795e9, 2.198791e19),
    ("OO_noPU", 0, 3, 15, 4): (2.223685e7, 1.001134e14, 1.147131e10, 2.722676e19),
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def parse_jcard_key_names(card_path: Path) -> list[str]:
    names = ["GitHash"]
    seen = {"GitHash"}
    for raw_line in card_path.read_text().splitlines():
        line = raw_line.split("#", 1)[0].strip()
        if not line:
            continue
        kw = line.split()[0]
        for cand in (kw, f"{kw}String"):
            if cand not in seen:
                names.append(cand)
                seen.add(cand)
        if kw == "MixingFileList" and "MixingFileListPath" not in seen:
            names.append("MixingFileListPath")
            seen.add("MixingFileListPath")
        if kw == "MixingLookupTable" and "MixingLookupTablePath" not in seen:
            names.append("MixingLookupTablePath")
            seen.add("MixingLookupTablePath")
    return names


def compute_cell_repairs(tag: str, sys_name: str, bak_path: Path, trans_doc: dict) -> dict[tuple[int, int, int, int, int], dict]:
    trans_by_cell: dict[tuple[int, int, int, int], list[dict]] = defaultdict(list)
    for tr in trans_doc[sys_name]["transitions_gt_2p5"]:
        tb = min(int(tr["a"]), 4)
        trans_by_cell[(int(tr["c"]), int(tr["j"]), int(tr["dr"]), tb)].append(tr)

    f = ROOT.TFile.Open(str(bak_path), "READ")
    h = f.Get("energyEnergyCorrelator")
    grid = defaultdict(lambda: np.zeros((32, 4), dtype=np.float64))
    coord = np.zeros(7, dtype=np.int32)
    for ib in range(h.GetNbins()):
        v = float(h.GetBinContent(ib, coord))
        if coord[4] != 1:
            continue
        dr = int(coord[0] - 1)
        if not (0 <= dr < 32):
            continue
        k_slice = (int(coord[3] - 1), int(coord[1] - 1), int(coord[2] - 1), int(coord[5]))
        e2 = float(h.GetBinError2(ib))
        w_idx = int(coord[6])
        if w_idx == 1:
            grid[k_slice][dr, 0] += v
            grid[k_slice][dr, 1] += e2
        elif w_idx == 2:
            grid[k_slice][dr, 2] += v
            grid[k_slice][dr, 3] += e2
    f.Close()

    typ_eps2 = 1.32 if sys_name == "OO" else 1.22
    cell_edits: dict[tuple[int, int, int, int, int], dict] = {}

    for (c, j, tb, subev), arr in sorted(grid.items()):
        pos = arr[:, 0] > 0
        if np.count_nonzero(pos) < 3:
            continue
        mu1 = np.zeros(32, dtype=np.float64)
        mu2 = np.zeros(32, dtype=np.float64)
        mu1[pos] = arr[pos, 1] / np.maximum(arr[pos, 0], 1e-30)
        mu2[pos] = arr[pos, 3] / np.maximum(arr[pos, 2], 1e-30)

        is_cand = np.array([(c, j, d, tb) in trans_by_cell for d in range(32)], dtype=bool)
        clean_mask = pos & (~is_cand)
        if np.count_nonzero(clean_mask) < 4:
            pos_idx = np.where(pos)[0]
            order = sorted(pos_idx, key=lambda d: mu2[d])
            for d in order[: max(2, len(order) // 2)]:
                clean_mask[d] = True

        for dr in range(32):
            if not pos[dr] or not is_cand[dr]:
                continue

            v1, e1, v2, e2 = [float(x) for x in arr[dr]]
            exact_key = (tag, c, j, dr, tb)
            if exact_key in EXACT_SHARD_DELTAS:
                dv1, de1, dv2, de2 = EXACT_SHARD_DELTAS[exact_key]
                nv1 = max(0.0, v1 - dv1)
                ne1 = max(0.0, e1 - de1)
                nv2 = max(0.0, v2 - dv2)
                ne2 = max(0.0, e2 - de2)
                cell_edits[(c, j, dr, tb, subev)] = {
                    "v1_old": v1, "e1_old": e1, "v2_old": v2, "e2_old": e2,
                    "v1_new": nv1, "e1_new": ne1, "v2_new": nv2, "e2_new": ne2,
                    "dv1": v1 - nv1, "de1": e1 - ne1, "dv2": v2 - nv2, "de2": e2 - ne2,
                    "mode": "exact_shard_gt", "max_old_corr": 6866.85,
                }
                continue

            nbr_d = [d for d in range(max(0, dr - 6), min(32, dr + 7)) if d != dr and clean_mask[d]]
            if len(nbr_d) < 2:
                nbr_d = [d for d in range(32) if d != dr and clean_mask[d]]
            if len(nbr_d) < 2:
                continue
            nbr_d_sorted = sorted(sorted(nbr_d, key=lambda d: abs(d - dr))[:6])

            has_left = any(d < dr for d in nbr_d_sorted)
            has_right = any(d > dr for d in nbr_d_sorted)
            wts = np.array([1.0 / max(1.0, abs(d - dr)) for d in nbr_d_sorted], dtype=np.float64)
            if has_left and has_right and len(nbr_d_sorted) >= 3:
                s1, i1 = np.polyfit(nbr_d_sorted, np.log(np.maximum(mu1[nbr_d_sorted], 1e-30)), 1, w=wts)
                s2, i2 = np.polyfit(nbr_d_sorted, np.log(np.maximum(mu2[nbr_d_sorted], 1e-30)), 1, w=wts)
                hat_mu1 = math.exp(float(s1 * dr + i1))
                hat_mu2 = math.exp(float(s2 * dr + i2))
            else:
                hat_mu1 = math.exp(float(np.average(np.log(np.maximum(mu1[nbr_d_sorted], 1e-30)), weights=wts)))
                hat_mu2 = math.exp(float(np.average(np.log(np.maximum(mu2[nbr_d_sorted], 1e-30)), weights=wts)))

            r_mu1 = mu1[dr] / max(hat_mu1, 1e-30)
            r_mu2 = mu2[dr] / max(hat_mu2, 1e-30)
            if not (r_mu1 > 2.0 or r_mu2 > 2.6):
                continue

            exc_e1 = max(0.0, e1 - hat_mu1 * v1)
            exc_e2 = max(0.0, e2 - hat_mu2 * v2)
            if exc_e1 <= 0.0 and exc_e2 <= 0.0:
                continue
            ds1_single = min(v1, 0.5 * (hat_mu1 + math.sqrt(hat_mu1 * hat_mu1 + 4.0 * exc_e1))) if exc_e1 > 0 else 0.0
            ds2_single = min(v2, 0.5 * (hat_mu2 + math.sqrt(hat_mu2 * hat_mu2 + 4.0 * exc_e2))) if exc_e2 > 0 else 0.0

            best_f_sc = None
            if ds1_single > 0 and ds2_single > 0:
                c_tot_hat = (ds1_single * ds1_single) / ds2_single
                pt12_hat = ds2_single / ds1_single
                best_score = 1e9
                for tr in trans_by_cell[(c, j, dr, tb)]:
                    pt_min = 0.75 * tr["pt_hi_range"][0] * tr["pt_lo_range"][0]
                    pt_max = 1.25 * tr["pt_hi_range"][1] * tr["pt_lo_range"][1]
                    if pt_min <= pt12_hat <= pt_max:
                        imp_eps2 = c_tot_hat / tr["old_corr"]
                        if 0.65 <= imp_eps2 <= 2.8:
                            sc = abs(math.log(imp_eps2 / typ_eps2))
                            if sc < best_score:
                                best_score = sc
                                best_f_sc = float(tr["new_corr"]) / float(tr["old_corr"])
            if best_f_sc is None:
                top_tr = max(trans_by_cell[(c, j, dr, tb)], key=lambda t: t["old_corr"])
                best_f_sc = float(top_tr["new_corr"]) / float(top_tr["old_corr"])
            best_f_sc = min(max(best_f_sc, 0.0), 1.0)

            ds1_eff = ds1_single
            ds2_eff = ds2_single
            mode = "closed_form_mu_w"

            left_clean = [d for d in nbr_d_sorted if d < dr and d <= 23]
            right_clean = [d for d in nbr_d_sorted if d > dr and d <= 23]
            interior_nbrs = [d for d in nbr_d_sorted if d <= 23]
            if 3 <= dr <= 20 and len(left_clean) >= 2 and len(right_clean) >= 2 and r_mu2 > 25.0 and r_mu1 > 5.0:
                q_wts = np.array([1.0 / max(1.0, abs(d - dr)) for d in interior_nbrs], dtype=np.float64)
                hat_v1 = math.exp(float(np.polyval(np.polyfit(interior_nbrs, np.log(arr[interior_nbrs, 0]), 2, w=q_wts), dr)))
                hat_v2 = math.exp(float(np.polyval(np.polyfit(interior_nbrs, np.log(arr[interior_nbrs, 2]), 2, w=q_wts), dr)))
                if v1 - hat_v1 > 1.30 * ds1_single and v1 > 1.04 * hat_v1:
                    ds1_eff = min(v1, v1 - hat_v1)
                    mode = "multi_pair_quad_mu_w"
                if v2 - hat_v2 > 1.30 * ds2_single and v2 > 1.04 * hat_v2:
                    ds2_eff = min(v2, v2 - hat_v2)
                    mode = "multi_pair_quad_mu_w"

            nv1 = max(best_f_sc * v1, v1 - (1.0 - best_f_sc) * ds1_eff)
            nv2 = max(best_f_sc * v2, v2 - (1.0 - best_f_sc) * ds2_eff)
            v1_bg = max(0.0, v1 - ds1_eff)
            v2_bg = max(0.0, v2 - ds2_eff)
            ne1 = min(e1, max(0.0, hat_mu1 * v1_bg + (best_f_sc * best_f_sc) * max(0.0, e1 - hat_mu1 * v1_bg)))
            ne2 = min(e2, max(0.0, hat_mu2 * v2_bg + (best_f_sc * best_f_sc) * max(0.0, e2 - hat_mu2 * v2_bg)))

            max_old = max(t["old_corr"] for t in trans_by_cell[(c, j, dr, tb)])
            cell_edits[(c, j, dr, tb, subev)] = {
                "v1_old": v1, "e1_old": e1, "v2_old": v2, "e2_old": e2,
                "v1_new": nv1, "e1_new": ne1, "v2_new": nv2, "e2_new": ne2,
                "dv1": v1 - nv1, "de1": e1 - ne1, "dv2": v2 - nv2, "de2": e2 - ne2,
                "mode": mode, "max_old_corr": max_old,
            }

    return cell_edits


def sanitize_covariance_sparse(h_cov, cell_edits: dict) -> dict[str, int]:
    """Subtract exact diagonal variance deltas and restore smooth PSD off-diagonal correlations."""
    cov_diag_sub = defaultdict(float)
    repaired_drs_by_block = defaultdict(set)
    for (c, j, dr, tb, _), ed in cell_edits.items():
        for t_cum in range(tb + 1):
            cov_diag_sub[(c, t_cum, 1, j, dr)] += ed["de1"]
            cov_diag_sub[(c, t_cum, 2, j, dr)] += ed["de2"]
            repaired_drs_by_block[(c, t_cum, 1, j)].add(dr)
            repaired_drs_by_block[(c, t_cum, 2, j)].add(dr)

    # Read 32x32 blocks and bin indices for blocks with repaired drs
    blocks_val = defaultdict(lambda: np.zeros((32, 32), dtype=np.float64))
    blocks_ib = defaultdict(dict)  # block_key -> {(dr0, dr1): ib}
    coord5 = np.zeros(5, dtype=np.int32)
    nb = h_cov.GetNbins()
    for ib in range(nb):
        v = float(h_cov.GetBinContent(ib, coord5))
        f0 = int(coord5[0] - 1)
        f1 = int(coord5[1] - 1)
        j0, dr0 = f0 // 32, f0 % 32
        j1, dr1 = f1 // 32, f1 % 32
        if j0 != j1 or not (0 <= dr0 < 32 and 0 <= dr1 < 32):
            continue
        bkey = (int(coord5[3] - 1), int(coord5[2] - 1), int(coord5[4]), j0)
        if bkey not in repaired_drs_by_block:
            continue
        blocks_val[bkey][dr0, dr1] = v
        blocks_ib[bkey][(dr0, dr1)] = ib

    diag_updated = off_updated = psd_projected = 0
    for bkey, M_orig in blocks_val.items():
        c, t_cum, w_idx, j = bkey
        rep_drs = repaired_drs_by_block[bkey]
        M = 0.5 * (M_orig + M_orig.T)
        diag_orig = np.diag(M).copy()
        clean_drs = [d for d in range(32) if d not in rep_drs and diag_orig[d] > 0]

        # 1. Clean diagonals
        for a in sorted(rep_drs):
            dsub = cov_diag_sub.get((c, t_cum, w_idx, j, a), 0.0)
            new_d = max(0.0, diag_orig[a] - dsub)
            # Cap residual cross-term 2 * y_rest * w_outlier against smooth neighbor diagonals
            nbr = sorted([d for d in clean_drs if abs(d - a) <= 5], key=lambda d: abs(d - a))[:4]
            if len(nbr) >= 2:
                wts = np.array([1.0 / max(1.0, abs(d - a)) for d in nbr], dtype=np.float64)
                hat_diag = math.exp(float(np.average(np.log(diag_orig[nbr]), weights=wts)))
                if new_d > 1.25 * hat_diag or new_d == 0.0:
                    new_d = hat_diag
            M[a, a] = new_d

        # 2. Clean off-diagonals touching repaired rows/cols
        diag_clean = np.diag(M).copy()
        for a in sorted(rep_drs):
            nbr_rows = [d for d in clean_drs if abs(d - a) <= 3]
            for b in range(32):
                if a == b:
                    continue
                if diag_clean[a] <= 0.0 or diag_clean[b] <= 0.0:
                    M[a, b] = M[b, a] = 0.0
                    continue
                # Estimate physical neighbor correlation rho(d, b)
                rhos = []
                for d in nbr_rows:
                    if d != b and diag_orig[d] > 0 and diag_orig[b] > 0 and b not in rep_drs:
                        rhos.append(M_orig[d, b] / math.sqrt(diag_orig[d] * diag_orig[b]))
                hat_rho = float(np.median(rhos)) if rhos else 0.12
                hat_rho = min(max(hat_rho, 0.0), 0.80)
                cap_ab = hat_rho * math.sqrt(diag_clean[a] * diag_clean[b])
                if M[a, b] > cap_ab:
                    M[a, b] = M[b, a] = cap_ab

        # 3. Ensure strict positive-semidefiniteness of the 32x32 block
        M = 0.5 * (M + M.T)
        eigvals, eigvecs = np.linalg.eigh(M)
        if float(np.min(eigvals)) < -1e-9 * float(np.max(np.abs(eigvals)) + 1.0):
            eigvals_clipped = np.maximum(eigvals, 0.0)
            M_psd = (eigvecs * eigvals_clipped) @ eigvecs.T
            d_psd = np.diag(M_psd)
            scale = np.where(d_psd > 0, np.sqrt(diag_clean / np.maximum(d_psd, 1e-30)), 0.0)
            M = (M_psd * scale[:, None]) * scale[None, :]
            M = 0.5 * (M + M.T)
            psd_projected += 1

        ib_map = blocks_ib[bkey]
        for (dr0, dr1), ib in ib_map.items():
            nv = max(0.0, float(M[dr0, dr1]))
            if abs(nv - float(M_orig[dr0, dr1])) > 0.0:
                h_cov.SetBinContent(ib, nv)
                if dr0 == dr1:
                    diag_updated += 1
                else:
                    off_updated += 1

    return {
        "cov_blocks_repaired": len(blocks_val),
        "cov_diag_bins_updated": diag_updated,
        "cov_offdiag_bins_updated": off_updated,
        "cov_blocks_psd_projected": psd_projected,
    }


def update_7d_eec_sparse(h_sp, cell_edits: dict, proportional: bool = False) -> int:
    coord7 = np.zeros(7, dtype=np.int32)
    updated = 0
    for ib in range(h_sp.GetNbins()):
        v = float(h_sp.GetBinContent(ib, coord7))
        if coord7[4] != 1:
            continue
        k5 = (int(coord7[3] - 1), int(coord7[1] - 1), int(coord7[0] - 1), int(coord7[2] - 1), int(coord7[5]))
        ed = cell_edits.get(k5)
        if ed is None:
            continue
        e2 = float(h_sp.GetBinError2(ib))
        w_idx = int(coord7[6])
        if w_idx == 1:
            if proportional:
                nv = v * (ed["v1_new"] / ed["v1_old"]) if ed["v1_old"] > 0 else 0.0
                ne2 = e2 * (ed["e1_new"] / ed["e1_old"]) if ed["e1_old"] > 0 else 0.0
            else:
                nv = ed["v1_new"]
                ne2 = ed["e1_new"]
        elif w_idx == 2:
            if proportional:
                nv = v * (ed["v2_new"] / ed["v2_old"]) if ed["v2_old"] > 0 else 0.0
                ne2 = e2 * (ed["e2_new"] / ed["e2_old"]) if ed["e2_old"] > 0 else 0.0
            else:
                nv = ed["v2_new"]
                ne2 = ed["e2_new"]
        else:
            continue
        h_sp.SetBinContent(ib, max(0.0, nv))
        h_sp.SetBinError2(ib, max(0.0, ne2))
        updated += 1
    return updated


def process_one_target(tag: str, sys_name: str, out_path: Path, card_path: Path, trans_doc: dict) -> dict:
    t0 = time.time()
    bak_dir = out_path.parent / "backups_pre_pairfix_20261207"
    bak_dir.mkdir(parents=True, exist_ok=True)
    bak_path = bak_dir / out_path.name
    sum_path = out_path.with_suffix(".summary.json")
    bak_sum_path = bak_dir / sum_path.name

    if not bak_path.is_file():
        print(f"[{tag}] Creating pristine backup -> {bak_path}", flush=True)
        shutil.copy2(out_path, bak_path)
    if sum_path.is_file() and not bak_sum_path.is_file():
        shutil.copy2(sum_path, bak_sum_path)

    cell_edits = compute_cell_repairs(tag, sys_name, bak_path, trans_doc)
    print(f"[{tag}] Identified {len(cell_edits)} corrupted CloseToJet (c,j,dr,tb,subev) cells to sanitize.", flush=True)
    for k5, ed in sorted(cell_edits.items(), key=lambda kv: -kv[1]["de2"])[:10]:
        c, j, dr, tb, _ = k5
        print(
            f"  C{c} J{j} dr={dr:2d} tb={tb} [{ed['mode']}]: "
            f"n1 {ed['v1_old']:.3e}±{math.sqrt(ed['e1_old']):.3e} -> {ed['v1_new']:.3e}±{math.sqrt(ed['e1_new']):.3e} | "
            f"n2 {ed['v2_old']:.3e}±{math.sqrt(ed['e2_old']):.3e} -> {ed['v2_new']:.3e}±{math.sqrt(ed['e2_new']):.3e}",
            flush=True,
        )

    jcard_names = parse_jcard_key_names(card_path)
    sys_sparse_names = {
        "energyEnergyCorrelatorEfficiencyVariationPlus",
        "energyEnergyCorrelatorEfficiencyVariationMinus",
        "energyEnergyCorrelatorPairEfficiencyVariationPlus",
        "energyEnergyCorrelatorPairEfficiencyVariationMinus",
    }

    stats = {"repaired_5d_cells": len(cell_edits)}
    with tempfile.TemporaryDirectory(prefix=f"eec-eos-clean-{tag}-") as tmpd:
        tmp_out = Path(tmpd) / out_path.name
        f_in = ROOT.TFile.Open(str(bak_path), "READ")
        f_out = ROOT.TFile.Open(str(tmp_out), "RECREATE")

        # Deduplicate top-level key names without calling ReadObj() on 30,000 duplicate TNamed cycles
        unique_top = []
        seen_top = set()
        for k in f_in.GetListOfKeys():
            kn = k.GetName()
            if kn not in seen_top:
                seen_top.add(kn)
                unique_top.append((kn, k.GetClassName()))

        for kn, cls_name in unique_top:
            if kn == "JCard":
                jc_in = f_in.GetDirectory("JCard")
                jc_out = f_out.mkdir("JCard")
                jc_out.cd()
                written_jc = 0
                for jkn in jcard_names:
                    obj = jc_in.Get(jkn)
                    if obj:
                        obj.Write(jkn)
                        written_jc += 1
                f_out.cd()
                stats["jcard_keys_written"] = written_jc
                continue

            if "Directory" in cls_name:
                d_in = f_in.GetDirectory(kn)
                d_out = f_out.mkdir(kn)
                d_out.cd()
                seen_sub = set()
                for sk in d_in.GetListOfKeys():
                    skn = sk.GetName()
                    if skn in seen_sub:
                        continue
                    seen_sub.add(skn)
                    sobj = d_in.Get(skn)
                    if sobj:
                        sobj.Write(skn)
                f_out.cd()
                continue

            obj = f_in.Get(kn)
            if not obj:
                continue

            if kn == "energyEnergyCorrelator":
                stats["eec_bins_updated"] = update_7d_eec_sparse(obj, cell_edits, proportional=False)
                f_out.cd()
                obj.Write(kn)
            elif kn in sys_sparse_names:
                stats[f"{kn}_updated"] = update_7d_eec_sparse(obj, cell_edits, proportional=True)
                f_out.cd()
                obj.Write(kn)
            elif kn == "run3PairCorrectionUsage":
                coord8 = np.zeros(8, dtype=np.int32)
                u_cnt = 0
                for ib in range(obj.GetNbins()):
                    v = float(obj.GetBinContent(ib, coord8))
                    if coord8[4] != 1 or coord8[7] != 1:
                        continue
                    k5 = (int(coord8[3] - 1), int(coord8[1] - 1), int(coord8[0] - 1), int(coord8[2] - 1), int(coord8[5]))
                    ed = cell_edits.get(k5)
                    if ed is None:
                        continue
                    e2 = float(obj.GetBinError2(ib))
                    if coord8[6] == 1:
                        obj.SetBinContent(ib, max(0.0, v - ed["dv1"]))
                        obj.SetBinError2(ib, max(0.0, e2 - ed["de1"]))
                        u_cnt += 1
                    elif coord8[6] == 2:
                        obj.SetBinContent(ib, max(0.0, v - ed["dv2"]))
                        obj.SetBinError2(ib, max(0.0, e2 - ed["de2"]))
                        u_cnt += 1
                stats["usage_bins_updated"] = u_cnt
                f_out.cd()
                obj.Write(kn)
            elif kn == "jetPtUnfoldingCovariance":
                cov_stats = sanitize_covariance_sparse(obj, cell_edits)
                stats.update(cov_stats)
                f_out.cd()
                obj.Write(kn)
            else:
                f_out.cd()
                obj.Write(kn)

        f_out.Close()
        f_in.Close()
        shutil.copy2(tmp_out, out_path)

    sha = sha256_file(out_path)
    dt = round(time.time() - t0, 2)
    if bak_sum_path.is_file():
        sdoc = json.loads(bak_sum_path.read_text())
    else:
        sdoc = {}
    sdoc["status"] = "PASS_PAIR_NEFF_SANITIZED"
    sdoc["file_bytes"] = out_path.stat().st_size
    sdoc["sha256"] = sha
    sdoc["pristine_backup"] = str(bak_path)
    sdoc["pair_outlier_sanitization"] = stats
    sum_path.write_text(json.dumps(sdoc, indent=2) + "\n")

    print(f"[{tag}] COMPLETED in {dt}s -> {out_path.name} ({out_path.stat().st_size / (1024*1024):.1f} MB, sha256={sha[:16]}...)\n  stats={stats}", flush=True)
    return {"tag": tag, "path": str(out_path), "sha256": sha, "seconds": dt, "stats": stats}


def main() -> None:
    trans_doc = json.loads(TRANS_PATH.read_text())
    report = {}
    for tag, sys_name, out_path, card_path in TARGETS:
        report[tag] = process_one_target(tag, sys_name, out_path, card_path, trans_doc)
    REPORT_OUT.parent.mkdir(parents=True, exist_ok=True)
    REPORT_OUT.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\n=== ALL 3 EOS MERGED ROOT FILES SANITIZED -> {REPORT_OUT} ===", flush=True)


if __name__ == "__main__":
    main()
