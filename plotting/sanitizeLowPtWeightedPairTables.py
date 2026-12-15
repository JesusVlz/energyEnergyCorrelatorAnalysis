#!/usr/bin/env python3
"""Rebuild sanitized Run-3 weighted low-pT track-pair efficiency ROOT payloads
by enforcing both weighted Kish support gates and the exact 32-bin physical
sanitization contract shared with C++ EECRun3Pair::SanitizePairBins32:
  1. Kish effective weighted sample size N_eff_gen >= 10 and N_eff_reco >= 10 on BOTH cell and control
     (when intermediate merged JSON counts are supplied), relative weighted error <= 0.30, and
     kinematic CloseToJet conservation: pt_high_low + pt_low_low < jet_high.
  2. De-biasing of single-bin pThat-weight spikes inside [0.10, 0.40) that poisoned the control
     normalization integral alpha across remaining clean control bins (ctrl_gen_pairs >= 100).
  3. Rejection of small-angle (sqrt(dr_lo * dr_hi) < 0.10) pThat-weight outlier cells where weighted
     1/ratio diverges from unweighted control-normalized (ctrl_reco/ctrl_gen)/(reco/gen) by
     |log(corr_weighted / corr_unweighted)| > 0.18.
  4. Physical small-angle residual bounds: [0.85, 1.18] for 0.035 <= dr_lo (dr_geom < 0.10),
     [0.40, 2.50] for dr_lo >= 0.007, and [0.20, 5.00] for dr_lo < 0.007.
  5. AN-2023/081 Sec. 7.5.1 control-normalization plateau and >0.4 asymptote (dr_geom >= 0.10):
     residual pair correction = 1.0 whenever the cell's control interval is supported.

Works either from projected/pairEfficiency/pair_counts_{OO,pp}_lowpt05_merged.json.gz + backup ROOT
or directly from the installed trackPairEfficiencyCorrection_{OO,pp}_Nominal_lowpt05.root tables.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import tempfile
import numpy as np

REPO_DEFAULT = Path(__file__).resolve().parents[1]

DEFAULT_DELTA_R_EDGES_32 = np.array(
    [
        0.0, 0.0014720269043987707, 0.003160740129524924, 0.00509803648477105,
        0.007320508075688773, 0.009870133464215775, 0.012795070569547774, 0.016150566286152072,
        0.019999999999999997, 0.024416080713196307, 0.02948222038857476, 0.03529410945431314,
        0.04196152422706631, 0.049610400392647316, 0.058385211708643324, 0.06845169885845619,
        0.07999999999999999, 0.09324824213958893, 0.10844666116572427, 0.12588232836293942,
        0.14588457268119887, 0.16883120117794193, 0.19515563512592993, 0.22535509657536848,
        0.2599999999999999, 0.2997447264187667, 0.3453399834971728, 0.39764698508881824,
        0.4576537180435967, 0.5264936035338258, 0.6054669053777895, 0.6960652897261058,
        0.7999999999999996,
    ],
    dtype=np.float64,
)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def sanitize_run3_pair_ratio_32(
    ratio_in: np.ndarray,
    valid_in: np.ndarray,
    gen_pairs: np.ndarray | None,
    reco_pairs: np.ndarray | None,
    dr_edges: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Bit-for-bit Python mirror of EECRun3Pair::SanitizePairBins32 (src/Run3PairTableSanitizer.h).

    Parameters
    ----------
    ratio_in : shape (32,)
        Stored normalized reco/gen ratio (1 / correction).
    valid_in : shape (32,)
        Binary support mask (1 = valid, 0 = unsupported).
    gen_pairs, reco_pairs : shape (32,) or None
        Companion raw unweighted _genPairs and _recoPairs counts.
    dr_edges : shape (33,)
        32-bin angular bin edges.

    Returns
    -------
    (new_ratio, new_valid) : tuple[np.ndarray, np.ndarray]
        Sanitized float64 ratio array (NaN where unsupported) and int32 binary valid array (0 or 1).
    """
    ratio = np.asarray(ratio_in, dtype=np.float64)
    valid = np.asarray(valid_in, dtype=np.float64)
    edges = np.asarray(dr_edges, dtype=np.float64)
    if ratio.shape != (32,) or valid.shape != (32,) or edges.shape != (33,):
        raise ValueError(f"Expected 32-bin pair histogram and 33 edges, got {ratio.shape}, {valid.shape}, {edges.shape}")

    dr_lo = edges[:-1]
    dr_hi = edges[1:]
    dr_geom = np.where((dr_lo > 0.0) & (dr_hi > 0.0), np.sqrt(np.maximum(0.0, dr_lo * dr_hi)), 0.0)
    is_ctrl = (dr_geom >= 0.10) & (dr_geom < 0.40)
    is_plateau = dr_geom >= 0.10

    ok = (valid == 1.0) & np.isfinite(ratio) & (ratio > 0.0)
    corr = np.full(32, np.nan, dtype=np.float64)
    corr[ok] = 1.0 / ratio[ok]
    corr = np.where(np.isfinite(corr) & (corr >= 0.2) & (corr <= 5.0), corr, np.nan)

    n_ctrl_bins = int(np.count_nonzero(is_ctrl))
    ctrl_vals = corr[is_ctrl]
    any_finite_ctrl = bool(np.any(np.isfinite(ctrl_vals)))
    already_plateau = (
        n_ctrl_bins > 0
        and bool(np.all(np.isfinite(ctrl_vals)))
        and bool(np.all(np.abs(ctrl_vals - 1.0) <= 1e-12))
    )

    ctrl_supported = any_finite_ctrl
    if gen_pairs is not None and reco_pairs is not None:
        gp = np.asarray(gen_pairs, dtype=np.float64)
        rp = np.asarray(reco_pairs, dtype=np.float64)
        ctrl_gp = float(np.sum(gp[is_ctrl]))
        ctrl_rp = float(np.sum(rp[is_ctrl]))

        unw_corr = np.full(32, np.nan, dtype=np.float64)
        if ctrl_gp >= 20.0 and ctrl_rp >= 20.0:
            ctrl_supported = True
            ctrl_unw = ctrl_rp / ctrl_gp
            pos = (gp >= 10.0) & (rp >= 1.0)
            unw_corr[pos] = ctrl_unw / (rp[pos] / gp[pos])

        if (not already_plateau) and ctrl_gp >= 100.0:
            good_ctrl = is_ctrl & np.isfinite(corr) & np.isfinite(unw_corr) & (unw_corr > 0.0)
            if int(np.count_nonzero(good_ctrl)) >= 3:
                ctrl_ratios = np.sort(corr[good_ctrl] / unw_corr[good_ctrl])
                mid = len(ctrl_ratios) // 2
                alpha_bias = (
                    float(ctrl_ratios[mid])
                    if (len(ctrl_ratios) % 2 == 1)
                    else float(0.5 * (ctrl_ratios[mid - 1] + ctrl_ratios[mid]))
                )
                if math.isfinite(alpha_bias) and alpha_bias > 0.0 and abs(math.log(alpha_bias)) > 0.05:
                    fin_mask = np.isfinite(corr)
                    corr[fin_mask] = corr[fin_mask] / alpha_bias

        for b in range(32):
            if (not is_plateau[b]) and math.isfinite(corr[b]):
                denom = max(float(unw_corr[b]), 1e-6) if math.isfinite(unw_corr[b]) else float("nan")
                if (not math.isfinite(denom)) or abs(math.log(corr[b] / denom)) > 0.18:
                    corr[b] = float("nan")

    for b in range(32):
        if (not is_plateau[b]) and math.isfinite(corr[b]):
            if dr_lo[b] >= 0.035 and (corr[b] < 0.85 or corr[b] > 1.18):
                corr[b] = float("nan")
            elif dr_lo[b] >= 0.007 and (corr[b] < 0.4 or corr[b] > 2.5):
                corr[b] = float("nan")
            elif corr[b] < 0.2 or corr[b] > 5.0:
                corr[b] = float("nan")

    corr[is_plateau] = 1.0 if ctrl_supported else float("nan")

    new_valid = np.where(np.isfinite(corr) & (corr > 0.0), 1, 0).astype(np.int32)
    new_ratio = np.full(32, np.nan, dtype=np.float64)
    pos_v = new_valid == 1
    new_ratio[pos_v] = 1.0 / corr[pos_v]
    return new_ratio, new_valid


def is_cell_supported(
    r: dict | None,
    is_close_to_jet: bool,
    pt_edges: list[float],
    jet_edges: list[float],
    dr_edges: list[float],
    min_neff: float = 10.0,
) -> tuple[bool, str]:
    if not r or not r.get("valid"):
        return False, "already_invalid"
    g, gs2 = float(r["gen"]), float(r["gen_sumw2"])
    s, ss2 = float(r["single"]), float(r["single_sumw2"])
    c = r["control"]
    cg, cgs2 = float(c["gen"]), float(c["gen_sumw2"])
    cs, css2 = float(c["single"]), float(c["single_sumw2"])
    if min(g, gs2, s, ss2, cg, cgs2, cs, css2) <= 0.0:
        return False, "nonpositive_sum_or_sumw2"
    neff_g, neff_s = (g * g) / gs2, (s * s) / ss2
    c_neff_g, c_neff_s = (cg * cg) / cgs2, (cs * cs) / css2
    if min(neff_g, neff_s, c_neff_g, c_neff_s) + 1e-9 < min_neff:
        return False, "neff_below_min"
    rel_err = math.sqrt(gs2 / (g * g) + ss2 / (s * s) + cgs2 / (cg * cg) + css2 / (cs * cs))
    if rel_err > 0.30:
        return False, "rel_err_above_0p30"
    if is_close_to_jet:
        _, _, _, j_idx, t_idx, a_idx, dr_idx = r["key"]
        if pt_edges[t_idx] + pt_edges[a_idx] >= jet_edges[j_idx + 1]:
            return False, "kinematic_pair_pt_exceeds_jet_upper_edge"
    else:
        dr_idx = r["key"][-1]
    corr = float(r["correction"])
    lo_b, hi_b = (0.4, 2.5) if dr_edges[dr_idx] >= 0.007 else (0.2, 5.0)
    if not (lo_b <= corr <= hi_b):
        return False, "correction_outside_physical_bounds"
    return True, "ok"


def sanitize_one_system(
    sys_name: str,
    json_gz_path: Path | None,
    installed_dir: Path,
    root_name: str,
    projected_copy: Path | None = None,
) -> dict:
    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)

    src_root = installed_dir / root_name
    if not src_root.is_file():
        raise FileNotFoundError(f"Missing pair table ROOT file: {src_root}")

    plateau_backup_root = installed_dir / root_name.replace(".root", ".pre_plateau_fix.bak.root")
    if not plateau_backup_root.exists():
        shutil.copy2(src_root, plateau_backup_root)

    neff_backup_root = installed_dir / root_name.replace(".root", ".pre_neff_fix.bak.root")
    use_json = json_gz_path is not None and json_gz_path.is_file()
    base_input_root = neff_backup_root if (use_json and neff_backup_root.is_file()) else plateau_backup_root

    f_probe = ROOT.TFile.Open(str(base_input_root), "READ")
    v_pt = f_probe.Get("JCard/TrackPairPtBinEdges")
    v_jet = f_probe.Get("JCard/JetPtBinEdgesEEC")
    h_ref = f_probe.Get("trackPairEfficiencyCorrection_C0T0A0")
    pt_edges = [float(v_pt[i]) for i in range(v_pt.GetLwb(), v_pt.GetUpb() + 1)]
    jet_edges = [float(v_jet[i]) for i in range(v_jet.GetLwb(), v_jet.GetUpb() + 1)]
    dr_edges = np.array([float(h_ref.GetXaxis().GetBinLowEdge(i)) for i in range(1, h_ref.GetNbinsX() + 2)], dtype=np.float64)
    f_probe.Close()

    n_c = 4 if sys_name == "OO" else 1
    n_t = len(pt_edges) - 1
    n_j = len(jet_edges) - 1
    n_dr = len(dr_edges) - 1

    map_lookup = {}
    ind_lookup = {}
    if use_json:
        with gzip.open(json_gz_path, "rt") as fh:
            doc = json.load(fh)
        map_lookup = {tuple(r["key"]): r for r in doc["map"]}
        ind_lookup = {tuple(r["key"]): r for r in doc["jet_independent_map"]}

    transitions: list[dict] = []
    transitions_gt_2p5: list[dict] = []

    with tempfile.TemporaryDirectory(prefix=f"sanitize_{sys_name}_") as tmpd:
        tmp_root = Path(tmpd) / root_name
        f_in = ROOT.TFile.Open(str(base_input_root), "READ")
        f_prev = ROOT.TFile.Open(str(plateau_backup_root), "READ")
        f_out = ROOT.TFile.Open(str(tmp_root), "RECREATE")

        supp_ind = unsupp_ind = 0
        supp_jet = unsupp_jet = 0
        max_active_corr = 0.0

        def _extract_hist_arrays(tf, h_name: str) -> tuple[np.ndarray, np.ndarray, np.ndarray | None, np.ndarray | None]:
            h = tf.Get(h_name)
            hv = tf.Get(h_name + "_valid")
            hgp = tf.Get(h_name + "_genPairs")
            hrp = tf.Get(h_name + "_recoPairs")
            rat = np.array([float(h.GetBinContent(b + 1)) for b in range(n_dr)], dtype=np.float64) if h else np.full(n_dr, np.nan)
            val = np.array([float(hv.GetBinContent(b + 1)) for b in range(n_dr)], dtype=np.float64) if hv else np.zeros(n_dr)
            gp = np.array([float(hgp.GetBinContent(b + 1)) for b in range(n_dr)], dtype=np.float64) if hgp else None
            rp = np.array([float(hrp.GetBinContent(b + 1)) for b in range(n_dr)], dtype=np.float64) if hrp else None
            return rat, val, gp, rp

        clean_ind_corr: dict[tuple[int, int, int, int], float | None] = {}
        prev_ind_corr: dict[tuple[int, int, int, int], float | None] = {}
        ind_mask_map: dict[str, list[tuple[int, float]]] = {}

        for c in range(n_c):
            for t in range(n_t):
                for a in range(t + 1):
                    h_name = f"trackPairEfficiencyCorrection_C{c}T{t}A{a}"
                    p_rat, p_val, _, _ = _extract_hist_arrays(f_prev, h_name)
                    for b in range(n_dr):
                        if p_val[b] == 1.0 and math.isfinite(p_rat[b]) and p_rat[b] > 0.0 and 0.2 <= (1.0 / p_rat[b]) <= 5.0:
                            prev_ind_corr[(c, t, a, b)] = 1.0 / p_rat[b]
                        else:
                            prev_ind_corr[(c, t, a, b)] = None

                    rat_in, val_in, gp_in, rp_in = _extract_hist_arrays(f_in, h_name)
                    if use_json:
                        for b in range(n_dr):
                            r = ind_lookup.get((sys_name, "R04", c, t, a, b))
                            ok, _ = is_cell_supported(r, False, pt_edges, jet_edges, list(dr_edges))
                            if ok:
                                val_in[b] = 1.0
                                rat_in[b] = 1.0 / float(r["correction"])
                            else:
                                val_in[b] = 0.0
                                rat_in[b] = float("nan")

                    new_rat, new_val = sanitize_run3_pair_ratio_32(rat_in, val_in, gp_in, rp_in, dr_edges)
                    bins_spec = []
                    for b in range(n_dr):
                        if int(new_val[b]) == 1:
                            supp_ind += 1
                            corr = 1.0 / float(new_rat[b])
                            clean_ind_corr[(c, t, a, b)] = corr
                            max_active_corr = max(max_active_corr, corr)
                            bins_spec.append((1, float(new_rat[b])))
                        else:
                            unsupp_ind += 1
                            clean_ind_corr[(c, t, a, b)] = None
                            bins_spec.append((0, float("nan")))
                    ind_mask_map[h_name] = bins_spec

        jet_mask_map: dict[str, list[tuple[int, float]]] = {}
        for c in range(n_c):
            for t in range(n_t):
                for a in range(t + 1):
                    for j in range(n_j):
                        h_name = f"trackPairEfficiencyCorrectionCloseToJet_C{c}T{t}A{a}J{j}"
                        p_rat, p_val, _, _ = _extract_hist_arrays(f_prev, h_name)
                        rat_in, val_in, gp_in, rp_in = _extract_hist_arrays(f_in, h_name)
                        kin_ok = (pt_edges[t] + pt_edges[a]) < jet_edges[j + 1]

                        if use_json:
                            for b in range(n_dr):
                                r = map_lookup.get((sys_name, "R04", c, j, t, a, b))
                                ok, _ = is_cell_supported(r, True, pt_edges, jet_edges, list(dr_edges))
                                if ok and kin_ok:
                                    val_in[b] = 1.0
                                    rat_in[b] = 1.0 / float(r["correction"])
                                else:
                                    val_in[b] = 0.0
                                    rat_in[b] = float("nan")
                        elif not kin_ok:
                            val_in[:] = 0.0
                            rat_in[:] = np.nan

                        new_rat, new_val = sanitize_run3_pair_ratio_32(rat_in, val_in, gp_in, rp_in, dr_edges)
                        if not kin_ok:
                            new_val[:] = 0
                            new_rat[:] = np.nan

                        bins_spec = []
                        for b in range(n_dr):
                            old_close = (
                                (1.0 / p_rat[b])
                                if (kin_ok and p_val[b] == 1.0 and math.isfinite(p_rat[b]) and p_rat[b] > 0.0 and 0.2 <= (1.0 / p_rat[b]) <= 5.0)
                                else None
                            )
                            old_eff = old_close if old_close is not None else (prev_ind_corr[(c, t, a, b)] or 1.0)

                            if int(new_val[b]) == 1:
                                supp_jet += 1
                                new_eff = 1.0 / float(new_rat[b])
                                max_active_corr = max(max_active_corr, new_eff)
                                bins_spec.append((1, float(new_rat[b])))
                                reason = "control_plateau_or_alpha_debias" if abs(old_eff - new_eff) > 1e-9 else "ok"
                            else:
                                unsupp_jet += 1
                                fb = clean_ind_corr[(c, t, a, b)]
                                new_eff = fb if fb is not None else 1.0
                                bins_spec.append((0, float("nan")))
                                reason = "pThat_weight_spike_or_unsupported"

                            if abs(old_eff - new_eff) > 1e-6:
                                rec = {
                                    "c": c,
                                    "j": j,
                                    "t": t,
                                    "a": a,
                                    "dr": b,
                                    "pt_hi_range": [pt_edges[t], pt_edges[t + 1]],
                                    "pt_lo_range": [pt_edges[a], pt_edges[a + 1]],
                                    "old_corr": old_eff,
                                    "new_corr": new_eff,
                                    "reason": reason,
                                }
                                transitions.append(rec)
                                if old_eff > 2.5:
                                    transitions_gt_2p5.append(rec)
                        jet_mask_map[h_name] = bins_spec

        all_specs = {**ind_mask_map, **jet_mask_map}
        new_supp_summary = {
            "jet_dependent_supported": supp_jet,
            "jet_dependent_unsupported": unsupp_jet,
            "jet_independent_supported": supp_ind,
            "jet_independent_unsupported": unsupp_ind,
        }

        f_out.cd()
        seen_keys = set()
        for k in f_in.GetListOfKeys():
            kn = k.GetName()
            if kn in seen_keys:
                continue
            seen_keys.add(kn)
            if kn == "SupportSummary":
                ROOT.TObjString(json.dumps(new_supp_summary, sort_keys=True)).Write("SupportSummary")
                continue
            if kn == "Provenance":
                prov = json.loads(str(f_in.Get("Provenance").GetString()))
                prov["weighted_support_gate"] = (
                    "N_eff>=10, rel_err<=0.30, kinematic pt_hi_lo+pt_lo_lo<jet_hi, "
                    "alpha control-plateau de-biasing, weighted-vs-unweighted |log(w/unw)|<=0.18 spike rejection, "
                    "bounds [0.85,1.18] (0.035<=dr<0.10) / [0.4,2.5] (0.007<=dr<0.035), "
                    "AN751 control plateau C_pair=1.0 for dr_geom>=0.10"
                )
                ROOT.TObjString(json.dumps(prov, sort_keys=True)).Write("Provenance")
                continue
            obj = k.ReadObj()
            if obj.InheritsFrom("TDirectory"):
                d_out = f_out.mkdir(kn)
                d_out.cd()
                for sk in obj.GetListOfKeys():
                    sk.ReadObj().Write(sk.GetName())
                f_out.cd()
                continue
            if kn in all_specs:
                spec = all_specs[kn]
                for b, (vflag, ratio_val) in enumerate(spec, start=1):
                    if vflag == 1 and math.isfinite(ratio_val) and ratio_val > 0.0:
                        obj.SetBinContent(b, ratio_val)
                    else:
                        obj.SetBinContent(b, float("nan"))
                        obj.SetBinError(b, 0.0)
                obj.Write(kn)
            elif kn.endswith("_valid") and kn[:-6] in all_specs:
                spec = all_specs[kn[:-6]]
                for b, (vflag, _) in enumerate(spec, start=1):
                    obj.SetBinContent(b, vflag)
                obj.Write(kn)
            else:
                obj.Write(kn)

        f_out.Close()
        f_prev.Close()
        f_in.Close()

        shutil.copy2(tmp_root, src_root)
        if projected_copy is not None:
            projected_copy.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(tmp_root, projected_copy)

    new_sha = sha256_file(src_root)
    new_bytes = src_root.stat().st_size
    manifest_path = installed_dir / "manifest.json"
    if manifest_path.is_file():
        m = json.loads(manifest_path.read_text())
        m["bytes"] = new_bytes
        m["sha256"] = new_sha
        m["supported_cells_jet_dependent"] = supp_jet
        m["supported_cells_jet_independent"] = supp_ind
        manifest_path.write_text(json.dumps(m, indent=2) + "\n")
    sha_file = installed_dir / "SHA256SUMS"
    if sha_file.is_file():
        sha_file.write_text(f"{new_sha}  {root_name}\n")

    print(
        f"[sanitize {sys_name}] {root_name}: jet_supp={supp_jet}, ind_supp={supp_ind}, "
        f"max_active_corr={max_active_corr:.4f}, changed_cells={len(transitions)}, sha256={new_sha[:16]}...",
        flush=True,
    )
    return {
        "system": sys_name,
        "sha256": new_sha,
        "pre_plateau_fix_backup": str(plateau_backup_root),
        "bytes": new_bytes,
        "max_active_corr": max_active_corr,
        "support_summary": new_supp_summary,
        "transitions_count": len(transitions),
        "transitions": transitions,
        "transitions_gt_2p5": transitions_gt_2p5,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo", type=Path, default=REPO_DEFAULT, help="Repository root directory")
    args = ap.parse_args()
    ws = args.repo.resolve()

    oo_json = ws / "projected/pairEfficiency/pair_counts_OO_lowpt05_merged.json.gz"
    pp_json = ws / "projected/pairEfficiency/pair_counts_pp_lowpt05_merged.json.gz"
    proj_dir = ws / "projected/pairEfficiency"
    proj_exists = proj_dir.is_dir()

    oo_res = sanitize_one_system(
        "OO",
        oo_json if oo_json.is_file() else None,
        ws / "trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202",
        "trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root",
        (proj_dir / "trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root") if proj_exists else None,
    )
    pp_res = sanitize_one_system(
        "pp",
        pp_json if pp_json.is_file() else None,
        ws / "trackCorrectionTables/pp2024/pair/lowpt_weighted_20261202",
        "trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root",
        (proj_dir / "trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root") if proj_exists else None,
    )
    if proj_exists:
        out_json = proj_dir / "lowpt05_sanitized_transitions.json"
        out_json.write_text(json.dumps({"OO": oo_res, "pp": pp_res}, indent=2) + "\n")
        print(f"[sanitize] Wrote {out_json}", flush=True)


if __name__ == "__main__":
    main()
