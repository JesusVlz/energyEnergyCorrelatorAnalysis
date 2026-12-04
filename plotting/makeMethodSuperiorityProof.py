#!/usr/bin/env python3
"""Complete-chain bidirectional ground-truth closure & Subevent=2 truth-contamination validation.

Tests three known ground-truth hypotheses using statistically independent Half-A forward folding
plus real Run-3 measured B_mix(pT, dr), unfolded blindly with Half-B and with freshly refit Jussi
pol2/pol1 K-factors on each pseudo-dataset (plus swapped Half-B -> Half-A check):
  - H0 (Null Truth): True OO/pp == 1.000, True R_CP == 1.000 everywhere
  - H+ (Wake Enhancement Truth): True wide-angle > 1
  - H- (Wide Suppression Truth): True wide-angle < 1 (bidirectional confirmation-bias check)
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parent))
from buildMethodologyFixedUnfoldingCache import (
    N_JET, N_DR, WIN, COL, REG_COL, REG_MID, REG_WID, JET_EDGES,
    bayes_unfold_diag, bayes_unfold_1d, extract_diag_mc, construct_pure_signal_response,
    load_data_channel, normalize_on_win, check_mc_signal_response_provenance,
    resolve_mc_centrality_tag,
)

DEFAULT_REPO = Path(__file__).resolve().parent.parent

REPORTED_JBINS = [
    (3, "30–40 GeV"),
    (4, "40–60 GeV"),
    (5, "60–80 GeV"),
    (6, "80–100 GeV"),
    (7, "100–200 GeV"),
]


def setup_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 10.0,
        "axes.labelsize": 11.0,
        "axes.titlesize": 10.8,
        "axes.linewidth": 1.15,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": False,
        "legend.fontsize": 8.8,
    })


def reg_means(r_full: np.ndarray, w_full: np.ndarray) -> list[float]:
    return [
        round(float(np.sum(r_full[REG_COL] * w_full[REG_COL]) / np.sum(w_full[REG_COL])), 4),
        round(float(np.sum(r_full[REG_MID] * w_full[REG_MID]) / np.sum(w_full[REG_MID])), 4),
        round(float(np.sum(r_full[REG_WID] * w_full[REG_WID]) / np.sum(w_full[REG_WID])), 4),
    ]


def compute_jussi_k_factors_for_dataset(
    f_1d,
    ctag_1d: str,
    stage_1d: str,
    raw2_counts: np.ndarray,
    bmix2_counts: np.ndarray,
    deg: int,
) -> dict[int, float]:
    h2 = f_1d[f"oneDimJetPtResp_OO_{stage_1d}_{ctag_1d}"]
    M1d = h2.values()
    e_reco = h2.axis(0).edges()
    e_true = h2.axis(1).edges()
    c_reco = 0.5 * (e_reco[:-1] + e_reco[1:])
    c_true = 0.5 * (e_true[:-1] + e_true[1:])

    fit_jbins = [2, 3, 4, 5, 6, 7, 8]
    x_pts, rsb_pts, shifts = [], [], {}

    for jb in fit_jbins:
        jlo, jhi = JET_EDGES[jb], JET_EDGES[jb + 1]
        m_r = (c_reco >= jlo) & (c_reco < jhi)
        m_t = (c_true >= jlo) & (c_true < jhi)

        w_t_marginal = M1d.sum(axis=0)[m_t]
        pt_true_in_bin = float(np.sum(c_true[m_t] * w_t_marginal) / max(np.sum(w_t_marginal), 1e-30))

        w_t_given_r = M1d[m_r, :].sum(axis=0)
        pt_true_given_reco = float(np.sum(c_true * w_t_given_r) / max(np.sum(w_t_given_r), 1e-30))

        w_r_marginal = M1d[m_r, :].sum(axis=1)
        pt_reco_mean = float(np.sum(c_reco[m_r] * w_r_marginal) / max(np.sum(w_r_marginal), 1e-30))

        shifts[jb] = (pt_reco_mean, pt_true_in_bin - pt_true_given_reco)
        sig_i = float(np.sum(raw2_counts[jb, :] - bmix2_counts[jb, :]))
        bg_i = float(np.sum(bmix2_counts[jb, :]))
        if bg_i > 0.0 and sig_i > 0.0 and jb <= 7:
            x_pts.append(pt_reco_mean)
            rsb_pts.append(sig_i / bg_i)

    poly = np.poly1d(np.polyfit(np.array(x_pts), np.array(rsb_pts), deg=deg))
    k_out = {}
    for j_idx, _ in REPORTED_JBINS:
        pt_r, d_pt = shifts[j_idx]
        k_out[j_idx] = max(float(poly(pt_r)), 1e-6) / max(float(poly(pt_r + d_pt)), 1e-6)
    return k_out


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=Path, default=DEFAULT_REPO, help="Workspace root containing projected/ inputs")
    p.add_argument("--allow-collinear-anchored-surrogate", action="store_true")
    p.add_argument("--stage-dir", type=Path, default=None)
    return p.parse_args()


def main() -> None:
    args = parse_args()
    repo = args.repo.resolve()
    data_dir = repo / "projected" / "DATA"
    mc_dir = repo / "projected" / "MC_responses"
    fix_dir = repo / "projected" / "unfolded_DATA_methodology_fixed"
    fig_dir = repo / "figures" / "methodology_fixed_verification"

    setup_style()
    fix_npz = np.load(fix_dir / "methodology_fixed_bundle.npz")
    jussi_json = json.loads((fig_dir / "jussi_repo_comparison_summary.json").read_text())

    edges = fix_npz["dr_edges"]
    w = np.diff(edges)
    edges_w = edges[WIN.start:WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])

    f_oo_data = uproot.open(data_dir / "OO_lowpt_DATA_n1_projected.root")
    f_pp_data = uproot.open(data_dir / "ppZB_lowpt_DATA_n1_projected.root")
    f_oo_dm = uproot.open(mc_dir / "OO_lowpt_wgen_dataMatched_n1.root")
    f_pp_dm = uproot.open(mc_dir / "pp_lowpt_wgen_dataMatched_n1.root")
    f_oo_py = uproot.open(mc_dir / "OO_lowpt_wgen_pythiaPrior_n1.root")
    f_pp_py = uproot.open(mc_dir / "pp_lowpt_wgen_pythiaPrior_n1.root")
    f_oo_ha = uproot.open(mc_dir / "OO_lowpt_wgen_dataMatched_halfA_n1.root")
    f_oo_hb = uproot.open(mc_dir / "OO_lowpt_wgen_dataMatched_halfB_n1.root")
    f_pp_ha = uproot.open(mc_dir / "pp_lowpt_wgen_dataMatched_halfA_n1.root")
    f_pp_hb = uproot.open(mc_dir / "pp_lowpt_wgen_dataMatched_halfB_n1.root")
    f_1d = uproot.open(mc_dir / "MC_1Dresponse_and_inclusiveJet_projections.root")

    rmode_oo = check_mc_signal_response_provenance(
        f_oo_ha, "OO_lowpt_wgen_dataMatched_halfA_n1.root", True, args.allow_collinear_anchored_surrogate
    )
    c0_mc = resolve_mc_centrality_tag(f_oo_ha, "OO", "C1", "C0")
    cp_mc = resolve_mc_centrality_tag(f_oo_ha, "OO", "C3", "C2")

    report = {
        "oo_response_mode": rmode_oo,
        "test1_mc_truth_contamination_Subevent2": {},
        "test2_injection_closure_T1p0_HalfA_to_HalfB": {},
        "test2_reverse_split_H0_HalfB_to_HalfA": {},
        "test3_real_data_prior_spread_T1p0": {},
    }

    t_idx = 1  # pT_trk > 1.0 GeV
    _, _, T2_oo_py, _, _ = extract_diag_mc(f_oo_py, f"{c0_mc}T{t_idx}")
    _, _, T2_pp_py, _, _ = extract_diag_mc(f_pp_py, f"C0T{t_idx}")
    _, _, T2_oo_dm, _, _ = extract_diag_mc(f_oo_dm, f"{c0_mc}T{t_idx}")
    _, _, T2_pp_dm, _, _ = extract_diag_mc(f_pp_dm, f"C0T{t_idx}")

    truth_contam_curves_py, truth_contam_curves_dm = {}, {}
    for jb, jlbl in REPORTED_JBINS:
        q_oo_py, _, _ = normalize_on_win(T2_oo_py[jb] / w, None, w)
        q_pp_py, _, _ = normalize_on_win(T2_pp_py[jb] / w, None, w)
        q_oo_dm, _, _ = normalize_on_win(T2_oo_dm[jb] / w, None, w)
        q_pp_dm, _, _ = normalize_on_win(T2_pp_dm[jb] / w, None, w)

        r_py = q_oo_py / q_pp_py
        r_dm = q_oo_dm / q_pp_dm
        truth_contam_curves_py[jb] = r_py
        truth_contam_curves_dm[jb] = r_dm
        report["test1_mc_truth_contamination_Subevent2"][jlbl] = {
            "pythiaPrior_col_mid_wide": reg_means(r_py, w),
            "dataMatched_col_mid_wide": reg_means(r_dm, w),
        }

    Ad_oo0_ha_raw, Adv_oo0_ha_raw, T2_oo0_ha_raw, T2v_oo0_ha_raw, _ = extract_diag_mc(f_oo_ha, f"{c0_mc}T{t_idx}")
    Ad_oop_ha_raw, Adv_oop_ha_raw, T2_oop_ha_raw, T2v_oop_ha_raw, _ = extract_diag_mc(f_oo_ha, f"{cp_mc}T{t_idx}")
    Ad_pp_ha_raw, Adv_pp_ha_raw, T2_pp_ha_raw, T2v_pp_ha_raw, _ = extract_diag_mc(f_pp_ha, f"C0T{t_idx}")

    Ad_oo0_hb_raw, Adv_oo0_hb_raw, T2_oo0_hb_raw, T2v_oo0_hb_raw, _ = extract_diag_mc(f_oo_hb, f"{c0_mc}T{t_idx}")
    Ad_oop_hb_raw, Adv_oop_hb_raw, T2_oop_hb_raw, T2v_oop_hb_raw, _ = extract_diag_mc(f_oo_hb, f"{cp_mc}T{t_idx}")
    Ad_pp_hb_raw, Adv_pp_hb_raw, T2_pp_hb_raw, T2v_pp_hb_raw, _ = extract_diag_mc(f_pp_hb, f"C0T{t_idx}")

    Ad_oo0_py_raw, _, T2_oo0_py_raw, _, _ = extract_diag_mc(f_oo_py, f"{c0_mc}T{t_idx}")
    Ad_oop_py_raw, _, T2_oop_py_raw, _, _ = extract_diag_mc(f_oo_py, f"{cp_mc}T{t_idx}")
    Ad_pp_py_raw, _, T2_pp_py_raw, _, _ = extract_diag_mc(f_pp_py, f"C0T{t_idx}")

    Ad_pp_ha_p, _, T2_pp_ha_p, _ = construct_pure_signal_response(
        False, "NATIVE_VACUUM_PP_MC", Ad_pp_ha_raw, Adv_pp_ha_raw, T2_pp_ha_raw, T2v_pp_ha_raw,
        Ad_pp_ha_raw, Adv_pp_ha_raw, T2_pp_ha_raw, T2v_pp_ha_raw
    )
    Ad_oo0_ha_p, _, T2_oo0_ha_p, _ = construct_pure_signal_response(
        True, rmode_oo, Ad_oo0_ha_raw, Adv_oo0_ha_raw, T2_oo0_ha_raw, T2v_oo0_ha_raw,
        Ad_pp_ha_p, Adv_pp_ha_raw, T2_pp_ha_p, T2v_pp_ha_raw
    )
    Ad_oop_ha_p, _, T2_oop_ha_p, _ = construct_pure_signal_response(
        True, rmode_oo, Ad_oop_ha_raw, Adv_oop_ha_raw, T2_oop_ha_raw, T2v_oop_ha_raw,
        Ad_pp_ha_p, Adv_pp_ha_raw, T2_pp_ha_p, T2v_pp_ha_raw
    )

    Ad_pp_hb_p, _, T2_pp_hb_p, _ = construct_pure_signal_response(
        False, "NATIVE_VACUUM_PP_MC", Ad_pp_hb_raw, Adv_pp_hb_raw, T2_pp_hb_raw, T2v_pp_hb_raw,
        Ad_pp_hb_raw, Adv_pp_hb_raw, T2_pp_hb_raw, T2v_pp_hb_raw
    )
    Ad_oo0_hb_p, _, T2_oo0_hb_p, _ = construct_pure_signal_response(
        True, rmode_oo, Ad_oo0_hb_raw, Adv_oo0_hb_raw, T2_oo0_hb_raw, T2v_oo0_hb_raw,
        Ad_pp_hb_p, Adv_pp_hb_raw, T2_pp_hb_p, T2v_pp_hb_raw
    )
    Ad_oop_hb_p, _, T2_oop_hb_p, _ = construct_pure_signal_response(
        True, rmode_oo, Ad_oop_hb_raw, Adv_oop_hb_raw, T2_oop_hb_raw, T2v_oop_hb_raw,
        Ad_pp_hb_p, Adv_pp_hb_raw, T2_pp_hb_p, T2v_pp_hb_raw
    )

    d_oo0 = load_data_channel(f_oo_data, 0, t_idx, w)
    d_oop = load_data_channel(f_oo_data, 2, t_idx, w)
    d_pp = load_data_channel(f_pp_data, 0, t_idx, w)
    s_data_oo0_c = d_oo0["s_reco2_counts"]
    s_data_oop_c = d_oop["s_reco2_counts"]
    s_data_pp_c = d_pp["s_reco2_counts"]
    bmix_oo0_c = d_oo0["bmix2_d"] * w[None, :]
    bmix_oop_c = d_oop["bmix2_d"] * w[None, :]
    bmix_pp_c = d_pp["bmix2_d"] * w[None, :]

    def build_data_scaled_nature(Ad_gen, T2_gen, s_data_c):
        M1 = Ad_gen[:, :, COL].sum(axis=2)
        T1 = T2_gen[:, COL].sum(axis=1)
        obs1 = np.zeros(N_JET)
        obs1[2:] = np.maximum(s_data_c[2:, COL].sum(axis=1), 0.0)
        u1 = bayes_unfold_1d(M1, T1, obs1, n_iter=4)
        w1 = np.where(T1 > 0.0, u1 / np.maximum(T1, 1e-30), 1.0)
        w1[:2] = w1[2]
        P_gen = np.zeros_like(Ad_gen)
        pos = T2_gen > 0.0
        P_gen[:, pos] = Ad_gen[:, pos] / T2_gen[None, pos]
        T_true_base = T2_gen * w1[:, None]
        return P_gen, T_true_base

    P_oo0_nat, T_oo0_base = build_data_scaled_nature(Ad_oo0_ha_p, T2_oo0_ha_p, s_data_oo0_c)
    P_oop_nat, T_oop_base = build_data_scaled_nature(Ad_oop_ha_p, T2_oop_ha_p, s_data_oop_c)
    P_pp_nat, T_pp_base = build_data_scaled_nature(Ad_pp_ha_p, T2_pp_ha_p, s_data_pp_c)

    dr_centers = np.sqrt(np.maximum(edges[:-1], 1e-5) * edges[1:])
    for jt in range(N_JET):
        area_pp = float(np.sum(T_pp_base[jt, WIN]))
        if area_pp > 0.0:
            shape_pp = T_pp_base[jt, :] / area_pp
            T_oo0_base[jt, :] = float(np.sum(T_oo0_base[jt, WIN])) * shape_pp
            T_oop_base[jt, :] = float(np.sum(T_oop_base[jt, WIN])) * shape_pp

    # Reverse direction Half-B nature -> Half-A unfolding for H0 reciprocal check
    P_oo0_rev, T_oo0_rev = build_data_scaled_nature(Ad_oo0_hb_p, T2_oo0_hb_p, s_data_oo0_c)
    P_oop_rev, T_oop_rev = build_data_scaled_nature(Ad_oop_hb_p, T2_oop_hb_p, s_data_oop_c)
    P_pp_rev, T_pp_rev = build_data_scaled_nature(Ad_pp_hb_p, T2_pp_hb_p, s_data_pp_c)
    for jt in range(N_JET):
        area_pp = float(np.sum(T_pp_rev[jt, WIN]))
        if area_pp > 0.0:
            shape_pp = T_pp_rev[jt, :] / area_pp
            T_oo0_rev[jt, :] = float(np.sum(T_oo0_rev[jt, WIN])) * shape_pp
            T_oop_rev[jt, :] = float(np.sum(T_oop_rev[jt, WIN])) * shape_pp

    Raw_oo0_rev = np.einsum("rjb,jb->rb", P_oo0_rev, T_oo0_rev) + bmix_oo0_c
    Raw_oop_rev = np.einsum("rjb,jb->rb", P_oop_rev, T_oop_rev) + bmix_oop_c
    Raw_pp_rev = np.einsum("rjb,jb->rb", P_pp_rev, T_pp_rev) + bmix_pp_c
    U_oo0_rev = bayes_unfold_diag(Ad_oo0_ha_p, T2_oo0_ha_p, Raw_oo0_rev - bmix_oo0_c, n_iter=5)
    U_oop_rev = bayes_unfold_diag(Ad_oop_ha_p, T2_oop_ha_p, Raw_oop_rev - bmix_oop_c, n_iter=5)
    U_pp_rev = bayes_unfold_diag(Ad_pp_ha_p, T2_pp_ha_p, Raw_pp_rev - bmix_pp_c, n_iter=5)
    for jb, jlbl in REPORTED_JBINS:
        qo, _, _ = normalize_on_win(U_oo0_rev[jb] / w, None, w)
        qc, _, _ = normalize_on_win(U_oop_rev[jb] / w, None, w)
        qp, _, _ = normalize_on_win(U_pp_rev[jb] / w, None, w)
        report["test2_reverse_split_H0_HalfB_to_HalfA"][jlbl] = {
            "OO_over_pp_wide_bias_pct": round(100.0 * (reg_means(qo / qp, w)[2] - 1.0), 2),
            "R_CP_wide_bias_pct": round(100.0 * (reg_means(qo / qc, w)[2] - 1.0), 2),
        }

    def make_modulation(mode: str) -> np.ndarray:
        M = np.ones((N_JET, N_DR), dtype=float)
        if mode == "H0_null":
            return M
        wake_bump = np.exp(-0.5 * ((np.log(dr_centers / 0.30)) / 0.48) ** 2)
        dip_bump = -0.35 * np.exp(-0.5 * ((np.log(dr_centers / 0.085)) / 0.45) ** 2)
        col_bump = 0.35 * np.exp(-0.5 * ((np.log(dr_centers / 0.016)) / 0.55) ** 2)
        prof = col_bump + dip_bump + wake_bump
        for jt in range(2, N_JET):
            pt_mid = 0.5 * (JET_EDGES[jt] + min(JET_EDGES[jt + 1], 200.0))
            amp = 0.085 * (50.0 / max(pt_mid, 30.0)) ** 0.45
            M[jt, :] = 1.0 + (amp if mode == "H_plus_wake" else -amp) * prof
        return M

    closure_curves = {}
    for mode, _ in [
        ("H0_null", "H0: Null Truth (True Ratio = 1.00)"),
        ("H_plus_wake", "H+: Injected Wake Enhancement (True Wide > 1)"),
        ("H_minus_supp", "H-: Injected Wide Suppression (True Wide < 1)"),
    ]:
        M_mod = make_modulation(mode)
        M_per = 1.0 + 0.18 * (M_mod - 1.0)
        T_oo0_true = T_oo0_base * M_mod
        T_oop_true = T_oop_base * M_per
        T_pp_true = T_pp_base.copy()

        Raw_oo0 = np.einsum("rjb,jb->rb", P_oo0_nat, T_oo0_true) + bmix_oo0_c
        Raw_oop = np.einsum("rjb,jb->rb", P_oop_nat, T_oop_true) + bmix_oop_c
        Raw_pp = np.einsum("rjb,jb->rb", P_pp_nat, T_pp_true) + bmix_pp_c

        U_oo0_fix = bayes_unfold_diag(Ad_oo0_hb_p, T2_oo0_hb_p, Raw_oo0 - bmix_oo0_c, n_iter=5)
        U_oop_fix = bayes_unfold_diag(Ad_oop_hb_p, T2_oop_hb_p, Raw_oop - bmix_oop_c, n_iter=5)
        U_pp_fix = bayes_unfold_diag(Ad_pp_hb_p, T2_pp_hb_p, Raw_pp - bmix_pp_c, n_iter=5)

        U_oo0_jus_raw = bayes_unfold_diag(Ad_oo0_py_raw, T2_oo0_py_raw, Raw_oo0, n_iter=4)
        U_oop_jus_raw = bayes_unfold_diag(Ad_oop_py_raw, T2_oop_py_raw, Raw_oop, n_iter=4)
        U_pp_jus_raw = bayes_unfold_diag(Ad_pp_py_raw, T2_pp_py_raw, Raw_pp, n_iter=4)
        k_oo0_py = compute_jussi_k_factors_for_dataset(f_1d, "C0-30", "pythiaPrior", Raw_oo0, bmix_oo0_c, deg=2)
        k_oop_py = compute_jussi_k_factors_for_dataset(f_1d, "C50-90", "pythiaPrior", Raw_oop, bmix_oop_c, deg=1)

        U_oo0_jdm_raw = bayes_unfold_diag(Ad_oo0_hb_raw, T2_oo0_hb_raw, Raw_oo0, n_iter=4)
        U_oop_jdm_raw = bayes_unfold_diag(Ad_oop_hb_raw, T2_oop_hb_raw, Raw_oop, n_iter=4)
        U_pp_jdm_raw = bayes_unfold_diag(Ad_pp_hb_raw, T2_pp_hb_raw, Raw_pp, n_iter=4)
        k_oo0_dm = compute_jussi_k_factors_for_dataset(f_1d, "C0-30", "dataMatched", Raw_oo0, bmix_oo0_c, deg=2)
        k_oop_dm = compute_jussi_k_factors_for_dataset(f_1d, "C50-90", "dataMatched", Raw_oop, bmix_oop_c, deg=1)

        report["test2_injection_closure_T1p0_HalfA_to_HalfB"][mode] = {"OO_over_pp": {}, "R_CP": {}}
        closure_curves[mode] = {}

        for jb, jlbl in REPORTED_JBINS:
            q_t_oo0, _, _ = normalize_on_win(T_oo0_true[jb] / w, None, w)
            q_t_oop, _, _ = normalize_on_win(T_oop_true[jb] / w, None, w)
            q_t_pp, _, _ = normalize_on_win(T_pp_true[jb] / w, None, w)

            q_f_oo0, _, _ = normalize_on_win(U_oo0_fix[jb] / w, None, w)
            q_f_oop, _, _ = normalize_on_win(U_oop_fix[jb] / w, None, w)
            q_f_pp, _, _ = normalize_on_win(U_pp_fix[jb] / w, None, w)

            ys_oo0 = float(np.sum(U_oo0_jus_raw[jb]) / max(np.sum(Raw_oo0[jb]), 1e-30))
            ys_oop = float(np.sum(U_oop_jus_raw[jb]) / max(np.sum(Raw_oop[jb]), 1e-30))
            ys_pp = float(np.sum(U_pp_jus_raw[jb]) / max(np.sum(Raw_pp[jb]), 1e-30))
            q_j_oo0, _, _ = normalize_on_win((U_oo0_jus_raw[jb] - k_oo0_py[jb] * ys_oo0 * bmix_oo0_c[jb]) / w, None, w)
            q_j_oop, _, _ = normalize_on_win((U_oop_jus_raw[jb] - k_oop_py[jb] * ys_oop * bmix_oop_c[jb]) / w, None, w)
            q_j_pp, _, _ = normalize_on_win((U_pp_jus_raw[jb] - 1.0 * ys_pp * bmix_pp_c[jb]) / w, None, w)

            ys_oo0_d = float(np.sum(U_oo0_jdm_raw[jb]) / max(np.sum(Raw_oo0[jb]), 1e-30))
            ys_oop_d = float(np.sum(U_oop_jdm_raw[jb]) / max(np.sum(Raw_oop[jb]), 1e-30))
            ys_pp_d = float(np.sum(U_pp_jdm_raw[jb]) / max(np.sum(Raw_pp[jb]), 1e-30))
            q_jd_oo0, _, _ = normalize_on_win((U_oo0_jdm_raw[jb] - k_oo0_dm[jb] * ys_oo0_d * bmix_oo0_c[jb]) / w, None, w)
            q_jd_oop, _, _ = normalize_on_win((U_oop_jdm_raw[jb] - k_oop_dm[jb] * ys_oop_d * bmix_oop_c[jb]) / w, None, w)
            q_jd_pp, _, _ = normalize_on_win((U_pp_jdm_raw[jb] - 1.0 * ys_pp_d * bmix_pp_c[jb]) / w, None, w)

            r_true_pp, r_fix_pp, r_jus_pp, r_jdm_pp = q_t_oo0 / q_t_pp, q_f_oo0 / q_f_pp, q_j_oo0 / q_j_pp, q_jd_oo0 / q_jd_pp
            r_true_cp, r_fix_cp, r_jus_cp, r_jdm_cp = q_t_oo0 / q_t_oop, q_f_oo0 / q_f_oop, q_j_oo0 / q_j_oop, q_jd_oo0 / q_jd_oop

            closure_curves[mode][jb] = {
                "true_pp": r_true_pp, "fix_pp": r_fix_pp, "jus_pp": r_jus_pp, "jdm_pp": r_jdm_pp,
                "true_cp": r_true_cp, "fix_cp": r_fix_cp, "jus_cp": r_jus_cp, "jdm_cp": r_jdm_cp,
            }

            m_t_pp, m_f_pp, m_j_pp, m_d_pp = reg_means(r_true_pp, w), reg_means(r_fix_pp, w), reg_means(r_jus_pp, w), reg_means(r_jdm_pp, w)
            m_t_cp, m_f_cp, m_j_cp, m_d_cp = reg_means(r_true_cp, w), reg_means(r_fix_cp, w), reg_means(r_jus_cp, w), reg_means(r_jdm_cp, w)

            report["test2_injection_closure_T1p0_HalfA_to_HalfB"][mode]["OO_over_pp"][jlbl] = {
                "truth": m_t_pp, "fixed": m_f_pp, "jussi_exact": m_j_pp, "jussi_dm1": m_d_pp,
                "wide_bias_fixed_pct": round(100.0 * (m_f_pp[2] - m_t_pp[2]), 2),
                "wide_bias_jussi_pct": round(100.0 * (m_j_pp[2] - m_t_pp[2]), 2),
                "wide_bias_jdm1_pct": round(100.0 * (m_d_pp[2] - m_t_pp[2]), 2),
            }
            report["test2_injection_closure_T1p0_HalfA_to_HalfB"][mode]["R_CP"][jlbl] = {
                "truth": m_t_cp, "fixed": m_f_cp, "jussi_exact": m_j_cp, "jussi_dm1": m_d_cp,
                "wide_bias_fixed_pct": round(100.0 * (m_f_cp[2] - m_t_cp[2]), 2),
                "wide_bias_jussi_pct": round(100.0 * (m_j_cp[2] - m_t_cp[2]), 2),
                "wide_bias_jdm1_pct": round(100.0 * (m_d_cp[2] - m_t_cp[2]), 2),
            }

    Ad_oo0_py_p, _, T2_oo0_py_p, _ = construct_pure_signal_response(
        True, rmode_oo, Ad_oo0_py_raw, Adv_oo0_hb_raw, T2_oo0_py_raw, T2v_oo0_hb_raw,
        Ad_pp_py_raw, Adv_pp_hb_raw, np.maximum(T2_pp_py_raw, Ad_pp_py_raw.sum(axis=0)), T2v_pp_hb_raw
    )
    Ad_oop_py_p, _, T2_oop_py_p, _ = construct_pure_signal_response(
        True, rmode_oo, Ad_oop_py_raw, Adv_oop_hb_raw, T2_oop_py_raw, T2v_oop_hb_raw,
        Ad_pp_py_raw, Adv_pp_hb_raw, np.maximum(T2_pp_py_raw, Ad_pp_py_raw.sum(axis=0)), T2v_pp_hb_raw
    )
    Ad_pp_py_p = Ad_pp_py_raw.copy()
    T2_pp_py_p = np.maximum(T2_pp_py_raw.copy(), Ad_pp_py_p.sum(axis=0))

    U_real_oo0_fix_py = bayes_unfold_diag(Ad_oo0_py_p, T2_oo0_py_p, s_data_oo0_c, n_iter=5)
    U_real_oop_fix_py = bayes_unfold_diag(Ad_oop_py_p, T2_oop_py_p, s_data_oop_c, n_iter=5)
    U_real_pp_fix_py = bayes_unfold_diag(Ad_pp_py_p, T2_pp_py_p, s_data_pp_c, n_iter=5)

    for jb, jlbl in REPORTED_JBINS:
        q_o_fpy, _, _ = normalize_on_win(U_real_oo0_fix_py[jb] / w, None, w)
        q_c_fpy, _, _ = normalize_on_win(U_real_oop_fix_py[jb] / w, None, w)
        q_p_fpy, _, _ = normalize_on_win(U_real_pp_fix_py[jb] / w, None, w)

        fix_py_pp = reg_means(q_o_fpy / q_p_fpy, w)[2]
        fix_dm_pp = jussi_json["OO_over_pp"]["n1_T1p0"][jlbl]["fixed_method"][2]
        jus_py_pp = jussi_json["OO_over_pp"]["n1_T1p0"][jlbl]["jussi_exact_pythiaPrior"][2]
        jus_dm_pp = jussi_json["OO_over_pp"]["n1_T1p0"][jlbl]["jussi_dataMatched"][2]

        fix_py_cp = reg_means(q_o_fpy / q_c_fpy, w)[2]
        fix_dm_cp = jussi_json["R_CP_0_30_over_50_90"]["n1_T1p0"][jlbl]["fixed_method"][2]
        jus_py_cp = jussi_json["R_CP_0_30_over_50_90"]["n1_T1p0"][jlbl]["jussi_exact_pythiaPrior"][2]
        jus_dm_cp = jussi_json["R_CP_0_30_over_50_90"]["n1_T1p0"][jlbl]["jussi_dataMatched"][2]

        report["test3_real_data_prior_spread_T1p0"][jlbl] = {
            "OO_pp_prior_shift_jussi_pct": round(100.0 * abs(jus_py_pp - jus_dm_pp), 2),
            "OO_pp_prior_shift_fixed_pct": round(100.0 * abs(fix_py_pp - fix_dm_pp), 2),
            "R_CP_prior_shift_jussi_pct": round(100.0 * abs(jus_py_cp - jus_dm_cp), 2),
            "R_CP_prior_shift_fixed_pct": round(100.0 * abs(fix_py_cp - fix_dm_cp), 2),
        }

    fig_dir.mkdir(parents=True, exist_ok=True)
    out_json = fig_dir / "method_superiority_proof_summary.json"
    out_json.write_text(json.dumps(report, indent=2) + "\n")

    fig, axes = plt.subplots(3, 5, figsize=(19.0, 10.8), sharex=True)
    fig.subplots_adjust(wspace=0.14, hspace=0.19, top=0.88, bottom=0.075, left=0.058, right=0.99)

    for col_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
        ax0 = axes[0, col_i]
        c0 = closure_curves["H0_null"][jb]
        ax0.plot(centers_w, c0["true_pp"][WIN], color="#111111", lw=1.8, ls="-",
                 label="Exact Injected Ground Truth" if col_i == 0 else None, zorder=2)
        ax0.plot(centers_w, c0["jdm_pp"][WIN], color="#9467bd", lw=1.35, ls="-.",
                 label="Jussi + JetPtWeight=1 (Subevent=2, Post-Sub K)" if col_i == 0 else None, zorder=3)
        ax0.plot(centers_w, c0["jus_pp"][WIN], color="#ff7f0e", marker="s", ms=3.8, lw=1.15,
                 label="Jussi Exact Repo (JetPtWeight=0, Subevent=2, Post-Sub K)" if col_i == 0 else None, zorder=4)
        ax0.plot(centers_w, c0["fix_pp"][WIN], color="#0b4f8a", marker="o", ms=4.0, lw=1.25,
                 label="Pre-Sub + Signal Response (Half-A→B)" if col_i == 0 else None, zorder=5)

        if jb == 4:
            ax0.axvspan(0.169, 0.43, color="#ff7f0e", alpha=0.08, zorder=0)
        ax0.set_xscale("log")
        ax0.set_xlim(0.0068, 0.43)
        ax0.set_ylim(0.91, 1.09)
        ax0.axhline(1.0, color="#444444", lw=0.9, ls=":")
        ax0.grid(True, which="major", alpha=0.18, lw=0.6)
        ax0.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
        if col_i == 0:
            ax0.set_ylabel("Null Closure\n(True OO / pp = 1.00)")
        b_fix = report["test2_injection_closure_T1p0_HalfA_to_HalfB"]["H0_null"]["OO_over_pp"][jlbl]["wide_bias_fixed_pct"]
        b_jus = report["test2_injection_closure_T1p0_HalfA_to_HalfB"]["H0_null"]["OO_over_pp"][jlbl]["wide_bias_jussi_pct"]
        ax0.text(
            0.04, 0.06,
            f"Wide bias:\nPre-Sub: {b_fix:+.2f}%\nJussi: {b_jus:+.2f}%",
            transform=ax0.transAxes, fontsize=8.2, color="#222222",
            bbox=dict(facecolor="white", alpha=0.85, edgecolor="none", pad=1.4), zorder=8
        )

        ax1 = axes[1, col_i]
        cp_p = closure_curves["H_plus_wake"][jb]
        cp_m = closure_curves["H_minus_supp"][jb]

        ax1.plot(centers_w, cp_p["true_cp"][WIN], color="#111111", lw=1.7, ls="-", zorder=2)
        ax1.plot(centers_w, cp_p["jus_cp"][WIN], color="#ff7f0e", marker="s", ms=3.5, lw=1.05, zorder=4)
        ax1.plot(centers_w, cp_p["fix_cp"][WIN], color="#0b4f8a", marker="o", ms=3.7, lw=1.2, zorder=5)

        ax1.plot(centers_w, cp_m["true_cp"][WIN], color="#111111", lw=1.5, ls="--",
                 label="Exact Opposite Truth (H−: Wide < 1)" if col_i == 0 else None, zorder=2)
        ax1.plot(centers_w, cp_m["jus_cp"][WIN], color="#ff7f0e", marker="s", mfc="white", ms=3.5, lw=1.0, ls="--", zorder=4)
        ax1.plot(centers_w, cp_m["fix_cp"][WIN], color="#0b4f8a", marker="o", mfc="white", ms=3.7, lw=1.1, ls="--", zorder=5)

        if jb == 4:
            ax1.axvspan(0.169, 0.43, color="#ff7f0e", alpha=0.08, zorder=0)
        ax1.set_xscale("log")
        ax1.set_xlim(0.0068, 0.43)
        ax1.set_ylim(0.88, 1.11)
        ax1.axhline(1.0, color="#444444", lw=0.9, ls=":")
        ax1.grid(True, which="major", alpha=0.18, lw=0.6)
        if col_i == 0:
            ax1.set_ylabel("Bidirectional Closure\n(H+ > 1 solid, H− < 1 open)")
        ax1.text(
            0.04, 0.84,
            r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ ($>1\;\mathrm{GeV}$): H+ & H−",
            transform=ax1.transAxes, fontsize=8.2, color="#222222",
            bbox=dict(facecolor="white", alpha=0.85, edgecolor="none", pad=1.4), zorder=8
        )

        ax2 = axes[2, col_i]
        r_t_py = truth_contam_curves_py[jb][WIN]
        r_t_dm = truth_contam_curves_dm[jb][WIN]
        ax2.axhline(1.0, color="#0b4f8a", lw=1.8, ls="-",
                    label="Pure Subevent=0 Truth Target (= 1.000)" if col_i == 0 else None, zorder=3)
        ax2.plot(centers_w, r_t_dm, color="#9467bd", lw=1.45, ls="-.",
                 label="Jussi Truth Target (Subevent=2, dataMatched)" if col_i == 0 else None, zorder=4)
        ax2.plot(centers_w, r_t_py, color="#d62728", marker="^", ms=3.9, lw=1.25,
                 label="Jussi Truth Target (Subevent=2, pythiaPrior)" if col_i == 0 else None, zorder=5)

        ax2.set_xscale("log")
        ax2.set_xlim(0.0068, 0.43)
        ax2.xaxis.set_major_locator(mticker.FixedLocator([0.01, 0.1]))
        ax2.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax2.set_xlabel(r"$\Delta r$")
        ax2.set_ylim(0.84, 1.38)
        ax2.grid(True, which="major", alpha=0.18, lw=0.6)
        if col_i == 0:
            ax2.set_ylabel("MC Truth Target\n" + r"$T_{\mathrm{OO}}^{\mathrm{Sub=2}} / T_{\mathrm{pp}}^{\mathrm{pure}}$")
        w_ex = 100.0 * (report["test1_mc_truth_contamination_Subevent2"][jlbl]["pythiaPrior_col_mid_wide"][2] - 1.0)
        ax2.text(
            0.04, 0.78,
            f"Embedded HIJING UE\nin Subevent=2 Truth:\nwide = {w_ex:+.1f}%",
            transform=ax2.transAxes, fontsize=8.2, color="#8b0000" if w_ex > 5.0 else "#222222",
            bbox=dict(facecolor="white", alpha=0.85, edgecolor="none", pad=1.4), zorder=8
        )

    h0, l0 = axes[0, 0].get_legend_handles_labels()
    h1, l1 = axes[1, 0].get_legend_handles_labels()
    h2, l2 = axes[2, 0].get_legend_handles_labels()
    all_h = h0 + h1 + [h2[2]]
    all_l = l0 + l1 + ["Row 3: Unquenched MC HIJING Contamination in Inclusive Subevent=2 Truth"]

    fig.suptitle(
        "Complete-Chain Signal+Background Ground-Truth Closure (H0, H+, H−) & Subevent=2 Truth Contamination",
        fontsize=12.6, fontweight="bold", y=0.982
    )
    fig.legend(all_h, all_l, loc="upper center", ncol=3, bbox_to_anchor=(0.52, 0.952), fontsize=8.9)

    out_png = fig_dir / "Fig6_Objective_Method_Validation_Closure_and_Bias.png"
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)
    if args.stage_dir is not None and args.stage_dir.exists():
        shutil.copy2(out_png, args.stage_dir / out_png.name)
    print(f"[proof] Saved {out_png} and {out_json}", flush=True)


if __name__ == "__main__":
    main()
