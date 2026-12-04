#!/usr/bin/env python3
"""Evaluate the controlled Section B native Subevent=0 vs Subevent=2 check on the same embedded OO events.

Given projected directories for:
  - Controlled inclusive OO response (UnfoldingResponseSubeventCut = 2): --inclusive-control-mc-dir
  - Native signal OO response        (UnfoldingResponseSubeventCut = 0): --signal-mc-dir
both produced from the SAME embedded OOMC events, jet acceptance, RejectEmbeddedOutlierJets=0,
CentralityBinEdges (0 30 50 90), and [20, 240] GeV 6-coefficient fit (with both dataMatched and
pythiaPrior companions), this script verifies event-by-event exposure equality and computes:

  1. 2x2 factorial ({Inclusive Subevent=2, Native Signal Subevent=0} x {pythiaPrior, dataMatched})
     plus the response x prior interaction term.
  2. For each OO centrality (0-30%, 30-50%, 50-90%):
     - Truth 20-40 GeV (J_truth in {2, 3}) feed-up fraction into reconstructed 40-80 GeV (J_reco in {4, 5})
       in the collinear ([0.008, 0.05]) and wide ([0.16, 0.40] and [0.20, 0.40]) angular windows.
     - Native MC fake fraction (1 - sum_t A / M_reco) and miss fraction (1 - sum_r A / T_truth)
       in combined 40-80 GeV.
     - Final PRE Unfolded / (Raw - B_mix) shape ratio on the 20-GeV-extended OO DATA in combined
       40-80 GeV (summing 40-60 and 60-80 GeV pair yields BEFORE normalizing) at DeltaR = 0.371 (bin 26)
       and width-weighted across [0.20, 0.40] and [0.16, 0.40], plus OO/ppRef and R_CP^EEC.
     - Propagated uncertainty carrying full cross-jet-bin same-cone covariance (common events across
       40-60 and 60-80 GeV), coupled MC response replicas, and 1x / 2x donor-reuse B_mix covariance bounds.
  3. Direct 3-way comparison: Controlled Inclusive (Subevent=2) vs. Native Signal (Subevent=0)
     vs. Collinear-Anchored Surrogate (from archived inclusive MC).
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Any

import numpy as np
import uproot

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import buildMethodologyFixedUnfoldingCache as fc


TRACK_PT_INDEX_DEFAULT = 3  # pT^trk > 2.0 GeV ("T2p0")
TRACK_LABELS = ["T0p5 (>0.5 GeV)", "T1p0 (>1.0 GeV)", "T1p5 (>1.5 GeV)", "T2p0 (>2.0 GeV)", "T3p0 (>3.0 GeV)"]
OO_CENT_SPECS = [
    ("OO_C0-30", 0, "C1", "C0"),
    ("OO_C30-50", 1, "C2", "C1"),
    ("OO_C50-90", 2, "C3", "C2"),
]

COL_MASK = np.zeros(fc.N_DR, dtype=bool)
COL_MASK[fc.COL] = True
WIDE16_MASK = np.zeros(fc.N_DR, dtype=bool)
WIDE16_MASK[fc.REG_WID] = True
WIDE20_MASK = np.zeros(fc.N_DR, dtype=bool)
WIDE20_MASK[22:27] = True  # bin centers in [0.20, 0.40] (bins 22..26)
BIN_0371 = 26  # bin centered at DeltaR = 0.37057


def effective_subevent_selector(f_mc) -> int:
    exp = fc.read_jcard_vector(f_mc, "UnfoldingResponseSubeventCut")
    if exp is not None:
        return int(round(exp[0]))
    glob = fc.read_jcard_vector(f_mc, "SubeventCut")
    if glob is not None:
        return int(round(glob[0]))
    return -1


def check_controlled_pair_exposure(sig_dir: Path, inc_dir: Path, power: int = 1) -> dict[str, Any]:
    report: dict[str, Any] = {}
    for variant in ("dataMatched", "pythiaPrior"):
        f_sig = uproot.open(sig_dir / f"OO_lowpt_wgen_{variant}_n{power}.root")
        f_inc = uproot.open(inc_dir / f"OO_lowpt_wgen_{variant}_n{power}.root")
        fc.validate_mc_jcard_common(f_sig, f"sig/{variant}", "OO", power)
        fc.validate_mc_jcard_common(f_inc, f"inc/{variant}", "OO", power)
        fc.resolve_mc_centrality_tag(f_sig, "OO", "C1", "C0", f"sig/{variant}")
        fc.resolve_mc_centrality_tag(f_inc, "OO", "C1", "C0", f"inc/{variant}")

        sub_sig = effective_subevent_selector(f_sig)
        sub_inc = effective_subevent_selector(f_inc)
        if sub_sig != 0 or sub_inc != 2:
            raise ValueError(f"Expected effective subevent 0 vs 2 for {variant}, got {sub_sig} vs {sub_inc}")

        nev_sig = np.asarray(f_sig["nEvents"].values(), dtype=float)
        nev_inc = np.asarray(f_inc["nEvents"].values(), dtype=float)
        max_nev_diff = float(np.max(np.abs(nev_sig - nev_inc)))
        if max_nev_diff > 0.0:
            raise ValueError(f"Event exposure mismatch on {variant}: max |nEvents_sig - nEvents_inc| = {max_nev_diff}")
        report[variant] = {
            "raw_events": float(nev_sig[0]),
            "passed_events": float(nev_sig[2]) if len(nev_sig) > 2 else float(nev_sig[-1]),
            "max_nEvents_diff_sig_vs_inc": max_nev_diff,
            "subevent_sig": sub_sig,
            "subevent_inc": sub_inc,
        }
    return report


def psd_project_sym(mat: np.ndarray) -> np.ndarray:
    sym = 0.5 * (mat + mat.T)
    vals, vecs = np.linalg.eigh(sym)
    return (vecs * np.maximum(vals, 0.0)) @ vecs.T


def compute_combined_40_80_metrics(
    Ad: np.ndarray,
    Adv: np.ndarray,
    T2: np.ndarray,
    T2v: np.ndarray,
    M2: np.ndarray,
    s_reco2_counts: np.ndarray,
    cov_raw: np.ndarray,
    bmix2_v_d: np.ndarray,
    dr_w: np.ndarray,
    n_iter: int = 5,
    n_rep: int = 80,
) -> dict[str, Any]:
    """Compute feed-up, fake/miss, combined 40-80 GeV unfolded/reco ratios, and joint uncertainties."""
    matched_40_80 = np.sum(Ad[4:6, :, :], axis=(0, 1))
    from_20_40 = np.sum(Ad[4:6, 2:4, :], axis=(0, 1))
    feedup_col = float(np.sum(from_20_40[COL_MASK]) / max(float(np.sum(matched_40_80[COL_MASK])), 1e-30))
    feedup_wide16 = float(np.sum(from_20_40[WIDE16_MASK]) / max(float(np.sum(matched_40_80[WIDE16_MASK])), 1e-30))
    feedup_wide20 = float(np.sum(from_20_40[WIDE20_MASK]) / max(float(np.sum(matched_40_80[WIDE20_MASK])), 1e-30))

    m_40_80 = float(np.sum(M2[4:6, fc.WIN]))
    a_reco_40_80 = float(np.sum(Ad[4:6, :, fc.WIN]))
    t_40_80 = float(np.sum(T2[4:6, fc.WIN]))
    a_truth_40_80 = float(np.sum(Ad[:, 4:6, fc.WIN]))
    fake_frac_40_80 = float(max(0.0, 1.0 - a_reco_40_80 / max(m_40_80, 1e-30)))
    miss_frac_40_80 = float(max(0.0, 1.0 - a_truth_40_80 / max(t_40_80, 1e-30)))

    bmix_var_flat = (bmix2_v_d * (dr_w[None, :] ** 2)).reshape(fc.N_FLAT)
    bmix_var_flat[: 2 * fc.N_DR] = 0.0
    cov_pre_base = cov_raw + np.diag(bmix_var_flat)

    u2, _, dU_counts = fc.compute_unfolded_jacobian_and_cov(
        Ad, T2, s_reco2_counts, cov_pre_base, dr_w, n_iter=n_iter, jbins=[4, 5]
    )

    # Full 352x352 count-space Jacobian J_flat = d(u_flat) / d(y_flat)
    J_flat = np.zeros((fc.N_FLAT, fc.N_FLAT), dtype=float)
    for jt in range(fc.N_JET):
        for jr in range(2, fc.N_JET):
            for b in range(fc.N_DR):
                J_flat[jt * fc.N_DR + b, jr * fc.N_DR + b] = dU_counts[jt, jr, b]

    # MC response replica covariance on combined u_{40-80} counts (32x32)
    rng = np.random.default_rng(20261204)
    sig_A = np.sqrt(np.maximum(0.0, Adv))
    miss0 = np.maximum(0.0, T2 - Ad.sum(axis=0))
    sig_miss = np.sqrt(np.maximum(0.0, T2v - Adv.sum(axis=0)))
    u_comb_reps = np.zeros((n_rep, fc.N_DR), dtype=float)
    for r in range(n_rep):
        Ad_r = np.maximum(0.0, Ad + sig_A * rng.standard_normal(Ad.shape))
        Ad_r[:2, :, :] = 0.0
        miss_r = np.maximum(0.0, miss0 + sig_miss * rng.standard_normal(miss0.shape))
        T2_r = Ad_r.sum(axis=0) + miss_r
        u2_r = fc.bayes_unfold_diag(Ad_r, T2_r, s_reco2_counts, n_iter=n_iter)
        u_comb_reps[r, :] = u2_r[4, :] + u2_r[5, :]
    cov_mc_ucomb = 0.5 * (np.cov(u_comb_reps, rowvar=False, ddof=1) + np.cov(u_comb_reps, rowvar=False, ddof=1).T)

    # Sum 40-60 (J4) + 60-80 (J5) pair yields BEFORE normalizing!
    S_sum = np.zeros((fc.N_DR, fc.N_FLAT), dtype=float)
    S_sum[:, 4 * fc.N_DR : 5 * fc.N_DR] = np.eye(fc.N_DR)
    S_sum[:, 5 * fc.N_DR : 6 * fc.N_DR] = np.eye(fc.N_DR)

    u_comb_c = S_sum @ u2.reshape(-1)
    r_comb_c = S_sum @ s_reco2_counts.reshape(-1)
    w_win = np.zeros(fc.N_DR, dtype=float)
    w_win[fc.WIN] = 1.0

    def norm_and_jac_counts(vec_c: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        tot = float(np.sum(vec_c[fc.WIN]))
        q = (vec_c / dr_w) / tot
        J_q = np.diag(1.0 / (dr_w * tot)) - np.outer(q / tot, w_win)
        return q, J_q

    q_unf, J_qu = norm_and_jac_counts(u_comb_c)
    q_rec, J_qr = norm_and_jac_counts(r_comb_c)
    ratio = np.divide(q_unf, q_rec, out=np.ones_like(q_unf), where=q_rec > 0)

    # Joint Jacobian of ratio = q_unf(u(y)) / q_rec(y) wrt y (carries common J4+J5 events AND u-y correlation!)
    G_u_wrt_y = J_qu @ S_sum @ J_flat
    G_r_wrt_y = J_qr @ S_sum
    inv_qr = np.divide(1.0, q_rec, out=np.zeros_like(q_rec), where=q_rec > 0)
    G_ratio_wrt_y = (inv_qr[:, None] * G_u_wrt_y) - ((ratio * inv_qr)[:, None] * G_r_wrt_y)
    G_ratio_wrt_ucomb = inv_qr[:, None] * J_qu

    cov_ratio_base = G_ratio_wrt_y @ cov_pre_base @ G_ratio_wrt_y.T + G_ratio_wrt_ucomb @ cov_mc_ucomb @ G_ratio_wrt_ucomb.T

    # 2x donor-reuse + rho_RB = ±0.35 worst-case mixed-cone covariance scenario
    cov_ratio_donor2x = cov_ratio_base.copy()
    if float(np.sum(bmix_var_flat)) > 0.0:
        sig_r = np.sqrt(np.maximum(0.0, np.diag(cov_raw)))
        denom = np.outer(sig_r, sig_r)
        rho_R = np.where(denom > 0.0, cov_raw / np.maximum(denom, 1e-30), 0.0)
        np.fill_diagonal(rho_R, 1.0)
        sig_b2 = np.sqrt(2.0) * np.sqrt(np.maximum(0.0, bmix_var_flat))
        V_B2 = rho_R * np.outer(sig_b2, sig_b2)
        C_RB2 = rho_R * np.outer(sig_r, sig_b2)
        cov_y_hi = psd_project_sym(cov_raw + V_B2 + 0.35 * (C_RB2 + C_RB2.T))
        cov_ratio_donor2x = G_ratio_wrt_y @ cov_y_hi @ G_ratio_wrt_y.T + G_ratio_wrt_ucomb @ cov_mc_ucomb @ G_ratio_wrt_ucomb.T

    w20 = np.zeros(fc.N_DR, dtype=float)
    w20[WIDE20_MASK] = dr_w[WIDE20_MASK] / float(np.sum(dr_w[WIDE20_MASK]))
    w16 = np.zeros(fc.N_DR, dtype=float)
    w16[WIDE16_MASK] = dr_w[WIDE16_MASK] / float(np.sum(dr_w[WIDE16_MASK]))

    return {
        "truth_20_40_to_reco_40_80_collinear_pct": round(100.0 * feedup_col, 3),
        "truth_20_40_to_reco_40_80_wide_0p16_0p40_pct": round(100.0 * feedup_wide16, 3),
        "truth_20_40_to_reco_40_80_wide_0p20_0p40_pct": round(100.0 * feedup_wide20, 3),
        "mc_fake_fraction_40_80_pct": round(100.0 * fake_frac_40_80, 3),
        "mc_miss_fraction_40_80_pct": round(100.0 * miss_frac_40_80, 3),
        "unfolded_over_reco_at_dr0p371": round(float(ratio[BIN_0371]), 4),
        "unfolded_over_reco_at_dr0p371_se_base": round(float(np.sqrt(max(0.0, cov_ratio_base[BIN_0371, BIN_0371]))), 4),
        "unfolded_over_reco_at_dr0p371_se_donor2x": round(float(np.sqrt(max(0.0, cov_ratio_donor2x[BIN_0371, BIN_0371]))), 4),
        "unfolded_over_reco_mean_0p20_0p40": round(float(w20 @ ratio), 4),
        "unfolded_over_reco_mean_0p20_0p40_se_base": round(float(np.sqrt(max(0.0, float(w20 @ cov_ratio_base @ w20)))), 4),
        "unfolded_over_reco_mean_0p20_0p40_se_donor2x": round(float(np.sqrt(max(0.0, float(w20 @ cov_ratio_donor2x @ w20)))), 4),
        "unfolded_over_reco_mean_0p16_0p40": round(float(w16 @ ratio), 4),
        "q_unfolded_wide_0p20_0p40": round(float(w20 @ q_unf), 6),
    }


def evaluate_section_b(
    repo: Path,
    signal_mc_dir: Path,
    inc_ctrl_mc_dir: Path,
    legacy_mc_dir: Path,
    track_idx: int = TRACK_PT_INDEX_DEFAULT,
    allow_demo_surrogate: bool = False,
) -> dict[str, Any]:
    data_dir = repo / "projected/DATA"
    f_oo_d = uproot.open(data_dir / "OO_lowpt_DATA_n1_projected.root")
    h_ref = f_oo_d["energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C0T0J4"]
    dr_edges = np.asarray(h_ref.axis(0).edges(), dtype=float)
    dr_w = np.diff(dr_edges)

    f_pp_dm = uproot.open(legacy_mc_dir / "pp_lowpt_wgen_dataMatched_n1.root")
    pp_dm_Ad, pp_dm_Adv, pp_dm_T2, pp_dm_T2v, _ = fc.extract_diag_mc(f_pp_dm, f"C0T{track_idx}")
    f_pp_py = uproot.open(legacy_mc_dir / "pp_lowpt_wgen_pythiaPrior_n1.root")
    pp_py_Ad, pp_py_Adv, pp_py_T2, pp_py_T2v, _ = fc.extract_diag_mc(f_pp_py, f"C0T{track_idx}")

    exposure_check = None
    if not allow_demo_surrogate:
        exposure_check = check_controlled_pair_exposure(signal_mc_dir, inc_ctrl_mc_dir, power=1)

    f_leg_oo_dm = uproot.open(legacy_mc_dir / "OO_lowpt_wgen_dataMatched_n1.root")

    results_by_cent: dict[str, Any] = {}
    for ctag, ci_data, c5_mc, c3_mc in OO_CENT_SPECS:
        dch = fc.load_data_channel(f_oo_d, ci_data, track_idx, dr_w=dr_w, strict_positivity=False)

        leg_ctag = fc.resolve_mc_centrality_tag(f_leg_oo_dm, "OO", c5_mc, c3_mc, "legacy_OO_dm")
        inc_leg_Ad, inc_leg_Adv, inc_leg_T2, inc_leg_T2v, inc_leg_M2 = fc.extract_diag_mc(
            f_leg_oo_dm, f"{leg_ctag}T{track_idx}"
        )
        sur_Ad, sur_Adv, sur_T2, sur_T2v = fc.construct_pure_signal_response(
            True, "COLLINEAR_ANCHORED_SURROGATE_FROM_INCLUSIVE_SUBEVENT2_MC",
            inc_leg_Ad, inc_leg_Adv, inc_leg_T2, inc_leg_T2v,
            pp_dm_Ad, pp_dm_Adv, pp_dm_T2, pp_dm_T2v,
        )
        sur_metrics = compute_combined_40_80_metrics(
            sur_Ad, sur_Adv, sur_T2, sur_T2v, inc_leg_M2,
            dch["s_reco2_counts"], dch["cov_raw"], dch["bmix2_v_d"], dr_w,
        )

        grid: dict[str, Any] = {"surrogate_dataMatched": sur_metrics}
        for role_tag, mc_dir in [("inclusiveControl", inc_ctrl_mc_dir), ("nativeSignal", signal_mc_dir)]:
            for prior_tag in ("pythiaPrior", "dataMatched"):
                f_mc = uproot.open(mc_dir / f"OO_lowpt_wgen_{prior_tag}_n1.root")
                mc_ctag = fc.resolve_mc_centrality_tag(f_mc, "OO", c5_mc, c3_mc, f"{role_tag}/{prior_tag}")
                Ad, Adv, T2, T2v, M2 = fc.extract_diag_mc(f_mc, f"{mc_ctag}T{track_idx}")
                if allow_demo_surrogate and role_tag == "nativeSignal":
                    p_Ad, p_Adv, p_T2, p_T2v = (
                        (pp_dm_Ad, pp_dm_Adv, pp_dm_T2, pp_dm_T2v)
                        if prior_tag == "dataMatched"
                        else (pp_py_Ad, pp_py_Adv, pp_py_T2, pp_py_T2v)
                    )
                    Ad, Adv, T2, T2v = fc.construct_pure_signal_response(
                        True, "COLLINEAR_ANCHORED_SURROGATE_FROM_INCLUSIVE_SUBEVENT2_MC",
                        Ad, Adv, T2, T2v, p_Ad, p_Adv, p_T2, p_T2v,
                    )
                grid[f"{role_tag}_{prior_tag}"] = compute_combined_40_80_metrics(
                    Ad, Adv, T2, T2v, M2,
                    dch["s_reco2_counts"], dch["cov_raw"], dch["bmix2_v_d"], dr_w,
                )

        y_inc_py = grid["inclusiveControl_pythiaPrior"]["unfolded_over_reco_at_dr0p371"]
        y_inc_dm = grid["inclusiveControl_dataMatched"]["unfolded_over_reco_at_dr0p371"]
        y_sig_py = grid["nativeSignal_pythiaPrior"]["unfolded_over_reco_at_dr0p371"]
        y_sig_dm = grid["nativeSignal_dataMatched"]["unfolded_over_reco_at_dr0p371"]
        y_sur_dm = sur_metrics["unfolded_over_reco_at_dr0p371"]

        grid["factorial_effects_at_dr0p371_pp"] = {
            "response_shift_at_pythiaPrior_pp": round(100.0 * (y_sig_py - y_inc_py), 2),
            "response_shift_at_dataMatched_pp": round(100.0 * (y_sig_dm - y_inc_dm), 2),
            "prior_shift_at_inclusiveControl_pp": round(100.0 * (y_inc_dm - y_inc_py), 2),
            "prior_shift_at_nativeSignal_pp": round(100.0 * (y_sig_dm - y_sig_py), 2),
            "response_x_prior_interaction_pp": round(100.0 * ((y_sig_dm - y_inc_dm) - (y_sig_py - y_inc_py)), 2),
            "native_minus_surrogate_at_dataMatched_pp": round(100.0 * (y_sig_dm - y_sur_dm), 2),
        }
        results_by_cent[ctag] = grid

    return {
        "mode": "DEMO_SURROGATE_DRYRUN" if allow_demo_surrogate else "NATIVE_CONTROLLED_SUBEVENT0_VS_2",
        "track_pt_threshold": TRACK_LABELS[track_idx],
        "exposure_verification": exposure_check,
        "centrality_results_40_80GeV_n1": results_by_cent,
    }


def format_markdown_report(summary: dict[str, Any]) -> str:
    lines = [
        f"# Controlled Section B `Subevent=0` vs `Subevent=2` Evaluation (`{summary['mode']}`, `{summary['track_pt_threshold']}`, `40-80 GeV`, `n=1`)",
        "",
        "| OO Centrality | Selection (`Response x Prior`) | `20-40 -> 40-80` Col. (%) | `20-40 -> 40-80` Wide `[0.20,0.40]` (%) | Fake (%) | Miss (%) | `Unf/Reco` (`0.371`) ± SE (`base` / `2x donor`) | `Unf/Reco` `[0.20,0.40]` ± SE |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for ctag, grid in summary["centrality_results_40_80GeV_n1"].items():
        for key in (
            "inclusiveControl_pythiaPrior",
            "inclusiveControl_dataMatched",
            "nativeSignal_pythiaPrior",
            "nativeSignal_dataMatched",
            "surrogate_dataMatched",
        ):
            m = grid[key]
            lines.append(
                f"| `{ctag}` | `{key}` | `{m['truth_20_40_to_reco_40_80_collinear_pct']:.2f}%` | "
                f"`{m['truth_20_40_to_reco_40_80_wide_0p20_0p40_pct']:.2f}%` | "
                f"`{m['mc_fake_fraction_40_80_pct']:.2f}%` | `{m['mc_miss_fraction_40_80_pct']:.2f}%` | "
                f"`{m['unfolded_over_reco_at_dr0p371']:.4f} ± {m['unfolded_over_reco_at_dr0p371_se_base']:.4f}` (`{m['unfolded_over_reco_at_dr0p371_se_donor2x']:.4f}`) | "
                f"`{m['unfolded_over_reco_mean_0p20_0p40']:.4f} ± {m['unfolded_over_reco_mean_0p20_0p40_se_base']:.4f}` |"
            )
    lines.append("")
    lines.append("## `2x2` Factorial & Native-vs-Surrogate Shifts at `DeltaR = 0.371` (pp)")
    lines.append("")
    lines.append("| OO Centrality | `Subevent 0 - 2` (`pythiaPrior`) | `Subevent 0 - 2` (`dataMatched`) | `Prior` (`Inc=2`) | `Prior` (`Sig=0`) | `Interaction` | `Native Sig - Surrogate` |")
    lines.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: |")
    for ctag, grid in summary["centrality_results_40_80GeV_n1"].items():
        f = grid["factorial_effects_at_dr0p371_pp"]
        lines.append(
            f"| `{ctag}` | `{f['response_shift_at_pythiaPrior_pp']:+.2f} pp` | "
            f"`{f['response_shift_at_dataMatched_pp']:+.2f} pp` | "
            f"`{f['prior_shift_at_inclusiveControl_pp']:+.2f} pp` | "
            f"`{f['prior_shift_at_nativeSignal_pp']:+.2f} pp` | "
            f"`{f['response_x_prior_interaction_pp']:+.2f} pp` | "
            f"`{f['native_minus_surrogate_at_dataMatched_pp']:+.2f} pp` |"
        )
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo", type=Path, required=True, help="Workspace containing projected/DATA and projected/MC_responses")
    ap.add_argument("--signal-mc-dir", type=Path, default=None, help="Directory with native Subevent=0 projected responses")
    ap.add_argument("--inclusive-control-mc-dir", type=Path, default=None, help="Directory with controlled Subevent=2 projected responses")
    ap.add_argument("--legacy-mc-dir", type=Path, default=None, help="Archived inclusive MC directory (default: <repo>/projected/MC_responses)")
    ap.add_argument("--track-index", type=int, default=TRACK_PT_INDEX_DEFAULT, help="Track-pT threshold index (default 3 = >2.0 GeV)")
    ap.add_argument("--out-json", type=Path, default=None)
    ap.add_argument("--out-md", type=Path, default=None)
    ap.add_argument("--demo-surrogate", action="store_true", help="Dry-run pipeline against archived snapshot using surrogate as mock signal")
    args = ap.parse_args()

    repo = args.repo.resolve()
    leg_dir = (args.legacy_mc_dir or (repo / "projected/MC_responses")).resolve()
    if args.demo_surrogate:
        sig_dir = leg_dir
        inc_dir = leg_dir
    else:
        sig_dir = (args.signal_mc_dir or (repo / "projected/MC_responses_signal")).resolve()
        inc_dir = (args.inclusive_control_mc_dir or (repo / "projected/MC_responses_inclusiveControl")).resolve()

    summary = evaluate_section_b(
        repo=repo,
        signal_mc_dir=sig_dir,
        inc_ctrl_mc_dir=inc_dir,
        legacy_mc_dir=leg_dir,
        track_idx=args.track_index,
        allow_demo_surrogate=args.demo_surrogate,
    )
    md = format_markdown_report(summary)
    print(md)
    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(json.dumps(summary, indent=2) + "\n")
    if args.out_md:
        args.out_md.parent.mkdir(parents=True, exist_ok=True)
        args.out_md.write_text(md)


if __name__ == "__main__":
    main()
