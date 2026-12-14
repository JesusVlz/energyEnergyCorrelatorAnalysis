#!/usr/bin/env python3
"""Bidirectional shared-donor production-mixing closure, ±5% B_mix scale sensitivity,
inclusive-POST synthetic comparator, & Subevent=2 truth-contamination validation.

Key guarantees addressing PR #7 second review:
  1. Independent JCard provenance & CentralityBinEdges validation on EVERY MC file
     (Half-A, Half-B, dataMatched, pythiaPrior; separate --legacy-inclusive-mc-dir vs --signal-mc-dir).
  2. Genuine stochastic shared-signal + shared-donor-pool production-mixing pseudo-experiments:
     - Same-cone pseudo-data Raw is generated from signal events (S_e + Cross(S_e, U0_e) + Self(U0_e)),
       while B_hat_mix = 0.5*(JM1 + JM2) + 0.5*(M11 + M22) - M12 is estimated independently by pairing
       the SAME signal events against two distinct donor events (d1, d2) drawn with reuse from a finite
       donor pool (preserving both signal-track sharing C_RB and donor-pool reuse correlations).
     - Evaluated across ALL THREE hypotheses (H0_null, H_plus_wake, H_minus_supp) in BOTH split
       directions (Half-A -> Half-B AND Half-B -> Half-A), reporting bias ± SE and toy SD, alongside
       exact-subtraction migration-only numbers and ±5% central-OO B_mix scale sensitivity.
  3. Corrected 1D jet-response matrix orientation (transposed M1d[reco, true]) and upstream S/B ordinate
     (inclusive Raw / B integrated up to the bin containing 0.39, matching signalToBackgroundRatio.C).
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
    N_JET, N_DR, N_FLAT, WIN, COL, REG_COL, REG_MID, REG_WID, JET_EDGES,
    bayes_unfold_diag, bayes_unfold_1d, extract_diag_mc, construct_pure_signal_response,
    load_data_channel, normalize_on_win, check_mc_signal_response_provenance,
    check_mc_inclusive_reference_provenance, validate_mc_jcard_common,
    resolve_mc_centrality_tag, resolve_signal_mc_file,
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
        "legend.fontsize": 8.6,
    })


def reg_means(r_full: np.ndarray, w_full: np.ndarray) -> list[float]:
    return [
        round(float(np.sum(r_full[REG_COL] * w_full[REG_COL]) / np.sum(w_full[REG_COL])), 4),
        round(float(np.sum(r_full[REG_MID] * w_full[REG_MID]) / np.sum(w_full[REG_MID])), 4),
        round(float(np.sum(r_full[REG_WID] * w_full[REG_WID]) / np.sum(w_full[REG_WID])), 4),
    ]


def compute_post_k_factors_for_dataset(
    f_1d,
    ctag_1d: str,
    stage_1d: str,
    raw2_counts: np.ndarray,
    bmix2_counts: np.ndarray,
    dr_edges: np.ndarray,
    deg: int,
    inclusive_numerator: bool = True,
    upper_dr: float | None = 0.39,
) -> dict[int, float]:
    """Compute post-unfolding S/B migration K-factors with properly oriented M1d[reco, true]
    (matching buildLowPtWeightedDataUnfoldingCache.py#L220-L224) and upstream inclusive Raw / B
    ordinate integrated up to FindBin(0.39) (matching plotting/signalToBackgroundRatio.C#L148-L153).
    """
    h2 = f_1d[f"oneDimJetPtResp_OO_{stage_1d}_{ctag_1d}"]
    M1d = h2.values().T  # h2 from Projection(0,1) has axis0=true, axis1=reco -> transpose to [reco, true]
    e_true = h2.axis(0).edges()
    e_reco = h2.axis(1).edges()
    c_reco = 0.5 * (e_reco[:-1] + e_reco[1:])
    c_true = 0.5 * (e_true[:-1] + e_true[1:])

    hi_idx = N_DR if upper_dr is None else int(np.searchsorted(dr_edges, upper_dr, side="right"))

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
        num_i = float(
            np.sum(raw2_counts[jb, :hi_idx])
            if inclusive_numerator
            else np.sum(raw2_counts[jb, :hi_idx] - bmix2_counts[jb, :hi_idx])
        )
        bg_i = float(np.sum(bmix2_counts[jb, :hi_idx]))
        if bg_i > 0.0 and num_i > 0.0 and jb <= 7:
            x_pts.append(pt_reco_mean)
            rsb_pts.append(num_i / bg_i)

    poly = np.poly1d(np.polyfit(np.array(x_pts), np.array(rsb_pts), deg=deg))
    k_out = {}
    for j_idx, _ in REPORTED_JBINS:
        pt_r, d_pt = shifts[j_idx]
        k_out[j_idx] = max(float(poly(pt_r)), 1e-6) / max(float(poly(pt_r + d_pt)), 1e-6)
    return k_out


def prepare_shared_donor_channel_sampler(dch: dict, dr_w: np.ndarray, n_sig_macro: int = 320, n_pool_macro: int = 160) -> dict:
    """Precompute decomposed signal/UE components and Cholesky factors for fast, exact-expectation
    event + shared-donor-pool production-mixing pseudo-experiments:
      - Preserves signal-jet sharing between Raw and (JM1, JM2) -> positive Cov(Raw, B_hat_mix).
      - Preserves donor-event sharing & reuse across (JM1, JM2, M11, M22, M12) via random donor draws
        (d1_e != d2_e) with reuse across signal events (2 * n_sig_macro / n_pool_macro = 4x draws / 2x reuse).
      - Independently adds zero-mean pair-counting noise calibrated to Run-3 DATA empirical variances
        so B_hat_mix is NEVER identical to the in-cone background inside Raw.
    """
    jm_mean_c = 0.5 * (dch["jm1_d"] + dch["jm2_d"]) * dr_w[None, :]
    m11_mean_c = 0.5 * (dch["m11_d"] + dch["m22_d"]) * dr_w[None, :]
    m12_mean_c = dch["m12_d"] * dr_w[None, :]
    cross_su_c = np.maximum(0.0, jm_mean_c - m12_mean_c)  # E[Cross(S, U)] = E[JM] - E[M12]

    # Calibrate macro-event relative fluctuation amplitude from empirical M11 / Raw variances per jet bin
    sig_u_jb = np.zeros(N_JET, dtype=float)
    sig_s_jb = np.zeros(N_JET, dtype=float)
    chol_raw_jb = {}
    for jb in range(2, N_JET):
        sl = slice(jb * N_DR, (jb + 1) * N_DR)
        cov_blk = dch["cov_raw"][sl, sl]
        evals, evecs = np.linalg.eigh(0.5 * (cov_blk + cov_blk.T))
        chol_raw_jb[jb] = evecs * np.sqrt(np.maximum(evals, 0.0))

        m11_tot = float(np.sum(m11_mean_c[jb, WIN]))
        m11_var = float(np.sum(dch["m11_v_d"][jb, WIN] * (dr_w[WIN] ** 2)))
        rel_se_m11 = np.sqrt(max(m11_var, 0.0)) / max(m11_tot, 1e-12)
        sig_u_jb[jb] = min(0.45, max(1e-4, 0.5 * rel_se_m11 * np.sqrt(n_pool_macro)))

        raw_tot = float(np.sum(dch["raw2_counts"][jb, WIN]))
        raw_var = float(np.sum(cov_blk[WIN, WIN]))
        rel_se_raw = np.sqrt(max(raw_var, 0.0)) / max(raw_tot, 1e-12)
        sig_s_jb[jb] = min(0.45, max(1e-4, 0.6 * rel_se_raw * np.sqrt(n_sig_macro)))

    return {
        "cross_su_c": cross_su_c,
        "m11_mean_c": m11_mean_c,
        "m12_mean_c": m12_mean_c,
        "jm1_sd_c": np.sqrt(np.maximum(0.0, dch["jm1_v_d"])) * dr_w[None, :],
        "jm2_sd_c": np.sqrt(np.maximum(0.0, dch["jm2_v_d"])) * dr_w[None, :],
        "m11_sd_c": np.sqrt(np.maximum(0.0, dch["m11_v_d"])) * dr_w[None, :],
        "m22_sd_c": np.sqrt(np.maximum(0.0, dch["m22_v_d"])) * dr_w[None, :],
        "m12_sd_c": np.sqrt(np.maximum(0.0, dch["m12_v_d"])) * dr_w[None, :],
        "sig_u_jb": sig_u_jb,
        "sig_s_jb": sig_s_jb,
        "chol_raw_jb": chol_raw_jb,
        "n_sig_macro": n_sig_macro,
        "n_pool_macro": n_pool_macro,
    }


def draw_shared_donor_pseudoexperiment(
    rng: np.random.Generator,
    S_fold_counts: np.ndarray,
    sampler: dict,
) -> tuple[np.ndarray, np.ndarray]:
    """Generate one independent pseudo-data realization (Raw_counts, B_hat_mix_counts) via the
    production mixing estimator 0.5*(JM1 + JM2) + 0.5*(M11 + M22) - M12 with shared signal jets
    and shared reused donor pool.
    """
    n_sig = sampler["n_sig_macro"]
    n_pool = sampler["n_pool_macro"]
    Raw_out = np.zeros((N_JET, N_DR), dtype=float)
    Bhat_out = np.zeros((N_JET, N_DR), dtype=float)

    for jb in range(2, N_JET):
        su = sampler["sig_u_jb"][jb]
        ss = sampler["sig_s_jb"][jb]

        # Signal events: signal activity a_S and same-event UE activity a_U0 (mean 1)
        a_S = np.maximum(0.05, 1.0 + ss * rng.standard_normal(n_sig))
        z_u0 = rng.standard_normal(n_sig)
        a_U0 = np.maximum(0.05, 1.0 + su * z_u0)
        self_U0 = np.maximum(0.02, 1.0 + (2.0 * su) * z_u0)  # E[self_U0] == 1.000, correlated with a_U0

        # Shared finite donor pool (size n_pool < 2*n_sig => donors reused across signal events!)
        z_ud = rng.standard_normal(n_pool)
        a_Ud = np.maximum(0.05, 1.0 + su * z_ud)
        self_Ud = np.maximum(0.02, 1.0 + (2.0 * su) * z_ud)

        # Each signal event draws two distinct donors (d1 != d2) from the shared donor pool
        d1 = rng.integers(0, n_pool, size=n_sig)
        offset = rng.integers(1, n_pool, size=n_sig)
        d2 = (d1 + offset) % n_pool

        a_U1, a_U2 = a_Ud[d1], a_Ud[d2]
        self_U1, self_U2 = self_Ud[d1], self_Ud[d2]

        S_mean = S_fold_counts[jb]
        C_su = sampler["cross_su_c"][jb]
        M11_m = sampler["m11_mean_c"][jb]
        M12_m = sampler["m12_mean_c"][jb]

        # Event-averaged shared factors (mean = 1.0, correlated across Raw, JM1, JM2, M11, M22, M12!)
        f_ss = float(np.mean(a_S))
        f_su0 = float(np.mean(a_S * a_U0))
        f_u0u0 = float(np.mean(self_U0))

        f_su1 = float(np.mean(a_S * a_U1))
        f_u0u1 = float(np.mean(a_U0 * a_U1))
        f_su2 = float(np.mean(a_S * a_U2))
        f_u0u2 = float(np.mean(a_U0 * a_U2))
        f_u1u1 = float(np.mean(self_U1))
        f_u2u2 = float(np.mean(self_U2))
        f_u1u2 = float(np.mean(a_U1 * a_U2))

        # Independent within-cone pair-resolution counting noise (scaled by 1/sqrt(2) so macro + pair = DATA variance)
        noise_scale = np.sqrt(0.5)
        raw_pair_noise = noise_scale * (sampler["chol_raw_jb"][jb] @ rng.standard_normal(N_DR))
        jm1_noise = noise_scale * sampler["jm1_sd_c"][jb] * rng.standard_normal(N_DR)
        jm2_noise = noise_scale * sampler["jm2_sd_c"][jb] * rng.standard_normal(N_DR)
        m11_noise = noise_scale * sampler["m11_sd_c"][jb] * rng.standard_normal(N_DR)
        m22_noise = noise_scale * sampler["m22_sd_c"][jb] * rng.standard_normal(N_DR)
        m12_noise = noise_scale * sampler["m12_sd_c"][jb] * rng.standard_normal(N_DR)

        raw_jb = np.maximum(0.0, f_ss * S_mean + f_su0 * C_su + f_u0u0 * M11_m + raw_pair_noise)
        jm1_jb = np.maximum(0.0, f_su1 * C_su + f_u0u1 * M12_m + jm1_noise)
        jm2_jb = np.maximum(0.0, f_su2 * C_su + f_u0u2 * M12_m + jm2_noise)
        m11_jb = np.maximum(0.0, f_u1u1 * M11_m + m11_noise)
        m22_jb = np.maximum(0.0, f_u2u2 * M11_m + m22_noise)
        m12_jb = np.maximum(0.0, f_u1u2 * M12_m + m12_noise)

        bhat_jb = 0.5 * (jm1_jb + jm2_jb) + 0.5 * (m11_jb + m22_jb) - m12_jb
        Raw_out[jb] = raw_jb
        Bhat_out[jb] = bhat_jb

    return Raw_out, Bhat_out


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=Path, default=DEFAULT_REPO, help="Workspace root containing projected/ inputs")
    p.add_argument("--signal-mc-dir", type=Path, default=None)
    p.add_argument("--legacy-inclusive-mc-dir", type=Path, default=None)
    p.add_argument("--allow-collinear-anchored-surrogate", action="store_true")
    p.add_argument("--n-toys", type=int, default=160, help="Number of shared-donor production-mixing pseudo-experiments")
    p.add_argument("--stage-dir", type=Path, default=None)
    return p.parse_args()


def main() -> None:
    args = parse_args()
    repo = args.repo.resolve()
    data_dir = repo / "projected" / "DATA"
    legacy_mc_dir = (args.legacy_inclusive_mc_dir or (repo / "projected" / "MC_responses")).resolve()
    signal_mc_dir = (args.signal_mc_dir or legacy_mc_dir).resolve()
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

    # Immutable inclusive MC references (for Test 1 & synthetic POST comparator)
    f_oo_inc_dm = uproot.open(legacy_mc_dir / "OO_lowpt_wgen_dataMatched_n1.root")
    f_pp_inc_dm = uproot.open(legacy_mc_dir / "pp_lowpt_wgen_dataMatched_n1.root")
    f_oo_inc_py = uproot.open(legacy_mc_dir / "OO_lowpt_wgen_pythiaPrior_n1.root")
    f_pp_inc_py = uproot.open(legacy_mc_dir / "pp_lowpt_wgen_pythiaPrior_n1.root")
    f_oo_inc_hb = uproot.open(legacy_mc_dir / "OO_lowpt_wgen_dataMatched_halfB_n1.root")
    f_pp_inc_hb = uproot.open(legacy_mc_dir / "pp_lowpt_wgen_dataMatched_halfB_n1.root")
    f_1d = uproot.open(legacy_mc_dir / "MC_1Dresponse_and_inclusiveJet_projections.root")

    # Active PRE signal MC responses (independently resolved and JCard-validated per file!)
    p_oo_sig_py = resolve_signal_mc_file(signal_mc_dir, legacy_mc_dir, "OO", "pythiaPrior", 1)
    p_pp_sig_py = resolve_signal_mc_file(signal_mc_dir, legacy_mc_dir, "pp", "pythiaPrior", 1)
    p_oo_sig_ha = resolve_signal_mc_file(signal_mc_dir, legacy_mc_dir, "OO", "dataMatched_halfA", 1)
    p_oo_sig_hb = resolve_signal_mc_file(signal_mc_dir, legacy_mc_dir, "OO", "dataMatched_halfB", 1)
    p_pp_sig_ha = resolve_signal_mc_file(signal_mc_dir, legacy_mc_dir, "pp", "dataMatched_halfA", 1)
    p_pp_sig_hb = resolve_signal_mc_file(signal_mc_dir, legacy_mc_dir, "pp", "dataMatched_halfB", 1)

    f_oo_sig_py = uproot.open(p_oo_sig_py)
    f_pp_sig_py = uproot.open(p_pp_sig_py)
    f_oo_sig_ha = uproot.open(p_oo_sig_ha)
    f_oo_sig_hb = uproot.open(p_oo_sig_hb)
    f_pp_sig_ha = uproot.open(p_pp_sig_ha)
    f_pp_sig_hb = uproot.open(p_pp_sig_hb)

    for f_obj, lbl, sn, is_sig in [
        (f_oo_inc_dm, "OO_inc_dm", "OO", False),
        (f_pp_inc_dm, "pp_inc_dm", "pp", False),
        (f_oo_inc_py, "OO_inc_py", "OO", False),
        (f_pp_inc_py, "pp_inc_py", "pp", False),
        (f_oo_inc_hb, "OO_inc_hb", "OO", False),
        (f_pp_inc_hb, "pp_inc_hb", "pp", False),
        (f_oo_sig_py, p_oo_sig_py.name, "OO", True),
        (f_pp_sig_py, p_pp_sig_py.name, "pp", True),
        (f_oo_sig_ha, p_oo_sig_ha.name, "OO", True),
        (f_oo_sig_hb, p_oo_sig_hb.name, "OO", True),
        (f_pp_sig_ha, p_pp_sig_ha.name, "pp", True),
        (f_pp_sig_hb, p_pp_sig_hb.name, "pp", True),
    ]:
        validate_mc_jcard_common(f_obj, lbl, sn, 1)
        if not is_sig:
            check_mc_inclusive_reference_provenance(f_obj, lbl, sn == "OO")

    rmode_oo_ha = check_mc_signal_response_provenance(f_oo_sig_ha, p_oo_sig_ha.name, True, args.allow_collinear_anchored_surrogate)
    rmode_oo_hb = check_mc_signal_response_provenance(f_oo_sig_hb, p_oo_sig_hb.name, True, args.allow_collinear_anchored_surrogate)
    rmode_oo_py = check_mc_signal_response_provenance(f_oo_sig_py, p_oo_sig_py.name, True, args.allow_collinear_anchored_surrogate)
    rmode_pp_ha = check_mc_signal_response_provenance(f_pp_sig_ha, p_pp_sig_ha.name, False, args.allow_collinear_anchored_surrogate)
    rmode_pp_hb = check_mc_signal_response_provenance(f_pp_sig_hb, p_pp_sig_hb.name, False, args.allow_collinear_anchored_surrogate)
    rmode_pp_py = check_mc_signal_response_provenance(f_pp_sig_py, p_pp_sig_py.name, False, args.allow_collinear_anchored_surrogate)

    c0_inc_dm = resolve_mc_centrality_tag(f_oo_inc_dm, "OO", "C1", "C0", "OO_inc_dm")
    c0_inc_py = resolve_mc_centrality_tag(f_oo_inc_py, "OO", "C1", "C0", "OO_inc_py")
    cp_inc_py = resolve_mc_centrality_tag(f_oo_inc_py, "OO", "C3", "C2", "OO_inc_py")
    c0_inc_hb = resolve_mc_centrality_tag(f_oo_inc_hb, "OO", "C1", "C0", "OO_inc_hb")
    cp_inc_hb = resolve_mc_centrality_tag(f_oo_inc_hb, "OO", "C3", "C2", "OO_inc_hb")

    c0_sig_ha = resolve_mc_centrality_tag(f_oo_sig_ha, "OO", "C1", "C0", p_oo_sig_ha.name)
    cp_sig_ha = resolve_mc_centrality_tag(f_oo_sig_ha, "OO", "C3", "C2", p_oo_sig_ha.name)
    c0_sig_hb = resolve_mc_centrality_tag(f_oo_sig_hb, "OO", "C1", "C0", p_oo_sig_hb.name)
    cp_sig_hb = resolve_mc_centrality_tag(f_oo_sig_hb, "OO", "C3", "C2", p_oo_sig_hb.name)
    c0_sig_py = resolve_mc_centrality_tag(f_oo_sig_py, "OO", "C1", "C0", p_oo_sig_py.name)
    cp_sig_py = resolve_mc_centrality_tag(f_oo_sig_py, "OO", "C3", "C2", p_oo_sig_py.name)
    for f_pp_chk, lbl in [(f_pp_inc_dm, "pp_inc_dm"), (f_pp_inc_py, "pp_inc_py"), (f_pp_sig_ha, "pp_sig_ha"), (f_pp_sig_hb, "pp_sig_hb"), (f_pp_sig_py, "pp_sig_py")]:
        resolve_mc_centrality_tag(f_pp_chk, "pp", "C0", "C0", lbl)

    report = {
        "oo_response_modes": {"halfA": rmode_oo_ha, "halfB": rmode_oo_hb, "pythiaPrior": rmode_oo_py},
        "closure_scope_note": (
            "Shared-donor production-mixing ensemble tests split response migration (Half-A <-> Half-B), "
            "signal-jet sharing between Raw and JM1/JM2, finite donor-pool reuse (2x), and pair-counting "
            "variance across all 3 hypotheses in both split directions. Event-selection / centrality-gradient "
            "bias on E[B_mix] is tested parametrically via +/-5% OO B_mix scaling and requires event-level "
            "HiForest closure on Condor for a direct simulation measurement."
        ),
        "test1_mc_truth_contamination_Subevent2": {},
        "test2_shared_donor_mixing_closure_T1p0": {
            "n_toys": args.n_toys,
            "HalfA_to_HalfB": {},
            "HalfB_to_HalfA": {},
        },
        "test2_bmix_scale_sensitivity_40_60GeV_H0": {},
        "test2_post_comparator_k_variants_40_60GeV": {},
        "test3_real_data_prior_spread_T1p0": {},
    }

    t_idx = 1  # pT_trk > 1.0 GeV
    _, _, T2_oo_py_inc, _, _ = extract_diag_mc(f_oo_inc_py, f"{c0_inc_py}T{t_idx}")
    _, _, T2_pp_py_inc, _, _ = extract_diag_mc(f_pp_inc_py, f"C0T{t_idx}")
    _, _, T2_oo_dm_inc, _, _ = extract_diag_mc(f_oo_inc_dm, f"{c0_inc_dm}T{t_idx}")
    _, _, T2_pp_dm_inc, _, _ = extract_diag_mc(f_pp_inc_dm, f"C0T{t_idx}")

    truth_contam_curves_py, truth_contam_curves_dm = {}, {}
    for jb, jlbl in REPORTED_JBINS:
        q_oo_py, _, _ = normalize_on_win(T2_oo_py_inc[jb] / w, None, w)
        q_pp_py, _, _ = normalize_on_win(T2_pp_py_inc[jb] / w, None, w)
        q_oo_dm, _, _ = normalize_on_win(T2_oo_dm_inc[jb] / w, None, w)
        q_pp_dm, _, _ = normalize_on_win(T2_pp_dm_inc[jb] / w, None, w)
        r_py = q_oo_py / q_pp_py
        r_dm = q_oo_dm / q_pp_dm
        truth_contam_curves_py[jb] = r_py
        truth_contam_curves_dm[jb] = r_dm
        report["test1_mc_truth_contamination_Subevent2"][jlbl] = {
            "pythiaPrior_col_mid_wide": reg_means(r_py, w),
            "dataMatched_col_mid_wide": reg_means(r_dm, w),
        }

    # Extract signal responses independently per half & prior
    Ad_oo0_ha_r, Adv_oo0_ha_r, T2_oo0_ha_r, T2v_oo0_ha_r, _ = extract_diag_mc(f_oo_sig_ha, f"{c0_sig_ha}T{t_idx}")
    Ad_oop_ha_r, Adv_oop_ha_r, T2_oop_ha_r, T2v_oop_ha_r, _ = extract_diag_mc(f_oo_sig_ha, f"{cp_sig_ha}T{t_idx}")
    Ad_pp_ha_r, Adv_pp_ha_r, T2_pp_ha_r, T2v_pp_ha_r, _ = extract_diag_mc(f_pp_sig_ha, f"C0T{t_idx}")

    Ad_oo0_hb_r, Adv_oo0_hb_r, T2_oo0_hb_r, T2v_oo0_hb_r, _ = extract_diag_mc(f_oo_sig_hb, f"{c0_sig_hb}T{t_idx}")
    Ad_oop_hb_r, Adv_oop_hb_r, T2_oop_hb_r, T2v_oop_hb_r, _ = extract_diag_mc(f_oo_sig_hb, f"{cp_sig_hb}T{t_idx}")
    Ad_pp_hb_r, Adv_pp_hb_r, T2_pp_hb_r, T2v_pp_hb_r, _ = extract_diag_mc(f_pp_sig_hb, f"C0T{t_idx}")

    Ad_pp_ha_p, _, T2_pp_ha_p, _ = construct_pure_signal_response(False, rmode_pp_ha, Ad_pp_ha_r, Adv_pp_ha_r, T2_pp_ha_r, T2v_pp_ha_r, Ad_pp_ha_r, Adv_pp_ha_r, T2_pp_ha_r, T2v_pp_ha_r)
    Ad_oo0_ha_p, _, T2_oo0_ha_p, _ = construct_pure_signal_response(True, rmode_oo_ha, Ad_oo0_ha_r, Adv_oo0_ha_r, T2_oo0_ha_r, T2v_oo0_ha_r, Ad_pp_ha_p, Adv_pp_ha_r, T2_pp_ha_p, T2v_pp_ha_r)
    Ad_oop_ha_p, _, T2_oop_ha_p, _ = construct_pure_signal_response(True, rmode_oo_ha, Ad_oop_ha_r, Adv_oop_ha_r, T2_oop_ha_r, T2v_oop_ha_r, Ad_pp_ha_p, Adv_pp_ha_r, T2_pp_ha_p, T2v_pp_ha_r)

    Ad_pp_hb_p, _, T2_pp_hb_p, _ = construct_pure_signal_response(False, rmode_pp_hb, Ad_pp_hb_r, Adv_pp_hb_r, T2_pp_hb_r, T2v_pp_hb_r, Ad_pp_hb_r, Adv_pp_hb_r, T2_pp_hb_r, T2v_pp_hb_r)
    Ad_oo0_hb_p, _, T2_oo0_hb_p, _ = construct_pure_signal_response(True, rmode_oo_hb, Ad_oo0_hb_r, Adv_oo0_hb_r, T2_oo0_hb_r, T2v_oo0_hb_r, Ad_pp_hb_p, Adv_pp_hb_r, T2_pp_hb_p, T2v_pp_hb_r)
    Ad_oop_hb_p, _, T2_oop_hb_p, _ = construct_pure_signal_response(True, rmode_oo_hb, Ad_oop_hb_r, Adv_oop_hb_r, T2_oop_hb_r, T2v_oop_hb_r, Ad_pp_hb_p, Adv_pp_hb_r, T2_pp_hb_p, T2v_pp_hb_r)

    # Immutable inclusive matrices for synthetic POST comparator
    Ad_oo0_inc_py, _, T2_oo0_inc_py, _, _ = extract_diag_mc(f_oo_inc_py, f"{c0_inc_py}T{t_idx}")
    Ad_oop_inc_py, _, T2_oop_inc_py, _, _ = extract_diag_mc(f_oo_inc_py, f"{cp_inc_py}T{t_idx}")
    Ad_pp_inc_py, _, T2_pp_inc_py, _, _ = extract_diag_mc(f_pp_inc_py, f"C0T{t_idx}")
    Ad_oo0_inc_hb, _, T2_oo0_inc_hb, _, _ = extract_diag_mc(f_oo_inc_hb, f"{c0_inc_hb}T{t_idx}")
    Ad_oop_inc_hb, _, T2_oop_inc_hb, _, _ = extract_diag_mc(f_oo_inc_hb, f"{cp_inc_hb}T{t_idx}")
    Ad_pp_inc_hb, _, T2_pp_inc_hb, _, _ = extract_diag_mc(f_pp_inc_hb, f"C0T{t_idx}")

    d_oo0 = load_data_channel(f_oo_data, 0, t_idx, w)
    d_oop = load_data_channel(f_oo_data, 2, t_idx, w)
    d_pp = load_data_channel(f_pp_data, 0, t_idx, w)
    s_data_oo0_c = d_oo0["s_reco2_counts"]
    s_data_oop_c = d_oop["s_reco2_counts"]
    s_data_pp_c = d_pp["s_reco2_counts"]
    bmix_oo0_c = d_oo0["bmix2_d"] * w[None, :]
    bmix_oop_c = d_oop["bmix2_d"] * w[None, :]
    bmix_pp_c = d_pp["bmix2_d"] * w[None, :]

    samp_oo0 = prepare_shared_donor_channel_sampler(d_oo0, w)
    samp_oop = prepare_shared_donor_channel_sampler(d_oop, w)
    samp_pp = prepare_shared_donor_channel_sampler(d_pp, w)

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

    dr_centers = np.sqrt(np.maximum(edges[:-1], 1e-5) * edges[1:])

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

    split_configs = [
        (
            "HalfA_to_HalfB",
            (Ad_oo0_ha_p, T2_oo0_ha_p, Ad_oop_ha_p, T2_oop_ha_p, Ad_pp_ha_p, T2_pp_ha_p),
            (Ad_oo0_hb_p, T2_oo0_hb_p, Ad_oop_hb_p, T2_oop_hb_p, Ad_pp_hb_p, T2_pp_hb_p),
            20261204,
        ),
        (
            "HalfB_to_HalfA",
            (Ad_oo0_hb_p, T2_oo0_hb_p, Ad_oop_hb_p, T2_oop_hb_p, Ad_pp_hb_p, T2_pp_hb_p),
            (Ad_oo0_ha_p, T2_oo0_ha_p, Ad_oop_ha_p, T2_oop_ha_p, Ad_pp_ha_p, T2_pp_ha_p),
            20269999,
        ),
    ]

    closure_curves = {}
    bmix_scale_band_40_60 = {}

    for dir_label, gen_pack, unf_pack, base_seed in split_configs:
        Ad_g_oo0, T2_g_oo0, Ad_g_oop, T2_g_oop, Ad_g_pp, T2_g_pp = gen_pack
        Ad_u_oo0, T2_u_oo0, Ad_u_oop, T2_u_oop, Ad_u_pp, T2_u_pp = unf_pack

        P_oo0_nat, T_oo0_base = build_data_scaled_nature(Ad_g_oo0, T2_g_oo0, s_data_oo0_c)
        P_oop_nat, T_oop_base = build_data_scaled_nature(Ad_g_oop, T2_g_oop, s_data_oop_c)
        P_pp_nat, T_pp_base = build_data_scaled_nature(Ad_g_pp, T2_g_pp, s_data_pp_c)

        for jt in range(N_JET):
            area_pp = float(np.sum(T_pp_base[jt, WIN]))
            if area_pp > 0.0:
                shape_pp = T_pp_base[jt, :] / area_pp
                T_oo0_base[jt, :] = float(np.sum(T_oo0_base[jt, WIN])) * shape_pp
                T_oop_base[jt, :] = float(np.sum(T_oop_base[jt, WIN])) * shape_pp

        for m_idx, mode in enumerate(["H0_null", "H_plus_wake", "H_minus_supp"]):
            M_mod = make_modulation(mode)
            M_per = 1.0 + 0.18 * (M_mod - 1.0)
            T_oo0_true = T_oo0_base * M_mod
            T_oop_true = T_oop_base * M_per
            T_pp_true = T_pp_base.copy()

            S_fold_oo0 = np.einsum("rjb,jb->rb", P_oo0_nat, T_oo0_true)
            S_fold_oop = np.einsum("rjb,jb->rb", P_oop_nat, T_oop_true)
            S_fold_pp = np.einsum("rjb,jb->rb", P_pp_nat, T_pp_true)

            # 1) Exact-subtraction split-migration reference
            Raw_oo0_det = S_fold_oo0 + bmix_oo0_c
            Raw_oop_det = S_fold_oop + bmix_oop_c
            Raw_pp_det = S_fold_pp + bmix_pp_c

            U_oo0_det = bayes_unfold_diag(Ad_u_oo0, T2_u_oo0, S_fold_oo0, n_iter=5)
            U_oop_det = bayes_unfold_diag(Ad_u_oop, T2_u_oop, S_fold_oop, n_iter=5)
            U_pp_det = bayes_unfold_diag(Ad_u_pp, T2_u_pp, S_fold_pp, n_iter=5)

            # 2) Shared-signal + shared-donor-pool production-mixing pseudo-experiment ensemble
            rng = np.random.default_rng(base_seed + 101 * m_idx)
            toy_r_pp = {jb: np.zeros((args.n_toys, N_DR), dtype=float) for jb, _ in REPORTED_JBINS}
            toy_r_cp = {jb: np.zeros((args.n_toys, N_DR), dtype=float) for jb, _ in REPORTED_JBINS}
            toy_wide_pp = {jb: np.zeros(args.n_toys, dtype=float) for jb, _ in REPORTED_JBINS}
            toy_wide_cp = {jb: np.zeros(args.n_toys, dtype=float) for jb, _ in REPORTED_JBINS}

            for itoy in range(args.n_toys):
                r_oo0_t, b_oo0_t = draw_shared_donor_pseudoexperiment(rng, S_fold_oo0, samp_oo0)
                r_oop_t, b_oop_t = draw_shared_donor_pseudoexperiment(rng, S_fold_oop, samp_oop)
                r_pp_t, b_pp_t = draw_shared_donor_pseudoexperiment(rng, S_fold_pp, samp_pp)

                u_oo0_t = bayes_unfold_diag(Ad_u_oo0, T2_u_oo0, np.maximum(0.0, r_oo0_t - b_oo0_t), n_iter=5)
                u_oop_t = bayes_unfold_diag(Ad_u_oop, T2_u_oop, np.maximum(0.0, r_oop_t - b_oop_t), n_iter=5)
                u_pp_t = bayes_unfold_diag(Ad_u_pp, T2_u_pp, np.maximum(0.0, r_pp_t - b_pp_t), n_iter=5)

                for jb, _ in REPORTED_JBINS:
                    qo, _, _ = normalize_on_win(u_oo0_t[jb] / w, None, w)
                    qc, _, _ = normalize_on_win(u_oop_t[jb] / w, None, w)
                    qp, _, _ = normalize_on_win(u_pp_t[jb] / w, None, w)
                    rpp = qo / qp
                    rcp = qo / qc
                    toy_r_pp[jb][itoy] = rpp
                    toy_r_cp[jb][itoy] = rcp
                    toy_wide_pp[jb][itoy] = reg_means(rpp, w)[2]
                    toy_wide_cp[jb][itoy] = reg_means(rcp, w)[2]

            report["test2_shared_donor_mixing_closure_T1p0"][dir_label][mode] = {"OO_over_pp": {}, "R_CP": {}}

            # Synthetic POST comparator (corrected M1d.T orientation + upstream inclusive Raw/B up to 0.39)
            if dir_label == "HalfA_to_HalfB":
                U_oo0_jus_raw = bayes_unfold_diag(Ad_oo0_inc_py, T2_oo0_inc_py, Raw_oo0_det, n_iter=4)
                U_oop_jus_raw = bayes_unfold_diag(Ad_oop_inc_py, T2_oop_inc_py, Raw_oop_det, n_iter=4)
                U_pp_jus_raw = bayes_unfold_diag(Ad_pp_inc_py, T2_pp_inc_py, Raw_pp_det, n_iter=4)
                k_oo0_py = compute_post_k_factors_for_dataset(
                    f_1d, "C0-30", "pythiaPrior", Raw_oo0_det, bmix_oo0_c, edges, deg=2, inclusive_numerator=True, upper_dr=0.39
                )
                k_oop_py = compute_post_k_factors_for_dataset(
                    f_1d, "C50-90", "pythiaPrior", Raw_oop_det, bmix_oop_c, edges, deg=1, inclusive_numerator=True, upper_dr=0.39
                )
                k_oo0_py_full = compute_post_k_factors_for_dataset(
                    f_1d, "C0-30", "pythiaPrior", Raw_oo0_det, bmix_oo0_c, edges, deg=2, inclusive_numerator=True, upper_dr=None
                )
                k_oo0_py_sub = compute_post_k_factors_for_dataset(
                    f_1d, "C0-30", "pythiaPrior", Raw_oo0_det, bmix_oo0_c, edges, deg=2, inclusive_numerator=False, upper_dr=None
                )

                U_oo0_jdm_raw = bayes_unfold_diag(Ad_oo0_inc_hb, T2_oo0_inc_hb, Raw_oo0_det, n_iter=4)
                U_oop_jdm_raw = bayes_unfold_diag(Ad_oop_inc_hb, T2_oop_inc_hb, Raw_oop_det, n_iter=4)
                U_pp_jdm_raw = bayes_unfold_diag(Ad_pp_inc_hb, T2_pp_inc_hb, Raw_pp_det, n_iter=4)
                k_oo0_dm = compute_post_k_factors_for_dataset(
                    f_1d, "C0-30", "dataMatched", Raw_oo0_det, bmix_oo0_c, edges, deg=2, inclusive_numerator=True, upper_dr=0.39
                )
                k_oop_dm = compute_post_k_factors_for_dataset(
                    f_1d, "C50-90", "dataMatched", Raw_oop_det, bmix_oop_c, edges, deg=1, inclusive_numerator=True, upper_dr=0.39
                )
                closure_curves[mode] = {}

                # +/-5% central OO B_mix scale sensitivity on H0 (reviewer check)
                if mode == "H0_null":
                    for sc_lbl, sc_val in [("scale_0p95", 0.95), ("scale_1p00", 1.00), ("scale_1p05", 1.05)]:
                        u_sc = bayes_unfold_diag(Ad_u_oo0, T2_u_oo0, np.maximum(0.0, Raw_oo0_det - sc_val * bmix_oo0_c), n_iter=5)
                        q_sc, _, _ = normalize_on_win(u_sc[4] / w, None, w)
                        q_pp_4, _, _ = normalize_on_win(U_pp_det[4] / w, None, w)
                        r_sc = q_sc / q_pp_4
                        bmix_scale_band_40_60[sc_lbl] = r_sc
                        report["test2_bmix_scale_sensitivity_40_60GeV_H0"][sc_lbl] = {
                            "central_oo_bmix_multiplier": sc_val,
                            "wide_OO_over_pp_bias_pp": round(100.0 * (reg_means(r_sc, w)[2] - 1.0), 2),
                        }
                    # Also record +/-5% across all reported bins for Fig 6 Row 0 band
                    bmix_scale_band_all = {"lo": {}, "hi": {}}
                    for sc_key, sc_val in [("hi", 0.95), ("lo", 1.05)]:
                        u_sc = bayes_unfold_diag(Ad_u_oo0, T2_u_oo0, np.maximum(0.0, Raw_oo0_det - sc_val * bmix_oo0_c), n_iter=5)
                        for jb_b, _ in REPORTED_JBINS:
                            q_sc, _, _ = normalize_on_win(u_sc[jb_b] / w, None, w)
                            q_pp_b, _, _ = normalize_on_win(U_pp_det[jb_b] / w, None, w)
                            bmix_scale_band_all[sc_key][jb_b] = q_sc / q_pp_b

            for jb, jlbl in REPORTED_JBINS:
                q_t_oo0, _, _ = normalize_on_win(T_oo0_true[jb] / w, None, w)
                q_t_oop, _, _ = normalize_on_win(T_oop_true[jb] / w, None, w)
                q_t_pp, _, _ = normalize_on_win(T_pp_true[jb] / w, None, w)

                q_det_oo0, _, _ = normalize_on_win(U_oo0_det[jb] / w, None, w)
                q_det_oop, _, _ = normalize_on_win(U_oop_det[jb] / w, None, w)
                q_det_pp, _, _ = normalize_on_win(U_pp_det[jb] / w, None, w)

                r_true_pp = q_t_oo0 / q_t_pp
                r_true_cp = q_t_oo0 / q_t_oop
                m_t_pp = reg_means(r_true_pp, w)
                m_t_cp = reg_means(r_true_cp, w)

                m_det_pp = reg_means(q_det_oo0 / q_det_pp, w)
                m_det_cp = reg_means(q_det_oo0 / q_det_oop, w)

                biases_pp = 100.0 * (toy_wide_pp[jb] - m_t_pp[2])
                biases_cp = 100.0 * (toy_wide_cp[jb] - m_t_cp[2])
                mean_r_pp = np.mean(toy_r_pp[jb], axis=0)
                sd_r_pp = np.std(toy_r_pp[jb], axis=0, ddof=1)
                mean_r_cp = np.mean(toy_r_cp[jb], axis=0)
                sd_r_cp = np.std(toy_r_cp[jb], axis=0, ddof=1)

                rec_pp = {
                    "truth_col_mid_wide": m_t_pp,
                    "shared_donor_mixing_mean_col_mid_wide": reg_means(mean_r_pp, w),
                    "wide_bias_mean_pct": round(float(np.mean(biases_pp)), 2),
                    "wide_bias_se_pct": round(float(np.std(biases_pp, ddof=1) / np.sqrt(args.n_toys)), 2),
                    "wide_toy_sd_pct": round(float(np.std(biases_pp, ddof=1)), 2),
                    "exact_subtraction_migration_only_bias_pct": round(100.0 * (m_det_pp[2] - m_t_pp[2]), 2),
                }
                rec_cp = {
                    "truth_col_mid_wide": m_t_cp,
                    "shared_donor_mixing_mean_col_mid_wide": reg_means(mean_r_cp, w),
                    "wide_bias_mean_pct": round(float(np.mean(biases_cp)), 2),
                    "wide_bias_se_pct": round(float(np.std(biases_cp, ddof=1) / np.sqrt(args.n_toys)), 2),
                    "wide_toy_sd_pct": round(float(np.std(biases_cp, ddof=1)), 2),
                    "exact_subtraction_migration_only_bias_pct": round(100.0 * (m_det_cp[2] - m_t_cp[2]), 2),
                }

                if dir_label == "HalfA_to_HalfB":
                    ys_oo0 = float(np.sum(U_oo0_jus_raw[jb]) / max(np.sum(Raw_oo0_det[jb]), 1e-30))
                    ys_oop = float(np.sum(U_oop_jus_raw[jb]) / max(np.sum(Raw_oop_det[jb]), 1e-30))
                    ys_pp = float(np.sum(U_pp_jus_raw[jb]) / max(np.sum(Raw_pp_det[jb]), 1e-30))
                    q_j_oo0, _, _ = normalize_on_win((U_oo0_jus_raw[jb] - k_oo0_py[jb] * ys_oo0 * bmix_oo0_c[jb]) / w, None, w)
                    q_j_oop, _, _ = normalize_on_win((U_oop_jus_raw[jb] - k_oop_py[jb] * ys_oop * bmix_oop_c[jb]) / w, None, w)
                    q_j_pp, _, _ = normalize_on_win((U_pp_jus_raw[jb] - 1.0 * ys_pp * bmix_pp_c[jb]) / w, None, w)

                    ys_oo0_d = float(np.sum(U_oo0_jdm_raw[jb]) / max(np.sum(Raw_oo0_det[jb]), 1e-30))
                    ys_oop_d = float(np.sum(U_oop_jdm_raw[jb]) / max(np.sum(Raw_oop_det[jb]), 1e-30))
                    ys_pp_d = float(np.sum(U_pp_jdm_raw[jb]) / max(np.sum(Raw_pp_det[jb]), 1e-30))
                    q_jd_oo0, _, _ = normalize_on_win((U_oo0_jdm_raw[jb] - k_oo0_dm[jb] * ys_oo0_d * bmix_oo0_c[jb]) / w, None, w)
                    q_jd_oop, _, _ = normalize_on_win((U_oop_jdm_raw[jb] - k_oop_dm[jb] * ys_oop_d * bmix_oop_c[jb]) / w, None, w)
                    q_jd_pp, _, _ = normalize_on_win((U_pp_jdm_raw[jb] - 1.0 * ys_pp_d * bmix_pp_c[jb]) / w, None, w)

                    r_jus_pp, r_jdm_pp = q_j_oo0 / q_j_pp, q_jd_oo0 / q_jd_pp
                    r_jus_cp, r_jdm_cp = q_j_oo0 / q_j_oop, q_jd_oo0 / q_jd_oop
                    m_j_pp, m_d_pp = reg_means(r_jus_pp, w), reg_means(r_jdm_pp, w)
                    m_j_cp, m_d_cp = reg_means(r_jus_cp, w), reg_means(r_jdm_cp, w)

                    rec_pp["post_inc_pythia_wide_bias_pct"] = round(100.0 * (m_j_pp[2] - m_t_pp[2]), 2)
                    rec_pp["post_inc_dm_wide_bias_pct"] = round(100.0 * (m_d_pp[2] - m_t_pp[2]), 2)
                    rec_cp["post_inc_pythia_wide_bias_pct"] = round(100.0 * (m_j_cp[2] - m_t_cp[2]), 2)
                    rec_cp["post_inc_dm_wide_bias_pct"] = round(100.0 * (m_d_cp[2] - m_t_cp[2]), 2)

                    if jb == 4:
                        q_jf, _, _ = normalize_on_win((U_oo0_jus_raw[4] - k_oo0_py_full[4] * ys_oo0 * bmix_oo0_c[4]) / w, None, w)
                        q_js, _, _ = normalize_on_win((U_oo0_jus_raw[4] - k_oo0_py_sub[4] * ys_oo0 * bmix_oo0_c[4]) / w, None, w)
                        report["test2_post_comparator_k_variants_40_60GeV"][mode] = {
                            "matrix_transposed_sub_num_full_dr_pp": round(100.0 * (reg_means(q_js / q_j_pp, w)[2] - m_t_pp[2]), 2),
                            "matrix_transposed_inc_num_full_dr_pp": round(100.0 * (reg_means(q_jf / q_j_pp, w)[2] - m_t_pp[2]), 2),
                            "matrix_transposed_inc_num_dr0p39_pp": round(100.0 * (m_j_pp[2] - m_t_pp[2]), 2),
                        }

                    closure_curves[mode][jb] = {
                        "true_pp": r_true_pp, "fix_pp": mean_r_pp, "fix_pp_sd": sd_r_pp,
                        "jus_pp": r_jus_pp, "jdm_pp": r_jdm_pp,
                        "true_cp": r_true_cp, "fix_cp": mean_r_cp, "fix_cp_sd": sd_r_cp,
                        "jus_cp": r_jus_cp, "jdm_cp": r_jdm_cp,
                    }

                report["test2_shared_donor_mixing_closure_T1p0"][dir_label][mode]["OO_over_pp"][jlbl] = rec_pp
                report["test2_shared_donor_mixing_closure_T1p0"][dir_label][mode]["R_CP"][jlbl] = rec_cp

    # Real-data prior sensitivity spread
    Ad_oo0_py_sig, Adv_oo0_py_sig, T2_oo0_py_sig, T2v_oo0_py_sig, _ = extract_diag_mc(f_oo_sig_py, f"{c0_sig_py}T{t_idx}")
    Ad_oop_py_sig, Adv_oop_py_sig, T2_oop_py_sig, T2v_oop_py_sig, _ = extract_diag_mc(f_oo_sig_py, f"{cp_sig_py}T{t_idx}")
    Ad_pp_py_sig, Adv_pp_py_sig, T2_pp_py_sig, T2v_pp_py_sig, _ = extract_diag_mc(f_pp_sig_py, f"C0T{t_idx}")

    Ad_pp_py_p, _, T2_pp_py_p, _ = construct_pure_signal_response(
        False, rmode_pp_py, Ad_pp_py_sig, Adv_pp_py_sig, T2_pp_py_sig, T2v_pp_py_sig, Ad_pp_py_sig, Adv_pp_py_sig, T2_pp_py_sig, T2v_pp_py_sig
    )
    Ad_oo0_py_p, _, T2_oo0_py_p, _ = construct_pure_signal_response(
        True, rmode_oo_py, Ad_oo0_py_sig, Adv_oo0_py_sig, T2_oo0_py_sig, T2v_oo0_py_sig, Ad_pp_py_p, Adv_pp_py_sig, T2_pp_py_p, T2v_pp_py_sig
    )
    Ad_oop_py_p, _, T2_oop_py_p, _ = construct_pure_signal_response(
        True, rmode_oo_py, Ad_oop_py_sig, Adv_oop_py_sig, T2_oop_py_sig, T2v_oop_py_sig, Ad_pp_py_p, Adv_pp_py_sig, T2_pp_py_p, T2v_pp_py_sig
    )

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
        jus_py_cp = jussi_json["R_CP_0_30_over_50_90"][jlbl]["jussi_exact_pythiaPrior"][2] if jlbl in jussi_json["R_CP_0_30_over_50_90"] else jussi_json["R_CP_0_30_over_50_90"]["n1_T1p0"][jlbl]["jussi_exact_pythiaPrior"][2]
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

    oo_surr_stamp = (
        "OO Signal-Response Surrogate (Pending Native Subevent=0 Condor MC)"
        if rmode_oo_ha != "NATIVE_SUBEVENT0_MC"
        else "Native OO Subevent=0 MC Response"
    )

    fig, axes = plt.subplots(3, 5, figsize=(19.0, 11.0), sharex=True)
    fig.subplots_adjust(wspace=0.14, hspace=0.19, top=0.865, bottom=0.075, left=0.058, right=0.99)

    for col_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
        ax0 = axes[0, col_i]
        c0 = closure_curves["H0_null"][jb]
        b_lo = bmix_scale_band_all["lo"][jb][WIN]
        b_hi = bmix_scale_band_all["hi"][jb][WIN]
        ax0.fill_between(
            centers_w, np.minimum(b_lo, b_hi), np.maximum(b_lo, b_hi),
            color="#6baed6", alpha=0.22,
            label=r"Pre-Sub $\pm 5\%$ Central-OO $B_{\mathrm{mix}}$ Scale Sensitivity" if col_i == 0 else None,
            zorder=1.5,
        )
        ax0.plot(centers_w, c0["true_pp"][WIN], color="#111111", lw=1.8, ls="-",
                 label="Injected Ground Truth" if col_i == 0 else None, zorder=2)
        ax0.plot(centers_w, c0["jdm_pp"][WIN], color="#9467bd", lw=1.35, ls="-.",
                 label="Inclusive Subevent=2 + Post-Sub K (dataMatched)" if col_i == 0 else None, zorder=3)
        ax0.plot(centers_w, c0["jus_pp"][WIN], color="#ff7f0e", marker="s", ms=3.8, lw=1.15,
                 label="Inclusive Subevent=2 + Post-Sub K (pythiaPrior)" if col_i == 0 else None, zorder=4)
        ax0.errorbar(centers_w, c0["fix_pp"][WIN], yerr=c0["fix_pp_sd"][WIN], fmt="o", color="#0b4f8a", ms=4.0, lw=1.2,
                     label=f"Pre-Sub Signal ({args.n_toys} Shared-Donor Toys, A→B)" if col_i == 0 else None, zorder=5)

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
        rec_ab = report["test2_shared_donor_mixing_closure_T1p0"]["HalfA_to_HalfB"]["H0_null"]["OO_over_pp"][jlbl]
        rec_ba = report["test2_shared_donor_mixing_closure_T1p0"]["HalfB_to_HalfA"]["H0_null"]["OO_over_pp"][jlbl]
        b_jus = rec_ab["post_inc_pythia_wide_bias_pct"]
        ax0.text(
            0.04, 0.055,
            f"Wide bias (mean±SE):\nA→B: {rec_ab['wide_bias_mean_pct']:+.2f}±{rec_ab['wide_bias_se_pct']:.2f}%\n"
            f"B→A: {rec_ba['wide_bias_mean_pct']:+.2f}±{rec_ba['wide_bias_se_pct']:.2f}%\n"
            f"Inc. POST: {b_jus:+.2f}%",
            transform=ax0.transAxes, fontsize=7.6, color="#222222",
            bbox=dict(facecolor="white", alpha=0.86, edgecolor="none", pad=1.3), zorder=8
        )

        ax1 = axes[1, col_i]
        cp_p = closure_curves["H_plus_wake"][jb]
        cp_m = closure_curves["H_minus_supp"][jb]

        ax1.plot(centers_w, cp_p["true_cp"][WIN], color="#111111", lw=1.7, ls="-", zorder=2)
        ax1.plot(centers_w, cp_p["jus_cp"][WIN], color="#ff7f0e", marker="s", ms=3.5, lw=1.05, zorder=4)
        ax1.errorbar(centers_w, cp_p["fix_cp"][WIN], yerr=cp_p["fix_cp_sd"][WIN], fmt="o", color="#0b4f8a", ms=3.7, lw=1.15, zorder=5)

        ax1.plot(centers_w, cp_m["true_cp"][WIN], color="#111111", lw=1.5, ls="--",
                 label="Opposite Truth (H−: Wide < 1)" if col_i == 0 else None, zorder=2)
        ax1.plot(centers_w, cp_m["jus_cp"][WIN], color="#ff7f0e", marker="s", mfc="white", ms=3.5, lw=1.0, ls="--", zorder=4)
        ax1.errorbar(centers_w, cp_m["fix_cp"][WIN], yerr=cp_m["fix_cp_sd"][WIN], fmt="o", mfc="white", color="#0b4f8a", ms=3.7, lw=1.05, ls="--", zorder=5)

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
            transform=ax1.transAxes, fontsize=8.1, color="#222222",
            bbox=dict(facecolor="white", alpha=0.85, edgecolor="none", pad=1.3), zorder=8
        )

        ax2 = axes[2, col_i]
        r_t_py = truth_contam_curves_py[jb][WIN]
        r_t_dm = truth_contam_curves_dm[jb][WIN]
        ax2.axhline(1.0, color="#0b4f8a", lw=1.8, ls="-",
                    label="Pure Subevent=0 Truth Target (= 1.000)" if col_i == 0 else None, zorder=3)
        ax2.plot(centers_w, r_t_dm, color="#9467bd", lw=1.45, ls="-.",
                 label="Inclusive Truth Target (Subevent=2, dataMatched)" if col_i == 0 else None, zorder=4)
        ax2.plot(centers_w, r_t_py, color="#d62728", marker="^", ms=3.9, lw=1.25,
                 label="Inclusive Truth Target (Subevent=2, pythiaPrior)" if col_i == 0 else None, zorder=5)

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
            transform=ax2.transAxes, fontsize=8.1, color="#8b0000" if w_ex > 5.0 else "#222222",
            bbox=dict(facecolor="white", alpha=0.85, edgecolor="none", pad=1.3), zorder=8
        )

    h0, l0 = axes[0, 0].get_legend_handles_labels()
    h1, l1 = axes[1, 0].get_legend_handles_labels()
    h2, l2 = axes[2, 0].get_legend_handles_labels()
    all_h = h0 + h1 + [h2[2]]
    all_l = l0 + l1 + ["Row 3: Embedded MC HIJING Contamination in Inclusive Subevent=2 Truth"]

    fig.suptitle(
        f"Shared-Donor Production-Mixing Closure (H0, H+, H−; A↔B), ±5% B_mix Sensitivity, & Subevent=2 Truth [{oo_surr_stamp}]",
        fontsize=11.6, fontweight="bold", y=0.982
    )
    fig.legend(all_h, all_l, loc="upper center", ncol=3, bbox_to_anchor=(0.51, 0.950), fontsize=8.3)

    out_png = fig_dir / "Fig6_Objective_Method_Validation_Closure_and_Bias.png"
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)
    if args.stage_dir is not None and args.stage_dir.exists():
        shutil.copy2(out_png, args.stage_dir / out_png.name)
    print(f"[proof] Saved {out_png} and {out_json}", flush=True)


if __name__ == "__main__":
    main()
