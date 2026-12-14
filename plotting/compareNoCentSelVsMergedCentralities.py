#!/usr/bin/env python3
"""Unfold and compare 1-bin centrality-unselected OO DATA ("No Centrality Selection", C0)
against post-unfolding centrality merging across |eta_jet| < 1.6 (with ppRef 2024
ZeroBiasPlusForward0..16 71% = 8.04B events as denominator):

  1. True No-Centrality-Selection 1-Bin Unfolding (Supervisor prescription):
       q_noCentSel = N[ U_incl( D_incl - B_incl ) ]
     using OO_DATA_lowpt05_eta1p6_withPileupFilter_noCentSel_n{1,2}_projected.root
     and single-bin pure-signal OOMC response MC_responses_signal_noCentSel/.

  2. Post-Unfolding Unnormalized-Count Merge (Sum after 4-centrality unfolding):
       q_postSum = N[ sum_{c=0..3} U_c( D_c - B_c ) / dr_w ]
     isolating pure unfolding-operator non-linearity (1 inclusive response vs 4 split responses).

  3. Post-Unfolding Jet-Weighted Normalized Merge:
       q_jetWeighted = sum_{c=0..3} w_jet(c, jb) * q_c
     weighting each self-normalized centrality shape by its measured inclusiveJet fraction.

  4. Post-Unfolding Naive Equal-Weight Average of Normalized Shapes:
       q_naiveAvg = (1/4) * sum_{c=0..3} q_c
     showing the large distortion from weighting peripheral bins equally with 0-30%.

Outputs (PNG ONLY):
  - projected/unfolded_DATA_noCentSel_comparison/noCentSel_vs_merged_bundle.npz
  - projected/unfolded_DATA_noCentSel_comparison/noCentSel_vs_merged_summary.json
  - figures/unfolding/noCentSel_vs_mergedCentralities/Fig{1..4}_*.png
  - Copies all 4 PNGs into ARTIFACT_DIR for embedding.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot

PR7_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws")
REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
ARTIFACT_DIR = Path("/afs/cern.ch/user/j/jvelazqu/.gemini/antigravity/brain/302b69d3-f1c3-4496-9226-02c0d3f785db")

sys.path.insert(0, str(PR7_WS / "plotting"))
import buildMethodologyFixedUnfoldingCache as pr7  # noqa: E402

PROJ_DATA_DIR = REPO / "projected" / "DATA"
SIG_MC_SPLIT_DIR = REPO / "projected" / "MC_responses_signal"
SIG_MC_1BIN_DIR = REPO / "projected" / "MC_responses_signal_noCentSel"
LEGACY_MC_DIR = REPO / "projected" / "MC_responses"
UNF_OUT_DIR = REPO / "projected" / "unfolded_DATA_noCentSel_comparison"
FIG_OUT_DIR = REPO / "figures" / "unfolding" / "noCentSel_vs_mergedCentralities"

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
DR_CENT = np.sqrt(DELTA_R_EDGES[:-1] * np.maximum(DELTA_R_EDGES[1:], 1e-6))
DR_CENT[0] = 0.5 * DELTA_R_EDGES[1]

OO_SPLIT_CENTRALITIES = [
    ("C0-30", "0–30%", 0, "native", "C0"),
    ("C30-50", "30–50%", 1, "native", "C1"),
    ("C50-90", "50–90%", 2, "native", "C2"),
    ("C90-100", "90–100%", 3, "surrogate_c4", "C4"),
]

JBIN_LABELS = {
    3: r"$p_{\mathrm{T}}^{\mathrm{jet}} \in [30, 40]\;\mathrm{GeV}$",
    4: r"$p_{\mathrm{T}}^{\mathrm{jet}} \in [40, 60]\;\mathrm{GeV}$",
    5: r"$p_{\mathrm{T}}^{\mathrm{jet}} \in [60, 80]\;\mathrm{GeV}$",
    6: r"$p_{\mathrm{T}}^{\mathrm{jet}} \in [80, 100]\;\mathrm{GeV}$",
    7: r"$p_{\mathrm{T}}^{\mathrm{jet}} \in [100, 200]\;\mathrm{GeV}$",
}
JBIN_SHORT = {3: "30-40", 4: "40-60", 5: "60-80", 6: "80-100", 7: "100-200"}


def upload_atomic(local_path: Path, dst_path: Path) -> None:
    dst_path.parent.mkdir(parents=True, exist_ok=True)
    with local_path.open("rb") as fsrc, dst_path.open("wb") as fdst:
        shutil.copyfileobj(fsrc, fdst, length=8 * 1024 * 1024)
        fdst.flush()
        os.fsync(fdst.fileno())


def save_png(fig: plt.Figure, name: str) -> Path:
    out_p = FIG_OUT_DIR / name
    art_p = ARTIFACT_DIR / name
    out_p.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(suffix=".png", delete=False) as tf:
        tmp_p = Path(tf.name)
    try:
        fig.savefig(tmp_p, dpi=200, bbox_inches="tight")
        upload_atomic(tmp_p, out_p)
        shutil.copy2(tmp_p, art_p)
    finally:
        tmp_p.unlink(missing_ok=True)
    plt.close(fig)
    print(f"[plot] Saved {out_p} & artifact copy", flush=True)
    return out_p


def unfold_channel_with_systematics(
    dch: dict,
    Ad_dm: np.ndarray,
    Adv_dm: np.ndarray,
    T2_dm: np.ndarray,
    T2v_dm: np.ndarray,
    Ad_py: np.ndarray,
    T2_py: np.ndarray,
    seed: int,
) -> dict:
    u2_nom, cov_u_nom, _ = pr7.compute_unfolded_jacobian_and_cov(
        Ad_dm, T2_dm, dch["s_reco2_counts"], dch["cov_pre"], DR_W, n_iter=5, jbins=pr7.ANALYSIS_JBINS
    )
    u2_n4 = pr7.bayes_unfold_diag(Ad_dm, T2_dm, dch["s_reco2_counts"], n_iter=4)
    u2_n6 = pr7.bayes_unfold_diag(Ad_dm, T2_dm, dch["s_reco2_counts"], n_iter=6)
    u2_py = pr7.bayes_unfold_diag(Ad_py, T2_py, dch["s_reco2_counts"], n_iter=5)
    q_mc_reps, _ = pr7.run_mc_replicas_and_coupled_refold_cov(
        Ad_dm, Adv_dm, T2_dm, T2v_dm, dch["s_reco2_counts"], DR_W,
        n_rep=120, n_iter=5, seed=seed,
    )
    res = {"u2_nom": u2_nom, "cov_u_nom": cov_u_nom, "u2_n4": u2_n4, "u2_n6": u2_n6, "u2_py": u2_py}
    for jb in pr7.REPORTED_JBINS:
        q_nom, cov_q, area = pr7.normalize_on_win(u2_nom[jb] / DR_W, cov_u_nom[jb], DR_W)
        q_stat = np.sqrt(np.maximum(0.0, np.diag(cov_q)))
        q_n4, _, _ = pr7.normalize_on_win(u2_n4[jb] / DR_W, None, DR_W)
        q_n6, _, _ = pr7.normalize_on_win(u2_n6[jb] / DR_W, None, DR_W)
        q_py, _, _ = pr7.normalize_on_win(u2_py[jb] / DR_W, None, DR_W)
        s_iter = np.maximum(np.abs(q_n4 - q_nom), np.abs(q_n6 - q_nom))
        s_prior = np.abs(q_py - q_nom)
        s_mc = np.std(q_mc_reps[jb], axis=0, ddof=1)
        s_tot = np.sqrt(s_iter ** 2 + s_prior ** 2 + s_mc ** 2)
        res[jb] = {
            "q": q_nom,
            "cov_q": cov_q,
            "stat": q_stat,
            "syst": s_tot,
            "area": area,
        }
    return res


def ratio_and_unc(q_num, stat_num, syst_num, q_den, stat_den, syst_den):
    den_safe = np.maximum(q_den, 1e-30)
    r = q_num / den_safe
    r_stat = r * np.hypot(stat_num / np.maximum(q_num, 1e-30), stat_den / den_safe)
    r_syst = r * np.hypot(syst_num / np.maximum(q_num, 1e-30), syst_den / den_safe)
    return r, r_stat, r_syst


def main() -> int:
    t0 = time.monotonic()
    UNF_OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_OUT_DIR.mkdir(parents=True, exist_ok=True)

    mc_summary = json.loads((SIG_MC_1BIN_DIR / "inclusive_OOMC_signal_response_summary.json").read_text())
    jet_fracs_eta1p6 = mc_summary["oo_centrality_jet_fractions_eta1p6"]

    # Map jet bin index jb -> [w_C0, w_C1, w_C2, w_C3] summing to 1.0
    jet_weights_by_jb = {}
    for jb, jstr in JBIN_SHORT.items():
        pct = jet_fracs_eta1p6[f"{jstr} GeV"]["fractions_pct"]
        arr = np.array([pct["0-30%"], pct["30-50%"], pct["50-90%"], pct["90-100%"]], dtype=float)
        jet_weights_by_jb[jb] = arr / np.sum(arr)

    # Evaluate tracks T0 (0.5 GeV), T1 (1.0 GeV), T3 (2.0 GeV) across n=1, 2
    eval_tracks = [(0, 0.5, "T0p5"), (1, 1.0, "T1p0"), (3, 2.0, "T2p0")]

    store = {}
    npz_out = {"dr_edges": DELTA_R_EDGES, "dr_cent": DR_CENT}
    summary_metrics = {}

    for power in (1, 2):
        u_oo_1bin = uproot.open(PROJ_DATA_DIR / f"OO_DATA_lowpt05_eta1p6_withPileupFilter_noCentSel_n{power}_projected.root")
        u_oo_4bin = uproot.open(PROJ_DATA_DIR / f"OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n{power}_projected.root")
        u_pp = uproot.open(PROJ_DATA_DIR / f"pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n{power}_projected.root")

        mc_oo_1bin_dm = uproot.open(SIG_MC_1BIN_DIR / f"OO_lowpt_wgen_dataMatched_n{power}.root")
        mc_oo_1bin_py = uproot.open(SIG_MC_1BIN_DIR / f"OO_lowpt_wgen_pythiaPrior_n{power}.root")
        mc_oo_4bin_dm = uproot.open(SIG_MC_SPLIT_DIR / f"OO_lowpt_wgen_dataMatched_n{power}.root")
        mc_oo_4bin_py = uproot.open(SIG_MC_SPLIT_DIR / f"OO_lowpt_wgen_pythiaPrior_n{power}.root")
        mc_oo_leg_dm = uproot.open(LEGACY_MC_DIR / f"OO_lowpt_wgen_dataMatched_n{power}.root")
        mc_oo_leg_py = uproot.open(LEGACY_MC_DIR / f"OO_lowpt_wgen_pythiaPrior_n{power}.root")
        mc_pp_dm = uproot.open(SIG_MC_SPLIT_DIR / f"pp_lowpt_wgen_dataMatched_n{power}.root")
        mc_pp_py = uproot.open(SIG_MC_SPLIT_DIR / f"pp_lowpt_wgen_pythiaPrior_n{power}.root")

        for t_idx, pt_thr, t_tag in eval_tracks:
            print(f"[unfold] Processing n={power}, {t_tag} (pT_trk >= {pt_thr} GeV)...", flush=True)
            # 1. ppRef denominator
            Ad_pp_dm, Adv_pp_dm, T2_pp_dm, T2v_pp_dm, _ = pr7.extract_diag_mc(mc_pp_dm, f"C0T{t_idx}")
            Ad_pp_py, Adv_pp_py, T2_pp_py, T2v_pp_py, _ = pr7.extract_diag_mc(mc_pp_py, f"C0T{t_idx}")
            Ad_p_dm, Adv_p_dm, T2_p_dm, T2v_p_dm = pr7.construct_pure_signal_response(
                False, "NATIVE_VACUUM_PP_MC", Ad_pp_dm, Adv_pp_dm, T2_pp_dm, T2v_pp_dm,
                Ad_pp_dm, Adv_pp_dm, T2_pp_dm, T2v_pp_dm,
            )
            Ad_p_py, Adv_p_py, T2_p_py, T2v_p_py = pr7.construct_pure_signal_response(
                False, "NATIVE_VACUUM_PP_MC", Ad_pp_py, Adv_pp_py, T2_pp_py, T2v_pp_py,
                Ad_pp_py, Adv_pp_py, T2_pp_py, T2v_pp_py,
            )
            dch_pp = pr7.load_data_channel(u_pp, 0, t_idx, DR_W)
            res_pp = unfold_channel_with_systematics(
                dch_pp, Ad_p_dm, Adv_p_dm, T2_p_dm, T2v_p_dm, Ad_p_py, T2_p_py,
                seed=51000 + 100 * power + t_idx,
            )

            # 2. OO True 1-Bin No Centrality Selection (C0)
            Ad_i_dm, Adv_i_dm, T2_i_dm, T2v_i_dm, _ = pr7.extract_diag_mc(mc_oo_1bin_dm, f"C0T{t_idx}")
            Ad_i_py, Adv_i_py, T2_i_py, T2v_i_py, _ = pr7.extract_diag_mc(mc_oo_1bin_py, f"C0T{t_idx}")
            Ad_i_dm, Adv_i_dm, T2_i_dm, T2v_i_dm = pr7.construct_pure_signal_response(
                True, "NATIVE_SUBEVENT0_MC", Ad_i_dm, Adv_i_dm, T2_i_dm, T2v_i_dm,
                Ad_p_dm, Adv_p_dm, T2_p_dm, T2v_p_dm,
            )
            Ad_i_py, _, T2_i_py, _ = pr7.construct_pure_signal_response(
                True, "NATIVE_SUBEVENT0_MC", Ad_i_py, Adv_i_py, T2_i_py, T2v_i_py,
                Ad_p_py, Adv_p_py, T2_p_py, T2v_p_py,
            )
            dch_oo_1bin = pr7.load_data_channel(u_oo_1bin, 0, t_idx, DR_W)
            res_oo_1bin = unfold_channel_with_systematics(
                dch_oo_1bin, Ad_i_dm, Adv_i_dm, T2_i_dm, T2v_i_dm, Ad_i_py, T2_i_py,
                seed=52000 + 100 * power + t_idx,
            )

            # 3. OO 4 Separate Centralities -> Post-Unfolding Merges
            res_per_c = []
            for ctag, _, c_idx, mkind, mctag in OO_SPLIT_CENTRALITIES:
                if mkind == "native":
                    fdm, fpy, rmode = mc_oo_4bin_dm, mc_oo_4bin_py, "NATIVE_SUBEVENT0_MC"
                else:
                    fdm, fpy, rmode = mc_oo_leg_dm, mc_oo_leg_py, "COLLINEAR_ANCHORED_SURROGATE_FROM_INCLUSIVE_SUBEVENT2_MC"
                Adc_dm, Advc_dm, T2c_dm, T2vc_dm, _ = pr7.extract_diag_mc(fdm, f"{mctag}T{t_idx}")
                Adc_py, Advc_py, T2c_py, T2vc_py, _ = pr7.extract_diag_mc(fpy, f"{mctag}T{t_idx}")
                Adc_dm, Advc_dm, T2c_dm, T2vc_dm = pr7.construct_pure_signal_response(
                    True, rmode, Adc_dm, Advc_dm, T2c_dm, T2vc_dm, Ad_p_dm, Adv_p_dm, T2_p_dm, T2v_p_dm
                )
                Adc_py, _, T2c_py, _ = pr7.construct_pure_signal_response(
                    True, rmode, Adc_py, Advc_py, T2c_py, T2vc_py, Ad_p_py, Adv_p_py, T2_p_py, T2v_p_py
                )
                dch_c = pr7.load_data_channel(u_oo_4bin, c_idx, t_idx, DR_W)
                res_c = unfold_channel_with_systematics(
                    dch_c, Adc_dm, Advc_dm, T2c_dm, T2vc_dm, Adc_py, T2c_py,
                    seed=53000 + 100 * power + 10 * t_idx + c_idx,
                )
                res_per_c.append(res_c)

            skey = f"n{power}_{t_tag}"
            summary_metrics[skey] = {}
            store[skey] = {}

            for jb in pr7.REPORTED_JBINS:
                # (a) True 1-bin noCentSel
                q_inc = res_oo_1bin[jb]["q"]
                st_inc = res_oo_1bin[jb]["stat"]
                sy_inc = res_oo_1bin[jb]["syst"]

                # (b) Post-unfolding unnormalized count sum across C0..C3
                u_sum_nom = sum(rc["u2_nom"][jb] for rc in res_per_c)
                cov_u_sum = sum(rc["cov_u_nom"][jb] for rc in res_per_c)
                q_post_sum, cov_q_psum, _ = pr7.normalize_on_win(u_sum_nom / DR_W, cov_u_sum, DR_W)
                st_post_sum = np.sqrt(np.maximum(0.0, np.diag(cov_q_psum)))
                q_ps_n4, _, _ = pr7.normalize_on_win(sum(rc["u2_n4"][jb] for rc in res_per_c) / DR_W, None, DR_W)
                q_ps_n6, _, _ = pr7.normalize_on_win(sum(rc["u2_n6"][jb] for rc in res_per_c) / DR_W, None, DR_W)
                q_ps_py, _, _ = pr7.normalize_on_win(sum(rc["u2_py"][jb] for rc in res_per_c) / DR_W, None, DR_W)
                sy_post_sum = np.hypot(
                    np.maximum(np.abs(q_ps_n4 - q_post_sum), np.abs(q_ps_n6 - q_post_sum)),
                    np.abs(q_ps_py - q_post_sum),
                )

                # (c) Post-unfolding jet-count-weighted average of normalized shapes
                w_c = jet_weights_by_jb[jb]
                q_jwt = sum(w_c[c] * res_per_c[c][jb]["q"] for c in range(4))
                st_jwt = np.sqrt(sum((w_c[c] * res_per_c[c][jb]["stat"]) ** 2 for c in range(4)))
                sy_jwt = np.sqrt(sum((w_c[c] * res_per_c[c][jb]["syst"]) ** 2 for c in range(4)))

                # (d) Post-unfolding naive equal-weight (1/4 each) average of normalized shapes
                q_naive = 0.25 * sum(res_per_c[c][jb]["q"] for c in range(4))
                st_naive = 0.25 * np.sqrt(sum(res_per_c[c][jb]["stat"] ** 2 for c in range(4)))

                # (e) Central 0-30% and ppRef references
                q_c030 = res_per_c[0][jb]["q"]
                st_c030 = res_per_c[0][jb]["stat"]
                sy_c030 = res_per_c[0][jb]["syst"]

                q_pp = res_pp[jb]["q"]
                st_pp = res_pp[jb]["stat"]
                sy_pp = res_pp[jb]["syst"]

                store[skey][jb] = {
                    "inc": (q_inc, st_inc, sy_inc),
                    "post_sum": (q_post_sum, st_post_sum, sy_post_sum),
                    "jet_wt": (q_jwt, st_jwt, sy_jwt),
                    "naive_avg": (q_naive, st_naive, np.zeros_like(q_naive)),
                    "c030": (q_c030, st_c030, sy_c030),
                    "pp": (q_pp, st_pp, sy_pp),
                }
                for mname, tup in store[skey][jb].items():
                    npz_out[f"{skey}__J{jb}__{mname}__q"] = tup[0]
                    npz_out[f"{skey}__J{jb}__{mname}__stat"] = tup[1]
                    npz_out[f"{skey}__J{jb}__{mname}__syst"] = tup[2]

                def rms_pct(q_alt):
                    rel = 100.0 * (q_alt - q_inc) / np.maximum(q_inc, 1e-30)
                    return round(float(np.sqrt(np.mean(rel[pr7.WIN] ** 2))), 4), round(float(np.max(np.abs(rel[pr7.WIN]))), 4)

                rms_psum, max_psum = rms_pct(q_post_sum)
                rms_jwt, max_jwt = rms_pct(q_jwt)
                rms_naive, max_naive = rms_pct(q_naive)
                r_inc_pp, _, _ = ratio_and_unc(q_inc, st_inc, sy_inc, q_pp, st_pp, sy_pp)
                r_c030_pp, _, _ = ratio_and_unc(q_c030, st_c030, sy_c030, q_pp, st_pp, sy_pp)
                summary_metrics[skey][f"J{jb}_{JBIN_SHORT[jb]}GeV"] = {
                    "postSum_vs_noCentSel_rms_pct": rms_psum,
                    "postSum_vs_noCentSel_max_pct": max_psum,
                    "jetWeightedNorm_vs_noCentSel_rms_pct": rms_jwt,
                    "jetWeightedNorm_vs_noCentSel_max_pct": max_jwt,
                    "naiveEqualAvg_vs_noCentSel_rms_pct": rms_naive,
                    "naiveEqualAvg_vs_noCentSel_max_pct": max_naive,
                    "OO_noCentSel_over_pp_wide_mean": round(float(np.mean(r_inc_pp[pr7.REG_WID])), 4),
                    "OO_0to30_over_pp_wide_mean": round(float(np.mean(r_c030_pp[pr7.REG_WID])), 4),
                }

    # Save NPZ and JSON summary
    npz_path = UNF_OUT_DIR / "noCentSel_vs_merged_bundle.npz"
    json_path = UNF_OUT_DIR / "noCentSel_vs_merged_summary.json"
    with tempfile.NamedTemporaryFile(suffix=".npz", delete=False) as tf:
        tmp_npz = Path(tf.name)
    try:
        np.savez_compressed(tmp_npz, **npz_out)
        upload_atomic(tmp_npz, npz_path)
    finally:
        tmp_npz.unlink(missing_ok=True)
    json_path.write_text(json.dumps({"jet_fractions_eta1p6": jet_fracs_eta1p6, "metrics": summary_metrics}, indent=2) + "\n")

    # =========================================================================
    # Plot 1: OO Unfolded EEC Spectra — NoCentSel (1-bin) vs Merged Centralities (n=1, T1p0)
    # =========================================================================
    w_sl = pr7.WIN
    x = DR_CENT[w_sl]
    xlo, xhi = DELTA_R_EDGES[:-1][w_sl], DELTA_R_EDGES[1:][w_sl]

    fig, axes = plt.subplots(2, 5, figsize=(21, 7.2), sharex=True, gridspec_kw={"height_ratios": [2.2, 1.15], "hspace": 0.07, "wspace": 0.14})
    skey = "n1_T1p0"
    for col, jb in enumerate(pr7.REPORTED_JBINS):
        ax_top, ax_bot = axes[0, col], axes[1, col]
        d = store[skey][jb]
        q_inc, st_inc, sy_inc = [a[w_sl] for a in d["inc"]]
        q_ps, st_ps, _ = [a[w_sl] for a in d["post_sum"]]
        q_jw, _, _ = [a[w_sl] for a in d["jet_wt"]]
        q_nv, _, _ = [a[w_sl] for a in d["naive_avg"]]

        for i in range(len(x)):
            ax_top.fill_between([xlo[i], xhi[i]], q_inc[i] - sy_inc[i], q_inc[i] + sy_inc[i], color="#1f77b4", alpha=0.22, linewidth=0)
        ax_top.errorbar(x, q_inc, yerr=st_inc, fmt="o", ms=4.8, color="#0b559f", label="OO No Cent. Selection (1-bin Unf.)" if col == 0 else None, zorder=5)
        ax_top.errorbar(x * 1.015, q_ps, yerr=st_ps, fmt="s", ms=4.2, mfc="none", mec="#d62728", color="#d62728", label="Post-Unf. Count Sum (C0..C3)" if col == 0 else None, zorder=4)
        ax_top.plot(x, q_jw, "--", lw=1.6, color="#2ca02c", label="Post-Unf. Jet-Weighted Norm." if col == 0 else None, zorder=3)
        ax_top.plot(x, q_nv, ":", lw=2.0, color="#9467bd", label="Naive Equal-Weight Avg. (1/4 each)" if col == 0 else None, zorder=2)

        ax_top.set_xscale("log")
        ax_top.set_yscale("log")
        ax_top.set_ylim(0.35, 16.0)
        ax_top.set_title(JBIN_LABELS[jb], fontsize=11.5, fontweight="bold")
        ax_top.grid(True, which="major", alpha=0.22)
        if col == 0:
            ax_top.set_ylabel(r"$\frac{1}{\mathrm{EEC}}\,\frac{\mathrm{dEEC}}{\mathrm{d}\Delta r}$", fontsize=13)

        # Bottom panel: % difference relative to True 1-Bin NoCentSel
        d_ps_pct = 100.0 * (q_ps - q_inc) / q_inc
        d_jw_pct = 100.0 * (q_jw - q_inc) / q_inc
        d_nv_pct = 100.0 * (q_nv - q_inc) / q_inc
        st_inc_pct = 100.0 * st_inc / q_inc

        ax_bot.axhline(0.0, color="black", ls="--", lw=1.0)
        ax_bot.fill_between(x, -st_inc_pct, st_inc_pct, color="#1f77b4", alpha=0.18, label="1-bin Stat. Unc." if col == 0 else None)
        ax_bot.plot(x, d_ps_pct, "s-", ms=3.6, lw=1.3, color="#d62728")
        ax_bot.plot(x, d_jw_pct, "--", lw=1.5, color="#2ca02c")
        ax_bot.plot(x, d_nv_pct, ":", lw=2.0, color="#9467bd")
        ax_bot.set_ylim(-9.5, 9.5)
        ax_bot.grid(True, which="major", alpha=0.22)
        ax_bot.set_xlabel(r"$\Delta r$", fontsize=12)
        if col == 0:
            ax_bot.set_ylabel("Diff vs 1-bin (%)", fontsize=11)
        mrec = summary_metrics[skey][f"J{jb}_{JBIN_SHORT[jb]}GeV"]
        ax_bot.text(
            0.04, 0.80,
            f"RMS(CountSum) = {mrec['postSum_vs_noCentSel_rms_pct']:.2f}%\n"
            f"RMS(NaiveAvg) = {mrec['naiveEqualAvg_vs_noCentSel_rms_pct']:.2f}%",
            transform=ax_bot.transAxes, fontsize=8.6,
            bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.82),
        )

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False, fontsize=11, bbox_to_anchor=(0.5, 1.02))
    fig.suptitle(
        r"OO 2025 Unfolded EEC ($|\eta_{\mathrm{jet}}| < 1.6,\; n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} \geq 1.0\;\mathrm{GeV}$, With PileupFilter): "
        "No Centrality Selection (1-bin) vs. Post-Unfolding Centrality Merging",
        fontsize=12.5, fontweight="bold", y=1.06,
    )
    save_png(fig, "Fig1_OO_Unfolded_EEC_NoCentSel_vs_MergedCentralities_eta1p6_n1_T1p0.png")

    # =========================================================================
    # Plot 2: OO / ppRef Unfolded Ratio — NoCentSel (1-bin) vs Merged Centralities + OO 0-30%/pp (n=1, T1p0)
    # =========================================================================
    fig, axes = plt.subplots(2, 5, figsize=(21, 7.2), sharex=True, gridspec_kw={"height_ratios": [2.2, 1.15], "hspace": 0.07, "wspace": 0.14})
    for col, jb in enumerate(pr7.REPORTED_JBINS):
        ax_top, ax_bot = axes[0, col], axes[1, col]
        d = store[skey][jb]
        q_pp, st_pp, sy_pp = d["pp"]
        r_inc, rst_inc, rsy_inc = ratio_and_unc(*d["inc"], q_pp, st_pp, sy_pp)
        r_ps, rst_ps, _ = ratio_and_unc(*d["post_sum"], q_pp, st_pp, sy_pp)
        r_jw, _, _ = ratio_and_unc(*d["jet_wt"], q_pp, st_pp, sy_pp)
        r_nv, _, _ = ratio_and_unc(*d["naive_avg"], q_pp, st_pp, sy_pp)
        r_c0, _, _ = ratio_and_unc(*d["c030"], q_pp, st_pp, sy_pp)

        ax_top.axhline(1.0, color="black", ls="--", lw=1.0)
        for i, idx in enumerate(range(w_sl.start, w_sl.stop)):
            ax_top.fill_between([xlo[i], xhi[i]], r_inc[idx] - rsy_inc[idx], r_inc[idx] + rsy_inc[idx], color="#1f77b4", alpha=0.22, linewidth=0)
        ax_top.errorbar(x, r_inc[w_sl], yerr=rst_inc[w_sl], fmt="o", ms=4.8, color="#0b559f", label="OO (No Cent. Sel. 1-bin) / ppRef" if col == 0 else None, zorder=5)
        ax_top.errorbar(x * 1.015, r_ps[w_sl], yerr=rst_ps[w_sl], fmt="s", ms=4.2, mfc="none", mec="#d62728", color="#d62728", label="OO (Post-Unf. Count Sum) / ppRef" if col == 0 else None, zorder=4)
        ax_top.plot(x, r_jw[w_sl], "--", lw=1.6, color="#2ca02c", label="OO (Jet-Weighted Norm.) / ppRef" if col == 0 else None, zorder=3)
        ax_top.plot(x, r_nv[w_sl], ":", lw=2.1, color="#9467bd", label="OO (Naive 4-Bin Avg.) / ppRef" if col == 0 else None, zorder=2)
        ax_top.plot(x, r_c0[w_sl], "-.", lw=1.4, color="#ff7f0e", alpha=0.85, label="OO 0–30% / ppRef (74% of jets)" if col == 0 else None, zorder=2)

        ax_top.set_xscale("log")
        ax_top.set_ylim(0.76, 1.34)
        ax_top.set_title(JBIN_LABELS[jb], fontsize=11.5, fontweight="bold")
        ax_top.grid(True, which="major", alpha=0.22)
        if col == 0:
            ax_top.set_ylabel("Unfolded OO / ppRef", fontsize=12.5)

        ax_bot.axhline(0.0, color="black", ls="--", lw=1.0)
        dr_ps = 100.0 * (r_ps[w_sl] - r_inc[w_sl]) / r_inc[w_sl]
        dr_jw = 100.0 * (r_jw[w_sl] - r_inc[w_sl]) / r_inc[w_sl]
        dr_nv = 100.0 * (r_nv[w_sl] - r_inc[w_sl]) / r_inc[w_sl]
        ax_bot.fill_between(x, -100.0 * rst_inc[w_sl] / r_inc[w_sl], 100.0 * rst_inc[w_sl] / r_inc[w_sl], color="#1f77b4", alpha=0.16)
        ax_bot.plot(x, dr_ps, "s-", ms=3.5, lw=1.3, color="#d62728")
        ax_bot.plot(x, dr_jw, "--", lw=1.5, color="#2ca02c")
        ax_bot.plot(x, dr_nv, ":", lw=2.0, color="#9467bd")
        ax_bot.set_ylim(-9.5, 9.5)
        ax_bot.grid(True, which="major", alpha=0.22)
        ax_bot.set_xlabel(r"$\Delta r$", fontsize=12)
        if col == 0:
            ax_bot.set_ylabel("Ratio Shift (%)", fontsize=11)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=5, frameon=False, fontsize=10.5, bbox_to_anchor=(0.5, 1.02))
    fig.suptitle(
        r"Unfolded OO / ppRef Ratio ($|\eta_{\mathrm{jet}}| < 1.6,\; n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} \geq 1.0\;\mathrm{GeV}$, ppRef ZeroBias0..16 71% = 8.04B ev.): "
        "No Centrality Selection vs. Merged Centralities",
        fontsize=12.2, fontweight="bold", y=1.06,
    )
    save_png(fig, "Fig2_OO_over_pp_Ratio_NoCentSel_vs_MergedCentralities_eta1p6_n1_T1p0.png")

    # =========================================================================
    # Plot 3: Low Track Threshold (n=1, pT_trk >= 0.5 GeV) & E^2 Weighting (n=2, pT_trk >= 1.0 GeV) OO/pp
    # =========================================================================
    fig, axes = plt.subplots(2, 5, figsize=(21, 7.6), sharex=True, gridspec_kw={"hspace": 0.16, "wspace": 0.14})
    row_configs = [
        ("n1_T0p5", r"$n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} \geq 0.5\;\mathrm{GeV}$", (0.76, 1.42)),
        ("n2_T1p0", r"$n=2,\; p_{\mathrm{T}}^{\mathrm{trk}} \geq 1.0\;\mathrm{GeV}$", (0.70, 1.38)),
    ]
    for row_idx, (rk, rlabel, ylim) in enumerate(row_configs):
        for col, jb in enumerate(pr7.REPORTED_JBINS):
            ax = axes[row_idx, col]
            d = store[rk][jb]
            q_pp, st_pp, sy_pp = d["pp"]
            r_inc, rst_inc, rsy_inc = ratio_and_unc(*d["inc"], q_pp, st_pp, sy_pp)
            r_ps, rst_ps, _ = ratio_and_unc(*d["post_sum"], q_pp, st_pp, sy_pp)
            r_nv, _, _ = ratio_and_unc(*d["naive_avg"], q_pp, st_pp, sy_pp)
            r_c0, _, _ = ratio_and_unc(*d["c030"], q_pp, st_pp, sy_pp)

            ax.axhline(1.0, color="black", ls="--", lw=1.0)
            for i, idx in enumerate(range(w_sl.start, w_sl.stop)):
                ax.fill_between([xlo[i], xhi[i]], r_inc[idx] - rsy_inc[idx], r_inc[idx] + rsy_inc[idx], color="#1f77b4", alpha=0.22, linewidth=0)
            ax.errorbar(x, r_inc[w_sl], yerr=rst_inc[w_sl], fmt="o", ms=4.5, color="#0b559f", label="OO (No Cent. Sel. 1-bin) / ppRef" if (row_idx == 0 and col == 0) else None)
            ax.errorbar(x * 1.015, r_ps[w_sl], yerr=rst_ps[w_sl], fmt="s", ms=4.0, mfc="none", mec="#d62728", color="#d62728", label="OO (Post-Unf. Count Sum) / ppRef" if (row_idx == 0 and col == 0) else None)
            ax.plot(x, r_nv[w_sl], ":", lw=2.1, color="#9467bd", label="OO (Naive 4-Bin Avg.) / ppRef" if (row_idx == 0 and col == 0) else None)
            ax.plot(x, r_c0[w_sl], "-.", lw=1.4, color="#ff7f0e", label="OO 0–30% / ppRef" if (row_idx == 0 and col == 0) else None)
            ax.set_xscale("log")
            ax.set_ylim(*ylim)
            ax.grid(True, which="major", alpha=0.22)
            if row_idx == 0:
                ax.set_title(JBIN_LABELS[jb], fontsize=11.5, fontweight="bold")
            if row_idx == 1:
                ax.set_xlabel(r"$\Delta r$", fontsize=12)
            if col == 0:
                ax.set_ylabel(f"OO / ppRef\n({rlabel})", fontsize=11)
            mrec = summary_metrics[rk][f"J{jb}_{JBIN_SHORT[jb]}GeV"]
            ax.text(
                0.04, 0.82,
                f"RMS Δ(CountSum)={mrec['postSum_vs_noCentSel_rms_pct']:.2f}%\n"
                f"RMS Δ(NaiveAvg)={mrec['naiveEqualAvg_vs_noCentSel_rms_pct']:.2f}%",
                transform=ax.transAxes, fontsize=8.4,
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.82),
            )

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False, fontsize=11, bbox_to_anchor=(0.5, 1.02))
    fig.suptitle(
        r"Unfolded OO / ppRef Across Low Track-$p_{\mathrm{T}}$ ($0.5\;\mathrm{GeV}$) and $E^2$-Weighting ($n=2$, $|\eta_{\mathrm{jet}}| < 1.6$): "
        "No Centrality Selection vs. Merged Centralities",
        fontsize=12.3, fontweight="bold", y=1.06,
    )
    save_png(fig, "Fig3_OO_over_pp_Ratio_NoCentSel_vs_MergedCentralities_eta1p6_n1_T0p5_and_n2_T1p0.png")

    # =========================================================================
    # Plot 4: Diagnostic Summary — OO Centrality Jet Fractions & Pre- vs Post-Unfolding RMS Shifts
    # =========================================================================
    fig, (axL, axR) = plt.subplots(1, 2, figsize=(15.5, 5.6), gridspec_kw={"wspace": 0.24})

    jkeys = ["20-30 GeV", "30-40 GeV", "40-60 GeV", "60-80 GeV", "80-100 GeV", "100-200 GeV"]
    xpos = np.arange(len(jkeys))
    c_names = ["0-30%", "30-50%", "50-90%", "90-100%"]
    c_colors = ["#0b559f", "#2ca02c", "#ff7f0e", "#d62728"]
    bottom = np.zeros(len(jkeys))
    for cname, col_c in zip(c_names, c_colors):
        vals = np.array([jet_fracs_eta1p6[jk]["fractions_pct"][cname] for jk in jkeys])
        axL.bar(xpos, vals, bottom=bottom, width=0.58, color=col_c, alpha=0.88, label=f"OO {cname}")
        bottom += vals
    axL.set_xticks(xpos)
    axL.set_xticklabels([jk.replace(" GeV", "") for jk in jkeys], fontsize=10.5)
    axL.set_xlabel(r"$p_{\mathrm{T}}^{\mathrm{jet}}$ Bin [GeV]", fontsize=11.5)
    axL.set_ylabel("Share of All Inclusive OO Jets (%)", fontsize=11.5)
    axL.set_ylim(0, 108)
    axL.set_title(r"Measured OO 2025 Jet Yield Share by Centrality ($|\eta_{\mathrm{jet}}| < 1.6$)", fontsize=12, fontweight="bold")
    axL.legend(loc="upper right", ncol=2, fontsize=9.8, frameon=True)
    axL.grid(True, axis="y", alpha=0.25)
    axL.text(
        0.03, 0.06,
        "0–30% contains 73.0–76.3% of all OO jets\n90–100% contains only 0.056–0.082% of OO jets\n(0 events outside hiBin 0..199 out of 8.03B events)",
        transform=axL.transAxes, fontsize=9.5,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#cccccc", alpha=0.92),
    )

    rep_x = np.arange(len(pr7.REPORTED_JBINS))
    rep_lbls = [JBIN_SHORT[jb] for jb in pr7.REPORTED_JBINS]
    for sk, lbl, mk, col_s in [
        ("n1_T0p5", r"Post-Unf. Count Sum ($n=1, p_{\mathrm{T}}\geq 0.5$)", "o-", "#d62728"),
        ("n1_T1p0", r"Post-Unf. Count Sum ($n=1, p_{\mathrm{T}}\geq 1.0$)", "s-", "#e377c2"),
        ("n2_T1p0", r"Post-Unf. Count Sum ($n=2, p_{\mathrm{T}}\geq 1.0$)", "^-", "#8c564b"),
    ]:
        ys = [summary_metrics[sk][f"J{jb}_{JBIN_SHORT[jb]}GeV"]["postSum_vs_noCentSel_rms_pct"] for jb in pr7.REPORTED_JBINS]
        axR.plot(rep_x, ys, mk, lw=1.8, ms=6, color=col_s, label=lbl)

    for sk, lbl, mk, col_s in [
        ("n1_T0p5", r"Naive 4-Bin Norm. Avg. ($n=1, p_{\mathrm{T}}\geq 0.5$)", "o--", "#9467bd"),
        ("n1_T1p0", r"Naive 4-Bin Norm. Avg. ($n=1, p_{\mathrm{T}}\geq 1.0$)", "s--", "#17becf"),
        ("n2_T1p0", r"Naive 4-Bin Norm. Avg. ($n=2, p_{\mathrm{T}}\geq 1.0$)", "^--", "#7f7f7f"),
    ]:
        ys = [summary_metrics[sk][f"J{jb}_{JBIN_SHORT[jb]}GeV"]["naiveEqualAvg_vs_noCentSel_rms_pct"] for jb in pr7.REPORTED_JBINS]
        axR.plot(rep_x, ys, mk, lw=1.8, ms=6, color=col_s, label=lbl)

    axR.set_yscale("log")
    axR.set_xticks(rep_x)
    axR.set_xticklabels(rep_lbls, fontsize=10.5)
    axR.set_xlabel(r"$p_{\mathrm{T}}^{\mathrm{jet}}$ Bin [GeV]", fontsize=11.5)
    axR.set_ylabel("RMS Difference vs. True 1-Bin NoCentSel (%)", fontsize=11.5)
    axR.set_ylim(0.05, 28.0)
    axR.set_title("Shift Relative to True 1-Bin Centrality-Unselected Unfolding", fontsize=12, fontweight="bold")
    axR.grid(True, which="both", alpha=0.25)
    axR.legend(loc="best", fontsize=8.8, frameon=True)

    save_png(fig, "Fig4_OO_CentralityJetYieldFractions_and_PreVsPostUnfoldingShift_Summary.png")

    print(f"\n[DONE in {time.monotonic() - t0:.1f}s] Saved cache -> {npz_path} & summary -> {json_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
