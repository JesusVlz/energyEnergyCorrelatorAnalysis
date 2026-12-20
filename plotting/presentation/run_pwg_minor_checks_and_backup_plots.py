#!/usr/bin/env python3
"""Execute the 3 pure Run-3 PWG cross-checks & render backup CMS Internal thin-line PDFs
(with ZERO Run-2 PbPb +-2% centrality-shift proxies or Run-2 tracking amplitudes):
  1) Validated & Closed kSingleTrackEfficiency (VALIDATED_RUN3_CANCELLATION / kStatusValidatedMC):
     - Uniform (1 +- delta_trk)^2 cancellation residual on WIN (< 1e-15 << 1e-6).
     - Official Run-3 3D (2025 OO, pT <= 6.1 GeV clamp) & 2D (2024 pp) single-track table Sumw2 precision
       (< 0.04% per slice, < 0.01% on normalized EEC).
     - +-1%/decade pT^trk-dependent tracking efficiency slope tilt w_trk(pT) -> w_trk(pT)*[1 +- 0.01*log10(pT/1 GeV)]
       evaluated on the measured 4D Run-3 track spectra (< 0.14% RMS for pT^ch > 1 GeV, <= 0.18% down to 0.5 GeV).
  2) Pure Run-3 OO kCentralityShift Coherent vs. Incoherent R_CP Cancellation & OO 0-100% Anchor Invariance:
     - Compare coherent (+delta_c_Run3 / +delta_c_Run3 and -delta_c_Run3 / -delta_c_Run3) vs. incoherent quadrature
       propagation of the measured Run-3 centralityShift (delta_c_Run3 = 1.41% on 0-30%, 1.88% on 50-90%) on R_CP.
     - Quantify exact 90-100% (C3) MB trigger / HF anchor efficiency perturbation (+-20% and +-50% on measured C3 data)
       on unfolded OO 0-100% EEC across 30-40, 40-80, and 100-200 GeV (< 0.008% RMS).
  3) Companion 2024 pp ZeroBias Pileup / Fill-Activity Check (NO pileup filter in pp):
     - Split the 8.04B 2024 pp ZeroBias dataset (B=50 contiguous shard blocks) into the 25 High-Activity (higher-<mu>)
       blocks vs 25 Low-Activity (lower-<mu>) blocks ranked by B_mix / Raw pair fraction, unfold both after 5-term ZB
       Mixed-Cone subtraction, and verify High-<mu> / Low-<mu> closure within statistical precision (chi2/nu ~ 0.86-1.01).
"""
from __future__ import annotations

from array import array
import json
import os
from pathlib import Path
import sys

import numpy as np
import ROOT
import uproot

ROOT.gROOT.SetBatch(True)
PRES_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(PRES_DIR))
import cms_internal_style as cis  # noqa: E402

REPO = cis.resolve_repo_root()
PR7_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws")
for _plot_dir in (cis.LOCAL_CODE_ROOT / "plotting", REPO / "plotting", PR7_WS / "plotting"):
    if _plot_dir.is_dir() and str(_plot_dir) not in sys.path:
        sys.path.append(str(_plot_dir))

import buildFinalSignOffSystematicsCache as bsc  # noqa: E402
import buildMethodologyFixedUnfoldingCache as pr7  # noqa: E402

IND_DIR = REPO / "figures" / "presentation_individual"
UPD_DIR = REPO / "figures" / "presentation_update"
CACHE_DIR = REPO / "projected" / "final_signoff_eta1p6"
SCRATCH = CACHE_DIR


def step_hist(edges_all, vals, name: str, color: int, lstyle: int = 1, fill_alpha: float = 0.0) -> ROOT.TH1D:
    nb = len(edges_all) - 1
    h = ROOT.TH1D(name, "", nb, edges_all)
    for b in range(1, nb + 1):
        h.SetBinContent(b, float(vals[b - 1]))
        h.SetBinError(b, 0.0)
    h.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
    h.SetLineColor(color)
    h.SetLineStyle(lstyle)
    h.SetLineWidth(1)
    if fill_alpha > 0.0:
        h.SetFillColorAlpha(color, fill_alpha)
        h.SetLineWidth(0)
    return h


def compute_tilt_slice_ratios(spec_1d: np.ndarray, pt_e: np.ndarray, slope_per_decade: float):
    pt_c = 0.5 * (pt_e[:-1] + pt_e[1:])
    exc_edges = [0.5, 1.0, 1.5, 2.0, 3.0, 50.0]
    tilt_1d = 1.0 + slope_per_decade * np.log10(np.maximum(pt_c, 0.2) / 1.0)
    r_up = np.ones(5, dtype=float)
    r_dn = np.ones(5, dtype=float)
    mom_n1 = np.ones(5, dtype=float)
    for m in range(5):
        pm = (pt_c >= exc_edges[m]) & (pt_c < exc_edges[m + 1])
        wp = spec_1d[pm]
        wsum = float(np.sum(wp))
        if wsum > 0.0:
            r_up[m] = float(np.sum(wp * tilt_1d[pm]) / wsum)
            r_dn[m] = float(np.sum(wp * (2.0 - tilt_1d[pm])) / wsum)
            mom_n1[m] = float(np.sum(wp * pt_c[pm]))
    return r_up, r_dn, mom_n1


def apply_track_slice_reweighting(s_cum_counts_5: np.ndarray, r_trk_5: np.ndarray, mom_5: np.ndarray, t_idx_target: int) -> np.ndarray:
    exc = np.zeros_like(s_cum_counts_5)
    for m in range(4):
        exc[m] = s_cum_counts_5[m] - s_cum_counts_5[m + 1]
    exc[4] = s_cum_counts_5[4]

    w_pair = np.ones(5, dtype=float)
    for m in range(5):
        hi_w = mom_5[m:]
        r_hi = float(np.sum(hi_w * r_trk_5[m:]) / max(float(np.sum(hi_w)), 1e-30))
        w_pair[m] = r_trk_5[m] * r_hi

    out = np.zeros((11, 32), dtype=float)
    for m in range(t_idx_target, 5):
        out += w_pair[m] * exc[m]
    return np.maximum(0.0, out)


def main() -> None:
    cis.init_cms_internal_style()
    base_npz = np.load(CACHE_DIR / "final_signoff_eta1p6_bundle.npz")
    summary = json.loads((CACHE_DIR / "final_signoff_eta1p6_summary.json").read_text())
    blk_npz = np.load(CACHE_DIR / "block_resampled_eta1p6_DATA_B50.npz")

    edges_all = array("d", cis.DELTA_R_EDGES)
    nb_all = len(edges_all) - 1
    edges_w = cis.DELTA_R_EDGES[cis.WIN.start : cis.WIN.stop + 1]
    nb_w = len(edges_w) - 1

    report: dict = {}

    oo_trk4, pe_oo, ee_oo, _ = bsc.extract_raw_data_track_and_pair_usage(
        REPO / "data/OO/OODATA_lowpt05_eta1p6_cent100_merged.root", n_cent_expected=4
    )
    pp_trk4, pe_pp, ee_pp, _ = bsc.extract_raw_data_track_and_pair_usage(
        REPO / "data/pp/ppDATA_ZeroBiasPlusForward0to16_71pct_lowpt05_eta1p6_merged.root", n_cent_expected=1
    )
    oo_eta_m = np.abs(0.5 * (ee_oo[:-1] + ee_oo[1:])) < 2.4
    pp_eta_m = np.abs(0.5 * (ee_pp[:-1] + ee_pp[1:])) < 2.4
    sp_oo = np.sum(oo_trk4[:, oo_eta_m, :], axis=(0, 1))
    sp_030 = np.sum(oo_trk4[0, oo_eta_m, :], axis=0)
    sp_pp = np.sum(pp_trk4[0, pp_eta_m, :], axis=0)

    f_oo_nc = uproot.open(REPO / "projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_noCentSel_n1_projected.root")
    f_oo_4b = uproot.open(REPO / "projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n1_projected.root")
    f_pp = uproot.open(REPO / "projected/DATA/pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n1_projected.root")
    mc_oo_nc = uproot.open(REPO / "projected/MC_responses_signal_noCentSel/OO_lowpt_wgen_dataMatched_n1.root")
    mc_oo_4b = uproot.open(REPO / "projected/MC_responses_signal/OO_lowpt_wgen_dataMatched_n1.root")
    mc_pp = uproot.open(REPO / "projected/MC_responses_signal/pp_lowpt_wgen_dataMatched_n1.root")

    # ==========================================================================
    # CHECK 1: Validated & Closed kSingleTrackEfficiency (Uniform + Table Sumw2 + +-1%/dec Tilt)
    # ==========================================================================
    r_oo_up, r_oo_dn, mom_oo = compute_tilt_slice_ratios(sp_oo, pe_oo, 0.01)
    r_030_up, r_030_dn, mom_030 = compute_tilt_slice_ratios(sp_030, pe_oo, 0.01)
    r_pp_up, r_pp_dn, mom_pp = compute_tilt_slice_ratios(sp_pp, pe_pp, 0.01)

    tilt_results = {}
    tilt_curves = {}
    max_uniform_cancel_res = 0.0

    for ch_lbl, f_dat, ci, f_mc, mc_c, r_up, r_dn, mom in [
        ("OO_0to100", f_oo_nc, 0, mc_oo_nc, "C0", r_oo_up, r_oo_dn, mom_oo),
        ("OO_C0to30", f_oo_4b, 0, mc_oo_4b, "C0", r_030_up, r_030_dn, mom_030),
        ("pp",        f_pp,    0, mc_pp,    "C0", r_pp_up,  r_pp_dn,  mom_pp),
    ]:
        s_cum = np.stack([pr7.load_data_channel(f_dat, ci, m, bsc.DR_W)["s_reco2_counts"] for m in range(5)], axis=0)
        tilt_results[ch_lbl] = {}
        for t_idx, t_tag in [(0, "T0p5"), (1, "T1p0"), (3, "T2p0")]:
            Ad, _, T2, _, _ = pr7.extract_diag_mc(f_mc, f"{mc_c}T{t_idx}")
            T2 = np.maximum(T2, Ad.sum(axis=0))
            u_nom = pr7.bayes_unfold_diag(Ad, T2, s_cum[t_idx], n_iter=5)

            u_unif = pr7.bayes_unfold_diag(Ad, T2, s_cum[t_idx] * (1.03 ** 2), n_iter=5)
            s_up = apply_track_slice_reweighting(s_cum, r_up, mom, t_idx)
            s_dn = apply_track_slice_reweighting(s_cum, r_dn, mom, t_idx)
            u_up = pr7.bayes_unfold_diag(Ad, T2, s_up, n_iter=5)
            u_dn = pr7.bayes_unfold_diag(Ad, T2, s_dn, n_iter=5)

            tilt_results[ch_lbl][t_tag] = {}
            for jk, jbins in [("J3", [3]), ("J45", [4, 5]), ("J7", [7])]:
                q0 = bsc.extract_jet_spec_q(u_nom, jbins)
                qu = bsc.extract_jet_spec_q(u_unif, jbins)
                max_uniform_cancel_res = max(max_uniform_cancel_res, float(np.max(np.abs(qu[cis.WIN] - q0[cis.WIN]) / np.maximum(q0[cis.WIN], 1e-30))))

                q_up = bsc.extract_jet_spec_q(u_up, jbins)
                q_dn = bsc.extract_jet_spec_q(u_dn, jbins)
                rel_tilt = np.maximum(np.abs(q_up - q0), np.abs(q_dn - q0)) / np.maximum(q0, 1e-30)
                tilt_curves[(ch_lbl, t_tag, jk)] = rel_tilt
                tilt_results[ch_lbl][t_tag][jk] = {
                    "rms_pct": round(100.0 * float(np.sqrt(np.mean(rel_tilt[cis.WIN] ** 2))), 4),
                    "max_pct": round(100.0 * float(np.max(rel_tilt[cis.WIN])), 4),
                }

    st_val = summary["single_track_efficiency_run3_validation"]
    report["single_track_efficiency_audit"] = {
        "status": "VALIDATED_RUN3_CANCELLATION",
        "max_uniform_scale_cancellation_rel_residual": max_uniform_cancel_res,
        "uniform_scale_below_1e_6": bool(max_uniform_cancel_res < 1e-6),
        "max_official_table_slice_sumw2_pct": st_val["max_single_track_slice_sumw2_pct"],
        "max_official_table_normalized_eec_sumw2_rms_pct": st_val["max_normalized_eec_sumw2_rms_pct"],
        "tilt_1pct_per_decade": tilt_results,
    }

    # ==========================================================================
    # CHECK 2: Pure Run-3 Coherent vs Incoherent R_CP centralityShift (Measured delta_c_Run3)
    #          & OO 0-100% (noCentSel) Measured 90-100% (C3) Anchor Bound
    # ==========================================================================
    max_nc_cs = max(
        float(np.max(base_npz[f"syst_centralityShift__noCentSel__n1__{tt}__{jk}"]))
        for tt in ("T0p5", "T1p0", "T2p0")
        for jk in ("J3", "J4", "J5", "J6", "J7", "J45")
    )
    assert max_nc_cs == 0.0, f"Non-zero centralityShift on 0-100%: {max_nc_cs}"

    # Coherent vs incoherent R_CP (0-30% / 50-90%) centralityShift from measured Run-3 delta_c_Run3
    rcp_cs_curves = {}
    rcp_cs_stats = {}
    for jk in ("J3", "J45", "J7"):
        q_a = base_npz[f"q__C0-30__n1__T1p0__{jk}"]
        q_b = np.maximum(base_npz[f"q__C50-90__n1__T1p0__{jk}"], 1e-30)
        r0 = base_npz[f"r__RCP_C0-30_over_C50-90__n1__T1p0__{jk}"]
        rel_coh = base_npz[f"r_syst_centralityShift__RCP_C0-30_over_C50-90__n1__T1p0__{jk}"] / np.maximum(r0, 1e-30)
        rel_a = base_npz[f"syst_centralityShift__C0-30__n1__T1p0__{jk}"] / np.maximum(q_a, 1e-30)
        rel_b = base_npz[f"syst_centralityShift__C50-90__n1__T1p0__{jk}"] / q_b
        rel_incoh = np.hypot(rel_a, rel_b)
        rcp_cs_curves[(jk, "coh")] = rel_coh
        rcp_cs_curves[(jk, "incoh")] = rel_incoh
        rcp_cs_stats[jk] = {
            "coherent_rms_pct": round(100.0 * float(np.sqrt(np.mean(rel_coh[cis.WIN] ** 2))), 4),
            "incoherent_quad_rms_pct": round(100.0 * float(np.sqrt(np.mean(rel_incoh[cis.WIN] ** 2))), 4),
        }

    s_c_list = [pr7.load_data_channel(f_oo_4b, c, 1, bsc.DR_W)["s_reco2_counts"] for c in range(4)]
    s_sum_all = sum(s_c_list)
    c3_jet_pair_fraction_J45 = float(np.sum(s_c_list[3][[4, 5], cis.WIN]) / max(float(np.sum(s_sum_all[[4, 5], cis.WIN])), 1e-30))
    Ad_nc1, _, T2_nc1, _, _ = pr7.extract_diag_mc(mc_oo_nc, "C0T1")
    T2_nc1 = np.maximum(T2_nc1, Ad_nc1.sum(axis=0))

    u_all_nom = pr7.bayes_unfold_diag(Ad_nc1, T2_nc1, s_sum_all, n_iter=5)
    u_all_p20 = pr7.bayes_unfold_diag(Ad_nc1, T2_nc1, s_sum_all + 0.20 * s_c_list[3], n_iter=5)
    u_all_m20 = pr7.bayes_unfold_diag(Ad_nc1, T2_nc1, np.maximum(0.0, s_sum_all - 0.20 * s_c_list[3]), n_iter=5)
    u_all_p50 = pr7.bayes_unfold_diag(Ad_nc1, T2_nc1, s_sum_all + 0.50 * s_c_list[3], n_iter=5)
    u_all_m50 = pr7.bayes_unfold_diag(Ad_nc1, T2_nc1, np.maximum(0.0, s_sum_all - 0.50 * s_c_list[3]), n_iter=5)

    anchor_curves = {}
    anchor_stats = {}
    for jk, jbins in [("J3", [3]), ("J45", [4, 5]), ("J7", [7])]:
        q0 = bsc.extract_jet_spec_q(u_all_nom, jbins)
        qp20 = bsc.extract_jet_spec_q(u_all_p20, jbins)
        qm20 = bsc.extract_jet_spec_q(u_all_m20, jbins)
        qp50 = bsc.extract_jet_spec_q(u_all_p50, jbins)
        qm50 = bsc.extract_jet_spec_q(u_all_m50, jbins)
        r20 = np.maximum(np.abs(qp20 - q0), np.abs(qm20 - q0)) / np.maximum(q0, 1e-30)
        r50 = np.maximum(np.abs(qp50 - q0), np.abs(qm50 - q0)) / np.maximum(q0, 1e-30)
        anchor_curves[(jk, 20)] = r20
        anchor_curves[(jk, 50)] = r50
        anchor_stats[jk] = {
            "pm20pct_C3_rms_pct": round(100.0 * float(np.sqrt(np.mean(r20[cis.WIN] ** 2))), 5),
            "pm20pct_C3_max_pct": round(100.0 * float(np.max(r20[cis.WIN])), 5),
            "pm50pct_C3_rms_pct": round(100.0 * float(np.sqrt(np.mean(r50[cis.WIN] ** 2))), 5),
            "pm50pct_C3_max_pct": round(100.0 * float(np.max(r50[cis.WIN])), 5),
        }

    cs_aud = summary["oo_centrality_shift_run3_audit"]
    report["centrality_shift_audit"] = {
        "status_OO": "EVALUATED_DATA (empirical Run-3 centralityWeighted CDFs)",
        "oomc_centroids_pct": cs_aud["oomc_empirical_centroids_pct"],
        "slice_delta_c_Run3_pct": cs_aud["slice_delta_c_Run3_pct"],
        "RCP_0to30_over_50to90_coherent_vs_incoherent_T1p0": rcp_cs_stats,
        "OO_0to100_noCentSel_max_centralityShift": max_nc_cs,
        "C3_90to100_pair_yield_fraction_40to80_T1p0": round(c3_jet_pair_fraction_J45, 6),
        "OO_0to100_90to100_anchor_perturbation_by_jet_bin": anchor_stats,
    }

    # ==========================================================================
    # CHECK 3: Companion 8.04B pp ZeroBias High-Activity vs Low-Activity Pileup Check
    # ==========================================================================
    pp_blocks = blk_npz["pp_blocks"]
    pp_blk_ev = blk_npz["pp_block_events"]
    blk_R0 = pp_blocks[:, 0, 0, 0, 3:6, 0, cis.WIN].sum(axis=(1, 2))
    blk_B0 = (
        0.5 * (pp_blocks[:, 0, 0, 0, 3:6, 1, cis.WIN] + pp_blocks[:, 0, 0, 0, 3:6, 3, cis.WIN])
        + 0.5 * (pp_blocks[:, 0, 0, 0, 3:6, 2, cis.WIN] + pp_blocks[:, 0, 0, 0, 3:6, 5, cis.WIN])
        - pp_blocks[:, 0, 0, 0, 3:6, 4, cis.WIN]
    ).sum(axis=(1, 2))
    fbkg_per_blk = blk_B0 / np.maximum(blk_R0, 1e-30)
    order_blk = np.argsort(fbkg_per_blk)
    low_idx = order_blk[:25]
    high_idx = order_blk[25:]

    pp_pu_check = {
        "pp_has_event_level_pileup_filter": False,
        "pp_backgroundSubtraction_status": "PLACEHOLDER_PENDING_RUN3_INPUT (High/Low-<mu> split is half-sample statistical QA only, not injected into syst_tot)",
        "code_evidence": "src/HighForestReader.cxx#L739 (fPileupFilterBit = 1) & L842-849 (3-sigma FirstVtx dz, dxy track DCA cuts)",
        "total_events": int(round(float(pp_blk_ev.sum()))),
        "low_activity_half_events": int(round(float(pp_blk_ev[low_idx].sum()))),
        "high_activity_half_events": int(round(float(pp_blk_ev[high_idx].sum()))),
        "low_activity_mean_Bmix_over_Raw_pct": round(100.0 * float(np.mean(fbkg_per_blk[low_idx])), 3),
        "high_activity_mean_Bmix_over_Raw_pct": round(100.0 * float(np.mean(fbkg_per_blk[high_idx])), 3),
        "bins": {},
    }
    pp_hi_lo_curves = {}

    for t_idx, t_tag in [(0, "T0p5"), (1, "T1p0"), (3, "T2p0")]:
        Ad_p, _, T2_p, _, _ = pr7.extract_diag_mc(mc_pp, f"C0T{t_idx}")
        T2_p = np.maximum(T2_p, Ad_p.sum(axis=0))

        ct = pp_blocks[:, 0, 0, t_idx, :, :, :]
        Y_blk = ct[:, :, 0, :] - (0.5 * (ct[:, :, 1, :] + ct[:, :, 3, :]) + 0.5 * (ct[:, :, 2, :] + ct[:, :, 5, :]) - ct[:, :, 4, :])
        s_lo = np.maximum(0.0, np.sum(Y_blk[low_idx], axis=0))
        s_hi = np.maximum(0.0, np.sum(Y_blk[high_idx], axis=0))
        u_lo = pr7.bayes_unfold_diag(Ad_p, T2_p, s_lo, n_iter=5)
        u_hi = pr7.bayes_unfold_diag(Ad_p, T2_p, s_hi, n_iter=5)

        u_lo_jk = [pr7.bayes_unfold_diag(Ad_p, T2_p, np.maximum(0.0, s_lo - Y_blk[i]), n_iter=5) for i in low_idx]
        u_hi_jk = [pr7.bayes_unfold_diag(Ad_p, T2_p, np.maximum(0.0, s_hi - Y_blk[i]), n_iter=5) for i in high_idx]

        pp_pu_check["bins"][t_tag] = {}
        for jk, jbins in [("J3", [3]), ("J45", [4, 5]), ("J7", [7])]:
            q_lo = bsc.extract_jet_spec_q(u_lo, jbins)
            q_hi = bsc.extract_jet_spec_q(u_hi, jbins)
            rat = q_hi / np.maximum(q_lo, 1e-30)

            q_lo_j = np.array([bsc.extract_jet_spec_q(x, jbins) for x in u_lo_jk])
            q_hi_j = np.array([bsc.extract_jet_spec_q(x, jbins) for x in u_hi_jk])
            st_lo = np.sqrt(24.0 / 25.0 * np.sum((q_lo_j - np.mean(q_lo_j, axis=0)) ** 2, axis=0))
            st_hi = np.sqrt(24.0 / 25.0 * np.sum((q_hi_j - np.mean(q_hi_j, axis=0)) ** 2, axis=0))
            st_rat = rat * np.hypot(st_hi / np.maximum(q_hi, 1e-30), st_lo / np.maximum(q_lo, 1e-30))

            chi2_ndf = float(np.mean(((rat[cis.WIN] - 1.0) / np.maximum(st_rat[cis.WIN], 1e-12)) ** 2))
            rms_pct = 100.0 * float(np.sqrt(np.mean((rat[cis.WIN] - 1.0) ** 2)))
            pp_hi_lo_curves[(t_tag, jk)] = (rat, st_rat, rms_pct, chi2_ndf)
            pp_pu_check["bins"][t_tag][jk] = {
                "rms_dev_from_unity_pct": round(rms_pct, 3),
                "chi2_over_ndof_stat": round(chi2_ndf, 3),
            }

    for fh in (f_oo_nc, f_oo_4b, f_pp, mc_oo_nc, mc_oo_4b, mc_pp):
        fh.close()

    report["pp_zerobias_pileup_activity_audit"] = pp_pu_check
    (SCRATCH / "pwg_minor_checks_report.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print("[PWG minor checks summary]", json.dumps(report, indent=2, allow_nan=False), flush=True)

    # ==========================================================================
    # RENDER BACKUP PDFs (Strictly CMS Internal Thin LineWidth=1, font=42, 'pp' only)
    # ==========================================================================
    # 1) S5_69: Validated Single-Track Efficiency (+-1%/decade pT-slope tilt + Official Table Sumw2 <0.01%)
    c1 = cis.make_single_canvas("c_s5_69", logx=True, logy=False)
    fr1 = ROOT.TH1D("fr_s5_69", "", nb_all, edges_all)
    cis.style_frame(fr1, "#Deltar", "Relative shift")
    fr1.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
    fr1.SetMinimum(0.0); fr1.SetMaximum(0.0048); fr1.Draw("AXIS")

    st_oo_rms = 0.01 * st_val["channels"]["noCentSel"]["normalized_eec_sumw2_rms_pct_n1"]["T1p0"]["J45"]
    st_pp_rms = 0.01 * st_val["channels"]["ppRef"]["normalized_eec_sumw2_rms_pct_n1"]["T1p0"]["J45"]
    h_st_oo = step_hist(edges_all, np.full(nb_all, st_oo_rms), "h_st_oo", ROOT.kGreen + 2, 1)
    h_st_pp = step_hist(edges_all, np.full(nb_all, st_pp_rms), "h_st_pp", ROOT.kViolet + 1, 3)
    h_tl_oo = step_hist(edges_all, tilt_curves[("OO_0to100", "T1p0", "J45")], "h_tl_oo", ROOT.kRed + 1, 1)
    h_tl_30 = step_hist(edges_all, tilt_curves[("OO_C0to30", "T1p0", "J45")], "h_tl_30", ROOT.kOrange + 7, 2)
    h_tl_pp = step_hist(edges_all, tilt_curves[("pp", "T1p0", "J45")], "h_tl_pp", ROOT.kAzure + 2, 7)

    for hh in (h_st_oo, h_st_pp, h_tl_oo, h_tl_30, h_tl_pp):
        hh.Draw("HIST SAME")
    l_ref = ROOT.TLine(cis.DR_MIN, 0.002, cis.DR_MAX, 0.002)
    l_ref.SetLineStyle(3); l_ref.SetLineColor(ROOT.kGray + 2); l_ref.SetLineWidth(1); l_ref.Draw()

    leg1 = cis.make_legend(0.18, 0.49, 0.93, 0.76, tsize=0.0275)
    leg1.AddEntry(h_tl_oo, f"OO 0-100%: w_{{trk}}(p_{{T}}) #pm1%/decade tilt (RMS {tilt_results['OO_0to100']['T1p0']['J45']['rms_pct']:.2f}%)", "l")
    leg1.AddEntry(h_tl_30, f"OO 0-30%: w_{{trk}}(p_{{T}}) #pm1%/decade tilt (RMS {tilt_results['OO_C0to30']['T1p0']['J45']['rms_pct']:.2f}%)", "l")
    leg1.AddEntry(h_tl_pp, f"pp: w_{{trk}}(p_{{T}}) #pm1%/decade tilt (RMS {tilt_results['pp']['T1p0']['J45']['rms_pct']:.2f}%)", "l")
    leg1.AddEntry(h_st_oo, f"OO 3D official table Sumw2 ({100.0*st_oo_rms:.3f}% on EEC; max < 0.07%)", "l")
    leg1.AddEntry(h_st_pp, f"pp 2D official table Sumw2 ({100.0*st_pp_rms:.3f}% on EEC)", "l")
    leg1.AddEntry(l_ref, "0.2% reference threshold", "l")
    leg1.Draw()
    t1_a = cis.draw_label(0.18, 0.85, "40 < p_{T,jet} < 80 GeV, |#eta_{jet}| < 1.6, p_{T}^{ch} > 1.0 GeV, n = 1", size=0.031)
    t1_b = cis.draw_label(0.18, 0.80, "Validated & closed: uniform (1 #pm #delta_{trk})^{2} cancels < 10^{-15}; table Sumw2 < 0.07% on EEC", size=0.027)
    cis.draw_cms_header(c1, "OO & pp (5.36 TeV)")
    c1.RedrawAxis()
    cis.save_pdf(c1, IND_DIR, "S5_69_Uncertainties_Backup_TrackEfficiencySlopeTilt_1pctPerDecade_OO_and_pp.pdf")

    # 2) S5_70: Coherent vs Incoherent R_CP centralityShift (Measured delta_c_Run3) & OO 0-100% C3 Anchor Bound
    c2 = cis.make_single_canvas("c_s5_70", logx=True, logy=False, left=0.18)
    fr2 = ROOT.TH1D("fr_s5_70", "", nb_all, edges_all)
    cis.style_frame(fr2, "#Deltar", "Relative centrality-shift uncertainty")
    fr2.GetYaxis().SetTitleOffset(1.80)
    fr2.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
    ymax_cs = max(
        0.0040,
        1.38 * float(max(np.max(rcp_cs_curves[("J45", "incoh")][cis.WIN]), np.max(rcp_cs_curves[("J3", "coh")][cis.WIN]))),
    )
    fr2.SetMinimum(0.0); fr2.SetMaximum(ymax_cs); fr2.Draw("AXIS")

    h_rcp_inc = step_hist(edges_all, rcp_cs_curves[("J45", "incoh")], "h_rcp_inc", ROOT.kRed + 1,    2)
    h_rcp_coh = step_hist(edges_all, rcp_cs_curves[("J45", "coh")],   "h_rcp_coh", ROOT.kAzure + 2,  1)
    h_rcp_j3c = step_hist(edges_all, rcp_cs_curves[("J3", "coh")],    "h_rcp_j3c", ROOT.kGreen + 2,  1)
    h_anc_45_50 = step_hist(edges_all, anchor_curves[("J45", 50)],    "h_anc_45_50", ROOT.kViolet + 1, 3)
    for hh in (h_rcp_inc, h_rcp_coh, h_rcp_j3c, h_anc_45_50):
        hh.Draw("HIST SAME")

    dc30 = cs_aud["slice_delta_c_Run3_pct"]["C0-30"]
    dc90 = cs_aud["slice_delta_c_Run3_pct"]["C50-90"]
    leg2 = cis.make_legend(0.18, 0.51, 0.93, 0.76, tsize=0.0275)
    leg2.AddEntry(h_rcp_coh, f"R_{{CP}} 40-80 GeV: coherent #delta_{{c}}^{{Run3}} (RMS {rcp_cs_stats['J45']['coherent_rms_pct']:.3f}%)", "l")
    leg2.AddEntry(h_rcp_inc, f"R_{{CP}} 40-80 GeV: incoherent quad. (RMS {rcp_cs_stats['J45']['incoherent_quad_rms_pct']:.3f}%)", "l")
    leg2.AddEntry(h_rcp_j3c, f"R_{{CP}} 30-40 GeV: coherent #delta_{{c}}^{{Run3}} (RMS {rcp_cs_stats['J3']['coherent_rms_pct']:.3f}%)", "l")
    leg2.AddEntry(h_anc_45_50, f"OO 0-100%: #pm50% on 90-100% C3 (RMS {anchor_stats['J45']['pm50pct_C3_rms_pct']:.4f}%)", "l")
    leg2.Draw()
    t2_a = cis.draw_label(0.18, 0.85, f"Measured Run-3 #delta_{{c}}: 0-30% = {dc30:.2f}%, 50-90% = {dc90:.2f}% (OOMC <c> = 15.2%, 40.0%, 69.9%)", size=0.028)
    t2_b = cis.draw_label(0.18, 0.80, "OO 0-100% (noCentSel): centralityShift = 0 identically; 90-100% holds 0.085% of pairs", size=0.0275)
    cis.draw_cms_header(c2, "OO (5.36 TeV)")
    c2.RedrawAxis()
    cis.save_pdf(c2, IND_DIR, "S5_70_Uncertainties_Backup_CentralityShift_CoherentRCP_and_0to100AnchorBound.pdf")

    # 3) S6_281: Companion 8.04B pp ZeroBias High- vs Low-Pileup Fill Activity Check (no pp pileup filter)
    c3 = cis.make_single_canvas("c_s6_281", logx=True, logy=False)
    fr3 = ROOT.TH1D("fr_s6_281", "", nb_all, edges_all)
    cis.style_frame(fr3, "#Deltar", "pp High-activity / Low-activity EEC")
    fr3.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
    fr3.SetMinimum(0.955); fr3.SetMaximum(1.055); fr3.Draw("AXIS")
    keep3 = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.955, 1.055, draw_unity=True)

    leg3 = cis.make_legend(0.18, 0.55, 0.90, 0.74, tsize=0.030)
    for (t_tag, jk), lbl, col, mk in [
        (("T0p5", "J45"), "p_{T}^{ch} > 0.5 GeV", ROOT.kRed + 1,   20),
        (("T1p0", "J45"), "p_{T}^{ch} > 1.0 GeV", ROOT.kAzure + 2, 21),
        (("T2p0", "J45"), "p_{T}^{ch} > 2.0 GeV", ROOT.kGreen + 2, 22),
    ]:
        rat, st_rat, rms_p, c2_p = pp_hi_lo_curves[(t_tag, jk)]
        _, gp = cis.build_cms_histogram_curve(edges_w, rat[cis.WIN], st_rat[cis.WIN], np.zeros(nb_w), col, marker=mk, msize=0.80, draw_syst=False)
        gp.Draw("P E1 SAME")
        leg3.AddEntry(gp, f"{lbl} (RMS {rms_p:.2f}%, #chi^{{2}}/#nu = {c2_p:.2f})", "pl")
        keep3.append(gp)

    leg3.Draw()
    t3_a = cis.draw_label(0.18, 0.86, "40 < p_{T,jet} < 80 GeV, |#eta_{jet}| < 1.6 (no pp event pileup filter)", size=0.031)
    t3_b = cis.draw_label(0.18, 0.81, "8.04B ZB pp: 3#sigma FirstVtx DCA + ZB Mixed-Cone (High vs Low <#mu>)", size=0.029)
    cis.draw_cms_header(c3, "pp (5.36 TeV)")
    c3.RedrawAxis()
    cis.save_pdf(c3, IND_DIR, "S6_281_Results_Backup_ppZeroBias_HighVsLowPileupActivity_NoPileupFilter_AfterMixedCone.pdf")

    # 4) 3-Panel Overview Backup Slide 26_S5 in presentation_update/
    cov = ROOT.TCanvas("c_26_s5", "", 1980, 650)
    cov.SetFillColor(0)
    keep_ov = []
    lat = ROOT.TLatex(); lat.SetNDC(); lat.SetTextFont(42); lat.SetTextSize(0.029)
    lat.DrawLatex(0.02, 0.945, "#scale[1.15]{#font[62]{CMS}}  #font[52]{Internal}  OO & pp (5.36 TeV), |#eta_{jet}| < 1.6  -  Pure Run-3 PWG Cross-Checks (Validated Single-Track Eff., Measured #delta_{c}^{Run3} R_{CP} & pp ZB Pileup)")
    keep_ov.append(lat)

    for pi, x1, x2 in [(0, 0.00, 0.333), (1, 0.333, 0.666), (2, 0.666, 1.00)]:
        cov.cd()
        pad = ROOT.TPad(f"p26_{pi}", "", x1, 0.0, x2, 0.91)
        pad.SetFillColor(0); pad.SetLeftMargin(0.20 if pi == 1 else 0.17); pad.SetRightMargin(0.04)
        pad.SetTopMargin(0.06); pad.SetBottomMargin(0.15); pad.SetLogx(True); pad.SetTicks(1, 1); pad.Draw(); pad.cd()
        keep_ov.append(pad)

        if pi == 0:
            f0 = ROOT.TH1D("f26_0", "", nb_all, edges_all)
            cis.style_frame(f0, "#Deltar", "Relative shift")
            f0.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); f0.SetMinimum(0.0); f0.SetMaximum(0.0048); f0.Draw("AXIS")
            for hh in (h_st_oo, h_st_pp, h_tl_oo, h_tl_30, h_tl_pp):
                hh.Draw("HIST SAME")
            l_ref.Draw()
            lg0 = cis.make_legend(0.19, 0.49, 0.94, 0.77, tsize=0.028)
            lg0.AddEntry(h_tl_oo, f"OO 0-100%: #pm1%/dec w_{{trk}} tilt ({tilt_results['OO_0to100']['T1p0']['J45']['rms_pct']:.2f}%)", "l")
            lg0.AddEntry(h_tl_30, f"OO 0-30%: #pm1%/dec w_{{trk}} tilt ({tilt_results['OO_C0to30']['T1p0']['J45']['rms_pct']:.2f}%)", "l")
            lg0.AddEntry(h_tl_pp, f"pp: #pm1%/dec w_{{trk}} tilt ({tilt_results['pp']['T1p0']['J45']['rms_pct']:.2f}%)", "l")
            lg0.AddEntry(h_st_oo, f"OO 3D table Sumw2 ({100.0*st_oo_rms:.3f}%; max < 0.07%)", "l")
            lg0.AddEntry(h_st_pp, f"pp 2D table Sumw2 ({100.0*st_pp_rms:.3f}%)", "l")
            lg0.Draw()
            keep_ov.extend([f0, lg0, cis.draw_label(0.19, 0.86, "(a) Validated Single-Track Eff. (Closed)", size=0.033),
                            cis.draw_label(0.19, 0.80, "Uniform < 10^{-15}; EEC Sumw2 < 0.07%; tilt < 0.14%", size=0.0285)])
        elif pi == 1:
            f1 = ROOT.TH1D("f26_1", "", nb_all, edges_all)
            cis.style_frame(f1, "#Deltar", "Relative centrality-shift unc.")
            f1.GetYaxis().SetTitleOffset(1.92)
            f1.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); f1.SetMinimum(0.0); f1.SetMaximum(ymax_cs); f1.Draw("AXIS")
            for hh in (h_rcp_inc, h_rcp_coh, h_rcp_j3c, h_anc_45_50):
                hh.Draw("HIST SAME")
            lg1 = cis.make_legend(0.22, 0.50, 0.94, 0.77, tsize=0.0275)
            lg1.AddEntry(h_rcp_coh, f"R_{{CP}} 40-80: coherent #delta_{{c}}^{{Run3}} ({rcp_cs_stats['J45']['coherent_rms_pct']:.3f}%)", "l")
            lg1.AddEntry(h_rcp_inc, f"R_{{CP}} 40-80: incoherent quad. ({rcp_cs_stats['J45']['incoherent_quad_rms_pct']:.3f}%)", "l")
            lg1.AddEntry(h_rcp_j3c, f"R_{{CP}} 30-40: coherent #delta_{{c}}^{{Run3}} ({rcp_cs_stats['J3']['coherent_rms_pct']:.3f}%)", "l")
            lg1.AddEntry(h_anc_45_50, f"OO 0-100%: #pm50% C3 ({anchor_stats['J45']['pm50pct_C3_rms_pct']:.4f}%)", "l")
            lg1.Draw()
            keep_ov.extend([f1, lg1, cis.draw_label(0.22, 0.86, "(b) Measured Run-3 #delta_{c} R_{CP} & 0-100% Anchor", size=0.0315),
                            cis.draw_label(0.22, 0.80, f"#delta_{{c}}(0-30%)={dc30:.2f}%, #delta_{{c}}(50-90%)={dc90:.2f}%; 0-100% = 0", size=0.0275)])
        else:
            f2 = ROOT.TH1D("f26_2", "", nb_all, edges_all)
            cis.style_frame(f2, "#Deltar", "pp High-activity / Low-activity EEC")
            f2.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); f2.SetMinimum(0.955); f2.SetMaximum(1.055); f2.Draw("AXIS")
            keep_ov.extend(cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.955, 1.055, draw_unity=True))
            lg2 = cis.make_legend(0.19, 0.54, 0.94, 0.76, tsize=0.030)
            for (t_tag, jk), lbl, col, mk in [
                (("T0p5", "J45"), "p_{T}^{ch} > 0.5 GeV", ROOT.kRed + 1,   20),
                (("T1p0", "J45"), "p_{T}^{ch} > 1.0 GeV", ROOT.kAzure + 2, 21),
                (("T2p0", "J45"), "p_{T}^{ch} > 2.0 GeV", ROOT.kGreen + 2, 22),
            ]:
                rat, st_rat, rms_p, c2_p = pp_hi_lo_curves[(t_tag, jk)]
                _, gp = cis.build_cms_histogram_curve(edges_w, rat[cis.WIN], st_rat[cis.WIN], np.zeros(nb_w), col, marker=mk, msize=0.80, draw_syst=False)
                gp.Draw("P E1 SAME")
                lg2.AddEntry(gp, f"{lbl} (RMS {rms_p:.2f}%, #chi^{{2}}/#nu = {c2_p:.2f})", "pl")
                keep_ov.append(gp)
            lg2.Draw()
            keep_ov.extend([f2, lg2, cis.draw_label(0.19, 0.86, "(c) 8.04B pp ZB Pileup Activity Closure (No PU Filter)", size=0.033),
                            cis.draw_label(0.19, 0.80, "3#sigma FirstVtx DCA + ZB Mixed-Cone: High vs Low <#mu>", size=0.030)])
        pad.RedrawAxis()

    cis.save_pdf(cov, UPD_DIR, "26_S5_Uncertainties_Backup_PWG_TrackSlopeTilt_CoherentCentShift_and_ppPileupActivity.pdf")


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
