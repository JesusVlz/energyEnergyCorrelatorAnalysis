#!/usr/bin/env python3
"""Produce the full Low-pT / Low-Track-pT Minimal Preliminary DATA Summary Suite (PNG ONLY)
under figures/unfolding/lowpt_weighted/DATA/, adapted from figures/minimal_preliminary_summary_20261201/
to the 6 new DATA EEC jet-pT intervals [20-30, 30-40, 40-60, 60-80, 80-100, 100-200] GeV and
low track-pT options (pT_trk > 2.0, > 1.0, > 0.5 GeV + 5-threshold scan), using:
  - New DATA-matched weighted MC responses (w_gen * f_deg5(pT) over [20, 240] GeV)
  - Exact Run-2 PbPb K-fit Mixed-Cone background subtraction (Mixed Cone ONLY)
  - OODATA_lowpt_merged.root & ppDATA_ZeroBiasPlusForward1_lowpt_merged.root

Generated PNGs (17 PNGs, ZERO PDFs):
  1-2.  Summary1_Unfolding_and_Prior_Diagnosis{,_pTtrk0p5}.png
  3-4.  Summary2_Background_and_SignalExtraction_Minimal{,_pTtrk0p5}.png
  5-6.  Summary3_Preliminary_Systematics_Breakdown{,_pTtrk0p5}.png
  7-9.  Summary4_Physics_OO_over_pp_and_RCP_AllCentralities{,_pTtrk1p0,_pTtrk0p5}.png
  10-12. Summary5_Individual_EEC_Distributions_OO_and_pp{,_pTtrk1p0,_pTtrk0p5}.png
  13-14. Summary6_Unfolding_Impact_on_Individual_EEC_and_Ratio{,_pTtrk0p5}.png
  15.   Summary7_TrackPtOptions_Comparison_OO_over_pp_and_Shape.png
  16.   JetPt_Inclusive_Statistics_Binning_Study.png
  17.   JetPt_LowPt_TurnOn_and_SpectralSlope_Study.png
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
PROJ_DIR = REPO / "projected"
CACHE_DIR = PROJ_DIR / "unfolded_DATA"
MC_PROJ_DIR = PROJ_DIR / "MC_responses"
DATA_PROJ_DIR = PROJ_DIR / "DATA"
OUT_DIR = REPO / "figures" / "unfolding" / "lowpt_weighted" / "DATA"
ARTIFACT_DIR = Path("/afs/cern.ch/user/j/jvelazqu/.gemini/antigravity/brain/302b69d3-f1c3-4496-9226-02c0d3f785db")

OO_DATA_PROJ = DATA_PROJ_DIR / "OO_lowpt_DATA_n1_projected.root"
PP_ZB_PROJ = DATA_PROJ_DIR / "ppZB_lowpt_DATA_n1_projected.root"
PP_HP_PROJ = DATA_PROJ_DIR / "ppHP_DATA_inclusiveJet_projected.root"

JET_BINS = [(2, 20, 30), (3, 30, 40), (4, 40, 60), (5, 60, 80), (6, 80, 100), (7, 100, 200)]
CENT_SPECS = [
    ("OO", "C0-30", "OO 0–30%"),
    ("OO", "C30-50", "OO 30–50%"),
    ("OO", "C50-90", "OO 50–90%"),
    ("pp", "C-1-100", "pp ZB (5.36 TeV)"),
]
WIN = slice(4, 27)  # Delta r in [0.00732, 0.39765]


def setup_mpl():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.4,
        "axes.linewidth": 1.1,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": False,
    })


def compute_normalized_signal(u, cov_u, raw_d, bmix_d, bmix_v, edges, K=1.0, subtract=True):
    w = np.diff(edges)
    if not subtract:
        s = u.copy()
        cov_s = cov_u.copy()
        b_adj = np.zeros_like(u)
    else:
        y_scale = float(np.sum(u * w) / max(np.sum(raw_d * w), 1e-30))
        b_adj = K * y_scale * bmix_d
        s = u - b_adj
        cov_s = cov_u + np.diag((K * y_scale) ** 2 * bmix_v)

    w_win = np.zeros_like(w)
    w_win[WIN] = w[WIN]
    area = float(np.sum(s * w_win))
    if area <= 0:
        raise RuntimeError(f"Nonpositive signal area {area}")
    q = s / area
    jac = np.eye(len(s)) / area - np.outer(q, w_win) / area
    cov_q = jac @ cov_s @ jac.T
    err_q = np.sqrt(np.maximum(0.0, np.diag(cov_q)))
    return u, b_adj, s, q, err_q


def compute_raw_normalized_signal(raw_d, raw_v, bmix_d, bmix_v, edges, subtract=True):
    w = np.diff(edges)
    if not subtract:
        s_raw = raw_d.copy()
        var_s = raw_v.copy()
    else:
        s_raw = raw_d - bmix_d
        var_s = raw_v + bmix_v
    w_win = np.zeros_like(w)
    w_win[WIN] = w[WIN]
    area = float(np.sum(s_raw * w_win))
    if area <= 0:
        raise RuntimeError(f"Nonpositive raw signal area {area}")
    q_raw = s_raw / area
    jac = np.eye(len(s_raw)) / area - np.outer(q_raw, w_win) / area
    cov_q = jac @ np.diag(var_s) @ jac.T
    err_q = np.sqrt(np.maximum(0.0, np.diag(cov_q)))
    return s_raw, q_raw, err_q


def get_k(summary, sys_name, ctag, power, t_tag, prior, jb, kind="k_nom"):
    rec = summary["run2_k_fits"][f"{sys_name}_{ctag}_n{power}_{t_tag}_{prior}"]
    return float(rec[kind][str(jb)])


def get_signal(npz, summary, sys_name, ctag, power, t_tag, jb, prior="dataMatched", it=5, K_override=None, subtract_override=None):
    edges = npz["dr_edges"]
    u = npz[f"u_d__{sys_name}__{ctag}__n{power}__{t_tag}__{prior}__N{it}__J{jb}"]
    cov_key = f"u_cov__{sys_name}__{ctag}__n{power}__{t_tag}__{prior}__N{it}__J{jb}"
    if cov_key in npz:
        cov_u = npz[cov_key]
    else:
        cov_u = npz[f"u_cov__{sys_name}__{ctag}__n{power}__{t_tag}__dataMatched__N5__J{jb}"]
    raw_d = npz[f"raw_d__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
    bmix_d = npz[f"bmix_d__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
    bmix_v = npz[f"bmix_v__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
    is_oo = (sys_name == "OO")
    sub = is_oo if subtract_override is None else subtract_override
    kv = K_override if K_override is not None else (get_k(summary, sys_name, ctag, power, t_tag, prior, jb) if sub else 1.0)
    return compute_normalized_signal(u, cov_u, raw_d, bmix_d, bmix_v, edges, K=kv, subtract=sub)


def compute_oo_over_pp_systematics(npz, summary, power, t_tag, jb):
    edges = npz["dr_edges"]
    k_oo = get_k(summary, "OO", "C0-30", power, t_tag, "dataMatched", jb, "k_nom")
    k_lo = get_k(summary, "OO", "C0-30", power, t_tag, "dataMatched", jb, "k_env_lo")
    k_hi = get_k(summary, "OO", "C0-30", power, t_tag, "dataMatched", jb, "k_env_hi")
    k_pp = get_k(summary, "pp", "C-1-100", power, t_tag, "dataMatched", jb, "k_nom")

    _, _, _, q_oo, eq_oo = get_signal(npz, summary, "OO", "C0-30", power, t_tag, jb, "dataMatched", 5, k_oo, True)
    _, _, _, q_pp, eq_pp = get_signal(npz, summary, "pp", "C-1-100", power, t_tag, jb, "dataMatched", 5, 1.0, False)
    R_nom = q_oo[WIN] / q_pp[WIN]
    stat_rel = np.sqrt((eq_oo[WIN] / np.abs(q_oo[WIN])) ** 2 + (eq_pp[WIN] / np.abs(q_pp[WIN])) ** 2)

    # 1. Unfolding iterations (N in {4,5,6} OO, {5,6,7,8} pp)
    iter_shifts = []
    for it_oo, it_pp in ((4, 4), (6, 6), (4, 5), (6, 5), (5, 6), (5, 8)):
        _, _, _, qo, _ = get_signal(npz, summary, "OO", "C0-30", power, t_tag, jb, "dataMatched", it_oo, k_oo, True)
        _, _, _, qp, _ = get_signal(npz, summary, "pp", "C-1-100", power, t_tag, jb, "dataMatched", it_pp, 1.0, False)
        iter_shifts.append(np.abs((qo[WIN] / qp[WIN]) / R_nom - 1.0))
    sys_iter = np.max(iter_shifts, axis=0)

    # 2. Prior shape (pythiaPrior w_gen only vs dataMatched w_gen*f(pT))
    k_oo_py = get_k(summary, "OO", "C0-30", power, t_tag, "pythiaPrior", jb, "k_nom")
    _, _, _, qo_py, _ = get_signal(npz, summary, "OO", "C0-30", power, t_tag, jb, "pythiaPrior", 5, k_oo_py, True)
    _, _, _, qp_py, _ = get_signal(npz, summary, "pp", "C-1-100", power, t_tag, jb, "pythiaPrior", 5, 1.0, False)
    sys_prior = np.abs((qo_py[WIN] / qp_py[WIN]) / R_nom - 1.0)

    # 3. Run-2 K S/B envelope (+-5% + lin-pol2 + const-shift)
    sb_shifts = []
    for kc in (k_lo, k_hi, k_oo * 0.95, k_oo * 1.05):
        _, _, _, qo_k, _ = get_signal(npz, summary, "OO", "C0-30", power, t_tag, jb, "dataMatched", 5, kc, True)
        sb_shifts.append(np.abs((qo_k[WIN] / q_pp[WIN]) / R_nom - 1.0))
    sys_sb = np.max(sb_shifts, axis=0)

    # 4. pp background prescription (unsub vs Mixed-Cone subtracted)
    _, _, _, qp_sub, _ = get_signal(npz, summary, "pp", "C-1-100", power, t_tag, jb, "dataMatched", 5, k_pp, True)
    sys_pp_bg = np.abs((q_oo[WIN] / qp_sub[WIN]) / R_nom - 1.0)

    # 5. MC response statistics (25 replicas)
    reps_oo = npz[f"mc_reps__OO__C0-30__n{power}__{t_tag}__J{jb}"]
    reps_pp = npz[f"mc_reps__pp__C-1-100__n{power}__{t_tag}__J{jb}"]
    r_oo_d = npz[f"raw_d__OO__C0-30__n{power}__{t_tag}__J{jb}"]
    b_oo_d = npz[f"bmix_d__OO__C0-30__n{power}__{t_tag}__J{jb}"]
    b_oo_v = npz[f"bmix_v__OO__C0-30__n{power}__{t_tag}__J{jb}"]
    r_pp_d = npz[f"raw_d__pp__C-1-100__n{power}__{t_tag}__J{jb}"]
    b_pp_d = npz[f"bmix_d__pp__C-1-100__n{power}__{t_tag}__J{jb}"]
    b_pp_v = npz[f"bmix_v__pp__C-1-100__n{power}__{t_tag}__J{jb}"]
    z_cov = np.zeros((32, 32), dtype=float)
    rep_ratios = []
    for ruo, rup in zip(reps_oo, reps_pp):
        _, _, _, qo_r, _ = compute_normalized_signal(ruo, z_cov, r_oo_d, b_oo_d, b_oo_v, edges, K=k_oo, subtract=True)
        _, _, _, qp_r, _ = compute_normalized_signal(rup, z_cov, r_pp_d, b_pp_d, b_pp_v, edges, K=1.0, subtract=False)
        rep_ratios.append(qo_r[WIN] / qp_r[WIN])
    sys_mcstat = np.std(rep_ratios, axis=0, ddof=1) / np.abs(R_nom)

    sys_tot = np.sqrt(sys_iter ** 2 + sys_prior ** 2 + sys_sb ** 2 + sys_pp_bg ** 2 + sys_mcstat ** 2)
    return {
        "edges": edges,
        "R_nom": R_nom,
        "stat_rel": stat_rel,
        "sys_iter": sys_iter,
        "sys_prior": sys_prior,
        "sys_sb": sys_sb,
        "sys_pp_bg": sys_pp_bg,
        "sys_mcstat": sys_mcstat,
        "sys_tot": sys_tot,
    }


def compute_individual_systematics(npz, summary, sys_name, ctag, power, t_tag, jb):
    edges = npz["dr_edges"]
    is_oo = (sys_name == "OO")
    k_nom = get_k(summary, sys_name, ctag, power, t_tag, "dataMatched", jb, "k_nom")
    k_lo = get_k(summary, sys_name, ctag, power, t_tag, "dataMatched", jb, "k_env_lo")
    k_hi = get_k(summary, sys_name, ctag, power, t_tag, "dataMatched", jb, "k_env_hi")

    _, _, _, q_nom, eq_nom = get_signal(npz, summary, sys_name, ctag, power, t_tag, jb, "dataMatched", 5, k_nom if is_oo else 1.0, is_oo)
    q_w = q_nom[WIN]
    stat_rel = eq_nom[WIN] / np.abs(q_w)

    iters = (4, 6) if is_oo else (4, 6, 7, 8)
    iter_sh = []
    for it in iters:
        _, _, _, q_it, _ = get_signal(npz, summary, sys_name, ctag, power, t_tag, jb, "dataMatched", it, k_nom if is_oo else 1.0, is_oo)
        iter_sh.append(np.abs(q_it[WIN] / q_w - 1.0))
    sys_iter = np.max(iter_sh, axis=0)

    k_py = get_k(summary, sys_name, ctag, power, t_tag, "pythiaPrior", jb, "k_nom")
    _, _, _, q_py, _ = get_signal(npz, summary, sys_name, ctag, power, t_tag, jb, "pythiaPrior", 5, k_py if is_oo else 1.0, is_oo)
    sys_prior = np.abs(q_py[WIN] / q_w - 1.0)

    if is_oo:
        sb_sh = []
        for kc in (k_lo, k_hi, k_nom * 0.95, k_nom * 1.05):
            _, _, _, q_k, _ = get_signal(npz, summary, sys_name, ctag, power, t_tag, jb, "dataMatched", 5, kc, True)
            sb_sh.append(np.abs(q_k[WIN] / q_w - 1.0))
        sys_bg = np.max(sb_sh, axis=0)
    else:
        _, _, _, q_sub, _ = get_signal(npz, summary, sys_name, ctag, power, t_tag, jb, "dataMatched", 5, k_nom, True)
        sys_bg = np.abs(q_sub[WIN] / q_w - 1.0)

    reps = npz[f"mc_reps__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
    r_d = npz[f"raw_d__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
    b_d = npz[f"bmix_d__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
    b_v = npz[f"bmix_v__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
    z_cov = np.zeros((32, 32), dtype=float)
    rvals = [compute_normalized_signal(ru, z_cov, r_d, b_d, b_v, edges, K=k_nom if is_oo else 1.0, subtract=is_oo)[3][WIN] for ru in reps]
    sys_mcstat = np.std(rvals, axis=0, ddof=1) / np.abs(q_w)

    sys_tot = np.sqrt(sys_iter ** 2 + sys_prior ** 2 + sys_bg ** 2 + sys_mcstat ** 2)
    return {"edges": edges, "q_nom": q_w, "eq_nom": eq_nom[WIN], "stat_rel": stat_rel, "sys_tot": sys_tot}


def make_summary1(npz, summary, t_tag: str, t_label: str, suffix: str):
    edges = npz["dr_edges"]
    centers = 0.5 * (edges[:-1] + edges[1:])[WIN]
    fig = plt.figure(figsize=(17.2, 8.8))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.05, 1.0], hspace=0.38, wspace=0.25,
                          left=0.055, right=0.985, top=0.89, bottom=0.09)
    fig.suptitle(
        rf"Summary 1: Low-$p_{{\mathrm{{T}}}}$ DATA Refolding & Prior Diagnosis  ($n=1,\; {t_label}$; Weighted MC $w_{{\mathrm{{gen}}}}\cdot f_{{p_{{\mathrm{{T}}}}}}$)",
        fontsize=12.6, fontweight="bold", y=0.96,
    )

    j_colors = {2: "#e41a1c", 3: "#ff7f00", 4: "#1b9e77", 5: "#377eb8", 6: "#984ea3", 7: "#444444"}
    panels_order = [
        ("pp", "C-1-100", "pp ZB 5.36 TeV (N=5, band 5–8)"),
        ("OO", "C0-30", "OO 0–30% (N=5, band 4–6)"),
        ("OO", "C30-50", "OO 30–50% (N=5, band 4–6)"),
        ("OO", "C50-90", "OO 50–90% (N=5, band 4–6)"),
    ]
    for col, (sys_name, ctag, title) in enumerate(panels_order):
        ax = fig.add_subplot(gs[0, col])
        iters = (4, 5, 6) if sys_name == "OO" else (5, 6, 7, 8)
        for jb, jlo, jhi in JET_BINS:
            v5 = npz[f"ref_sh__{sys_name}__{ctag}__n1__{t_tag}__dataMatched__N5__J{jb}"][WIN]
            stack = np.vstack([npz[f"ref_sh__{sys_name}__{ctag}__n1__{t_tag}__dataMatched__N{it}__J{jb}"][WIN] for it in iters])
            ax.fill_between(centers, stack.min(axis=0), stack.max(axis=0), color=j_colors[jb], alpha=0.18)
            ax.plot(centers, v5, "o-", ms=2.4, lw=1.25, color=j_colors[jb], label=f"{jlo}–{jhi}")
        ax.axhline(1.0, ls="--", lw=1.0, color="0.35")
        ax.set_xscale("log"); ax.set_xlim(0.0073, 0.398); ax.set_ylim(0.92, 1.08)
        ax.set_title(title, fontsize=10.2, fontweight="bold")
        ax.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax.set_ylabel("Refolded / Measured shape")
            ax.legend(loc="lower left", fontsize=7.6, ncol=3, title="Jet $p_T$ [GeV]", title_fontsize=7.6)
        qa = summary["unfolding_qa"][f"{sys_name}_{ctag}_n1_{t_tag}_dataMatched"]
        ax.text(0.04, 0.90,
                rf"$Y_{{\mathrm{{ref}}}}/Y_{{\mathrm{{meas}}}}$: 20–30={qa['J2']['ref_yratio_N5']:.3f}, 40–60={qa['J4']['ref_yratio_N5']:.3f}",
                transform=ax.transAxes, fontsize=7.8, color="#1b4f72", fontweight="bold")

    # Bottom Left: chi2 vs N_iter comparing dataMatched vs pythiaPrior for 20-30 & 40-60 GeV
    ax_chi = fig.add_subplot(gs[1, 0:2])
    its = np.arange(1, 17)
    specs = [
        ("OO", "C0-30", 2, "dataMatched", "OO 0–30% 20–30 (weighted)", "#e41a1c", "-o"),
        ("OO", "C0-30", 2, "pythiaPrior", "OO 0–30% 20–30 (w_gen only)", "#e41a1c", ":o"),
        ("OO", "C0-30", 4, "dataMatched", "OO 0–30% 40–60 (weighted)", "#377eb8", "-s"),
        ("OO", "C0-30", 4, "pythiaPrior", "OO 0–30% 40–60 (w_gen only)", "#377eb8", ":s"),
        ("OO", "C50-90", 4, "dataMatched", "OO 50–90% 40–60 (weighted)", "#4daf4a", "-^"),
        ("pp", "C-1-100", 4, "dataMatched", "pp ZB 40–60 (weighted)", "k", "--d"),
    ]
    for sys_name, ctag, jb, prior, lbl, clr, fmt in specs:
        vals = summary["unfolding_qa"][f"{sys_name}_{ctag}_n1_{t_tag}_{prior}"][f"J{jb}"]["ref_chi2_by_N"]
        ax_chi.plot(its, np.maximum(vals, 1e-2), fmt, ms=3.5, lw=1.35, color=clr, label=lbl)
    ax_chi.axvspan(4, 6, color="gold", alpha=0.20, label=r"Working $N_{\mathrm{iter}}=5$ ($\pm 1$)")
    ax_chi.axvline(5, color="0.25", ls=":", lw=1.2)
    ax_chi.set_yscale("log"); ax_chi.set_xlim(0.8, 16.3)
    ax_chi.set_xlabel(r"D'Agostini iteration $N_{\mathrm{iter}}$")
    ax_chi.set_ylabel(r"Refolding diagnostic $\chi^2$")
    ax_chi.set_title(r"DATA Refolding Convergence: $w_{\mathrm{gen}}$ Only vs. DATA-Matched $w_{\mathrm{gen}}\cdot f(p_{\mathrm{T}})$", fontsize=10.3, fontweight="bold")
    ax_chi.legend(loc="upper right", fontsize=7.6, ncol=2)

    # Bottom Right: 7-bin Prior spectrum bar chart [20-30, 30-40, 40-60, 60-80, 80-100, 100-200, >200]
    ax_pr = fig.add_subplot(gs[1, 2:4])
    def eec_fracs_7(arr_352):
        sums = np.array([arr_352[jb * 32:(jb + 1) * 32].sum() for jb in range(11)], dtype=float)
        v7 = np.array([sums[2], sums[3], sums[4], sums[5], sums[6], sums[7], sums[8:].sum()], dtype=float)
        return v7 / max(v7.sum(), 1e-30) * 100.0

    def load_mc_T(sys_name, ctag, prior):
        key = f"mc_T__{sys_name}__{ctag}__n1__{t_tag}__{prior}"
        if key in npz:
            return npz[key]
        t_idx = {"T0p5": 0, "T1p0": 1, "T1p5": 2, "T2p0": 3, "T3p0": 4}[t_tag]
        c_mc = {"C0-30": "C1", "C30-50": "C2", "C50-90": "C3", "C-1-100": "C0"}[ctag]
        p = MC_PROJ_DIR / f"{sys_name}_lowpt_wgen_{prior}_n1.root"
        f = ROOT.TFile.Open(str(p), "READ")
        ht = f.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{c_mc}T{t_idx}")
        arr = np.array([float(ht.GetBinContent(b)) for b in range(1, ht.GetNbinsX() + 1)], dtype=float)
        f.Close()
        return arr

    ood_f = eec_fracs_7(npz[f"obs_counts__OO__C0-30__n1__{t_tag}"])
    ppd_f = eec_fracs_7(npz[f"obs_counts__pp__C-1-100__n1__{t_tag}"])
    oo_dm = eec_fracs_7(load_mc_T("OO", "C0-30", "dataMatched"))
    pp_dm = eec_fracs_7(load_mc_T("pp", "C-1-100", "dataMatched"))
    oo_py = eec_fracs_7(load_mc_T("OO", "C0-30", "pythiaPrior"))

    cats = ["20–30", "30–40", "40–60", "60–80", "80–100", "100–200", ">200"]
    x = np.arange(len(cats)); wb = 0.16
    ax_pr.bar(x - 2 * wb, ood_f, wb, color="#e41a1c", label="OO 0–30% DATA")
    ax_pr.bar(x - 1 * wb, ppd_f, wb, color="0.22", label="pp ZB DATA")
    ax_pr.bar(x + 0 * wb, oo_dm, wb, color="#1f78b4", label=r"OO MC Truth ($w_{\mathrm{gen}}\cdot f_{p_{\mathrm{T}}}$)")
    ax_pr.bar(x + 1 * wb, pp_dm, wb, color="#984ea3", label=r"pp MC Truth ($w_{\mathrm{gen}}\cdot f_{p_{\mathrm{T}}}$)")
    ax_pr.bar(x + 2 * wb, oo_py, wb, color="0.78", edgecolor="0.40", hatch="///", label=r"OO MC PYTHIA ($w_{\mathrm{gen}}$ only)")
    ax_pr.set_xticks(x); ax_pr.set_xticklabels(cats)
    ax_pr.set_yscale("log"); ax_pr.set_ylim(0.15, 130)
    ax_pr.set_xlabel(r"Jet $p_{\mathrm{T}}$ interval [GeV]")
    ax_pr.set_ylabel("Fraction of EEC weight [%] (log)")
    ax_pr.set_title(r"MC Prior Spectrum vs. Low-$p_{\mathrm{T}}$ DATA Across All 7 Bins", fontsize=10.3, fontweight="bold")
    ax_pr.legend(loc="upper right", fontsize=7.4, ncol=2)

    out_p = OUT_DIR / f"Summary1_Unfolding_and_Prior_Diagnosis{suffix}.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    return out_p


def make_summary2(npz, summary, t_tag: str, t_label: str, suffix: str):
    edges = npz["dr_edges"]
    w = np.diff(edges)
    centers = 0.5 * (edges[:-1] + edges[1:])[WIN]
    fig = plt.figure(figsize=(17.2, 8.4))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.12, 1.0], hspace=0.38, wspace=0.25,
                          left=0.055, right=0.985, top=0.875, bottom=0.09)
    fig.suptitle(
        rf"Summary 2: Run-2 $K$-Fit Mixed-Cone Background & Signal Extraction  ($N_{{\mathrm{{iter}}}}=5,\; {t_label}$)",
        fontsize=12.6, fontweight="bold", y=0.955,
    )
    j_clrs = {2: "#e41a1c", 3: "#ff7f00", 4: "#1b9e77", 5: "#377eb8", 6: "#984ea3", 7: "#333333"}

    for col, (sys_name, ctag, label) in enumerate(CENT_SPECS):
        ax_top = fig.add_subplot(gs[0, col])
        # Show 20-30 GeV (lowest pT, highest bg) decomposition for n=1
        jb_show = 2
        k_m = get_k(summary, sys_name, ctag, 1, t_tag, "dataMatched", jb_show, "k_nom")
        u, b_adj, s, _, _ = get_signal(npz, summary, sys_name, ctag, 1, t_tag, jb_show, "dataMatched", 5, k_m, True)
        norm_u = float(np.sum(u[WIN] * w[WIN]))
        ax_top.plot(centers, u[WIN] / norm_u, "k-", lw=1.8, label=r"Unfolded inclusive $U$")
        ax_top.plot(centers, np.maximum(s[WIN] / norm_u, 1e-4), "-", color="#1f78b4", lw=1.6, label=r"Signal $S = U - B_{\mathrm{mix}}$")
        ax_top.plot(centers, np.maximum(b_adj[WIN] / norm_u, 1e-4), "r--", lw=1.7,
                    label=rf"Adj. Mixed $B_{{\mathrm{{mix}}}}$ ($K_{{\mathrm{{R2}}}}={k_m:.3f}$)")
        ax_top.set_xscale("log"); ax_top.set_yscale("log")
        ax_top.set_xlim(0.0073, 0.398); ax_top.set_ylim(2e-4, 150)
        ax_top.set_title(f"{label}  (20–30 GeV, $n=1$)", fontsize=10.1, fontweight="bold")
        if col == 0:
            ax_top.set_ylabel(r"EEC / $\int U\, d\Delta r$")
            ax_top.legend(loc="lower right", fontsize=7.4)

        frac_lines = [r"$B_{\mathrm{mix}}/\mathrm{Raw}$ ($n=1$ | $n=2$):"]
        for jb, jlo, jhi in JET_BINS:
            f1 = float(np.sum(npz[f"bmix_d__{sys_name}__{ctag}__n1__{t_tag}__J{jb}"][WIN] * w[WIN]) / np.sum(npz[f"raw_d__{sys_name}__{ctag}__n1__{t_tag}__J{jb}"][WIN] * w[WIN]))
            f2 = float(np.sum(npz[f"bmix_d__{sys_name}__{ctag}__n2__{t_tag}__J{jb}"][WIN] * w[WIN]) / np.sum(npz[f"raw_d__{sys_name}__{ctag}__n2__{t_tag}__J{jb}"][WIN] * w[WIN]))
            frac_lines.append(f" {jlo:>3}–{jhi:<3}: {f1*100:5.2f}% | {f2*100:5.2f}%")
        ax_top.text(0.03, 0.97, "\n".join(frac_lines), transform=ax_top.transAxes,
                    va="top", fontsize=6.8, family="monospace",
                    bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.75", alpha=0.90))

        ax_bot = fig.add_subplot(gs[1, col])
        for jb, jlo, jhi in JET_BINS:
            for pwr, ls in ((1, "-"), (2, "--")):
                km = get_k(summary, sys_name, ctag, pwr, t_tag, "dataMatched", jb, "k_nom")
                _, _, _, q_fit, _ = get_signal(npz, summary, sys_name, ctag, pwr, t_tag, jb, "dataMatched", 5, km, True)
                _, _, _, q_k1, _ = get_signal(npz, summary, sys_name, ctag, pwr, t_tag, jb, "dataMatched", 5, 1.0, True)
                lbl = f"{jlo}–{jhi}" if (col == 0 and pwr == 1) else None
                ax_bot.plot(centers, q_k1[WIN] / q_fit[WIN], ls=ls, lw=1.30, color=j_clrs[jb], label=lbl)
            if jb == 2:
                km2 = get_k(summary, sys_name, ctag, 1, t_tag, "dataMatched", 2, "k_nom")
                _, _, _, qn, _ = get_signal(npz, summary, sys_name, ctag, 1, t_tag, 2, "dataMatched", 5, km2, True)
                _, _, _, qlo, _ = get_signal(npz, summary, sys_name, ctag, 1, t_tag, 2, "dataMatched", 5, km2 * 0.95, True)
                _, _, _, qhi, _ = get_signal(npz, summary, sys_name, ctag, 1, t_tag, 2, "dataMatched", 5, km2 * 1.05, True)
                ax_bot.fill_between(centers, np.minimum(qlo[WIN], qhi[WIN]) / qn[WIN],
                                    np.maximum(qlo[WIN], qhi[WIN]) / qn[WIN],
                                    color="0.55", alpha=0.26, label=r"$\pm 5\%$ S/B (20–30)" if col == 0 else None)
        ax_bot.axhline(1.0, ls="--", lw=1.0, color="0.35")
        ax_bot.set_xscale("log"); ax_bot.set_xlim(0.0073, 0.398)
        ax_bot.set_ylim(0.86, 1.12 if t_tag == "T0p5" else 1.06)
        ax_bot.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax_bot.set_ylabel(r"$S_{\mathrm{mix}}(K=1) / S_{\mathrm{mix}}(K_{\mathrm{Run2}})$")
            ax_bot.legend(loc="lower left", fontsize=6.9, ncol=2)
        elif col == 1:
            ax_bot.text(0.04, 0.08, "Solid = $n=1$, Dashed = $n=2$", transform=ax_bot.transAxes, fontsize=7.8)
        k_list = [get_k(summary, sys_name, ctag, 1, t_tag, "dataMatched", jb, "k_nom") for jb, _, _ in JET_BINS]
        ax_bot.set_title(f"$K_{{\\mathrm{{Run2}}}}(n=1)$: {k_list[0]:.2f}→{k_list[-1]:.2f}", fontsize=9.0)

    out_p = OUT_DIR / f"Summary2_Background_and_SignalExtraction_Minimal{suffix}.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    return out_p


def make_summary3(npz, summary, t_tag: str, t_label: str, suffix: str):
    fig = plt.figure(figsize=(21.5, 8.2))
    gs = fig.add_gridspec(2, 6, hspace=0.28, wspace=0.20, left=0.045, right=0.988, top=0.87, bottom=0.10)
    fig.suptitle(
        rf"Summary 3: Preliminary Unfolding + Run-2 Background Systematics — OO (0–30%) / pp ZB  (${t_label}$)",
        fontsize=13.4, fontweight="bold", y=0.955,
    )
    sys_records = {}
    for row, power in enumerate((1, 2)):
        for col, (jb, jlo, jhi) in enumerate(JET_BINS):
            ax = fig.add_subplot(gs[row, col])
            res = compute_oo_over_pp_systematics(npz, summary, power, t_tag, jb)
            sys_records[(power, jb)] = res
            edges = res["edges"]
            centers = 0.5 * (edges[:-1] + edges[1:])[WIN]

            ax.plot(centers, res["sys_tot"] * 100, "k-", lw=2.1, label="Unf.+Bkg subtotal (quad.)")
            ax.plot(centers, res["sys_iter"] * 100, "-", color="#e41a1c", lw=1.4, label="Unf. iter ($N$: 4–6, pp 5–8)")
            ax.plot(centers, res["sys_prior"] * 100, "--", color="#377eb8", lw=1.4, label="Prior (PYTHIA vs DATA-matched)")
            ax.plot(centers, res["sys_sb"] * 100, "-.", color="#984ea3", lw=1.45, label=r"Run-2 $K$ S/B ($\pm 5\%$ + env.)")
            ax.plot(centers, res["sys_pp_bg"] * 100, ":", color="#4daf4a", lw=1.55, label="pp bg (Unsub vs Mixed)")
            ax.plot(centers, res["sys_mcstat"] * 100, "-", color="#ff7f00", lw=1.25, label="MC resp. stats (25 rep.)")
            ax.plot(centers, res["stat_rel"] * 100, "--", color="0.42", lw=1.15, label="DATA statistical error")

            ax.set_xscale("log"); ax.set_xlim(0.0073, 0.398)
            ymax = max(12.0 if power == 1 else 18.0, float(np.percentile(res["sys_tot"] * 100, 95)) * 1.45)
            ymax = min(ymax, 35.0)
            ax.set_ylim(0, ymax)
            if row == 0:
                ax.set_title(f"{jlo} < $p_{{\\mathrm{{T}}}}^{{\\mathrm{{jet}}}}$ < {jhi} GeV", fontsize=10.6, fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"Rel. uncertainty [%] ($n={power}$)")
            if row == 1:
                ax.set_xlabel(r"$\Delta r$")
            if row == 0 and col == 0:
                ax.legend(loc="upper left", fontsize=6.6)

    fig.text(0.5, 0.015,
             "Run-2 PbPb K-fit Mixed-Cone default. Track selection/efficiency/pair-efficiency and JES/L2Residual/JER systematics pending Phase 2.",
             ha="center", fontsize=9.0, style="italic", color="0.25")
    out_p = OUT_DIR / f"Summary3_Preliminary_Systematics_Breakdown{suffix}.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    return out_p, sys_records


def make_summary4(npz, summary, t_tag: str, t_label: str, suffix: str, sys_records: dict):
    fig = plt.figure(figsize=(21.5, 10.6))
    gs = fig.add_gridspec(3, 6, hspace=0.28, wspace=0.19, left=0.048, right=0.988, top=0.90, bottom=0.07)
    fig.suptitle(
        rf"Summary 4: Unfolded $\mathrm{{OO}}/\mathrm{{pp\;ZB}}$ (All Centralities) & Internal $R_{{\mathrm{{CP}}}}^{{\mathrm{{EEC}}}}$  ($N_{{\mathrm{{iter}}}}=5,\; {t_label}$; Weighted MC, Run-2 $K$)",
        fontsize=13.2, fontweight="bold", y=0.96,
    )
    cent_styles = [
        ("C0-30", "OO 0–30%", "#d62728", "o"),
        ("C30-50", "OO 30–50%", "#1f77b4", "s"),
        ("C50-90", "OO 50–90%", "#2ca02c", "^"),
    ]
    edges = npz["dr_edges"]
    centers = 0.5 * (edges[:-1] + edges[1:])[WIN]

    for col, (jb, jlo, jhi) in enumerate(JET_BINS):
        for row, power in enumerate((1, 2)):
            ax = fig.add_subplot(gs[row, col])
            _, _, _, q_pp, eq_pp = get_signal(npz, summary, "pp", "C-1-100", power, t_tag, jb, "dataMatched", 5, 1.0, False)
            res0 = sys_records[(power, jb)]
            R0 = res0["R_nom"]
            s0 = R0 * res0["sys_tot"]
            ax.fill_between(centers, R0 - s0, R0 + s0, color="#d62728", alpha=0.22,
                            label="0–30% Unf.+Bkg sys." if (row == 0 and col == 0) else None)
            for ctag, lbl, clr, mkr in cent_styles:
                _, _, _, q_oo, eq_oo = get_signal(npz, summary, "OO", ctag, power, t_tag, jb, "dataMatched", 5)
                ratio = q_oo[WIN] / q_pp[WIN]
                err_r = np.abs(ratio) * np.sqrt((eq_oo[WIN] / np.abs(q_oo[WIN])) ** 2 + (eq_pp[WIN] / np.abs(q_pp[WIN])) ** 2)
                ax.errorbar(centers, ratio, yerr=err_r, fmt=f"{mkr}-", ms=2.8, lw=1.25, color=clr,
                            label=lbl if (row == 0 and col == 0) else None)
            ax.axhline(1.0, ls="--", lw=1.0, color="0.35")
            ax.set_xscale("log"); ax.set_xlim(0.0073, 0.398)
            ax.set_ylim(0.68, 1.42 if t_tag == "T0p5" else 1.35)
            if row == 0:
                ax.set_title(f"{jlo} < $p_{{\\mathrm{{T}}}}^{{\\mathrm{{jet}}}}$ < {jhi} GeV", fontsize=10.5, fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"OO / pp ZB  ($n={power}$)")
            if row == 0 and col == 0:
                ax.legend(loc="lower left", fontsize=7.2)

        ax_rcp = fig.add_subplot(gs[2, col])
        rcp_specs = [
            ("C0-30", 1, "0–30% / 50–90% ($n=1$)", "#d62728", "-", "o"),
            ("C0-30", 2, "0–30% / 50–90% ($n=2$)", "#1f3a93", "-", "s"),
            ("C30-50", 1, "30–50% / 50–90% ($n=1$)", "#ff7f0e", "--", "^"),
            ("C30-50", 2, "30–50% / 50–90% ($n=2$)", "#17becf", "--", "d"),
        ]
        for ctag, pwr, lbl, clr, ls, mkr in rcp_specs:
            _, _, _, qc, eqc = get_signal(npz, summary, "OO", ctag, pwr, t_tag, jb, "dataMatched", 5)
            _, _, _, qp, eqp = get_signal(npz, summary, "OO", "C50-90", pwr, t_tag, jb, "dataMatched", 5)
            rcp = qc[WIN] / qp[WIN]
            err_rcp = np.abs(rcp) * np.sqrt((eqc[WIN] / np.abs(qc[WIN])) ** 2 + (eqp[WIN] / np.abs(qp[WIN])) ** 2)
            ax_rcp.errorbar(centers, rcp, yerr=err_rcp, fmt=f"{mkr}{ls}", ms=2.6, lw=1.25, color=clr,
                            label=lbl if col == 0 else None)
        ax_rcp.axhline(1.0, ls="--", lw=1.0, color="0.35")
        ax_rcp.set_xscale("log"); ax_rcp.set_xlim(0.0073, 0.398)
        ax_rcp.set_ylim(0.72, 1.38)
        ax_rcp.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax_rcp.set_ylabel(r"Internal OO $R_{\mathrm{CP}}^{\mathrm{EEC}}$")
            ax_rcp.legend(loc="upper left", fontsize=6.8)

    out_p = OUT_DIR / f"Summary4_Physics_OO_over_pp_and_RCP_AllCentralities{suffix}.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    return out_p


def make_summary5(npz, summary, t_tag: str, t_label: str, suffix: str):
    fig = plt.figure(figsize=(21.5, 11.2))
    gs = fig.add_gridspec(3, 6, hspace=0.27, wspace=0.20, left=0.052, right=0.988, top=0.90, bottom=0.07)
    fig.suptitle(
        rf"Summary 5: Individual Unfolded Signal EEC Distributions of $\mathrm{{OO}}$ & $\mathrm{{pp\;ZB}}$  ($N_{{\mathrm{{iter}}}}=5,\; {t_label}$; Weighted MC, Run-2 $K$)",
        fontsize=13.2, fontweight="bold", y=0.96,
    )
    series_styles = [
        ("pp", "C-1-100", "pp ZB", "#111111", "D", True),
        ("OO", "C50-90", "OO 50–90%", "#2ca02c", "^", False),
        ("OO", "C30-50", "OO 30–50%", "#1f77b4", "s", False),
        ("OO", "C0-30", "OO 0–30%", "#d62728", "o", True),
    ]
    edges = npz["dr_edges"]
    centers = 0.5 * (edges[:-1] + edges[1:])[WIN]

    indiv = {}
    for sys_name, ctag, _, _, _, _ in series_styles:
        for pwr in (1, 2):
            for jb, _, _ in JET_BINS:
                indiv[(sys_name, ctag, pwr, jb)] = compute_individual_systematics(npz, summary, sys_name, ctag, pwr, t_tag, jb)

    for col, (jb, jlo, jhi) in enumerate(JET_BINS):
        for row, power in enumerate((1, 2)):
            ax = fig.add_subplot(gs[row, col])
            pk_notes = []
            for sys_name, ctag, lbl, clr, mkr, show_band in series_styles:
                rec = indiv[(sys_name, ctag, power, jb)]
                q, eq = rec["q_nom"], rec["eq_nom"]
                s_abs = q * rec["sys_tot"]
                if show_band:
                    ax.fill_between(centers, np.maximum(1e-4, q - s_abs), q + s_abs, color=clr, alpha=0.20,
                                    label=f"{lbl} sys." if (row == 0 and col == 0) else None)
                ax.errorbar(centers, q, yerr=eq, fmt=f"{mkr}-", ms=2.6, lw=1.25, color=clr,
                            label=lbl if (row == 0 and col == 0) else None)
                if ctag in ("C0-30", "C-1-100"):
                    pk_dr = centers[int(np.argmax(q))]
                    pk_notes.append(f"{'OO 0–30%' if sys_name == 'OO' else 'pp'}: {pk_dr:.3f}")
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.set_xlim(0.0073, 0.398)
            ax.set_ylim(0.15 if power == 1 else 0.015, 28.0 if power == 1 else 65.0)
            if row == 0:
                ax.set_title(f"{jlo} < $p_{{\\mathrm{{T}}}}^{{\\mathrm{{jet}}}}$ < {jhi} GeV", fontsize=10.5, fontweight="bold")
            if col == 0:
                ax.set_ylabel(r"$\frac{1}{\mathrm{EEC}}\frac{\mathrm{d}\,\mathrm{EEC}}{\mathrm{d}\Delta r}$  " + f"($n={power}$)")
            if row == 0 and col == 0:
                ax.legend(loc="upper left", fontsize=6.6)
            ax.text(0.96, 0.94, "Peak $\\Delta r$:\n" + "\n".join(pk_notes), transform=ax.transAxes,
                    ha="right", va="top", fontsize=7.0,
                    bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="0.72", alpha=0.88))

        ax_lin = fig.add_subplot(gs[2, col])
        for sys_name, ctag, lbl, clr, mkr, show_band in series_styles:
            rec = indiv[(sys_name, ctag, 1, jb)]
            y = centers * rec["q_nom"]; ey = centers * rec["eq_nom"]; sa = y * rec["sys_tot"]
            if show_band:
                ax_lin.fill_between(centers, y - sa, y + sa, color=clr, alpha=0.20)
            ax_lin.errorbar(centers, y, yerr=ey, fmt=f"{mkr}-", ms=2.6, lw=1.25, color=clr, label=lbl if col == 0 else None)
        ax_lin.set_xscale("log"); ax_lin.set_xlim(0.0073, 0.398); ax_lin.set_ylim(0.0, 0.72)
        ax_lin.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax_lin.set_ylabel(r"$\Delta r \cdot \hat{S}(\Delta r)$  ($n=1$, linear)")
            ax_lin.legend(loc="upper left", fontsize=7.1)

    fig.text(0.5, 0.015,
             "Unit-area normalized on Delta r in [0.0073, 0.398]. Shaded bands: Phase-1 Unf.+Run-2 Bkg systematics (OO 0–30% & pp ZB).",
             ha="center", fontsize=8.8, style="italic", color="0.25")
    out_p = OUT_DIR / f"Summary5_Individual_EEC_Distributions_OO_and_pp{suffix}.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    return out_p


def make_summary6(npz, summary, t_tag: str, t_label: str, suffix: str):
    fig = plt.figure(figsize=(21.5, 11.0))
    gs = fig.add_gridspec(3, 6, hspace=0.29, wspace=0.19, left=0.050, right=0.988, top=0.90, bottom=0.07)
    fig.suptitle(
        rf"Summary 6: Unfolding & Weighting Impact — Raw DATA vs. $w_{{\mathrm{{gen}}}}$ (PYTHIA Prior) vs. Full $w_{{\mathrm{{gen}}}}\cdot f(p_{{\mathrm{{T}}}})$  ($n=1,\; {t_label}$)",
        fontsize=13.0, fontweight="bold", y=0.96,
    )
    edges = npz["dr_edges"]
    centers = 0.5 * (edges[:-1] + edges[1:])[WIN]

    for col, (jb, jlo, jhi) in enumerate(JET_BINS):
        _, q_raw_oo0, _ = compute_raw_normalized_signal(
            npz[f"raw_d__OO__C0-30__n1__{t_tag}__J{jb}"], npz[f"raw_v__OO__C0-30__n1__{t_tag}__J{jb}"],
            npz[f"bmix_d__OO__C0-30__n1__{t_tag}__J{jb}"], npz[f"bmix_v__OO__C0-30__n1__{t_tag}__J{jb}"], edges, True)
        _, q_raw_oo50, _ = compute_raw_normalized_signal(
            npz[f"raw_d__OO__C50-90__n1__{t_tag}__J{jb}"], npz[f"raw_v__OO__C50-90__n1__{t_tag}__J{jb}"],
            npz[f"bmix_d__OO__C50-90__n1__{t_tag}__J{jb}"], npz[f"bmix_v__OO__C50-90__n1__{t_tag}__J{jb}"], edges, True)
        _, q_raw_pp, _ = compute_raw_normalized_signal(
            npz[f"raw_d__pp__C-1-100__n1__{t_tag}__J{jb}"], npz[f"raw_v__pp__C-1-100__n1__{t_tag}__J{jb}"],
            npz[f"bmix_d__pp__C-1-100__n1__{t_tag}__J{jb}"], npz[f"bmix_v__pp__C-1-100__n1__{t_tag}__J{jb}"], edges, False)

        _, _, _, q_dm_oo0, eq_dm_oo0 = get_signal(npz, summary, "OO", "C0-30", 1, t_tag, jb, "dataMatched", 5)
        _, _, _, q_dm_oo50, _ = get_signal(npz, summary, "OO", "C50-90", 1, t_tag, jb, "dataMatched", 5)
        _, _, _, q_dm_pp, eq_dm_pp = get_signal(npz, summary, "pp", "C-1-100", 1, t_tag, jb, "dataMatched", 5)

        _, _, _, q_py_oo0, _ = get_signal(npz, summary, "OO", "C0-30", 1, t_tag, jb, "pythiaPrior", 5)
        _, _, _, q_py_pp, _ = get_signal(npz, summary, "pp", "C-1-100", 1, t_tag, jb, "pythiaPrior", 5)

        # Row 0: Linear Delta_r * q
        ax0 = fig.add_subplot(gs[0, col])
        ax0.plot(centers, centers * q_raw_oo0[WIN], "o-.", ms=2.6, mfc="none", lw=1.25, color="#ff7f00",
                 label="OO 0–30% Raw Mixed-sub." if col == 0 else None)
        ax0.plot(centers, centers * q_py_oo0[WIN], "--", lw=1.45, color="#377eb8",
                 label=r"OO 0–30% PYTHIA ($w_{\mathrm{gen}}$)" if col == 0 else None)
        ax0.plot(centers, centers * q_dm_oo0[WIN], "o-", ms=2.6, lw=1.45, color="#d62728",
                 label=r"OO 0–30% Weighted ($w_{\mathrm{gen}}\cdot f_{p_T}$)" if col == 0 else None)
        ax0.plot(centers, centers * q_dm_pp[WIN], "-", lw=1.35, color="#111111",
                 label="pp ZB Weighted" if col == 0 else None)
        ax0.set_xscale("log"); ax0.set_xlim(0.0073, 0.398); ax0.set_ylim(0.0, 0.72)
        ax0.set_title(f"{jlo} < $p_{{\\mathrm{{T}}}}^{{\\mathrm{{jet}}}}$ < {jhi} GeV", fontsize=10.5, fontweight="bold")
        if col == 0:
            ax0.set_ylabel(r"$\Delta r \cdot \hat{S}(\Delta r)$ (linear)")
            ax0.legend(loc="upper left", fontsize=6.8)

        # Row 1: Unfolded / Raw shape factor
        ax1 = fig.add_subplot(gs[1, col])
        ax1.plot(centers, q_dm_oo0[WIN] / q_raw_oo0[WIN], "o-", ms=2.6, lw=1.5, color="#d62728", label="OO 0–30% Weighted" if col == 0 else None)
        ax1.plot(centers, q_dm_oo50[WIN] / q_raw_oo50[WIN], "^-", ms=2.4, lw=1.25, color="#2ca02c", label="OO 50–90% Weighted" if col == 0 else None)
        ax1.plot(centers, q_dm_pp[WIN] / q_raw_pp[WIN], "-", lw=1.4, color="#111111", label="pp ZB Weighted" if col == 0 else None)
        ax1.plot(centers, q_py_oo0[WIN] / q_raw_oo0[WIN], "--", lw=1.35, color="#d62728", alpha=0.70, label="OO 0–30% PYTHIA ($w_{\\mathrm{gen}}$)" if col == 0 else None)
        ax1.plot(centers, q_py_pp[WIN] / q_raw_pp[WIN], "--", lw=1.25, color="#111111", alpha=0.65, label="pp ZB PYTHIA ($w_{\\mathrm{gen}}$)" if col == 0 else None)
        ax1.axhline(1.0, ls=":", lw=1.0, color="0.35")
        ax1.set_xscale("log"); ax1.set_xlim(0.0073, 0.398); ax1.set_ylim(0.75, 1.32)
        if col == 0:
            ax1.set_ylabel(r"Unfolded / Raw ($\hat{S}_{\mathrm{unf}} / \hat{S}_{\mathrm{raw}}$)")
            ax1.legend(loc="upper right", fontsize=6.6)

        # Row 2: OO(0-30%) / pp ZB ratio evolution
        ax2 = fig.add_subplot(gs[2, col])
        r_raw = q_raw_oo0[WIN] / q_raw_pp[WIN]
        r_py = q_py_oo0[WIN] / q_py_pp[WIN]
        r_dm = q_dm_oo0[WIN] / q_dm_pp[WIN]
        er_dm = np.abs(r_dm) * np.sqrt((eq_dm_oo0[WIN] / np.abs(q_dm_oo0[WIN])) ** 2 + (eq_dm_pp[WIN] / np.abs(q_dm_pp[WIN])) ** 2)
        r_50 = q_dm_oo50[WIN] / q_dm_pp[WIN]
        ax2.plot(centers, r_raw, "o-.", ms=2.6, mfc="none", lw=1.25, color="#ff7f00", label="Raw OO(0–30%)/pp" if col == 0 else None)
        ax2.plot(centers, r_py, "--", lw=1.45, color="#377eb8", label=r"PYTHIA prior ($w_{\mathrm{gen}}$)" if col == 0 else None)
        ax2.errorbar(centers, r_dm, yerr=er_dm, fmt="o-", ms=2.8, lw=1.45, color="#d62728", label=r"Weighted ($w_{\mathrm{gen}}\cdot f_{p_T}$)" if col == 0 else None)
        ax2.plot(centers, r_50, "^:", ms=2.5, lw=1.2, color="#2ca02c", label="OO 50–90% / pp (weighted)" if col == 0 else None)
        ax2.axhline(1.0, ls="--", lw=1.0, color="0.35")
        ax2.set_xscale("log"); ax2.set_xlim(0.0073, 0.398); ax2.set_ylim(0.72, 1.38)
        ax2.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax2.set_ylabel("OO / pp ZB ($n=1$)")
            ax2.legend(loc="lower left", fontsize=6.8)

    out_p = OUT_DIR / f"Summary6_Unfolding_Impact_on_Individual_EEC_and_Ratio{suffix}.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    return out_p


def make_summary7_track_scan(npz, summary):
    """Dedicated Summary 7 comparing ALL 5 track-pT thresholds (>0.5, 1.0, 1.5, 2.0, 3.0 GeV) across all 6 jet bins."""
    fig = plt.figure(figsize=(21.5, 11.0))
    gs = fig.add_gridspec(3, 6, hspace=0.28, wspace=0.19, left=0.050, right=0.988, top=0.90, bottom=0.07)
    fig.suptitle(
        r"Summary 7: Track-$p_{\mathrm{T}}$ Threshold Scan ($p_{\mathrm{T}}^{\mathrm{trk}} > 0.5, 1.0, 1.5, 2.0, 3.0\;\mathrm{GeV}$) — Unfolded + Run-2 $K$ Subtracted",
        fontsize=13.2, fontweight="bold", y=0.96,
    )
    edges = npz["dr_edges"]
    centers = 0.5 * (edges[:-1] + edges[1:])[WIN]
    t_styles = [
        ("T0p5", r"$p_{\mathrm{T}}^{\mathrm{trk}} > 0.5$ GeV", "#984ea3", "o"),
        ("T1p0", r"$p_{\mathrm{T}}^{\mathrm{trk}} > 1.0$ GeV", "#377eb8", "s"),
        ("T1p5", r"$p_{\mathrm{T}}^{\mathrm{trk}} > 1.5$ GeV", "#4daf4a", "^"),
        ("T2p0", r"$p_{\mathrm{T}}^{\mathrm{trk}} > 2.0$ GeV", "#e41a1c", "D"),
        ("T3p0", r"$p_{\mathrm{T}}^{\mathrm{trk}} > 3.0$ GeV", "#111111", "v"),
    ]
    for col, (jb, jlo, jhi) in enumerate(JET_BINS):
        for row, power in enumerate((1, 2)):
            ax = fig.add_subplot(gs[row, col])
            for t_tag, t_lbl, clr, mkr in t_styles:
                _, _, _, q_oo, eq_oo = get_signal(npz, summary, "OO", "C0-30", power, t_tag, jb, "dataMatched", 5)
                _, _, _, q_pp, eq_pp = get_signal(npz, summary, "pp", "C-1-100", power, t_tag, jb, "dataMatched", 5)
                r = q_oo[WIN] / q_pp[WIN]
                er = np.abs(r) * np.sqrt((eq_oo[WIN] / np.abs(q_oo[WIN])) ** 2 + (eq_pp[WIN] / np.abs(q_pp[WIN])) ** 2)
                ax.errorbar(centers, r, yerr=er, fmt=f"{mkr}-", ms=2.6, lw=1.25, color=clr,
                            label=t_lbl if (row == 0 and col == 0) else None)
            ax.axhline(1.0, ls="--", lw=1.0, color="0.35")
            ax.set_xscale("log"); ax.set_xlim(0.0073, 0.398); ax.set_ylim(0.68, 1.42)
            if row == 0:
                ax.set_title(f"{jlo} < $p_{{\\mathrm{{T}}}}^{{\\mathrm{{jet}}}}$ < {jhi} GeV", fontsize=10.5, fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"OO (0–30%) / pp ZB ($n={power}$)")
            if row == 0 and col == 0:
                ax.legend(loc="upper left", fontsize=6.6)

        ax2 = fig.add_subplot(gs[2, col])
        for t_tag, t_lbl, clr, mkr in t_styles:
            _, _, _, q_oo, eq_oo = get_signal(npz, summary, "OO", "C0-30", 1, t_tag, jb, "dataMatched", 5)
            ax2.errorbar(centers, centers * q_oo[WIN], yerr=centers * eq_oo[WIN], fmt=f"{mkr}-", ms=2.5, lw=1.25, color=clr,
                         label=t_lbl if col == 0 else None)
        ax2.set_xscale("log"); ax2.set_xlim(0.0073, 0.398); ax2.set_ylim(0.0, 0.74)
        ax2.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax2.set_ylabel(r"OO 0–30% $\Delta r \cdot \hat{S}(\Delta r)$ ($n=1$)")
            ax2.legend(loc="upper left", fontsize=6.8)

    out_p = OUT_DIR / "Summary7_TrackPtOptions_Comparison_OO_over_pp_and_Shape.png"
    fig.savefig(out_p, dpi=180)
    plt.close(fig)
    return out_p


def make_jetpt_binning_and_turnon_studies(npz, summary):
    """Produce JetPt_Inclusive_Statistics_Binning_Study.png & JetPt_LowPt_TurnOn_and_SpectralSlope_Study.png
    adapted to OODATA_lowpt_merged.root & ppDATA_ZeroBiasPlusForward1_lowpt_merged.root (vs ppDATA_merged.root)."""
    # Read 5-GeV inclusiveJet counts directly from projected/DATA/
    specs = {}
    f_oo = ROOT.TFile.Open(str(OO_DATA_PROJ), "READ")
    edges = None
    for ic, lbl in [(0, "OO 0-30%"), (1, "OO 30-50%"), (2, "OO 50-90%")]:
        hp = f_oo.Get(f"inclusiveJet/inclusiveJetPt_C{ic}")
        if edges is None:
            edges = np.array([float(hp.GetBinLowEdge(b)) for b in range(1, hp.GetNbinsX() + 2)], dtype=float)
        specs[lbl] = np.array([float(hp.GetBinContent(b) * hp.GetBinWidth(b)) for b in range(1, hp.GetNbinsX() + 1)], dtype=float)
    specs["OO 0-90%"] = specs["OO 0-30%"] + specs["OO 30-50%"] + specs["OO 50-90%"]
    f_oo.Close()

    f_zb = ROOT.TFile.Open(str(PP_ZB_PROJ), "READ")
    hp_zb = f_zb.Get("inclusiveJet/inclusiveJetPt_C0")
    specs["pp ZB"] = np.array([float(hp_zb.GetBinContent(b) * hp_zb.GetBinWidth(b)) for b in range(1, hp_zb.GetNbinsX() + 1)], dtype=float)
    f_zb.Close()

    f_hp = ROOT.TFile.Open(str(PP_HP_PROJ), "READ")
    hp_hp = f_hp.Get("inclusiveJetPt_ppHP")
    specs["pp HP"] = np.array([float(hp_hp.GetBinContent(b)) for b in range(1, hp_hp.GetNbinsX() + 1)], dtype=float)
    f_hp.Close()

    centers = 0.5 * (edges[:-1] + edges[1:])
    bw = np.diff(edges)

    # --- Figure 1: JetPt_Inclusive_Statistics_Binning_Study.png ---
    fig = plt.figure(figsize=(16.5, 10.2))
    gs = fig.add_gridspec(2, 2, hspace=0.33, wspace=0.24, left=0.07, right=0.98, top=0.89, bottom=0.08)
    fig.suptitle(
        r"Low-$p_{\mathrm{T}}$ DATA Jet Statistics & New 6-Bin Layout: [20–30, 30–40, 40–60, 60–80, 80–100, 100–200] GeV",
        fontsize=12.8, fontweight="bold", y=0.96,
    )
    ax0 = fig.add_subplot(gs[0, 0])
    m = (centers >= 15) & (centers <= 300)
    for lbl, clr, ls in [("OO 0-90%", "#6a3d9a", "--"), ("OO 0-30%", "#d62728", "-"),
                         ("OO 30-50%", "#1f77b4", "-"), ("OO 50-90%", "#2ca02c", "-"),
                         ("pp ZB", "#111111", "-"), ("pp HP", "0.55", ":")]:
        ax0.step(edges[:-1][m], specs[lbl][m] / bw[m], where="post", color=clr, ls=ls, lw=1.6, label=lbl)
    for e in (20, 30, 40, 60, 80, 100, 200):
        ax0.axvline(e, color="0.78", ls=":", lw=0.9)
    ax0.set_yscale("log"); ax0.set_xlim(15, 260); ax0.set_ylim(1e1, 5e7)
    ax0.set_xlabel(r"Jet $p_{\mathrm{T}}$ [GeV]"); ax0.set_ylabel(r"$dN_{\mathrm{jet}} / dp_{\mathrm{T}}$ [GeV$^{-1}$]")
    ax0.set_title("Inclusive Jet $p_T$ Spectra with New EEC Bin Boundaries", fontweight="bold")
    ax0.legend(loc="upper right", fontsize=8.0, ncol=2)

    ax1 = fig.add_subplot(gs[0, 1])
    x = np.arange(len(JET_BINS)); wb = 0.19
    for idx_s, (lbl, clr) in enumerate([("OO 0-30%", "#d62728"), ("OO 30-50%", "#1f77b4"), ("OO 50-90%", "#2ca02c"), ("pp ZB", "#111111")]):
        vals = [specs[lbl][(edges[:-1] >= lo - 0.1) & (edges[1:] <= hi + 0.1)].sum() for _, lo, hi in JET_BINS]
        ax1.bar(x + (idx_s - 1.5) * wb, vals, wb, color=clr, label=lbl)
    ax1.set_yscale("log"); ax1.set_xticks(x); ax1.set_xticklabels([f"{lo}–{hi}" for _, lo, hi in JET_BINS])
    ax1.set_xlabel("New EEC jet $p_T$ bin [GeV]"); ax1.set_ylabel("Total jets per bin")
    ax1.set_title("Per-Bin Jet Counts Across OO Centralities & pp ZeroBias", fontweight="bold")
    ax1.legend(loc="upper right", fontsize=8.2)

    ax2 = fig.add_subplot(gs[1, 0])
    # Measured unfolded N=5 median relative DATA statistical error for OO 0-30% and pp ZB at T2p0 and T0p5
    for sys_name, ctag, lbl, clr in [("OO", "C0-30", "OO 0–30%", "#d62728"), ("pp", "C-1-100", "pp ZB", "#111111")]:
        for t_tag, ls, mkr, ttxt in [("T2p0", "-", "o", ">2.0 GeV"), ("T0p5", "--", "s", ">0.5 GeV")]:
            meds = []
            for jb, _, _ in JET_BINS:
                _, _, _, q, eq = get_signal(npz, summary, sys_name, ctag, 1, t_tag, jb, "dataMatched", 5)
                meds.append(float(np.median(eq[WIN] / np.abs(q[WIN]))) * 100.0)
            ax2.plot(x, meds, f"{mkr}{ls}", color=clr, lw=1.6, ms=5.0, label=f"{lbl} ({ttxt})")
    ax2.set_yscale("log"); ax2.set_xticks(x); ax2.set_xticklabels([f"{lo}–{hi}" for _, lo, hi in JET_BINS])
    ax2.set_xlabel("New EEC jet $p_T$ bin [GeV]"); ax2.set_ylabel("Median unfolded DATA stat. err. [%] ($n=1$)")
    ax2.set_title("Unfolded ($N=5$) Statistical Precision Across Low & Mid $p_T$", fontweight="bold")
    ax2.legend(loc="upper left", fontsize=8.0)

    ax3 = fig.add_subplot(gs[1, 1])
    for sys_name, ctag, lbl, clr in [("OO", "C0-30", "OO 0–30%", "#d62728"), ("OO", "C50-90", "OO 50–90%", "#2ca02c"), ("pp", "C-1-100", "pp ZB", "#111111")]:
        mus = npz[f"mu_data__{sys_name}__{ctag}"]
        vals = [mus[jb] for jb, _, _ in JET_BINS]
        ax3.plot(x, vals, "o-", color=clr, lw=1.6, ms=5.0, label=lbl)
    ax3.set_xticks(x); ax3.set_xticklabels([f"{lo}–{hi}" for _, lo, hi in JET_BINS])
    ax3.set_xlabel("New EEC jet $p_T$ bin [GeV]"); ax3.set_ylabel(r"Mean jet $\langle p_{\mathrm{T}}^{\mathrm{reco}} \rangle$ [GeV]")
    ax3.set_title(r"Bin-by-Bin Mean Jet $p_{\mathrm{T}}$ in DATA", fontweight="bold")
    ax3.legend(loc="upper left", fontsize=8.5)

    out1 = OUT_DIR / "JetPt_Inclusive_Statistics_Binning_Study.png"
    fig.savefig(out1, dpi=180)
    plt.close(fig)

    # --- Figure 2: JetPt_LowPt_TurnOn_and_SpectralSlope_Study.png ---
    fig2 = plt.figure(figsize=(16.5, 9.5))
    gs2 = fig2.add_gridspec(2, 2, hspace=0.34, wspace=0.24, left=0.07, right=0.98, top=0.89, bottom=0.08)
    fig2.suptitle(
        r"Low-$p_{\mathrm{T}}$ Trigger Turn-On & Local Spectral Slope Study (`OODATA_lowpt` & `ppDATA_ZeroBias` vs `ppDATA_HP`)",
        fontsize=12.6, fontweight="bold", y=0.96,
    )
    m_norm = (centers >= 80) & (centers <= 120)
    ax_a = fig2.add_subplot(gs2[0, 0])
    m_lo = (centers >= 15) & (centers <= 200)
    for lbl, clr, ls in [("OO 0-90%", "#6a3d9a", "-"), ("OO 0-30%", "#d62728", "--"),
                         ("pp ZB", "#111111", "-"), ("pp HP", "#ff7f00", ":")]:
        n_v = specs[lbl] / max(specs[lbl][m_norm].sum(), 1.0)
        ax_a.step(edges[:-1][m_lo], n_v[m_lo] / bw[m_lo], where="post", color=clr, ls=ls, lw=1.6, label=lbl)
    ax_a.set_yscale("log"); ax_a.set_xlim(15, 200); ax_a.set_xlabel("Jet $p_T$ [GeV]")
    ax_a.set_ylabel("Shape norm. in [80, 120] GeV")
    ax_a.set_title("Normalized Low-$p_T$ Spectral Shapes (15–200 GeV)", fontweight="bold")
    ax_a.legend(loc="upper right", fontsize=8.2)

    ax_b = fig2.add_subplot(gs2[0, 1])
    pp_zb_n = specs["pp ZB"] / max(specs["pp ZB"][m_norm].sum(), 1.0)
    for lbl, clr in [("OO 0-90%", "#6a3d9a"), ("OO 0-30%", "#d62728"), ("OO 50-90%", "#2ca02c"), ("pp HP", "#ff7f00")]:
        vn = specs[lbl] / max(specs[lbl][m_norm].sum(), 1.0)
        ok = m_lo & (vn > 0) & (pp_zb_n > 0)
        ax_b.plot(centers[ok], vn[ok] / pp_zb_n[ok], "o-", ms=3.5, lw=1.4, color=clr, label=f"{lbl} / pp ZB")
    ax_b.axhline(1.0, ls="--", color="0.35"); ax_b.axvline(20.0, ls=":", color="0.5")
    ax_b.set_xlim(15, 200); ax_b.set_ylim(0.5, 1.7)
    ax_b.set_xlabel("Jet $p_T$ [GeV]"); ax_b.set_ylabel("Ratio to pp ZB (norm. 80–120)")
    ax_b.set_title("Spectral Ratio & HardProbes Turn-On vs. ZeroBias", fontweight="bold")
    ax_b.legend(loc="upper right", fontsize=8.0)

    ax_c = fig2.add_subplot(gs2[1, 0])
    # Local power-law spectral index n(pT) = -d ln(dN/dpT) / d ln(pT)
    for lbl, clr in [("OO 0-30%", "#d62728"), ("OO 50-90%", "#2ca02c"), ("pp ZB", "#111111"), ("pp HP", "#ff7f00")]:
        y = specs[lbl] / bw
        ok = (centers >= 15) & (centers <= 180) & (y > 20)
        cx, cy = centers[ok], y[ok]
        slope = -np.diff(np.log(cy)) / np.diff(np.log(cx))
        mid = np.sqrt(cx[:-1] * cx[1:])
        ax_c.plot(mid, slope, "o-", ms=3.2, lw=1.4, color=clr, label=lbl)
    ax_c.axvline(20.0, ls=":", color="0.5", label="20 GeV analysis edge")
    ax_c.set_xlim(15, 180); ax_c.set_ylim(3.0, 9.5)
    ax_c.set_xlabel("Jet $p_T$ [GeV]"); ax_c.set_ylabel(r"Local spectral index $n = -\mathrm{d}\ln(dN/dp_T)/\mathrm{d}\ln p_T$")
    ax_c.set_title("Local Spectral Steepness (Power-Law Exponent vs. $p_T$)", fontweight="bold")
    ax_c.legend(loc="upper right", fontsize=8.0)

    ax_d = fig2.add_subplot(gs2[1, 1])
    # Ratio of OO centralities to OO 0-90%
    oo90_n = specs["OO 0-90%"] / max(specs["OO 0-90%"][m_norm].sum(), 1.0)
    for lbl, clr in [("OO 0-30%", "#d62728"), ("OO 30-50%", "#1f77b4"), ("OO 50-90%", "#2ca02c")]:
        vn = specs[lbl] / max(specs[lbl][m_norm].sum(), 1.0)
        ok = m_lo & (vn > 0) & (oo90_n > 0)
        ax_d.plot(centers[ok], vn[ok] / oo90_n[ok], "o-", ms=3.5, lw=1.4, color=clr, label=f"{lbl} / OO 0–90%")
    ax_d.axhline(1.0, ls="--", color="0.35"); ax_d.axvline(20.0, ls=":", color="0.5")
    ax_d.set_xlim(15, 200); ax_d.set_ylim(0.70, 1.35)
    ax_d.set_xlabel("Jet $p_T$ [GeV]"); ax_d.set_ylabel("Centrality shape / OO 0–90%")
    ax_d.set_title("OO Centrality Spectral Shape Stability Down to 20 GeV", fontweight="bold")
    ax_d.legend(loc="upper right", fontsize=8.2)

    out2 = OUT_DIR / "JetPt_LowPt_TurnOn_and_SpectralSlope_Study.png"
    fig2.savefig(out2, dpi=180)
    plt.close(fig2)
    return [out1, out2]


def main() -> None:
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    npz = np.load(str(CACHE_DIR / "lowpt_data_unfolding_bundle.npz"))
    summary = json.loads((CACHE_DIR / "lowpt_data_summary.json").read_text())

    saved = []
    # Full Summary 1..6 for T3 (>2.0 GeV), T1 (>1.0 GeV), and T0 (>0.5 GeV)
    for t_tag, t_lbl, suf in [
        ("T2p0", r"p_{\mathrm{T}}^{\mathrm{trk}} > 2.0\;\mathrm{GeV}", ""),
        ("T1p0", r"p_{\mathrm{T}}^{\mathrm{trk}} > 1.0\;\mathrm{GeV}", "_pTtrk1p0"),
        ("T0p5", r"p_{\mathrm{T}}^{\mathrm{trk}} > 0.5\;\mathrm{GeV}", "_pTtrk0p5"),
    ]:
        print(f"[minimal suite] Generating Summary 1..6 for {t_tag}...", flush=True)
        saved.append(make_summary1(npz, summary, t_tag, t_lbl, suf))
        saved.append(make_summary2(npz, summary, t_tag, t_lbl, suf))
        p3, sys_rec = make_summary3(npz, summary, t_tag, t_lbl, suf)
        saved.append(p3)
        saved.append(make_summary4(npz, summary, t_tag, t_lbl, suf, sys_rec))
        saved.append(make_summary5(npz, summary, t_tag, t_lbl, suf))
        saved.append(make_summary6(npz, summary, t_tag, t_lbl, suf))

    # Dedicated Summary 7: 5-threshold track-pT scan
    print("[minimal suite] Generating Summary 7 (5-threshold track-pT scan)...", flush=True)
    saved.append(make_summary7_track_scan(npz, summary))

    # Binning & Turn-On studies adapted to low-pT DATA
    print("[minimal suite] Generating JetPt Binning & Turn-On Studies...", flush=True)
    saved.extend(make_jetpt_binning_and_turnon_studies(npz, summary))

    # Copy representative PNGs to artifact directory
    for name in (
        "Summary1_Unfolding_and_Prior_Diagnosis.png",
        "Summary2_Background_and_SignalExtraction_Minimal_pTtrk0p5.png",
        "Summary3_Preliminary_Systematics_Breakdown.png",
        "Summary4_Physics_OO_over_pp_and_RCP_AllCentralities.png",
        "Summary4_Physics_OO_over_pp_and_RCP_AllCentralities_pTtrk0p5.png",
        "Summary5_Individual_EEC_Distributions_OO_and_pp.png",
        "Summary6_Unfolding_Impact_on_Individual_EEC_and_Ratio.png",
        "Summary6_Unfolding_Impact_on_Individual_EEC_and_Ratio_pTtrk1p0.png",
        "Summary7_TrackPtOptions_Comparison_OO_over_pp_and_Shape.png",
    ):
        src = OUT_DIR / name
        if src.is_file():
            shutil.copy2(src, ARTIFACT_DIR / f"lowpt_DATA_{name}")

    print(f"[minimal suite] DONE: {len(saved)} PNGs written to {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
