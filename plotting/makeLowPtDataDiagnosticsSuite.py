#!/usr/bin/env python3
"""Produce the full adapted figures/jetQA/DATA/ diagnostic plot suite (PNG ONLY) under
figures/unfolding/lowpt_weighted/DATA/, adapted to the 6 new DATA EEC jet-pT intervals
[20-30, 30-40, 40-60, 60-80, 80-100, 100-200] GeV and low track-pT options (>2.0 & >0.5 GeV).

Generated PNGs (17 PNGs, ZERO PDFs):
  1.  inclusiveJetPt_OO_ppZB_ppHardProbes_DATA.png             (direct low-pT DATA comparison)
  2.  inclusiveJetPt_LowPt20to200_WeightFit_OO_ppZB.png        (deg-5 [20, 240] GeV fit QA)
  3.  rawEEC_OO_vs_ppZB_n1_pTtrk2GeV.png                       (raw low-pT DATA EEC n=1)
  4.  rawEEC_OO_vs_ppZB_n2_lowTrkPt_and_ppHPcheck.png          (raw low-pT DATA EEC n=2 & low trk pT)
  5.  inclusiveJetPt_BeforeAfter_Weighting_Summary6.png        (OO & ppZB before/after f(pT), 7 bins)
  6.  inclusiveJetPt_BeforeAfter_Weighting_ByCentrality_OO.png (OO 0-30/30-50/50-90% spectra & 7-bin priors)
  7-8. Run2PbPb_BackgroundMethod_LowPtBins_OO{,_pTtrk0p5}.png  (Run-2 R_S/B fits, delta_j, K_Run2, signals)
  9-10. Summary6_LowPtBins_LargeDeltaR_ByCentrality_Diagnosis{,_pTtrk0p5}.png
  11. Summary6_LowPtBins_LargeDeltaR_ByCentrality_Diagnosis_BeforeWeighting.png
  12-13. P_pTtrue_given_recoLowPt_BeforeAfter_Weighting_ByCentrality{,_pTtrk0p5}.png
  14. Summary6_LowPtBins_InclusiveUnfolded_ComponentReversion_ByCentrality.png
  15. Factorial2x2_LowPtBins_FourRun_qv_and_Interaction_ByCentrality.png
  16. Factorial2x2_LowPtBins_ExactAccounting_Terms_ByCentrality.png
  17. Unmatched_LowPtBins_BeforeNormalization_Check_ByCentrality.png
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
JETQA_DIR = REPO / "figures" / "jetQA" / "DATA"
ARTIFACT_DIR = Path("/afs/cern.ch/user/j/jvelazqu/.gemini/antigravity/brain/302b69d3-f1c3-4496-9226-02c0d3f785db")

OO_DATA_PROJ = DATA_PROJ_DIR / "OO_lowpt_DATA_n1_projected.root"
PP_DATA_PROJ = DATA_PROJ_DIR / "ppZB_lowpt_DATA_n1_projected.root"
MC_1D_PROJ = MC_PROJ_DIR / "MC_1Dresponse_and_inclusiveJet_projections.root"
FIT_OO_JSON = MC_PROJ_DIR / "jet_pt_weight_fit_OO_lowpt.json"
FIT_PP_JSON = MC_PROJ_DIR / "jet_pt_weight_fit_pp_lowpt.json"

JET_BINS = [(2, 20, 30), (3, 30, 40), (4, 40, 60), (5, 60, 80), (6, 80, 100), (7, 100, 200)]
DIAG_BINS = [(2, 20, 30), (3, 30, 40), (4, 40, 60), (5, 60, 80)]
CHANNELS = [
    ("OO", "C0-30", "OO 0–30%", True),
    ("OO", "C30-50", "OO 30–50%", True),
    ("OO", "C50-90", "OO 50–90%", True),
    ("pp", "C-1-100", "pp ZB", False),
]
WIN = slice(4, 27)
N_DR = 32
ANCHOR_BIN = 14  # Delta r ~ 0.063


def setup_mpl():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.3,
        "axes.linewidth": 1.1,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": False,
    })


def read_data_inc_jet(sys_name: str, ctag: str = "C0-90"):
    """Read 5-GeV DATA inclusiveJet counts & errors directly from projected/DATA/."""
    f = ROOT.TFile.Open(str(OO_DATA_PROJ if sys_name == "OO" else PP_DATA_PROJ), "READ")
    if sys_name == "OO":
        c_list = [0, 1, 2] if ctag == "C0-90" else [{"C0-30": 0, "C30-50": 1, "C50-90": 2}[ctag]]
    else:
        c_list = [0]
    e = None
    v_tot = None
    var_tot = None
    for ic in c_list:
        hp = f.Get(f"inclusiveJet/inclusiveJetPt_C{ic}")
        nb = hp.GetNbinsX()
        if e is None:
            e = np.array([float(hp.GetBinLowEdge(b)) for b in range(1, nb + 2)], dtype=float)
            v_tot = np.zeros(nb, dtype=float)
            var_tot = np.zeros(nb, dtype=float)
        vc = np.array([float(hp.GetBinContent(b) * hp.GetBinWidth(b)) for b in range(1, nb + 1)], dtype=float)
        ec = np.array([float(hp.GetBinError(b) * hp.GetBinWidth(b)) for b in range(1, nb + 1)], dtype=float)
        v_tot += vc
        var_tot += ec ** 2
    f.Close()
    return e, v_tot, np.sqrt(var_tot)


def read_mc_inc_jet(sys_name: str, stage: str, ctag: str):
    """Read 5-GeV MC inclusiveJet counts & errors directly from projected/MC_responses/."""
    f = ROOT.TFile.Open(str(MC_1D_PROJ), "READ")
    hp = f.Get(f"inclusiveJetPt_{sys_name}_{stage}_{ctag}")
    nb = hp.GetNbinsX()
    e = np.array([float(hp.GetBinLowEdge(b)) for b in range(1, nb + 2)], dtype=float)
    v = np.array([float(hp.GetBinContent(b)) for b in range(1, nb + 1)], dtype=float)
    ev = np.array([float(hp.GetBinError(b)) for b in range(1, nb + 1)], dtype=float)
    f.Close()
    return e, v, ev


def norm_win(arr: np.ndarray, w: np.ndarray) -> np.ndarray:
    a = float(np.sum(arr[WIN] * w[WIN]))
    return arr / max(a, 1e-30)


def get_k(summary, sys_name, ctag, power, t_tag, prior, jb, kind="k_nom"):
    return float(summary["run2_k_fits"][f"{sys_name}_{ctag}_n{power}_{t_tag}_{prior}"][kind][str(jb)])


def eval_f_pt(pt: np.ndarray, fit_dict: dict) -> np.ndarray:
    sub = fit_dict.get("fit_0_90") or fit_dict.get("fit_inclusive") or fit_dict
    lo, hi = sub["clamp_gev"]
    coeffs = sub["log_poly_coeffs"]
    x = np.log(np.clip(pt, lo, hi) / 80.0)
    lw = np.zeros_like(x, dtype=float)
    for k, ck in enumerate(coeffs):
        lw += float(ck) * (x ** k)
    return np.exp(lw)


_MC_AMT_CACHE: dict = {}


def load_mc_AMT(npz, sys_name: str, ctag: str, t_tag: str, prior: str):
    ck = (sys_name, ctag, t_tag, prior)
    if ck in _MC_AMT_CACHE:
        return _MC_AMT_CACHE[ck]
    ka = f"mc_A__{sys_name}__{ctag}__n1__{t_tag}__{prior}"
    if ka in npz:
        res = (npz[ka], npz[f"mc_M__{sys_name}__{ctag}__n1__{t_tag}__{prior}"], npz[f"mc_T__{sys_name}__{ctag}__n1__{t_tag}__{prior}"])
    else:
        t_idx = {"T0p5": 0, "T1p0": 1, "T1p5": 2, "T2p0": 3, "T3p0": 4}[t_tag]
        c_mc = {"C0-30": "C1", "C30-50": "C2", "C50-90": "C3", "C-1-100": "C0"}[ctag]
        p = MC_PROJ_DIR / f"{sys_name}_lowpt_wgen_{prior}_n1.root"
        f = ROOT.TFile.Open(str(p), "READ")
        hm = f.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{c_mc}T{t_idx}")
        ht = f.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{c_mc}T{t_idx}")
        ha = f.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{c_mc}T{t_idx}")
        nx, ny = ha.GetNbinsX(), ha.GetNbinsY()
        A = np.array([[float(ha.GetBinContent(i + 1, j + 1)) for j in range(ny)] for i in range(nx)], dtype=float)
        M = np.array([float(hm.GetBinContent(i + 1)) for i in range(nx)], dtype=float)
        T = np.array([float(ht.GetBinContent(j + 1)) for j in range(ny)], dtype=float)
        f.Close()
        A[:2 * N_DR, :] = 0.0
        M[:2 * N_DR] = 0.0
        res = (A, M, T)
    _MC_AMT_CACHE[ck] = res
    return res


def eec_fracs_7(arr_352: np.ndarray) -> np.ndarray:
    sums = np.array([arr_352[jb * 32:(jb + 1) * 32].sum() for jb in range(11)], dtype=float)
    v7 = np.array([sums[2], sums[3], sums[4], sums[5], sums[6], sums[7], sums[8:].sum()], dtype=float)
    return v7 / max(v7.sum(), 1e-30) * 100.0


def make_weighting_before_after_plots(npz, summary):
    """Figures 5 & 6: inclusiveJetPt_BeforeAfter_Weighting_Summary6.png & ByCentrality_OO.png."""
    fit_oo = json.loads(FIT_OO_JSON.read_text())
    fit_pp = json.loads(FIT_PP_JSON.read_text())

    # --- Figure 5: OO & ppZB side-by-side ---
    fig = plt.figure(figsize=(15.5, 11.4))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.1, 1.0, 1.05], hspace=0.35, wspace=0.22,
                          left=0.07, right=0.98, top=0.90, bottom=0.065)
    fig.suptitle(
        r"Inclusive Jet $p_{\mathrm{T}}$ & Unfolding Priors Before ($w_{\mathrm{gen}}$) vs. After ($w_{\mathrm{gen}}\cdot f_{\mathrm{deg5}}$) Low-$p_{\mathrm{T}}$ Weighting",
        fontsize=12.6, fontweight="bold", y=0.96,
    )
    cats = ["20–30", "30–40", "40–60", "60–80", "80–100", "100–200", ">200"]
    for col, (sys_name, ctag, jet_ctag, fjson, ttl) in enumerate([
        ("OO", "C0-30", "C0-90", fit_oo, "OO 0–90% (Priors: 0–30%)"),
        ("pp", "C-1-100", "C-1-100", fit_pp, "pp ZeroBias (Inclusive)"),
    ]):
        e, vd, evd = read_data_inc_jet(sys_name, jet_ctag)
        _, vpy, evpy = read_mc_inc_jet(sys_name, "jetQA", jet_ctag)
        _, vdm, evdm = read_mc_inc_jet(sys_name, "dataMatched", jet_ctag)
        c = 0.5 * (e[:-1] + e[1:]); bw = np.diff(e)
        mn = (c >= 40) & (c <= 160)
        mp = (c >= 20) & (c <= 220)

        nd = vd / vd[mn].sum(); end = evd / vd[mn].sum()
        npy = vpy / vpy[mn].sum(); enpy = evpy / vpy[mn].sum()
        ndm = vdm / vdm[mn].sum(); endm = evdm / vdm[mn].sum()

        ax0 = fig.add_subplot(gs[0, col])
        ax0.errorbar(c[mp], nd[mp] / bw[mp], yerr=end[mp] / bw[mp], fmt="ko", ms=3.5, lw=1.2, label="DATA")
        ax0.step(e[:-1][mp], npy[mp] / bw[mp], where="post", color="#377eb8", ls="--", lw=1.6, label=r"MC Before ($w_{\mathrm{gen}}$ only)")
        ax0.step(e[:-1][mp], ndm[mp] / bw[mp], where="post", color="#d62728", ls="-", lw=1.6, label=r"MC After ($w_{\mathrm{gen}}\cdot f(p_{\mathrm{T}})$)")
        ax0.set_yscale("log"); ax0.set_xlim(18, 225); ax0.set_title(ttl, fontweight="bold")
        if col == 0:
            ax0.set_ylabel("Normalized $(1/N_{40-160}) dN/dp_T$")
            ax0.legend(loc="upper right", fontsize=8.0)

        ax1 = fig.add_subplot(gs[1, col])
        ok_py = mp & (nd > 0) & (npy > 0)
        ok_dm = mp & (nd > 0) & (ndm > 0)
        ax1.errorbar(c[ok_py], nd[ok_py] / npy[ok_py],
                     yerr=(nd[ok_py] / npy[ok_py]) * np.hypot(end[ok_py] / nd[ok_py], enpy[ok_py] / npy[ok_py]),
                     fmt="s--", ms=3.4, lw=1.2, color="#377eb8", label=r"DATA / MC ($w_{\mathrm{gen}}$)")
        ax1.errorbar(c[ok_dm], nd[ok_dm] / ndm[ok_dm],
                     yerr=(nd[ok_dm] / ndm[ok_dm]) * np.hypot(end[ok_dm] / nd[ok_dm], endm[ok_dm] / ndm[ok_dm]),
                     fmt="o-", ms=3.6, lw=1.4, color="#d62728", label=r"DATA / MC ($w_{\mathrm{gen}}\cdot f$)")
        pt_g = np.linspace(20, 220, 200)
        ax1.plot(pt_g, eval_f_pt(pt_g, fjson) / eval_f_pt(np.array([60.0]), fjson) * (nd[np.argmin(np.abs(c - 60))] / npy[np.argmin(np.abs(c - 60))]),
                 ":", color="0.3", lw=1.2, label=r"Fitted $f(p_{\mathrm{T}})$ shape")
        ax1.axhline(1.0, ls="--", color="0.35")
        ax1.set_xlim(18, 225); ax1.set_ylim(0.55, 3.6); ax1.set_xlabel("Jet $p_T$ [GeV]")
        if col == 0:
            ax1.set_ylabel("DATA / MC ratio")
            ax1.legend(loc="upper right", fontsize=7.8)

        ax2 = fig.add_subplot(gs[2, col])
        fd = eec_fracs_7(npz[f"obs_counts__{sys_name}__{ctag}__n1__T2p0"])
        fpy = eec_fracs_7(npz[f"mc_T__{sys_name}__{ctag}__n1__T2p0__pythiaPrior"])
        fdm = eec_fracs_7(npz[f"mc_T__{sys_name}__{ctag}__n1__T2p0__dataMatched"])
        x = np.arange(len(cats)); wb = 0.25
        ax2.bar(x - wb, fd, wb, color="0.20", label="DATA (EEC weight)")
        ax2.bar(x, fpy, wb, color="#377eb8", alpha=0.80, label=r"PYTHIA prior ($w_{\mathrm{gen}}$)")
        ax2.bar(x + wb, fdm, wb, color="#d62728", alpha=0.85, label=r"Weighted prior ($w_{\mathrm{gen}}\cdot f$)")
        ax2.set_yscale("log"); ax2.set_ylim(0.15, 110)
        ax2.set_xticks(x); ax2.set_xticklabels(cats)
        ax2.set_xlabel("Jet $p_T$ bin [GeV]")
        if col == 0:
            ax2.set_ylabel("EEC prior fraction [%]")
            ax2.legend(loc="upper right", fontsize=7.8)

    out5 = OUT_DIR / "inclusiveJetPt_BeforeAfter_Weighting_Summary6.png"
    fig.savefig(out5, dpi=180); plt.close(fig)

    # --- Figure 6: OO per-centrality (0-30%, 30-50%, 50-90%) ---
    fig2 = plt.figure(figsize=(17.0, 11.4))
    gs2 = fig2.add_gridspec(3, 3, height_ratios=[1.1, 1.0, 1.05], hspace=0.35, wspace=0.22,
                            left=0.06, right=0.985, top=0.90, bottom=0.065)
    fig2.suptitle(
        r"OO Per-Centrality Inclusive Jet $p_{\mathrm{T}}$ & 7-Bin Unfolding Priors Under Shared 0–90% $f_{\mathrm{deg5}}(p_{\mathrm{T}})$",
        fontsize=12.6, fontweight="bold", y=0.96,
    )
    for col, (clbl, ctag) in enumerate([("OO 0–30%", "C0-30"), ("OO 30–50%", "C30-50"), ("OO 50–90%", "C50-90")]):
        e, vd, evd = read_data_inc_jet("OO", ctag)
        _, vpy, evpy = read_mc_inc_jet("OO", "jetQA", ctag)
        _, vdm, evdm = read_mc_inc_jet("OO", "dataMatched", ctag)
        c = 0.5 * (e[:-1] + e[1:]); bw = np.diff(e)
        mn = (c >= 40) & (c <= 160); mp = (c >= 20) & (c <= 220)
        nd, end = vd / vd[mn].sum(), evd / vd[mn].sum()
        npy, enpy = vpy / vpy[mn].sum(), evpy / vpy[mn].sum()
        ndm, endm = vdm / vdm[mn].sum(), evdm / vdm[mn].sum()

        ax0 = fig2.add_subplot(gs2[0, col])
        ax0.errorbar(c[mp], nd[mp] / bw[mp], yerr=end[mp] / bw[mp], fmt="ko", ms=3.2, lw=1.1, label="DATA")
        ax0.step(e[:-1][mp], npy[mp] / bw[mp], where="post", color="#377eb8", ls="--", lw=1.5, label=r"MC ($w_{\mathrm{gen}}$)")
        ax0.step(e[:-1][mp], ndm[mp] / bw[mp], where="post", color="#d62728", ls="-", lw=1.5, label=r"MC ($w_{\mathrm{gen}}\cdot f$)")
        ax0.set_yscale("log"); ax0.set_xlim(18, 225); ax0.set_title(clbl, fontweight="bold")
        if col == 0:
            ax0.set_ylabel("Normalized $dN/dp_T$"); ax0.legend(loc="upper right", fontsize=8.0)

        ax1 = fig2.add_subplot(gs2[1, col])
        ok = mp & (nd > 0) & (npy > 0) & (ndm > 0)
        ax1.errorbar(c[ok], nd[ok] / npy[ok], yerr=(nd[ok] / npy[ok]) * np.hypot(end[ok] / nd[ok], enpy[ok] / npy[ok]),
                     fmt="s--", ms=3.2, lw=1.1, color="#377eb8", label=r"Before ($w_{\mathrm{gen}}$)")
        ax1.errorbar(c[ok], nd[ok] / ndm[ok], yerr=(nd[ok] / ndm[ok]) * np.hypot(end[ok] / nd[ok], endm[ok] / ndm[ok]),
                     fmt="o-", ms=3.4, lw=1.3, color="#d62728", label=r"After ($w_{\mathrm{gen}}\cdot f$)")
        ax1.axhline(1.0, ls="--", color="0.35"); ax1.set_xlim(18, 225); ax1.set_ylim(0.55, 3.2)
        ax1.set_xlabel("Jet $p_T$ [GeV]")
        if col == 0:
            ax1.set_ylabel("DATA / MC"); ax1.legend(loc="upper right", fontsize=8.0)

        ax2 = fig2.add_subplot(gs2[2, col])
        fd = eec_fracs_7(npz[f"obs_counts__OO__{ctag}__n1__T2p0"])
        fpy = eec_fracs_7(npz[f"mc_T__OO__{ctag}__n1__T2p0__pythiaPrior"])
        fdm = eec_fracs_7(npz[f"mc_T__OO__{ctag}__n1__T2p0__dataMatched"])
        x = np.arange(len(cats)); wb = 0.25
        ax2.bar(x - wb, fd, wb, color="0.20", label="DATA")
        ax2.bar(x, fpy, wb, color="#377eb8", alpha=0.80, label="PYTHIA ($w_{\\mathrm{gen}}$)")
        ax2.bar(x + wb, fdm, wb, color="#d62728", alpha=0.85, label="Weighted ($w_{\\mathrm{gen}}\\cdot f$)")
        ax2.set_yscale("log"); ax2.set_ylim(0.15, 110); ax2.set_xticks(x); ax2.set_xticklabels(cats, fontsize=8.4)
        ax2.set_xlabel("Jet $p_T$ bin [GeV]")
        if col == 0:
            ax2.set_ylabel("EEC prior fraction [%]"); ax2.legend(loc="upper right", fontsize=7.6)

    out6 = OUT_DIR / "inclusiveJetPt_BeforeAfter_Weighting_ByCentrality_OO.png"
    fig2.savefig(out6, dpi=180); plt.close(fig2)
    return [out5, out6]


def make_run2_background_method_plot(npz, summary, t_tag: str, t_lbl: str, suffix: str):
    """Run2PbPb_BackgroundMethod_LowPtBins_OO{,_pTtrk0p5}.png across all 6 jet bins & 3 OO centralities."""
    edges = npz["dr_edges"]; w = np.diff(edges); centers = 0.5 * (edges[:-1] + edges[1:])[WIN]
    fig = plt.figure(figsize=(18.0, 11.4))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.05, 1.0, 1.05], hspace=0.36, wspace=0.23,
                          left=0.06, right=0.985, top=0.90, bottom=0.065)
    fig.suptitle(
        rf"Run-2 PbPb $K$-Fit Mixed-Cone Calibration Across Low-$p_{{\mathrm{{T}}}}$ OO Bins [20–200 GeV]  ($n=1,\; {t_lbl}$)",
        fontsize=12.6, fontweight="bold", y=0.96,
    )
    j_clrs = {2: "#e41a1c", 3: "#ff7f00", 4: "#1b9e77", 5: "#377eb8", 6: "#984ea3", 7: "#333333"}
    fit_jbins = [2, 3, 4, 5, 6, 7, 8]

    for col, (clbl, ctag) in enumerate([("OO 0–30%", "C0-30"), ("OO 30–50%", "C30-50"), ("OO 50–90%", "C50-90")]):
        mus = npz[f"mu_data__OO__{ctag}"]
        rsb = npz[f"rsb__OO__{ctag}__n1__{t_tag}"]
        ersb = npz[f"ersb__OO__{ctag}__n1__{t_tag}"]
        krec = summary["run2_k_fits"][f"OO_{ctag}_n1_{t_tag}_dataMatched"]
        srec = summary["mc_1d_shifts"][f"OO_{ctag}_dataMatched"]
        p_log = np.poly1d(krec["c_log"]); p_lin = np.poly1d(krec["c_lin"])

        # Row 0: R_S/B vs mu_reco + log-pol2 & lin-pol2 fits
        ax0 = fig.add_subplot(gs[0, col])
        x_m = np.array([mus[j] for j in fit_jbins]); y_r = np.array([rsb[j] for j in fit_jbins]); ey_r = np.array([ersb[j] for j in fit_jbins])
        ok = np.isfinite(y_r) & (y_r > 0)
        ax0.errorbar(x_m[ok], y_r[ok], yerr=ey_r[ok], fmt="ko", ms=4.5, lw=1.3, label=r"DATA $R_{S/B}(\mu_{\mathrm{reco}})$")
        pt_g = np.linspace(20, 260, 200)
        ax0.plot(pt_g, np.exp(p_log(np.log(pt_g))), "-", color="#d62728", lw=1.7, label="Log-log pol2 (nominal)")
        vlin = p_lin(pt_g); m_pos = vlin > 0
        ax0.plot(pt_g[m_pos], vlin[m_pos], "--", color="#377eb8", lw=1.4, label=f"Linear pol{krec['deg_lin']} (check)")
        ax0.set_xscale("log"); ax0.set_yscale("log"); ax0.set_xlim(18, 280)
        ax0.set_xlabel(r"Mean jet $\langle p_{\mathrm{T}}^{\mathrm{reco}} \rangle$ [GeV]")
        ax0.set_title(f"{clbl}: $R_{{S/B}}(p_T)$ Fit", fontweight="bold")
        if col == 0:
            ax0.set_ylabel(r"$R_{S/B} = I_{S,\mathrm{raw}} / I_{B,\mathrm{mix}}$ ($\Delta r < 0.40$)")
            ax0.legend(loc="lower right", fontsize=7.8)

        # Row 1: delta_j upshift & K_Run2 across all 6 jet bins
        ax1 = fig.add_subplot(gs[1, col])
        x6 = np.arange(len(JET_BINS))
        kn = [krec["k_nom"][str(jb)] for jb, _, _ in JET_BINS]
        kl = [krec["k_lin"][str(jb)] for jb, _, _ in JET_BINS]
        kc = [krec["k_const"][str(jb)] for jb, _, _ in JET_BINS]
        d_pct = [srec["deltas"][f"J{lo}_{hi}"] * 100.0 for _, lo, hi in JET_BINS]

        ax1.plot(x6, kn, "o-", color="#d62728", lw=1.7, ms=5.0, label=r"$K_{\mathrm{Run2}}$ (log-pol2, bin $\delta_j$)")
        ax1.plot(x6, kl, "s--", color="#377eb8", lw=1.35, ms=4.2, label=r"$K_{\mathrm{lin}}$ (linear pol)")
        ax1.plot(x6, kc, "^:", color="#2ca02c", lw=1.35, ms=4.2, label=r"$K_{\mathrm{const}}$ (const $\bar{\delta}$)")
        ax1.fill_between(x6, np.array(kn) * 0.95, np.array(kn) * 1.05, color="#d62728", alpha=0.16, label=r"$\pm 5\%$ band")
        ax1.axhline(1.0, ls=":", color="0.4"); ax1.set_ylim(0.55, 1.12)
        ax1.set_xticks(x6); ax1.set_xticklabels([f"{lo}–{hi}" for _, lo, hi in JET_BINS], fontsize=8.4)
        ax1.set_xlabel("Jet $p_T$ bin [GeV]")
        if col == 0:
            ax1.set_ylabel(r"Background scale $K_{\mathrm{Run2}}$")
            ax1.legend(loc="lower right", fontsize=7.0)
        ax1r = ax1.twinx()
        ax1r.bar(x6, d_pct, width=0.35, color="0.75", alpha=0.35)
        ax1r.set_ylim(0, 32)
        if col == 2:
            ax1r.set_ylabel(r"MC $\delta_j = (\mu_{\mathrm{true}}-\mu_{\mathrm{gen|reco}})/\mu_{\mathrm{gen|reco}}$ [%]")
        ax1.set_title(rf"$\bar{{\delta}} = {srec['const_shift']*100:+.1f}\%$, $K_{{\mathrm{{R2}}}} \in [{min(kn):.2f}, {max(kn):.2f}]$", fontsize=9.5)

        # Row 2: Impact of K_Run2 vs K=1 and K_const on unfolded normalized signal across all 6 bins
        ax2 = fig.add_subplot(gs[2, col])
        for jb, lo, hi in JET_BINS:
            u = npz[f"u_d__OO__{ctag}__n1__{t_tag}__dataMatched__N5__J{jb}"]
            r = npz[f"raw_d__OO__{ctag}__n1__{t_tag}__J{jb}"]
            b = npz[f"bmix_d__OO__{ctag}__n1__{t_tag}__J{jb}"]
            ys = float(np.sum(u * w) / np.sum(r * w))
            q_nom = norm_win(u - krec["k_nom"][str(jb)] * ys * b, w)
            q_k1 = norm_win(u - 1.0 * ys * b, w)
            q_kc = norm_win(u - krec["k_const"][str(jb)] * ys * b, w)
            ax2.plot(centers, q_k1[WIN] / q_nom[WIN], "-", lw=1.35, color=j_clrs[jb], label=f"{lo}–{hi}" if col == 0 else None)
            ax2.plot(centers, q_kc[WIN] / q_nom[WIN], "--", lw=1.1, color=j_clrs[jb], alpha=0.7)
        ax2.axhline(1.0, ls=":", color="0.35"); ax2.set_xscale("log"); ax2.set_xlim(0.0073, 0.398)
        ax2.set_ylim(0.88, 1.12 if t_tag == "T0p5" else 1.05)
        ax2.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax2.set_ylabel(r"Signal Ratio to Nominal $K_{\mathrm{Run2}}$")
            ax2.legend(loc="lower left", fontsize=7.0, ncol=2, title="Solid: $K=1$, Dash: $K_{\\mathrm{const}}$", title_fontsize=7.0)

    out_p = OUT_DIR / f"Run2PbPb_BackgroundMethod_LowPtBins_OO{suffix}.png"
    fig.savefig(out_p, dpi=180); plt.close(fig)
    return out_p


def make_large_dr_diagnosis(npz, summary, t_tag: str, t_lbl: str, suffix: str, before_only: bool = False):
    """Summary6_LowPtBins_LargeDeltaR_ByCentrality_Diagnosis{,_pTtrk0p5,_BeforeWeighting}.png.
    Focuses on 40-60 GeV (and overlays 20-30 & 30-40 GeV) across all 4 channels (OO 0-30/30-50/50-90%, pp ZB)."""
    edges = npz["dr_edges"]; w = np.diff(edges); dr_c = 0.5 * (edges[:-1] + edges[1:]); dr_w = dr_c[WIN]
    fig = plt.figure(figsize=(18.2, 12.2))
    gs = fig.add_gridspec(3, 4, height_ratios=[1.08, 1.05, 1.05], hspace=0.34, wspace=0.27,
                          left=0.055, right=0.955, top=0.89, bottom=0.06)
    prior_mode = "pythiaPrior" if before_only else "dataMatched"
    ttl_prefix = r"BEFORE $f(p_{\mathrm{T}})$ Weighting ($w_{\mathrm{gen}}$ only)" if before_only else r"AFTER Low-$p_{\mathrm{T}}$ Weighting ($w_{\mathrm{gen}}\cdot f_{\mathrm{deg5}}$)"
    fig.suptitle(
        rf"{ttl_prefix}: Low-$p_{{\mathrm{{T}}}}$ Unfolding & Large-$\Delta r$ Diagnosis by Centrality ($n=1,\; {t_lbl}$)",
        fontsize=12.4, fontweight="bold", y=0.96,
    )
    # Diagnose 20-30 GeV (lowest pT) and 40-60 GeV (matching 40-80 region) cleanly
    jb_main = 4  # 40-60 GeV
    for col, (sys_name, ctag, clbl, is_oo) in enumerate(CHANNELS):
        r40 = npz[f"raw_d__{sys_name}__{ctag}__n1__{t_tag}__J{jb_main}"]
        b40 = npz[f"bmix_d__{sys_name}__{ctag}__n1__{t_tag}__J{jb_main}"]
        sraw40 = r40 - b40 if is_oo else r40.copy()
        q_raw_inc = norm_win(r40, w); q_raw_sig = norm_win(sraw40, w)

        u_dm = npz[f"u_d__{sys_name}__{ctag}__n1__{t_tag}__dataMatched__N5__J{jb_main}"]
        u_py = npz[f"u_d__{sys_name}__{ctag}__n1__{t_tag}__pythiaPrior__N5__J{jb_main}"]
        u_20 = npz[f"u_d__{sys_name}__{ctag}__n1__{t_tag}__{prior_mode}__N5__J2"]
        r20 = npz[f"raw_d__{sys_name}__{ctag}__n1__{t_tag}__J2"]
        b20 = npz[f"bmix_d__{sys_name}__{ctag}__n1__{t_tag}__J2"]

        # Row 0: Step-by-step Unfolded/Raw decomposition
        ax0 = fig.add_subplot(gs[0, col])
        if before_only:
            ys_py = float(np.sum(u_py * w) / np.sum(r40 * w))
            k_py = get_k(summary, sys_name, ctag, 1, t_tag, "pythiaPrior", jb_main, "k_nom")
            q_py_inc = norm_win(u_py, w)
            q_py_k1 = norm_win(u_py - (1.0 * ys_py * b40 if is_oo else 0.0), w)
            q_py_kr = norm_win(u_py - (k_py * ys_py * b40 if is_oo else 0.0), w)
            ax0.plot(dr_w, q_py_inc[WIN] / q_raw_inc[WIN], "--", lw=1.5, color="#377eb8", label="40–60 Inc. ($U/\\mathrm{Raw}$)" if col == 0 else None)
            ax0.plot(dr_w, q_py_k1[WIN] / q_raw_sig[WIN], "-.", lw=1.4, color="#ff7f00", label="40–60 Sig. ($K=1$)" if col == 0 else None)
            ax0.plot(dr_w, q_py_kr[WIN] / q_raw_sig[WIN], "o-", ms=2.8, lw=1.6, color="#d62728", label=r"40–60 Sig. ($K_{\mathrm{Run2}}$)" if col == 0 else None)
            # Also overlay 20-30 GeV signal ratio
            ys_20 = float(np.sum(u_20 * w) / np.sum(r20 * w))
            k_20 = get_k(summary, sys_name, ctag, 1, t_tag, "pythiaPrior", 2, "k_nom")
            q_20 = norm_win(u_20 - (k_20 * ys_20 * b20 if is_oo else 0.0), w)
            q_20_r = norm_win(r20 - (b20 if is_oo else 0.0), w)
            ax0.plot(dr_w, q_20[WIN] / q_20_r[WIN], "^:", ms=2.6, lw=1.35, color="#984ea3", label=r"20–30 Sig. ($K_{\mathrm{Run2}}$)" if col == 0 else None)
        else:
            ys_dm = float(np.sum(u_dm * w) / np.sum(r40 * w))
            k_dm = get_k(summary, sys_name, ctag, 1, t_tag, "dataMatched", jb_main, "k_nom")
            q_py_inc = norm_win(u_py, w)
            q_dm_inc = norm_win(u_dm, w)
            q_dm_k1 = norm_win(u_dm - (1.0 * ys_dm * b40 if is_oo else 0.0), w)
            q_dm_kr = norm_win(u_dm - (k_dm * ys_dm * b40 if is_oo else 0.0), w)
            ax0.plot(dr_w, q_py_inc[WIN] / q_raw_inc[WIN], ":", lw=1.45, color="0.45", label=r"40–60 PYTHIA ($w_{\mathrm{gen}}$) inc." if col == 0 else None)
            ax0.plot(dr_w, q_dm_inc[WIN] / q_raw_inc[WIN], "--", lw=1.5, color="#377eb8", label=r"40–60 Weighted inc." if col == 0 else None)
            ax0.plot(dr_w, q_dm_k1[WIN] / q_raw_sig[WIN], "-.", lw=1.4, color="#ff7f00", label=r"40–60 Sig. ($K=1$)" if col == 0 else None)
            ax0.plot(dr_w, q_dm_kr[WIN] / q_raw_sig[WIN], "o-", ms=2.8, lw=1.6, color="#d62728", label=r"40–60 Sig. ($K_{\mathrm{Run2}}$)" if col == 0 else None)
            ys_20 = float(np.sum(u_20 * w) / np.sum(r20 * w))
            k_20 = get_k(summary, sys_name, ctag, 1, t_tag, "dataMatched", 2, "k_nom")
            q_20 = norm_win(u_20 - (k_20 * ys_20 * b20 if is_oo else 0.0), w)
            q_20_r = norm_win(r20 - (b20 if is_oo else 0.0), w)
            ax0.plot(dr_w, q_20[WIN] / q_20_r[WIN], "^:", ms=2.6, lw=1.35, color="#984ea3", label=r"20–30 Sig. ($K_{\mathrm{Run2}}$)" if col == 0 else None)

        ax0.axhline(1.0, ls=":", color="0.35"); ax0.set_xscale("log"); ax0.set_xlim(0.0073, 0.398)
        ax0.set_ylim(0.74, 1.30); ax0.set_title(clbl, fontsize=10.8, fontweight="bold")
        if col == 0:
            ax0.set_ylabel(r"Unfolded / Raw shape"); ax0.legend(loc="lower left", fontsize=6.7)

        # Row 1: Reco 40-60 GeV response-matrix composition vs Delta r
        A, M, T = load_mc_AMT(npz, sys_name, ctag, t_tag, prior_mode)
        sl_r = slice(jb_main * N_DR, (jb_main + 1) * N_DR)
        m_row = M[sl_r]
        s_lt = A[sl_r, :jb_main * N_DR].sum(axis=1)
        s_in = A[sl_r, jb_main * N_DR:(jb_main + 1) * N_DR].sum(axis=1)
        s_gt = A[sl_r, (jb_main + 1) * N_DR:].sum(axis=1)
        s_fk = np.maximum(0.0, m_row - (s_lt + s_in + s_gt))
        denom = np.maximum(m_row, 1e-30)

        ax1 = fig.add_subplot(gs[1, col])
        ax1.plot(dr_w, s_in[WIN] / denom[WIN] * 100, "o-", ms=2.6, lw=1.5, color="#1b9e77", label="Diagonal (40–60)" if col == 0 else None)
        ax1.plot(dr_w, s_lt[WIN] / denom[WIN] * 100, "s-", ms=2.6, lw=1.5, color="#e41a1c", label="Feed-in (<40 GeV)" if col == 0 else None)
        ax1.plot(dr_w, s_gt[WIN] / denom[WIN] * 100, "^-", ms=2.6, lw=1.4, color="#377eb8", label="Downward (>60 GeV)" if col == 0 else None)
        ax1.plot(dr_w, s_fk[WIN] / denom[WIN] * 100, "d--", ms=2.6, lw=1.4, color="#984ea3", label="Unmatched (fakes)" if col == 0 else None)
        ax1.set_xscale("log"); ax1.set_xlim(0.0073, 0.398); ax1.set_ylim(0, 100)
        if col == 0:
            ax1.set_ylabel("Reco 40–60 Composition [%]"); ax1.legend(loc="upper right", fontsize=7.0, ncol=2)

        # Row 2: Purity / Truth_Eff transfer shape (anchored at ANCHOR_BIN) vs B_mix/Raw lever arm
        eff_t = A[:, jb_main * N_DR:(jb_main + 1) * N_DR].sum(axis=0) / np.maximum(T[jb_main * N_DR:(jb_main + 1) * N_DR], 1e-30)
        pur_r = s_in / denom
        tr_sh = (pur_r / np.maximum(eff_t, 1e-30))
        tr_sh = tr_sh / max(tr_sh[ANCHOR_BIN], 1e-30)
        bm_f = (b40 / np.maximum(r40, 1e-30)) * 100.0
        bm_20 = (b20 / np.maximum(r20, 1e-30)) * 100.0

        ax2 = fig.add_subplot(gs[2, col])
        ax2.plot(dr_w, tr_sh[WIN], "o-", ms=2.6, lw=1.5, color="#1f78b4", label=r"(Purity/Eff)$_{40-60}$ norm." if col == 0 else None)
        ax2.axhline(1.0, ls=":", color="0.4"); ax2.set_xscale("log"); ax2.set_xlim(0.0073, 0.398); ax2.set_ylim(0.70, 1.30)
        ax2.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax2.set_ylabel("Purity / Truth Eff. (norm. $\\Delta r\\approx 0.06$)", color="#1f78b4")
        ax2r = ax2.twinx()
        ax2r.plot(dr_w, bm_f[WIN], "--", lw=1.45, color="#d62728", label=r"$B_{\mathrm{mix}}/\mathrm{Raw}$ (40–60)" if col == 0 else None)
        ax2r.plot(dr_w, bm_20[WIN], ":", lw=1.45, color="#984ea3", label=r"$B_{\mathrm{mix}}/\mathrm{Raw}$ (20–30)" if col == 0 else None)
        ax2r.set_ylim(0, 65 if t_tag == "T0p5" else 38)
        if col == 3:
            ax2r.set_ylabel(r"$B_{\mathrm{mix}}/\mathrm{Raw}$ [%]", color="#d62728")
        if col == 0:
            l1, lb1 = ax2.get_legend_handles_labels()
            l2, lb2 = ax2r.get_legend_handles_labels()
            ax2.legend(l1 + l2, lb1 + lb2, loc="upper left", fontsize=6.7)

    fname = (
        "Summary6_LowPtBins_LargeDeltaR_ByCentrality_Diagnosis_BeforeWeighting.png"
        if before_only else f"Summary6_LowPtBins_LargeDeltaR_ByCentrality_Diagnosis{suffix}.png"
    )
    out_p = OUT_DIR / fname
    fig.savefig(out_p, dpi=180); plt.close(fig)
    return out_p


def make_posterior_pt_true_plot(npz, t_tag: str, t_lbl: str, suffix: str):
    """P(pT_true | pT_reco in [20-30, 30-40, 40-60, 60-80] GeV, Delta r, c) before & after f(pT),
    retaining Unmatched separately, for small [0.01, 0.05] & large [0.20, 0.40] Delta r + angular tilt Delta P."""
    edges = npz["dr_edges"]; dr_c = 0.5 * (edges[:-1] + edges[1:])
    m_sm = (dr_c >= 0.01) & (dr_c <= 0.05)
    m_lg = (dr_c >= 0.20) & (dr_c <= 0.40)

    fig = plt.figure(figsize=(19.2, 12.6))
    gs = fig.add_gridspec(4, 4, hspace=0.38, wspace=0.22, left=0.055, right=0.985, top=0.90, bottom=0.065)
    fig.suptitle(
        rf"Conditional Posterior $P(p_{{\mathrm{{T}}}}^{{\mathrm{{true}}}} \mid p_{{\mathrm{{T}}}}^{{\mathrm{{reco}}}}, \Delta r, c)$ Before ($w_{{\mathrm{{gen}}}}$) vs. After ($w_{{\mathrm{{gen}}}}\cdot f_{{p_{{\mathrm{{T}}}}}}$) Low-$p_{{\mathrm{{T}}}}$ Weighting  ($n=1,\; {t_lbl}$)",
        fontsize=12.6, fontweight="bold", y=0.96,
    )
    cat_labels = ["<Reco\n(feed-in)", "Diag.\n(same bin)", ">Reco\n(downward)", "Unmatched\n(fakes)"]
    x = np.arange(4); wb = 0.19

    for row, (jb, jlo, jhi) in enumerate(DIAG_BINS):
        for col, (sys_name, ctag, clbl, _) in enumerate(CHANNELS):
            ax = fig.add_subplot(gs[row, col])
            sl_r = slice(jb * N_DR, (jb + 1) * N_DR)

            def get_4probs(prior, mask_dr):
                A_all, M_all, _ = load_mc_AMT(npz, sys_name, ctag, t_tag, prior)
                A = A_all[sl_r, :]
                M = M_all[sl_r]
                tm = float(M[mask_dr].sum())
                if tm <= 0:
                    return np.zeros(4)
                p_lt = float(A[mask_dr, :jb * N_DR].sum()) / tm
                p_in = float(A[mask_dr, jb * N_DR:(jb + 1) * N_DR].sum()) / tm
                p_gt = float(A[mask_dr, (jb + 1) * N_DR:].sum()) / tm
                p_fk = max(0.0, 1.0 - (p_lt + p_in + p_gt))
                return np.array([p_lt, p_in, p_gt, p_fk]) * 100.0

            py_sm = get_4probs("pythiaPrior", m_sm)
            py_lg = get_4probs("pythiaPrior", m_lg)
            dm_sm = get_4probs("dataMatched", m_sm)
            dm_lg = get_4probs("dataMatched", m_lg)

            ax.bar(x - 1.5 * wb, py_sm, wb, color="#9ecae1", edgecolor="#3182bd", label="Before: small $\\Delta r$" if (row == 0 and col == 3) else None)
            ax.bar(x - 0.5 * wb, py_lg, wb, color="#3182bd", label="Before: large $\\Delta r$" if (row == 0 and col == 3) else None)
            ax.bar(x + 0.5 * wb, dm_sm, wb, color="#fcae91", edgecolor="#de2d26", label="After: small $\\Delta r$" if (row == 0 and col == 3) else None)
            ax.bar(x + 1.5 * wb, dm_lg, wb, color="#de2d26", label="After: large $\\Delta r$" if (row == 0 and col == 3) else None)

            ax.set_xticks(x); ax.set_xticklabels(cat_labels if row == 3 else ["", "", "", ""], fontsize=8.0)
            ax.set_ylim(0, 102)
            if row == 0:
                ax.set_title(clbl, fontsize=10.6, fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"Reco {jlo}–{jhi} GeV\nProbability [%]")
            if row == 0 and col == 3:
                ax.legend(loc="upper right", fontsize=6.6, ncol=1)
            # Annotate angular tilt Delta P = P(large) - P(small) for feed-in & unmatched after weighting
            dp_lt = dm_lg[0] - dm_sm[0]
            dp_fk = dm_lg[3] - dm_sm[3]
            ax.text(0.03, 0.95, rf"$\Delta P_{{\mathrm{{feed}}}}={dp_lt:+.1f}\%$, $\Delta P_{{\mathrm{{fake}}}}={dp_fk:+.1f}\%$",
                    transform=ax.transAxes, va="top", fontsize=7.2,
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="0.75", alpha=0.88))

    out_p = OUT_DIR / f"P_pTtrue_given_recoLowPt_BeforeAfter_Weighting_ByCentrality{suffix}.png"
    fig.savefig(out_p, dpi=180); plt.close(fig)
    return out_p


def make_component_reversion_and_factorial_plots(npz):
    """Figures 14, 15, 16, 17: Component reversion, 2x2 factorial + interaction I_LS, exact 4-term accounting,
    and unmatched handleFakes=False vs handleFakes=True check across 20-30, 30-40, 40-60, 60-80 GeV."""
    edges = npz["dr_edges"]; w = np.diff(edges); dr_w = 0.5 * (edges[:-1] + edges[1:])[WIN]
    t_tag = "T2p0"
    b_hi = 26  # Delta r ~ 0.371 (last bin in WIN)

    # --- Fig 14: Component Reversion Attribution across 4 low-pT bins x 4 channels ---
    fig14 = plt.figure(figsize=(19.2, 12.2))
    gs14 = fig14.add_gridspec(4, 4, hspace=0.34, wspace=0.22, left=0.055, right=0.985, top=0.90, bottom=0.06)
    fig14.suptitle(
        r"Inclusive Unfolded Shape Component-Reversion Attribution ($f(p_{\mathrm{T}}) \to 1$ per Truth Group) — Low-$p_{\mathrm{T}}$ Bins ($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}}>2$ GeV)",
        fontsize=12.4, fontweight="bold", y=0.96,
    )
    styles14 = [
        ("11_full", "Full Weighted (11)", "#d62728", "-", "o"),
        ("01_revL", "Revert <bin feed-in (01)", "#1b9e77", "--", None),
        ("10_revS", "Revert diagonal (10)", "#377eb8", "-.", None),
        ("revH", "Revert >bin downward", "#984ea3", ":", None),
        ("revF", "Revert unmatched fakes", "#ff7f00", ":", None),
        ("pythia_all", "PYTHIA all ($w_{\\mathrm{gen}}$)", "0.20", "--", None),
    ]
    for row, (jb, jlo, jhi) in enumerate(DIAG_BINS):
        for col, (sys_name, ctag, clbl, _) in enumerate(CHANNELS):
            ax = fig14.add_subplot(gs14[row, col])
            raw = npz[f"raw_d__{sys_name}__{ctag}__n1__{t_tag}__J{jb}"]
            q_raw = norm_win(raw, w)
            for vkey, lbl, clr, ls, mkr in styles14:
                u = npz[f"comp__{sys_name}__{ctag}__{t_tag}__J{jb}__{vkey}"]
                qu = norm_win(u, w)
                ax.plot(dr_w, qu[WIN] / q_raw[WIN], (mkr or "") + ls, ms=2.4, lw=1.4, color=clr,
                        label=lbl if (row == 0 and col == 0) else None)
            ax.axhline(1.0, ls=":", color="0.4"); ax.set_xscale("log"); ax.set_xlim(0.0073, 0.398); ax.set_ylim(0.84, 1.18)
            if row == 0: ax.set_title(clbl, fontweight="bold")
            if col == 0: ax.set_ylabel(f"{jlo}–{jhi} GeV\n$U_{{\\mathrm{{inc}}}} / \\mathrm{{Raw}}_{{\\mathrm{{inc}}}}$")
            if row == 3: ax.set_xlabel(r"$\Delta r$")
            if row == 0 and col == 0: ax.legend(loc="lower left", fontsize=6.4, ncol=2)
    out14 = OUT_DIR / "Summary6_LowPtBins_InclusiveUnfolded_ComponentReversion_ByCentrality.png"
    fig14.savefig(out14, dpi=180); plt.close(fig14)

    # --- Fig 15: 2x2 Factorial Four-Run q_v & Interaction I_LS ---
    fig15 = plt.figure(figsize=(19.2, 12.2))
    gs15 = fig15.add_gridspec(4, 4, hspace=0.35, wspace=0.22, left=0.055, right=0.985, top=0.90, bottom=0.06)
    fig15.suptitle(
        r"$2\times 2$ Factorial Unfolding Cross-Check (Feed-in $L$ vs. Diagonal $S$) & Interaction $I_{LS} = (q_{11}-q_{01})-(q_{10}-q_{00})$",
        fontsize=12.4, fontweight="bold", y=0.96,
    )
    for row, (jb, jlo, jhi) in enumerate(DIAG_BINS):
        for col, (sys_name, ctag, clbl, _) in enumerate(CHANNELS):
            ax = fig15.add_subplot(gs15[row, col])
            raw = npz[f"raw_d__{sys_name}__{ctag}__n1__{t_tag}__J{jb}"]
            qr = norm_win(raw, w)[WIN]
            q11 = norm_win(npz[f"comp__{sys_name}__{ctag}__{t_tag}__J{jb}__11_full"], w)[WIN] / qr
            q01 = norm_win(npz[f"comp__{sys_name}__{ctag}__{t_tag}__J{jb}__01_revL"], w)[WIN] / qr
            q10 = norm_win(npz[f"comp__{sys_name}__{ctag}__{t_tag}__J{jb}__10_revS"], w)[WIN] / qr
            q00 = norm_win(npz[f"comp__{sys_name}__{ctag}__{t_tag}__J{jb}__00_revLS"], w)[WIN] / qr
            I_ls = (q11 - q01) - (q10 - q00)
            ax.plot(dr_w, (q11 - q00) * 100, "k-", lw=1.8, label=r"$q_{11}-q_{00}$ (Total $L+S$)" if (row == 0 and col == 0) else None)
            ax.plot(dr_w, (q11 - q01) * 100, "-", color="#e41a1c", lw=1.4, label=r"$q_{11}-q_{01}$ ($L$ feed-in)" if (row == 0 and col == 0) else None)
            ax.plot(dr_w, (q11 - q10) * 100, "--", color="#377eb8", lw=1.4, label=r"$q_{11}-q_{10}$ ($S$ diagonal)" if (row == 0 and col == 0) else None)
            ax.plot(dr_w, I_ls * 100, ":", color="#4daf4a", lw=1.6, label=r"Interaction $I_{LS}$" if (row == 0 and col == 0) else None)
            ax.axhline(0.0, ls=":", color="0.4"); ax.set_xscale("log"); ax.set_xlim(0.0073, 0.398); ax.set_ylim(-14, 14)
            if row == 0: ax.set_title(clbl, fontweight="bold")
            if col == 0: ax.set_ylabel(f"{jlo}–{jhi} GeV\nShift [pct pts]")
            if row == 3: ax.set_xlabel(r"$\Delta r$")
            if row == 0 and col == 0: ax.legend(loc="upper left", fontsize=6.5, ncol=2)
    out15 = OUT_DIR / "Factorial2x2_LowPtBins_FourRun_qv_and_Interaction_ByCentrality.png"
    fig15.savefig(out15, dpi=180); plt.close(fig15)

    # --- Fig 16: Exact 4-Term Accounting Bar Chart at Large Delta r (dR = 0.371) ---
    fig16 = plt.figure(figsize=(17.5, 9.6))
    gs16 = fig16.add_gridspec(2, 2, hspace=0.34, wspace=0.22, left=0.065, right=0.98, top=0.89, bottom=0.08)
    fig16.suptitle(
        r"Exact 4-Term Accounting of Large-$\Delta r$ ($\Delta r = 0.37$) Shift From PYTHIA ($w_{\mathrm{gen}}$) to Weighted ($w_{\mathrm{gen}}\cdot f_{p_{\mathrm{T}}}$)",
        fontsize=12.4, fontweight="bold", y=0.96,
    )
    x4 = np.arange(4); wb = 0.16
    for idx_b, (jb, jlo, jhi) in enumerate(DIAG_BINS):
        ax = fig16.add_subplot(gs16[idx_b // 2, idx_b % 2])
        tot, dL, dS, dH, dI = [], [], [], [], []
        for sys_name, ctag, _, _ in CHANNELS:
            qr = norm_win(npz[f"raw_d__{sys_name}__{ctag}__n1__{t_tag}__J{jb}"], w)[b_hi]
            def val(k): return norm_win(npz[f"comp__{sys_name}__{ctag}__{t_tag}__J{jb}__{k}"], w)[b_hi] / qr * 100.0
            v11, v01, v10, v00, vp = val("11_full"), val("01_revL"), val("10_revS"), val("00_revLS"), val("pythia_all")
            tot.append(v11 - vp)
            dL.append(v11 - v01)
            dS.append(v11 - v10)
            dH.append(v00 - vp)
            dI.append(-((v11 - v01) - (v10 - v00)))
        ax.bar(x4 - 2 * wb, tot, wb, color="0.20", label="Total (Weighted - PYTHIA)" if idx_b == 0 else None)
        ax.bar(x4 - 1 * wb, dL, wb, color="#e41a1c", label="Feed-in ($L$)" if idx_b == 0 else None)
        ax.bar(x4 + 0 * wb, dS, wb, color="#377eb8", label="Diagonal ($S$)" if idx_b == 0 else None)
        ax.bar(x4 + 1 * wb, dH, wb, color="#984ea3", label="Higher bins ($H$)" if idx_b == 0 else None)
        ax.bar(x4 + 2 * wb, dI, wb, color="#4daf4a", label="$-I_{LS}$ interaction" if idx_b == 0 else None)
        ax.axhline(0.0, color="0.3", lw=1.0)
        ax.set_xticks(x4); ax.set_xticklabels([c[2] for c in CHANNELS])
        ax.set_ylabel("Shift at $\\Delta r=0.37$ [pct pts]")
        ax.set_title(f"{jlo} < $p_{{\\mathrm{{T}}}}^{{\\mathrm{{jet}}}}$ < {jhi} GeV", fontweight="bold")
        if idx_b == 0: ax.legend(loc="best", fontsize=7.6, ncol=2)
    out16 = OUT_DIR / "Factorial2x2_LowPtBins_ExactAccounting_Terms_ByCentrality.png"
    fig16.savefig(out16, dpi=180); plt.close(fig16)

    # --- Fig 17: Unmatched Before & After Normalization Check (handleFakes=False vs handleFakes=True) ---
    fig17 = plt.figure(figsize=(18.5, 11.4))
    gs17 = fig17.add_gridspec(4, 4, hspace=0.36, wspace=0.22, left=0.055, right=0.985, top=0.89, bottom=0.06)
    fig17.suptitle(
        r"Unmatched Fakes Audit Across Low-$p_{\mathrm{T}}$ Bins: `handleFakes=False` (Nominal DATA) vs. `handleFakes=True` Before & After Norm.",
        fontsize=12.4, fontweight="bold", y=0.96,
    )
    for row, (jb, jlo, jhi) in enumerate(DIAG_BINS):
        for col, (sys_name, ctag, clbl, _) in enumerate(CHANNELS):
            ax = fig17.add_subplot(gs17[row, col])
            u_11_hf0 = npz[f"comp__{sys_name}__{ctag}__{t_tag}__J{jb}__11_full_hf0"]
            u_rf_hf0 = npz[f"comp__{sys_name}__{ctag}__{t_tag}__J{jb}__revF_hf0"]
            u_11_hf1 = npz[f"comp__{sys_name}__{ctag}__{t_tag}__J{jb}__11_full_hf1"]
            u_rf_hf1 = npz[f"comp__{sys_name}__{ctag}__{t_tag}__J{jb}__revF_hf1"]

            # Pre-norm ratios & post-norm shape ratio
            r_rev_hf0 = u_rf_hf0[WIN] / np.maximum(u_11_hf0[WIN], 1e-30)
            r_hf1_pre = u_11_hf1[WIN] / np.maximum(u_11_hf0[WIN], 1e-30)
            r_hf1_sh = norm_win(u_11_hf1, w)[WIN] / np.maximum(norm_win(u_11_hf0, w)[WIN], 1e-30)
            r_rev_hf1 = norm_win(u_rf_hf1, w)[WIN] / np.maximum(norm_win(u_11_hf1, w)[WIN], 1e-30)

            ax.plot(dr_w, r_rev_hf0, "k-", lw=1.6, label="revF/full (hf=False, pre-norm)" if (row == 0 and col == 0) else None)
            ax.plot(dr_w, r_hf1_pre, "--", color="#e41a1c", lw=1.5, label="hf=True / hf=False (pre-norm)" if (row == 0 and col == 0) else None)
            ax.plot(dr_w, r_hf1_sh, "o-", ms=2.5, color="#377eb8", lw=1.4, label="hf=True / hf=False (shape)" if (row == 0 and col == 0) else None)
            ax.plot(dr_w, r_rev_hf1, ":", color="#4daf4a", lw=1.5, label="revF/full (hf=True, shape)" if (row == 0 and col == 0) else None)
            ax.axhline(1.0, ls=":", color="0.4"); ax.set_xscale("log"); ax.set_xlim(0.0073, 0.398); ax.set_ylim(0.68, 1.15)
            if row == 0: ax.set_title(clbl, fontweight="bold")
            if col == 0: ax.set_ylabel(f"{jlo}–{jhi} GeV\nRatio")
            if row == 3: ax.set_xlabel(r"$\Delta r$")
            if row == 0 and col == 0: ax.legend(loc="lower left", fontsize=6.2)
    out17 = OUT_DIR / "Unmatched_LowPtBins_BeforeNormalization_Check_ByCentrality.png"
    fig17.savefig(out17, dpi=180); plt.close(fig17)

    return [out14, out15, out16, out17]


def main() -> None:
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    npz = np.load(str(CACHE_DIR / "lowpt_data_unfolding_bundle.npz"))
    summary = json.loads((CACHE_DIR / "lowpt_data_summary.json").read_text())

    saved = []
    # Copy the 4 already-low-pT-native jetQA/DATA PNGs directly into figures/unfolding/lowpt_weighted/DATA/
    for fname in (
        "inclusiveJetPt_OO_ppZB_ppHardProbes_DATA.png",
        "inclusiveJetPt_LowPt20to200_WeightFit_OO_ppZB.png",
        "rawEEC_OO_vs_ppZB_n1_pTtrk2GeV.png",
        "rawEEC_OO_vs_ppZB_n2_lowTrkPt_and_ppHPcheck.png",
    ):
        src = JETQA_DIR / fname
        if src.is_file():
            dst = OUT_DIR / fname
            shutil.copy2(src, dst)
            saved.append(dst)

    print("[diag suite] Generating Before/After Weighting plots (Summary6 + ByCentrality OO)...", flush=True)
    saved.extend(make_weighting_before_after_plots(npz, summary))

    print("[diag suite] Generating Run-2 PbPb Background Method plots (T2p0, T1p0 & T0p5)...", flush=True)
    saved.append(make_run2_background_method_plot(npz, summary, "T2p0", r"p_{\mathrm{T}}^{\mathrm{trk}} > 2.0\;\mathrm{GeV}", ""))
    saved.append(make_run2_background_method_plot(npz, summary, "T1p0", r"p_{\mathrm{T}}^{\mathrm{trk}} > 1.0\;\mathrm{GeV}", "_pTtrk1p0"))
    saved.append(make_run2_background_method_plot(npz, summary, "T0p5", r"p_{\mathrm{T}}^{\mathrm{trk}} > 0.5\;\mathrm{GeV}", "_pTtrk0p5"))

    print("[diag suite] Generating Large-Delta r Diagnosis plots (After T2p0/T1p0/T0p5, Before T2p0)...", flush=True)
    saved.append(make_large_dr_diagnosis(npz, summary, "T2p0", r"p_{\mathrm{T}}^{\mathrm{trk}} > 2.0\;\mathrm{GeV}", "", before_only=False))
    saved.append(make_large_dr_diagnosis(npz, summary, "T1p0", r"p_{\mathrm{T}}^{\mathrm{trk}} > 1.0\;\mathrm{GeV}", "_pTtrk1p0", before_only=False))
    saved.append(make_large_dr_diagnosis(npz, summary, "T0p5", r"p_{\mathrm{T}}^{\mathrm{trk}} > 0.5\;\mathrm{GeV}", "_pTtrk0p5", before_only=False))
    saved.append(make_large_dr_diagnosis(npz, summary, "T2p0", r"p_{\mathrm{T}}^{\mathrm{trk}} > 2.0\;\mathrm{GeV}", "", before_only=True))

    print("[diag suite] Generating Posterior P(pT_true | pT_reco, Delta r, c) plots (T2p0, T1p0 & T0p5)...", flush=True)
    saved.append(make_posterior_pt_true_plot(npz, "T2p0", r"p_{\mathrm{T}}^{\mathrm{trk}} > 2.0\;\mathrm{GeV}", ""))
    saved.append(make_posterior_pt_true_plot(npz, "T1p0", r"p_{\mathrm{T}}^{\mathrm{trk}} > 1.0\;\mathrm{GeV}", "_pTtrk1p0"))
    saved.append(make_posterior_pt_true_plot(npz, "T0p5", r"p_{\mathrm{T}}^{\mathrm{trk}} > 0.5\;\mathrm{GeV}", "_pTtrk0p5"))

    print("[diag suite] Generating Component Reversion, 2x2 Factorial, Accounting, & Unmatched Check plots...", flush=True)
    saved.extend(make_component_reversion_and_factorial_plots(npz))

    for name in (
        "Run2PbPb_BackgroundMethod_LowPtBins_OO.png",
        "P_pTtrue_given_recoLowPt_BeforeAfter_Weighting_ByCentrality.png",
        "Factorial2x2_LowPtBins_FourRun_qv_and_Interaction_ByCentrality.png",
    ):
        src = OUT_DIR / name
        if src.is_file():
            shutil.copy2(src, ARTIFACT_DIR / f"lowpt_DATA_{name}")

    print(f"[diag suite] DONE: {len(saved)} PNGs written to {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
