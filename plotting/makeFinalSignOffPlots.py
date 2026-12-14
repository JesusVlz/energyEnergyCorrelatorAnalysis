#!/usr/bin/env python3
"""Generate the 13-figure Run-3 OO & ppRef (5.36 TeV, |eta_jet| < 1.6) Final Physics Sign-Off PNG Suite
strictly aligned with AN-2023/081 v13 systematic uncertainty definitions and OO L2Relative_AK4PF_OO_V1.txt JEC.

STRICTLY PNG ONLY (.png) — zero .pdf files are created.
Follows AN-2023/081 v13 visual conventions:
  - Statistical uncertainties: error bars
  - Systematics uncorrelated in Delta r (kUncorrelatedInDeltaR): open boxes
  - Systematics correlated in Delta r (kCorrelatedInDeltaR): shaded band
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
from matplotlib.collections import PatchCollection
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
PR7_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws")
CACHE_DIR = REPO / "projected" / "final_signoff_eta1p6"
FIG_DIR = REPO / "figures" / "final_signoff_eta1p6"

WIN = slice(4, 27)
JET_BINS_5 = [
    ("J3", "30–40 GeV"),
    ("J4", "40–60 GeV"),
    ("J5", "60–80 GeV"),
    ("J6", "80–100 GeV"),
    ("J7", "100–200 GeV"),
]


def setup_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 9.5,
        "axes.labelsize": 10.5,
        "axes.titlesize": 10.2,
        "axes.linewidth": 1.1,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.framealpha": 0.88,
        "legend.edgecolor": "#d8d8d8",
        "legend.fontsize": 7.8,
    })


def format_dr_axis(ax, show_xlabel: bool = True, add_unity: bool = True) -> None:
    ax.set_xscale("log")
    ax.set_xlim(0.0068, 0.43)
    ax.xaxis.set_major_locator(mticker.FixedLocator([0.01, 0.1]))
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
    if show_xlabel:
        ax.set_xlabel(r"$\Delta r$")
    if add_unity:
        ax.axhline(1.0, color="#444444", lw=0.95, ls="--", zorder=1)
    ax.grid(True, which="major", alpha=0.18, lw=0.6)


def draw_step_band(ax, edges_w: np.ndarray, y: np.ndarray, yerr: np.ndarray, color: str, alpha: float = 0.23, label: str | None = None, zorder: float = 2.0) -> None:
    lo = np.append(y - yerr, (y - yerr)[-1])
    hi = np.append(y + yerr, (y + yerr)[-1])
    ax.fill_between(edges_w, lo, hi, step="post", color=color, alpha=alpha, lw=0.0, label=label, zorder=zorder)


def draw_uncorr_boxes(ax, edges_w: np.ndarray, y: np.ndarray, yerr_uncorr: np.ndarray, color: str, lw: float = 0.85, alpha: float = 0.80, zorder: float = 3.2) -> None:
    """Draw open rectangular boxes per Delta-r bin for kUncorrelatedInDeltaR systematics (AN-2023/081 Sec. 9.7 & 10)."""
    rects = []
    for i in range(len(y)):
        if yerr_uncorr[i] <= 0.0:
            continue
        x0 = edges_w[i] * 1.03
        x1 = edges_w[i + 1] / 1.03
        rects.append(Rectangle((x0, y[i] - yerr_uncorr[i]), max(x1 - x0, 1e-6), 2.0 * yerr_uncorr[i]))
    if rects:
        pc = PatchCollection(rects, facecolor="none", edgecolor=color, linewidths=lw, alpha=alpha, zorder=zorder)
        ax.add_collection(pc)


def save_png(fig, name: str, artifact_dir: Path | None) -> Path:
    assert name.endswith(".png") and not name.endswith(".pdf")
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    out = FIG_DIR / name
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    if artifact_dir is not None and artifact_dir.is_dir():
        shutil.copy2(out, artifact_dir / name)
    print(f"[saved-png] {out}", flush=True)
    return out


# ==============================================================================
# Fig 1: AN Sec. 8 OOMC HiForest MixingLookupTable Closure vs AN Sec. 9 Syst Band
# ==============================================================================

def make_fig1_oomc_closure(npz, clos_npz, clos_sum: dict, edges_w: np.ndarray, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    fig, axes = plt.subplots(3, 5, figsize=(19.2, 10.2), sharex=True)
    fig.subplots_adjust(wspace=0.16, hspace=0.17, top=0.90, bottom=0.07, left=0.055, right=0.99)

    for col, (jk, jlbl) in enumerate(JET_BINS_5):
        # Row 0: Stage A — GenGen S_mix = N(T - B_mix) / PP across track thresholds & centralities
        ax0 = axes[0, col]
        ax0.axhspan(0.99, 1.01, color="#cccccc", alpha=0.28, zorder=0.5)
        r_gg_05 = clos_npz[f"r_gg_n1__C0-90_incl__T0p5__{jk}"][WIN]
        se_gg_05 = clos_npz[f"se_gg_n1__C0-90_incl__T0p5__{jk}"][WIN]
        r_gg_10 = clos_npz[f"r_gg_n1__C0-90_incl__T1p0__{jk}"][WIN]
        se_gg_10 = clos_npz[f"se_gg_n1__C0-90_incl__T1p0__{jk}"][WIN]
        r_gg_20 = clos_npz[f"r_gg_n1__C0-90_incl__T2p0__{jk}"][WIN]
        se_gg_20 = clos_npz[f"se_gg_n1__C0-90_incl__T2p0__{jk}"][WIN]
        r_gg_c0 = clos_npz[f"r_gg_n1__C0-30__T1p0__{jk}"][WIN]
        se_gg_c0 = clos_npz[f"se_gg_n1__C0-30__T1p0__{jk}"][WIN]

        ax0.errorbar(centers_w * 0.975, r_gg_05, yerr=se_gg_05, fmt="o", color="#1b9e77", ms=3.9, lw=0.95,
                     label=r"GenGen $\mathcal{N}(T-B_{\mathrm{mix}})/\mathrm{PP}$ (0–90%, $>0.5$)" if col == 0 else None)
        ax0.errorbar(centers_w * 0.995, r_gg_10, yerr=se_gg_10, fmt="s", color="#0b4f8a", ms=3.7, lw=0.95,
                     label=r"GenGen $\mathcal{N}(T-B_{\mathrm{mix}})/\mathrm{PP}$ (0–90%, $>1.0$)" if col == 0 else None)
        ax0.errorbar(centers_w * 1.015, r_gg_20, yerr=se_gg_20, fmt="D", color="#7570b3", ms=3.4, lw=0.9,
                     label=r"GenGen $\mathcal{N}(T-B_{\mathrm{mix}})/\mathrm{PP}$ (0–90%, $>2.0$)" if col == 0 else None)
        ax0.errorbar(centers_w * 1.03, r_gg_c0, yerr=se_gg_c0, fmt="^", mfc="none", mec="#d95f02", ecolor="#d95f02", ms=3.8, lw=0.9,
                     label=r"GenGen $\mathcal{N}(T-B_{\mathrm{mix}})/\mathrm{PP}$ (0–30%, $>1.0$)" if col == 0 else None)
        format_dr_axis(ax0, show_xlabel=False)
        ax0.set_ylim(0.92, 1.075)
        ax0.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
        st_a = clos_sum["C0-90_incl"]["T0p5"][jk]
        st_a1 = clos_sum["C0-90_incl"]["T1p0"][jk]
        ax0.text(0.04, 0.06, f"UE/Tot(>0.5)={st_a['Btrue_over_Total_pct']:.1f}%\nRMS(>0.5)={st_a['GenGen_Smix_vs_PP_rms_nonclosure_pct']:.2f}%, (>1)={st_a1['GenGen_Smix_vs_PP_rms_nonclosure_pct']:.2f}%",
                 transform=ax0.transAxes, fontsize=7.3, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#dddddd", alpha=0.88))
        if col == 0:
            ax0.set_ylabel("Stage A: GenGen\nExtracted / PP Truth")
            ax0.legend(loc="upper left", fontsize=6.7)

        # Row 1: Stage B — RecoGen Unfolding vs PP Truth overlaid with AN Sec. 9 Total Systematic Band (AN Sec. 9.6 check!)
        ax1 = axes[1, col]
        q_oo1 = np.maximum(npz[f"q__noCentSel__n1__T1p0__{jk}"][WIN], 1e-30)
        sy_oo1 = npz[f"syst_tot__noCentSel__n1__T1p0__{jk}"][WIN] / q_oo1
        draw_step_band(ax1, edges_w, np.ones_like(sy_oo1), sy_oo1, "#e41a1c", alpha=0.18,
                       label="AN Sec. 9 OO Syst. Band (>1 GeV)" if col == 0 else None, zorder=1.0)
        rg_inc_05 = np.clip(clos_npz[f"r_rg_n1__C0-90_incl__T0p5__{jk}"][WIN], 0.885, 1.115)
        se_rg_05 = np.minimum(clos_npz[f"se_rg_n1__C0-90_incl__T0p5__{jk}"][WIN], 0.08)
        rg_inc_10 = np.clip(clos_npz[f"r_rg_n1__C0-90_incl__T1p0__{jk}"][WIN], 0.885, 1.115)
        se_rg_10 = np.minimum(clos_npz[f"se_rg_n1__C0-90_incl__T1p0__{jk}"][WIN], 0.08)
        rg_p50_10 = np.clip(clos_npz[f"r_rg_n1__C50-90__T1p0__{jk}"][WIN], 0.885, 1.115)
        se_p50_10 = np.minimum(clos_npz[f"se_rg_n1__C50-90__T1p0__{jk}"][WIN], 0.08)

        ax1.errorbar(centers_w * 0.98, rg_inc_05, yerr=se_rg_05, fmt="o", color="#0b4f8a", ms=4.0, lw=1.0,
                     label=r"RecoGen Unf./PP (0–90% Incl., $>0.5$)" if col == 0 else None)
        ax1.errorbar(centers_w * 1.005, rg_inc_10, yerr=se_rg_10, fmt="s", color="#d95f02", ms=3.8, lw=0.95,
                     label=r"RecoGen Unf./PP (0–90% Incl., $>1.0$)" if col == 0 else None)
        ax1.errorbar(centers_w * 1.025, rg_p50_10, yerr=se_p50_10, fmt="^", color="#2ca02c", ms=3.7, lw=0.9,
                     label=r"RecoGen Unf./PP (50–90% Periph., $>1.0$)" if col == 0 else None)
        format_dr_axis(ax1, show_xlabel=False)
        ax1.set_ylim(0.88, 1.12)
        st_b = clos_sum["C0-90_incl"]["T0p5"][jk]
        st_b1 = clos_sum["C0-90_incl"]["T1p0"][jk]
        ax1.text(0.04, 0.06, f"Wide bias(>0.5)={st_b['RecoGen_Unfolded_vs_PP_n1_wide_bias_pct']:+.2f}%\nWide bias(>1.0)={st_b1['RecoGen_Unfolded_vs_PP_n1_wide_bias_pct']:+.2f}%",
                 transform=ax1.transAxes, fontsize=7.4, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#dddddd", alpha=0.88))
        if col == 0:
            ax1.set_ylabel("Stage B: RecoGen Unf.\nUnfolded / PP Truth")
            ax1.legend(loc="upper left", fontsize=6.6)

        # Row 2: Stage C — Full C++ RecoReco + PairTable + MixingLookupTable Unfolded vs GenGen PP
        ax2 = axes[2, col]
        draw_step_band(ax2, edges_w, np.ones_like(sy_oo1), sy_oo1, "#e41a1c", alpha=0.18,
                       label="AN Sec. 9 OO Syst. Band (>1 GeV)" if col == 0 else None, zorder=1.0)
        rr_inc_05 = np.clip(clos_npz[f"r_rr_n1__C0-90_incl__T0p5__{jk}"][WIN], 0.855, 1.145)
        rr_inc_10 = np.clip(clos_npz[f"r_rr_n1__C0-90_incl__T1p0__{jk}"][WIN], 0.855, 1.145)
        rr_inc_20 = np.clip(clos_npz[f"r_rr_n1__C0-90_incl__T2p0__{jk}"][WIN], 0.855, 1.145)

        ax2.plot(centers_w * 0.98, rr_inc_05, "o-", color="#1f77b4", ms=3.9, lw=1.1,
                 label=r"RecoReco+PairTbl Unf./PP (Incl., $>0.5$)" if col == 0 else None)
        ax2.plot(centers_w, rr_inc_10, "s-", color="#2ca02c", ms=3.7, lw=1.1,
                 label=r"RecoReco+PairTbl Unf./PP (Incl., $>1.0$)" if col == 0 else None)
        ax2.plot(centers_w * 1.02, rr_inc_20, "^--", color="#d62728", ms=3.7, lw=1.0,
                 label=r"RecoReco+PairTbl Unf./PP (Incl., $>2.0$)" if col == 0 else None)
        format_dr_axis(ax2, show_xlabel=True)
        ax2.set_ylim(0.85, 1.15)
        st_c05 = clos_sum["C0-90_incl"]["T0p5"][jk]
        st_c10 = clos_sum["C0-90_incl"]["T1p0"][jk]
        ax2.text(0.04, 0.06, f"32-Forest End-to-End:\nRMS(>0.5)={st_c05['RecoReco_64forest_Unfolded_vs_PP_n1_rms_nonclosure_pct']:.2f}%, (>1)={st_c10['RecoReco_64forest_Unfolded_vs_PP_n1_rms_nonclosure_pct']:.2f}%",
                 transform=ax2.transAxes, fontsize=7.3, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#dddddd", alpha=0.88))
        if col == 0:
            ax2.set_ylabel("Stage C: RecoReco+Pair\nUnfolded / PP Truth")
            ax2.legend(loc="upper left", fontsize=6.6)

    fig.suptitle(
        r"AN-2023/081 Sec. 8 & 9.6 — Embedded OOMC + HIJING Donor MixingLookupTable Closure Check vs. Sec. 9 Systematic Band ($|\eta_{\mathrm{jet}}| < 1.6$, No Extra MC Non-Closure Added)",
        fontsize=11.1, fontweight="bold", y=0.965,
    )
    save_png(fig, "Fig1_OOMC_HiForest_MixingLookupTable_Closure_eta1p6.png", artifact_dir)


# ==============================================================================
# Fig 2: Joint Event/Donor Block-Resampled Covariance Diagnostics (B=50)
# ==============================================================================

def make_fig2_block_covariances(npz, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(18.6, 9.4))
    fig.subplots_adjust(wspace=0.36, hspace=0.26, top=0.90, bottom=0.08, left=0.055, right=0.985)

    ticks_i = [0, 6, 12, 18, 22]

    ax_a = axes[0, 0]
    cmat_nc = npz["corr_q_jk__noCentSel__n1__T1p0__J45"]
    im_a = ax_a.imshow(cmat_nc, origin="lower", cmap="RdBu_r", vmin=-0.65, vmax=1.0, aspect="auto")
    plt.colorbar(im_a, ax=ax_a, fraction=0.046, pad=0.03, label=r"$\widehat{\mathrm{Corr}}_{\mathrm{JK}}(q_i, q_j)$")
    ax_a.set_xticks(ticks_i)
    ax_a.set_xticklabels([f"{centers_w[i]:.3g}" for i in ticks_i])
    ax_a.set_yticks(ticks_i)
    ax_a.set_yticklabels([f"{centers_w[i]:.3g}" for i in ticks_i])
    ax_a.set_xlabel(r"$\Delta r_j$")
    ax_a.set_ylabel(r"$\Delta r_i$")
    ax_a.set_title("(a) OO 0–100% NoCentSel [40–80 GeV]\nEmpirical B=50 Block Correlation", fontweight="bold")

    ax_b = axes[0, 1]
    cmat_c0 = npz["corr_q_jk__C0-30__n1__T1p0__J3"]
    im_b = ax_b.imshow(cmat_c0, origin="lower", cmap="RdBu_r", vmin=-0.65, vmax=1.0, aspect="auto")
    plt.colorbar(im_b, ax=ax_b, fraction=0.046, pad=0.03, label=r"$\widehat{\mathrm{Corr}}_{\mathrm{JK}}(q_i, q_j)$")
    ax_b.set_xticks(ticks_i)
    ax_b.set_xticklabels([f"{centers_w[i]:.3g}" for i in ticks_i])
    ax_b.set_yticks(ticks_i)
    ax_b.set_yticklabels([f"{centers_w[i]:.3g}" for i in ticks_i])
    ax_b.set_xlabel(r"$\Delta r_j$")
    ax_b.set_ylabel(r"$\Delta r_i$")
    ax_b.set_title("(b) OO 0–30% [30–40 GeV]\nEmpirical B=50 Block Correlation", fontweight="bold")

    ax_c = axes[0, 2]
    for tag, lbl, col, ls in [
        ("noCentSel__n1__T1p0__J3", "OO 0–100% [30–40 GeV]", "#0b4f8a", "-"),
        ("noCentSel__n1__T1p0__J45", "OO 0–100% [40–80 GeV]", "#1f77b4", "--"),
        ("C0-30__n1__T1p0__J3", "OO 0–30% [30–40 GeV]", "#d95f02", "-"),
        ("ppRef__n1__T1p0__J3", "ppRef [30–40 GeV]", "#2ca02c", "-."),
        ("ppRef__n1__T1p0__J7", "ppRef [100–200 GeV]", "#7570b3", ":"),
    ]:
        ax_c.plot(centers_w, npz[f"rho_RB__{tag}"][WIN], lw=1.4, ls=ls, color=col, label=lbl)
    ax_c.axhline(0.0, color="#444444", lw=0.9, ls="--")
    ax_c.axhspan(-0.35, 0.35, color="#dddddd", alpha=0.22, label=r"Prior parametric bound $|\rho_{RB}| \leq 0.35$")
    format_dr_axis(ax_c, show_xlabel=True, add_unity=False)
    ax_c.set_ylim(-0.45, 1.05)
    ax_c.set_ylabel(r"Empirical $\hat{\rho}_{RB}(\Delta r)$")
    ax_c.set_title(r"(c) Measured Signal–Background $\hat{\rho}_{RB}(\Delta r)$", fontweight="bold")
    ax_c.legend(loc="upper left", fontsize=7.2)

    panels = [
        (axes[1, 0], "noCentSel", "(d) OO 0–100% NoCentSel (5.63B ev, 5,909 shards)"),
        (axes[1, 1], "C0-30", "(e) OO 0–30% Central (5,909 shards)"),
        (axes[1, 2], "ppRef", "(f) ppRef ZeroBias0..16 (8.04B ev, 4,001 shards)"),
    ]
    colors_j = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"]
    for ax, ch_k, title in panels:
        for (jk, jlbl), col in zip(JET_BINS_5, colors_j):
            sb = npz[f"stat_blk__{ch_k}__n1__T0p5__{jk}"][WIN]
            st = npz[f"stat_thn__{ch_k}__n1__T0p5__{jk}"][WIN]
            rat = sb / np.maximum(st, 1e-30)
            med = float(np.median(rat))
            ax.plot(centers_w, rat, "o-", ms=3.4, lw=1.15, color=col, label=f"{jlbl} (med {med:.2f}x)")
        format_dr_axis(ax, show_xlabel=True, add_unity=True)
        ax.set_ylim(0.72, 1.48)
        ax.set_ylabel(r"$\sigma_{\mathrm{block,JK}}(q) \; / \; \sigma_{\mathrm{THnSparseD}}(q)$")
        ax.set_title(title, fontweight="bold", fontsize=9.8)
        ax.legend(loc="upper left", fontsize=7.3)

    fig.suptitle(
        r"Statistical Covariance Diagnostics — Empirical $B=50$ Joint Event/Donor Block-Resampled Unfolded Covariances Across 9,910 Shards ($|\eta_{\mathrm{jet}}| < 1.6,\; p_{\mathrm{T}}^{\mathrm{trk}} \geq 0.5$ GeV)",
        fontsize=11.3, fontweight="bold", y=0.968,
    )
    save_png(fig, "Fig2_Joint_EventDonor_BlockResampled_Covariance_Diagnostics_eta1p6.png", artifact_dir)


# ==============================================================================
# Fig 3: OO L2Relative_AK4PF_OO_V1 JEC, AN Sec. 9.1 Unfolding & Sec. 9.5 Background + Peripheral 50-90%
# ==============================================================================

def make_fig3_jec_unfolding_bkg_peripheral(npz, summary: dict, edges_w: np.ndarray, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(18.2, 9.4))
    fig.subplots_adjust(wspace=0.23, hspace=0.25, top=0.90, bottom=0.08, left=0.06, right=0.985)

    # (a) Sole OO JEC Payload: L2Relative_AK4PF_OO_V1.txt factor & OOMC after-L2Relative Gaussian response mu
    ax_a = axes[0, 0]
    pt_raw = npz["oo_l2rel_pt_raw_grid"]
    c_mean = npz["oo_l2rel_c_mean"]
    c_std = npz["oo_l2rel_c_eta_std"]
    m_pt = (pt_raw >= 20.0) & (pt_raw <= 240.0)
    ax_a.fill_between(pt_raw[m_pt], c_mean[m_pt] - c_std[m_pt], c_mean[m_pt] + c_std[m_pt], color="#1f77b4", alpha=0.20,
                      label=r"OO $|\eta|<1.6$ $\eta$-spread ($\pm 1\sigma_{\eta}$)")
    ax_a.plot(pt_raw[m_pt], c_mean[m_pt], lw=2.0, color="#0b4f8a", label=r"$C_{\mathrm{L2Rel}}(p_{\mathrm{T}}^{\mathrm{raw}})$: L2Relative_AK4PF_OO_V1.txt")

    fits = summary.get("saved_l2relative_closure_fits", {})
    for ch_f, lbl_f, col_f, fmt_f in [
        ("OO_C0_30", r"OOMC 0–30% $\mu(p_{\mathrm{T}}^{\mathrm{reco}}/p_{\mathrm{T}}^{\mathrm{gen}})$", "#d95f02", "o"),
        ("OO_C50_90", r"OOMC 50–90% $\mu(p_{\mathrm{T}}^{\mathrm{reco}}/p_{\mathrm{T}}^{\mathrm{gen}})$", "#2ca02c", "s"),
    ]:
        if ch_f in fits:
            ax_a.errorbar(fits[ch_f]["pt"], fits[ch_f]["mu"], yerr=fits[ch_f]["mu_err"], fmt=fmt_f, ms=3.4, lw=0.9, color=col_f, label=lbl_f)

    ax_a.axhline(1.0, color="#444444", lw=0.95, ls="--")
    ax_a.set_xscale("log")
    ax_a.set_xlim(20, 240)
    ax_a.set_xticks([20, 30, 40, 60, 80, 100, 200])
    ax_a.get_xaxis().set_major_formatter(mticker.ScalarFormatter())
    ax_a.set_ylim(0.95, 1.22)
    ax_a.set_xlabel(r"$p_{\mathrm{T}}^{\mathrm{jet}}$ [GeV]")
    ax_a.set_ylabel("L2Relative Factor / Post-JEC Closure")
    ax_a.set_title("(a) OO L2Relative_AK4PF_OO_V1 & Closure\n(Split Run-3 Shared ak4PF + OO UE/Flavor JES)", fontweight="bold", fontsize=9.4)
    ax_a.grid(True, alpha=0.2)
    ax_a.legend(loc="upper right", fontsize=6.9)

    # (b) AN Sec. 9.1 Unfolding Systematics on OO 0-100% / ppRef (>1 GeV, 40-80 GeV & 30-40 GeV)
    ax_b = axes[0, 1]
    for jk, jlbl, ls_j in [("J3", "30–40", "--"), ("J45", "40–80", "-")]:
        r_nom = np.maximum(npz[f"r__OO_noCentSel_over_ppRef__n1__T1p0__{jk}"][WIN], 1e-30)
        for sk, slbl, col in [
            ("jetEnergyCorrection", "JES (split sh+UE)", "#e41a1c"),
            ("unfoldingTruth", "Prior (coherent+in-jet)", "#2ca02c"),
            ("jetEnergyResolution", "JER SF", "#1f77b4"),
            ("unfoldingIterations", "Iterations", "#7f7f7f"),
            ("centralityShift", "Cent. shift (±2%)", "#ff7f0e"),
            ("monteCarloStatistics", "MC stats (50 rep)", "#17becf"),
        ]:
            sv = 100.0 * npz[f"r_syst_{sk}__OO_noCentSel_over_ppRef__n1__T1p0__{jk}"][WIN] / r_nom
            ax_b.plot(centers_w, sv, ls=ls_j, lw=1.4 if jk == "J45" else 1.1, color=col,
                      label=f"{slbl} [{jlbl}]" if jk == "J45" else (f"JES [{jlbl}]" if sk == "jetEnergyCorrection" else None))
    format_dr_axis(ax_b, show_xlabel=True, add_unity=False)
    ax_b.set_ylim(0.0, 5.2)
    ax_b.set_ylabel("Ratio Systematic Uncertainty [%]")
    ax_b.set_title("(b) AN Sec. 9.1 JES, JER & Coherent Prior Systematics\n(OO 0–100% / pp, >1 GeV; solid 40–80, dashed 30–40)", fontweight="bold", fontsize=9.2)
    ax_b.legend(loc="upper right", ncol=2, fontsize=6.7)

    # (c) AN Sec. 9.5 Signed Delta-r-Correlated 5-Term Mixed-Cone Background Pedestal Shift (PRE Mode)
    ax_c = axes[0, 2]
    ax_c.axhline(0.0, color="#444444", lw=0.9, ls="--")
    for ch_k, clbl, col in [("C0-30", "OO 0–30%", "#d95f02"), ("noCentSel", "OO 0–100%", "#0b4f8a"), ("C50-90", "OO 50–90%", "#7570b3"), ("ppRef", "pp", "#2ca02c")]:
        q_n = np.maximum(npz[f"q__{ch_k}__n1__T1p0__J45"][WIN], 1e-30)
        dq_bg = 100.0 * npz[f"dq_bkg__{ch_k}__n1__T1p0__J45"][WIN] / q_n
        ax_c.plot(centers_w, dq_bg, "o-", ms=3.0, lw=1.4, color=col, label=rf"{clbl}: $\delta q_{{\mathrm{{bkg}}}}/q$ [40–80]")
    format_dr_axis(ax_c, show_xlabel=True, add_unity=False)
    ax_c.set_ylim(-2.6, 1.4)
    ax_c.set_ylabel(r"Signed $\Delta r$-Correlated Shift $\delta q_{\mathrm{bkg}}/q$ [%]")
    ax_c.set_title("(c) AN Sec. 9.5 Mixed-Cone Background Shift (PRE Mode)\n(MC Closure + Donor Pool/Tol.; kCorrelatedInDeltaR, S/B Off)", fontweight="bold", fontsize=9.0)
    ax_c.legend(loc="lower left", fontsize=6.9)

    # (d) Peripheral OO 50-90% / ppRef vs Unity (>1 GeV) with AN Correlated Band + Uncorrelated Boxes
    ax_d = axes[1, 0]
    for (jk, jlbl), col in zip([("J3", "30–40"), ("J4", "40–60"), ("J5", "60–80"), ("J7", "100–200")], ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728"]):
        base = f"OO_C50-90_over_ppRef__n1__T1p0__{jk}"
        r_p = npz[f"r__{base}"][WIN]
        st_p = npz[f"r_stat_blk__{base}"][WIN]
        sc_p = npz[f"r_syst_corr__{base}"][WIN]
        su_p = npz[f"r_syst_uncorr__{base}"][WIN]
        c2 = summary["ratios"]["OO_C50-90_over_ppRef"]["n1__T1p0"][jk]["chi2_vs_unity"]["chi2_over_ndof_full_cov"]
        if jk in ("J4", "J7"):
            draw_step_band(ax_d, edges_w, r_p, sc_p, col, alpha=0.20)
            draw_uncorr_boxes(ax_d, edges_w, r_p, su_p, col)
        ax_d.errorbar(centers_w, r_p, yerr=st_p, fmt="o-", ms=3.5, lw=1.05, color=col, label=rf"{jlbl} GeV ($\chi^2/\nu={c2:.2f}$)")
    format_dr_axis(ax_d, show_xlabel=True)
    ax_d.set_ylim(0.82, 1.32)
    ax_d.set_ylabel(r"Peripheral OO 50–90% / ppRef ($>1$ GeV)")
    ax_d.set_title("(d) Peripheral 50–90% / ppRef vs. Unity (>1 GeV)", fontweight="bold")
    ax_d.legend(loc="upper left", fontsize=7.3)

    # (e) Peripheral OO 50-90% / ppRef vs Unity (>0.5 GeV)
    ax_e = axes[1, 1]
    for (jk, jlbl), col in zip([("J3", "30–40"), ("J45", "40–80"), ("J7", "100–200")], ["#1f77b4", "#2ca02c", "#d62728"]):
        base = f"OO_C50-90_over_ppRef__n1__T0p5__{jk}"
        r_p = npz[f"r__{base}"][WIN]
        st_p = npz[f"r_stat_blk__{base}"][WIN]
        sc_p = npz[f"r_syst_corr__{base}"][WIN]
        su_p = npz[f"r_syst_uncorr__{base}"][WIN]
        c2 = summary["ratios"]["OO_C50-90_over_ppRef"]["n1__T0p5"][jk]["chi2_vs_unity"]["chi2_over_ndof_full_cov"]
        draw_step_band(ax_e, edges_w, r_p, sc_p, col, alpha=0.18)
        draw_uncorr_boxes(ax_e, edges_w, r_p, su_p, col)
        ax_e.errorbar(centers_w, r_p, yerr=st_p, fmt="s-", ms=3.6, lw=1.1, color=col, label=rf"{jlbl} GeV ($\chi^2/\nu={c2:.2f}$)")
    format_dr_axis(ax_e, show_xlabel=True)
    ax_e.set_ylim(0.82, 1.32)
    ax_e.set_ylabel(r"Peripheral OO 50–90% / ppRef ($>0.5$ GeV)")
    ax_e.set_title("(e) Peripheral 50–90% / ppRef vs. Unity (>0.5 GeV)", fontweight="bold")
    ax_e.legend(loc="upper left", fontsize=7.4)

    # (f) Direct comparison: OO 0-30% / ppRef vs R_CP^EEC (0-30% / 50-90%)
    ax_f = axes[1, 2]
    for jk, jlbl, c_pp, c_rcp in [("J45", "40–80 GeV", "#0b4f8a", "#1f77b4"), ("J7", "100–200 GeV", "#b30000", "#ff7f0e")]:
        b1 = f"OO_C0-30_over_ppRef__n1__T1p0__{jk}"
        b2 = f"RCP_C0-30_over_C50-90__n1__T1p0__{jk}"
        draw_step_band(ax_f, edges_w, npz[f"r__{b1}"][WIN], npz[f"r_syst_corr__{b1}"][WIN], c_pp, alpha=0.18)
        draw_uncorr_boxes(ax_f, edges_w, npz[f"r__{b1}"][WIN], npz[f"r_syst_uncorr__{b1}"][WIN], c_pp)
        ax_f.errorbar(centers_w * 0.985, npz[f"r__{b1}"][WIN], yerr=npz[f"r_stat_blk__{b1}"][WIN], fmt="o-", ms=3.8, lw=1.15, color=c_pp, label=f"OO 0–30% / ppRef ({jlbl})")
        ax_f.errorbar(centers_w * 1.015, npz[f"r__{b2}"][WIN], yerr=npz[f"r_stat_blk__{b2}"][WIN], fmt="^--", ms=3.8, lw=1.05, color=c_rcp, label=rf"$R_{{\mathrm{{CP}}}}^{{\mathrm{{EEC}}}}$ 0–30%/50–90% ({jlbl})")
    format_dr_axis(ax_f, show_xlabel=True)
    ax_f.set_ylim(0.82, 1.32)
    ax_f.set_ylabel(r"Medium Modification Ratio ($>1$ GeV)")
    ax_f.set_title(r"(f) Vacuum ppRef vs. Peripheral 50–90% Baseline", fontweight="bold")
    ax_f.legend(loc="upper left", fontsize=7.1)

    fig.suptitle(
        r"AN-2023/081 Sec. 9.1 & 9.5 — OO L2Relative_AK4PF_OO_V1.txt Calibration, Unfolding & Background Systematics, and Peripheral 50–90% Baseline ($|\eta_{\mathrm{jet}}| < 1.6$)",
        fontsize=11.1, fontweight="bold", y=0.968,
    )
    save_png(fig, "Fig3_JEC_JER_Pileup_and_Peripheral50to90_Baseline_Systematics_eta1p6.png", artifact_dir)


# ==============================================================================
# Fig 4: AN Sec. 9.2, 9.3 (Track Selection) & Sec. 9.4 (Track-Pair Efficiency)
# ==============================================================================

def make_fig4_tracking_and_pair_variations(npz, summary: dict, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(18.0, 9.3))
    fig.subplots_adjust(wspace=0.22, hspace=0.25, top=0.90, bottom=0.08, left=0.06, right=0.985)

    # (a) Official Run-3 Loose/Tight vs Nominal track-selection ratios (AN Sec. 9.3 ONLY)
    ax_a = axes[0, 0]
    x_slices = np.arange(5)
    slice_lbls = ["0.5–1.0", "1.0–1.5", "1.5–2.0", "2.0–3.0", "3.0–50"]
    st_tbl = summary["track_selection_slice_ratios"]
    ax_a.plot(x_slices, 100.0 * (np.array(st_tbl["noCentSel"]["Loose"]) - 1.0), "o-", color="#1f77b4", lw=1.6, label="OO 0–100% Loose / Nominal")
    ax_a.plot(x_slices, 100.0 * (np.array(st_tbl["noCentSel"]["Tight"]) - 1.0), "s--", color="#1f77b4", lw=1.6, label="OO 0–100% Tight / Nominal")
    ax_a.plot(x_slices, 100.0 * (np.array(st_tbl["C0-30"]["Loose"]) - 1.0), "d:", color="#d95f02", lw=1.4, label="OO 0–30% Loose / Nominal")
    ax_a.plot(x_slices, 100.0 * (np.array(st_tbl["C0-30"]["Tight"]) - 1.0), "P:", color="#d95f02", lw=1.4, label="OO 0–30% Tight / Nominal")
    ax_a.plot(x_slices, 100.0 * (np.array(st_tbl["ppRef"]["Loose"]) - 1.0), "^-", color="#2ca02c", lw=1.6, label="ppRef Loose / Nominal")
    ax_a.plot(x_slices, 100.0 * (np.array(st_tbl["ppRef"]["Tight"]) - 1.0), "v--", color="#2ca02c", lw=1.6, label="ppRef Tight / Nominal")
    ax_a.axhline(0.0, color="#444444", lw=0.9, ls="--")
    ax_a.set_xticks(x_slices)
    ax_a.set_xticklabels(slice_lbls)
    ax_a.set_xlabel(r"Exclusive Track-$p_{\mathrm{T}}$ Slice [GeV]")
    ax_a.set_ylabel(r"Track-Selection Table Shift $c_{\mathrm{var}}/c_{\mathrm{nom}} - 1$ [%]")
    ax_a.set_title("(a) AN Sec. 9.3 Loose & Tight Track Selections\n(Sec. 9.2 Uniform Track Eff. Cancels in Norm.)", fontweight="bold", fontsize=9.4)
    ax_a.grid(True, alpha=0.2)
    ax_a.legend(loc="best", fontsize=7.0)

    # (b) Propagated AN Sec. 9.3 Track-Selection Uncertainty on Spectra & OO/ppRef
    ax_b = axes[0, 1]
    for tag, lbl, col, ls in [
        ("q__noCentSel__n1__T0p5__J45", "OO 0–100% (40–80, >0.5)", "#1f77b4", "-"),
        ("q__ppRef__n1__T0p5__J45", "ppRef (40–80, >0.5)", "#2ca02c", "--"),
        ("r__OO_noCentSel_over_ppRef__n1__T0p5__J45", "OO 0–100%/ppRef (40–80, >0.5)", "#d62728", "-"),
        ("r__OO_noCentSel_over_ppRef__n1__T1p0__J45", "OO 0–100%/ppRef (40–80, >1.0)", "#9467bd", "-."),
        ("r__OO_noCentSel_over_ppRef__n1__T2p0__J45", "OO 0–100%/ppRef (40–80, >2.0)", "#ff7f0e", ":"),
    ]:
        is_r = tag.startswith("r__")
        base = tag.split("__", 1)[1]
        nom = np.maximum(npz[tag][WIN], 1e-30)
        sy = npz[f"{'r_' if is_r else ''}syst_trackSelection__{base}"][WIN]
        ax_b.plot(centers_w, 100.0 * sy / nom, lw=1.5, ls=ls, color=col, label=lbl)
    format_dr_axis(ax_b, show_xlabel=True, add_unity=False)
    ax_b.set_ylim(0.0, 2.0)
    ax_b.set_ylabel("Track Selection Systematic [%]")
    ax_b.set_title("(b) Propagated AN Sec. 9.3 Track Selection", fontweight="bold")
    ax_b.legend(loc="upper right", fontsize=7.2)

    # (c) AN Sec. 9.4 Track-Pair Efficiency (2x Single-Track Variation on |1 - eff|) vs Track Threshold
    ax_c = axes[0, 2]
    for t_tag, t_lbl, col in [("T0p5", ">0.5 GeV", "#1f77b4"), ("T1p0", ">1.0 GeV", "#2ca02c"), ("T2p0", ">2.0 GeV", "#d62728")]:
        r_nom = np.maximum(npz[f"r__OO_noCentSel_over_ppRef__n1__{t_tag}__J45"][WIN], 1e-30)
        sy_p = 100.0 * npz[f"r_syst_trackPairEfficiency__OO_noCentSel_over_ppRef__n1__{t_tag}__J45"][WIN] / r_nom
        ax_c.plot(centers_w, sy_p, "o-", ms=3.5, lw=1.45, color=col, label=f"OO 0–100%/ppRef [40–80] ({t_lbl})")
    format_dr_axis(ax_c, show_xlabel=True, add_unity=False)
    yc4_max = max(float(np.max(100.0 * npz[f"r_syst_trackPairEfficiency__OO_noCentSel_over_ppRef__n1__{tt}__J45"][WIN] / np.maximum(npz[f"r__OO_noCentSel_over_ppRef__n1__{tt}__J45"][WIN], 1e-30))) for tt in ("T0p5", "T1p0", "T2p0"))
    ax_c.set_ylim(0.0, max(3.0, 1.30 * yc4_max))
    ax_c.set_ylabel(r"Track-Pair Efficiency Systematic [%]")
    ax_c.set_title(r"(c) AN Sec. 9.4 Track-Pair Efficiency vs. $p_{\mathrm{T}}^{\mathrm{trk}}$", fontweight="bold")
    ax_c.legend(loc="upper right", fontsize=7.4)

    # Bottom row (d, e, f): TrackPairEfficiency vs TrackSelection across Jet-pT bins for OO, ppRef, and OO/ppRef
    bot_specs = [
        (axes[1, 0], "q", "noCentSel", "(d) OO 0–100% NoCentSel: Pair Eff. vs. Trk Sel."),
        (axes[1, 1], "q", "ppRef", "(e) ppRef: Pair Eff. vs. Trk Sel."),
        (axes[1, 2], "r", "OO_noCentSel_over_ppRef", "(f) Ratio OO 0–100% / ppRef: Pair Eff. vs. Trk Sel."),
    ]
    for ax, pref, key_b, title in bot_specs:
        for jk, jlbl, col in [("J3", "30–40 GeV", "#1f77b4"), ("J45", "40–80 GeV", "#2ca02c"), ("J7", "100–200 GeV", "#d62728")]:
            nom = np.maximum(npz[f"{pref}__{key_b}__n1__T1p0__{jk}"][WIN], 1e-30)
            s_pr = 100.0 * npz[f"{'r_' if pref=='r' else ''}syst_trackPairEfficiency__{key_b}__n1__T1p0__{jk}"][WIN] / nom
            s_sg = 100.0 * npz[f"{'r_' if pref=='r' else ''}syst_trackSelection__{key_b}__n1__T1p0__{jk}"][WIN] / nom
            ax.plot(centers_w, s_pr, "-", lw=1.5, color=col, label=f"Pair eff. ({jlbl})")
            ax.plot(centers_w, s_sg, "--", lw=1.25, color=col, alpha=0.85, label=f"Trk sel. ({jlbl})")
        format_dr_axis(ax, show_xlabel=True, add_unity=False)
        yb4_max = max(float(np.max(100.0 * npz[f"{'r_' if pref=='r' else ''}syst_trackPairEfficiency__{key_b}__n1__T1p0__{jk}"][WIN] / np.maximum(npz[f"{pref}__{key_b}__n1__T1p0__{jk}"][WIN], 1e-30))) for jk in ("J3", "J45", "J7"))
        ax.set_ylim(0.0, max(2.8, 1.30 * yb4_max))
        ax.set_ylabel("Fractional Uncertainty [%]" if pref == "q" else "Ratio Fractional Uncertainty [%]")
        ax.set_title(title + " (>1 GeV)", fontweight="bold", fontsize=9.6)
        ax.legend(loc="upper right", ncol=2, fontsize=6.8)

    fig.suptitle(
        r"AN-2023/081 Sec. 9.2–9.4 — Track Selection (Loose/Tight Tables) & Track-Pair Efficiency ($2\times\delta_{\mathrm{trk}}|1-\varepsilon_{\mathrm{pair}}|$) Systematics ($|\eta_{\mathrm{jet}}| < 1.6$)",
        fontsize=11.3, fontweight="bold", y=0.968,
    )
    save_png(fig, "Fig4_SingleTrack_and_TrackPair_DeltaR_Efficiency_Variations_eta1p6.png", artifact_dir)


# ==============================================================================
# Fig 5: Canonical AN-2023/081 Sec. 9.7 10-Source Systematic Breakdown (OO, ppRef, Ratio)
# ==============================================================================

def make_fig5_error_budget_breakdown(npz, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    fig, axes = plt.subplots(3, 5, figsize=(19.4, 11.2), sharex=True)
    fig.subplots_adjust(wspace=0.16, hspace=0.17, top=0.86, bottom=0.065, left=0.055, right=0.99)

    # Exact 10 canonical AN-2023/081 v13 / SystematicUncertaintyOrganizer sources
    comp_styles = [
        ("jetEnergyResolution", "Jet energy resolution", "#1f77b4", "-"),
        ("jetEnergyCorrection", "Jet energy scale (split L2Rel+Res)", "#e41a1c", "-"),
        ("unfoldingTruth", "Unfolding prior shape (coherent)", "#2ca02c", "-"),
        ("unfoldingIterations", "Unfolding iterations", "#7f7f7f", "--"),
        ("centralityShift", "Centrality shift (±2%)", "#bcbd22", "--"),
        ("backgroundSubtraction", "Background subtraction (Mixed-Cone)", "#9467bd", "-"),
        ("trackSelection", "Track selection (L/T)", "#e377c2", "-."),
        ("trackPairEfficiency", "Track pair efficiency", "#17becf", "-"),
        ("monteCarloStatistics", "MC unfolding stats (50 rep)", "#8c564b", "-."),
    ]

    row_configs = [
        (0, "q", "noCentSel", "T1p0", r"OO 0–100% (NoCentSel, $n=1,\; \geq 1$ GeV)"),
        (1, "q", "ppRef", "T1p0", r"ppRef ($n=1,\; \geq 1$ GeV)"),
        (2, "r", "OO_noCentSel_over_ppRef", "T1p0", r"OO 0–100% / ppRef ($n=1,\; \geq 1$ GeV)"),
    ]

    for row_i, kind, key_name, t_tag, row_lbl in row_configs:
        for col, (jk, jlbl) in enumerate(JET_BINS_5):
            ax = axes[row_i, col]
            base = f"{key_name}__n1__{t_tag}__{jk}"
            nom = np.maximum(npz[f"{kind}__{base}"][WIN], 1e-30)
            p_pref = "r_" if kind == "r" else ""
            st_blk = 100.0 * npz[f"{p_pref}stat_blk__{base}"][WIN] / nom
            sy_tot = 100.0 * npz[f"{p_pref}syst_tot__{base}"][WIN] / nom

            ax.fill_between(centers_w, 0.0, sy_tot, color="#222222", alpha=0.11,
                            label="Total Systematic (AN Sec. 9.7)" if (row_i == 0 and col == 0) else None)
            ax.plot(centers_w, sy_tot, color="#111111", lw=1.9)
            ax.plot(centers_w, st_blk, color="#000000", lw=1.35, ls="--",
                    label="Block-Resampled Stat (B=50)" if (row_i == 0 and col == 0) else None)

            for sk, slbl, scol, sls in comp_styles:
                sv = 100.0 * npz[f"{p_pref}syst_{sk}__{base}"][WIN] / nom
                ax.plot(centers_w, sv, color=scol, lw=1.25, ls=sls, label=slbl if (row_i == 0 and col == 0) else None)

            format_dr_axis(ax, show_xlabel=(row_i == 2), add_unity=False)
            ymax = max(5.2, 1.25 * float(np.max(np.maximum(sy_tot, st_blk))))
            ax.set_ylim(0.0, ymax)
            if row_i == 0:
                ax.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"{row_lbl}\nFractional Unc. [%]")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.52, 0.952), ncol=6, fontsize=8.0, frameon=True)
    fig.suptitle(
        r"Canonical Run-3 PRE-Mode Fractional Systematic Uncertainty Breakdown ($|\eta_{\mathrm{jet}}| < 1.6$, OO Nom. JEC: L2Relative_AK4PF_OO_V1.txt + Split L2Rel+L2Res JES)",
        fontsize=11.3, fontweight="bold", y=0.988,
    )
    save_png(fig, "Fig5_Complete_Final_Systematics_Breakdown_OO_pp_and_Ratios_eta1p6.png", artifact_dir)


# ==============================================================================
# Fig 6: Selection-Matched Theory Curves with AN Correlated Band + Uncorrelated Boxes
# ==============================================================================

def make_fig6_selection_matched_theory(npz, summary: dict, edges_w: np.ndarray, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    theory = json.loads((REPO / "plotting" / "literatureTheoryPredictions.json").read_text())
    hy05 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_0p5"]
    hy20 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_2p0"]
    chi2_db = summary["theory_chi2_comparisons"]

    fig, axes = plt.subplots(2, 3, figsize=(18.2, 9.6), sharex=True)
    fig.subplots_adjust(wspace=0.19, hspace=0.19, top=0.895, bottom=0.075, left=0.06, right=0.99)

    # (a) Exact Selection Match: OO 0-100% NoCentSel / ppRef, 40-80 GeV, |eta|<1.6, >0.5 GeV
    ax_a = axes[0, 0]
    for key_h, lbl_h, col_f, col_l, ls_h, z_h in [
        ("no_moliere_no_wake", "Hybrid E-loss Only", "#888888", "#555555", ":", 1.2),
        ("with_moliere_no_wake", "Hybrid Molière Only (No Wake)", "#e6ab02", "#b8860b", "--", 1.4),
        ("no_moliere_with_wake", "Hybrid Wake Only (No Molière)", "#4c72b0", "#2b4c7e", "-.", 1.6),
        ("with_moliere_with_wake", "Hybrid Wake + Molière (arXiv:2603.23596)", "#2ca02c", "#1b7837", "-", 1.8),
    ]:
        c = hy05[key_h]
        c2v = chi2_db["MIT_Hybrid_40_80GeV__T0p5"]["OO_noCentSel_over_ppRef"][key_h]["chi2_over_ndof_full_cov"]
        ax_a.fill_between(c["rl"], c["ylo"], c["yhi"], color=col_f, alpha=0.22, zorder=z_h)
        ax_a.plot(c["rl"], c["ymid"], color=col_l, lw=1.5, ls=ls_h, zorder=z_h + 0.05, label=rf"{lbl_h} ($\chi^2/\nu={c2v:.2f}$)")

    b_nc05 = "OO_noCentSel_over_ppRef__n1__T0p5__J45"
    r_nc05 = npz[f"r__{b_nc05}"][WIN]
    draw_step_band(ax_a, edges_w, r_nc05, npz[f"r_syst_corr__{b_nc05}"][WIN], "#0b4f8a", alpha=0.24, zorder=3.4)
    draw_uncorr_boxes(ax_a, edges_w, r_nc05, npz[f"r_syst_uncorr__{b_nc05}"][WIN], "#0b4f8a", zorder=3.8)
    ax_a.errorbar(centers_w, r_nc05, yerr=npz[f"r_stat_blk__{b_nc05}"][WIN], fmt="o", color="#0b4f8a", ms=4.5, lw=1.2, zorder=5,
                  label="CMS Run-3 OO 0–100% (NoCentSel) / ppRef [40–80 GeV]")
    format_dr_axis(ax_a, show_xlabel=False)
    ax_a.set_ylim(0.86, 1.30)
    ax_a.set_ylabel(r"OO 0–100% / ppRef ($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 0.5$ GeV)")
    ax_a.set_title(r"(a) Exact Selection Match: $40 < p_{\mathrm{T}}^{\mathrm{jet}} < 80$ GeV, $>0.5$ GeV", fontweight="bold")
    ax_a.legend(loc="upper left", fontsize=6.8)

    # (b) Exact Selection Match: OO 0-100% NoCentSel / ppRef, 40-80 GeV, |eta|<1.6, >2.0 GeV
    ax_b = axes[0, 1]
    for key_h, lbl_h, col_f, col_l, ls_h, z_h in [
        ("no_moliere_no_wake", "Hybrid E-loss Only", "#888888", "#555555", ":", 1.2),
        ("with_moliere_no_wake", "Hybrid Molière Only (No Wake)", "#e6ab02", "#b8860b", "--", 1.4),
        ("no_moliere_with_wake", "Hybrid Wake Only (No Molière)", "#4c72b0", "#2b4c7e", "-.", 1.6),
        ("with_moliere_with_wake", "Hybrid Wake + Molière (arXiv:2603.23596)", "#2ca02c", "#1b7837", "-", 1.8),
    ]:
        c = hy20[key_h]
        c2v = chi2_db["MIT_Hybrid_40_80GeV__T2p0"]["OO_noCentSel_over_ppRef"][key_h]["chi2_over_ndof_full_cov"]
        ax_b.fill_between(c["rl"], c["ylo"], c["yhi"], color=col_f, alpha=0.22, zorder=z_h)
        ax_b.plot(c["rl"], c["ymid"], color=col_l, lw=1.5, ls=ls_h, zorder=z_h + 0.05, label=rf"{lbl_h} ($\chi^2/\nu={c2v:.2f}$)")

    b_nc20 = "OO_noCentSel_over_ppRef__n1__T2p0__J45"
    r_nc20 = npz[f"r__{b_nc20}"][WIN]
    draw_step_band(ax_b, edges_w, r_nc20, npz[f"r_syst_corr__{b_nc20}"][WIN], "#0b4f8a", alpha=0.24, zorder=3.4)
    draw_uncorr_boxes(ax_b, edges_w, r_nc20, npz[f"r_syst_uncorr__{b_nc20}"][WIN], "#0b4f8a", zorder=3.8)
    ax_b.errorbar(centers_w, r_nc20, yerr=npz[f"r_stat_blk__{b_nc20}"][WIN], fmt="o", color="#0b4f8a", ms=4.5, lw=1.2, zorder=5,
                  label="CMS Run-3 OO 0–100% (NoCentSel) / ppRef [40–80 GeV]")
    format_dr_axis(ax_b, show_xlabel=False)
    ax_b.set_ylim(0.86, 1.30)
    ax_b.set_ylabel(r"OO 0–100% / ppRef ($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 2.0$ GeV)")
    ax_b.set_title(r"(b) Exact Selection Match: $40 < p_{\mathrm{T}}^{\mathrm{jet}} < 80$ GeV, $>2.0$ GeV", fontweight="bold")
    ax_b.legend(loc="upper left", fontsize=6.8)

    # (c) High-pT 100-200 GeV (>1 GeV) DATA-ONLY System-Size Ordering: OO / pp vs CMS Run-2 PbPb / pp (NO theory curves, NO 0-10% PbPb!)
    ax_c = axes[0, 2]
    pb10_1 = theory["CMS_HIN_23_004_PbPb_5p02TeV_120_140GeV"]["trk_gt_1p0"]["10_30"]
    pb30_1 = theory["CMS_HIN_23_004_PbPb_5p02TeV_120_140GeV"]["trk_gt_1p0"]["30_50"]
    pb50_1 = theory["CMS_HIN_23_004_PbPb_5p02TeV_120_140GeV"]["trk_gt_1p0"]["50_90"]

    ax_c.plot(pb10_1["rl"], pb10_1["y"], "s", mfc="none", mec="#7b3294", ms=4.2, mew=1.1, label="PbPb 10–30%/pp (120–140; PLB 866)")
    ax_c.plot(pb30_1["rl"], pb30_1["y"], "D", mfc="none", mec="#0072b2", ms=4.1, mew=1.1, label="PbPb 30–50%/pp (120–140; PLB 866)")
    ax_c.plot(pb50_1["rl"], pb50_1["y"], "^", mfc="none", mec="#2ca02c", ms=4.1, mew=1.05, label="PbPb 50–90%/pp (120–140; PLB 866)")

    b_hic0 = "OO_C0-30_over_ppRef__n1__T1p0__J7"
    b_hinc = "OO_noCentSel_over_ppRef__n1__T1p0__J7"
    r_hi_c0 = npz[f"r__{b_hic0}"][WIN]
    draw_step_band(ax_c, edges_w, r_hi_c0, npz[f"r_syst_corr__{b_hic0}"][WIN], "#d62728", alpha=0.22, zorder=3.4)
    draw_uncorr_boxes(ax_c, edges_w, r_hi_c0, npz[f"r_syst_uncorr__{b_hic0}"][WIN], "#d62728", zorder=3.8)
    ax_c.errorbar(centers_w * 0.985, r_hi_c0, yerr=npz[f"r_stat_blk__{b_hic0}"][WIN], fmt="o", color="#d62728", ms=4.2, lw=1.15, zorder=5,
                  label="OO 0–30% / pp (100–200, >1 GeV)")
    ax_c.errorbar(centers_w * 1.015, npz[f"r__{b_hinc}"][WIN], yerr=npz[f"r_stat_blk__{b_hinc}"][WIN], fmt="s", color="#ff7f00", ms=4.0, lw=1.1, zorder=5.2,
                  label="OO 0–100% (NoCentSel) / pp")
    format_dr_axis(ax_c, show_xlabel=False)
    ax_c.set_ylim(0.80, 1.50)
    ax_c.set_ylabel(r"AA / pp Ratio ($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 1.0$ GeV)")
    ax_c.set_title("(c) System-Size Data: OO [100–200] vs. PbPb (>1 GeV)", fontweight="bold")
    ax_c.legend(loc="upper left", fontsize=6.55)

    # (d) Centrality Progression in 40-80 GeV (>0.5 GeV)
    ax_d = axes[1, 0]
    wm05 = hy05["with_moliere_with_wake"]
    ax_d.fill_between(wm05["rl"], wm05["ylo"], wm05["yhi"], color="#2ca02c", alpha=0.20, label="Hybrid 0–100% MB/pp (Wake+Molière)")
    ax_d.plot(wm05["rl"], wm05["ymid"], color="#1b7837", lw=1.4)
    for r_k, lbl_r, col_r, fmt_r, mult_x in [
        ("OO_noCentSel_over_ppRef", "OO 0–100% (NoCentSel) / ppRef", "#0b4f8a", "o", 0.98),
        ("OO_C0-30_over_ppRef", "OO 0–30% / ppRef", "#d95f02", "s", 1.00),
        ("OO_C30-50_over_ppRef", "OO 30–50% / ppRef", "#7570b3", "^", 1.015),
        ("OO_C50-90_over_ppRef", "OO 50–90% / ppRef", "#66a61e", "D", 1.03),
    ]:
        bt = f"{r_k}__n1__T0p5__J45"
        rv = npz[f"r__{bt}"][WIN]
        if r_k in ("OO_noCentSel_over_ppRef", "OO_C0-30_over_ppRef"):
            draw_step_band(ax_d, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], col_r, alpha=0.18)
            draw_uncorr_boxes(ax_d, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], col_r)
        ax_d.errorbar(centers_w * mult_x, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt_r, color=col_r, ms=4.0, lw=1.05, label=lbl_r)
    format_dr_axis(ax_d, show_xlabel=True)
    ax_d.set_ylim(0.86, 1.30)
    ax_d.set_ylabel(r"OO / ppRef (40–80 GeV, $>0.5$ GeV)")
    ax_d.set_title("(d) Centrality Evolution in [40–80 GeV] (>0.5 GeV)", fontweight="bold")
    ax_d.legend(loc="upper left", fontsize=7.0)

    # (e) Centrality Evolution in 40-80 GeV (>2.0 GeV) — OO / ppRef Only (R_CP moved to separate Fig10-Fig12)
    ax_e = axes[1, 1]
    wm20 = hy20["with_moliere_with_wake"]
    ax_e.fill_between(wm20["rl"], wm20["ylo"], wm20["yhi"], color="#2ca02c", alpha=0.20, label="Hybrid 0–100% MB/pp (Wake+Molière)")
    ax_e.plot(wm20["rl"], wm20["ymid"], color="#1b7837", lw=1.4)
    for r_k, lbl_r, col_r, fmt_r, mult_x in [
        ("OO_noCentSel_over_ppRef", "OO 0–100% (NoCentSel) / ppRef", "#0b4f8a", "o", 0.985),
        ("OO_C0-30_over_ppRef", "OO 0–30% / ppRef", "#d95f02", "s", 1.005),
        ("OO_C50-90_over_ppRef", "OO 50–90% / ppRef", "#66a61e", "D", 1.025),
    ]:
        bt = f"{r_k}__n1__T2p0__J45"
        rv = npz[f"r__{bt}"][WIN]
        if r_k in ("OO_noCentSel_over_ppRef", "OO_C0-30_over_ppRef"):
            draw_step_band(ax_e, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], col_r, alpha=0.20)
            draw_uncorr_boxes(ax_e, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], col_r)
        ax_e.errorbar(centers_w * mult_x, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt_r, color=col_r, ms=4.1, lw=1.1, label=lbl_r)
    format_dr_axis(ax_e, show_xlabel=True)
    ax_e.set_ylim(0.86, 1.30)
    ax_e.set_ylabel(r"OO / ppRef (40–80 GeV, $>2.0$ GeV)")
    ax_e.set_title("(e) Centrality Evolution in [40–80 GeV] (>2.0 GeV)", fontweight="bold")
    ax_e.legend(loc="upper left", fontsize=7.1)

    # (f) High-pT 100-200 GeV (>2 GeV) DATA-ONLY System-Size Ordering: OO / pp vs CMS Run-2 PbPb / pp (NO theory curves, NO 0-10% PbPb!)
    ax_f = axes[1, 2]
    pb10_2 = theory["CMS_HIN_23_004_PbPb_5p02TeV_120_140GeV"]["trk_gt_2p0"]["10_30"]
    pb30_2 = theory["CMS_HIN_23_004_PbPb_5p02TeV_120_140GeV"]["trk_gt_2p0"]["30_50"]
    pb50_2 = theory["CMS_HIN_23_004_PbPb_5p02TeV_120_140GeV"]["trk_gt_2p0"]["50_90"]

    ax_f.plot(pb10_2["rl"], pb10_2["y"], "s", mfc="none", mec="#7b3294", ms=4.2, mew=1.1, label="PbPb 10–30%/pp (120–140, >2 GeV)")
    ax_f.plot(pb30_2["rl"], pb30_2["y"], "D", mfc="none", mec="#0072b2", ms=4.1, mew=1.1, label="PbPb 30–50%/pp (120–140, >2 GeV)")
    ax_f.plot(pb50_2["rl"], pb50_2["y"], "^", mfc="none", mec="#2ca02c", ms=4.1, mew=1.05, label="PbPb 50–90%/pp (120–140, >2 GeV)")

    for r_k, lbl_r, col_r, fmt_r, mult_x in [
        ("OO_C0-30_over_ppRef", "OO 0–30% / pp (>2 GeV)", "#d62728", "o", 0.985),
        ("OO_noCentSel_over_ppRef", "OO 0–100% (NoCentSel) / pp (>2 GeV)", "#ff7f00", "s", 1.015),
    ]:
        bt = f"{r_k}__n1__T2p0__J7"
        rv = npz[f"r__{bt}"][WIN]
        draw_step_band(ax_f, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], col_r, alpha=0.20)
        draw_uncorr_boxes(ax_f, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], col_r)
        ax_f.errorbar(centers_w * mult_x, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt_r, color=col_r, ms=4.1, lw=1.1, label=lbl_r)
    format_dr_axis(ax_f, show_xlabel=True)
    ax_f.set_ylim(0.80, 1.46)
    ax_f.set_ylabel(r"AA / pp Ratio (100–200 GeV, $>2.0$ GeV)")
    ax_f.set_title(r"(f) System-Size Data: OO [100–200] vs. PbPb (>2 GeV)", fontweight="bold")
    ax_f.legend(loc="upper left", fontsize=6.55)

    fig.suptitle(
        r"Selection-Matched CMS Run-3 OO & ppRef (5.36 TeV, $|\eta_{\mathrm{jet}}| < 1.6$) vs. Theory — AN-2023/081 Systematics (Bars: Stat, Boxes: Uncorr. in $\Delta r$, Band: Corr. in $\Delta r$)",
        fontsize=11.1, fontweight="bold", y=0.968,
    )
    save_png(fig, "Fig6_SelectionMatched_Theory_Comparison_OO_NoCentSel_and_0to30_eta1p6.png", artifact_dir)


# ==============================================================================
# Fig 7: Grand Final Summary Across All 5 Jet-pT Bins (n=1 & n=2, AN Band + Boxes)
# ==============================================================================

def make_fig7_grand_physics_summary(npz, edges_w: np.ndarray, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    fig, axes = plt.subplots(3, 5, figsize=(19.4, 10.6), sharex=True)
    fig.subplots_adjust(wspace=0.16, hspace=0.17, top=0.90, bottom=0.07, left=0.055, right=0.99)

    for col, (jk, jlbl) in enumerate(JET_BINS_5):
        # Row 0: Unfolded normalized EEC spectra (n=1, >=1 GeV)
        ax0 = axes[0, col]
        for ch_k, clbl, ccol, fmt in [
            ("ppRef", "ppRef (8.04B ZB)", "#111111", "s"),
            ("noCentSel", "OO 0–100% (NoCentSel)", "#0b4f8a", "o"),
            ("C0-30", "OO 0–30% Central", "#d95f02", "^"),
            ("C50-90", "OO 50–90% Peripheral", "#2ca02c", "D"),
        ]:
            bt = f"{ch_k}__n1__T1p0__{jk}"
            qv = npz[f"q__{bt}"][WIN]
            draw_step_band(ax0, edges_w, qv, npz[f"syst_corr__{bt}"][WIN], ccol, alpha=0.18)
            draw_uncorr_boxes(ax0, edges_w, qv, npz[f"syst_uncorr__{bt}"][WIN], ccol)
            ax0.errorbar(centers_w, qv, yerr=npz[f"stat_blk__{bt}"][WIN], fmt=fmt, color=ccol, ms=3.5, lw=1.0, label=clbl if col == 0 else None)
        ax0.set_yscale("log")
        format_dr_axis(ax0, show_xlabel=False, add_unity=False)
        ax0.set_ylim(0.35, 22.0)
        ax0.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
        if col == 0:
            ax0.set_ylabel(r"$\frac{1}{\mathrm{EEC}}\frac{\mathrm{dEEC}}{\mathrm{d}\Delta r}$ ($n=1,\; \geq 1$ GeV)")
            ax0.legend(loc="lower left", fontsize=7.2)

        # Row 1: OO / ppRef Ratios for n=1, >= 1.0 GeV (R_CP moved to dedicated Fig10-Fig12)
        ax1 = axes[1, col]
        for r_k, t_tag, rlbl, rcol, fmt, mx in [
            ("OO_noCentSel_over_ppRef", "T1p0", "OO 0–100% / ppRef (>1 GeV)", "#0b4f8a", "o", 0.985),
            ("OO_C0-30_over_ppRef", "T1p0", "OO 0–30% / ppRef (>1 GeV)", "#d95f02", "s", 1.005),
            ("OO_C50-90_over_ppRef", "T1p0", "OO 50–90% / ppRef (>1 GeV)", "#2ca02c", "D", 1.025),
        ]:
            bt = f"{r_k}__n1__{t_tag}__{jk}"
            rv = npz[f"r__{bt}"][WIN]
            if r_k in ("OO_noCentSel_over_ppRef", "OO_C0-30_over_ppRef"):
                draw_step_band(ax1, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], rcol, alpha=0.20)
                draw_uncorr_boxes(ax1, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], rcol)
            ax1.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt, color=rcol, ms=3.9, lw=1.1, label=rlbl if col == 0 else None)
        format_dr_axis(ax1, show_xlabel=False)
        ax1.set_ylim(0.84, 1.32)
        if col == 0:
            ax1.set_ylabel("OO / ppRef ($n=1,\\; \\geq 1$ GeV)\nBars: Stat | Boxes: Uncorr | Band: Corr")
            ax1.legend(loc="upper left", fontsize=7.0)

        # Row 2: Final E^2-Weighted (n=2, >=1.0 GeV) OO / ppRef Ratios
        ax2 = axes[2, col]
        for r_k, rlbl, rcol, fmt, mx in [
            ("OO_noCentSel_over_ppRef", "OO 0–100% / ppRef (n=2, >1 GeV)", "#0b4f8a", "o", 0.985),
            ("OO_C0-30_over_ppRef", "OO 0–30% / ppRef (n=2, >1 GeV)", "#d95f02", "s", 1.005),
            ("OO_C50-90_over_ppRef", "OO 50–90% / ppRef (n=2, >1 GeV)", "#2ca02c", "D", 1.025),
        ]:
            bt = f"{r_k}__n2__T1p0__{jk}"
            rv = npz[f"r__{bt}"][WIN]
            if r_k in ("OO_noCentSel_over_ppRef", "OO_C0-30_over_ppRef"):
                draw_step_band(ax2, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], rcol, alpha=0.20)
                draw_uncorr_boxes(ax2, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], rcol)
            ax2.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt, color=rcol, ms=3.9, lw=1.1, label=rlbl if col == 0 else None)
        format_dr_axis(ax2, show_xlabel=True)
        ax2.set_ylim(0.72, 1.48)
        if col == 0:
            ax2.set_ylabel(r"OO / ppRef ($n=2,\; \geq 1$ GeV)" + "\nBars: Stat | Boxes: Uncorr | Band: Corr")
            ax2.legend(loc="upper left", fontsize=7.0)

    fig.suptitle(
        r"CMS Run-3 OO & ppRef (5.36 TeV, $|\eta_{\mathrm{jet}}| < 1.6$) — Final Unfolded EEC Spectra & Ratios (AN-2023/081 v13 Systematics & L2Relative_AK4PF_OO_V1.txt)",
        fontsize=11.3, fontweight="bold", y=0.968,
    )
    save_png(fig, "Fig7_Final_SignOff_Physics_Summary_AllJetBins_n1_and_n2_eta1p6.png", artifact_dir)


# ==============================================================================
# Fig 8: Track pT >= 2.0 GeV Physics Summary & Track-pT Threshold Evolution (All 5 Jet Bins)
# ==============================================================================

def make_fig8_trackpt2gev_physics_summary(npz, edges_w: np.ndarray, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    fig, axes = plt.subplots(4, 5, figsize=(19.4, 13.6), sharex=True)
    fig.subplots_adjust(wspace=0.16, hspace=0.15, top=0.915, bottom=0.055, left=0.058, right=0.99)

    for col, (jk, jlbl) in enumerate(JET_BINS_5):
        # Row 0: Unfolded normalized EEC spectra (n=1, >= 2.0 GeV)
        ax0 = axes[0, col]
        for ch_k, clbl, ccol, fmt in [
            ("ppRef", "ppRef (8.04B ZB)", "#111111", "s"),
            ("noCentSel", "OO 0–100% (NoCentSel)", "#0b4f8a", "o"),
            ("C0-30", "OO 0–30% Central", "#d95f02", "^"),
            ("C50-90", "OO 50–90% Peripheral", "#2ca02c", "D"),
        ]:
            bt = f"{ch_k}__n1__T2p0__{jk}"
            qv = npz[f"q__{bt}"][WIN]
            draw_step_band(ax0, edges_w, qv, npz[f"syst_corr__{bt}"][WIN], ccol, alpha=0.18)
            draw_uncorr_boxes(ax0, edges_w, qv, npz[f"syst_uncorr__{bt}"][WIN], ccol)
            ax0.errorbar(centers_w, qv, yerr=npz[f"stat_blk__{bt}"][WIN], fmt=fmt, color=ccol, ms=3.5, lw=1.0, label=clbl if col == 0 else None)
        ax0.set_yscale("log")
        format_dr_axis(ax0, show_xlabel=False, add_unity=False)
        ax0.set_ylim(0.32, 24.0)
        ax0.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
        if col == 0:
            ax0.set_ylabel(r"$\frac{1}{\mathrm{EEC}}\frac{\mathrm{dEEC}}{\mathrm{d}\Delta r}$ ($n=1,\; \geq 2$ GeV)")
            ax0.legend(loc="lower left", fontsize=7.0)

        # Row 1: OO / ppRef Ratios for n=1, pT^trk >= 2.0 GeV (R_CP moved to dedicated Fig10-Fig12)
        ax1 = axes[1, col]
        for r_k, rlbl, rcol, fmt, mx in [
            ("OO_noCentSel_over_ppRef", "OO 0–100% / ppRef (>2 GeV)", "#0b4f8a", "o", 0.985),
            ("OO_C0-30_over_ppRef", "OO 0–30% / ppRef (>2 GeV)", "#d95f02", "s", 1.005),
            ("OO_C50-90_over_ppRef", "OO 50–90% / ppRef (>2 GeV)", "#2ca02c", "D", 1.025),
        ]:
            bt = f"{r_k}__n1__T2p0__{jk}"
            rv = npz[f"r__{bt}"][WIN]
            if r_k in ("OO_noCentSel_over_ppRef", "OO_C0-30_over_ppRef"):
                draw_step_band(ax1, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], rcol, alpha=0.20)
                draw_uncorr_boxes(ax1, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], rcol)
            ax1.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt, color=rcol, ms=3.9, lw=1.1, label=rlbl if col == 0 else None)
        format_dr_axis(ax1, show_xlabel=False)
        ax1.set_ylim(0.84, 1.32)
        if col == 0:
            ax1.set_ylabel(r"OO / ppRef ($n=1,\; \geq 2$ GeV)" + "\nBars: Stat | Boxes: Uncorr | Band: Corr")
            ax1.legend(loc="upper left", fontsize=6.9)

        # Row 2: Track-pT Threshold Evolution on OO 0-100% (NoCentSel) / ppRef (>=0.5 vs >=1.0 vs >=2.0 GeV)
        ax2 = axes[2, col]
        for t_tag, tlbl, tcol, fmt, mx in [
            ("T0p5", r"$p_{\mathrm{T}}^{\mathrm{trk}} \geq 0.5$ GeV", "#2ca02c", "D", 0.982),
            ("T1p0", r"$p_{\mathrm{T}}^{\mathrm{trk}} \geq 1.0$ GeV", "#ff7f0e", "s", 1.000),
            ("T2p0", r"$p_{\mathrm{T}}^{\mathrm{trk}} \geq 2.0$ GeV", "#0b4f8a", "o", 1.018),
        ]:
            bt = f"OO_noCentSel_over_ppRef__n1__{t_tag}__{jk}"
            rv = npz[f"r__{bt}"][WIN]
            if t_tag == "T2p0":
                draw_step_band(ax2, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], tcol, alpha=0.22)
                draw_uncorr_boxes(ax2, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], tcol)
            ax2.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt, color=tcol, ms=3.8, lw=1.1, label=tlbl if col == 0 else None)
        format_dr_axis(ax2, show_xlabel=False)
        ax2.set_ylim(0.84, 1.30)
        if col == 0:
            ax2.set_ylabel("OO 0–100% / ppRef ($n=1$)\nTrack-$p_{\\mathrm{T}}$ Evolution")
            ax2.legend(loc="upper left", fontsize=7.1)

        # Row 3: Final E^2-Weighted (n=2, >= 2.0 GeV) OO / ppRef Ratios
        ax3 = axes[3, col]
        for r_k, rlbl, rcol, fmt, mx in [
            ("OO_noCentSel_over_ppRef", "OO 0–100% / ppRef (n=2, >2 GeV)", "#0b4f8a", "o", 0.985),
            ("OO_C0-30_over_ppRef", "OO 0–30% / ppRef (n=2, >2 GeV)", "#d95f02", "s", 1.005),
            ("OO_C50-90_over_ppRef", "OO 50–90% / ppRef (n=2, >2 GeV)", "#2ca02c", "D", 1.025),
        ]:
            bt = f"{r_k}__n2__T2p0__{jk}"
            rv = npz[f"r__{bt}"][WIN]
            if r_k in ("OO_noCentSel_over_ppRef", "OO_C0-30_over_ppRef"):
                draw_step_band(ax3, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], rcol, alpha=0.20)
                draw_uncorr_boxes(ax3, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], rcol)
            ax3.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt, color=rcol, ms=3.9, lw=1.1, label=rlbl if col == 0 else None)
        format_dr_axis(ax3, show_xlabel=True)
        ax3.set_ylim(0.70, 1.50)
        if col == 0:
            ax3.set_ylabel(r"OO / ppRef ($n=2,\; \geq 2$ GeV)" + "\nBars: Stat | Boxes: Uncorr | Band: Corr")
            ax3.legend(loc="upper left", fontsize=6.9)

    fig.suptitle(
        r"CMS Run-3 OO & ppRef (5.36 TeV, $|\eta_{\mathrm{jet}}| < 1.6,\; p_{\mathrm{T}}^{\mathrm{trk}} \geq 2.0$ GeV) — Unfolded EEC Spectra, Ratios & Track-$p_{\mathrm{T}}$ Evolution (AN-2023/081 v13)",
        fontsize=11.3, fontweight="bold", y=0.972,
    )
    save_png(fig, "Fig8_TrackPt2GeV_Physics_Summary_and_ThresholdEvolution_AllJetBins_eta1p6.png", artifact_dir)


# ==============================================================================
# Fig 9: Canonical AN-2023/081 Sec. 9.7 10-Source Systematic Breakdown for Track pT >= 2.0 GeV
# ==============================================================================

def make_fig9_trackpt2gev_error_budget(npz, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    fig, axes = plt.subplots(3, 5, figsize=(19.4, 11.2), sharex=True)
    fig.subplots_adjust(wspace=0.16, hspace=0.17, top=0.86, bottom=0.065, left=0.055, right=0.99)

    comp_styles = [
        ("jetEnergyResolution", "Jet energy resolution", "#1f77b4", "-"),
        ("jetEnergyCorrection", "Jet energy scale (split L2Rel+Res)", "#e41a1c", "-"),
        ("unfoldingTruth", "Unfolding prior shape (coherent)", "#2ca02c", "-"),
        ("unfoldingIterations", "Unfolding iterations", "#7f7f7f", "--"),
        ("centralityShift", "Centrality shift (±2%)", "#bcbd22", "--"),
        ("backgroundSubtraction", "Background subtraction (Mixed-Cone)", "#9467bd", "-"),
        ("trackSelection", "Track selection (L/T)", "#e377c2", "-."),
        ("trackPairEfficiency", "Track pair efficiency", "#17becf", "-"),
        ("monteCarloStatistics", "MC unfolding stats (50 rep)", "#8c564b", "-."),
    ]

    row_configs = [
        (0, "q", "noCentSel", "T2p0", r"OO 0–100% (NoCentSel, $n=1,\; \geq 2$ GeV)"),
        (1, "q", "ppRef", "T2p0", r"ppRef ($n=1,\; \geq 2$ GeV)"),
        (2, "r", "OO_noCentSel_over_ppRef", "T2p0", r"OO 0–100% / ppRef ($n=1,\; \geq 2$ GeV)"),
    ]

    for row_i, kind, key_name, t_tag, row_lbl in row_configs:
        for col, (jk, jlbl) in enumerate(JET_BINS_5):
            ax = axes[row_i, col]
            base = f"{key_name}__n1__{t_tag}__{jk}"
            nom = np.maximum(npz[f"{kind}__{base}"][WIN], 1e-30)
            p_pref = "r_" if kind == "r" else ""
            st_blk = 100.0 * npz[f"{p_pref}stat_blk__{base}"][WIN] / nom
            sy_tot = 100.0 * npz[f"{p_pref}syst_tot__{base}"][WIN] / nom

            ax.fill_between(centers_w, 0.0, sy_tot, color="#222222", alpha=0.11,
                            label="Total Systematic (AN Sec. 9.7)" if (row_i == 0 and col == 0) else None)
            ax.plot(centers_w, sy_tot, color="#111111", lw=1.9)
            ax.plot(centers_w, st_blk, color="#000000", lw=1.35, ls="--",
                    label="Block-Resampled Stat (B=50)" if (row_i == 0 and col == 0) else None)

            for sk, slbl, scol, sls in comp_styles:
                sv = 100.0 * npz[f"{p_pref}syst_{sk}__{base}"][WIN] / nom
                ax.plot(centers_w, sv, color=scol, lw=1.25, ls=sls, label=slbl if (row_i == 0 and col == 0) else None)

            format_dr_axis(ax, show_xlabel=(row_i == 2), add_unity=False)
            ymax = max(5.2, 1.25 * float(np.max(np.maximum(sy_tot, st_blk))))
            ax.set_ylim(0.0, ymax)
            if row_i == 0:
                ax.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"{row_lbl}\nFractional Unc. [%]")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.52, 0.952), ncol=6, fontsize=8.0, frameon=True)
    fig.suptitle(
        r"Canonical Run-3 PRE-Mode Systematic Uncertainty Breakdown for $p_{\mathrm{T}}^{\mathrm{trk}} \geq 2.0$ GeV ($|\eta_{\mathrm{jet}}| < 1.6$, OO Nom. JEC: L2Relative_AK4PF_OO_V1.txt + Split L2Rel+L2Res JES)",
        fontsize=11.3, fontweight="bold", y=0.988,
    )
    save_png(fig, "Fig9_TrackPt2GeV_Complete_Systematics_Breakdown_OO_pp_and_Ratios_eta1p6.png", artifact_dir)


# ==============================================================================
# Fig 10: Separate Dedicated R_CP^EEC Physics Summary Across All 5 Jet-pT Bins
# ==============================================================================

def make_fig10_rcp_separate_physics_summary(npz, edges_w: np.ndarray, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    fig, axes = plt.subplots(4, 5, figsize=(19.4, 13.4), sharex=True)
    fig.subplots_adjust(wspace=0.16, hspace=0.15, top=0.915, bottom=0.055, left=0.06, right=0.99)

    row_defs = [
        (0, "n1", "T0p5", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ ($n=1,\; \geq 0.5$ GeV)", (0.84, 1.32)),
        (1, "n1", "T1p0", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ ($n=1,\; \geq 1.0$ GeV)", (0.84, 1.32)),
        (2, "n1", "T2p0", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ ($n=1,\; \geq 2.0$ GeV)", (0.84, 1.32)),
    ]

    for row_i, pw_tag, t_tag, ylbl, ylim in row_defs:
        for col, (jk, jlbl) in enumerate(JET_BINS_5):
            ax = axes[row_i, col]
            for r_k, rlbl, rcol, fmt, mx in [
                ("RCP_C0-30_over_C50-90", "OO 0–30% / 50–90% (Central / Periph.)", "#7a0177", "o", 0.985),
                ("RCP_C30-50_over_C50-90", "OO 30–50% / 50–90% (Mid-Cent. / Periph.)", "#1f78b4", "s", 1.015),
            ]:
                bt = f"{r_k}__{pw_tag}__{t_tag}__{jk}"
                rv = npz[f"r__{bt}"][WIN]
                draw_step_band(ax, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], rcol, alpha=0.22)
                draw_uncorr_boxes(ax, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], rcol)
                ax.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt, color=rcol, ms=3.9, lw=1.1, label=rlbl if col == 0 else None)
            format_dr_axis(ax, show_xlabel=False)
            ax.set_ylim(*ylim)
            if row_i == 0:
                ax.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"{ylbl}\nBars: Stat | Boxes: Uncorr | Band: Corr")
                ax.legend(loc="upper left", fontsize=7.1)

    # Row 3: E^2-weighted (n=2) R_CP^EEC (0-30% / 50-90%) for >= 1.0 and >= 2.0 GeV
    for col, (jk, _) in enumerate(JET_BINS_5):
        ax3 = axes[3, col]
        for t_tag, rlbl, rcol, fmt, mx in [
            ("T1p0", r"OO 0–30% / 50–90% ($n=2,\; \geq 1.0$ GeV)", "#7a0177", "o", 0.985),
            ("T2p0", r"OO 0–30% / 50–90% ($n=2,\; \geq 2.0$ GeV)", "#d95f02", "^", 1.015),
        ]:
            bt = f"RCP_C0-30_over_C50-90__n2__{t_tag}__{jk}"
            rv = npz[f"r__{bt}"][WIN]
            draw_step_band(ax3, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], rcol, alpha=0.20)
            draw_uncorr_boxes(ax3, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], rcol)
            ax3.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt, color=rcol, ms=3.9, lw=1.1, label=rlbl if col == 0 else None)
        format_dr_axis(ax3, show_xlabel=True)
        ax3.set_ylim(0.74, 1.44)
        if col == 0:
            ax3.set_ylabel(r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ ($n=2$)" + "\nBars: Stat | Boxes: Uncorr | Band: Corr")
            ax3.legend(loc="upper left", fontsize=7.0)

    fig.suptitle(
        r"CMS Run-3 OO (5.36 TeV, $|\eta_{\mathrm{jet}}| < 1.6$) — Dedicated $R_{\mathrm{CP}}^{\mathrm{EEC}}$ Central-to-Peripheral Ratios Across All Jet-$p_{\mathrm{T}}$ & Track-$p_{\mathrm{T}}$ Bins (Same-Dataset Correlated Systematics)",
        fontsize=11.1, fontweight="bold", y=0.972,
    )
    save_png(fig, "Fig10_RCP_Separate_Physics_Summary_AllJetBins_n1_and_n2_eta1p6.png", artifact_dir)


# ==============================================================================
# Fig 11: Separate Dedicated R_CP^EEC 10-Source Systematic Breakdown (Same-Dataset Cancellation)
# ==============================================================================

def make_fig11_rcp_separate_error_budget(npz, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    fig, axes = plt.subplots(3, 5, figsize=(19.4, 11.2), sharex=True)
    fig.subplots_adjust(wspace=0.16, hspace=0.17, top=0.86, bottom=0.065, left=0.06, right=0.99)

    comp_styles = [
        ("jetEnergyResolution", "Jet energy resolution", "#1f77b4", "-"),
        ("jetEnergyCorrection", "Jet energy scale (split L2Rel+Res)", "#e41a1c", "-"),
        ("unfoldingTruth", "Unfolding prior shape (coherent)", "#2ca02c", "-"),
        ("unfoldingIterations", "Unfolding iterations", "#7f7f7f", "--"),
        ("centralityShift", "Centrality shift (±2%)", "#bcbd22", "--"),
        ("backgroundSubtraction", "Background subtraction (Mixed-Cone)", "#9467bd", "-"),
        ("trackSelection", "Track selection (L/T)", "#e377c2", "-."),
        ("trackPairEfficiency", "Track pair efficiency", "#17becf", "-"),
        ("monteCarloStatistics", "MC unfolding stats (50 rep)", "#8c564b", "-."),
    ]

    row_configs = [
        (0, "T0p5", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ 0–30%/50–90% ($n=1,\; \geq 0.5$ GeV)"),
        (1, "T1p0", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ 0–30%/50–90% ($n=1,\; \geq 1.0$ GeV)"),
        (2, "T2p0", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ 0–30%/50–90% ($n=1,\; \geq 2.0$ GeV)"),
    ]

    for row_i, t_tag, row_lbl in row_configs:
        for col, (jk, jlbl) in enumerate(JET_BINS_5):
            ax = axes[row_i, col]
            base = f"RCP_C0-30_over_C50-90__n1__{t_tag}__{jk}"
            nom = np.maximum(npz[f"r__{base}"][WIN], 1e-30)
            st_blk = 100.0 * npz[f"r_stat_blk__{base}"][WIN] / nom
            sy_tot = 100.0 * npz[f"r_syst_tot__{base}"][WIN] / nom

            ax.fill_between(centers_w, 0.0, sy_tot, color="#7a0177", alpha=0.11,
                            label="Total Systematic (Same-OO Correlated)" if (row_i == 0 and col == 0) else None)
            ax.plot(centers_w, sy_tot, color="#111111", lw=1.9)
            ax.plot(centers_w, st_blk, color="#000000", lw=1.35, ls="--",
                    label="Block-Resampled Stat (B=50)" if (row_i == 0 and col == 0) else None)

            for sk, slbl, scol, sls in comp_styles:
                sv = 100.0 * npz[f"r_syst_{sk}__{base}"][WIN] / nom
                ax.plot(centers_w, sv, color=scol, lw=1.25, ls=sls, label=slbl if (row_i == 0 and col == 0) else None)

            format_dr_axis(ax, show_xlabel=(row_i == 2), add_unity=False)
            ymax = max(4.8, 1.25 * float(np.max(np.maximum(sy_tot, st_blk))))
            ax.set_ylim(0.0, ymax)
            if row_i == 0:
                ax.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"{row_lbl}\nFractional Unc. [%]")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.52, 0.952), ncol=6, fontsize=8.0, frameon=True)
    fig.suptitle(
        r"Dedicated $R_{\mathrm{CP}}^{\mathrm{EEC}}$ (OO 0–30% / 50–90%) Systematic Uncertainty Breakdown — Same-Dataset Coherent Cancellation ($|\eta_{\mathrm{jet}}| < 1.6$, AN-2023/081 v13)",
        fontsize=11.3, fontweight="bold", y=0.988,
    )
    save_png(fig, "Fig11_RCP_Separate_Systematics_Breakdown_AllJetBins_eta1p6.png", artifact_dir)


# ==============================================================================
# Fig 12: Separate Dedicated R_CP^EEC vs. Theory (MIT Hybrid & LANL SCET_G) & Track-pT Evolution
# ==============================================================================

def make_fig12_rcp_separate_theory_and_evolution(npz, summary: dict, edges_w: np.ndarray, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    theory = json.loads((REPO / "plotting" / "literatureTheoryPredictions.json").read_text())
    hy05 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_0p5"]
    hy20 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_2p0"]
    sc_rcp100 = theory["SCETG_OO_5p36TeV_R04"]["centralities"]["R_CP_0_30_over_70_80"]["pt100GeV"]
    sc_rcp200 = theory["SCETG_OO_5p36TeV_R04"]["centralities"]["R_CP_0_30_over_70_80"]["pt200GeV"]
    chi2_db = summary["theory_chi2_comparisons"]

    fig, axes = plt.subplots(2, 3, figsize=(18.2, 9.6), sharex=True)
    fig.subplots_adjust(wspace=0.19, hspace=0.19, top=0.895, bottom=0.075, left=0.06, right=0.99)

    # (a) R_CP (0-30% / 50-90%) [40-80 GeV, >0.5 GeV] vs MIT Hybrid
    ax_a = axes[0, 0]
    for key_h, lbl_h, col_f, col_l, ls_h, z_h in [
        ("no_moliere_no_wake", "Hybrid E-loss Only", "#888888", "#555555", ":", 1.2),
        ("with_moliere_no_wake", "Hybrid Molière Only (No Wake)", "#e6ab02", "#b8860b", "--", 1.4),
        ("no_moliere_with_wake", "Hybrid Wake Only (No Molière)", "#4c72b0", "#2b4c7e", "-.", 1.6),
        ("with_moliere_with_wake", "Hybrid Wake + Molière (arXiv:2603.23596)", "#2ca02c", "#1b7837", "-", 1.8),
    ]:
        c = hy05[key_h]
        c2v = chi2_db["MIT_Hybrid_40_80GeV__T0p5"]["RCP_C0-30_over_C50-90"][key_h]["chi2_over_ndof_full_cov"]
        ax_a.fill_between(c["rl"], c["ylo"], c["yhi"], color=col_f, alpha=0.22, zorder=z_h)
        ax_a.plot(c["rl"], c["ymid"], color=col_l, lw=1.5, ls=ls_h, zorder=z_h + 0.05, label=rf"{lbl_h} ($\chi^2/\nu={c2v:.2f}$)")
    b_a = "RCP_C0-30_over_C50-90__n1__T0p5__J45"
    r_a = npz[f"r__{b_a}"][WIN]
    draw_step_band(ax_a, edges_w, r_a, npz[f"r_syst_corr__{b_a}"][WIN], "#7a0177", alpha=0.24, zorder=3.4)
    draw_uncorr_boxes(ax_a, edges_w, r_a, npz[f"r_syst_uncorr__{b_a}"][WIN], "#7a0177", zorder=3.8)
    ax_a.errorbar(centers_w, r_a, yerr=npz[f"r_stat_blk__{b_a}"][WIN], fmt="o", color="#7a0177", ms=4.4, lw=1.2, zorder=5,
                  label=r"CMS OO $R_{\mathrm{CP}}^{\mathrm{EEC}}$ 0–30%/50–90% [40–80 GeV]")
    format_dr_axis(ax_a, show_xlabel=False)
    ax_a.set_ylim(0.86, 1.30)
    ax_a.set_ylabel(r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ ($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 0.5$ GeV)")
    ax_a.set_title(r"(a) $R_{\mathrm{CP}}^{\mathrm{EEC}}$ [40–80 GeV, >0.5 GeV] vs. MIT Hybrid", fontweight="bold")
    ax_a.legend(loc="upper left", fontsize=6.8)

    # (b) R_CP (0-30% / 50-90%) [40-80 GeV, >2.0 GeV] vs MIT Hybrid
    ax_b = axes[0, 1]
    for key_h, lbl_h, col_f, col_l, ls_h, z_h in [
        ("no_moliere_no_wake", "Hybrid E-loss Only", "#888888", "#555555", ":", 1.2),
        ("with_moliere_no_wake", "Hybrid Molière Only (No Wake)", "#e6ab02", "#b8860b", "--", 1.4),
        ("no_moliere_with_wake", "Hybrid Wake Only (No Molière)", "#4c72b0", "#2b4c7e", "-.", 1.6),
        ("with_moliere_with_wake", "Hybrid Wake + Molière (arXiv:2603.23596)", "#2ca02c", "#1b7837", "-", 1.8),
    ]:
        c = hy20[key_h]
        c2v = chi2_db["MIT_Hybrid_40_80GeV__T2p0"]["RCP_C0-30_over_C50-90"][key_h]["chi2_over_ndof_full_cov"]
        ax_b.fill_between(c["rl"], c["ylo"], c["yhi"], color=col_f, alpha=0.22, zorder=z_h)
        ax_b.plot(c["rl"], c["ymid"], color=col_l, lw=1.5, ls=ls_h, zorder=z_h + 0.05, label=rf"{lbl_h} ($\chi^2/\nu={c2v:.2f}$)")
    b_b = "RCP_C0-30_over_C50-90__n1__T2p0__J45"
    r_b = npz[f"r__{b_b}"][WIN]
    draw_step_band(ax_b, edges_w, r_b, npz[f"r_syst_corr__{b_b}"][WIN], "#7a0177", alpha=0.24, zorder=3.4)
    draw_uncorr_boxes(ax_b, edges_w, r_b, npz[f"r_syst_uncorr__{b_b}"][WIN], "#7a0177", zorder=3.8)
    ax_b.errorbar(centers_w, r_b, yerr=npz[f"r_stat_blk__{b_b}"][WIN], fmt="o", color="#7a0177", ms=4.4, lw=1.2, zorder=5,
                  label=r"CMS OO $R_{\mathrm{CP}}^{\mathrm{EEC}}$ 0–30%/50–90% [40–80 GeV]")
    format_dr_axis(ax_b, show_xlabel=False)
    ax_b.set_ylim(0.86, 1.30)
    ax_b.set_ylabel(r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ ($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 2.0$ GeV)")
    ax_b.set_title(r"(b) $R_{\mathrm{CP}}^{\mathrm{EEC}}$ [40–80 GeV, >2.0 GeV] vs. MIT Hybrid", fontweight="bold")
    ax_b.legend(loc="upper left", fontsize=6.8)

    # (c) High-pT R_CP [100-200 GeV] vs LANL SCET_G R_CP (0-30% / 70-80%)
    ax_c = axes[0, 2]
    c2_sc05 = chi2_db["LANL_SCETG_100_200GeV"]["RCP_0to30_over_50to90_T0p5_vs_SCETG_RCP_100GeV"]["chi2_over_ndof_full_cov"]
    c2_sc20 = chi2_db["LANL_SCETG_100_200GeV"]["RCP_0to30_over_50to90_T2p0_vs_SCETG_RCP_100GeV"]["chi2_over_ndof_full_cov"]
    ax_c.fill_between(sc_rcp100["rl"], sc_rcp100["ylo"], sc_rcp100["yhi"], color="#009e73", alpha=0.23,
                      label=rf"$\mathrm{{SCET}}_{{\mathrm{{G}}}}$ OO $R_{{\mathrm{{CP}}}}$ 0–30%/70–80% (100 GeV)")
    ax_c.plot(sc_rcp100["rl"], sc_rcp100["ymid"], color="#006d2c", lw=1.4)
    ax_c.plot(sc_rcp200["rl"], sc_rcp200["ymid"], color="#006d2c", lw=1.35, ls="-.",
              label=r"$\mathrm{SCET}_{\mathrm{G}}$ OO $R_{\mathrm{CP}}$ 0–30%/70–80% (200 GeV)")
    for t_tag, tlbl, col_t, fmt_t, mx, c2s in [
        ("T0p5", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ (>0.5 GeV)", "#2ca02c", "D", 0.985, c2_sc05),
        ("T2p0", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ (>2.0 GeV)", "#7a0177", "o", 1.015, c2_sc20),
    ]:
        bt = f"RCP_C0-30_over_C50-90__n1__{t_tag}__J7"
        rv = npz[f"r__{bt}"][WIN]
        if t_tag == "T0p5":
            draw_step_band(ax_c, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], col_t, alpha=0.18)
            draw_uncorr_boxes(ax_c, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], col_t)
        else:
            draw_step_band(ax_c, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], col_t, alpha=0.22)
            draw_uncorr_boxes(ax_c, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], col_t)
        ax_c.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt_t, color=col_t, ms=4.1, lw=1.1,
                      label=rf"{tlbl} ($\chi^2/\nu={c2s:.2f}$)")
    format_dr_axis(ax_c, show_xlabel=False)
    ax_c.set_ylim(0.80, 1.38)
    ax_c.set_ylabel(r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ [100–200 GeV] ($n=1$)")
    ax_c.set_title(r"(c) $R_{\mathrm{CP}}^{\mathrm{EEC}}$ [100–200 GeV] vs. LANL $\mathrm{SCET}_{\mathrm{G}}$", fontweight="bold")
    ax_c.legend(loc="upper left", fontsize=6.7)

    # (d) R_CP Track-pT Evolution in [30-40 GeV]
    ax_d = axes[1, 0]
    for t_tag, tlbl, col_t, fmt_t, mx in [
        ("T0p5", r"$p_{\mathrm{T}}^{\mathrm{trk}} \geq 0.5$ GeV", "#2ca02c", "D", 0.982),
        ("T1p0", r"$p_{\mathrm{T}}^{\mathrm{trk}} \geq 1.0$ GeV", "#ff7f0e", "s", 1.000),
        ("T2p0", r"$p_{\mathrm{T}}^{\mathrm{trk}} \geq 2.0$ GeV", "#7a0177", "o", 1.018),
    ]:
        bt = f"RCP_C0-30_over_C50-90__n1__{t_tag}__J3"
        rv = npz[f"r__{bt}"][WIN]
        if t_tag in ("T0p5", "T2p0"):
            draw_step_band(ax_d, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], col_t, alpha=0.18)
            draw_uncorr_boxes(ax_d, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], col_t)
        ax_d.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt_t, color=col_t, ms=4.0, lw=1.1, label=tlbl)
    format_dr_axis(ax_d, show_xlabel=True)
    ax_d.set_ylim(0.86, 1.30)
    ax_d.set_ylabel(r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ 0–30%/50–90% [30–40 GeV]")
    ax_d.set_title(r"(d) $R_{\mathrm{CP}}^{\mathrm{EEC}}$ Track-$p_{\mathrm{T}}$ Evolution [30–40 GeV]", fontweight="bold")
    ax_d.legend(loc="upper left", fontsize=7.3)

    # (e) R_CP Track-pT Evolution in [40-80 GeV]
    ax_e = axes[1, 1]
    for t_tag, tlbl, col_t, fmt_t, mx in [
        ("T0p5", r"$p_{\mathrm{T}}^{\mathrm{trk}} \geq 0.5$ GeV", "#2ca02c", "D", 0.982),
        ("T1p0", r"$p_{\mathrm{T}}^{\mathrm{trk}} \geq 1.0$ GeV", "#ff7f0e", "s", 1.000),
        ("T2p0", r"$p_{\mathrm{T}}^{\mathrm{trk}} \geq 2.0$ GeV", "#7a0177", "o", 1.018),
    ]:
        bt = f"RCP_C0-30_over_C50-90__n1__{t_tag}__J45"
        rv = npz[f"r__{bt}"][WIN]
        if t_tag in ("T0p5", "T2p0"):
            draw_step_band(ax_e, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], col_t, alpha=0.18)
            draw_uncorr_boxes(ax_e, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], col_t)
        ax_e.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt_t, color=col_t, ms=4.0, lw=1.1, label=tlbl)
    format_dr_axis(ax_e, show_xlabel=True)
    ax_e.set_ylim(0.86, 1.30)
    ax_e.set_ylabel(r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ 0–30%/50–90% [40–80 GeV]")
    ax_e.set_title(r"(e) $R_{\mathrm{CP}}^{\mathrm{EEC}}$ Track-$p_{\mathrm{T}}$ Evolution [40–80 GeV]", fontweight="bold")
    ax_e.legend(loc="upper left", fontsize=7.3)

    # (f) R_CP Centrality Ordering (0-30%/50-90% vs 30-50%/50-90%) in [40-80 GeV] (>0.5 & >2.0 GeV)
    ax_f = axes[1, 2]
    for r_k, t_tag, rlbl, rcol, fmt, mx in [
        ("RCP_C0-30_over_C50-90", "T0p5", "0–30% / 50–90% (>0.5 GeV)", "#7a0177", "o", 0.982),
        ("RCP_C30-50_over_C50-90", "T0p5", "30–50% / 50–90% (>0.5 GeV)", "#1f78b4", "s", 1.000),
        ("RCP_C0-30_over_C50-90", "T2p0", "0–30% / 50–90% (>2.0 GeV)", "#d95f02", "^", 1.018),
    ]:
        bt = f"{r_k}__n1__{t_tag}__J45"
        rv = npz[f"r__{bt}"][WIN]
        draw_step_band(ax_f, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], rcol, alpha=0.18)
        draw_uncorr_boxes(ax_f, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], rcol)
        ax_f.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt, color=rcol, ms=4.0, lw=1.1, label=rlbl)
    format_dr_axis(ax_f, show_xlabel=True)
    ax_f.set_ylim(0.86, 1.30)
    ax_f.set_ylabel(r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ [40–80 GeV] ($n=1$)")
    ax_f.set_title(r"(f) $R_{\mathrm{CP}}^{\mathrm{EEC}}$ Centrality Ordering [40–80 GeV]", fontweight="bold")
    ax_f.legend(loc="upper left", fontsize=7.0)

    fig.suptitle(
        r"Dedicated CMS Run-3 OO $R_{\mathrm{CP}}^{\mathrm{EEC}}$ (5.36 TeV, $|\eta_{\mathrm{jet}}| < 1.6$) vs. Theory & Track-$p_{\mathrm{T}}$ Evolution — Same-Dataset Correlated Systematics",
        fontsize=11.1, fontweight="bold", y=0.968,
    )
    save_png(fig, "Fig12_RCP_Separate_Theory_and_TrackPt_Evolution_eta1p6.png", artifact_dir)


# ==============================================================================
# Fig 13: Separate Dedicated OO / ppRef EEC Ratios Across All 5 Jet-pT Bins & Track Cuts
# ==============================================================================

def make_fig13_oo_over_pp_separate_ratios(npz, edges_w: np.ndarray, centers_w: np.ndarray, artifact_dir: Path | None) -> None:
    fig, axes = plt.subplots(4, 5, figsize=(19.4, 13.4), sharex=True)
    fig.subplots_adjust(wspace=0.16, hspace=0.15, top=0.915, bottom=0.055, left=0.06, right=0.99)

    row_defs = [
        (0, "n1", "T0p5", r"OO / ppRef ($n=1,\; \geq 0.5$ GeV)", (0.84, 1.32)),
        (1, "n1", "T1p0", r"OO / ppRef ($n=1,\; \geq 1.0$ GeV)", (0.84, 1.32)),
        (2, "n1", "T2p0", r"OO / ppRef ($n=1,\; \geq 2.0$ GeV)", (0.84, 1.32)),
    ]

    for row_i, pw_tag, t_tag, ylbl, ylim in row_defs:
        for col, (jk, jlbl) in enumerate(JET_BINS_5):
            ax = axes[row_i, col]
            for r_k, rlbl, rcol, fmt, mx in [
                ("OO_noCentSel_over_ppRef", "OO 0–100% (NoCentSel) / ppRef", "#0b4f8a", "o", 0.980),
                ("OO_C0-30_over_ppRef", "OO 0–30% / ppRef", "#d95f02", "s", 0.996),
                ("OO_C30-50_over_ppRef", "OO 30–50% / ppRef", "#7570b3", "^", 1.012),
                ("OO_C50-90_over_ppRef", "OO 50–90% / ppRef", "#2ca02c", "D", 1.028),
            ]:
                bt = f"{r_k}__{pw_tag}__{t_tag}__{jk}"
                rv = npz[f"r__{bt}"][WIN]
                if r_k in ("OO_noCentSel_over_ppRef", "OO_C0-30_over_ppRef"):
                    draw_step_band(ax, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], rcol, alpha=0.20)
                    draw_uncorr_boxes(ax, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], rcol)
                ax.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt, color=rcol, ms=3.7, lw=1.05, label=rlbl if col == 0 else None)
            format_dr_axis(ax, show_xlabel=False)
            ax.set_ylim(*ylim)
            if row_i == 0:
                ax.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"{ylbl}\nBars: Stat | Boxes: Uncorr | Band: Corr")
                ax.legend(loc="upper left", fontsize=6.8)

    # Row 3: E^2-weighted (n=2) OO / ppRef for >= 1.0 and >= 2.0 GeV
    for col, (jk, _) in enumerate(JET_BINS_5):
        ax3 = axes[3, col]
        for r_k, t_tag, rlbl, rcol, fmt, mx in [
            ("OO_noCentSel_over_ppRef", "T1p0", r"OO 0–100% / ppRef ($n=2,\; \geq 1$ GeV)", "#0b4f8a", "o", 0.985),
            ("OO_C0-30_over_ppRef", "T1p0", r"OO 0–30% / ppRef ($n=2,\; \geq 1$ GeV)", "#d95f02", "s", 1.000),
            ("OO_noCentSel_over_ppRef", "T2p0", r"OO 0–100% / ppRef ($n=2,\; \geq 2$ GeV)", "#17becf", "^", 1.015),
        ]:
            bt = f"{r_k}__n2__{t_tag}__{jk}"
            rv = npz[f"r__{bt}"][WIN]
            if (r_k, t_tag) == ("OO_noCentSel_over_ppRef", "T1p0"):
                draw_step_band(ax3, edges_w, rv, npz[f"r_syst_corr__{bt}"][WIN], rcol, alpha=0.20)
                draw_uncorr_boxes(ax3, edges_w, rv, npz[f"r_syst_uncorr__{bt}"][WIN], rcol)
            ax3.errorbar(centers_w * mx, rv, yerr=npz[f"r_stat_blk__{bt}"][WIN], fmt=fmt, color=rcol, ms=3.7, lw=1.05, label=rlbl if col == 0 else None)
        format_dr_axis(ax3, show_xlabel=True)
        ax3.set_ylim(0.72, 1.48)
        if col == 0:
            ax3.set_ylabel(r"OO / ppRef ($n=2$)" + "\nBars: Stat | Boxes: Uncorr | Band: Corr")
            ax3.legend(loc="upper left", fontsize=6.75)

    fig.suptitle(
        r"CMS Run-3 OO / ppRef EEC Ratios (5.36 TeV, $|\eta_{\mathrm{jet}}| < 1.6$) — All Centrality, Jet-$p_{\mathrm{T}}$ & Track-$p_{\mathrm{T}}$ Bins (AN-2023/081 v13 Systematics)",
        fontsize=11.1, fontweight="bold", y=0.972,
    )
    save_png(fig, "Fig13_OO_over_ppRef_Separate_Ratios_AllJetBins_AllTrackCuts_n1_and_n2_eta1p6.png", artifact_dir)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--artifact-dir", type=Path, default=None, help="Artifact directory to copy PNGs into")
    ap.add_argument("--only-trackpt2", action="store_true", help="Only render Fig8 and Fig9 (track pT >= 2 GeV suite)")
    ap.add_argument("--only-oo-ratios", action="store_true", help="Only render Fig13 (dedicated OO/ppRef EEC ratios grid)")
    args = ap.parse_args()

    setup_style()
    npz = np.load(CACHE_DIR / "final_signoff_eta1p6_bundle.npz")
    summary = json.loads((CACHE_DIR / "final_signoff_eta1p6_summary.json").read_text())
    clos_npz = np.load(CACHE_DIR / "oomc_mixing_closure" / "oomc_mixing_lookup_closure_bundle.npz")

    edges = npz["dr_edges"]
    edges_w = edges[WIN.start : WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])

    if args.only_oo_ratios:
        make_fig13_oo_over_pp_separate_ratios(npz, edges_w, centers_w, args.artifact_dir)
        return 0

    if not args.only_trackpt2:
        make_fig1_oomc_closure(npz, clos_npz, summary["oomc_mixing_lookup_closure_summary"], edges_w, centers_w, args.artifact_dir)
        make_fig2_block_covariances(npz, centers_w, args.artifact_dir)
        make_fig3_jec_unfolding_bkg_peripheral(npz, summary, edges_w, centers_w, args.artifact_dir)
        make_fig4_tracking_and_pair_variations(npz, summary, centers_w, args.artifact_dir)
        make_fig5_error_budget_breakdown(npz, centers_w, args.artifact_dir)
        make_fig6_selection_matched_theory(npz, summary, edges_w, centers_w, args.artifact_dir)
        make_fig7_grand_physics_summary(npz, edges_w, centers_w, args.artifact_dir)
        make_fig10_rcp_separate_physics_summary(npz, edges_w, centers_w, args.artifact_dir)
        make_fig11_rcp_separate_error_budget(npz, centers_w, args.artifact_dir)
        make_fig12_rcp_separate_theory_and_evolution(npz, summary, edges_w, centers_w, args.artifact_dir)
        make_fig13_oo_over_pp_separate_ratios(npz, edges_w, centers_w, args.artifact_dir)
    make_fig8_trackpt2gev_physics_summary(npz, edges_w, centers_w, args.artifact_dir)
    make_fig9_trackpt2gev_error_budget(npz, centers_w, args.artifact_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
