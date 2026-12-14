#!/usr/bin/env python3
"""Raw-DATA EEC QA comparison: OO_lowpt (inclusive & centralities) vs. pp ZeroBias (+ pp HardProbes [40,80) check).

Read-only with respect to all DATA ROOT files. Saves PNG ONLY (no PDFs).
Outputs:
  - figures/jetQA/DATA/rawEEC_OO_vs_ppZB_n1_pTtrk2GeV.png
  - figures/jetQA/DATA/rawEEC_OO_vs_ppZB_n2_lowTrkPt_and_ppHPcheck.png
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

REPO = Path(__file__).resolve().parent.parent
OUT_DIR = REPO / "figures" / "jetQA" / "DATA"
ARTIFACT_DIR = Path(
    "/afs/cern.ch/user/j/jvelazqu/.gemini/antigravity/brain/"
    "302b69d3-f1c3-4496-9226-02c0d3f785db"
)

OO_PATH = "/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_lowpt_merged.root"
PP_ZB_PATH = "/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_ZeroBiasPlusForward1_lowpt_merged.root"
PP_HP_PATH = "/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_merged.root"

# Native AN reporting window: bins 5..27 (1-based) = indices 4..26 (0-based), Delta r in [0.00732, 0.3976]
WIN = slice(4, 27)


def setup_mpl():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 10,
        "axes.linewidth": 1.1,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": False,
    })


def find_bin_range(ax, lo, hi):
    b1 = ax.FindBin(lo + 1e-4)
    b2 = ax.FindBin(hi - 1e-4)
    if abs(ax.GetBinLowEdge(b1) - lo) > 1e-2 or abs(ax.GetBinUpEdge(b2) - hi) > 1e-2:
        raise RuntimeError(
            f"Axis edge mismatch for [{lo}, {hi}): got [{ax.GetBinLowEdge(b1)}, {ax.GetBinUpEdge(b2)})"
        )
    return b1, b2


def reset_axes(h):
    for i in range(h.GetNdimensions()):
        h.GetAxis(i).SetRange(0, 0)


def project_pair_type(h, j_rng, t_rng, c_rng, p_bin, w_bin):
    reset_axes(h)
    h.GetAxis(1).SetRange(j_rng[0], j_rng[1])
    h.GetAxis(2).SetRange(t_rng[0], t_rng[1])
    h.GetAxis(3).SetRange(c_rng[0], c_rng[1])
    h.GetAxis(4).SetRange(p_bin, p_bin)
    h.GetAxis(6).SetRange(w_bin, w_bin)
    hp = h.Projection(0)
    n = hp.GetNbinsX()
    edges = np.array([hp.GetBinLowEdge(b) for b in range(1, n + 2)], dtype=float)
    val = np.array([hp.GetBinContent(b) for b in range(1, n + 1)], dtype=float)
    err = np.array([hp.GetBinError(b) for b in range(1, n + 1)], dtype=float)
    reset_axes(h)
    return edges, val, err


def extract_eec_signal(h, jet_lo, jet_hi, trk_lo, trk_hi, c_rng, power, subtract_mixed=True):
    """Extract raw (or Mixed-cone subtracted) unit-area normalized EEC density on WIN."""
    j_rng = find_bin_range(h.GetAxis(1), jet_lo, jet_hi)
    t_rng = find_bin_range(h.GetAxis(2), trk_lo, trk_hi)
    w_bin = power  # bin 1 -> n=1, bin 2 -> n=2

    edges, raw_c, raw_e = project_pair_type(h, j_rng, t_rng, c_rng, 1, w_bin)  # enum 0 -> bin 1
    w = np.diff(edges)
    raw_d = raw_c / w
    raw_v = (raw_e / w) ** 2

    if subtract_mixed:
        _, jm1_c, jm1_e = project_pair_type(h, j_rng, t_rng, c_rng, 4, w_bin)  # enum 3 -> bin 4
        _, m11_c, m11_e = project_pair_type(h, j_rng, t_rng, c_rng, 5, w_bin)  # enum 4 -> bin 5
        _, jm2_c, jm2_e = project_pair_type(h, j_rng, t_rng, c_rng, 6, w_bin)  # enum 5 -> bin 6
        _, m12_c, m12_e = project_pair_type(h, j_rng, t_rng, c_rng, 7, w_bin)  # enum 6 -> bin 7
        _, m22_c, m22_e = project_pair_type(h, j_rng, t_rng, c_rng, 8, w_bin)  # enum 7 -> bin 8

        bmix_c = 0.5 * (jm1_c + jm2_c) + 0.5 * (m11_c + m22_c) - m12_c
        bmix_v_c = 0.25 * (jm1_e ** 2 + jm2_e ** 2 + m11_e ** 2 + m22_e ** 2) + m12_e ** 2
        bmix_d = bmix_c / w
        bmix_v = bmix_v_c / (w ** 2)

        sig_d = raw_d - bmix_d
        sig_v = raw_v + bmix_v
    else:
        bmix_d = np.zeros_like(raw_d)
        sig_d = raw_d.copy()
        sig_v = raw_v.copy()

    w_win = np.zeros_like(w)
    w_win[WIN] = w[WIN]
    area = float(np.sum(sig_d * w_win))
    if area <= 0:
        raise RuntimeError(f"Nonpositive signal area {area} for J[{jet_lo},{jet_hi}) T>={trk_lo} n={power}")
    q = sig_d / area
    jac = np.eye(len(sig_d)) / area - np.outer(q, w_win) / area
    cov_q = jac @ np.diag(sig_v) @ jac.T
    err_q = np.sqrt(np.maximum(0.0, np.diag(cov_q)))

    raw_area = float(np.sum(raw_d * w_win))
    bg_frac = float(np.sum(bmix_d * w_win) / raw_area) if raw_area > 0 else 0.0
    bg_profile = np.divide(bmix_d, raw_d, out=np.zeros_like(bmix_d), where=raw_d > 0)

    return {
        "edges": edges,
        "centers": 0.5 * (edges[:-1] + edges[1:]),
        "raw_d": raw_d,
        "bmix_d": bmix_d,
        "sig_d": sig_d,
        "q": q,
        "eq": err_q,
        "bg_frac": bg_frac,
        "bg_profile": bg_profile,
    }


def ratio_q(num, den):
    qn, eqn = num["q"][WIN], num["eq"][WIN]
    qd, eqd = den["q"][WIN], den["eq"][WIN]
    r = qn / qd
    er = np.abs(r) * np.sqrt((eqn / np.abs(qn)) ** 2 + (eqd / np.abs(qd)) ** 2)
    return r, er


def main():
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    f_oo = ROOT.TFile.Open(OO_PATH, "READ")
    f_zb = ROOT.TFile.Open(PP_ZB_PATH, "READ")
    f_hp = ROOT.TFile.Open(PP_HP_PATH, "READ")
    h_oo = f_oo.Get("energyEnergyCorrelator")
    h_zb = f_zb.Get("energyEnergyCorrelator")
    h_hp = f_hp.Get("energyEnergyCorrelator")

    jet_bins = [(20, 30), (30, 40), (40, 60), (60, 80), (80, 100), (100, 200)]
    oo_cents = [
        ("OO 0–90%", (1, 3), "#6a3d9a", "--", None, 1.75),
        ("OO 0–30%", (1, 1), "#d62728", "-", "o", 1.50),
        ("OO 30–50%", (2, 2), "#1f77b4", "-", "s", 1.35),
        ("OO 50–90%", (3, 3), "#2ca02c", "-", "^", 1.35),
    ]

    # Cache n=1 & n=2 for pT_trk > 2.0 GeV across all 6 jet bins
    cache = {}
    for pwr in (1, 2):
        for jlo, jhi in jet_bins:
            cache[("ppZB", pwr, 2.0, jlo, jhi)] = extract_eec_signal(h_zb, jlo, jhi, 2.0, 300.0, (1, 1), pwr, subtract_mixed=False)
            cache[("ppZB_sub", pwr, 2.0, jlo, jhi)] = extract_eec_signal(h_zb, jlo, jhi, 2.0, 300.0, (1, 1), pwr, subtract_mixed=True)
            for clbl, crng, _, _, _, _ in oo_cents:
                cache[(clbl, pwr, 2.0, jlo, jhi)] = extract_eec_signal(h_oo, jlo, jhi, 2.0, 300.0, crng, pwr, subtract_mixed=True)

    # Also cache n=1 for pT_trk > 0.5 and > 1.0 GeV across all 6 bins (OO 0-90%, OO 0-30%, ppZB)
    for tlo in (0.5, 1.0):
        for jlo, jhi in jet_bins:
            cache[("ppZB", 1, tlo, jlo, jhi)] = extract_eec_signal(h_zb, jlo, jhi, tlo, 300.0, (1, 1), 1, subtract_mixed=False)
            cache[("OO 0–90%", 1, tlo, jlo, jhi)] = extract_eec_signal(h_oo, jlo, jhi, tlo, 300.0, (1, 3), 1, subtract_mixed=True)
            cache[("OO 0–30%", 1, tlo, jlo, jhi)] = extract_eec_signal(h_oo, jlo, jhi, tlo, 300.0, (1, 1), 1, subtract_mixed=True)

    # Matched [40, 80) GeV cross-check: ppZB vs ppHP and OO 0-90% / OO 50-90% / OO 0-30%
    for pwr in (1, 2):
        cache[("ppZB_40_80", pwr)] = extract_eec_signal(h_zb, 40, 80, 2.0, 300.0, (1, 1), pwr, subtract_mixed=False)
        cache[("ppHP_40_80", pwr)] = extract_eec_signal(h_hp, 40, 80, 2.0, 300.0, (1, 1), pwr, subtract_mixed=False)
        cache[("OO90_40_80", pwr)] = extract_eec_signal(h_oo, 40, 80, 2.0, 300.0, (1, 3), pwr, subtract_mixed=True)
        cache[("OO0_40_80", pwr)] = extract_eec_signal(h_oo, 40, 80, 2.0, 300.0, (1, 1), pwr, subtract_mixed=True)
        cache[("OO50_40_80", pwr)] = extract_eec_signal(h_oo, 40, 80, 2.0, 300.0, (3, 3), pwr, subtract_mixed=True)

    f_oo.Close()
    f_zb.Close()
    f_hp.Close()

    # =================== Diagnostic Printouts ===================
    centers = cache[("ppZB", 1, 2.0, 40, 60)]["centers"][WIN]
    m_lo = (centers >= 0.01) & (centers <= 0.025)
    m_mid = (centers >= 0.05) & (centers <= 0.12)
    m_hi = centers >= 0.20

    print("=== RAW EEC QA Summary (n=1, pT_trk > 2.0 GeV, Mixed-Subtracted OO vs Unsubtracted ppZB) ===")
    for jlo, jhi in jet_bins:
        d_pp = cache[("ppZB", 1, 2.0, jlo, jhi)]
        d_oo90 = cache[("OO 0–90%", 1, 2.0, jlo, jhi)]
        d_oo0 = cache[("OO 0–30%", 1, 2.0, jlo, jhi)]
        d_oo50 = cache[("OO 50–90%", 1, 2.0, jlo, jhi)]
        r90, _ = ratio_q(d_oo90, d_pp)
        r0, _ = ratio_q(d_oo0, d_pp)
        r50, _ = ratio_q(d_oo50, d_pp)
        pk_pp = centers[int(np.argmax(d_pp["q"][WIN]))]
        pk_oo = centers[int(np.argmax(d_oo90["q"][WIN]))]
        print(
            f"  J[{jlo:3d},{jhi:3d}): peak(pp={pk_pp:.3f}, OO={pk_oo:.3f}) | "
            f"Bmix/Raw(0-30={d_oo0['bg_frac']*100:5.2f}%, 0-90={d_oo90['bg_frac']*100:5.2f}%) | "
            f"OO(0-90)/ppZB[lo={np.mean(r90[m_lo]):.3f}, mid={np.mean(r90[m_mid]):.3f}, wide={np.mean(r90[m_hi]):.3f}] | "
            f"OO(0-30)/ppZB[lo={np.mean(r0[m_lo]):.3f}, wide={np.mean(r0[m_hi]):.3f}] | "
            f"OO(50-90)/ppZB[lo={np.mean(r50[m_lo]):.3f}, wide={np.mean(r50[m_hi]):.3f}]"
        )

    print("\n=== RAW EEC QA Summary (n=2, pT_trk > 2.0 GeV) ===")
    for jlo, jhi in jet_bins:
        d_pp = cache[("ppZB", 2, 2.0, jlo, jhi)]
        d_oo90 = cache[("OO 0–90%", 2, 2.0, jlo, jhi)]
        d_oo0 = cache[("OO 0–30%", 2, 2.0, jlo, jhi)]
        r90, _ = ratio_q(d_oo90, d_pp)
        r0, _ = ratio_q(d_oo0, d_pp)
        print(
            f"  J[{jlo:3d},{jhi:3d}): Bmix/Raw(0-30={d_oo0['bg_frac']*100:5.2f}%) | "
            f"OO(0-90)/ppZB[lo={np.mean(r90[m_lo]):.3f}, mid={np.mean(r90[m_mid]):.3f}, wide={np.mean(r90[m_hi]):.3f}] | "
            f"OO(0-30)/ppZB[lo={np.mean(r0[m_lo]):.3f}, wide={np.mean(r0[m_hi]):.3f}]"
        )

    print("\n=== Low-Track-pT Background Fraction in OO 0-30% (n=1) ===")
    for tlo in (0.5, 1.0, 2.0):
        vals = [f"J{jlo}-{jhi}:{cache[('OO 0–30%', 1, tlo, jlo, jhi)]['bg_frac']*100:.1f}%" for jlo, jhi in jet_bins]
        print(f"  pT_trk > {tlo:3.1f} GeV: " + " | ".join(vals))

    print("\n=== Matched [40, 80) GeV Cross-Check: ppZB vs pp HardProbes (pT_trk > 2.0 GeV) ===")
    for pwr in (1, 2):
        r_zb_hp, er_zb_hp = ratio_q(cache[("ppZB_40_80", pwr)], cache[("ppHP_40_80", pwr)])
        r_oo90_zb, _ = ratio_q(cache[("OO90_40_80", pwr)], cache[("ppZB_40_80", pwr)])
        r_oo90_hp, _ = ratio_q(cache[("OO90_40_80", pwr)], cache[("ppHP_40_80", pwr)])
        r_oo50_zb, _ = ratio_q(cache[("OO50_40_80", pwr)], cache[("ppZB_40_80", pwr)])
        r_oo50_hp, _ = ratio_q(cache[("OO50_40_80", pwr)], cache[("ppHP_40_80", pwr)])
        print(
            f"  n={pwr}: ppZB/ppHP[lo={np.mean(r_zb_hp[m_lo]):.4f}, mid={np.mean(r_zb_hp[m_mid]):.4f}, wide={np.mean(r_zb_hp[m_hi]):.4f}] | "
            f"OO50-90/ppZB[lo={np.mean(r_oo50_zb[m_lo]):.3f}, wide={np.mean(r_oo50_zb[m_hi]):.3f}] vs "
            f"OO50-90/ppHP[lo={np.mean(r_oo50_hp[m_lo]):.3f}, wide={np.mean(r_oo50_hp[m_hi]):.3f}]"
        )

    # =================== FIGURE 1: All 6 Jet pT Bins (n=1, pT_trk > 2 GeV) ===================
    fig1 = plt.figure(figsize=(15.4, 11.6))
    gs1 = fig1.add_gridspec(4, 3, height_ratios=[1.15, 0.95, 1.15, 0.95], hspace=0.28, wspace=0.19,
                            left=0.07, right=0.98, top=0.915, bottom=0.06)
    fig1.suptitle(
        r"Raw-DATA EEC QA: $\mathrm{OO}$ (Inclusive & Centralities, Mixed-Sub.) vs. $\mathrm{pp}$ ZeroBias  ($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}}>2\;\mathrm{GeV}$)",
        fontsize=12.6, fontweight="bold", y=0.96,
    )

    for idx, (jlo, jhi) in enumerate(jet_bins):
        block = idx // 3  # 0 for first 3 bins, 1 for last 3 bins
        col = idx % 3
        ax_top = fig1.add_subplot(gs1[2 * block, col])
        ax_rat = fig1.add_subplot(gs1[2 * block + 1, col])

        d_pp = cache[("ppZB", 1, 2.0, jlo, jhi)]
        ax_top.errorbar(centers, d_pp["q"][WIN], yerr=d_pp["eq"][WIN], fmt="D-", ms=3.0, lw=1.55, color="#111111",
                        label="pp ZeroBias (unsub.)" if idx == 0 else None, zorder=5)

        for clbl, _, clr, ls, mkr, lw in oo_cents:
            d_oo = cache[(clbl, 1, 2.0, jlo, jhi)]
            fmt = f"{mkr}{ls}" if mkr else ls
            ax_top.errorbar(centers, d_oo["q"][WIN], yerr=d_oo["eq"][WIN], fmt=fmt, ms=2.8 if mkr else 0, lw=lw, color=clr,
                            label=clbl if idx == 0 else None)
            r, er = ratio_q(d_oo, d_pp)
            # For high-pT bins where ppZB stats are still growing, draw clean line + translucent error bars
            ax_rat.errorbar(centers, r, yerr=er, fmt=fmt, ms=2.9 if mkr else 0, lw=lw, color=clr,
                            elinewidth=0.95, alpha=0.92, label=clbl if idx == 0 else None)

        ax_top.set_xscale("log")
        ax_top.set_yscale("log")
        ax_top.set_xlim(0.0073, 0.398)
        ax_top.set_ylim(0.18, 22.0)
        ax_top.set_title(f"{jlo} < $p_{{\\mathrm{{T}}}}^{{\\mathrm{{jet}}}}$ < {jhi} GeV", fontsize=10.6, fontweight="bold")
        if col == 0:
            ax_top.set_ylabel(r"$\frac{1}{\mathrm{EEC}}\frac{\mathrm{d}\,\mathrm{EEC}}{\mathrm{d}\Delta r}$")
        if idx == 0:
            ax_top.legend(loc="upper left", fontsize=7.2)
        pk_pp = centers[int(np.argmax(d_pp["q"][WIN]))]
        pk_oo = centers[int(np.argmax(cache[("OO 0–90%", 1, 2.0, jlo, jhi)]["q"][WIN]))]
        ax_top.text(0.96, 0.94, f"Peak $\\Delta r$:\nppZB={pk_pp:.3f}\nOO={pk_oo:.3f}",
                    transform=ax_top.transAxes, ha="right", va="top", fontsize=7.2,
                    bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="0.75", alpha=0.88))

        ax_rat.axhline(1.0, color="0.35", ls="--", lw=1.0)
        ax_rat.set_xscale("log")
        ax_rat.set_xlim(0.0073, 0.398)
        ax_rat.set_ylim(0.72, 1.38 if idx < 4 else 1.48)
        if col == 0:
            ax_rat.set_ylabel("Raw OO / ppZB")
        if block == 1:
            ax_rat.set_xlabel(r"$\Delta r$")
        if idx == 0:
            ax_rat.legend(loc="upper right", fontsize=6.9, ncol=2)

    fig1.text(
        0.5, 0.012,
        "Raw DATA (no unfolding yet; Mixed-cone subtracted OO, unsubtracted ppZB; pT_trk > 2.0 GeV = 100% pair-efficiency supported). Remaining ppZB shards pending.",
        ha="center", fontsize=8.6, style="italic", color="0.25",
    )
    out1 = OUT_DIR / "rawEEC_OO_vs_ppZB_n1_pTtrk2GeV.png"
    fig1.savefig(out1, dpi=180)
    plt.close(fig1)
    shutil.copy2(out1, ARTIFACT_DIR / out1.name)

    # =================== FIGURE 2: n=2 + Low-Track-pT Scan (incl. 80-100) + ppZB vs ppHP Check + Bg Fraction ===================
    fig2 = plt.figure(figsize=(17.2, 10.8))
    outer = fig2.add_gridspec(3, 1, hspace=0.34, left=0.06, right=0.985, top=0.905, bottom=0.068)
    gs_r0 = outer[0].subgridspec(1, 4, wspace=0.18)
    gs_r1 = outer[1].subgridspec(1, 4, wspace=0.18)
    gs_r2 = outer[2].subgridspec(1, 3, wspace=0.20)
    fig2.suptitle(
        r"Raw-DATA EEC QA: $n=2$, Low-$p_{\mathrm{T}}^{\mathrm{trk}}$ Scan ($30\text{–}100\;\mathrm{GeV}$), $\mathrm{ppZB}$ vs. $\mathrm{ppHP}$ $[40,80)$ Check, & Background Fraction",
        fontsize=12.6, fontweight="bold", y=0.955,
    )

    scan_bins = [(30, 40), (40, 60), (60, 80), (80, 100)]

    # Row 0: n=2 raw OO / ppZB in 30-40, 40-60, 60-80, 80-100 GeV (pT_trk > 2 GeV)
    for col, (jlo, jhi) in enumerate(scan_bins):
        ax = fig2.add_subplot(gs_r0[0, col])
        d_pp = cache[("ppZB", 2, 2.0, jlo, jhi)]
        for clbl, _, clr, ls, mkr, lw in [oo_cents[0], oo_cents[1], oo_cents[3]]:
            d_oo = cache[(clbl, 2, 2.0, jlo, jhi)]
            r, er = ratio_q(d_oo, d_pp)
            fmt = f"{mkr}{ls}" if mkr else ls
            ax.errorbar(centers, r, yerr=er, fmt=fmt, ms=2.9 if mkr else 0, lw=lw, color=clr,
                        elinewidth=0.9, label=clbl if col == 0 else None)
        ax.axhline(1.0, color="0.35", ls="--", lw=1.0)
        ax.set_xscale("log")
        ax.set_xlim(0.0073, 0.398)
        ax.set_ylim(0.68, 1.42 if col == 3 else 1.38)
        ax.set_title(f"{jlo} < $p_{{\\mathrm{{T}}}}^{{\\mathrm{{jet}}}}$ < {jhi} GeV", fontsize=10.6, fontweight="bold")
        if col == 0:
            ax.set_ylabel(r"Raw OO / ppZB ($n=2,\; p_{\mathrm{T}}^{\mathrm{trk}}>2$)")
            ax.legend(loc="lower left", fontsize=7.4)

    # Row 1: Track-pT threshold scan on OO 0-90% / ppZB (n=1: >2.0, >1.0, >0.5 GeV) in 30-40..80-100 GeV
    t_styles = [
        (2.0, r"$p_{\mathrm{T}}^{\mathrm{trk}}>2.0$ GeV (pair corr. 100%)", "#111111", "o-", 1.55),
        (1.0, r"$p_{\mathrm{T}}^{\mathrm{trk}}>1.0$ GeV (pair=1 below 2 GeV)", "#d62728", "s--", 1.45),
        (0.5, r"$p_{\mathrm{T}}^{\mathrm{trk}}>0.5$ GeV (pair=1 below 2 GeV)", "#1f77b4", "^:", 1.45),
    ]
    for col, (jlo, jhi) in enumerate(scan_bins):
        ax = fig2.add_subplot(gs_r1[0, col])
        for tlo, lbl, clr, fmt, lw in t_styles:
            d_oo = cache[("OO 0–90%", 1, tlo, jlo, jhi)]
            d_pp = cache[("ppZB", 1, tlo, jlo, jhi)]
            r, er = ratio_q(d_oo, d_pp)
            ax.errorbar(centers, r, yerr=er, fmt=fmt, ms=2.9, lw=lw, color=clr, elinewidth=0.9,
                        label=lbl if col == 0 else None)
        ax.axhline(1.0, color="0.35", ls="--", lw=1.0)
        ax.set_xscale("log")
        ax.set_xlim(0.0073, 0.398)
        ax.set_ylim(0.75, 1.38)
        if col == 0:
            ax.set_ylabel(r"Raw OO (0–90%) / ppZB ($n=1$)")
            ax.legend(loc="upper right", fontsize=6.7)

    # Row 2, Col 0: Direct ppZB / ppHP shape check in matched [40, 80) GeV
    ax_p = fig2.add_subplot(gs_r2[0, 0])
    r1_zh, er1_zh = ratio_q(cache[("ppZB_40_80", 1)], cache[("ppHP_40_80", 1)])
    r2_zh, er2_zh = ratio_q(cache[("ppZB_40_80", 2)], cache[("ppHP_40_80", 2)])
    ax_p.errorbar(centers, r1_zh, yerr=er1_zh, fmt="o-", ms=3.2, lw=1.55, color="#111111", label="ppZB / ppHP ($n=1$)")
    ax_p.errorbar(centers, r2_zh, yerr=er2_zh, fmt="s--", ms=3.0, lw=1.45, color="#1f77b4", label="ppZB / ppHP ($n=2$)")
    ax_p.axhline(1.0, color="0.35", ls="--", lw=1.0)
    ax_p.set_xscale("log")
    ax_p.set_xlim(0.0073, 0.398)
    ax_p.set_ylim(0.84, 1.18)
    ax_p.set_xlabel(r"$\Delta r$")
    ax_p.set_ylabel("ppZB / pp HardProbes")
    ax_p.set_title("Matched [40, 80) GeV: ppZB vs. ppHP ($p_{\\mathrm{T}}^{\\mathrm{trk}}>2$)", fontsize=9.9, fontweight="bold")
    ax_p.legend(loc="upper left", fontsize=7.5)

    # Row 2, Col 1: OO 0-90% & 50-90% divided by ppZB vs ppHP in [40, 80) GeV (n=1)
    ax_o = fig2.add_subplot(gs_r2[0, 1])
    r90_zb, er90_zb = ratio_q(cache[("OO90_40_80", 1)], cache[("ppZB_40_80", 1)])
    r90_hp, er90_hp = ratio_q(cache[("OO90_40_80", 1)], cache[("ppHP_40_80", 1)])
    r50_zb, er50_zb = ratio_q(cache[("OO50_40_80", 1)], cache[("ppZB_40_80", 1)])
    r50_hp, er50_hp = ratio_q(cache[("OO50_40_80", 1)], cache[("ppHP_40_80", 1)])
    ax_o.errorbar(centers, r90_zb, yerr=er90_zb, fmt="o-", ms=3.0, lw=1.5, color="#6a3d9a", label="OO 0–90% / ppZB")
    ax_o.errorbar(centers, r90_hp, yerr=er90_hp, fmt="o--", ms=2.8, mfc="white", lw=1.3, color="#6a3d9a", alpha=0.75, label="OO 0–90% / ppHP")
    ax_o.errorbar(centers, r50_zb, yerr=er50_zb, fmt="^-", ms=3.0, lw=1.5, color="#2ca02c", label="OO 50–90% / ppZB")
    ax_o.errorbar(centers, r50_hp, yerr=er50_hp, fmt="^--", ms=2.8, mfc="white", lw=1.3, color="#2ca02c", alpha=0.75, label="OO 50–90% / ppHP")
    ax_o.axhline(1.0, color="0.35", ls="--", lw=1.0)
    ax_o.set_xscale("log")
    ax_o.set_xlim(0.0073, 0.398)
    ax_o.set_ylim(0.84, 1.24)
    ax_o.set_xlabel(r"$\Delta r$")
    ax_o.set_ylabel("Raw OO / pp ($n=1$)")
    ax_o.set_title("Matched [40, 80) GeV: Impact of Unbiased ppZB", fontsize=9.9, fontweight="bold")
    ax_o.legend(loc="lower left", fontsize=7.1, ncol=2)

    # Row 2, Col 2: Mixed-Cone Background Fraction B_mix / Raw vs Delta r in OO 0-30% (n=1, pT_trk > 2 GeV)
    ax_b = fig2.add_subplot(gs_r2[0, 2])
    bg_styles = [
        ((20, 30), "#e41a1c", "o-"),
        ((30, 40), "#ff7f00", "s-"),
        ((40, 60), "#984ea3", "^-"),
        ((60, 80), "#377eb8", "D-"),
        ((80, 100), "#17becf", "P-"),
        ((100, 200), "#2ca02c", "v-"),
    ]
    for (jlo, jhi), clr, fmt in bg_styles:
        d = cache[("OO 0–30%", 1, 2.0, jlo, jhi)]
        ax_b.plot(centers, d["bg_profile"][WIN] * 100.0, fmt, ms=2.8, lw=1.4, color=clr,
                  label=f"{jlo}–{jhi} GeV (int. {d['bg_frac']*100:.1f}%)")
    ax_b.set_xscale("log")
    ax_b.set_xlim(0.0073, 0.398)
    ax_b.set_ylim(0.0, 58.0)
    ax_b.set_xlabel(r"$\Delta r$")
    ax_b.set_ylabel(r"$B_{\mathrm{mix}} / \mathrm{Raw}$ [%]  (OO 0–30%, $n=1$)")
    ax_b.set_title("Mixed-Cone Background Fraction ($p_{\\mathrm{T}}^{\\mathrm{trk}}>2$ GeV)", fontsize=9.9, fontweight="bold")
    ax_b.legend(loc="upper left", fontsize=7.1)

    fig2.text(
        0.5, 0.012,
        "Raw DATA QA (no unfolding yet). Note: pT_trk < 2.0 GeV currently falls back to unity pair-efficiency (tables start at 2.0 GeV).",
        ha="center", fontsize=8.6, style="italic", color="0.25",
    )
    out2 = OUT_DIR / "rawEEC_OO_vs_ppZB_n2_lowTrkPt_and_ppHPcheck.png"
    fig2.savefig(out2, dpi=180)
    plt.close(fig2)
    shutil.copy2(out2, ARTIFACT_DIR / out2.name)

    print("\nSaved PNG figures in", OUT_DIR)
    sys.stdout.flush()


if __name__ == "__main__":
    main()
    os._exit(0)
