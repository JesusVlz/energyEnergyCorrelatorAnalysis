#!/usr/bin/env python3
"""Compare inclusive jet pT distributions across OO MB, pp ZeroBias, and pp HardProbes DATA.

Read-only with respect to all DATA files.
Outputs:
  - figures/jetQA/DATA/inclusiveJetPt_OO_ppZB_ppHardProbes_DATA.png
  - copy of PNG in conversation artifact directory for visual verification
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


def load_spectra():
    specs = {}

    f_oo = ROOT.TFile.Open(OO_PATH, "READ")
    if not f_oo or f_oo.IsZombie():
        raise RuntimeError(f"Cannot open {OO_PATH}")
    h_oo = f_oo.Get("inclusiveJet")
    ax_pt = h_oo.GetAxis(0)
    edges = np.array([ax_pt.GetBinLowEdge(b) for b in range(1, ax_pt.GetNbins() + 2)], dtype=float)
    ax_c = h_oo.GetAxis(4)
    for ic, lbl in [(1, "OO 0-30%"), (2, "OO 30-50%"), (3, "OO 50-90%")]:
        ax_c.SetRange(ic, ic)
        hp = h_oo.Projection(0)
        specs[lbl] = np.array([hp.GetBinContent(b) for b in range(1, hp.GetNbinsX() + 1)], dtype=float)
    ax_c.SetRange(1, 3)
    hp_all = h_oo.Projection(0)
    specs["OO 0-90%"] = np.array([hp_all.GetBinContent(b) for b in range(1, hp_all.GetNbinsX() + 1)], dtype=float)
    f_oo.Close()

    for lbl, path in [("pp ZeroBias", PP_ZB_PATH), ("pp HardProbes", PP_HP_PATH)]:
        f = ROOT.TFile.Open(path, "READ")
        if not f or f.IsZombie():
            raise RuntimeError(f"Cannot open {path}")
        h = f.Get("inclusiveJet")
        hp = h.Projection(0)
        e_chk = np.array([hp.GetBinLowEdge(b) for b in range(1, hp.GetNbinsX() + 2)], dtype=float)
        if not np.allclose(edges, e_chk):
            raise RuntimeError(f"Binning mismatch in {path}")
        specs[lbl] = np.array([hp.GetBinContent(b) for b in range(1, hp.GetNbinsX() + 1)], dtype=float)
        f.Close()

    return edges, specs


def norm_and_err(counts, m_norm):
    s = float(counts[m_norm].sum())
    n = counts / s
    # Poisson relative error (including norm variance approximately negligible vs bin error, include exact bin error)
    en = np.sqrt(np.maximum(counts, 0.0)) / s
    return n, en, s


def ratio_with_err(n_num, e_num, n_den, e_den):
    r = np.full_like(n_num, np.nan)
    er = np.full_like(n_num, np.nan)
    ok = (n_num > 0) & (n_den > 0)
    r[ok] = n_num[ok] / n_den[ok]
    er[ok] = r[ok] * np.sqrt((e_num[ok] / n_num[ok]) ** 2 + (e_den[ok] / n_den[ok]) ** 2)
    return r, er


def local_alpha(edges, counts):
    centers = 0.5 * (edges[:-1] + edges[1:])
    mid_x = np.sqrt(centers[:-1] * centers[1:])
    a = np.full(len(centers) - 1, np.nan)
    ea = np.full(len(centers) - 1, np.nan)
    for i in range(len(centers) - 1):
        if counts[i] > 0 and counts[i + 1] > 0:
            dlnp = np.log(centers[i + 1] / centers[i])
            a[i] = -np.log(counts[i + 1] / counts[i]) / dlnp
            ea[i] = np.sqrt(1.0 / counts[i] + 1.0 / counts[i + 1]) / dlnp
    return mid_x, a, ea


def main():
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    edges, specs = load_spectra()
    centers = 0.5 * (edges[:-1] + edges[1:])
    widths = np.diff(edges)
    m_norm = (edges[:-1] >= 60) & (edges[1:] <= 120)

    n_zb, e_zb, s_zb = norm_and_err(specs["pp ZeroBias"], m_norm)
    n_hp, e_hp, s_hp = norm_and_err(specs["pp HardProbes"], m_norm)
    n_oo0, e_oo0, s_oo0 = norm_and_err(specs["OO 0-30%"], m_norm)
    n_oo50, e_oo50, s_oo50 = norm_and_err(specs["OO 50-90%"], m_norm)
    n_oo90, e_oo90, s_oo90 = norm_and_err(specs["OO 0-90%"], m_norm)

    r_hp_zb, er_hp_zb = ratio_with_err(n_hp, e_hp, n_zb, e_zb)
    r_oo0_zb, er_oo0_zb = ratio_with_err(n_oo0, e_oo0, n_zb, e_zb)
    r_oo50_zb, er_oo50_zb = ratio_with_err(n_oo50, e_oo50, n_zb, e_zb)

    hp_mult_60_200 = specs["pp HardProbes"][(edges[:-1] >= 60) & (edges[1:] <= 200)].sum() / specs["pp ZeroBias"][(edges[:-1] >= 60) & (edges[1:] <= 200)].sum()
    print(f"pp HardProbes / pp ZeroBias raw count multiplier on [60, 200) GeV: {hp_mult_60_200:.2f}x")
    print("\n=== 5-GeV Shape Ratios vs Unbiased pp ZeroBias (Normalized on [60, 120) GeV) ===")
    print("  [lo, hi) |    pp_ZB |    pp_HP |   OO 0-30% | ppHP/ppZB | OO0-30/ppZB | OO50-90/ppZB")
    for b in range(len(centers)):
        if 15 <= edges[b] < 140:
            print(
                f"  [{edges[b]:3.0f},{edges[b+1]:3.0f}) | {specs['pp ZeroBias'][b]:8,.0f} | "
                f"{specs['pp HardProbes'][b]:8,.0f} | {specs['OO 0-30%'][b]:10,.0f} | "
                f"{r_hp_zb[b]:9.4f} | {r_oo0_zb[b]:11.4f} | {r_oo50_zb[b]:12.4f}"
            )

    print("\n=== Interval Totals Across All 3 DATA Samples ===")
    for lo, hi in [(20, 30), (30, 40), (40, 60), (60, 80), (80, 100), (100, 200), (200, 500)]:
        m = (edges[:-1] >= lo) & (edges[1:] <= hi)
        print(
            f"  [{lo:3d},{hi:3d}): OO 0-30%={specs['OO 0-30%'][m].sum():10,.0f} | "
            f"OO 50-90%={specs['OO 50-90%'][m].sum():9,.0f} | "
            f"ppZB={specs['pp ZeroBias'][m].sum():9,.0f} | "
            f"ppHP={specs['pp HardProbes'][m].sum():10,.0f} "
            f"(ppHP/ppZB={specs['pp HardProbes'][m].sum()/max(1.0, specs['pp ZeroBias'][m].sum()):5.2f}x)"
        )

    # ========================== 4-Panel Figure ==========================
    fig = plt.figure(figsize=(15.2, 10.6))
    gs = fig.add_gridspec(2, 2, hspace=0.31, wspace=0.22, left=0.075, right=0.975, top=0.90, bottom=0.08)
    fig.suptitle(
        r"Inclusive Jet $p_{\mathrm{T}}$ QA Comparison — $\mathrm{OO}$ MB, $\mathrm{pp}$ ZeroBias, and $\mathrm{pp}$ HardProbes DATA ($\sqrt{s_{\mathrm{NN}}}=5.36\;\mathrm{TeV}$)",
        fontsize=12.4, fontweight="bold", y=0.955,
    )

    m_plot = (edges[:-1] >= 15) & (edges[1:] <= 255)
    guide_edges = (20, 30, 40, 60, 80, 100, 200)

    # --- Panel (a): Raw differential yields dN/dpT ---
    ax_a = fig.add_subplot(gs[0, 0])
    raw_styles = [
        ("OO 0-90%", "0.40", "--", None, 1.35),
        ("OO 0-30%", "#d62728", "-", "o", 1.55),
        ("OO 30-50%", "#ff7f0e", "-", "v", 1.30),
        ("OO 50-90%", "#2ca02c", "-", "^", 1.35),
        ("pp HardProbes", "#1f77b4", "-", "s", 1.55),
        ("pp ZeroBias", "#111111", "-", "D", 1.55),
    ]
    for lbl, clr, ls, mkr, lw in raw_styles:
        y = specs[lbl][m_plot] / widths[m_plot]
        x = centers[m_plot]
        nz = y > 0
        ax_a.plot(x[nz], y[nz], ls=ls, marker=mkr, ms=3.0 if mkr else 0, lw=lw, color=clr, label=lbl)

    for xe in guide_edges:
        ax_a.axvline(xe, color="0.78", ls=":", lw=0.85, zorder=0)
    ax_a.set_yscale("log")
    ax_a.set_xlim(14, 256)
    ax_a.set_ylim(1.5e0, 4e7)
    ax_a.set_xlabel(r"$p_{\mathrm{T}}^{\mathrm{jet}}$ [GeV]")
    ax_a.set_ylabel(r"$\mathrm{d}N_{\mathrm{jets}} / \mathrm{d}p_{\mathrm{T}}^{\mathrm{jet}}$ [$\mathrm{GeV}^{-1}$]")
    ax_a.set_title("(a) Raw Inclusive Jet $p_{\\mathrm{T}}$ Differential Yields (5 GeV Bins)", fontsize=10.6, fontweight="bold")
    ax_a.legend(loc="upper right", fontsize=7.8, ncol=2)
    ax_a.text(
        0.03, 0.05,
        f"Above 60 GeV: pp HardProbes has {hp_mult_60_200:.1f}× more jets than ppZB.\n"
        "Dotted vertical lines: [20, 30, 40, 60, 80, 100, 200] GeV.",
        transform=ax_a.transAxes, fontsize=7.2, va="bottom",
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.72", alpha=0.92),
    )

    # --- Panel (b): Shape-normalized spectra (unit sum on [60, 120)) ---
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.axvspan(14, 55, color="#1f77b4", alpha=0.07, label="pp HardProbes turn-on (<55 GeV)")
    norm_styles = [
        ("OO 0-90%", n_oo90, "0.45", "--", None, 1.35),
        ("OO 0-30%", n_oo0, "#d62728", "-", "o", 1.55),
        ("OO 50-90%", n_oo50, "#2ca02c", "-", "^", 1.35),
        ("pp HardProbes", n_hp, "#1f77b4", "-", "s", 1.55),
        ("pp ZeroBias", n_zb, "#111111", "-", "D", 1.60),
    ]
    for lbl, arr, clr, ls, mkr, lw in norm_styles:
        y = arr[m_plot]
        x = centers[m_plot]
        nz = y > 0
        ax_b.plot(x[nz], y[nz], ls=ls, marker=mkr, ms=3.0 if mkr else 0, lw=lw, color=clr, label=lbl)
    ax_b.axvline(55, color="#1f77b4", ls="--", lw=1.0, alpha=0.75)
    ax_b.set_yscale("log")
    ax_b.set_xlim(14, 256)
    ax_b.set_ylim(2e-4, 3e2)
    ax_b.set_xlabel(r"$p_{\mathrm{T}}^{\mathrm{jet}}$ [GeV]")
    ax_b.set_ylabel(r"Normalized Yield per 5 GeV Bin  (Unit Sum on $[60,120)$ GeV)")
    ax_b.set_title("(b) Shape-Normalized Spectra (Aligned on $[60, 120)$ GeV Plateau)", fontsize=10.6, fontweight="bold")
    ax_b.legend(loc="upper right", fontsize=7.6)

    # --- Panel (c): Shape ratios relative to unbiased pp ZeroBias ---
    ax_c = fig.add_subplot(gs[1, 0])
    ax_c.axvspan(14, 55, color="#1f77b4", alpha=0.07)
    m_c = (edges[:-1] >= 20) & (edges[1:] <= 165)
    ax_c.errorbar(centers[m_c], r_hp_zb[m_c], yerr=er_hp_zb[m_c], fmt="s-", ms=3.8, lw=1.65, color="#1f77b4",
                  label="pp HardProbes / pp ZeroBias (exact turn-on)")
    ax_c.errorbar(centers[m_c], r_oo0_zb[m_c], yerr=er_oo0_zb[m_c], fmt="o-", ms=3.4, lw=1.45, color="#d62728",
                  label="OO 0–30% / pp ZeroBias")
    ax_c.errorbar(centers[m_c], r_oo50_zb[m_c], yerr=er_oo50_zb[m_c], fmt="^-", ms=3.4, lw=1.35, color="#2ca02c",
                  label="OO 50–90% / pp ZeroBias")
    ax_c.axhline(1.0, color="0.35", ls="--", lw=1.0)
    ax_c.axvline(55, color="#1f77b4", ls="--", lw=1.0, alpha=0.75)

    # Exact dynamic callouts
    b40 = int(np.where(np.isclose(edges[:-1], 40))[0][0])
    b45 = int(np.where(np.isclose(edges[:-1], 45))[0][0])
    b50 = int(np.where(np.isclose(edges[:-1], 50))[0][0])
    b55 = int(np.where(np.isclose(edges[:-1], 55))[0][0])
    b60 = int(np.where(np.isclose(edges[:-1], 60))[0][0])
    ax_c.annotate(
        f"ppHP / ppZB turn-on:\n"
        f"40–45 GeV: {r_hp_zb[b40]:.2f} | 45–50: {r_hp_zb[b45]:.2f}\n"
        f"50–55 GeV: {r_hp_zb[b50]:.2f} | ≥55–60: {r_hp_zb[b55]:.2f}–{r_hp_zb[b60]:.2f} (plateau)",
        xy=(52.5, r_hp_zb[b50]), xytext=(68, 0.36),
        arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.2),
        fontsize=7.3, color="#124c78",
        bbox=dict(boxstyle="round,pad=0.24", fc="#eef6ff", ec="#1f77b4", alpha=0.92),
    )

    ax_c.set_xlim(18, 166)
    ax_c.set_ylim(0.0, 1.48)
    ax_c.set_xlabel(r"$p_{\mathrm{T}}^{\mathrm{jet}}$ [GeV]")
    ax_c.set_ylabel(r"Normalized Shape Ratio  (Sample / pp ZeroBias)$_{[60,120)}$")
    ax_c.set_title("(c) Direct Shape Ratios Relative to Unbiased pp ZeroBias", fontsize=10.6, fontweight="bold")
    ax_c.legend(loc="lower right", fontsize=7.5)

    # --- Panel (d): Local power-law slope alpha(pT) ---
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.axvspan(14, 55, color="#1f77b4", alpha=0.07)
    mx, a_oo0, ea_oo0 = local_alpha(edges, specs["OO 0-30%"])
    _, a_oo50, ea_oo50 = local_alpha(edges, specs["OO 50-90%"])
    _, a_zb, ea_zb = local_alpha(edges, specs["pp ZeroBias"])
    _, a_hp, ea_hp = local_alpha(edges, specs["pp HardProbes"])

    md = (mx >= 16) & (mx <= 135)
    ax_d.errorbar(mx[md], a_oo0[md], yerr=ea_oo0[md], fmt="o-", ms=3.2, lw=1.45, color="#d62728", label="OO 0–30%")
    ax_d.errorbar(mx[md], a_oo50[md], yerr=ea_oo50[md], fmt="^--", ms=3.0, lw=1.25, color="#2ca02c", label="OO 50–90%")
    ax_d.errorbar(mx[md], a_zb[md], yerr=ea_zb[md], fmt="D-", ms=3.4, lw=1.55, color="#111111", label="pp ZeroBias (unbiased ≥20 GeV)")
    ax_d.errorbar(mx[md], a_hp[md], yerr=ea_hp[md], fmt="s-", ms=3.4, lw=1.55, color="#1f77b4", label="pp HardProbes (plateau ≥55 GeV)")
    ax_d.axhline(5.3, color="0.45", ls="--", lw=1.0)
    ax_d.axvline(55, color="#1f77b4", ls="--", lw=1.0, alpha=0.75)

    ax_d.text(
        0.41, 0.31,
        "pp ZeroBias & OO follow clean QCD\npower law ($\\alpha \\approx 4.9\\text{–}5.6$) down to 20–30 GeV;\npp HardProbes matches plateau for $\\geq 55$ GeV!",
        transform=ax_d.transAxes, fontsize=7.3, va="bottom",
        bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="0.65", alpha=0.92),
    )

    ax_d.set_xlim(14, 138)
    ax_d.set_ylim(-5.0, 6.8)
    ax_d.set_xlabel(r"$p_{\mathrm{T}}^{\mathrm{jet}}$ [GeV]")
    ax_d.set_ylabel(r"Local Slope $\alpha(p_{\mathrm{T}}) = -\mathrm{d}\ln(\mathrm{d}N/\mathrm{d}p_{\mathrm{T}}) / \mathrm{d}\ln p_{\mathrm{T}}$")
    ax_d.set_title("(d) Local Power-Law Index $\\alpha(p_{\\mathrm{T}})$ Across Samples", fontsize=10.6, fontweight="bold")
    ax_d.legend(loc="lower right", fontsize=7.4)

    fig.text(
        0.5, 0.015,
        "Inputs: OODATA_lowpt_merged.root (5.17B MB), ppDATA_ZeroBiasPlusForward1_lowpt_merged.root (608M ZB), ppDATA_merged.root (25.8M HardProbes).",
        ha="center", fontsize=8.5, style="italic", color="0.25",
    )

    fig.savefig(OUT_DIR / "inclusiveJetPt_OO_ppZB_ppHardProbes_DATA.png", dpi=180)
    plt.close(fig)

    shutil.copy2(
        OUT_DIR / "inclusiveJetPt_OO_ppZB_ppHardProbes_DATA.png",
        ARTIFACT_DIR / "inclusiveJetPt_OO_ppZB_ppHardProbes_DATA.png",
    )
    print("\nSaved inclusiveJetPt_OO_ppZB_ppHardProbes_DATA.png in", OUT_DIR)
    sys.stdout.flush()


if __name__ == "__main__":
    main()
    os._exit(0)
