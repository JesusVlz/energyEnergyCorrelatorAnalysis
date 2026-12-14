#!/usr/bin/env python3
"""Low-pT trigger turn-on & spectral-slope study on representative OO & pp DATA samples.

Compares:
  - projected/merged_eecOO2025_processed_121026.root (inclusive jet pT down to 15 GeV)
  - projected/merged_eecpp2024_run3_v7_processed.root (inclusive jet pT down to 20 GeV)
against full merged DATA (>= 40 GeV):
  - /eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_merged.root
  - /eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_merged.root

Read-only with respect to all frozen Phase-1/2 files.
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
OUT_DIR = REPO / "figures" / "minimal_preliminary_summary_20261201"
ARTIFACT_DIR = Path(
    "/afs/cern.ch/user/j/jvelazqu/.gemini/antigravity/brain/"
    "302b69d3-f1c3-4496-9226-02c0d3f785db"
)

OO_REP_PATH = REPO / "projected/merged_eecOO2025_processed_121026.root"
PP_REP_PATH = REPO / "projected/merged_eecpp2024_run3_v7_processed.root"
OO_FULL_PATH = "/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_merged.root"
PP_FULL_PATH = "/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_merged.root"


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


def load_rep_spectra():
    rep = {}
    f_oo = ROOT.TFile.Open(str(OO_REP_PATH), "READ")
    if not f_oo or f_oo.IsZombie():
        raise RuntimeError(f"Cannot open {OO_REP_PATH}")
    edges = None
    for idx, lbl in [(0, "OO_rep 0-30%"), (1, "OO_rep 30-50%"), (2, "OO_rep 50-90%")]:
        h = f_oo.Get(f"inclusiveJet/inclusiveJetPt_C{idx}")
        if not h:
            raise RuntimeError(f"Missing inclusiveJetPt_C{idx} in {OO_REP_PATH}")
        edges = np.array([h.GetBinLowEdge(b) for b in range(1, h.GetNbinsX() + 2)], dtype=float)
        rep[lbl] = np.array([h.GetBinContent(b) for b in range(1, h.GetNbinsX() + 1)], dtype=float)
    rep["OO_rep 0-90%"] = rep["OO_rep 0-30%"] + rep["OO_rep 30-50%"] + rep["OO_rep 50-90%"]
    f_oo.Close()

    f_pp = ROOT.TFile.Open(str(PP_REP_PATH), "READ")
    if not f_pp or f_pp.IsZombie():
        raise RuntimeError(f"Cannot open {PP_REP_PATH}")
    h_pp = f_pp.Get("inclusiveJet/inclusiveJetPt_C0")
    if not h_pp:
        raise RuntimeError(f"Missing inclusiveJetPt_C0 in {PP_REP_PATH}")
    edges_pp = np.array([h_pp.GetBinLowEdge(b) for b in range(1, h_pp.GetNbinsX() + 2)], dtype=float)
    if not np.allclose(edges, edges_pp):
        raise RuntimeError("Binning mismatch between OO_rep and pp_rep")
    rep["pp_rep"] = np.array([h_pp.GetBinContent(b) for b in range(1, h_pp.GetNbinsX() + 1)], dtype=float)
    f_pp.Close()
    return edges, rep


def load_full_spectra():
    full = {}
    f_oo = ROOT.TFile.Open(OO_FULL_PATH, "READ")
    if not f_oo or f_oo.IsZombie():
        raise RuntimeError(f"Cannot open {OO_FULL_PATH}")
    h_oo = f_oo.Get("inclusiveJet")
    ax_pt = h_oo.GetAxis(0)
    edges = np.array([ax_pt.GetBinLowEdge(b) for b in range(1, ax_pt.GetNbins() + 2)], dtype=float)
    ax_c = h_oo.GetAxis(4)
    for ic, lbl in [(1, "OO_full 0-30%"), (2, "OO_full 30-50%"), (3, "OO_full 50-90%")]:
        ax_c.SetRange(ic, ic)
        hp = h_oo.Projection(0)
        full[lbl] = np.array([hp.GetBinContent(b) for b in range(1, hp.GetNbinsX() + 1)], dtype=float)
    ax_c.SetRange(1, 3)
    hp_all = h_oo.Projection(0)
    full["OO_full 0-90%"] = np.array([hp_all.GetBinContent(b) for b in range(1, hp_all.GetNbinsX() + 1)], dtype=float)
    f_oo.Close()

    f_pp = ROOT.TFile.Open(PP_FULL_PATH, "READ")
    if not f_pp or f_pp.IsZombie():
        raise RuntimeError(f"Cannot open {PP_FULL_PATH}")
    h_pp = f_pp.Get("inclusiveJet")
    hp_pp = h_pp.Projection(0)
    full["pp_full"] = np.array([hp_pp.GetBinContent(b) for b in range(1, hp_pp.GetNbinsX() + 1)], dtype=float)
    f_pp.Close()
    return edges, full


def local_alpha(edges, counts):
    """Compute local power-law slope alpha = -d ln(dN/dpT) / d ln(pT) between adjacent bins."""
    centers = 0.5 * (edges[:-1] + edges[1:])
    mid_x = np.sqrt(centers[:-1] * centers[1:])
    alpha = np.full(len(centers) - 1, np.nan)
    for i in range(len(centers) - 1):
        if counts[i] > 0 and counts[i + 1] > 0:
            alpha[i] = -np.log(counts[i + 1] / counts[i]) / np.log(centers[i + 1] / centers[i])
    return mid_x, alpha


def sum_interval(edges, counts, lo, hi):
    m = (edges[:-1] >= lo - 1e-6) & (edges[1:] <= hi + 1e-6)
    return float(counts[m].sum())


def main():
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    edges, rep = load_rep_spectra()
    edges_full, full = load_full_spectra()
    if not np.allclose(edges, edges_full):
        raise RuntimeError("Binning mismatch between representative and full DATA files")

    centers = 0.5 * (edges[:-1] + edges[1:])
    m_norm = (edges[:-1] >= 80) & (edges[1:] <= 120)

    scale_oo0 = full["OO_full 0-30%"][m_norm].sum() / rep["OO_rep 0-30%"][m_norm].sum()
    scale_oo50 = full["OO_full 50-90%"][m_norm].sum() / rep["OO_rep 50-90%"][m_norm].sum()
    scale_oo90 = full["OO_full 0-90%"][m_norm].sum() / rep["OO_rep 0-90%"][m_norm].sum()
    scale_pp = full["pp_full"][m_norm].sum() / rep["pp_rep"][m_norm].sum()
    print(f"Luminosity scale (Full / Rep on [80,120) GeV): OO 0-30%={scale_oo0:.2f}x, OO 50-90%={scale_oo50:.2f}x, OO 0-90%={scale_oo90:.2f}x, pp={scale_pp:.2f}x")

    # Normalized spectra (unit sum on [80, 120))
    oo_rep_n = rep["OO_rep 0-90%"] / rep["OO_rep 0-90%"][m_norm].sum()
    pp_rep_n = rep["pp_rep"] / rep["pp_rep"][m_norm].sum()
    oo_full_n = full["OO_full 0-90%"] / full["OO_full 0-90%"][m_norm].sum()
    pp_full_n = full["pp_full"] / full["pp_full"][m_norm].sum()

    rat_rep = np.divide(pp_rep_n, oo_rep_n, out=np.full_like(pp_rep_n, np.nan), where=oo_rep_n > 0)
    rat_full = np.divide(pp_full_n, oo_full_n, out=np.full_like(pp_full_n, np.nan), where=oo_full_n > 0)

    print("\n=== Empirical pp/OO Turn-On Proxy (Normalized to [80,120) GeV) ===")
    for lo in range(20, 100, 5):
        b = int(np.where(np.isclose(edges[:-1], lo))[0][0])
        r_f = f"{rat_full[b]:.4f}" if np.isfinite(rat_full[b]) and full["OO_full 0-90%"][b] > 0 else "   n/a"
        print(f"  [{lo:3d},{lo+5:3d}): rep={rat_rep[b]:.4f} | full={r_f}")

    # Scaled full-luminosity counts for low-pT intervals (using exact full >=40 and scaled rep <40)
    def full_or_scaled(lbl_full, lbl_rep, scale, lo, hi):
        tot = 0.0
        for b in range(len(edges) - 1):
            if edges[b] >= lo - 1e-6 and edges[b + 1] <= hi + 1e-6:
                if edges[b] >= 40 - 1e-6 and edges[b + 1] <= 200 + 1e-6:
                    tot += full[lbl_full][b]
                else:
                    tot += rep[lbl_rep][b] * scale
        return tot

    print("\n=== Scaled Full-Luminosity OO Counts Below 40 GeV (Using Rep Scale Factor) ===")
    for lo, hi in [(20, 30), (25, 40), (30, 40), (30, 50), (40, 60), (50, 70), (60, 80), (70, 95), (95, 200), (100, 200)]:
        n0 = full_or_scaled("OO_full 0-30%", "OO_rep 0-30%", scale_oo0, lo, hi)
        n50 = full_or_scaled("OO_full 50-90%", "OO_rep 50-90%", scale_oo50, lo, hi)
        npp = full_or_scaled("pp_full", "pp_rep", scale_pp, lo, hi)
        print(f"  [{lo:3d},{hi:3d}): OO 0-30%={n0:11,.0f} | OO 50-90%={n50:10,.0f} | pp={npp:11,.0f}")

    # ========================== 4-Panel Figure ==========================
    fig = plt.figure(figsize=(15.0, 10.6))
    gs = fig.add_gridspec(2, 2, hspace=0.31, wspace=0.22, left=0.075, right=0.975, top=0.90, bottom=0.085)
    fig.suptitle(
        r"Low-$p_{\mathrm{T}}$ Trigger Turn-On & Spectral Slope Study — Representative $\mathrm{OO}$ & $\mathrm{pp}$ Samples ($\sqrt{s_{\mathrm{NN}}}=5.36\;\mathrm{TeV}$)",
        fontsize=12.6, fontweight="bold", y=0.955,
    )

    # --- Panel (a): Shape-normalized spectra down to 15 GeV ---
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.axvspan(14, 40, color="#d62728", alpha=0.10, label="pp severe turn-on (<40 GeV)")
    ax_a.axvspan(40, 50, color="#ff7f00", alpha=0.11, label="pp turn-on shoulder (40–50 GeV)")

    m_a = (edges[:-1] >= 15) & (edges[1:] <= 220)
    m_f = (edges[:-1] >= 40) & (edges[1:] <= 200)
    oo0_rep_n = rep["OO_rep 0-30%"] / rep["OO_rep 0-30%"][m_norm].sum()
    oo50_rep_n = rep["OO_rep 50-90%"] / rep["OO_rep 50-90%"][m_norm].sum()

    ax_a.plot(centers[m_a], oo_rep_n[m_a], "-", lw=1.7, color="#d62728", label="OO rep 0–90% (down to 15 GeV)")
    ax_a.plot(centers[m_a], oo50_rep_n[m_a], "--", lw=1.3, color="#2ca02c", label="OO rep 50–90%")
    nz_pp = m_a & (pp_rep_n > 0)
    ax_a.plot(centers[nz_pp], pp_rep_n[nz_pp], "D-", ms=3.0, lw=1.6, color="#111111", label="pp rep (down to 20 GeV)")
    ax_a.plot(centers[m_f], oo_full_n[m_f], "o", ms=3.2, mfc="none", mew=1.1, color="#d62728", alpha=0.8, label="OO full merged (≥40 GeV)")
    ax_a.plot(centers[m_f], pp_full_n[m_f], "s", ms=3.0, mfc="none", mew=1.1, color="#1f77b4", alpha=0.85, label="pp full merged (≥40 GeV)")

    ax_a.axvline(50, color="0.30", ls=":", lw=1.05)
    ax_a.set_yscale("log")
    ax_a.set_xlim(14, 222)
    ax_a.set_ylim(2e-4, 4e2)
    ax_a.set_xlabel(r"$p_{\mathrm{T}}^{\mathrm{jet}}$ [GeV]")
    ax_a.set_ylabel(r"Normalized Yield per 5 GeV Bin  (Unit Sum on $[80,120)$ GeV)")
    ax_a.set_title("(a) Inclusive Jet $p_{\\mathrm{T}}$ Shapes: OO Power Law vs. pp Turn-On", fontsize=10.6, fontweight="bold")
    ax_a.legend(loc="upper right", fontsize=7.4)

    # --- Panel (b): Empirical pp / OO turn-on proxy ---
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.axvspan(14, 40, color="#d62728", alpha=0.10)
    ax_b.axvspan(40, 50, color="#ff7f00", alpha=0.11)
    m_b = (edges[:-1] >= 15) & (edges[1:] <= 180)
    m_bf = (edges[:-1] >= 40) & (edges[1:] <= 180)
    ax_b.plot(centers[m_b], rat_rep[m_b], "o-", ms=3.6, lw=1.7, color="#111111", label="Representative samples: (pp / OO)$_{\\mathrm{norm}}$")
    ax_b.plot(centers[m_bf], rat_full[m_bf], "s--", ms=3.4, mfc="white", mew=1.3, lw=1.5, color="#1f77b4", label="Full merged DATA: (pp / OO)$_{\\mathrm{norm}}$ (≥40 GeV)")
    ax_b.axhline(1.0, color="0.40", ls="--", lw=1.0)
    ax_b.axvline(50, color="0.30", ls=":", lw=1.05)

    ax_b.annotate("30–35 GeV:\n~27% eff.", xy=(32.5, 0.294), xytext=(17, 0.50),
                  arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.1),
                  fontsize=7.3, color="#a01818", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#d62728", alpha=0.9))
    ax_b.annotate("40–45 GeV:\n73% (rep) / 81% (full)", xy=(42.5, 0.82), xytext=(62, 0.56),
                  arrowprops=dict(arrowstyle="->", color="#cc6600", lw=1.1),
                  fontsize=7.3, color="#994d00", bbox=dict(boxstyle="round,pad=0.2", fc="#fff8eb", ec="#e69f00", alpha=0.92))
    ax_b.annotate("≥55 GeV: 100% plateau\n(both OO & pp)", xy=(62.5, 1.06), xytext=(86, 1.13),
                  arrowprops=dict(arrowstyle="->", color="#2ca02c", lw=1.1),
                  fontsize=7.4, color="#1a6b1a", bbox=dict(boxstyle="round,pad=0.2", fc="#f2fbf2", ec="#2ca02c", alpha=0.92))

    ax_b.set_xlim(14, 182)
    ax_b.set_ylim(0.0, 1.28)
    ax_b.set_xlabel(r"$p_{\mathrm{T}}^{\mathrm{jet}}$ [GeV]")
    ax_b.set_ylabel(r"Normalized Spectral Ratio  $(\mathrm{pp} / \mathrm{OO})_{[80,120)}$")
    ax_b.set_title("(b) Empirical pp Jet-Trigger Turn-On Relative to OO", fontsize=10.6, fontweight="bold")
    ax_b.legend(loc="lower right", fontsize=7.6)

    # --- Panel (c): Local Power-Law Index alpha(pT) ---
    ax_c = fig.add_subplot(gs[1, 0])
    ax_c.axvspan(14, 40, color="#d62728", alpha=0.10)
    ax_c.axvspan(40, 50, color="#ff7f00", alpha=0.11)
    mx_o0, a_o0 = local_alpha(edges, rep["OO_rep 0-30%"])
    mx_o50, a_o50 = local_alpha(edges, rep["OO_rep 50-90%"])
    mx_pp, a_pp = local_alpha(edges, rep["pp_rep"])
    mx_ppf, a_ppf = local_alpha(edges, full["pp_full"])
    mx_oof, a_oof = local_alpha(edges, full["OO_full 0-90%"])

    mc = (mx_o0 >= 16) & (mx_o0 <= 155)
    mcf = (mx_ppf >= 41) & (mx_ppf <= 155)
    ax_c.plot(mx_o0[mc], a_o0[mc], "o-", ms=3.2, lw=1.55, color="#d62728", label="OO rep 0–30%")
    ax_c.plot(mx_o50[mc], a_o50[mc], "^--", ms=3.0, lw=1.25, color="#2ca02c", label="OO rep 50–90%")
    ax_c.plot(mx_pp[mc], a_pp[mc], "D-", ms=3.4, lw=1.65, color="#111111", label="pp rep")
    ax_c.plot(mx_ppf[mcf], a_ppf[mcf], "s:", ms=3.2, mfc="white", mew=1.2, lw=1.4, color="#1f77b4", label="pp full merged (≥40 GeV)")
    ax_c.axhline(5.2, color="0.45", ls="--", lw=1.0)
    ax_c.axvline(50, color="0.30", ls=":", lw=1.05)

    ax_c.text(54, 5.75, "QCD power-law plateau ($\\alpha \\approx 5.0\\text{–}5.6$)", fontsize=7.4, color="0.25")
    ax_c.text(
        0.38, 0.34,
        "OO is already a clean power law\ndown to 25–30 GeV ($\\alpha \\approx 4.5\\text{–}4.9$);\npp breaks sharply below 50 GeV!",
        transform=ax_c.transAxes, fontsize=7.4, va="bottom",
        bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="0.65", alpha=0.92),
    )

    ax_c.set_xlim(14, 158)
    ax_c.set_ylim(-4.6, 6.8)
    ax_c.set_xlabel(r"$p_{\mathrm{T}}^{\mathrm{jet}}$ [GeV]")
    ax_c.set_ylabel(r"Local Slope $\alpha(p_{\mathrm{T}}) = -\mathrm{d}\ln(\mathrm{d}N/\mathrm{d}p_{\mathrm{T}}) / \mathrm{d}\ln p_{\mathrm{T}}$")
    ax_c.set_title("(c) Local Power-Law Index $\\alpha(p_{\\mathrm{T}})$ — Plateau Diagnostic", fontsize=10.6, fontweight="bold")
    ax_c.legend(loc="lower right", fontsize=7.5)

    # --- Panel (d): Trigger-Plateau vs Low-pT Extended Binning Comparison ---
    ax_d = fig.add_subplot(gs[1, 1])
    cand_schemes = [
        ("Current\n[40,80,120,160]", [40, 80, 120, 160], False),
        ("OO-only / MB-pp\n[30,50,75,110,200]*", [30, 50, 75, 110, 200], True),
        ("Keep 40 GeV\n[40,60,90,200]", [40, 60, 90, 200], False),
        ("Plateau Opt A\n[50,70,95,200]", [50, 70, 95, 200], False),
        ("Plateau Opt B\n[60,80,100,200]", [60, 80, 100, 200], False),
    ]
    x_pos = np.arange(len(cand_schemes))
    for i, (slbl, bedges, is_low) in enumerate(cand_schemes):
        y0 = [full_or_scaled("OO_full 0-30%", "OO_rep 0-30%", scale_oo0, lo, hi) for lo, hi in zip(bedges[:-1], bedges[1:])]
        y50 = [full_or_scaled("OO_full 50-90%", "OO_rep 50-90%", scale_oo50, lo, hi) for lo, hi in zip(bedges[:-1], bedges[1:])]
        nb = len(y0)
        offs = np.linspace(-0.20, 0.20, nb)
        if is_low:
            ax_d.axvspan(i - 0.42, i + 0.42, color="#d62728", alpha=0.07)
        ax_d.vlines(i - 0.09, min(y0), max(y0), color="#d62728", alpha=0.25, lw=6.0)
        ax_d.vlines(i + 0.09, min(y50), max(y50), color="#2ca02c", alpha=0.25, lw=6.0)
        ax_d.plot(i - 0.09 + offs * 0.35, y0, "o", ms=5.0, color="#d62728",
                  label="OO 0–30% (full-lumi jets/bin)" if i == 0 else None)
        ax_d.plot(i + 0.09 + offs * 0.35, y50, "^", ms=4.8, mfc="white", mew=1.35, color="#2ca02c",
                  label="OO 50–90% (full-lumi jets/bin)" if i == 0 else None)
        ax_d.text(i - 0.09, min(y0) * 0.72, f"{min(y0)/1e3:.0f}k", ha="center", va="top",
                  fontsize=7.2, color="#d62728", fontweight="bold")
        ax_d.text(i + 0.09, min(y50) * 0.72, f"{min(y50)/1e3:.1f}k", ha="center", va="top",
                  fontsize=7.2, color="#2ca02c", fontweight="bold")
        spread = max(y0) / min(y0)
        ax_d.text(i, max(y0) * 1.28, f"{spread:.0f}:1", ha="center", va="bottom",
                  fontsize=7.3, color="0.25", fontweight="bold")

    ax_d.axhline(1e4, color="0.65", ls=":", lw=0.95)
    ax_d.set_yscale("log")
    ax_d.set_xticks(x_pos)
    ax_d.set_xticklabels([s[0] for s in cand_schemes], fontsize=7.6)
    ax_d.set_xlim(-0.55, len(cand_schemes) - 0.45)
    ax_d.set_ylim(5e2, 8e7)
    ax_d.set_ylabel("Jets per $p_{\\mathrm{T}}^{\\mathrm{jet}}$ Bin  (Top = Max:Min Ratio)")
    ax_d.set_title("(d) Going Lower vs. Staying on 100% pp+OO Trigger Plateau", fontsize=10.4, fontweight="bold")
    ax_d.legend(loc="upper right", fontsize=7.4)
    n30_50_m = full_or_scaled("OO_full 0-30%", "OO_rep 0-30%", scale_oo0, 30, 50) / 1e6
    ax_d.text(
        0.02, 0.03,
        f"*[30,50) GeV is clean in OO ({n30_50_m:.1f}M jets in 0–30%), but CANNOT divide by jet-triggered pp\n"
        "(<50% eff below 40 GeV). Plateau Opt A/B give 100% trigger plateau & 7:1–13:1 balance!",
        transform=ax_d.transAxes, fontsize=7.0, va="bottom",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fff5f5", ec="#d62728", alpha=0.92),
    )

    fig.text(
        0.5, 0.015,
        "Representative files: merged_eecOO2025_processed_121026.root & merged_eecpp2024_run3_v7_processed.root. Phase-1/2 outputs frozen.",
        ha="center", fontsize=8.6, style="italic", color="0.25",
    )

    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"JetPt_LowPt_TurnOn_and_SpectralSlope_Study.{ext}", dpi=180)
    plt.close(fig)

    shutil.copy2(
        OUT_DIR / "JetPt_LowPt_TurnOn_and_SpectralSlope_Study.png",
        ARTIFACT_DIR / "JetPt_LowPt_TurnOn_and_SpectralSlope_Study.png",
    )
    print("\nSaved JetPt_LowPt_TurnOn_and_SpectralSlope_Study.{pdf,png} in", OUT_DIR)
    sys.stdout.flush()


if __name__ == "__main__":
    main()
    os._exit(0)
