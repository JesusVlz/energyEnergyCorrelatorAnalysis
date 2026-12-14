#!/usr/bin/env python3
"""Quick study of inclusive jet pT statistics and balanced jet-pT binning in OO & pp DATA.

Read-only with respect to all Phase-1 DATA/MC files and summary outputs.
Produces:
  - figures/minimal_preliminary_summary_20261201/JetPt_Inclusive_Statistics_Binning_Study.{pdf,png}
  - copy of PNG in the conversation artifact directory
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

OO_DATA_PATH = "/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_merged.root"
PP_DATA_PATH = "/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_merged.root"
UNF_BASE = REPO / "projected/AN_weighted_DATA_20261201/unfolding_control_dataMatched/data"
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


def load_inclusive_jet_spectra():
    """Read 5-GeV inclusiveJet counts across [0, 500] GeV for OO centralities and pp."""
    spectra = {}
    f_oo = ROOT.TFile.Open(OO_DATA_PATH, "READ")
    if not f_oo or f_oo.IsZombie():
        raise RuntimeError(f"Cannot open {OO_DATA_PATH}")
    h_oo = f_oo.Get("inclusiveJet")
    ax_pt = h_oo.GetAxis(0)
    edges = np.array([ax_pt.GetBinLowEdge(b) for b in range(1, ax_pt.GetNbins() + 2)], dtype=float)
    ax_c = h_oo.GetAxis(4)
    for ic, lbl in [(1, "OO 0-30%"), (2, "OO 30-50%"), (3, "OO 50-90%")]:
        ax_c.SetRange(ic, ic)
        hp = h_oo.Projection(0)
        spectra[lbl] = np.array([hp.GetBinContent(b) for b in range(1, hp.GetNbinsX() + 1)], dtype=float)
    ax_c.SetRange(1, 3)
    hp_all = h_oo.Projection(0)
    spectra["OO 0-90%"] = np.array([hp_all.GetBinContent(b) for b in range(1, hp_all.GetNbinsX() + 1)], dtype=float)
    f_oo.Close()

    f_pp = ROOT.TFile.Open(PP_DATA_PATH, "READ")
    if not f_pp or f_pp.IsZombie():
        raise RuntimeError(f"Cannot open {PP_DATA_PATH}")
    h_pp = f_pp.Get("inclusiveJet")
    hp_pp = h_pp.Projection(0)
    spectra["pp 5.36 TeV"] = np.array([hp_pp.GetBinContent(b) for b in range(1, hp_pp.GetNbinsX() + 1)], dtype=float)
    f_pp.Close()

    # Sanity check against verified totals
    oo_tot = spectra["OO 0-90%"][edges[:-1] >= 40].sum()
    pp_tot = spectra["pp 5.36 TeV"][edges[:-1] >= 40].sum()
    if abs(oo_tot - 8778775) > 1 or abs(pp_tot - 10324099) > 1:
        raise RuntimeError(f"Unexpected jet totals: OO={oo_tot}, pp={pp_tot}")
    return edges, spectra


def bin_count_and_mean_pt(edges, counts, lo, hi):
    m = (edges[:-1] >= lo - 1e-6) & (edges[1:] <= hi + 1e-6)
    c = counts[m]
    tot = float(c.sum())
    centers = 0.5 * (edges[:-1][m] + edges[1:][m])
    mean_pt = float(np.sum(c * centers) / tot) if tot > 0 else float("nan")
    return tot, mean_pt


def load_measured_stat_errors(edges, spectra):
    """Read measured N=5 median & max relative DATA stat errors in [40-80, 80-120, 120-160] GeV."""
    meas = {}
    c_fit_med = {1: [], 2: []}
    c_fit_max = {1: [], 2: []}
    cent_map = [("C0-30", "OO 0-30%"), ("C30-50", "OO 30-50%"), ("C50-90", "OO 50-90%")]
    jet_bins = [(40, 80), (80, 120), (120, 160)]

    for pwr in (1, 2):
        fp = ROOT.TFile.Open(str(UNF_BASE / f"pp_C-1-100_n{pwr}_T2_DATA_full_response_N1-20.root"), "READ")
        for ctag, clbl in cent_map:
            fo = ROOT.TFile.Open(str(UNF_BASE / f"OO_{ctag}_n{pwr}_T2_DATA_full_response_N1-20.root"), "READ")
            for jlo, jhi in jet_bins:
                ho = fo.Get(f"N5/unfoldedDensity_J{jlo}_{jhi}")
                hp = fp.Get(f"N5/unfoldedDensity_J{jlo}_{jhi}")
                vo = np.array([ho.GetBinContent(b + 1) for b in range(ho.GetNbinsX())])[WIN]
                eo = np.array([ho.GetBinError(b + 1) for b in range(ho.GetNbinsX())])[WIN]
                vp = np.array([hp.GetBinContent(b + 1) for b in range(hp.GetNbinsX())])[WIN]
                ep = np.array([hp.GetBinError(b + 1) for b in range(hp.GetNbinsX())])[WIN]
                rel_o = eo / np.abs(vo)
                rel_p = ep / np.abs(vp)
                rel_r = np.sqrt(rel_o ** 2 + rel_p ** 2)

                n_oo, _ = bin_count_and_mean_pt(edges, spectra[clbl], jlo, jhi)
                n_pp, _ = bin_count_and_mean_pt(edges, spectra["pp 5.36 TeV"], jlo, jhi)
                n_eff = 1.0 / (1.0 / n_oo + 1.0 / n_pp)

                med_r = float(np.median(rel_r))
                max_r = float(np.max(rel_r))
                meas[(pwr, clbl, jlo, jhi)] = {
                    "n_oo": n_oo,
                    "n_pp": n_pp,
                    "n_eff": n_eff,
                    "med_oo": float(np.median(rel_o)),
                    "med_pp": float(np.median(rel_p)),
                    "med_r": med_r,
                    "max_r": max_r,
                }
                c_fit_med[pwr].append(med_r * np.sqrt(n_eff))
                c_fit_max[pwr].append(max_r * np.sqrt(n_eff))
            fo.Close()
        fp.Close()

    c_med = {pwr: float(np.median(c_fit_med[pwr])) for pwr in (1, 2)}
    c_max = {pwr: float(np.median(c_fit_max[pwr])) for pwr in (1, 2)}
    return meas, c_med, c_max


def main():
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    edges, spectra = load_inclusive_jet_spectra()
    meas, c_med, c_max = load_measured_stat_errors(edges, spectra)

    print("=== Empirical DATA Stat Scaling Constants (sigma_OO/pp = c / sqrt(N_eff)) ===")
    print(f"  n=1: c_med = {c_med[1]:.3f}, c_max = {c_max[1]:.3f}")
    print(f"  n=2: c_med = {c_med[2]:.3f}, c_max = {c_max[2]:.3f}")

    # Exact equal-count quantiles in [40, 200]
    m40_200 = (edges[:-1] >= 40) & (edges[1:] <= 200)
    e_sub = np.concatenate([edges[:-1][m40_200], [200.0]])
    c0 = spectra["OO 0-30%"][m40_200]
    cdf0 = np.concatenate([[0.0], np.cumsum(c0)]) / c0.sum()
    q3 = [round(float(x), 1) for x in np.interp(np.linspace(0, 1, 4), cdf0, e_sub)]
    q4 = [round(float(x), 1) for x in np.interp(np.linspace(0, 1, 5), cdf0, e_sub)]
    print(f"\n=== Naive Equal-Count Quantiles in [40, 200] (OO 0-30%, JER-UNSAFE) ===")
    print(f"  3 bins (~{c0.sum()/3:,.0f}/bin): {q3}")
    print(f"  4 bins (~{c0.sum()/4:,.0f}/bin): {q4}")

    schemes = [
        ("Current\n[40,80,120,160]", "Current Baseline [40, 80, 120, 160]", [40, 80, 120, 160]),
        ("Current+Merge\n[40,80,120,200]", "Offline Merge [40, 80, 120, 200]", [40, 80, 120, 200]),
        ("Opt 1 (3-bin)\n[40,60,90,200]", "Opt 1: 3-Bin Balanced [40, 60, 90, 200]", [40, 60, 90, 200]),
        ("Opt 2 (4-bin)\n[40,60,80,100,200]", "Opt 2: 4-Bin Clean 20-GeV Ladder [40, 60, 80, 100, 200]", [40, 60, 80, 100, 200]),
        ("Opt 3 (4-bin)\n[40,60,85,115,200]", "Opt 3: 4-Bin High-pT Reach [40, 60, 85, 115, 200]", [40, 60, 85, 115, 200]),
        ("Opt 4 (≥60)\n[60,80,100,200]", "Opt 4: 3-Bin Best Balance ≥60 GeV (+40–60 guard) [60, 80, 100, 200]", [60, 80, 100, 200]),
        ("Opt 5 (≥50)\n[50,70,95,200]", "Opt 5: 3-Bin Balanced ≥50 GeV (+40–50 guard) [50, 70, 95, 200]", [50, 70, 95, 200]),
    ]

    scheme_stats = {}
    for short_lbl, full_lbl, b_edges in schemes:
        print(f"\n=== {full_lbl} ===")
        rows = []
        for lo, hi in zip(b_edges[:-1], b_edges[1:]):
            n0, m0 = bin_count_and_mean_pt(edges, spectra["OO 0-30%"], lo, hi)
            n30, _ = bin_count_and_mean_pt(edges, spectra["OO 30-50%"], lo, hi)
            n50, _ = bin_count_and_mean_pt(edges, spectra["OO 50-90%"], lo, hi)
            npp, _ = bin_count_and_mean_pt(edges, spectra["pp 5.36 TeV"], lo, hi)
            neff0 = 1.0 / (1.0 / n0 + 1.0 / npp)
            neff50 = 1.0 / (1.0 / n50 + 1.0 / npp)
            s1_0 = 100.0 * c_med[1] / np.sqrt(neff0)
            s2_0 = 100.0 * c_med[2] / np.sqrt(neff0)
            s1_50 = 100.0 * c_med[1] / np.sqrt(neff50)
            s2_50 = 100.0 * c_med[2] / np.sqrt(neff50)
            rows.append({
                "lo": lo, "hi": hi, "mean_pt": m0,
                "n0": n0, "n30": n30, "n50": n50, "npp": npp,
                "neff0": neff0, "neff50": neff50,
                "s1_0": s1_0, "s2_0": s2_0, "s1_50": s1_50, "s2_50": s2_50,
            })
            print(
                f"  [{lo:3d},{hi:3d}) (w={hi-lo:3d}, <pT>={m0:5.1f}): "
                f"OO0-30={n0:9,.0f} | OO30-50={n30:8,.0f} | OO50-90={n50:7,.0f} | pp={npp:9,.0f} | "
                f"pred med stat OO/pp: 0-30% n1={s1_0:4.2f}% n2={s2_0:4.2f}%, 50-90% n1={s1_50:4.2f}% n2={s2_50:5.2f}%"
            )
        ratio_max_min = max(r["n0"] for r in rows) / min(r["n0"] for r in rows)
        print(f"  -> Max/Min count ratio (OO 0-30%): {ratio_max_min:.1f}:1")
        scheme_stats[short_lbl] = {"full": full_lbl, "edges": b_edges, "rows": rows, "spread": ratio_max_min}

    # ========================== 4-Panel Figure ==========================
    fig = plt.figure(figsize=(15.0, 10.6))
    gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.23, left=0.075, right=0.975, top=0.90, bottom=0.085)
    fig.suptitle(
        r"Inclusive Jet $p_{\mathrm{T}}$ Statistics & Balanced Binning Study — Merged $\mathrm{OO}$ and $\mathrm{pp}$ DATA ($\sqrt{s_{\mathrm{NN}}}=5.36\;\mathrm{TeV}$)",
        fontsize=12.8, fontweight="bold", y=0.955,
    )

    # --- Panel (a): Differential dN / dpT ---
    ax_a = fig.add_subplot(gs[0, 0])
    pt_centers = 0.5 * (edges[:-1] + edges[1:])
    pt_widths = np.diff(edges)
    m_plot = (edges[:-1] >= 40) & (edges[1:] <= 240)
    styles = [
        ("pp 5.36 TeV", "#111111", "-", "D", 1.6),
        ("OO 0-90%", "0.45", "--", None, 1.3),
        ("OO 0-30%", "#d62728", "-", "o", 1.6),
        ("OO 30-50%", "#1f77b4", "-", "s", 1.4),
        ("OO 50-90%", "#2ca02c", "-", "^", 1.4),
    ]
    for lbl, clr, ls, mkr, lw in styles:
        y = spectra[lbl][m_plot] / pt_widths[m_plot]
        x = pt_centers[m_plot]
        nz = y > 0
        ax_a.plot(x[nz], y[nz], ls=ls, marker=mkr, ms=3.0 if mkr else 0, lw=lw, color=clr, label=lbl)

    for xe in (80, 120, 160):
        ax_a.axvline(xe, color="0.55", ls="--", lw=0.95, alpha=0.8)
    for xe in (60, 100):
        ax_a.axvline(xe, color="#984ea3", ls=":", lw=1.15, alpha=0.9)
    ax_a.axvline(200, color="#d62728", ls="-.", lw=1.1, alpha=0.85)
    ax_a.text(202, 2.5e4, "OO DATA\ncutoff\n(200 GeV)", fontsize=7.5, color="#d62728", va="center")
    ax_a.text(44, 1.3e2, "Gray dashed: Current [40,80,120,160]\nPurple dotted: Opt 2 [40,60,80,100,200]",
              fontsize=7.3, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.72", alpha=0.92))
    ax_a.set_yscale("log")
    ax_a.set_xlim(38, 232)
    ax_a.set_ylim(4e1, 2e6)
    ax_a.set_xlabel(r"$p_{\mathrm{T}}^{\mathrm{jet}}$ [GeV]")
    ax_a.set_ylabel(r"$\mathrm{d}N_{\mathrm{jets}} / \mathrm{d}p_{\mathrm{T}}^{\mathrm{jet}}$ [$\mathrm{GeV}^{-1}$]")
    ax_a.set_title("(a) Inclusive Jet $p_{\\mathrm{T}}$ Spectra (5 GeV Bins)", fontsize=10.8, fontweight="bold")
    ax_a.legend(loc="upper right", fontsize=8.0)

    # --- Panel (b): Cumulative N(pT >= x) ---
    ax_b = fig.add_subplot(gs[0, 1])
    m_cum = (edges[:-1] >= 40) & (edges[1:] <= 200)
    x_thr = edges[:-1][m_cum]
    for lbl, clr, ls, mkr, lw in styles:
        c_sub = spectra[lbl][m_cum]
        cum = np.cumsum(c_sub[::-1])[::-1]
        ax_b.plot(x_thr, cum, ls=ls, marker=mkr, ms=2.8 if mkr else 0, lw=lw, color=clr, label=lbl)

    for n_ref, s_lbl, x_pos, ha_align in [
        (1e5, r"$10^5$ jets ($\sigma_{n=1}\!\approx\!1.0\%$)", 194, "right"),
        (5e4, r"$5\times10^4$ jets ($\approx\!1.4\%$)", 194, "right"),
        (1e4, r"$10^4$ jets ($\approx\!3.2\%$)", 41, "left"),
        (5e3, r"$5\times10^3$ jets ($\approx\!4.5\%$)", 41, "left"),
    ]:
        ax_b.axhline(n_ref, color="0.65", ls=":", lw=0.9)
        ax_b.text(x_pos, n_ref * 1.12, s_lbl, ha=ha_align, va="bottom", fontsize=7.2, color="0.30")

    for x_edge, c_edge in [(90, "#ff7f00"), (100, "#984ea3"), (120, "0.45")]:
        ax_b.axvline(x_edge, color=c_edge, ls="--", lw=1.0, alpha=0.8)
    ax_b.text(90, 2.6e6, "90", ha="center", fontsize=7.6, color="#ff7f00", fontweight="bold")
    ax_b.text(100, 2.6e6, "100", ha="center", fontsize=7.6, color="#984ea3", fontweight="bold")
    ax_b.text(120, 2.6e6, "120 GeV", ha="center", fontsize=7.6, color="0.35", fontweight="bold")

    ax_b.set_yscale("log")
    ax_b.set_xlim(38, 198)
    ax_b.set_ylim(8e2, 2.2e7)
    ax_b.set_xlabel(r"Lower Bin Edge $p_{\mathrm{T}}^{\mathrm{min}}$ [GeV]  (Integrated to 200 GeV)")
    ax_b.set_ylabel(r"Cumulative Jet Count $N(p_{\mathrm{T}}^{\mathrm{jet}} \geq p_{\mathrm{T}}^{\mathrm{min}})$")
    ax_b.set_title("(b) Surviving Statistics Above High-$p_{\\mathrm{T}}$ Threshold", fontsize=10.8, fontweight="bold")

    # --- Panel (c): Per-Bin Jet Counts Across Candidate Schemes ---
    ax_c = fig.add_subplot(gs[1, 0])
    plot_keys = [
        "Current\n[40,80,120,160]",
        "Opt 1 (3-bin)\n[40,60,90,200]",
        "Opt 2 (4-bin)\n[40,60,80,100,200]",
        "Opt 3 (4-bin)\n[40,60,85,115,200]",
        "Opt 4 (≥60)\n[60,80,100,200]",
    ]
    x_pos = np.arange(len(plot_keys))
    for i, key in enumerate(plot_keys):
        rows = scheme_stats[key]["rows"]
        nb = len(rows)
        offsets = np.linspace(-0.20, 0.20, nb)
        y0 = [r["n0"] for r in rows]
        y50 = [r["n50"] for r in rows]
        ax_c.vlines(i - 0.08, min(y0), max(y0), color="#d62728", alpha=0.25, lw=6.0)
        ax_c.vlines(i + 0.08, min(y50), max(y50), color="#2ca02c", alpha=0.25, lw=6.0)
        ax_c.plot(i - 0.08 + offsets * 0.35, y0, "o", ms=5.2, color="#d62728",
                  label="OO 0–30% (each jet-$p_{\\mathrm{T}}$ bin)" if i == 0 else None)
        ax_c.plot(i + 0.08 + offsets * 0.35, y50, "^", ms=5.0, mfc="white", mew=1.4, color="#2ca02c",
                  label="OO 50–90% (each jet-$p_{\\mathrm{T}}$ bin)" if i == 0 else None)
        # Annotate min bin counts and spread ratio
        ax_c.text(i - 0.08, min(y0) * 0.72, f"{min(y0)/1e3:.0f}k", ha="center", va="top",
                  fontsize=7.3, color="#d62728", fontweight="bold")
        ax_c.text(i + 0.08, min(y50) * 0.72, f"{min(y50)/1e3:.1f}k", ha="center", va="top",
                  fontsize=7.3, color="#2ca02c", fontweight="bold")
        ax_c.text(i, max(y0) * 1.28, f"{scheme_stats[key]['spread']:.0f}:1", ha="center", va="bottom",
                  fontsize=7.4, color="0.25", fontweight="bold")

    ax_c.axhline(1e4, color="0.65", ls=":", lw=0.95)
    ax_c.set_yscale("log")
    ax_c.set_xticks(x_pos)
    ax_c.set_xticklabels(plot_keys, fontsize=7.8)
    ax_c.set_xlim(-0.55, len(plot_keys) - 0.45)
    ax_c.set_ylim(4.5e2, 3.2e7)
    ax_c.set_ylabel("Jets per $p_{\\mathrm{T}}^{\\mathrm{jet}}$ Bin  (Top label = Max:Min Ratio)")
    ax_c.set_title("(c) Bin-Count Balance & High-$p_{\\mathrm{T}}$ Floor (JER-Safe $\\Delta p_{\\mathrm{T}} \\geq 20$ GeV)", fontsize=10.4, fontweight="bold")
    ax_c.legend(loc="upper right", fontsize=7.6)
    ax_c.text(
        0.02, 0.03,
        "Note: Naive equal-count quantiles on [40,200] collapse to [40, 44.3, 52.5, 200] GeV\n"
        "(widths 4–8 GeV < 1× JER ≈ 7–10 GeV), causing unstable off-diagonal unfolding.",
        transform=ax_c.transAxes, fontsize=7.1, va="bottom",
        bbox=dict(boxstyle="round,pad=0.23", fc="#fff8eb", ec="#e69f00", alpha=0.92),
    )

    # --- Panel (d): Calibrated DATA Stat Error Scaling & High-pT Gain ---
    ax_d = fig.add_subplot(gs[1, 1])
    n_grid = np.logspace(3.5, 6.8, 200)
    ax_d.plot(n_grid, 100.0 * c_med[1] / np.sqrt(n_grid), "-", lw=1.7, color="#d62728",
              label=rf"Calibrated $n=1$: $\sigma_{{\mathrm{{med}}}} = {c_med[1]:.2f}/\sqrt{{N_{{\mathrm{{eff}}}}}}$")
    ax_d.plot(n_grid, 100.0 * c_med[2] / np.sqrt(n_grid), "--", lw=1.7, color="#1f77b4",
              label=rf"Calibrated $n=2$: $\sigma_{{\mathrm{{med}}}} = {c_med[2]:.2f}/\sqrt{{N_{{\mathrm{{eff}}}}}}$")

    # Plot all 9 measured DATA ratio points for n=1 and n=2
    for pwr, clr, mkr in [(1, "#d62728", "o"), (2, "#1f77b4", "s")]:
        xs = [meas[(pwr, clbl, lo, hi)]["n_eff"] for clbl in ("OO 0-30%", "OO 30-50%", "OO 50-90%") for lo, hi in [(40, 80), (80, 120), (120, 160)]]
        ys = [100.0 * meas[(pwr, clbl, lo, hi)]["med_r"] for clbl in ("OO 0-30%", "OO 30-50%", "OO 50-90%") for lo, hi in [(40, 80), (80, 120), (120, 160)]]
        ax_d.plot(xs, ys, mkr, ms=5.5, mfc="white", mew=1.5, color=clr,
                  label=f"Measured DATA $n={pwr}$ (all 3 cents × 3 bins)" if pwr in (1, 2) else None)

    # Highlight highest-bin improvement for OO 50-90%/pp (n=1) and OO 0-30%/pp (n=1)
    top_cur = scheme_stats["Current\n[40,80,120,160]"]["rows"][-1]
    top_opt2 = scheme_stats["Opt 2 (4-bin)\n[40,60,80,100,200]"]["rows"][-1]
    top_opt1 = scheme_stats["Opt 1 (3-bin)\n[40,60,90,200]"]["rows"][-1]

    for r_row, mkr, clr, tag in [
        (top_opt2, "*", "#984ea3", "Opt 2/4 top [100,200)"),
        (top_opt1, "P", "#ff7f00", "Opt 1 top [90,200)"),
    ]:
        ax_d.plot([r_row["neff50"], r_row["neff0"]], [r_row["s1_50"], r_row["s1_0"]], mkr, ms=8.5, color=clr, zorder=6, label=f"{tag} ($n=1$)")

    ax_d.annotate(
        f"50–90%/pp top bin ($n=1$):\n4.7% (120–160) → 2.8% (100–200) → 2.2% (90–200)",
        xy=(top_opt1["neff50"], top_opt1["s1_50"]),
        xytext=(5.5e4, 7.6),
        arrowprops=dict(arrowstyle="->", color="#2ca02c", lw=1.2, connectionstyle="arc3,rad=0.14"),
        fontsize=7.2, color="#1a6b1a",
        bbox=dict(boxstyle="round,pad=0.22", fc="#f2fbf2", ec="#2ca02c", alpha=0.92),
    )
    ax_d.annotate(
        f"0–30%/pp top bin ($n=1$):\n2.0% → 1.2% → 0.9%",
        xy=(top_opt1["neff0"], top_opt1["s1_0"]),
        xytext=(4.5e5, 2.7),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2),
        fontsize=7.2, color="#a01818",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fff5f5", ec="#d62728", alpha=0.92),
    )

    ax_d.set_xscale("log")
    ax_d.set_yscale("log")
    ax_d.set_xlim(3.5e3, 6.0e6)
    ax_d.set_ylim(0.12, 18.0)
    ax_d.set_xlabel(r"Effective Jet Count $N_{\mathrm{eff}} = (N_{\mathrm{OO}}^{-1} + N_{\mathrm{pp}}^{-1})^{-1}$")
    ax_d.set_ylabel(r"Median Relative DATA Stat. Error on $\mathrm{OO}/\mathrm{pp}$ [%]")
    ax_d.set_title("(d) Empirical $\\mathrm{OO}/\\mathrm{pp}$ Stat. Precision Scaling & High-$p_{\\mathrm{T}}$ Gain", fontsize=10.5, fontweight="bold")
    ax_d.legend(loc="lower left", fontsize=7.1)

    fig.text(
        0.5, 0.015,
        "Read-only study from merged OO DATA (8.78M jets ≥40 GeV, MaxJetPtCut=200 GeV) and pp DATA (10.32M jets ≥40 GeV). Phase-1/2 outputs frozen.",
        ha="center", fontsize=8.6, style="italic", color="0.25",
    )

    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"JetPt_Inclusive_Statistics_Binning_Study.{ext}", dpi=180)
    plt.close(fig)

    shutil.copy2(
        OUT_DIR / "JetPt_Inclusive_Statistics_Binning_Study.png",
        ARTIFACT_DIR / "JetPt_Inclusive_Statistics_Binning_Study.png",
    )
    print("\nSaved JetPt_Inclusive_Statistics_Binning_Study.{pdf,png} in", OUT_DIR)
    sys.stdout.flush()


if __name__ == "__main__":
    main()
    os._exit(0)
