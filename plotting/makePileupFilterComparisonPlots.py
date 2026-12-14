#!/usr/bin/env python3
"""Generate publication-style PNG comparisons (PNG ONLY) of Run-3 OO EEC & OO/pp ratios
WITH vs WITHOUT PileupFilter using the PR #7 pre-subtracted signal-response unfolding cache:
  q = N[ U_signal( Raw - B_mix ) ]   (N_iter = 5, Native Subevent = 0 OO MC response)
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

DATA_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
UNF_DIR = DATA_WS / "projected" / "unfolded_DATA_pileupFilter_study"
DEFAULT_FIG_DIR = DATA_WS / "figures" / "pileup_filter_comparison"

WIN = slice(4, 27)  # Delta r in [0.00732, 0.39765]
REPORTED_JBINS = [
    (3, "30–40 GeV"),
    (4, "40–60 GeV"),
    (5, "60–80 GeV"),
    (6, "80–100 GeV"),
    (7, "100–200 GeV"),
]
OO_CENTS = [
    ("C0-30", "0–30%"),
    ("C30-50", "30–50%"),
    ("C50-90", "50–90%"),
    ("C90-100", "90–100%"),
]
TRACK_SPECS = [
    ("T0p5", 0.5),
    ("T1p0", 1.0),
    ("T1p5", 1.5),
    ("T2p0", 2.0),
    ("T3p0", 3.0),
]

COL_WITH_PU = "#0b4f8a"   # deep navy blue
COL_NO_PU = "#d62728"     # crimson red
COL_PP = "#333333"


def setup_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 9.8,
        "axes.labelsize": 10.5,
        "axes.titlesize": 11.0,
        "axes.linewidth": 1.1,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": False,
        "legend.fontsize": 8.6,
    })


def format_dr_axis(ax, show_xlabel: bool = True) -> None:
    ax.set_xscale("log")
    ax.set_xlim(0.0068, 0.43)
    ax.xaxis.set_major_locator(mticker.FixedLocator([0.01, 0.1]))
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
    if show_xlabel:
        ax.set_xlabel(r"$\Delta r$")
    else:
        ax.tick_params(labelbottom=False)
    ax.grid(True, which="major", alpha=0.18, lw=0.6)


def draw_step_band(ax, edges_w: np.ndarray, center: np.ndarray, half_err: np.ndarray, color: str, alpha: float = 0.20, zorder: float = 2.0) -> None:
    lo = np.append(center - half_err, (center - half_err)[-1])
    hi = np.append(center + half_err, (center + half_err)[-1])
    ax.fill_between(edges_w, lo, hi, step="post", color=color, alpha=alpha, lw=0, zorder=zorder)


def ratio_with_unc(num, num_st, num_sy, den, den_st, den_sy):
    r = num / np.maximum(den, 1e-30)
    r_st = np.abs(r) * np.sqrt((num_st / np.maximum(num, 1e-30)) ** 2 + (den_st / np.maximum(den, 1e-30)) ** 2)
    r_sy = np.abs(r) * np.sqrt((num_sy / np.maximum(num, 1e-30)) ** 2 + (den_sy / np.maximum(den, 1e-30)) ** 2)
    return r, r_st, r_sy


def save_png(fig, fig_dir: Path, stage_dir: Path | None, name: str) -> None:
    assert name.endswith(".png"), "PNG ONLY output constraint!"
    fig_dir.mkdir(parents=True, exist_ok=True)
    out = fig_dir / name
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    if stage_dir is not None and stage_dir.is_dir():
        shutil.copy2(out, stage_dir / name)
    print(f"[plots] Wrote {out}", flush=True)


def make_individual_eec_grid(npz, fig_dir: Path, stage_dir: Path | None, power: int, t_tag: str, t_gev: float, out_name: str) -> None:
    edges = npz["dr_edges"]
    edges_w = edges[WIN.start : WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])

    fig = plt.figure(figsize=(19.5, 13.5))
    outer = gridspec.GridSpec(4, 5, figure=fig, wspace=0.15, hspace=0.22, top=0.90, bottom=0.06, left=0.055, right=0.99)

    legend_handles = None
    legend_labels = None

    for r_i, (ctag, clbl) in enumerate(OO_CENTS):
        resp_tag = "Native Subevent=0" if ctag != "C90-100" else "Collinear-Anchored Signal"
        for c_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
            inner = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[r_i, c_i], height_ratios=[2.35, 1.0], hspace=0.05)
            ax_top = fig.add_subplot(inner[0])
            ax_bot = fig.add_subplot(inner[1])

            bw = f"OO_withPU__{ctag}__n{power}__{t_tag}__J{jb}"
            bn = f"OO_noPU__{ctag}__n{power}__{t_tag}__J{jb}"
            bp = f"pp__C-1-100__n{power}__{t_tag}__J{jb}"

            qw, qw_st, qw_sy = npz[f"q_fix__{bw}"][WIN], npz[f"q_fix_stat__{bw}"][WIN], npz[f"q_fix_syst__{bw}"][WIN]
            qn, qn_st, qn_sy = npz[f"q_fix__{bn}"][WIN], npz[f"q_fix_stat__{bn}"][WIN], npz[f"q_fix_syst__{bn}"][WIN]
            qp = npz[f"q_fix__{bp}"][WIN]

            p_pp, = ax_top.step(edges_w, np.append(qp, qp[-1]), where="post", color=COL_PP, lw=1.2, ls="--", alpha=0.8,
                                label="ppRef Unfolded (Bkg-Sub)", zorder=2)
            draw_step_band(ax_top, edges_w, qw, qw_sy, COL_WITH_PU, alpha=0.20, zorder=2.5)
            p_w = ax_top.errorbar(centers_w * 0.985, qw, yerr=qw_st, fmt="o", color=COL_WITH_PU, ms=3.8, lw=1.05,
                                  label="OO With PileupFilter (Unf + Bkg-Sub)", zorder=3.5)
            draw_step_band(ax_top, edges_w, qn, qn_sy, COL_NO_PU, alpha=0.16, zorder=2.6)
            p_n = ax_top.errorbar(centers_w * 1.015, qn, yerr=qn_st, fmt="s", mfc="white", mec=COL_NO_PU, ecolor=COL_NO_PU,
                                  ms=3.8, mew=1.1, lw=1.0, label="OO Without PileupFilter (Unf + Bkg-Sub)", zorder=4.0)

            ax_top.set_yscale("log")
            ymin = max(1e-2, 0.45 * float(min(np.min(qw), np.min(qn), np.min(qp))))
            ymax = 2.8 * float(max(np.max(qw), np.max(qn), np.max(qp)))
            ax_top.set_ylim(ymin, ymax)
            format_dr_axis(ax_top, show_xlabel=False)

            if r_i == 0:
                ax_top.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
            if c_i == 0:
                ax_top.set_ylabel(rf"OO {clbl}" + "\n" + r"$\frac{1}{\mathrm{EEC}}\frac{\mathrm{dEEC}}{\mathrm{d}\Delta r}$")
            ax_top.text(
                0.04, 0.10, f"OO {clbl} ({resp_tag})",
                transform=ax_top.transAxes, fontsize=7.6, color="#333333",
                bbox=dict(facecolor="white", alpha=0.78, edgecolor="none", pad=1.0),
            )

            if legend_handles is None:
                legend_handles = [p_w, p_n, p_pp]
                legend_labels = [
                    "OO With PileupFilter (Unfolded + Mixed-Cone Bkg-Sub)",
                    "OO Without PileupFilter (Unfolded + Mixed-Cone Bkg-Sub)",
                    "ppRef ZeroBias Reference (Unfolded + Mixed-Cone Bkg-Sub)",
                ]

            # Ratio panel: Without PileupFilter / With PileupFilter
            rat = qn / np.maximum(qw, 1e-30)
            # Note: OO_withPU is a strict subset of OO_noPU (~91% overlap), so uncorrelated sqrt(st1^2+st2^2) is a conservative upper bar;
            # approximate subset binomial/Poisson diff variance abs(var_noPU - var_withPU) when available, bounded cleanly:
            diff_var = np.abs(qn_st ** 2 - qw_st ** 2) + (0.15 * np.minimum(qn_st, qw_st)) ** 2
            rat_err = np.sqrt(diff_var) / np.maximum(qw, 1e-30)
            rms_pct = 100.0 * float(np.sqrt(np.mean((rat - 1.0) ** 2)))

            ax_bot.axhspan(0.99, 1.01, color="#888888", alpha=0.16, zorder=1)
            ax_bot.axhline(1.0, color="#333333", lw=0.95, ls="--", zorder=1.5)
            ax_bot.errorbar(centers_w, rat, yerr=rat_err, fmt="o", color=COL_NO_PU, ms=3.2, lw=0.95, zorder=3)
            max_dev = max(0.035, 1.35 * float(np.max(np.abs(rat - 1.0))))
            max_dev = min(max_dev, 0.16)
            ax_bot.set_ylim(1.0 - max_dev, 1.0 + max_dev)
            format_dr_axis(ax_bot, show_xlabel=(r_i == 3))
            if c_i == 0:
                ax_bot.set_ylabel("NoPU / PU", fontsize=8.8)
            ax_bot.text(
                0.04, 0.74, f"RMS Δ = {rms_pct:.2f}%",
                transform=ax_bot.transAxes, fontsize=7.6, color="#8b0000",
                bbox=dict(facecolor="white", alpha=0.78, edgecolor="none", pad=0.8),
            )

    fig.suptitle(
        rf"Run-3 OO 5.36 TeV Unfolded + Bkg-Subtracted EEC: With vs. Without PileupFilter  "
        rf"($n={power},\; p_{{\mathrm{{T}}}}^{{\mathrm{{trk}}}} > {t_gev:g}\;\mathrm{{GeV}},\; |\eta_{{\mathrm{{jet}}}}| < 2.0$, PR #7 Pre-Sub $N_{{\mathrm{{iter}}}}=5$)",
        fontsize=13.2, fontweight="bold", y=0.965,
    )
    fig.legend(legend_handles, legend_labels, loc="upper center", bbox_to_anchor=(0.5, 0.938), ncol=3, fontsize=9.8)
    save_png(fig, fig_dir, stage_dir, out_name)


def make_oo_over_pp_ratio_grid(npz, fig_dir: Path, stage_dir: Path | None, power: int, t_tag: str, t_gev: float, out_name: str) -> None:
    edges = npz["dr_edges"]
    edges_w = edges[WIN.start : WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])

    fig = plt.figure(figsize=(19.5, 13.5))
    outer = gridspec.GridSpec(4, 5, figure=fig, wspace=0.15, hspace=0.22, top=0.90, bottom=0.06, left=0.055, right=0.99)

    legend_handles = None
    legend_labels = None

    for r_i, (ctag, clbl) in enumerate(OO_CENTS):
        for c_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
            inner = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[r_i, c_i], height_ratios=[2.35, 1.0], hspace=0.05)
            ax_top = fig.add_subplot(inner[0])
            ax_bot = fig.add_subplot(inner[1])

            bw = f"OO_withPU__{ctag}__n{power}__{t_tag}__J{jb}"
            bn = f"OO_noPU__{ctag}__n{power}__{t_tag}__J{jb}"
            bp = f"pp__C-1-100__n{power}__{t_tag}__J{jb}"

            qw, qw_st, qw_sy = npz[f"q_fix__{bw}"][WIN], npz[f"q_fix_stat__{bw}"][WIN], npz[f"q_fix_syst__{bw}"][WIN]
            qn, qn_st, qn_sy = npz[f"q_fix__{bn}"][WIN], npz[f"q_fix_stat__{bn}"][WIN], npz[f"q_fix_syst__{bn}"][WIN]
            qp, qp_st, qp_sy = npz[f"q_fix__{bp}"][WIN], npz[f"q_fix_stat__{bp}"][WIN], npz[f"q_fix_syst__{bp}"][WIN]

            rw, rw_st, rw_sy = ratio_with_unc(qw, qw_st, qw_sy, qp, qp_st, qp_sy)
            rn, rn_st, rn_sy = ratio_with_unc(qn, qn_st, qn_sy, qp, qp_st, qp_sy)

            ax_top.axhline(1.0, color="#444444", lw=1.0, ls="--", zorder=1)
            draw_step_band(ax_top, edges_w, rw, rw_sy, COL_WITH_PU, alpha=0.22, zorder=2.2)
            p_w = ax_top.errorbar(centers_w * 0.985, rw, yerr=rw_st, fmt="o", color=COL_WITH_PU, ms=4.0, lw=1.1,
                                  label="OO / pp (With PileupFilter)", zorder=3.5)
            draw_step_band(ax_top, edges_w, rn, rn_sy, COL_NO_PU, alpha=0.16, zorder=2.3)
            p_n = ax_top.errorbar(centers_w * 1.015, rn, yerr=rn_st, fmt="s", mfc="white", mec=COL_NO_PU, ecolor=COL_NO_PU,
                                  ms=4.0, mew=1.15, lw=1.05, label="OO / pp (Without PileupFilter)", zorder=4.0)

            ylo = min(0.76, float(min(np.min(rw - rw_st), np.min(rn - rn_st))) - 0.05)
            yhi = max(1.36, float(max(np.max(rw + rw_st), np.max(rn + rn_st))) + 0.08)
            ylo = max(0.45 if ctag == "C90-100" else 0.55, ylo)
            yhi = min(2.35 if ctag == "C90-100" else 1.85, yhi)
            ax_top.set_ylim(ylo, yhi)
            format_dr_axis(ax_top, show_xlabel=False)

            if r_i == 0:
                ax_top.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
            if c_i == 0:
                ax_top.set_ylabel(f"OO ({clbl}) / pp")
            badge_x, badge_ha = (0.96, "right") if ctag == "C90-100" else (0.04, "left")
            ax_top.text(
                badge_x, 0.86, f"OO {clbl} / ppRef", ha=badge_ha,
                transform=ax_top.transAxes, fontsize=8.4, fontweight="bold", color="#222222",
                bbox=dict(facecolor="white", alpha=0.82, edgecolor="none", pad=1.0),
            )

            if legend_handles is None:
                legend_handles = [p_w, p_n]
                legend_labels = [
                    "OO / pp With PileupFilter (Unfolded + Mixed-Cone Bkg-Sub, stat + syst)",
                    "OO / pp Without PileupFilter (Unfolded + Mixed-Cone Bkg-Sub, stat + syst)",
                ]

            # Bottom subpanel: % shift in OO/pp (note pp cancels identically in double ratio!)
            pct_shift = 100.0 * (rn - rw) / np.maximum(rw, 1e-30)
            diff_var = np.abs(qn_st ** 2 - qw_st ** 2) + (0.15 * np.minimum(qn_st, qw_st)) ** 2
            pct_err = 100.0 * np.sqrt(diff_var) / np.maximum(qw, 1e-30)
            wide_mask = (centers_w >= 0.17) & (centers_w <= 0.40)
            wide_shift = float(np.mean(pct_shift[wide_mask]))

            ax_bot.axhspan(-1.0, 1.0, color="#888888", alpha=0.16, zorder=1)
            ax_bot.axhline(0.0, color="#333333", lw=0.95, ls="--", zorder=1.5)
            ax_bot.errorbar(centers_w, pct_shift, yerr=pct_err, fmt="o", color=COL_NO_PU, ms=3.2, lw=0.95, zorder=3)
            lim = max(3.2, 1.35 * float(np.max(np.abs(pct_shift))))
            lim = min(lim, 15.0)
            ax_bot.set_ylim(-lim, lim)
            format_dr_axis(ax_bot, show_xlabel=(r_i == 3))
            if c_i == 0:
                ax_bot.set_ylabel("Δ(OO/pp) [%]", fontsize=8.6)
            ax_bot.text(
                0.04, 0.73, f"Wide Δ = {wide_shift:+.2f}%",
                transform=ax_bot.transAxes, fontsize=7.6, color="#8b0000",
                bbox=dict(facecolor="white", alpha=0.78, edgecolor="none", pad=0.8),
            )

    fig.suptitle(
        rf"Run-3 Unfolded + Bkg-Subtracted OO / pp Ratio: With vs. Without PileupFilter  "
        rf"($n={power},\; p_{{\mathrm{{T}}}}^{{\mathrm{{trk}}}} > {t_gev:g}\;\mathrm{{GeV}},\; |\eta_{{\mathrm{{jet}}}}| < 2.0$, PR #7 Pre-Sub $N_{{\mathrm{{iter}}}}=5$)",
        fontsize=13.2, fontweight="bold", y=0.965,
    )
    fig.legend(legend_handles, legend_labels, loc="upper center", bbox_to_anchor=(0.5, 0.938), ncol=2, fontsize=10.0)
    save_png(fig, fig_dir, stage_dir, out_name)


def make_flagship_n1_n2_rcp_summary(npz, fig_dir: Path, stage_dir: Path | None) -> None:
    edges = npz["dr_edges"]
    edges_w = edges[WIN.start : WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])

    fig, axes = plt.subplots(4, 5, figsize=(19.2, 13.0), sharex=True)
    fig.subplots_adjust(wspace=0.14, hspace=0.16, top=0.90, bottom=0.06, left=0.058, right=0.99)

    rows = [
        ("OO_pp", "C0-30", 1, "T1p0", r"OO (0–30%) / pp" + "\n" + r"($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}}>1$ GeV)", (0.78, 1.42)),
        ("OO_pp", "C0-30", 2, "T1p0", r"OO (0–30%) / pp" + "\n" + r"($n=2,\; p_{\mathrm{T}}^{\mathrm{trk}}>1$ GeV)", (0.72, 1.54)),
        ("OO_pp_periph", "C30-90", 1, "T1p0", r"OO (30–50%, 50–90%) / pp" + "\n" + r"($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}}>1$ GeV)", (0.82, 1.34)),
        ("RCP", "C0-30_C50-90", 1, "T1p0", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ (0–30% / 50–90%)" + "\n" + r"($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}}>1$ GeV)", (0.82, 1.32)),
    ]

    for r_i, (mode, ctag, pwr, t_tag, ylbl, ylims) in enumerate(rows):
        for c_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
            ax = axes[r_i, c_i]
            ax.axhline(1.0, color="#444444", lw=1.0, ls="--", zorder=1)

            if mode == "OO_pp":
                bw = f"OO_withPU__{ctag}__n{pwr}__{t_tag}__J{jb}"
                bn = f"OO_noPU__{ctag}__n{pwr}__{t_tag}__J{jb}"
                bp = f"pp__C-1-100__n{pwr}__{t_tag}__J{jb}"
                rw, rw_st, rw_sy = ratio_with_unc(npz[f"q_fix__{bw}"][WIN], npz[f"q_fix_stat__{bw}"][WIN], npz[f"q_fix_syst__{bw}"][WIN],
                                                  npz[f"q_fix__{bp}"][WIN], npz[f"q_fix_stat__{bp}"][WIN], npz[f"q_fix_syst__{bp}"][WIN])
                rn, rn_st, rn_sy = ratio_with_unc(npz[f"q_fix__{bn}"][WIN], npz[f"q_fix_stat__{bn}"][WIN], npz[f"q_fix_syst__{bn}"][WIN],
                                                  npz[f"q_fix__{bp}"][WIN], npz[f"q_fix_stat__{bp}"][WIN], npz[f"q_fix_syst__{bp}"][WIN])
                draw_step_band(ax, edges_w, rw, rw_sy, COL_WITH_PU, alpha=0.22)
                ax.errorbar(centers_w * 0.985, rw, yerr=rw_st, fmt="o", color=COL_WITH_PU, ms=4.0, lw=1.1,
                            label="With PileupFilter" if (r_i == 0 and c_i == 0) else None, zorder=3.5)
                draw_step_band(ax, edges_w, rn, rn_sy, COL_NO_PU, alpha=0.16)
                ax.errorbar(centers_w * 1.015, rn, yerr=rn_st, fmt="s", mfc="white", mec=COL_NO_PU, ecolor=COL_NO_PU, ms=4.0, mew=1.15, lw=1.05,
                            label="Without PileupFilter" if (r_i == 0 and c_i == 0) else None, zorder=4.0)

            elif mode == "OO_pp_periph":
                for c_sub, col_w, lbl_tag in [("C30-50", "#e66101", "30–50%"), ("C50-90", "#1b7837", "50–90%")]:
                    bw = f"OO_withPU__{c_sub}__n{pwr}__{t_tag}__J{jb}"
                    bn = f"OO_noPU__{c_sub}__n{pwr}__{t_tag}__J{jb}"
                    bp = f"pp__C-1-100__n{pwr}__{t_tag}__J{jb}"
                    rw, rw_st, _ = ratio_with_unc(npz[f"q_fix__{bw}"][WIN], npz[f"q_fix_stat__{bw}"][WIN], npz[f"q_fix_syst__{bw}"][WIN],
                                                  npz[f"q_fix__{bp}"][WIN], npz[f"q_fix_stat__{bp}"][WIN], npz[f"q_fix_syst__{bp}"][WIN])
                    rn, rn_st, _ = ratio_with_unc(npz[f"q_fix__{bn}"][WIN], npz[f"q_fix_stat__{bn}"][WIN], npz[f"q_fix_syst__{bn}"][WIN],
                                                  npz[f"q_fix__{bp}"][WIN], npz[f"q_fix_stat__{bp}"][WIN], npz[f"q_fix_syst__{bp}"][WIN])
                    ax.errorbar(centers_w * 0.985, rw, yerr=rw_st, fmt="o", color=col_w, ms=3.7, lw=1.0,
                                label=f"OO {lbl_tag}/pp (PU)" if c_i == 0 else None, zorder=3.4)
                    ax.errorbar(centers_w * 1.015, rn, yerr=rn_st, fmt="s", mfc="white", mec=col_w, ecolor=col_w, ms=3.7, mew=1.1, lw=0.95,
                                label=f"OO {lbl_tag}/pp (NoPU)" if c_i == 0 else None, zorder=3.8)
                if c_i == 0:
                    ax.legend(loc="upper right", fontsize=7.5, ncol=1)

            elif mode == "RCP":
                bw0 = f"OO_withPU__C0-30__n{pwr}__{t_tag}__J{jb}"
                bwp = f"OO_withPU__C50-90__n{pwr}__{t_tag}__J{jb}"
                bn0 = f"OO_noPU__C0-30__n{pwr}__{t_tag}__J{jb}"
                bnp = f"OO_noPU__C50-90__n{pwr}__{t_tag}__J{jb}"
                rw, rw_st, rw_sy = ratio_with_unc(npz[f"q_fix__{bw0}"][WIN], npz[f"q_fix_stat__{bw0}"][WIN], npz[f"q_fix_syst__{bw0}"][WIN],
                                                  npz[f"q_fix__{bwp}"][WIN], npz[f"q_fix_stat__{bwp}"][WIN], npz[f"q_fix_syst__{bwp}"][WIN])
                rn, rn_st, rn_sy = ratio_with_unc(npz[f"q_fix__{bn0}"][WIN], npz[f"q_fix_stat__{bn0}"][WIN], npz[f"q_fix_syst__{bn0}"][WIN],
                                                  npz[f"q_fix__{bnp}"][WIN], npz[f"q_fix_stat__{bnp}"][WIN], npz[f"q_fix_syst__{bnp}"][WIN])
                draw_step_band(ax, edges_w, rw, rw_sy, COL_WITH_PU, alpha=0.22)
                ax.errorbar(centers_w * 0.985, rw, yerr=rw_st, fmt="o", color=COL_WITH_PU, ms=4.0, lw=1.1, zorder=3.5)
                draw_step_band(ax, edges_w, rn, rn_sy, COL_NO_PU, alpha=0.16)
                ax.errorbar(centers_w * 1.015, rn, yerr=rn_st, fmt="s", mfc="white", mec=COL_NO_PU, ecolor=COL_NO_PU, ms=4.0, mew=1.15, lw=1.05, zorder=4.0)

            ax.set_ylim(*ylims)
            format_dr_axis(ax, show_xlabel=(r_i == 3))
            if r_i == 0:
                ax.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
            if c_i == 0:
                ax.set_ylabel(ylbl)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.suptitle(
        r"Run-3 OO / pp & $R_{\mathrm{CP}}^{\mathrm{EEC}}$ Physics Summary: With vs. Without PileupFilter  "
        r"($|\eta_{\mathrm{jet}}| < 2.0$, PR #7 Pre-Sub Unfolding + Mixed-Cone Bkg)",
        fontsize=13.2, fontweight="bold", y=0.965,
    )
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.938), ncol=2, fontsize=10.5)
    save_png(fig, fig_dir, stage_dir, "Fig3_OO_over_pp_and_RCP_WithVsWithout_PileupFilter_n1_and_n2_Summary.png")


def ensure_exact_centrality_event_counts(summary: dict, summary_path: Path) -> dict:
    """Populate exact per-centrality selected event counts from THnSparseD eventQA/eventActivity if needed."""
    if summary["qa"]["OO_withPU"]["selected_events_by_centrality"].get("C30-50", 0.0) > 0.0:
        return summary
    import ROOT
    raw_map = {
        "OO_withPU": "/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_lowpt05_eta2p0_cent100_merged.root",
        "OO_noPU": "/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_noPileupFilter_lowpt05_eta2p0_cent100_merged.root",
    }
    slices = [("C0-30", 0.0, 59.0), ("C30-50", 60.0, 99.0), ("C50-90", 100.0, 179.0), ("C90-100", 180.0, 199.0)]
    for key, rpath in raw_map.items():
        f = ROOT.TFile.Open(rpath, "READ")
        act = f.Get("eventQA/eventActivity")
        for i in range(act.GetNdimensions()):
            act.GetAxis(i).SetRange(0, 0)
        hh = act.Projection(0, "E")
        hh.SetDirectory(0)
        ax = hh.GetXaxis()
        summary["qa"][key]["selected_events_by_centrality"] = {
            ct: float(hh.Integral(ax.FindBin(lo), ax.FindBin(hi))) for ct, lo, hi in slices
        }
        f.Close()
    summary_path.write_text(json.dumps(summary, indent=2))
    print("[plots] Updated per-centrality selected event counts in pileup_filter_summary.json", flush=True)
    return summary


def make_diagnostics_and_trackpt_scan(npz, summary: dict, fig_dir: Path, stage_dir: Path | None) -> None:
    edges = npz["dr_edges"]
    edges_w = edges[WIN.start : WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])
    widths_w = edges_w[1:] - edges_w[:-1]

    fig = plt.figure(figsize=(20.0, 9.5))
    gs = gridspec.GridSpec(2, 1, figure=fig, height_ratios=[1.02, 1.18], hspace=0.33, top=0.88, bottom=0.08, left=0.052, right=0.988)
    gs_top = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=gs[0], wspace=0.15)
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 4, subplot_spec=gs[1], wspace=0.26)

    trk_colors = ["#7b3294", "#0b4f8a", "#008837", "#e66101", "#d62728"]
    for c_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
        ax = fig.add_subplot(gs_top[0, c_i])
        ax.axhspan(-1.0, 1.0, color="#888888", alpha=0.16, zorder=1)
        ax.axhline(0.0, color="#333333", lw=1.0, ls="--", zorder=1.5)
        for (t_tag, t_gev), col in zip(TRACK_SPECS, trk_colors):
            qw = npz[f"q_fix__OO_withPU__C0-30__n1__{t_tag}__J{jb}"][WIN]
            qn = npz[f"q_fix__OO_noPU__C0-30__n1__{t_tag}__J{jb}"][WIN]
            pct = 100.0 * (qn - qw) / np.maximum(qw, 1e-30)
            ax.plot(centers_w, pct, marker="o", ms=3.2, lw=1.25, color=col,
                    label=rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{trk}}}} > {t_gev:g}$ GeV" if c_i == 0 else None)
        ax.set_ylim(-5.2, 3.6)
        format_dr_axis(ax, show_xlabel=True)
        ax.set_title(rf"OO 0–30%, $p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
        if c_i == 0:
            ax.set_ylabel("Unf EEC Shift\n(NoPU − PU) / PU [%]")
            ax.legend(loc="upper left", fontsize=7.8, ncol=2)

    # Bottom-1: Event & Jet Yield Gain (NoPU / WithPU) across centralities
    ax_y = fig.add_subplot(gs_bot[0, 0])
    qa_w = summary["qa"]["OO_withPU"]
    qa_n = summary["qa"]["OO_noPU"]
    x_pos = np.arange(len(OO_CENTS))
    ev_ratio = [
        qa_n["selected_events_by_centrality"][ct] / max(qa_w["selected_events_by_centrality"][ct], 1.0)
        for ct, _ in OO_CENTS
    ]
    ax_y.bar(x_pos - 0.24, 100.0 * (np.array(ev_ratio) - 1.0), width=0.15, color="#555555", label="Selected Events")
    j_cols = ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728"]
    for j_k, (jb, jlbl, col) in enumerate([(3, "30–40 GeV", j_cols[0]), (4, "40–60 GeV", j_cols[1]), (5, "60–80 GeV", j_cols[2]), (7, "100–200 GeV", j_cols[3])]):
        jr = [
            qa_n["selected_jets_by_centrality"][ct][f"J{jb}"] / max(qa_w["selected_jets_by_centrality"][ct][f"J{jb}"], 1.0)
            for ct, _ in OO_CENTS
        ]
        ax_y.bar(x_pos - 0.08 + 0.12 * j_k, 100.0 * (np.array(jr) - 1.0), width=0.11, color=col, label=f"Jets {jlbl}")
    ax_y.set_xticks(x_pos)
    ax_y.set_xticklabels([cl for _, cl in OO_CENTS])
    ax_y.set_ylabel("Yield Gain Without PU Filter [%]")
    ax_y.set_title("Event & Jet Gain by Centrality", fontweight="bold")
    ax_y.grid(True, axis="y", alpha=0.22)
    ax_y.legend(loc="upper right", fontsize=7.6)

    # Bottom-2: Mixed-Cone Background fraction B_mix / Raw in 0-30%
    ax_b = fig.add_subplot(gs_bot[0, 1])
    for jb, jlbl, ls in [(3, "30–40 GeV", "-"), (4, "40–60 GeV", "--"), (6, "80–100 GeV", ":")]:
        rw_d = npz[f"raw_d__OO_withPU__C0-30__n1__T1p0__J{jb}"][WIN]
        bw_d = npz[f"bmix_d__OO_withPU__C0-30__n1__T1p0__J{jb}"][WIN]
        rn_d = npz[f"raw_d__OO_noPU__C0-30__n1__T1p0__J{jb}"][WIN]
        bn_d = npz[f"bmix_d__OO_noPU__C0-30__n1__T1p0__J{jb}"][WIN]
        ax_b.plot(centers_w, 100.0 * bw_d / np.maximum(rw_d, 1e-30), color=COL_WITH_PU, ls=ls, lw=1.5,
                  label=f"{jlbl} (PU)")
        ax_b.plot(centers_w, 100.0 * bn_d / np.maximum(rn_d, 1e-30), color=COL_NO_PU, ls=ls, lw=1.5,
                  label=f"{jlbl} (NoPU)")
    format_dr_axis(ax_b, show_xlabel=True)
    ax_b.set_ylim(0, 100)
    ax_b.set_ylabel(r"Mixed-Cone Fraction $B_{\mathrm{mix}} / \mathrm{Raw}$ [%]")
    ax_b.set_title(r"OO 0–30% $B_{\mathrm{mix}}/\mathrm{Raw}$ ($n=1, p_{\mathrm{T}}^{\mathrm{trk}}>1$ GeV)", fontweight="bold")
    ax_b.legend(loc="upper left", fontsize=7.3, ncol=2)

    # Bottom-3: Centrality comparison of Unfolded OO/pp shift (0-30%, 30-50%, 50-90%) in 40-60 GeV
    ax_c = fig.add_subplot(gs_bot[0, 2])
    ax_c.axhspan(-1.0, 1.0, color="#888888", alpha=0.16, zorder=1)
    ax_c.axhline(0.0, color="#333333", lw=1.0, ls="--", zorder=1.5)
    for ctag, clbl, col_c, mk in [("C0-30", "0–30% (n=1)", COL_NO_PU, "o"), ("C0-30_n2", "0–30% (n=2)", "#7b3294", "s"), ("C30-50", "30–50% (n=1)", "#e66101", "^"), ("C50-90", "50–90% (n=1)", "#1b7837", "D")]:
        pwr = 2 if ctag == "C0-30_n2" else 1
        ct_real = "C0-30" if ctag == "C0-30_n2" else ctag
        qw = npz[f"q_fix__OO_withPU__{ct_real}__n{pwr}__T1p0__J4"][WIN]
        qn = npz[f"q_fix__OO_noPU__{ct_real}__n{pwr}__T1p0__J4"][WIN]
        ax_c.plot(centers_w, 100.0 * (qn - qw) / np.maximum(qw, 1e-30), marker=mk, ms=3.2, ls="-", lw=1.35, color=col_c,
                  label=f"OO {clbl}")
    format_dr_axis(ax_c, show_xlabel=True)
    ax_c.set_ylim(-3.5, 2.5)
    ax_c.set_ylabel("Δ(OO/pp) (NoPU − PU) [%]")
    ax_c.set_title(r"Centrality & $n$ Dependence ($40\text{–}60$ GeV, $>1$ GeV)", fontweight="bold")
    ax_c.legend(loc="lower left", fontsize=7.5)

    # Bottom-4: 2D Heatmap of RMS % shift across (Centrality x Jet pT) for n=1, T1p0
    ax_h = fig.add_subplot(gs_bot[0, 3])
    mat_rms = np.zeros((len(OO_CENTS), len(REPORTED_JBINS)))
    mat_wid = np.zeros((len(OO_CENTS), len(REPORTED_JBINS)))
    for r_i, (ct, _) in enumerate(OO_CENTS):
        for c_i, (jb, _) in enumerate(REPORTED_JBINS):
            rec = summary["shifts_noPU_vs_withPU"]["n1_T1p0"][ct][f"J{jb}"]
            mat_rms[r_i, c_i] = rec["rms_pct_on_win"]
            mat_wid[r_i, c_i] = rec["wide_shift_pct"]
    im = ax_h.imshow(mat_rms, cmap="YlOrRd", aspect="auto", vmin=0.0, vmax=max(2.0, float(np.max(mat_rms)) * 1.1))
    for r_i in range(len(OO_CENTS)):
        for c_i in range(len(REPORTED_JBINS)):
            val = mat_rms[r_i, c_i]
            wval = mat_wid[r_i, c_i]
            txt_col = "white" if val > 0.6 * im.get_clim()[1] else "#111111"
            ax_h.text(c_i, r_i, f"{val:.2f}%\n({wval:+.2f}%)", ha="center", va="center", fontsize=7.4, color=txt_col, fontweight="bold")
    ax_h.set_xticks(range(len(REPORTED_JBINS)))
    ax_h.set_xticklabels([jl.replace(" GeV", "") for _, jl in REPORTED_JBINS], fontsize=8.4)
    ax_h.set_xlabel(r"$p_{\mathrm{T}}^{\mathrm{jet}}$ [GeV]")
    ax_h.set_yticks(range(len(OO_CENTS)))
    ax_h.set_yticklabels([cl for _, cl in OO_CENTS])
    ax_h.set_title(r"RMS (Wide) $\Delta$ [%] ($n=1, >1$ GeV)", fontweight="bold")
    fig.colorbar(im, ax=ax_h, fraction=0.046, pad=0.04, label="RMS Shift [%]")

    fig.suptitle(
        r"PileupFilter Systematic Diagnostics: Track-$p_{\mathrm{T}}$ Scan (0–30% OO), Event/Jet Yields, $B_{\mathrm{mix}}/\mathrm{Raw}$, & Shift Matrix",
        fontsize=13.0, fontweight="bold", y=0.96,
    )
    save_png(fig, fig_dir, stage_dir, "Fig4_PileupFilter_TrackPtScan_and_EventJetYield_Diagnostics.png")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fig-dir", type=Path, default=DEFAULT_FIG_DIR)
    p.add_argument("--stage-dir", type=Path, default=None)
    args = p.parse_args()

    setup_style()
    npz = np.load(str(UNF_DIR / "pileup_filter_unfolded_bundle.npz"))
    summary_path = UNF_DIR / "pileup_filter_summary.json"
    summary = json.loads(summary_path.read_text())
    summary = ensure_exact_centrality_event_counts(summary, summary_path)

    # 1. Individual OO EEC (With vs Without PileupFilter) for n=1 (T1p0, T2p0, T0p5) and n=2 (T1p0)
    make_individual_eec_grid(npz, args.fig_dir, args.stage_dir, 1, "T1p0", 1.0, "Fig1_OO_Unfolded_EEC_WithVsWithout_PileupFilter_n1_T1p0.png")
    make_individual_eec_grid(npz, args.fig_dir, args.stage_dir, 1, "T2p0", 2.0, "Fig1b_OO_Unfolded_EEC_WithVsWithout_PileupFilter_n1_T2p0.png")
    make_individual_eec_grid(npz, args.fig_dir, args.stage_dir, 1, "T0p5", 0.5, "Fig1c_OO_Unfolded_EEC_WithVsWithout_PileupFilter_n1_T0p5.png")
    make_individual_eec_grid(npz, args.fig_dir, args.stage_dir, 2, "T1p0", 1.0, "Fig1d_OO_Unfolded_EEC_WithVsWithout_PileupFilter_n2_T1p0.png")

    # 2. OO / pp Ratio (With vs Without PileupFilter) for n=1 (T1p0, T2p0, T0p5) and n=2 (T1p0)
    make_oo_over_pp_ratio_grid(npz, args.fig_dir, args.stage_dir, 1, "T1p0", 1.0, "Fig2_OO_over_pp_Ratio_WithVsWithout_PileupFilter_AllCentralities_n1_T1p0.png")
    make_oo_over_pp_ratio_grid(npz, args.fig_dir, args.stage_dir, 1, "T2p0", 2.0, "Fig2b_OO_over_pp_Ratio_WithVsWithout_PileupFilter_AllCentralities_n1_T2p0.png")
    make_oo_over_pp_ratio_grid(npz, args.fig_dir, args.stage_dir, 1, "T0p5", 0.5, "Fig2c_OO_over_pp_Ratio_WithVsWithout_PileupFilter_AllCentralities_n1_T0p5.png")
    make_oo_over_pp_ratio_grid(npz, args.fig_dir, args.stage_dir, 2, "T1p0", 1.0, "Fig2d_OO_over_pp_Ratio_WithVsWithout_PileupFilter_AllCentralities_n2_T1p0.png")

    # 3. Flagship n=1, n=2, peripheral, and R_CP summary
    make_flagship_n1_n2_rcp_summary(npz, args.fig_dir, args.stage_dir)

    # 4. Diagnostics: Track-pT scan + Event/Jet yields + B_mix/Raw + Raw-vs-Unf cancellation + Heatmap
    make_diagnostics_and_trackpt_scan(npz, summary, args.fig_dir, args.stage_dir)


if __name__ == "__main__":
    main()
