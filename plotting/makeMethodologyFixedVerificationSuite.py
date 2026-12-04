#!/usr/bin/env python3
"""Generate the 4-figure methodology-fix verification suite from methodology_fixed_bundle.npz.

Outputs PNGs to:
  - <repo>/figures/methodology_fixed_verification/
  - optional --stage-dir if supplied

Figures:
  1. Fig1_Before_vs_After_Methodology_Comparison.png
  2. Fig2_TrackPt_Scan_MediumWake_Evolution.png
  3. Fig3_AllCentralities_Physics_Summary_n1_n2.png
  4. Fig4_Unfolding_Validation_Refolding_SplitClosure_Stability.png
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

DEFAULT_REPO = Path(__file__).resolve().parent.parent
WIN = slice(4, 27)
REPORTED_JBINS = [
    (3, "30–40 GeV"),
    (4, "40–60 GeV"),
    (5, "60–80 GeV"),
    (6, "80–100 GeV"),
    (7, "100–200 GeV"),
]


def setup_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 10.0,
        "axes.labelsize": 11.0,
        "axes.titlesize": 11.0,
        "axes.linewidth": 1.15,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": False,
        "legend.fontsize": 8.8,
    })


def format_dr_axis(ax, show_xlabel: bool = True) -> None:
    ax.set_xscale("log")
    ax.set_xlim(0.0068, 0.43)
    ax.xaxis.set_major_locator(mticker.FixedLocator([0.01, 0.1]))
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
    if show_xlabel:
        ax.set_xlabel(r"$\Delta r$")
    ax.axhline(1.0, color="#444444", lw=1.0, ls="--", zorder=1)
    ax.grid(True, which="major", alpha=0.18, lw=0.6)


def ratio_with_unc(num, num_stat, num_syst, den, den_stat, den_syst):
    r = num / np.maximum(den, 1e-30)
    r_stat = np.abs(r) * np.sqrt(
        (num_stat / np.maximum(num, 1e-30)) ** 2
        + (den_stat / np.maximum(den, 1e-30)) ** 2
    )
    if num_syst is None or den_syst is None:
        return r, r_stat, None
    r_syst = np.abs(r) * np.sqrt(
        (num_syst / np.maximum(num, 1e-30)) ** 2
        + (den_syst / np.maximum(den, 1e-30)) ** 2
    )
    return r, r_stat, r_syst


def draw_step_band(ax, edges_w: np.ndarray, center: np.ndarray, half_err: np.ndarray, color: str, alpha: float = 0.22):
    lo = np.append(center - half_err, (center - half_err)[-1])
    hi = np.append(center + half_err, (center + half_err)[-1])
    ax.fill_between(edges_w, lo, hi, step="post", color=color, alpha=alpha, lw=0, zorder=2)


def save_and_stage(fig, fig_dir: Path, stage_dir: Path | None, filename: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    out_path = fig_dir / filename
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    if stage_dir is not None and stage_dir.exists():
        shutil.copy2(out_path, stage_dir / filename)
    print(f"[suite] Saved {out_path}", flush=True)


def load_literature_theory(repo: Path) -> dict | None:
    for cand in [
        Path(__file__).resolve().parent / "literatureTheoryPredictions.json",
        repo / "plotting" / "literatureTheoryPredictions.json",
    ]:
        if cand.exists():
            return json.loads(cand.read_text())
    return None


def make_fig1_before_vs_after(npz: dict, theory: dict | None, fig_dir: Path, stage_dir: Path | None) -> None:
    edges = npz["dr_edges"]
    edges_w = edges[WIN.start:WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])

    fig, axes = plt.subplots(2, 5, figsize=(18.5, 7.9), sharex=True)
    fig.subplots_adjust(wspace=0.14, hspace=0.18, top=0.845, bottom=0.10, left=0.055, right=0.99)

    extra_handles = []
    extra_labels = []
    added_hybrid_wm = False
    added_hybrid_wo = False
    added_scet = False
    added_pbpb = False

    for col_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
        ax0 = axes[0, col_i]
        t_rcp = "T2p0"
        c0_u = npz[f"q_uncorr_sub__OO__C0-30__n1__{t_rcp}__J{jb}"][WIN]
        cp_u = npz[f"q_uncorr_sub__OO__C50-90__n1__{t_rcp}__J{jb}"][WIN]
        c0_old = npz[f"q_old__OO__C0-30__n1__{t_rcp}__J{jb}"][WIN]
        c0_old_e = npz[f"q_old_err__OO__C0-30__n1__{t_rcp}__J{jb}"][WIN]
        cp_old = npz[f"q_old__OO__C50-90__n1__{t_rcp}__J{jb}"][WIN]
        cp_old_e = npz[f"q_old_err__OO__C50-90__n1__{t_rcp}__J{jb}"][WIN]

        c0_fix = npz[f"q_fix__OO__C0-30__n1__{t_rcp}__J{jb}"][WIN]
        c0_fix_st = npz[f"q_fix_stat__OO__C0-30__n1__{t_rcp}__J{jb}"][WIN]
        c0_fix_sy = npz[f"q_fix_syst__OO__C0-30__n1__{t_rcp}__J{jb}"][WIN]
        cp_fix = npz[f"q_fix__OO__C50-90__n1__{t_rcp}__J{jb}"][WIN]
        cp_fix_st = npz[f"q_fix_stat__OO__C50-90__n1__{t_rcp}__J{jb}"][WIN]
        cp_fix_sy = npz[f"q_fix_syst__OO__C50-90__n1__{t_rcp}__J{jb}"][WIN]

        r_unc = c0_u / cp_u
        r_old, r_old_st, _ = ratio_with_unc(c0_old, c0_old_e, None, cp_old, cp_old_e, None)
        r_fix, r_fix_st, r_fix_sy = ratio_with_unc(c0_fix, c0_fix_st, c0_fix_sy, cp_fix, cp_fix_st, cp_fix_sy)

        # Literature theory overlays in matching jet-pT regimes
        if theory is not None:
            if jb in (4, 5):
                hy2 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_2p0"]
                wm = hy2["with_moliere_with_wake"]
                wo = hy2["no_moliere_with_wake"]
                p_band = ax0.fill_between(wm["rl"], wm["ylo"], wm["yhi"], color="#2ca02c", alpha=0.18, lw=0.8, zorder=1.5)
                ax0.plot(wm["rl"], wm["ymid"], color="#2ca02c", lw=1.35, ls="-", zorder=1.6)
                p_wo, = ax0.plot(wo["rl"], wo["ymid"], color="#3b5b92", lw=1.2, ls="-.", alpha=0.85, zorder=1.6)
                if not added_hybrid_wm:
                    extra_handles.append(p_band)
                    extra_labels.append("Hybrid OO MB 40–80 GeV: Wake+Molière (arXiv:2603.23596)")
                    added_hybrid_wm = True
                if not added_hybrid_wo:
                    extra_handles.append(p_wo)
                    extra_labels.append("Hybrid OO MB 40–80 GeV: Wake Only, No Molière")
                    added_hybrid_wo = True
            elif jb in (6, 7):
                sc_key = "pt100GeV" if jb == 6 else "pt200GeV"
                sc = theory["SCETG_OO_5p36TeV_R04"]["centralities"]["R_CP_0_30_over_70_80"][sc_key]
                p_sc = ax0.fill_between(sc["rl"], sc["ylo"], sc["yhi"], color="#009e73", alpha=0.19, lw=0.8, zorder=1.5)
                ax0.plot(sc["rl"], sc["ymid"], color="#009e73", lw=1.3, ls="-", zorder=1.6)
                if not added_scet:
                    extra_handles.append(p_sc)
                    extra_labels.append(r"$\mathrm{SCET}_{\mathrm{G}}$ OO 5.36 TeV (100/200 GeV, JHEP 04 (2026) 155)")
                    added_scet = True

        ax0.step(edges_w, np.append(r_unc, r_unc[-1]), where="post", color="#666666", lw=1.35, ls=":",
                 label="Uncorrected (Raw − B_mix)" if col_i == 0 else None, zorder=2)
        ax0.errorbar(centers_w * 0.985, r_old, yerr=r_old_st, fmt="o", mfc="white", mec="#d62728",
                     ecolor="#d62728", ms=4.3, lw=1.0, alpha=0.92,
                     label="Old Pipeline (Post-Sub OO only, Subevent=2)" if col_i == 0 else None, zorder=3)
        draw_step_band(ax0, edges_w, r_fix, r_fix_sy, "#1f77b4", alpha=0.25)
        ax0.errorbar(centers_w * 1.015, r_fix, yerr=r_fix_st, fmt="o", color="#0b4f8a", ms=4.4, lw=1.15,
                     label="Pre-Sub + Signal Response (Symmetric)" if col_i == 0 else None, zorder=4)

        format_dr_axis(ax0, show_xlabel=False)
        ax0.set_ylim(0.86, 1.15)
        ax0.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
        if col_i == 0:
            ax0.set_ylabel(r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ (0–30% / 50–90%)")
        ax0.text(0.05, 0.89, r"$n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 2.0\;\mathrm{GeV}$",
                 transform=ax0.transAxes, fontsize=8.6, color="#222222",
                 bbox=dict(facecolor="white", alpha=0.82, edgecolor="none", pad=1.2))

        ax1 = axes[1, col_i]
        t_pp = "T1p0"
        o_u = npz[f"q_uncorr_sub__OO__C0-30__n1__{t_pp}__J{jb}"][WIN]
        p_u = npz[f"q_uncorr_sub__pp__C-1-100__n1__{t_pp}__J{jb}"][WIN]
        o_old = npz[f"q_old__OO__C0-30__n1__{t_pp}__J{jb}"][WIN]
        o_old_e = npz[f"q_old_err__OO__C0-30__n1__{t_pp}__J{jb}"][WIN]
        p_old = npz[f"q_old__pp__C-1-100__n1__{t_pp}__J{jb}"][WIN]
        p_old_e = npz[f"q_old_err__pp__C-1-100__n1__{t_pp}__J{jb}"][WIN]

        o_fix = npz[f"q_fix__OO__C0-30__n1__{t_pp}__J{jb}"][WIN]
        o_fix_st = npz[f"q_fix_stat__OO__C0-30__n1__{t_pp}__J{jb}"][WIN]
        o_fix_sy = npz[f"q_fix_syst__OO__C0-30__n1__{t_pp}__J{jb}"][WIN]
        p_fix = npz[f"q_fix__pp__C-1-100__n1__{t_pp}__J{jb}"][WIN]
        p_fix_st = npz[f"q_fix_stat__pp__C-1-100__n1__{t_pp}__J{jb}"][WIN]
        p_fix_sy = npz[f"q_fix_syst__pp__C-1-100__n1__{t_pp}__J{jb}"][WIN]

        rp_unc = o_u / p_u
        rp_old, rp_old_st, _ = ratio_with_unc(o_old, o_old_e, None, p_old, p_old_e, None)
        rp_fix, rp_fix_st, rp_fix_sy = ratio_with_unc(o_fix, o_fix_st, o_fix_sy, p_fix, p_fix_st, p_fix_sy)

        if theory is not None:
            if jb in (4, 5):
                hy05 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_0p5"]
                wm05 = hy05["with_moliere_with_wake"]
                wo05 = hy05["no_moliere_with_wake"]
                ax1.fill_between(wm05["rl"], wm05["ylo"], wm05["yhi"], color="#2ca02c", alpha=0.18, lw=0.8, zorder=1.5)
                ax1.plot(wm05["rl"], wm05["ymid"], color="#2ca02c", lw=1.35, ls="-", zorder=1.6)
                ax1.plot(wo05["rl"], wo05["ymid"], color="#3b5b92", lw=1.2, ls="-.", alpha=0.85, zorder=1.6)
            elif jb in (6, 7):
                sc_key = "pt100GeV" if jb == 6 else "pt200GeV"
                sc20 = theory["SCETG_OO_5p36TeV_R04"]["centralities"]["20_30"][sc_key]
                ax1.fill_between(sc20["rl"], sc20["ylo"], sc20["yhi"], color="#009e73", alpha=0.19, lw=0.8, zorder=1.5)
                ax1.plot(sc20["rl"], sc20["ymid"], color="#009e73", lw=1.3, ls="-", zorder=1.6)
                if jb == 7:
                    pbpb = theory["CMS_HIN_23_004_PbPb_5p02TeV_120_140GeV"]["trk_gt_1p0"]["30_50"]
                    p_pb, = ax1.plot(pbpb["rl"], pbpb["y"], "D", mfc="none", mec="#c51b8a", ms=4.2, mew=1.1, alpha=0.9, zorder=2.5)
                    if not added_pbpb:
                        extra_handles.append(p_pb)
                        extra_labels.append("CMS PbPb 30–50%/pp 5.02 TeV (120–140 GeV, PLB 866)")
                        added_pbpb = True

        ax1.step(edges_w, np.append(rp_unc, rp_unc[-1]), where="post", color="#666666", lw=1.35, ls=":", zorder=2)
        ax1.errorbar(centers_w * 0.985, rp_old, yerr=rp_old_st, fmt="o", mfc="white", mec="#d62728",
                     ecolor="#d62728", ms=4.3, lw=1.0, alpha=0.92, zorder=3)
        draw_step_band(ax1, edges_w, rp_fix, rp_fix_sy, "#1f77b4", alpha=0.25)
        ax1.errorbar(centers_w * 1.015, rp_fix, yerr=rp_fix_st, fmt="o", color="#0b4f8a", ms=4.4, lw=1.15, zorder=4)

        format_dr_axis(ax1, show_xlabel=True)
        ax1.set_ylim(0.86, 1.18)
        if col_i == 0:
            ax1.set_ylabel(r"OO 0–30% / ppRef")
        ax1.text(0.05, 0.065, r"$n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 1.0\;\mathrm{GeV}$",
                 transform=ax1.transAxes, fontsize=8.6, color="#222222",
                 bbox=dict(facecolor="white", alpha=0.82, edgecolor="none", pad=1.2))

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.suptitle(
        "CMS Run-3 OO & ppRef (5.36 TeV, anti-$k_{\\mathrm{T}}$ $R=0.4$ WTA): Before vs. After Unfolding Updates & Literature Theory",
        fontsize=12.8, fontweight="bold", y=0.982
    )
    fig.legend(handles, labels, loc="upper center", ncol=3, bbox_to_anchor=(0.51, 0.946), fontsize=9.2)
    if extra_handles:
        fig.legend(extra_handles, extra_labels, loc="upper center", ncol=4, bbox_to_anchor=(0.51, 0.903), fontsize=8.4)
    save_and_stage(fig, fig_dir, stage_dir, "Fig1_Before_vs_After_Methodology_Comparison.png")


def make_fig2_trackpt_scan(npz: dict, theory: dict | None, fig_dir: Path, stage_dir: Path | None) -> None:
    edges = npz["dr_edges"]
    edges_w = edges[WIN.start:WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])

    trk_curves = [
        ("T0p5", r"$p_{\mathrm{T}}^{\mathrm{trk}} > 0.5\;\mathrm{GeV}$", "#08519c", "o", 0.97),
        ("T1p0", r"$p_{\mathrm{T}}^{\mathrm{trk}} > 1.0\;\mathrm{GeV}$", "#2b8cbe", "s", 0.985),
        ("T1p5", r"$p_{\mathrm{T}}^{\mathrm{trk}} > 1.5\;\mathrm{GeV}$", "#4eb3d3", "^", 1.00),
        ("T2p0", r"$p_{\mathrm{T}}^{\mathrm{trk}} > 2.0\;\mathrm{GeV}$", "#e6550d", "D", 1.015),
        ("T3p0", r"$p_{\mathrm{T}}^{\mathrm{trk}} > 3.0\;\mathrm{GeV}$", "#a63603", "v", 1.03),
    ]

    fig, axes = plt.subplots(2, 5, figsize=(18.5, 8.0), sharex=True)
    fig.subplots_adjust(wspace=0.14, hspace=0.18, top=0.84, bottom=0.10, left=0.055, right=0.99)

    th_handles = []
    th_labels = []
    added_h05 = False
    added_h20_wo = False
    added_scet = False

    for col_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
        ax_top = axes[0, col_i]
        ax_bot = axes[1, col_i]

        if theory is not None:
            if jb in (4, 5):
                wm05 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_0p5"]["with_moliere_with_wake"]
                wo20 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_2p0"]["no_moliere_with_wake"]
                wm20 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_2p0"]["with_moliere_with_wake"]
                p1 = ax_top.fill_between(wm05["rl"], wm05["ylo"], wm05["yhi"], color="#2ca02c", alpha=0.17, lw=0.7, zorder=1.4)
                ax_top.plot(wm05["rl"], wm05["ymid"], color="#2ca02c", lw=1.25, zorder=1.5)
                p2, = ax_top.plot(wo20["rl"], wo20["ymid"], color="#555555", lw=1.2, ls="-.", zorder=1.5)
                ax_bot.fill_between(wm20["rl"], wm20["ylo"], wm20["yhi"], color="#2ca02c", alpha=0.17, lw=0.7, zorder=1.4)
                ax_bot.plot(wm20["rl"], wm20["ymid"], color="#2ca02c", lw=1.25, zorder=1.5)
                ax_bot.plot(wo20["rl"], wo20["ymid"], color="#555555", lw=1.2, ls="-.", zorder=1.5)
                if not added_h05:
                    th_handles.append(p1)
                    th_labels.append("Hybrid OO MB 40–80 GeV: Wake+Molière (>0.5 top / >2 GeV bot)")
                    added_h05 = True
                if not added_h20_wo:
                    th_handles.append(p2)
                    th_labels.append("Hybrid OO MB (>2 GeV): Wake Only, No Molière")
                    added_h20_wo = True
            elif jb in (6, 7):
                sc_key = "pt100GeV" if jb == 6 else "pt200GeV"
                sc_top = theory["SCETG_OO_5p36TeV_R04"]["centralities"]["20_30"][sc_key]
                sc_bot = theory["SCETG_OO_5p36TeV_R04"]["centralities"]["R_CP_0_30_over_70_80"][sc_key]
                p3 = ax_top.fill_between(sc_top["rl"], sc_top["ylo"], sc_top["yhi"], color="#009e73", alpha=0.18, lw=0.7, zorder=1.4)
                ax_top.plot(sc_top["rl"], sc_top["ymid"], color="#009e73", lw=1.25, zorder=1.5)
                ax_bot.fill_between(sc_bot["rl"], sc_bot["ylo"], sc_bot["yhi"], color="#009e73", alpha=0.18, lw=0.7, zorder=1.4)
                ax_bot.plot(sc_bot["rl"], sc_bot["ymid"], color="#009e73", lw=1.25, zorder=1.5)
                if not added_scet:
                    th_handles.append(p3)
                    th_labels.append(r"$\mathrm{SCET}_{\mathrm{G}}$ OO 5.36 TeV (100/200 GeV, Ke et al. 2026)")
                    added_scet = True

        o_old05 = npz[f"q_old__OO__C0-30__n1__T0p5__J{jb}"][WIN]
        p_old05 = npz[f"q_old__pp__C-1-100__n1__T0p5__J{jb}"][WIN]
        ax_top.plot(centers_w, o_old05 / p_old05, color="#d62728", ls="--", lw=1.25, alpha=0.85,
                    label=r"Old Method ($>0.5\;\mathrm{GeV}$)" if col_i == 0 else None, zorder=2)

        for t_tag, t_lbl, col, mk, x_jit in trk_curves:
            o_f = npz[f"q_fix__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]
            o_st = npz[f"q_fix_stat__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]
            o_sy = npz[f"q_fix_syst__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]

            cp_f = npz[f"q_fix__OO__C50-90__n1__{t_tag}__J{jb}"][WIN]
            cp_st = npz[f"q_fix_stat__OO__C50-90__n1__{t_tag}__J{jb}"][WIN]
            cp_sy = npz[f"q_fix_syst__OO__C50-90__n1__{t_tag}__J{jb}"][WIN]

            pp_f = npz[f"q_fix__pp__C-1-100__n1__{t_tag}__J{jb}"][WIN]
            pp_st = npz[f"q_fix_stat__pp__C-1-100__n1__{t_tag}__J{jb}"][WIN]
            pp_sy = npz[f"q_fix_syst__pp__C-1-100__n1__{t_tag}__J{jb}"][WIN]

            r_pp, r_pp_st, r_pp_sy = ratio_with_unc(o_f, o_st, o_sy, pp_f, pp_st, pp_sy)
            r_cp, r_cp_st, r_cp_sy = ratio_with_unc(o_f, o_st, o_sy, cp_f, cp_st, cp_sy)

            if t_tag in ("T0p5", "T2p0"):
                draw_step_band(ax_top, edges_w, r_pp, r_pp_sy, col, alpha=0.16)
                draw_step_band(ax_bot, edges_w, r_cp, r_cp_sy, col, alpha=0.16)

            ax_top.errorbar(centers_w * x_jit, r_pp, yerr=r_pp_st, fmt=mk, color=col, ms=3.8, lw=0.95,
                            label=t_lbl if col_i == 0 else None, zorder=3)
            ax_bot.errorbar(centers_w * x_jit, r_cp, yerr=r_cp_st, fmt=mk, color=col, ms=3.8, lw=0.95, zorder=3)

        format_dr_axis(ax_top, show_xlabel=False)
        format_dr_axis(ax_bot, show_xlabel=True)
        ax_top.set_ylim(0.86, 1.16)
        ax_bot.set_ylim(0.86, 1.16)
        ax_top.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
        if col_i == 0:
            ax_top.set_ylabel(r"OO 0–30% / ppRef ($n=1$)")
            ax_bot.set_ylabel(r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ (0–30% / 50–90%, $n=1$)")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.suptitle(
        "Track-$p_{\\mathrm{T}}$ Threshold Scan ($0.5\\text{–}3.0\\;\\mathrm{GeV}$, $n=1$): Medium-Wake Evolution & Literature Theory",
        fontsize=12.6, fontweight="bold", y=0.982
    )
    fig.legend(handles, labels, loc="upper center", ncol=6, bbox_to_anchor=(0.51, 0.946), fontsize=8.9)
    if th_handles:
        fig.legend(th_handles, th_labels, loc="upper center", ncol=3, bbox_to_anchor=(0.51, 0.902), fontsize=8.4)
    save_and_stage(fig, fig_dir, stage_dir, "Fig2_TrackPt_Scan_MediumWake_Evolution.png")


def make_fig3_centrality_n1_n2(npz: dict, fig_dir: Path, stage_dir: Path | None) -> None:
    edges = npz["dr_edges"]
    edges_w = edges[WIN.start:WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])

    cent_specs = [
        ("C0-30", "OO 0–30% / ppRef", "#b30000", "o", 0.985),
        ("C30-50", "OO 30–50% / ppRef", "#e34a33", "s", 1.00),
        ("C50-90", "OO 50–90% / ppRef", "#2b8cbe", "^", 1.015),
    ]

    fig, axes = plt.subplots(2, 5, figsize=(18.5, 7.8), sharex=True)
    fig.subplots_adjust(wspace=0.14, hspace=0.18, top=0.86, bottom=0.10, left=0.055, right=0.99)

    for col_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
        ax0 = axes[0, col_i]
        pp1 = npz[f"q_fix__pp__C-1-100__n1__T1p0__J{jb}"][WIN]
        pp1_st = npz[f"q_fix_stat__pp__C-1-100__n1__T1p0__J{jb}"][WIN]
        pp1_sy = npz[f"q_fix_syst__pp__C-1-100__n1__T1p0__J{jb}"][WIN]

        for ctag, clbl, col, mk, x_jit in cent_specs:
            oo1 = npz[f"q_fix__OO__{ctag}__n1__T1p0__J{jb}"][WIN]
            oo1_st = npz[f"q_fix_stat__OO__{ctag}__n1__T1p0__J{jb}"][WIN]
            oo1_sy = npz[f"q_fix_syst__OO__{ctag}__n1__T1p0__J{jb}"][WIN]
            r, r_st, r_sy = ratio_with_unc(oo1, oo1_st, oo1_sy, pp1, pp1_st, pp1_sy)
            draw_step_band(ax0, edges_w, r, r_sy, col, alpha=0.17)
            ax0.errorbar(centers_w * x_jit, r, yerr=r_st, fmt=mk, color=col, ms=4.0, lw=1.0,
                         label=clbl if col_i == 0 else None, zorder=3)

        format_dr_axis(ax0, show_xlabel=False)
        ax0.set_ylim(0.86, 1.15)
        ax0.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
        if col_i == 0:
            ax0.set_ylabel(r"OO / ppRef ($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 1\;\mathrm{GeV}$)")

        ax1 = axes[1, col_i]
        cp2 = npz[f"q_fix__OO__C50-90__n2__T1p0__J{jb}"][WIN]
        cp2_st = npz[f"q_fix_stat__OO__C50-90__n2__T1p0__J{jb}"][WIN]
        cp2_sy = npz[f"q_fix_syst__OO__C50-90__n2__T1p0__J{jb}"][WIN]

        c02 = npz[f"q_fix__OO__C0-30__n2__T1p0__J{jb}"][WIN]
        c02_st = npz[f"q_fix_stat__OO__C0-30__n2__T1p0__J{jb}"][WIN]
        c02_sy = npz[f"q_fix_syst__OO__C0-30__n2__T1p0__J{jb}"][WIN]

        cm2 = npz[f"q_fix__OO__C30-50__n2__T1p0__J{jb}"][WIN]
        cm2_st = npz[f"q_fix_stat__OO__C30-50__n2__T1p0__J{jb}"][WIN]
        cm2_sy = npz[f"q_fix_syst__OO__C30-50__n2__T1p0__J{jb}"][WIN]

        rcp0, rcp0_st, rcp0_sy = ratio_with_unc(c02, c02_st, c02_sy, cp2, cp2_st, cp2_sy)
        rcpm, rcpm_st, rcpm_sy = ratio_with_unc(cm2, cm2_st, cm2_sy, cp2, cp2_st, cp2_sy)

        o_old2 = npz[f"q_old__OO__C0-30__n2__T1p0__J{jb}"][WIN]
        p_old2 = npz[f"q_old__OO__C50-90__n2__T1p0__J{jb}"][WIN]
        ax1.plot(centers_w, o_old2 / p_old2, color="#7f7f7f", ls="--", lw=1.25,
                 label=r"Old $R_{\mathrm{CP}}^{\mathrm{EEC}}$ 0–30%/50–90% ($n=2$)" if col_i == 0 else None, zorder=2)

        draw_step_band(ax1, edges_w, rcpm, rcpm_sy, "#6a51a3", alpha=0.16)
        ax1.errorbar(centers_w * 0.99, rcpm, yerr=rcpm_st, fmt="s", color="#6a51a3", ms=3.9, lw=0.95,
                     label=r"Fixed $R_{\mathrm{CP}}^{\mathrm{EEC}}$ 30–50%/50–90% ($n=2$)" if col_i == 0 else None, zorder=3)

        draw_step_band(ax1, edges_w, rcp0, rcp0_sy, "#0b4f8a", alpha=0.22)
        ax1.errorbar(centers_w * 1.01, rcp0, yerr=rcp0_st, fmt="o", color="#0b4f8a", ms=4.1, lw=1.05,
                     label=r"Fixed $R_{\mathrm{CP}}^{\mathrm{EEC}}$ 0–30%/50–90% ($n=2$)" if col_i == 0 else None, zorder=4)

        format_dr_axis(ax1, show_xlabel=True)
        ax1.set_ylim(0.80, 1.24)
        if col_i == 0:
            ax1.set_ylabel(r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ ($n=2,\; p_{\mathrm{T}}^{\mathrm{trk}} > 1\;\mathrm{GeV}$)")

    h0, l0 = axes[0, 0].get_legend_handles_labels()
    h1, l1 = axes[1, 0].get_legend_handles_labels()
    fig.suptitle(
        "Centrality Hierarchy ($n=1$ OO/ppRef) and Quadratic Energy-Weight Correlators ($n=2$ $R_{\\mathrm{CP}}^{\\mathrm{EEC}}$)",
        fontsize=12.6, fontweight="bold", y=0.975
    )
    fig.legend(h0 + h1, l0 + l1, loc="upper center", ncol=6, bbox_to_anchor=(0.51, 0.935), fontsize=8.7)
    save_and_stage(fig, fig_dir, stage_dir, "Fig3_AllCentralities_Physics_Summary_n1_n2.png")


def make_fig4_validation_suite(npz: dict, summary: dict, fig_dir: Path, stage_dir: Path | None) -> None:
    edges = npz["dr_edges"]
    edges_w = edges[WIN.start:WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])

    fig, axes = plt.subplots(3, 5, figsize=(18.5, 10.9), sharex=True)
    fig.subplots_adjust(wspace=0.14, hspace=0.18, top=0.845, bottom=0.070, left=0.058, right=0.99)

    for col_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
        ax0 = axes[0, col_i]
        rf_old_c0 = npz[f"refold_ratio_old__OO__C0-30__n1__T2p0__J{jb}"][WIN]
        rf_fix_c0 = npz[f"refold_ratio_fix__OO__C0-30__n1__T2p0__J{jb}"][WIN]
        rf_fix_cp = npz[f"refold_ratio_fix__OO__C50-90__n1__T2p0__J{jb}"][WIN]
        rf_fix_pp = npz[f"refold_ratio_fix__pp__C-1-100__n1__T2p0__J{jb}"][WIN]

        ax0.axhspan(0.99, 1.01, color="#888888", alpha=0.14, zorder=0)
        ax0.plot(centers_w, rf_old_c0, color="#d62728", ls="--", lw=1.5,
                 label="Old OO 0–30% Refold / Raw" if col_i == 0 else None)
        ax0.plot(centers_w, rf_fix_c0, color="#0b4f8a", lw=1.6,
                 label="Fixed OO 0–30% Refold / Meas" if col_i == 0 else None)
        ax0.plot(centers_w, rf_fix_cp, color="#2b8cbe", lw=1.35, ls="-.",
                 label="Fixed OO 50–90% Refold / Meas" if col_i == 0 else None)
        ax0.plot(centers_w, rf_fix_pp, color="#2ca02c", lw=1.35, ls=":",
                 label="Fixed ppRef Refold / Meas" if col_i == 0 else None)

        qa_c0 = summary["refolding_qa"]["OO_C0-30_n1_T2p0"][f"J{jb}"]
        ax0.text(
            0.04, 0.72,
            f"OO 0–30%:\nRMS: {qa_c0['fixed_rms_pct']:.2f}% (old {qa_c0['old_rms_pct']:.2f}%)\n"
            f"$\\chi^2_{{\\mathrm{{corr}}}}/\\mathrm{{ndf}}_{{\\mathrm{{eff}}}}$: {qa_c0['fixed_correlated_data_plus_mc_chi2_ndf']:.2f}",
            transform=ax0.transAxes, fontsize=8.0,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#cccccc", alpha=0.88),
        )
        format_dr_axis(ax0, show_xlabel=False)
        ax0.set_ylim(0.95, 1.05)
        ax0.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold", pad=8)
        if col_i == 0:
            ax0.set_ylabel("Refolded / Measured")

        ax1 = axes[1, col_i]
        r_ab_oo = npz[f"split_closure_AB__OO__C0-30__n1__T2p0__J{jb}"][WIN]
        e_oo = npz[f"split_closure_err__OO__C0-30__n1__T2p0__J{jb}"][WIN]
        r_ba_oo = npz[f"split_closure_BA__OO__C0-30__n1__T2p0__J{jb}"][WIN]
        r_ab_pp = npz[f"split_closure_AB__pp__C-1-100__n1__T2p0__J{jb}"][WIN]
        e_pp = npz[f"split_closure_err__pp__C-1-100__n1__T2p0__J{jb}"][WIN]

        ax1.errorbar(centers_w * 0.985, r_ab_oo, yerr=e_oo, fmt="o", color="#0b4f8a", ms=3.8, lw=0.95,
                     label="Marginal Split A→B (OO 0–30%)" if col_i == 0 else None)
        ax1.errorbar(centers_w * 1.00, r_ba_oo, yerr=e_oo, fmt="s", mfc="white", mec="#e6550d", ecolor="#e6550d", ms=3.8, lw=0.95,
                     label="Marginal Split B→A (OO 0–30%)" if col_i == 0 else None)
        ax1.errorbar(centers_w * 1.015, r_ab_pp, yerr=e_pp, fmt="^", color="#2ca02c", ms=3.8, lw=0.95,
                     label="Marginal Split A→B (ppRef)" if col_i == 0 else None)

        rms_sc = summary["split_closure_halfA_halfB_n1"]["OO_C0-30_T2p0"][f"J{jb}_rms_pct"]
        ax1.axhspan(0.99, 1.01, color="#888888", alpha=0.14, zorder=0)
        ax1.text(0.04, 0.86, f"OO 0–30% quad RMS = {rms_sc:.2f}%", transform=ax1.transAxes, fontsize=8.3)
        format_dr_axis(ax1, show_xlabel=False)
        ax1.set_ylim(0.95, 1.05)
        if col_i == 0:
            ax1.set_ylabel("Marginal Split Unf / Truth")

        ax2 = axes[2, col_i]
        q_nom = npz[f"q_fix__OO__C0-30__n1__T2p0__J{jb}"][WIN]
        q_n3 = npz[f"q_fix_N3__OO__C0-30__n1__T2p0__J{jb}"][WIN]
        q_n4 = npz[f"q_fix_N4__OO__C0-30__n1__T2p0__J{jb}"][WIN]
        q_n6 = npz[f"q_fix_N6__OO__C0-30__n1__T2p0__J{jb}"][WIN]
        q_n8 = npz[f"q_fix_N8__OO__C0-30__n1__T2p0__J{jb}"][WIN]
        q_py = npz[f"q_fix_pythiaPrior__OO__C0-30__n1__T2p0__J{jb}"][WIN]
        q_t1d = npz[f"q_fix_truth1dPrior__OO__C0-30__n1__T2p0__J{jb}"][WIN]

        ax2.axhspan(0.99, 1.01, color="#888888", alpha=0.14, zorder=0)
        ax2.plot(centers_w, q_n3 / q_nom, color="#6baed6", ls=":", lw=1.3, label=r"$N_{\mathrm{iter}}=3 / N=5$" if col_i == 0 else None)
        ax2.plot(centers_w, q_n4 / q_nom, color="#08519c", ls="-", lw=1.4, label=r"$N_{\mathrm{iter}}=4 / N=5$" if col_i == 0 else None)
        ax2.plot(centers_w, q_n6 / q_nom, color="#fd8d3c", ls="-", lw=1.4, label=r"$N_{\mathrm{iter}}=6 / N=5$" if col_i == 0 else None)
        ax2.plot(centers_w, q_n8 / q_nom, color="#a63603", ls=":", lw=1.3, label=r"$N_{\mathrm{iter}}=8 / N=5$" if col_i == 0 else None)
        ax2.plot(centers_w, q_py / q_nom, color="#756bb1", ls="--", lw=1.5, label="Unweighted Pythia Prior / Nom" if col_i == 0 else None)
        ax2.plot(centers_w, q_t1d / q_nom, color="#2ca02c", ls="-.", lw=1.5, label="1D-Unfolded Data Truth Prior / Nom" if col_i == 0 else None)

        format_dr_axis(ax2, show_xlabel=True)
        ax2.set_ylim(0.95, 1.05)
        if col_i == 0:
            ax2.set_ylabel("Variation / Nominal (OO 0–30%)")

    h0, l0 = axes[0, 0].get_legend_handles_labels()
    h1, l1 = axes[1, 0].get_legend_handles_labels()
    h2, l2 = axes[2, 0].get_legend_handles_labels()
    fig.suptitle(
        "Technical Unfolding Diagnostics ($n=1,\\; p_{\\mathrm{T}}^{\\mathrm{trk}} > 2\\;\\mathrm{GeV}$): Correlated Refolding, Response-Marginal Split, and Prior/Iteration Scans",
        fontsize=12.4, fontweight="bold", y=0.982
    )
    fig.legend(h0 + h1, l0 + l1, loc="upper center", ncol=7, bbox_to_anchor=(0.51, 0.948), fontsize=8.5)
    fig.legend(h2, l2, loc="upper center", ncol=6, bbox_to_anchor=(0.51, 0.912), fontsize=8.5)
    save_and_stage(fig, fig_dir, stage_dir, "Fig4_Unfolding_Validation_Refolding_SplitClosure_Stability.png")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=Path, default=DEFAULT_REPO, help="Workspace root containing projected/ cache")
    p.add_argument("--stage-dir", type=Path, default=None, help="Optional directory to stage copies of generated PNGs")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    repo = args.repo.resolve()
    cache_dir = repo / "projected" / "unfolded_DATA_methodology_fixed"
    fig_dir = repo / "figures" / "methodology_fixed_verification"

    setup_style()
    npz = dict(np.load(str(cache_dir / "methodology_fixed_bundle.npz")))
    summary = json.loads((cache_dir / "methodology_fixed_summary.json").read_text())
    theory = load_literature_theory(repo)

    make_fig1_before_vs_after(npz, theory, fig_dir, args.stage_dir)
    make_fig2_trackpt_scan(npz, theory, fig_dir, args.stage_dir)
    make_fig3_centrality_n1_n2(npz, fig_dir, args.stage_dir)
    make_fig4_validation_suite(npz, summary, fig_dir, args.stage_dir)
    print("[suite] ALL 4 VERIFICATION FIGURES COMPLETE", flush=True)


if __name__ == "__main__":
    main()
