#!/usr/bin/env python3
"""Generate Fig7_Literature_Theory_and_PbPb_Comparison.png comparing Run-3 OO/ppRef & R_CP
results (Pre-Subtracted Signal vs. Old Run-3 vs. Jussi's Repo) directly against published
and preprint theoretical predictions from the literature and CMS Run-2 PbPb/pp data:

  1. MIT Hybrid Strong/Weak Coupling Model (Kudinoor, Lin, Pablos, Rajagopal, arXiv:2603.23596):
     O+O / pp at sqrt(s_NN) = 5.36 TeV, anti-k_T R = 0.4 WTA, |eta_jet| < 1.6,
     40 < p_T,jet < 80 GeV, unit-normalized on [0.008, 0.4], for p_T,trk > 0.5 GeV and > 2.0 GeV
     (With Moliere + Wake, No Moliere + Wake, and No Moliere + No Wake).
  2. LANL SCET_G In-Medium RG Scale Evolution (Ke, Mecaj, Vitev, JHEP 04 (2026) 155
     [arXiv:2512.11952] & arXiv:2612.00207):
     O+O / pp at sqrt(s_NN) = 5.36 TeV, R = 0.4, 0-5%, 20-30%, and R_CP (0-30% / 70-80%),
     p_T,jet = 100 and 200 GeV.
  3. CoLBT-hydro (Yang, Chen, Li, Wang, Phys. Rev. C 2026 [arXiv:2605.28788]) and
     pQCD BDMPS/GLV (Andres, Dominguez, Holguin, Marquet, Moult, k = 0.3) alongside
     Published CMS Run-2 PbPb / pp (CMS-HIN-23-004, Phys. Lett. B 866 (2025) 139556
     [arXiv:2503.19993], 5.02 TeV, 120-140 GeV, 30-50% & 0-10%).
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

from makeJussiRepoComparisonPlot import eval_post_unfold_jussi, ratio_with_unc, draw_step_band

DEFAULT_REPO = Path(__file__).resolve().parent.parent
WIN = slice(4, 27)


def setup_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 10.0,
        "axes.labelsize": 11.2,
        "axes.titlesize": 10.8,
        "axes.linewidth": 1.15,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.framealpha": 0.86,
        "legend.edgecolor": "#dddddd",
        "legend.fontsize": 8.2,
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


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=Path, default=DEFAULT_REPO, help="Workspace root containing projected/ caches")
    p.add_argument("--stage-dir", type=Path, default=None, help="Optional directory to stage output PNG")
    return p.parse_args()


def load_theory(repo: Path) -> dict:
    for cand in [
        Path(__file__).resolve().parent / "literatureTheoryPredictions.json",
        repo / "plotting" / "literatureTheoryPredictions.json",
    ]:
        if cand.exists():
            return json.loads(cand.read_text())
    raise FileNotFoundError("Could not locate plotting/literatureTheoryPredictions.json")


def get_ratios(old_npz, old_sum, fix_npz, obs_kind: str, t_tag: str, jb: int):
    if obs_kind == "OO_pp":
        o_old = fix_npz[f"q_old__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]
        o_old_e = fix_npz[f"q_old_err__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]
        d_old = fix_npz[f"q_old__pp__C-1-100__n1__{t_tag}__J{jb}"][WIN]
        d_old_e = fix_npz[f"q_old_err__pp__C-1-100__n1__{t_tag}__J{jb}"][WIN]
        r_old, r_old_st, _ = ratio_with_unc(o_old, o_old_e, None, d_old, d_old_e, None)

        o_jus, o_jus_e, _, _ = eval_post_unfold_jussi(old_npz, old_sum, "OO", "C0-30", 1, t_tag, jb, "pythiaPrior", 4, True, "k_lin")
        d_jus, d_jus_e, _, _ = eval_post_unfold_jussi(old_npz, old_sum, "pp", "C-1-100", 1, t_tag, jb, "pythiaPrior", 4, True, "k_lin")
        r_jus, r_jus_st, _ = ratio_with_unc(o_jus[WIN], o_jus_e[WIN], None, d_jus[WIN], d_jus_e[WIN], None)

        o_fix = fix_npz[f"q_fix__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]
        o_fix_st = fix_npz[f"q_fix_stat__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]
        o_fix_sy = fix_npz[f"q_fix_syst__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]
        d_fix = fix_npz[f"q_fix__pp__C-1-100__n1__{t_tag}__J{jb}"][WIN]
        d_fix_st = fix_npz[f"q_fix_stat__pp__C-1-100__n1__{t_tag}__J{jb}"][WIN]
        d_fix_sy = fix_npz[f"q_fix_syst__pp__C-1-100__n1__{t_tag}__J{jb}"][WIN]
        r_fix, r_fix_st, r_fix_sy = ratio_with_unc(o_fix, o_fix_st, o_fix_sy, d_fix, d_fix_st, d_fix_sy)
    else:
        o_old = fix_npz[f"q_old__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]
        o_old_e = fix_npz[f"q_old_err__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]
        d_old = fix_npz[f"q_old__OO__C50-90__n1__{t_tag}__J{jb}"][WIN]
        d_old_e = fix_npz[f"q_old_err__OO__C50-90__n1__{t_tag}__J{jb}"][WIN]
        r_old, r_old_st, _ = ratio_with_unc(o_old, o_old_e, None, d_old, d_old_e, None)

        o_jus, o_jus_e, _, _ = eval_post_unfold_jussi(old_npz, old_sum, "OO", "C0-30", 1, t_tag, jb, "pythiaPrior", 4, True, "k_lin")
        d_jus, d_jus_e, _, _ = eval_post_unfold_jussi(old_npz, old_sum, "OO", "C50-90", 1, t_tag, jb, "pythiaPrior", 4, True, "k_lin")
        r_jus, r_jus_st, _ = ratio_with_unc(o_jus[WIN], o_jus_e[WIN], None, d_jus[WIN], d_jus_e[WIN], None)

        o_fix = fix_npz[f"q_fix__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]
        o_fix_st = fix_npz[f"q_fix_stat__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]
        o_fix_sy = fix_npz[f"q_fix_syst__OO__C0-30__n1__{t_tag}__J{jb}"][WIN]
        d_fix = fix_npz[f"q_fix__OO__C50-90__n1__{t_tag}__J{jb}"][WIN]
        d_fix_st = fix_npz[f"q_fix_stat__OO__C50-90__n1__{t_tag}__J{jb}"][WIN]
        d_fix_sy = fix_npz[f"q_fix_syst__OO__C50-90__n1__{t_tag}__J{jb}"][WIN]
        r_fix, r_fix_st, r_fix_sy = ratio_with_unc(o_fix, o_fix_st, o_fix_sy, d_fix, d_fix_st, d_fix_sy)

    return (r_old, r_old_st), (r_jus, r_jus_st), (r_fix, r_fix_st, r_fix_sy)


def main() -> None:
    args = parse_args()
    repo = args.repo.resolve()
    old_dir = repo / "projected" / "unfolded_DATA"
    fix_dir = repo / "projected" / "unfolded_DATA_methodology_fixed"
    fig_dir = repo / "figures" / "methodology_fixed_verification"
    fig_dir.mkdir(parents=True, exist_ok=True)

    setup_style()
    old_npz = np.load(old_dir / "lowpt_data_unfolding_bundle.npz")
    old_sum = json.loads((old_dir / "lowpt_data_summary.json").read_text())
    fix_npz = np.load(fix_dir / "methodology_fixed_bundle.npz")
    theory = load_theory(repo)

    fix_sum_path = fix_dir / "methodology_fixed_summary.json"
    oo_mode = json.loads(fix_sum_path.read_text()).get("oo_response_mode", "") if fix_sum_path.exists() else ""
    is_native_oo = (oo_mode == "NATIVE_SUBEVENT0_MC")
    oo_stamp = (
        "Native OO Subevent=0 MC Response"
        if is_native_oo
        else "OO Signal-Response Surrogate (Pending Native Subevent=0 Condor MC)"
    )
    fix_prefix = "Pre-Sub Native Subevent=0" if is_native_oo else "Pre-Sub Surrogate"

    edges = fix_npz["dr_edges"]
    edges_w = edges[WIN.start:WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])

    fig, axes = plt.subplots(2, 3, figsize=(17.8, 9.0), sharex=True)
    fig.subplots_adjust(wspace=0.19, hspace=0.18, top=0.895, bottom=0.08, left=0.06, right=0.99)

    # --- Column 0: Soft Wake + Moliere Regime (40-60 & 60-80 GeV, p_T^trk > 0.5 GeV) ---
    hy05 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_0p5"]
    for row_i, (jb, jlbl) in enumerate([(4, "40–60 GeV"), (5, "60–80 GeV")]):
        ax = axes[row_i, 0]
        (r_old, r_old_st), (r_jus, r_jus_st), (r_fix, r_fix_st, r_fix_sy) = get_ratios(
            old_npz, old_sum, fix_npz, "OO_pp", "T0p5", jb
        )

        wm = hy05["with_moliere_with_wake"]
        wo = hy05["no_moliere_with_wake"]
        nn = hy05["no_moliere_no_wake"]
        ax.fill_between(nn["rl"], nn["ylo"], nn["yhi"], color="#888888", alpha=0.22,
                        label="Hybrid OO 0–100% MB/pp (40–80 GeV): E-loss only" if row_i == 0 else None, zorder=1.3)
        ax.fill_between(wo["rl"], wo["ylo"], wo["yhi"], color="#4c72b0", alpha=0.25,
                        label="Hybrid OO 0–100% MB/pp (40–80 GeV): Wake Only" if row_i == 0 else None, zorder=1.5)
        ax.plot(wo["rl"], wo["ymid"], color="#3b5b92", lw=1.25, ls="-.", zorder=1.6)
        ax.fill_between(wm["rl"], wm["ylo"], wm["yhi"], color="#2ca02c", alpha=0.24,
                        label="Hybrid OO 0–100% MB/pp (40–80, >0.5): Wake+Molière (Kudinoor et al.)" if row_i == 0 else None, zorder=1.7)
        ax.plot(wm["rl"], wm["ymid"], color="#1b7837", lw=1.5, zorder=1.8)

        ax.errorbar(centers_w * 0.975, r_old, yerr=r_old_st, fmt="o", mfc="white", mec="#d62728",
                    ecolor="#d62728", ms=4.2, lw=0.95, alpha=0.88,
                    label="Old Run-3 OO 0–30%/ppRef (pp sub OFF, Sub=2)" if row_i == 0 else None, zorder=3)
        ax.errorbar(centers_w * 1.00, r_jus, yerr=r_jus_st, fmt="s", color="#ff7f0e", ms=4.1, lw=1.0, alpha=0.92,
                    label="Run-2 POST Recipe OO 0–30%/ppRef (Sub=2)" if row_i == 0 else None, zorder=4)
        draw_step_band(ax, edges_w, r_fix, r_fix_sy, "#1f77b4", alpha=0.24)
        ax.errorbar(centers_w * 1.025, r_fix, yerr=r_fix_st, fmt="o", color="#0b4f8a", ms=4.5, lw=1.2,
                    label=f"{fix_prefix}: OO 0–30%/ppRef" if row_i == 0 else None, zorder=5)

        format_dr_axis(ax, show_xlabel=(row_i == 1))
        ax.set_ylim(0.86, 1.23 if row_i == 0 else 1.18)
        ax.set_ylabel(r"OO 0–30% / ppRef ($n=1,\; >0.5$ GeV)")
        ax.set_title(
            rf"({chr(97 + row_i*3)}) Soft Wake + Quasiparticles: Data $[{jlbl.replace(' GeV', '')}]$ GeV vs. MB $40\text{{–}}80$ GeV ($>0.5$ GeV)",
            fontweight="bold", fontsize=9.8
        )
        if row_i == 0:
            ax.legend(loc="upper center", ncol=1, fontsize=6.45, handlelength=1.45)

    # --- Column 1: Wake-Groomed Quasiparticle Regime (40-60 & 60-80 GeV, p_T^trk > 2.0 GeV) ---
    hy20 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_2p0"]
    for row_i, (jb, jlbl) in enumerate([(4, "40–60 GeV"), (5, "60–80 GeV")]):
        ax = axes[row_i, 1]
        (r_old, r_old_st), (r_jus, r_jus_st), (r_fix_pp, r_fix_pp_st, r_fix_pp_sy) = get_ratios(
            old_npz, old_sum, fix_npz, "OO_pp", "T2p0", jb
        )
        _, _, (r_fix_cp, r_fix_cp_st, r_fix_cp_sy) = get_ratios(
            old_npz, old_sum, fix_npz, "R_CP", "T2p0", jb
        )

        wm2 = hy20["with_moliere_with_wake"]
        wo2 = hy20["no_moliere_with_wake"]
        ax.fill_between(wo2["rl"], wo2["ylo"], wo2["yhi"], color="#4c72b0", alpha=0.25,
                        label="Hybrid OO 0–100% MB/pp (40–80, >2 GeV): Wake Only" if row_i == 0 else None, zorder=1.5)
        ax.plot(wo2["rl"], wo2["ymid"], color="#3b5b92", lw=1.3, ls="-.", zorder=1.6)
        ax.fill_between(wm2["rl"], wm2["ylo"], wm2["yhi"], color="#2ca02c", alpha=0.25,
                        label="Hybrid OO 0–100% MB/pp (40–80, >2 GeV): Wake+Molière" if row_i == 0 else None, zorder=1.7)
        ax.plot(wm2["rl"], wm2["ymid"], color="#1b7837", lw=1.5, zorder=1.8)

        ax.errorbar(centers_w * 0.975, r_old, yerr=r_old_st, fmt="o", mfc="white", mec="#d62728",
                    ecolor="#d62728", ms=4.1, lw=0.95, alpha=0.88,
                    label="Old Run-3 OO 0–30%/ppRef" if row_i == 0 else None, zorder=3)
        ax.errorbar(centers_w * 0.995, r_jus, yerr=r_jus_st, fmt="s", color="#ff7f0e", ms=4.0, lw=1.0, alpha=0.92,
                    label="Run-2 POST Recipe OO 0–30%/ppRef" if row_i == 0 else None, zorder=4)
        draw_step_band(ax, edges_w, r_fix_pp, r_fix_pp_sy, "#1f77b4", alpha=0.20)
        ax.errorbar(centers_w * 1.015, r_fix_pp, yerr=r_fix_pp_st, fmt="o", color="#0b4f8a", ms=4.3, lw=1.15,
                    label=f"{fix_prefix} OO 0–30%/ppRef" if row_i == 0 else None, zorder=5)
        ax.errorbar(centers_w * 1.03, r_fix_cp, yerr=r_fix_cp_st, fmt="^", color="#7a0177", ms=4.3, lw=1.1,
                    label=r"Data Ref.: Pre-Sub $R_{\mathrm{CP}}^{\mathrm{EEC}}$ (0–30%/50–90%)" if row_i == 0 else None, zorder=6)

        format_dr_axis(ax, show_xlabel=(row_i == 1))
        ax.set_ylim(0.86, 1.24 if row_i == 0 else 1.19)
        ax.set_ylabel(r"Ratio ($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 2$ GeV)")
        ax.set_title(
            rf"({chr(98 + row_i*3)}) Wake-Groomed: Data $[{jlbl.replace(' GeV', '')}]$ GeV vs. MB $40\text{{–}}80$ GeV ($>2.0$ GeV)",
            fontweight="bold", fontsize=9.8
        )
        if row_i == 0:
            ax.legend(loc="upper center", ncol=1, fontsize=6.45, handlelength=1.45)

    # --- Column 2: High-pT Perturbative & Qualitative System-Size Ordering (OO 100-200 GeV vs. CMS Run-2 PbPb & SCET_G / CoLBT) ---
    ax_c0 = axes[0, 2]
    _, (r_jus_hi1, _), (r_fix_hi1, r_fix_hi1_st, r_fix_hi1_sy) = get_ratios(
        old_npz, old_sum, fix_npz, "OO_pp", "T1p0", 7
    )
    sc05 = theory["SCETG_OO_5p36TeV_R04"]["centralities"]["0_5"]["pt100GeV"]
    sc20 = theory["SCETG_OO_5p36TeV_R04"]["centralities"]["20_30"]["pt100GeV"]
    colbt1 = theory["CoLBT_hydro_PbPb_5p02TeV_R04_120_140GeV"]["curves"]["trk_gt_1p0"]
    holg = theory["Holguin_pQCD_PbPb_5p02TeV_R04"]["curves"]["pt120_140GeV"]
    pb30_1 = theory["CMS_HIN_23_004_PbPb_5p02TeV_120_140GeV"]["trk_gt_1p0"]["30_50"]
    pb00_1 = theory["CMS_HIN_23_004_PbPb_5p02TeV_120_140GeV"]["trk_gt_1p0"]["0_10"]

    ax_c0.fill_between(colbt1["rl"], colbt1["ylo"], colbt1["yhi"], color="#6baed6", alpha=0.22,
                       label="CoLBT PbPb 0–10%/pp (120–140, >1 GeV; Yang et al.)", zorder=1.2)
    ax_c0.plot(holg["rl"], holg["y"], color="#dd3497", lw=1.35, ls="--",
               label="pQCD k=0.3 PbPb 0–10%/pp (120–140; Andres et al.)", zorder=1.6)
    ax_c0.plot(pb00_1["rl"], pb00_1["y"], "s", mfc="none", mec="#8856a7", ms=3.9, mew=1.0, alpha=0.85,
               label="CMS PbPb 0–10%/pp (120–140, >1 GeV; PLB 866)", zorder=2.2)
    ax_c0.plot(pb30_1["rl"], pb30_1["y"], "D", mfc="none", mec="#c51b8a", ms=4.2, mew=1.15, alpha=0.92,
               label="CMS PbPb 30–50%/pp (120–140, >1 GeV; PLB 866)", zorder=2.4)
    ax_c0.fill_between(sc05["rl"], sc05["ylo"], sc05["yhi"], color="#009e73", alpha=0.22,
                       label=r"$\mathrm{SCET}_{\mathrm{G}}$ OO 0–5%/pp (100 GeV, incl.; Ke et al.)", zorder=1.8)
    ax_c0.plot(sc20["rl"], sc20["ymid"], color="#006d2c", lw=1.3, ls="-.",
               label=r"$\mathrm{SCET}_{\mathrm{G}}$ OO 20–30%/pp (100 GeV, incl.; Ke et al.)", zorder=1.9)
    draw_step_band(ax_c0, edges_w, r_fix_hi1, r_fix_hi1_sy, "#1f77b4", alpha=0.26)
    ax_c0.errorbar(centers_w, r_fix_hi1, yerr=r_fix_hi1_st, fmt="o", color="#0b4f8a", ms=4.5, lw=1.2,
                   label=f"{fix_prefix} OO 0–30%/ppRef (100–200, >1 GeV)", zorder=5)
    ax_c0.plot(centers_w, r_jus_hi1, color="#ff7f0e", lw=1.2, ls=":",
               label="Run-2 POST Recipe OO 0–30%/ppRef", zorder=4)

    format_dr_axis(ax_c0, show_xlabel=False)
    ax_c0.set_ylim(0.76, 1.68)
    ax_c0.set_ylabel(r"AA / pp Ratio ($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 1$ GeV)")
    ax_c0.set_title(r"(c) Qualitative System-Size Ordering: OO vs. PbPb ($>1$ GeV)", fontweight="bold", fontsize=9.8)
    ax_c0.legend(loc="upper center", ncol=1, fontsize=6.2, handlelength=1.4)

    # Bottom-right: p_T^trk > 2.0 GeV
    ax_c1 = axes[1, 2]
    _, _, (r_fix_hi2_pp, r_fix_hi2_pp_st, r_fix_hi2_pp_sy) = get_ratios(
        old_npz, old_sum, fix_npz, "OO_pp", "T2p0", 7
    )
    _, _, (r_fix_hi2_cp, r_fix_hi2_cp_st, r_fix_hi2_cp_sy) = get_ratios(
        old_npz, old_sum, fix_npz, "R_CP", "T2p0", 7
    )
    sc_rcp100 = theory["SCETG_OO_5p36TeV_R04"]["centralities"]["R_CP_0_30_over_70_80"]["pt100GeV"]
    sc_rcp200 = theory["SCETG_OO_5p36TeV_R04"]["centralities"]["R_CP_0_30_over_70_80"]["pt200GeV"]
    colbt2 = theory["CoLBT_hydro_PbPb_5p02TeV_R04_120_140GeV"]["curves"]["trk_gt_2p0"]
    pb30_2 = theory["CMS_HIN_23_004_PbPb_5p02TeV_120_140GeV"]["trk_gt_2p0"]["30_50"]

    ax_c1.fill_between(colbt2["rl"], colbt2["ylo"], colbt2["yhi"], color="#6baed6", alpha=0.20,
                       label="CoLBT PbPb 0–10%/pp (120–140, >2 GeV)", zorder=1.2)
    ax_c1.plot(pb30_2["rl"], pb30_2["y"], "D", mfc="none", mec="#c51b8a", ms=4.2, mew=1.15, alpha=0.92,
               label="CMS PbPb 30–50%/pp (120–140, >2 GeV)", zorder=2.4)
    ax_c1.fill_between(sc_rcp100["rl"], sc_rcp100["ylo"], sc_rcp100["yhi"], color="#009e73", alpha=0.22,
                       label=r"$\mathrm{SCET}_{\mathrm{G}}$ OO $R_{\mathrm{CP}}$ 0–30%/70–80% (100 GeV, incl.)", zorder=1.8)
    ax_c1.plot(sc_rcp200["rl"], sc_rcp200["ymid"], color="#006d2c", lw=1.35, ls="-.",
               label=r"$\mathrm{SCET}_{\mathrm{G}}$ OO $R_{\mathrm{CP}}$ 0–30%/70–80% (200 GeV, incl.)", zorder=1.9)
    draw_step_band(ax_c1, edges_w, r_fix_hi2_pp, r_fix_hi2_pp_sy, "#1f77b4", alpha=0.22)
    ax_c1.errorbar(centers_w * 0.985, r_fix_hi2_pp, yerr=r_fix_hi2_pp_st, fmt="o", color="#0b4f8a", ms=4.3, lw=1.15,
                   label=f"{fix_prefix} OO 0–30%/ppRef (100–200, >2 GeV)", zorder=5)
    ax_c1.errorbar(centers_w * 1.02, r_fix_hi2_cp, yerr=r_fix_hi2_cp_st, fmt="^", color="#7a0177", ms=4.3, lw=1.15,
                   label=rf"{fix_prefix} OO $R_{{\mathrm{{CP}}}}^{{\mathrm{{EEC}}}}$ 0–30%/50–90% (>2 GeV)", zorder=6)

    format_dr_axis(ax_c1, show_xlabel=True)
    ax_c1.set_ylim(0.76, 1.48)
    ax_c1.set_ylabel(r"Ratio ($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 2$ GeV)")
    ax_c1.set_title(r"(f) High-$p_{\mathrm{T}}$ Wake-Groomed ($100\text{–}200$ GeV, $>2$ GeV)", fontweight="bold", fontsize=9.8)
    ax_c1.legend(loc="upper center", ncol=1, fontsize=6.35, handlelength=1.4)

    fig.suptitle(
        f"CMS Run-3 OO & ppRef (5.36 TeV) vs. Literature Theory (Hybrid, $\\mathrm{{SCET}}_{{\\mathrm{{G}}}}$, CoLBT, pQCD) & PbPb [{oo_stamp}]",
        fontsize=11.5, fontweight="bold", y=0.974
    )

    out_png = fig_dir / "Fig7_Literature_Theory_and_PbPb_Comparison.png"
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)
    if args.stage_dir is not None and args.stage_dir.exists():
        shutil.copy2(out_png, args.stage_dir / out_png.name)
    print(f"[theory-comp] Saved {out_png}", flush=True)


if __name__ == "__main__":
    main()
