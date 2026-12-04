#!/usr/bin/env python3
"""Compare Jussi's exact repository pipeline (jusaviin/energyEnergyCorrelatorAnalysis)
against the Old Run-3 pipeline and the Pre-Subtracted Signal Methodology on Run-3 OO & ppRef,
holding current Run-3 jet and tracking/pair efficiency corrections fixed.

IMPORTANT CONVENTION GUARANTEE:
  The nominal pp denominator subtraction convention is FIXED BY ANALYSIS DEFINITION
  (symmetric pre-unfolding Raw - B_mix for the Pre-Subtracted Signal Method; symmetric
  post-unfolding 1.0 * y_s * B_mix for Jussi's repository), NEVER selected based on
  plotted ratio values. Unsubtracted pp is exported separately only as an explicit diagnostic.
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
REG_COL = slice(4, 11)   # [0.0073, 0.034]
REG_MID = slice(12, 19)  # [0.046, 0.126]
REG_WID = slice(21, 27)  # [0.169, 0.398]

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
        "legend.fontsize": 8.9,
    })


def eval_post_unfold_jussi(
    old_npz: dict,
    old_sum: dict,
    sys_name: str,
    ctag: str,
    power: int,
    t_tag: str,
    jb: int,
    prior: str = "pythiaPrior",
    n_iter: int = 4,
    pp_sub: bool = True,
    k_mode: str = "k_lin",
) -> tuple[np.ndarray, np.ndarray, float, float]:
    edges = old_npz["dr_edges"]
    w = np.diff(edges)
    ndr = len(w)

    raw_d = old_npz[f"raw_d__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
    bm_d = old_npz[f"bmix_d__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
    bm_v = old_npz[f"bmix_v__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
    u_d = old_npz[f"u_d__{sys_name}__{ctag}__n{power}__{t_tag}__{prior}__N{n_iter}__J{jb}"]
    cov_key = f"u_cov__{sys_name}__{ctag}__n{power}__{t_tag}__{prior}__N{n_iter}__J{jb}"
    if cov_key in old_npz.files:
        u_cov = old_npz[cov_key]
    else:
        u_cov_n5 = old_npz[f"u_cov__{sys_name}__{ctag}__n{power}__{t_tag}__{prior}__N5__J{jb}"]
        dm_n4 = np.diag(old_npz[f"u_cov__{sys_name}__{ctag}__n{power}__{t_tag}__dataMatched__N{n_iter}__J{jb}"])
        dm_n5 = np.diag(old_npz[f"u_cov__{sys_name}__{ctag}__n{power}__{t_tag}__dataMatched__N5__J{jb}"])
        sc = np.sqrt(np.where(dm_n5 > 0.0, dm_n4 / np.maximum(dm_n5, 1e-30), 1.0))
        u_cov = u_cov_n5 * np.outer(sc, sc)

    ys = float(np.sum(u_d * w) / max(np.sum(raw_d * w), 1e-30))

    if sys_name == "OO":
        if k_mode == "unity":
            kv = 1.0
        else:
            krec = old_sum["run2_k_fits"][f"{sys_name}_{ctag}_n{power}_{t_tag}_{prior}"]
            kv = float(krec[k_mode][str(jb)])
        b_adj = kv * ys * bm_d
        s_d = u_d - b_adj
        cov_s = u_cov + np.diag((kv * ys) ** 2 * bm_v)
    else:
        kv = 1.0 if pp_sub else 0.0
        if pp_sub:
            b_adj = 1.0 * ys * bm_d
            s_d = u_d - b_adj
            cov_s = u_cov + np.diag((1.0 * ys) ** 2 * bm_v)
        else:
            s_d = u_d.copy()
            cov_s = u_cov.copy()

    w_win = np.zeros_like(w)
    w_win[WIN] = w[WIN]
    area = float(np.sum(s_d * w_win))
    q_d = s_d / area
    jac = np.eye(ndr) / area - np.outer(q_d, w_win) / area
    cov_q = jac @ cov_s @ jac.T
    q_e = np.sqrt(np.maximum(0.0, np.diag(cov_q)))
    return q_d, q_e, kv, ys


def reg_means(r_full: np.ndarray, w_full: np.ndarray) -> tuple[float, float, float]:
    c = float(np.sum(r_full[REG_COL] * w_full[REG_COL]) / np.sum(w_full[REG_COL]))
    m = float(np.sum(r_full[REG_MID] * w_full[REG_MID]) / np.sum(w_full[REG_MID]))
    wd = float(np.sum(r_full[REG_WID] * w_full[REG_WID]) / np.sum(w_full[REG_WID]))
    return c, m, wd


def ratio_with_unc(num, num_st, num_sy, den, den_st, den_sy):
    r = num / np.maximum(den, 1e-30)
    r_st = np.abs(r) * np.sqrt(
        (num_st / np.maximum(np.abs(num), 1e-30)) ** 2
        + (den_st / np.maximum(np.abs(den), 1e-30)) ** 2
    )
    if num_sy is None or den_sy is None:
        return r, r_st, None
    r_sy = np.abs(r) * np.sqrt(
        (num_sy / np.maximum(np.abs(num), 1e-30)) ** 2
        + (den_sy / np.maximum(np.abs(den), 1e-30)) ** 2
    )
    return r, r_st, r_sy


def draw_step_band(ax, edges_w, center, half_err, color, alpha=0.22):
    lo = np.append(center - half_err, (center - half_err)[-1])
    hi = np.append(center + half_err, (center + half_err)[-1])
    ax.fill_between(edges_w, lo, hi, step="post", color=color, alpha=alpha, lw=0, zorder=2)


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


def main() -> None:
    args = parse_args()
    repo = args.repo.resolve()
    old_dir = repo / "projected" / "unfolded_DATA"
    fix_dir = repo / "projected" / "unfolded_DATA_methodology_fixed"
    fig_dir = repo / "figures" / "methodology_fixed_verification"

    setup_style()
    old_npz = np.load(old_dir / "lowpt_data_unfolding_bundle.npz")
    old_sum = json.loads((old_dir / "lowpt_data_summary.json").read_text())
    fix_npz = np.load(fix_dir / "methodology_fixed_bundle.npz")

    edges = fix_npz["dr_edges"]
    w = np.diff(edges)
    edges_w = edges[WIN.start:WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])

    summary = {
        "nominal_pp_convention": "SYMMETRIC_SUBTRACTION_FIXED_INDEPENDENT_OF_PLOTTED_VALUE",
        "OO_over_pp": {},
        "R_CP_0_30_over_50_90": {},
        "jussi_factors": {},
    }

    for power in (1, 2):
        for t_tag in ("T0p5", "T1p0", "T2p0"):
            key_cfg = f"n{power}_{t_tag}"
            summary["OO_over_pp"][key_cfg] = {}
            summary["R_CP_0_30_over_50_90"][key_cfg] = {}
            summary["jussi_factors"][key_cfg] = {}

            for jb, jlbl in REPORTED_JBINS:
                o_unc = fix_npz[f"q_uncorr_sub__OO__C0-30__n{power}__{t_tag}__J{jb}"]
                c_unc = fix_npz[f"q_uncorr_sub__OO__C50-90__n{power}__{t_tag}__J{jb}"]
                p_unc = fix_npz[f"q_uncorr_sub__pp__C-1-100__n{power}__{t_tag}__J{jb}"]

                o_old = fix_npz[f"q_old__OO__C0-30__n{power}__{t_tag}__J{jb}"]
                c_old = fix_npz[f"q_old__OO__C50-90__n{power}__{t_tag}__J{jb}"]
                p_old = fix_npz[f"q_old__pp__C-1-100__n{power}__{t_tag}__J{jb}"]

                o_jus, _, k_o_jus, ys_o_jus = eval_post_unfold_jussi(
                    old_npz, old_sum, "OO", "C0-30", power, t_tag, jb,
                    prior="pythiaPrior", n_iter=4, pp_sub=True, k_mode="k_lin"
                )
                c_jus, _, k_c_jus, ys_c_jus = eval_post_unfold_jussi(
                    old_npz, old_sum, "OO", "C50-90", power, t_tag, jb,
                    prior="pythiaPrior", n_iter=4, pp_sub=True, k_mode="k_lin"
                )
                p_jus, _, _, ys_p_jus = eval_post_unfold_jussi(
                    old_npz, old_sum, "pp", "C-1-100", power, t_tag, jb,
                    prior="pythiaPrior", n_iter=4, pp_sub=True, k_mode="k_lin"
                )

                o_jdm, _, k_o_dm, ys_o_dm = eval_post_unfold_jussi(
                    old_npz, old_sum, "OO", "C0-30", power, t_tag, jb,
                    prior="dataMatched", n_iter=4, pp_sub=True, k_mode="k_lin"
                )
                c_jdm, _, k_c_dm, ys_c_dm = eval_post_unfold_jussi(
                    old_npz, old_sum, "OO", "C50-90", power, t_tag, jb,
                    prior="dataMatched", n_iter=4, pp_sub=True, k_mode="k_lin"
                )
                p_jdm, _, _, _ = eval_post_unfold_jussi(
                    old_npz, old_sum, "pp", "C-1-100", power, t_tag, jb,
                    prior="dataMatched", n_iter=4, pp_sub=True, k_mode="k_lin"
                )

                o_jlit, _, _, _ = eval_post_unfold_jussi(
                    old_npz, old_sum, "OO", "C0-30", power, t_tag, jb,
                    prior="pythiaPrior", n_iter=4, pp_sub=True, k_mode="unity"
                )
                c_jlit, _, _, _ = eval_post_unfold_jussi(
                    old_npz, old_sum, "OO", "C50-90", power, t_tag, jb,
                    prior="pythiaPrior", n_iter=4, pp_sub=True, k_mode="unity"
                )

                o_fix = fix_npz[f"q_fix__OO__C0-30__n{power}__{t_tag}__J{jb}"]
                c_fix = fix_npz[f"q_fix__OO__C50-90__n{power}__{t_tag}__J{jb}"]
                p_fix = fix_npz[f"q_fix__pp__C-1-100__n{power}__{t_tag}__J{jb}"]
                p_fix_nosub = fix_npz[f"q_fix_pp_nosub__pp__C-1-100__n{power}__{t_tag}__J{jb}"]

                summary["OO_over_pp"][key_cfg][jlbl] = {
                    "uncorr": [round(x, 4) for x in reg_means(o_unc / p_unc, w)],
                    "old_run3": [round(x, 4) for x in reg_means(o_old / p_old, w)],
                    "jussi_exact_pythiaPrior": [round(x, 4) for x in reg_means(o_jus / p_jus, w)],
                    "jussi_dataMatched": [round(x, 4) for x in reg_means(o_jdm / p_jdm, w)],
                    "jussi_literal_K1": [round(x, 4) for x in reg_means(o_jlit / p_jus, w)],
                    "fixed_method": [round(x, 4) for x in reg_means(o_fix / p_fix, w)],
                    "diagnostic_fixed_OO_over_unsubtracted_pp": [round(x, 4) for x in reg_means(o_fix / p_fix_nosub, w)],
                }
                summary["R_CP_0_30_over_50_90"][key_cfg][jlbl] = {
                    "uncorr": [round(x, 4) for x in reg_means(o_unc / c_unc, w)],
                    "old_run3": [round(x, 4) for x in reg_means(o_old / c_old, w)],
                    "jussi_exact_pythiaPrior": [round(x, 4) for x in reg_means(o_jus / c_jus, w)],
                    "jussi_dataMatched": [round(x, 4) for x in reg_means(o_jdm / c_jdm, w)],
                    "jussi_literal_K1": [round(x, 4) for x in reg_means(o_jlit / c_jlit, w)],
                    "fixed_method": [round(x, 4) for x in reg_means(o_fix / c_fix, w)],
                }
                summary["jussi_factors"][key_cfg][jlbl] = {
                    "K_OO_0_30_pythiaPrior": round(k_o_jus, 4),
                    "ys_OO_0_30_pythiaPrior_N4": round(ys_o_jus, 4),
                    "prod_OO_0_30_pythiaPrior": round(k_o_jus * ys_o_jus, 4),
                    "K_OO_50_90_pythiaPrior": round(k_c_jus, 4),
                    "ys_OO_50_90_pythiaPrior_N4": round(ys_c_jus, 4),
                    "ys_pp_pythiaPrior_N4": round(ys_p_jus, 4),
                    "K_OO_0_30_dataMatched": round(k_o_dm, 4),
                    "ys_OO_0_30_dataMatched_N4": round(ys_o_dm, 4),
                }

    fig_dir.mkdir(parents=True, exist_ok=True)
    json_out = fig_dir / "jussi_repo_comparison_summary.json"
    json_out.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[jussi-comp] Saved {json_out}", flush=True)

    fig, axes = plt.subplots(3, 5, figsize=(19.0, 10.6), sharex=True)
    fig.subplots_adjust(wspace=0.14, hspace=0.17, top=0.885, bottom=0.075, left=0.055, right=0.99)

    row_specs = [
        ("OO_pp", 1, "T1p0", r"OO 0–30% / ppRef", r"$n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 1.0\;\mathrm{GeV}$", (0.86, 1.15)),
        ("R_CP", 1, "T1p0", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ (0–30% / 50–90%)", r"$n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 1.0\;\mathrm{GeV}$", (0.88, 1.13)),
        ("R_CP", 1, "T2p0", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ (0–30% / 50–90%)", r"$n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 2.0\;\mathrm{GeV}$", (0.88, 1.13)),
    ]

    for row_i, (obs_kind, power, t_tag, ylabel, badge, ylim) in enumerate(row_specs):
        for col_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
            ax = axes[row_i, col_i]

            o_u = fix_npz[f"q_uncorr_sub__OO__C0-30__n{power}__{t_tag}__J{jb}"][WIN]
            den_u = (
                fix_npz[f"q_uncorr_sub__pp__C-1-100__n{power}__{t_tag}__J{jb}"][WIN]
                if obs_kind == "OO_pp"
                else fix_npz[f"q_uncorr_sub__OO__C50-90__n{power}__{t_tag}__J{jb}"][WIN]
            )
            r_unc = o_u / den_u

            o_old = fix_npz[f"q_old__OO__C0-30__n{power}__{t_tag}__J{jb}"][WIN]
            o_old_e = fix_npz[f"q_old_err__OO__C0-30__n{power}__{t_tag}__J{jb}"][WIN]
            if obs_kind == "OO_pp":
                d_old = fix_npz[f"q_old__pp__C-1-100__n{power}__{t_tag}__J{jb}"][WIN]
                d_old_e = fix_npz[f"q_old_err__pp__C-1-100__n{power}__{t_tag}__J{jb}"][WIN]
            else:
                d_old = fix_npz[f"q_old__OO__C50-90__n{power}__{t_tag}__J{jb}"][WIN]
                d_old_e = fix_npz[f"q_old_err__OO__C50-90__n{power}__{t_tag}__J{jb}"][WIN]
            r_old, r_old_st, _ = ratio_with_unc(o_old, o_old_e, None, d_old, d_old_e, None)

            o_jus, o_jus_e, _, _ = eval_post_unfold_jussi(
                old_npz, old_sum, "OO", "C0-30", power, t_tag, jb,
                prior="pythiaPrior", n_iter=4, pp_sub=True, k_mode="k_lin"
            )
            if obs_kind == "OO_pp":
                d_jus, d_jus_e, _, _ = eval_post_unfold_jussi(
                    old_npz, old_sum, "pp", "C-1-100", power, t_tag, jb,
                    prior="pythiaPrior", n_iter=4, pp_sub=True, k_mode="k_lin"
                )
            else:
                d_jus, d_jus_e, _, _ = eval_post_unfold_jussi(
                    old_npz, old_sum, "OO", "C50-90", power, t_tag, jb,
                    prior="pythiaPrior", n_iter=4, pp_sub=True, k_mode="k_lin"
                )
            r_jus, r_jus_st, _ = ratio_with_unc(o_jus[WIN], o_jus_e[WIN], None, d_jus[WIN], d_jus_e[WIN], None)

            o_jdm, o_jdm_e, _, _ = eval_post_unfold_jussi(
                old_npz, old_sum, "OO", "C0-30", power, t_tag, jb,
                prior="dataMatched", n_iter=4, pp_sub=True, k_mode="k_lin"
            )
            if obs_kind == "OO_pp":
                d_jdm, d_jdm_e, _, _ = eval_post_unfold_jussi(
                    old_npz, old_sum, "pp", "C-1-100", power, t_tag, jb,
                    prior="dataMatched", n_iter=4, pp_sub=True, k_mode="k_lin"
                )
            else:
                d_jdm, d_jdm_e, _, _ = eval_post_unfold_jussi(
                    old_npz, old_sum, "OO", "C50-90", power, t_tag, jb,
                    prior="dataMatched", n_iter=4, pp_sub=True, k_mode="k_lin"
                )
            r_jdm, _, _ = ratio_with_unc(o_jdm[WIN], o_jdm_e[WIN], None, d_jdm[WIN], d_jdm_e[WIN], None)

            o_fix = fix_npz[f"q_fix__OO__C0-30__n{power}__{t_tag}__J{jb}"][WIN]
            o_fix_st = fix_npz[f"q_fix_stat__OO__C0-30__n{power}__{t_tag}__J{jb}"][WIN]
            o_fix_sy = fix_npz[f"q_fix_syst__OO__C0-30__n{power}__{t_tag}__J{jb}"][WIN]
            if obs_kind == "OO_pp":
                d_fix = fix_npz[f"q_fix__pp__C-1-100__n{power}__{t_tag}__J{jb}"][WIN]
                d_fix_st = fix_npz[f"q_fix_stat__pp__C-1-100__n{power}__{t_tag}__J{jb}"][WIN]
                d_fix_sy = fix_npz[f"q_fix_syst__pp__C-1-100__n{power}__{t_tag}__J{jb}"][WIN]
            else:
                d_fix = fix_npz[f"q_fix__OO__C50-90__n{power}__{t_tag}__J{jb}"][WIN]
                d_fix_st = fix_npz[f"q_fix_stat__OO__C50-90__n{power}__{t_tag}__J{jb}"][WIN]
                d_fix_sy = fix_npz[f"q_fix_syst__OO__C50-90__n{power}__{t_tag}__J{jb}"][WIN]
            r_fix, r_fix_st, r_fix_sy = ratio_with_unc(o_fix, o_fix_st, o_fix_sy, d_fix, d_fix_st, d_fix_sy)

            lbl_ok = (row_i == 0 and col_i == 0)

            for cand_th in [
                Path(__file__).resolve().parent / "literatureTheoryPredictions.json",
                repo / "plotting" / "literatureTheoryPredictions.json",
            ]:
                if cand_th.exists():
                    th_data = json.loads(cand_th.read_text())
                    break
            else:
                th_data = None

            if th_data is not None:
                if jb in (4, 5):
                    hy_key = "trk_gt_2p0" if t_tag == "T2p0" else "trk_gt_0p5"
                    wm = th_data["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"][hy_key]["with_moliere_with_wake"]
                    ax.fill_between(
                        wm["rl"], wm["ylo"], wm["yhi"], color="#2ca02c", alpha=0.17, lw=0.7,
                        label="Hybrid OO MB 40–80 GeV: Wake+Molière (arXiv:2603.23596)" if (row_i == 0 and jb == 4) else None,
                        zorder=1.5,
                    )
                    ax.plot(wm["rl"], wm["ymid"], color="#2ca02c", lw=1.25, zorder=1.6)
                elif jb in (6, 7):
                    sc_key = "pt100GeV" if jb == 6 else "pt200GeV"
                    sc_cent = "20_30" if obs_kind == "OO_pp" else "R_CP_0_30_over_70_80"
                    sc = th_data["SCETG_OO_5p36TeV_R04"]["centralities"][sc_cent][sc_key]
                    ax.fill_between(
                        sc["rl"], sc["ylo"], sc["yhi"], color="#009e73", alpha=0.18, lw=0.7,
                        label=r"$\mathrm{SCET}_{\mathrm{G}}$ OO 5.36 TeV (Ke et al., JHEP 04 (2026) 155)" if (row_i == 0 and jb == 6) else None,
                        zorder=1.5,
                    )
                    ax.plot(sc["rl"], sc["ymid"], color="#009e73", lw=1.25, zorder=1.6)

            ax.step(
                edges_w, np.append(r_unc, r_unc[-1]), where="post", color="#666666", lw=1.3, ls=":",
                label=r"Uncorrected ($\mathrm{Raw}-B_{\mathrm{mix}}$)" if lbl_ok else None, zorder=2
            )
            ax.errorbar(
                centers_w * 0.975, r_old, yerr=r_old_st, fmt="o", mfc="white", mec="#d62728",
                ecolor="#d62728", ms=4.0, lw=0.95, alpha=0.88,
                label="Old Run-3 (Post-Sub OO only, Subevent=2)" if lbl_ok else None, zorder=3
            )
            ax.plot(
                centers_w, r_jdm, color="#9467bd", ls="-.", lw=1.35, alpha=0.90,
                label="Jussi Repo + JetPtWeight=1 (dataMatched, N=4, pp sub ON)" if lbl_ok else None, zorder=4
            )
            ax.errorbar(
                centers_w * 1.00, r_jus, yerr=r_jus_st, fmt="s", color="#ff7f0e", ms=4.1, lw=1.05, alpha=0.95,
                label="Jussi Exact Repo (JetPtWeight=0, Subevent=2, N=4, pp sub ON)" if lbl_ok else None, zorder=5
            )
            draw_step_band(ax, edges_w, r_fix, r_fix_sy, "#1f77b4", alpha=0.23)
            ax.errorbar(
                centers_w * 1.025, r_fix, yerr=r_fix_st, fmt="o", color="#0b4f8a", ms=4.2, lw=1.15,
                label="Pre-Sub + Signal Response (Symmetric)" if lbl_ok else None, zorder=6
            )

            if jb == 4:
                ax.axvspan(0.169, 0.43, color="#ff7f0e", alpha=0.07, zorder=0)

            format_dr_axis(ax, show_xlabel=(row_i == 2))
            ax.set_ylim(*ylim)
            if row_i == 0:
                ax.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
            if col_i == 0:
                ax.set_ylabel(ylabel)
            badge_y = 0.065 if row_i == 0 else 0.885
            ax.text(
                0.05, badge_y, badge, transform=ax.transAxes, fontsize=8.5, color="#222222",
                bbox=dict(facecolor="white", alpha=0.82, edgecolor="none", pad=1.4), zorder=8
            )

    handles, labels = axes[0, 0].get_legend_handles_labels()
    for extra_col in (1, 3):
        eh, el = axes[0, extra_col].get_legend_handles_labels()
        handles.extend(eh)
        labels.extend(el)
    fig.suptitle(
        "CMS Run-3 OO & ppRef (5.36 TeV): Jussi's Repo (jusaviin) vs. Old Run-3 vs. Pre-Subtracted Signal & Theory",
        fontsize=12.6, fontweight="bold", y=0.985
    )
    fig.legend(handles, labels, loc="upper center", ncol=4, bbox_to_anchor=(0.51, 0.953), fontsize=8.6)

    out_png = fig_dir / "Fig5_Jussi_Repo_vs_Old_vs_Fixed_Comparison.png"
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)
    if args.stage_dir is not None and args.stage_dir.exists():
        shutil.copy2(out_png, args.stage_dir / out_png.name)
    print(f"[jussi-comp] Saved {out_png}", flush=True)


if __name__ == "__main__":
    main()
