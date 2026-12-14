#!/usr/bin/env python3
"""Compute and plot ALL 5 unfolding/background methodologies from Fig5_Jussi_Repo_vs_Old_vs_Fixed_Comparison
on the sanitized Run-3 |eta_jet| < 2.0, lowpt05 DATA campaign (With vs. Without PileupFilter):

  1. Uncorrected (Raw - B_mix)
  2. Old Run-3 (Post-Sub OO only, Subevent=2, dataMatched, N=5, K_nom)
  3. Post-Sub K + dataMatched (Subevent=2, N=4, pp sub ON, K_lin)
  4. Run-2 POST Recipe on Mixed-Cone (pythiaPrior, Subevent=2, N=4, pp sub ON, K_lin)
  5. Pre-Sub + Native OO Subevent=0 (Symmetric, dataMatched, N=5)
  (+ SCET_G OO 5.36 TeV theory predictions where available)

Outputs PNG ONLY into figures/pileup_filter_comparison/ (and optional --stage-dir).
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import shutil
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import uproot

PR7_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws")
DATA_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")

sys.path.insert(0, str(PR7_WS / "plotting"))
import buildMethodologyFixedUnfoldingCache as pr7  # noqa: E402

PROJ_DIR = DATA_WS / "projected" / "DATA_lowpt05_eta2p0_cent100"
UNF_DIR = DATA_WS / "projected" / "unfolded_DATA_pileupFilter_study"
INC_MC_DIR = DATA_WS / "projected" / "MC_responses"
OLD_SUM_PATH = DATA_WS / "projected" / "unfolded_DATA" / "lowpt_data_summary.json"
TH_PATH = PR7_WS / "plotting" / "literatureTheoryPredictions.json"
DEFAULT_FIG_DIR = DATA_WS / "figures" / "pileup_filter_comparison"

WIN = slice(4, 27)
REG_COL = slice(4, 11)
REG_MID = slice(12, 19)
REG_WID = slice(21, 27)
FIT_JBINS = [2, 3, 4, 5, 6, 7, 8]
ANALYSIS_JBINS = [2, 3, 4, 5, 6, 7]
REPORTED_JBINS = [
    (3, "30–40 GeV"),
    (4, "40–60 GeV"),
    (5, "60–80 GeV"),
    (6, "80–100 GeV"),
    (7, "100–200 GeV"),
]
JBIN_SHIFT_KEY = {
    2: "J20_30",
    3: "J30_40",
    4: "J40_60",
    5: "J60_80",
    6: "J80_100",
    7: "J100_200",
    8: "J200_300",
}

METHOD_SPECS = [
    ("uncorr", r"Uncorrected ($\mathrm{Raw}-B_{\mathrm{mix}}$)", "#555555", ":", None),
    ("old_run3", "Old Run-3 (Post-Sub OO only, Subevent=2)", "#d62728", "-", "o"),
    ("post_dm", "Post-Sub K + dataMatched (Subevent=2, N=4, pp sub ON)", "#9467bd", "-.", "^"),
    ("run2_post", "Run-2 POST Recipe on Mixed-Cone (pythiaPrior, Subevent=2, N=4, pp sub ON)", "#ff7f0e", "-", "s"),
    ("presub_sig", "Pre-Sub + Native OO Subevent=0 (Symmetric)", "#0b4f8a", "-", "o"),
]


def setup_style() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "font.size": 9.8,
        "axes.labelsize": 10.6,
        "axes.titlesize": 11.0,
        "axes.linewidth": 1.12,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": False,
        "legend.fontsize": 8.4,
    })


def format_dr_axis(ax, show_xlabel: bool = True, draw_unity: bool = True) -> None:
    ax.set_xscale("log")
    ax.set_xlim(0.0068, 0.43)
    ax.xaxis.set_major_locator(mticker.FixedLocator([0.01, 0.1]))
    ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, _: f"{v:g}"))
    if show_xlabel:
        ax.set_xlabel(r"$\Delta r$")
    else:
        ax.tick_params(labelbottom=False)
    if draw_unity:
        ax.axhline(1.0, color="#444444", lw=0.95, ls="--", zorder=1)
    ax.grid(True, which="major", alpha=0.18, lw=0.6)


def draw_step_band(ax, edges_w: np.ndarray, center: np.ndarray, half_err: np.ndarray, color: str, alpha: float = 0.22, zorder: float = 2.0) -> None:
    lo = np.append(center - half_err, (center - half_err)[-1])
    hi = np.append(center + half_err, (center + half_err)[-1])
    ax.fill_between(edges_w, lo, hi, step="post", color=color, alpha=alpha, lw=0, zorder=zorder)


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


def save_png(fig, fig_dir: Path, stage_dir: Path | None, name: str) -> None:
    assert name.endswith(".png"), "PNG ONLY output constraint!"
    fig_dir.mkdir(parents=True, exist_ok=True)
    out = fig_dir / name
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    if stage_dir is not None and stage_dir.is_dir():
        shutil.copy2(out, stage_dir / name)
    print(f"[all-meth] Wrote {out}", flush=True)


def extract_mean_pts_from_projected(f_uproot, c_idx: int) -> np.ndarray:
    h = f_uproot[f"inclusiveJet/inclusiveJetPt_C{c_idx}"]
    pe = h.axis(0).edges()
    pv = h.values()
    pc = 0.5 * (pe[:-1] + pe[1:])
    mus = np.zeros(pr7.N_JET, dtype=float)
    for jb in range(pr7.N_JET):
        lo, hi = pr7.JET_EDGES[jb], min(pr7.JET_EDGES[jb + 1], 500.0)
        m = (pe[:-1] >= lo - 1e-4) & (pe[1:] <= hi + 1e-4)
        tot = float(pv[m].sum()) if np.any(m) else 0.0
        mus[jb] = float(np.sum(pc[m] * pv[m]) / tot) if tot > 0 else 0.5 * (pr7.JET_EDGES[jb] + min(pr7.JET_EDGES[jb + 1], 600.0))
    return mus


def fit_run2_k_factors_channel(mus: np.ndarray, dch: dict, dr_w: np.ndarray, shift_rec: dict, is_oo: bool, ctag: str) -> dict:
    rsb = np.full(pr7.N_JET, np.nan, dtype=float)
    ersb = np.full(pr7.N_JET, np.nan, dtype=float)
    top = 27
    for jb in FIT_JBINS:
        raw_c = dch["raw2_d"][jb, :top] * dr_w[:top]
        raw_v = dch["raw2_v_d"][jb, :top] * (dr_w[:top] ** 2)
        bg_c = dch["bmix2_d"][jb, :top] * dr_w[:top]
        bg_v = dch["bmix2_v_d"][jb, :top] * (dr_w[:top] ** 2)
        I_raw = float(np.sum(raw_c))
        eI_raw = math.sqrt(max(0.0, float(np.sum(raw_v))))
        I_bg = float(np.sum(bg_c))
        eI_bg = math.sqrt(max(0.0, float(np.sum(bg_v))))
        if I_bg > 0.0 and I_raw > I_bg:
            rsb[jb] = (I_raw - I_bg) / I_bg
            ersb[jb] = (I_raw / I_bg) * math.hypot(eI_raw / I_raw, eI_bg / I_bg)

    valid = np.array([
        (jb in FIT_JBINS) and np.isfinite(rsb[jb]) and (rsb[jb] > 0.0) and np.isfinite(ersb[jb]) and (ersb[jb] > 0.0)
        for jb in range(pr7.N_JET)
    ], dtype=bool)
    idx = np.where(valid)[0]
    x_mu = mus[idx]
    y_r = rsb[idx]
    ey_r = ersb[idx]

    w_log = np.minimum(y_r / ey_r, 500.0)
    deg_log = 2 if len(idx) >= 5 else 1
    p_log = np.poly1d(np.polyfit(np.log(x_mu), np.log(y_r), deg_log, w=w_log))

    deg_lin = 2 if (is_oo and ctag in ("C0-30", "C30-50")) else 1
    w_lin = 1.0 / np.maximum(ey_r, 1e-6 * np.abs(y_r))
    p_lin = np.poly1d(np.polyfit(x_mu, y_r, deg_lin, w=w_lin))

    deltas_map = shift_rec["deltas"]
    k_nom, k_lin = {}, {}
    for jb in ANALYSIS_JBINS:
        mu = float(mus[jb])
        d_bin = float(deltas_map[JBIN_SHIFT_KEY[jb]])
        kn = float(np.exp(p_log(np.log(mu)) - p_log(np.log(mu * (1.0 + d_bin)))))
        v0, v1 = float(p_lin(mu)), float(p_lin(mu * (1.0 + d_bin)))
        kl = float(v0 / v1) if (v0 > 0.0 and v1 > 0.0) else kn
        k_nom[jb] = float(np.clip(kn, 0.35, 1.40))
        k_lin[jb] = float(np.clip(kl, 0.35, 1.40))
    return {"k_nom": k_nom, "k_lin": k_lin}


def compute_all_methods_cache(fix_npz) -> tuple[dict, dict]:
    """Compute all 5 methodologies across OO_withPU, OO_noPU, and pp for n=1,2 and T1p0, T2p0."""
    old_sum = json.loads(OLD_SUM_PATH.read_text())
    mc_1d_shifts = old_sum["mc_1d_shifts"]

    dr_edges = fix_npz["dr_edges"]
    dr_w = np.diff(dr_edges)

    proj_files = {}
    for dkey, stem in [
        ("OO_withPU", "OO_withPileupFilter_DATA"),
        ("OO_noPU", "OO_noPileupFilter_DATA"),
        ("pp", "ppZB_lowpt05_eta2p0_DATA"),
    ]:
        for pwr in (1, 2):
            proj_files[(dkey, pwr)] = uproot.open(str(PROJ_DIR / f"{stem}_n{pwr}_projected.root"))

    inc_mc = {}
    for sys_name in ("OO", "pp"):
        for prior in ("dataMatched", "pythiaPrior"):
            for pwr in (1, 2):
                inc_mc[(sys_name, prior, pwr)] = uproot.open(
                    str(INC_MC_DIR / f"{sys_name}_lowpt_wgen_{prior}_n{pwr}.root")
                )

    # Channels needed: OO C0-30 (idx 0, mc C1), C30-50 (idx 1, mc C2), C50-90 (idx 2, mc C3); pp C-1-100 (idx 0, mc C0)
    dset_channels = [
        ("OO_withPU", "OO", "C0-30", 0, "C1"),
        ("OO_withPU", "OO", "C30-50", 1, "C2"),
        ("OO_withPU", "OO", "C50-90", 2, "C3"),
        ("OO_noPU", "OO", "C0-30", 0, "C1"),
        ("OO_noPU", "OO", "C30-50", 1, "C2"),
        ("OO_noPU", "OO", "C50-90", 2, "C3"),
        ("pp", "pp", "C-1-100", 0, "C0"),
    ]

    mean_pts = {
        (dkey, ctag): extract_mean_pts_from_projected(proj_files[(dkey, 1)], c_idx)
        for dkey, _, ctag, c_idx, _ in dset_channels
    }

    # store[(method, dkey, ctag, power, t_tag, jb)] = (q_val_full32, q_stat_full32, q_syst_full32_or_None)
    store: dict[tuple[str, str, str, int, str, int], tuple[np.ndarray, np.ndarray, np.ndarray | None]] = {}
    k_audit = {}

    for power in (1, 2):
        for t_idx, t_tag in [(1, "T1p0"), (3, "T2p0")]:
            if power == 2 and t_tag != "T1p0":
                continue
            for dkey, sys_name, ctag, c_idx, mc_c_inc in dset_channels:
                is_oo = sys_name == "OO"
                dch = pr7.load_data_channel(proj_files[(dkey, power)], c_idx, t_idx, dr_w, strict_positivity=False)
                mus = mean_pts[(dkey, ctag)]

                k_dm = fit_run2_k_factors_channel(mus, dch, dr_w, mc_1d_shifts[f"{sys_name}_{ctag}_dataMatched"], is_oo, ctag)
                k_py = fit_run2_k_factors_channel(mus, dch, dr_w, mc_1d_shifts[f"{sys_name}_{ctag}_pythiaPrior"], is_oo, ctag)
                k_audit[f"{dkey}_{ctag}_n{power}_{t_tag}"] = {
                    "k_nom_dataMatched": {str(k): round(v, 4) for k, v in k_dm["k_nom"].items()},
                    "k_lin_dataMatched": {str(k): round(v, 4) for k, v in k_dm["k_lin"].items()},
                    "k_lin_pythiaPrior": {str(k): round(v, 4) for k, v in k_py["k_lin"].items()},
                }

                # Extract inclusive Subevent=2 MC responses for dataMatched & pythiaPrior
                Ad_inc_dm, _, T2_inc_dm_raw, _, _ = pr7.extract_diag_mc(inc_mc[(sys_name, "dataMatched", power)], f"{mc_c_inc}T{t_idx}")
                T2_inc_dm = np.maximum(T2_inc_dm_raw, Ad_inc_dm.sum(axis=0))
                Ad_inc_py, _, T2_inc_py_raw, _, _ = pr7.extract_diag_mc(inc_mc[(sys_name, "pythiaPrior", power)], f"{mc_c_inc}T{t_idx}")
                T2_inc_py = np.maximum(T2_inc_py_raw, Ad_inc_py.sum(axis=0))

                # Unfold raw2_counts for:
                #   - Old Run-3: dataMatched, N=5
                #   - Post-Sub K + dataMatched: dataMatched, N=4
                #   - Run-2 POST Recipe: pythiaPrior, N=4
                u_dm5, cov_dm5, _ = pr7.compute_unfolded_jacobian_and_cov(
                    Ad_inc_dm, T2_inc_dm, dch["raw2_counts"], dch["cov_raw"], dr_w, n_iter=5, jbins=pr7.REPORTED_JBINS
                )
                u_dm4, cov_dm4, _ = pr7.compute_unfolded_jacobian_and_cov(
                    Ad_inc_dm, T2_inc_dm, dch["raw2_counts"], dch["cov_raw"], dr_w, n_iter=4, jbins=pr7.REPORTED_JBINS
                )
                u_py4, cov_py4, _ = pr7.compute_unfolded_jacobian_and_cov(
                    Ad_inc_py, T2_inc_py, dch["raw2_counts"], dch["cov_raw"], dr_w, n_iter=4, jbins=pr7.REPORTED_JBINS
                )

                for jb, _ in REPORTED_JBINS:
                    raw_d = dch["raw2_d"][jb]
                    bm_d = dch["bmix2_d"][jb]
                    bm_v = dch["bmix2_v_d"][jb]
                    raw_sum = max(float(np.sum(raw_d * dr_w)), 1e-30)

                    # 1. Uncorrected (Raw - B_mix)
                    s_pre_d = dch["s_reco2_d"][jb]
                    s_pre_v = dch["raw2_v_d"][jb] + bm_v
                    q_unc, cov_q_unc, _ = pr7.normalize_on_win(s_pre_d, np.diag(s_pre_v), dr_w)
                    store[("uncorr", dkey, ctag, power, t_tag, jb)] = (
                        q_unc, np.sqrt(np.maximum(0.0, np.diag(cov_q_unc))), None
                    )

                    # 2. Old Run-3 (Post-Sub OO only, Subevent=2, dataMatched, N=5, k_nom)
                    ud5 = u_dm5[jb] / dr_w
                    ys5 = float(np.sum(ud5 * dr_w) / raw_sum)
                    kv_old = float(k_dm["k_nom"][jb]) if is_oo else 0.0
                    s_old = ud5 - kv_old * ys5 * bm_d
                    cov_s_old = cov_dm5[jb] + np.diag(((kv_old * ys5) ** 2) * bm_v)
                    q_old, cov_q_old, _ = pr7.normalize_on_win(s_old, cov_s_old, dr_w)
                    store[("old_run3", dkey, ctag, power, t_tag, jb)] = (
                        q_old, np.sqrt(np.maximum(0.0, np.diag(cov_q_old))), None
                    )

                    # 3. Post-Sub K + dataMatched (Subevent=2, N=4, pp sub ON, k_lin)
                    ud4 = u_dm4[jb] / dr_w
                    ys4_dm = float(np.sum(ud4 * dr_w) / raw_sum)
                    kv_pdm = float(k_dm["k_lin"][jb]) if is_oo else 1.0
                    s_pdm = ud4 - kv_pdm * ys4_dm * bm_d
                    cov_s_pdm = cov_dm4[jb] + np.diag(((kv_pdm * ys4_dm) ** 2) * bm_v)
                    q_pdm, cov_q_pdm, _ = pr7.normalize_on_win(s_pdm, cov_s_pdm, dr_w)
                    store[("post_dm", dkey, ctag, power, t_tag, jb)] = (
                        q_pdm, np.sqrt(np.maximum(0.0, np.diag(cov_q_pdm))), None
                    )

                    # 4. Run-2 POST Recipe on Mixed-Cone (pythiaPrior, Subevent=2, N=4, pp sub ON, k_lin)
                    upy4 = u_py4[jb] / dr_w
                    ys4_py = float(np.sum(upy4 * dr_w) / raw_sum)
                    kv_jus = float(k_py["k_lin"][jb]) if is_oo else 1.0
                    s_jus = upy4 - kv_jus * ys4_py * bm_d
                    cov_s_jus = cov_py4[jb] + np.diag(((kv_jus * ys4_py) ** 2) * bm_v)
                    q_jus, cov_q_jus, _ = pr7.normalize_on_win(s_jus, cov_s_jus, dr_w)
                    store[("run2_post", dkey, ctag, power, t_tag, jb)] = (
                        q_jus, np.sqrt(np.maximum(0.0, np.diag(cov_q_jus))), None
                    )

                    # 5. Pre-Sub + Native OO Subevent=0 (Symmetric) directly from verified PR #7 bundle
                    base = f"{dkey}__{ctag}__n{power}__{t_tag}__J{jb}"
                    store[("presub_sig", dkey, ctag, power, t_tag, jb)] = (
                        fix_npz[f"q_fix__{base}"],
                        fix_npz[f"q_fix_stat__{base}"],
                        fix_npz[f"q_fix_syst__{base}"],
                    )

    return store, k_audit


def eval_obs_ratio(store: dict, mkey: str, oo_dkey: str, obs_kind: str, power: int, t_tag: str, jb: int):
    if obs_kind == "OO_0_30_pp":
        num, num_st, num_sy = store[(mkey, oo_dkey, "C0-30", power, t_tag, jb)]
        den, den_st, den_sy = store[(mkey, "pp", "C-1-100", power, t_tag, jb)]
    elif obs_kind == "OO_30_50_pp":
        num, num_st, num_sy = store[(mkey, oo_dkey, "C30-50", power, t_tag, jb)]
        den, den_st, den_sy = store[(mkey, "pp", "C-1-100", power, t_tag, jb)]
    elif obs_kind == "R_CP":
        num, num_st, num_sy = store[(mkey, oo_dkey, "C0-30", power, t_tag, jb)]
        den, den_st, den_sy = store[(mkey, oo_dkey, "C50-90", power, t_tag, jb)]
    else:
        raise ValueError(f"Unknown obs_kind={obs_kind}")
    return ratio_with_unc(num[WIN], num_st[WIN], num_sy[WIN] if num_sy is not None else None,
                          den[WIN], den_st[WIN], den_sy[WIN] if den_sy is not None else None)


def make_fig5_single_pileup_state(
    store: dict,
    edges_w: np.ndarray,
    centers_w: np.ndarray,
    th_data: dict | None,
    oo_dkey: str,
    title_tag: str,
    out_name: str,
    fig_dir: Path,
    stage_dir: Path | None,
) -> None:
    """Exact Fig5 3x5 comparison layout for a single PileupFilter state (With or Without PileupFilter)."""
    fig, axes = plt.subplots(3, 5, figsize=(19.2, 10.8), sharex=True)
    fig.subplots_adjust(wspace=0.14, hspace=0.17, top=0.875, bottom=0.075, left=0.055, right=0.99)

    row_specs = [
        ("OO_0_30_pp", 1, "T1p0", r"OO 0–30% / ppRef", r"$n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 1.0\;\mathrm{GeV}$", (0.86, 1.30)),
        ("R_CP", 1, "T1p0", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ (0–30% / 50–90%)", r"$n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 1.0\;\mathrm{GeV}$", (0.87, 1.22)),
        ("R_CP", 1, "T2p0", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ (0–30% / 50–90%)", r"$n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 2.0\;\mathrm{GeV}$", (0.87, 1.22)),
    ]

    for row_i, (obs_kind, power, t_tag, ylabel, badge, ylim) in enumerate(row_specs):
        for col_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
            ax = axes[row_i, col_i]
            lbl_ok = (row_i == 0 and col_i == 0)

            if th_data is not None and jb in (6, 7):
                sc_key = "pt100GeV" if jb == 6 else "pt200GeV"
                sc_cent = "20_30" if obs_kind == "OO_0_30_pp" else "R_CP_0_30_over_70_80"
                sc = th_data["SCETG_OO_5p36TeV_R04"]["centralities"][sc_cent][sc_key]
                ax.fill_between(
                    sc["rl"], sc["ylo"], sc["yhi"], color="#009e73", alpha=0.18, lw=0.7,
                    label=(
                        r"$\mathrm{SCET}_{\mathrm{G}}$ OO (Row 1: 20–30%/pp; Rows 2–3: $R_{\mathrm{CP}}$ 0–30%/70–80%, incl.; Ke et al.)"
                        if (row_i == 0 and jb == 6) else None
                    ),
                    zorder=1.5,
                )
                ax.plot(sc["rl"], sc["ymid"], color="#009e73", lw=1.25, zorder=1.6)

            r_unc, _, _ = eval_obs_ratio(store, "uncorr", oo_dkey, obs_kind, power, t_tag, jb)
            r_old, r_old_st, _ = eval_obs_ratio(store, "old_run3", oo_dkey, obs_kind, power, t_tag, jb)
            r_pdm, _, _ = eval_obs_ratio(store, "post_dm", oo_dkey, obs_kind, power, t_tag, jb)
            r_jus, r_jus_st, _ = eval_obs_ratio(store, "run2_post", oo_dkey, obs_kind, power, t_tag, jb)
            r_fix, r_fix_st, r_fix_sy = eval_obs_ratio(store, "presub_sig", oo_dkey, obs_kind, power, t_tag, jb)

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
                centers_w, r_pdm, color="#9467bd", ls="-.", lw=1.35, alpha=0.90,
                label="Post-Sub K + dataMatched (Subevent=2, N=4, pp sub ON)" if lbl_ok else None, zorder=4
            )
            ax.errorbar(
                centers_w * 1.00, r_jus, yerr=r_jus_st, fmt="s", color="#ff7f0e", ms=4.1, lw=1.05, alpha=0.95,
                label="Run-2 POST Recipe on Mixed-Cone (pythiaPrior, Subevent=2, N=4, pp sub ON)" if lbl_ok else None, zorder=5
            )
            draw_step_band(ax, edges_w, r_fix, r_fix_sy, "#1f77b4", alpha=0.23, zorder=5.5)
            ax.errorbar(
                centers_w * 1.025, r_fix, yerr=r_fix_st, fmt="o", color="#0b4f8a", ms=4.2, lw=1.15,
                label="Pre-Sub + Native OO Subevent=0 (Symmetric)" if lbl_ok else None, zorder=6
            )

            if jb == 4:
                ax.axvspan(0.169, 0.43, color="#ff7f0e", alpha=0.07, zorder=0)

            format_dr_axis(ax, show_xlabel=(row_i == 2), draw_unity=True)
            ax.set_ylim(*ylim)
            if row_i == 0:
                ax.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
            if col_i == 0:
                ax.set_ylabel(ylabel)
            badge_y = 0.065 if row_i == 0 else 0.885
            ax.text(
                0.05, badge_y, f"{badge} ({title_tag})", transform=ax.transAxes, fontsize=8.0, color="#222222",
                bbox=dict(facecolor="white", alpha=0.82, edgecolor="none", pad=1.3), zorder=8
            )

    handles, labels = axes[0, 0].get_legend_handles_labels()
    eh, el = axes[0, 3].get_legend_handles_labels()
    handles.extend(eh)
    labels.extend(el)
    fig.suptitle(
        rf"CMS Run-3 OO & ppRef (5.36 TeV, $|\eta_{{\mathrm{{jet}}}}| < 2.0$, {title_tag}): All 5 Methodologies [Native OO Subevent=0 MC Response]",
        fontsize=11.6, fontweight="bold", y=0.985
    )
    fig.legend(handles, labels, loc="upper center", ncol=3, bbox_to_anchor=(0.51, 0.952), fontsize=8.2)
    save_png(fig, fig_dir, stage_dir, out_name)


def make_all_methods_with_vs_without_overlay(
    store: dict,
    edges_w: np.ndarray,
    centers_w: np.ndarray,
    power: int,
    t_tag: str,
    t_gev: float,
    out_name: str,
    fig_dir: Path,
    stage_dir: Path | None,
    summary_out: dict,
) -> None:
    """3x5 grid where each cell has:
      - Top subpanel: All 5 methodologies overlaid for With PileupFilter (solid/filled) vs Without PileupFilter (dashed/open)
      - Bottom subpanel: Relative PileupFilter shift (NoPU - PU) / PU [%] for each of the 5 methodologies!
    """
    fig = plt.figure(figsize=(19.8, 13.8))
    outer = gridspec.GridSpec(3, 5, figure=fig, wspace=0.15, hspace=0.22, top=0.885, bottom=0.055, left=0.055, right=0.99)

    if power == 1:
        row_specs = [
            ("OO_0_30_pp", "OO 0–30% / ppRef", (0.86, 1.30), (-3.4, 2.4)),
            ("OO_30_50_pp", "OO 30–50% / ppRef", (0.88, 1.28), (-1.6, 1.6)),
            ("R_CP", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ (0–30% / 50–90%)", (0.87, 1.24), (-3.4, 2.4)),
        ]
    else:
        row_specs = [
            ("OO_0_30_pp", "OO 0–30% / ppRef", (0.78, 1.46), (-3.6, 2.8)),
            ("OO_30_50_pp", "OO 30–50% / ppRef", (0.80, 1.42), (-2.2, 2.2)),
            ("R_CP", r"$R_{\mathrm{CP}}^{\mathrm{EEC}}$ (0–30% / 50–90%)", (0.82, 1.32), (-3.6, 2.8)),
        ]

    skey = f"n{power}_{t_tag}"
    summary_out[skey] = {}

    x_shifts = {
        "uncorr": 1.00,
        "old_run3": 0.972,
        "post_dm": 0.986,
        "run2_post": 1.000,
        "presub_sig": 1.022,
    }

    for r_i, (obs_kind, ylabel, ylim_top, ylim_bot) in enumerate(row_specs):
        summary_out[skey][obs_kind] = {}
        for c_i, (jb, jlbl) in enumerate(REPORTED_JBINS):
            summary_out[skey][obs_kind][jlbl] = {}
            inner = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=outer[r_i, c_i], height_ratios=[2.25, 1.05], hspace=0.05)
            ax_top = fig.add_subplot(inner[0])
            ax_bot = fig.add_subplot(inner[1])

            for z_i, (mkey, mlbl, col, ls_base, mkr) in enumerate(METHOD_SPECS):
                r_pu, st_pu, sy_pu = eval_obs_ratio(store, mkey, "OO_withPU", obs_kind, power, t_tag, jb)
                r_np, st_np, _ = eval_obs_ratio(store, mkey, "OO_noPU", obs_kind, power, t_tag, jb)

                if mkey == "presub_sig" and sy_pu is not None:
                    draw_step_band(ax_top, edges_w, r_pu, sy_pu, "#1f77b4", alpha=0.18, zorder=2.0)

                if mkey == "uncorr":
                    ax_top.step(edges_w, np.append(r_pu, r_pu[-1]), where="post", color=col, lw=1.25, ls="-", alpha=0.75, zorder=2.2)
                    ax_top.step(edges_w, np.append(r_np, r_np[-1]), where="post", color=col, lw=1.25, ls=":", alpha=0.75, zorder=2.3)
                else:
                    xc = centers_w * x_shifts[mkey]
                    # Solid / filled = With PileupFilter; Open / dashed = Without PileupFilter
                    ax_top.plot(xc, r_pu, color=col, lw=1.1, ls="-", alpha=0.88, zorder=3.0 + 0.2 * z_i)
                    ax_top.plot(xc, r_pu, marker=mkr, linestyle="None", mfc=col, mec=col, ms=3.5, zorder=3.1 + 0.2 * z_i)
                    ax_top.plot(xc, r_np, color=col, lw=1.05, ls="--", alpha=0.88, zorder=3.05 + 0.2 * z_i)
                    ax_top.plot(xc, r_np, marker=mkr, linestyle="None", mfc="white", mec=col, mew=1.0, ms=3.5, zorder=3.15 + 0.2 * z_i)

                # Bottom panel: (NoPU - PU) / PU [%] for each methodology
                sh_pct = 100.0 * (r_np - r_pu) / np.maximum(np.abs(r_pu), 1e-30)
                ax_bot.plot(
                    centers_w, sh_pct, color=col, lw=1.25 if mkey != "presub_sig" else 1.55,
                    ls=":" if mkey == "uncorr" else ("-." if mkey == "post_dm" else "-"),
                    marker=mkr if mkey in ("presub_sig", "run2_post", "old_run3") else None,
                    ms=2.8, alpha=0.92, zorder=2.5 + 0.2 * z_i,
                )

                rms_all = float(np.sqrt(np.mean(sh_pct ** 2)))
                wid_sh = float(np.mean(sh_pct[17:23]))  # corresponds to global bins 21..26 ([0.169, 0.398])
                summary_out[skey][obs_kind][jlbl][mkey] = {
                    "rms_shift_pct": round(rms_all, 3),
                    "wide_shift_pct": round(wid_sh, 3),
                    "wide_withPU": round(float(np.mean(r_pu[17:23])), 4),
                    "wide_noPU": round(float(np.mean(r_np[17:23])), 4),
                }

            format_dr_axis(ax_top, show_xlabel=False, draw_unity=True)
            ax_top.set_ylim(*ylim_top)
            if r_i == 0:
                ax_top.set_title(rf"$p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} \in [{jlbl.replace(' GeV', '')}]$ GeV", fontweight="bold")
            if c_i == 0:
                ax_top.set_ylabel(ylabel)
            ax_top.text(
                0.04, 0.88, f"{ylabel.split('(')[0].strip()} ($n={power}, >{t_gev:g}$ GeV)",
                transform=ax_top.transAxes, fontsize=7.6, color="#222222",
                bbox=dict(facecolor="white", alpha=0.80, edgecolor="none", pad=1.1),
            )

            format_dr_axis(ax_bot, show_xlabel=(r_i == 2), draw_unity=False)
            ax_bot.axhline(0.0, color="#333333", lw=0.9, ls="--", zorder=1)
            ax_bot.axhspan(-1.0, 1.0, color="#888888", alpha=0.13, zorder=0)
            ax_bot.set_ylim(*ylim_bot)
            if c_i == 0:
                ax_bot.set_ylabel("NoPU−PU\n[%]", fontsize=8.8)

            w_fix = summary_out[skey][obs_kind][jlbl]["presub_sig"]["wide_shift_pct"]
            w_jus = summary_out[skey][obs_kind][jlbl]["run2_post"]["wide_shift_pct"]
            ax_bot.text(
                0.04, 0.75, f"Wide Δ: PreSub {w_fix:+.2f}%, Run2 {w_jus:+.2f}%",
                transform=ax_bot.transAxes, fontsize=7.0, color="#111111",
                bbox=dict(facecolor="white", alpha=0.76, edgecolor="none", pad=0.8),
            )

    # Clean composite legend at top: 5 methodology colors + Solid/Filled vs Dashed/Open convention
    legend_handles = [
        mlines.Line2D([], [], color="#555555", lw=1.4, ls=":", label=r"Uncorrected ($\mathrm{Raw}-B_{\mathrm{mix}}$)"),
        mlines.Line2D([], [], color="#d62728", lw=1.2, marker="o", ms=4.2, label="Old Run-3 (Post-Sub OO only, Subevent=2)"),
        mlines.Line2D([], [], color="#9467bd", lw=1.3, ls="-.", marker="^", ms=4.2, label="Post-Sub K + dataMatched (Subevent=2, N=4, pp sub ON)"),
        mlines.Line2D([], [], color="#ff7f0e", lw=1.2, marker="s", ms=4.2, label="Run-2 POST Recipe (pythiaPrior, Subevent=2, N=4, pp sub ON)"),
        mlines.Line2D([], [], color="#0b4f8a", lw=1.4, marker="o", ms=4.4, label="Pre-Sub + Native OO Subevent=0 (Symmetric)"),
        mlines.Line2D([], [], color="#222222", lw=1.3, ls="-", marker="o", mfc="#222222", ms=4.0, label="Solid / Filled = With PileupFilter"),
        mlines.Line2D([], [], color="#222222", lw=1.3, ls="--", marker="o", mfc="white", mec="#222222", ms=4.0, label="Dashed / Open = Without PileupFilter"),
    ]
    fig.suptitle(
        rf"Run-3 OO/pp & $R_{{\mathrm{{CP}}}}^{{\mathrm{{EEC}}}}$ Across All 5 Methodologies: With vs. Without PileupFilter ($n={power},\; p_{{\mathrm{{T}}}}^{{\mathrm{{trk}}}} > {t_gev:g}\;\mathrm{{GeV}},\; |\eta_{{\mathrm{{jet}}}}| < 2.0$)",
        fontsize=11.7, fontweight="bold", y=0.985,
    )
    fig.legend(handles=legend_handles, loc="upper center", ncol=4, bbox_to_anchor=(0.51, 0.955), fontsize=8.2)
    save_png(fig, fig_dir, stage_dir, out_name)


def main() -> None:
    t0 = time.time()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fig-dir", type=Path, default=DEFAULT_FIG_DIR)
    ap.add_argument("--stage-dir", type=Path, default=None)
    args = ap.parse_args()

    setup_style()
    fix_npz = np.load(UNF_DIR / "pileup_filter_unfolded_bundle.npz")
    edges = fix_npz["dr_edges"]
    edges_w = edges[WIN.start : WIN.stop + 1]
    centers_w = np.sqrt(edges_w[:-1] * edges_w[1:])
    th_data = json.loads(TH_PATH.read_text()) if TH_PATH.is_file() else None

    print("[all-meth] Computing all 5 methodologies across OO_withPU, OO_noPU, and pp...", flush=True)
    store, k_audit = compute_all_methods_cache(fix_npz)

    make_fig5_single_pileup_state(
        store, edges_w, centers_w, th_data, "OO_withPU", "With PileupFilter",
        "Fig5_AllMethodologies_Comparison_WithPileupFilter_eta2p0.png", args.fig_dir, args.stage_dir
    )
    make_fig5_single_pileup_state(
        store, edges_w, centers_w, th_data, "OO_noPU", "Without PileupFilter",
        "Fig5b_AllMethodologies_Comparison_WithoutPileupFilter_eta2p0.png", args.fig_dir, args.stage_dir
    )

    shift_summary = {}
    make_all_methods_with_vs_without_overlay(
        store, edges_w, centers_w, 1, "T1p0", 1.0,
        "Fig5c_AllMethodologies_WithVsWithout_PileupFilter_Overlay_and_Shift_n1.png",
        args.fig_dir, args.stage_dir, shift_summary
    )
    make_all_methods_with_vs_without_overlay(
        store, edges_w, centers_w, 2, "T1p0", 1.0,
        "Fig5d_AllMethodologies_WithVsWithout_PileupFilter_Overlay_and_Shift_n2.png",
        args.fig_dir, args.stage_dir, shift_summary
    )

    out_json = UNF_DIR / "pileup_filter_all_methodologies_summary.json"
    out_json.write_text(json.dumps({"k_factors": k_audit, "shifts_by_methodology": shift_summary}, indent=2) + "\n")
    print(f"[all-meth] DONE in {time.time() - t0:.1f}s -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
