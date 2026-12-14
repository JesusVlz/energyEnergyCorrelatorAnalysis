#!/usr/bin/env python3
"""Produce two PNG-only diagnostic figures (NO PDFs) for 40 < pT^jet < 80 GeV (n=1, pT_trk > 2 GeV):

1. figures/jetQA/DATA/Summary6_40to80_LargeDeltaR_ByCentrality_Diagnosis_BeforeWeighting.png
   - Exact companion to Summary6_40to80_LargeDeltaR_ByCentrality_Diagnosis.png showing ONLY
     BEFORE weighting (OLD w_gen = 1) across OO 0-30%, 30-50%, 50-90%, and pp.

2. figures/jetQA/DATA/P_pTtrue_given_reco40to80_BeforeAfter_wgen_ByCentrality.png
   - Conditional posterior P(pT_true | 40 < pT_reco < 80 GeV, Delta r, c) before and after w_gen
     (with w_gen * f(pT) markers overlaid), for small Delta r [0.01, 0.05] and large Delta r [0.20, 0.40],
     retaining the Unmatched (fake) contribution separately, plus Row 2 showing the exact angular tilt
     Delta P = P(large) - P(small) in percentage points.

Also prints the targeted verification of how truth jets < 40 GeV and Unmatched entries enter RooUnfoldBayes.
Read-only with respect to all frozen ROOT and JSON inputs.
"""
from __future__ import annotations

import json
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

LEGACY_BASE = REPO / "projected/AN_latest_DATA_20261201"
WEIGHTED_BASE = REPO / "projected/AN_weighted_DATA_20261201"

WIN = slice(4, 27)
ANCHOR_BIN = 14  # Delta r ~ 0.063

CHANNELS = [
    ("OO", "C0-30", "OO 0–30%", 0, 0, True),
    ("OO", "C30-50", "OO 30–50%", 1, 0, True),
    ("OO", "C50-90", "OO 50–90%", 2, 0, True),
    ("pp", "C-1-100", "pp (Inclusive)", 0, 4, False),
]


def setup_mpl():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.4,
        "axes.linewidth": 1.1,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": False,
    })


def th1_to_arrays(h):
    nb = h.GetNbinsX()
    edges = np.array([h.GetBinLowEdge(b) for b in range(1, nb + 2)], dtype=float)
    vals = np.array([h.GetBinContent(b) for b in range(1, nb + 1)], dtype=float)
    errs = np.array([h.GetBinError(b) for b in range(1, nb + 1)], dtype=float)
    return edges, vals, errs


def read_tvector(f, name: str) -> np.ndarray:
    v = f.Get(name)
    if not v:
        raise RuntimeError(f"Missing TVectorT {name}")
    arr = v.GetMatrixArray()
    return np.array([float(arr[i]) for i in range(v.GetNrows())], dtype=float)


def load_k_factors(json_path: Path):
    d = json.loads(json_path.read_text())
    out = {}
    for rec in d["factor_records"]:
        s = rec["system"]
        c = rec["centrality"]
        ctag = "C-1-100" if s == "pp" else f"C{int(c[0])}-{int(c[1])}"
        key = (s, ctag, int(rec["weight"]), rec["method"], int(rec["iteration"]), int(rec["jet_pt_GeV"][0]))
        out[key] = rec["K"]
    return out


def make_figure1_before_weighting():
    """Figure 1: Summary6 40-80 GeV diagnosis using ONLY BEFORE weighting (OLD w_gen = 1)."""
    k_old = load_k_factors(LEGACY_BASE / "background_iteration_derivation.json")

    fig = plt.figure(figsize=(17.6, 12.2))
    gs = fig.add_gridspec(
        3, 4,
        height_ratios=[1.08, 1.05, 1.05],
        hspace=0.33,
        wspace=0.28,
        left=0.056,
        right=0.955,
        top=0.888,
        bottom=0.060,
    )
    fig.suptitle(
        r"BEFORE Weighting (OLD $w_{\mathrm{gen}}=1$): Summary6 Middle-Left by Centrality ($40 < p_{\mathrm{T}}^{\mathrm{jet}} < 80\;\mathrm{GeV}$, $n=1$, $p_{\mathrm{T}}^{\mathrm{trk}} > 2\;\mathrm{GeV}$)",
        fontsize=12.4, fontweight="bold", y=0.962,
    )
    fig.text(
        0.5, 0.927,
        r"With unweighted $\hat{p}_{\mathrm{T}}$ slices ($w_{\mathrm{gen}}=1$), the inverted prior suppresses $<40$ GeV feed-in to 3–8% & inflates $>80$ GeV downward migration to 12–17%, keeping Unf/Raw $\approx 1.01\text{–}1.03$ everywhere",
        ha="center", va="center", fontsize=9.0, color="0.25",
    )

    print("\n==================== FIGURE 1: BEFORE WEIGHTING (OLD w_gen = 1) ====================")
    for col, (sys_name, ctag, clbl, ic, joff, is_oo) in enumerate(CHANNELS):
        fr = ROOT.TFile.Open(str(LEGACY_BASE / f"{sys_name}_n1_projected.root"), "READ")
        edges, raw, _ = th1_to_arrays(fr.Get(f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C{ic}T3J{joff}"))
        _, jm1, _ = th1_to_arrays(fr.Get(f"energyEnergyCorrelator/SignalMixedConePair/energyEnergyCorrelatorSignalMixedConePair_C{ic}T3J{joff}"))
        _, jm2, _ = th1_to_arrays(fr.Get(f"energyEnergyCorrelator/SignalSecondMixedConePair/energyEnergyCorrelatorSignalSecondMixedConePair_C{ic}T3J{joff}"))
        _, m11, _ = th1_to_arrays(fr.Get(f"energyEnergyCorrelator/MixedConePair/energyEnergyCorrelatorMixedConePair_C{ic}T3J{joff}"))
        _, m12, _ = th1_to_arrays(fr.Get(f"energyEnergyCorrelator/MixedMixedConePair/energyEnergyCorrelatorMixedMixedConePair_C{ic}T3J{joff}"))
        fr.Close()

        bmix = 0.5 * (jm1 + jm2) + m11 - m12
        w = np.diff(edges)
        dr_c = 0.5 * (edges[:-1] + edges[1:])
        dr_w = dr_c[WIN]

        s_raw = raw - bmix if is_oo else raw.copy()
        q_raw_inc = raw / np.sum(raw[WIN] * w[WIN])
        q_raw_sig = s_raw / np.sum(s_raw[WIN] * w[WIN])
        bmix_frac = (bmix / np.maximum(raw, 1e-30)) * 100.0

        fu = ROOT.TFile.Open(str(LEGACY_BASE / f"unfolding_control/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root"), "READ")
        _, u, _ = th1_to_arrays(fu.Get("N5/unfoldedDensity_J40_80"))
        mA = fu.Get("selectedResponseMatrix")
        mM = fu.Get("selectedResponseMeasured")
        mT = fu.Get("retainedResponseTruth")
        m_ed = read_tvector(fu, "MeasuredJetPtEdges")
        t_ed = read_tvector(fu, "TruthJetPtEdges")
        dr_ed = read_tvector(fu, "DeltaREdges")
        ndr = len(dr_ed) - 1
        mj = next(i for i in range(len(m_ed) - 1) if abs(m_ed[i] - 40.0) < 0.1)
        tj40 = next(i for i in range(len(t_ed) - 1) if abs(t_ed[i] - 40.0) < 0.1)

        lt40 = np.zeros(ndr, dtype=float)
        in40 = np.zeros(ndr, dtype=float)
        gt80 = np.zeros(ndr, dtype=float)
        fake = np.zeros(ndr, dtype=float)
        eff40 = np.zeros(ndr, dtype=float)

        for b in range(ndr):
            row_idx = mj * ndr + b + 1
            tm = float(mM.GetBinContent(row_idx))
            if tm > 0:
                s_lt = sum(
                    float(mA.GetBinContent(row_idx, tj * ndr + k + 1))
                    for tj in range(len(t_ed) - 1) if t_ed[tj + 1] <= 40.1
                    for k in range(ndr)
                )
                s_in = sum(
                    float(mA.GetBinContent(row_idx, tj * ndr + k + 1))
                    for tj in range(len(t_ed) - 1) if abs(t_ed[tj] - 40.0) < 0.1
                    for k in range(ndr)
                )
                s_gt = sum(
                    float(mA.GetBinContent(row_idx, tj * ndr + k + 1))
                    for tj in range(len(t_ed) - 1) if t_ed[tj] >= 79.9
                    for k in range(ndr)
                )
                s_fk = max(0.0, tm - (s_lt + s_in + s_gt))
                lt40[b] = s_lt / tm
                in40[b] = s_in / tm
                gt80[b] = s_gt / tm
                fake[b] = s_fk / tm

            col_t = tj40 * ndr + b + 1
            tt = float(mT.GetBinContent(col_t))
            if tt > 0:
                rec_t = sum(
                    float(mA.GetBinContent(mj_i * ndr + k + 1, col_t))
                    for mj_i in range(len(m_ed) - 1) if m_ed[mj_i] >= 39.9
                    for k in range(ndr)
                )
                eff40[b] = rec_t / tt
        fu.Close()

        ys = float(np.sum(u * w) / np.sum(raw * w))
        kv = k_old.get((sys_name, ctag, 1, "mixed", 5, 40))
        kv = float(kv) if kv is not None else 1.0
        q_u_inc = u / np.sum(u[WIN] * w[WIN])
        s_u_k1 = u - ys * bmix if is_oo else u.copy()
        s_u_kf = u - kv * ys * bmix if is_oo else u.copy()
        r_inc = q_u_inc / q_raw_inc
        r_k1 = (s_u_k1 / np.sum(s_u_k1[WIN] * w[WIN])) / q_raw_sig
        r_kf = (s_u_kf / np.sum(s_u_kf[WIN] * w[WIN])) / q_raw_sig

        p_over_e = in40 / np.maximum(eff40, 1e-12)
        p_over_e_norm = p_over_e / p_over_e[ANCHOR_BIN]
        b_hi, b_lo = 26, 5

        print(
            f"  {clbl:14s}: OLD U_inc={r_inc[b_hi]:.3f} | K=1={r_k1[b_hi]:.3f} | final(K={kv:.3f})={r_kf[b_hi]:.3f} | "
            f"<40: {lt40[b_lo]*100:.1f}%->{lt40[b_hi]*100:.1f}% | >80@0.371={gt80[b_hi]*100:.1f}% | "
            f"Purity@0.371={in40[b_hi]*100:.1f}% | Unm@0.371={fake[b_hi]*100:.1f}% | P/eff={p_over_e_norm[b_hi]:.3f}"
        )

        # Row 0: Unfolded / Raw (OLD only)
        ax0 = fig.add_subplot(gs[0, col])
        ax0.axhspan(0.98, 1.02, color="0.91", alpha=0.75, zorder=0)
        ax0.axhline(1.0, color="0.35", ls=":", lw=1.0, zorder=1)
        ax0.plot(dr_w, r_inc[WIN], "-.", lw=1.65, color="#7b3294", zorder=3,
                 label=r"OLD inclusive ($U_{\mathrm{inc}}/\mathrm{Raw}_{\mathrm{inc}}$)")
        if is_oo:
            ax0.plot(dr_w, r_k1[WIN], "-", lw=1.35, color="#ff7f0e", alpha=0.90, zorder=3,
                     label=r"OLD signal ($K=1$)")
        ax0.plot(dr_w, r_kf[WIN], "o--", ms=3.2, lw=1.75, color="#d62728", zorder=5,
                 label=r"OLD final (Summary6, $K_{\mathrm{old}}$)")
        ax0.set_xscale("log")
        ax0.set_xlim(0.0068, 0.44)
        ax0.set_ylim(0.84, 1.21)
        ax0.set_title(f"{clbl}", fontsize=10.8, fontweight="bold")
        if col == 0:
            ax0.set_ylabel(r"Unfolded / Raw ($\hat{S}_{\mathrm{unf}} / \hat{S}_{\mathrm{Raw}}$)")
            ax0.legend(loc="upper right", fontsize=6.9)
        if is_oo:
            txt0 = (
                f"OLD ($w=1$) at $\\Delta r=0.371$:\n"
                f"$U_{{\\mathrm{{inc}}}}/\\mathrm{{Raw}}_{{\\mathrm{{inc}}}}$: {r_inc[b_hi]:.3f} | $K=1$: {r_k1[b_hi]:.3f}\n"
                f"OLD final ($K={kv:.3f}$): {r_kf[b_hi]:.3f}"
            )
        else:
            txt0 = (
                f"OLD ($w=1$) at $\\Delta r=0.371$ (unsub.):\n"
                f"OLD final: {r_kf[b_hi]:.3f}"
            )
        ax0.text(
            0.03, 0.05, txt0,
            transform=ax0.transAxes, fontsize=6.9, va="bottom",
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.72", alpha=0.93),
        )

        # Row 1: Reco 40-80 Composition (OLD only)
        ax1 = fig.add_subplot(gs[1, col])
        ax1.plot(dr_w, in40[WIN] * 100.0, "o-", ms=2.8, lw=1.7, color="#2ca02c",
                 label=r"OLD Truth 40–80 (Purity)")
        ax1.plot(dr_w, gt80[WIN] * 100.0, "v-", ms=2.8, lw=1.7, color="#1f77b4",
                 label=r"OLD Truth $>80$ GeV migr.")
        ax1.plot(dr_w, lt40[WIN] * 100.0, "s-", ms=2.8, lw=1.7, color="#d62728",
                 label=r"OLD Truth $<40$ GeV feed-in")
        ax1.plot(dr_w, fake[WIN] * 100.0, "^-", ms=2.6, lw=1.4, color="#ff7f0e",
                 label=r"OLD Unmatched / fake")
        ax1.set_xscale("log")
        ax1.set_xlim(0.0068, 0.44)
        ax1.set_ylim(0, 108)
        if col == 0:
            ax1.set_ylabel("Reco 40–80 Composition [%]")
            ax1.legend(loc="upper center", fontsize=6.6, ncol=2, columnspacing=0.8)
        ax1.grid(axis="y", ls=":", alpha=0.4)
        ax1.text(
            0.50, 0.44,
            f"OLD $<40$ GeV: {lt40[b_lo]*100:.1f}% → {lt40[b_hi]*100:.1f}% | $>80$: {gt80[b_lo]*100:.1f}% → {gt80[b_hi]*100:.1f}%\n"
            f"Purity@0.371: {in40[b_hi]*100:.1f}% | Unmatched: {fake[b_hi]*100:.1f}%",
            transform=ax1.transAxes, fontsize=6.7, ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.22", fc="#fffaf5", ec="#d8b08c", alpha=0.94),
        )

        # Row 2: Purity/Eff vs B_mix/Raw (OLD only)
        ax2 = fig.add_subplot(gs[2, col])
        ax2_r = ax2.twinx()
        ax2_r.fill_between(dr_w, 0.0, bmix_frac[WIN], color="#6b7280", alpha=0.22, zorder=1)
        l_bg, = ax2_r.plot(dr_w, bmix_frac[WIN], "-", lw=1.25, color="#4b5563", zorder=2,
                           label=r"$B_{\mathrm{mix}}/\mathrm{Raw}$ (right axis)")
        ax2_r.set_ylim(0, 52)
        ax2_r.tick_params(axis="y", colors="#4b5563", labelsize=8.0)
        if col == 3:
            ax2_r.set_ylabel(r"$B_{\mathrm{mix}} / \mathrm{Raw}$ [%]", color="#4b5563")
        else:
            ax2_r.set_yticklabels([])

        ax2.axhline(1.0, color="0.35", ls=":", lw=1.0, zorder=2)
        l_pur, = ax2.plot(dr_w, in40[WIN], "-", lw=1.45, color="#2ca02c", zorder=3, label="OLD Purity(40–80)")
        l_eff, = ax2.plot(dr_w, eff40[WIN], "--", lw=1.45, color="#1f77b4", zorder=3,
                          label=r"OLD Eff. $\epsilon(\mathrm{reco}\geq 40\,|\,40\text{–}80)$")
        l_rat, = ax2.plot(dr_w, p_over_e_norm[WIN], "o-", ms=3.0, lw=1.9, color="#111111", zorder=5,
                          label=r"Norm. Purity/$\epsilon$ (ref $\Delta r=0.063$)")
        ax2.set_xscale("log")
        ax2.set_xlim(0.0068, 0.44)
        ax2.set_ylim(0.45, 1.15)
        ax2.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax2.set_ylabel("Purity, Efficiency & Transfer Shape")
            handles = [l_rat, l_pur, l_eff, l_bg]
            ax2.legend(handles, [h.get_label() for h in handles], loc="lower left", fontsize=6.4)
            ax2.text(
                0.97, 0.96,
                f"Norm. Purity/$\\epsilon$ @0.371 = {p_over_e_norm[b_hi]:.3f}\n"
                f"$B_{{\\mathrm{{mix}}}}/\\mathrm{{Raw}}$ @0.371 = {bmix_frac[b_hi]:.1f}%",
                transform=ax2.transAxes, fontsize=6.9, ha="right", va="top",
                bbox=dict(boxstyle="round,pad=0.22", fc="#fff8f8", ec="#d49a9a", alpha=0.94),
            )
        else:
            ax2.text(
                0.04, 0.06,
                f"Norm. Purity/$\\epsilon$ @0.371 = {p_over_e_norm[b_hi]:.3f}\n"
                f"$B_{{\\mathrm{{mix}}}}/\\mathrm{{Raw}}$ @0.371 = {bmix_frac[b_hi]:.1f}%",
                transform=ax2.transAxes, fontsize=6.9, va="bottom",
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.72", alpha=0.93),
            )

    out_png = OUT_DIR / "Summary6_40to80_LargeDeltaR_ByCentrality_Diagnosis_BeforeWeighting.png"
    art_png = ARTIFACT_DIR / out_png.name
    fig.savefig(out_png, dpi=200)
    shutil.copy2(out_png, art_png)
    plt.close(fig)
    print(f"Saved Figure 1: {out_png}")


def extract_posterior_6cat(path: Path):
    """Compute P(pT_true | 40 < pT_reco < 80, Delta r band) in % across 6 explicit categories:
    [Unmatched, 5-20, 20-40, 40-80, 80-120, >120] GeV, for small [0.01,0.05] and large [0.20,0.40] Delta r.
    Also returns unfolded-vs-prior truth check for <40 GeV bins.
    """
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open {path}")
    mA = f.Get("selectedResponseMatrix")
    mM = f.Get("selectedResponseMeasured")
    mT = f.Get("retainedResponseTruth")
    m_ed = read_tvector(f, "MeasuredJetPtEdges")
    t_ed = read_tvector(f, "TruthJetPtEdges")
    dr_ed = read_tvector(f, "DeltaREdges")
    dr_c = 0.5 * (dr_ed[:-1] + dr_ed[1:])
    ndr = len(dr_c)
    mj40 = next(i for i in range(len(m_ed) - 1) if abs(m_ed[i] - 40.0) < 0.1)

    small_bins = [b for b in range(ndr) if 0.01 <= dr_c[b] <= 0.05]
    large_bins = [b for b in range(ndr) if 0.20 <= dr_c[b] <= 0.40]

    def band_probs(blist):
        tot_m = sum(float(mM.GetBinContent(mj40 * ndr + b + 1)) for b in blist)
        by_t = {}
        for tj in range(len(t_ed) - 1):
            s = sum(float(mA.GetBinContent(mj40 * ndr + b + 1, tj * ndr + k + 1)) for b in blist for k in range(ndr))
            by_t[(int(round(t_ed[tj])), int(round(t_ed[tj + 1])))] = s
        matched = sum(by_t.values())
        unm = max(0.0, tot_m - matched)
        c_5_20 = by_t.get((5, 10), 0.0) + by_t.get((10, 20), 0.0)
        c_20_40 = by_t.get((20, 40), 0.0) + by_t.get((20, 30), 0.0) + by_t.get((30, 40), 0.0)
        c_40_80 = by_t.get((40, 80), 0.0)
        c_80_120 = by_t.get((80, 120), 0.0)
        c_gt120 = sum(v for (lo, hi), v in by_t.items() if lo >= 120)
        arr = np.array([unm, c_5_20, c_20_40, c_40_80, c_80_120, c_gt120], dtype=float)
        return (arr / tot_m) * 100.0

    p_small = band_probs(small_bins)
    p_large = band_probs(large_bins)

    # Targeted check: explicit truth bins <40 GeV in N5/unfoldedCounts vs retainedResponseTruth
    hu = f.Get("N5/unfoldedCounts")
    truth_check = []
    for tj in range(len(t_ed) - 1):
        if t_ed[tj] < 120.1:
            u_sum = sum(float(hu.GetBinContent(tj * ndr + b + 1)) for b in range(ndr))
            p_sum = sum(float(mT.GetBinContent(tj * ndr + b + 1)) for b in range(ndr))
            truth_check.append((int(round(t_ed[tj])), int(round(t_ed[tj + 1])), u_sum, p_sum))

    f.Close()
    return p_small, p_large, m_ed, t_ed, truth_check


def annotate_bar_pair(ax, x_left, x_right, v_left, v_right, v_marker=None, clr_left="#a51818", clr_right="#124e82"):
    """Place non-overlapping percentage labels above a pair of adjacent bars."""
    if v_left < 0.5 and v_right < 0.5:
        return
    top_r = max(v_right, v_marker) if v_marker is not None else v_right
    close = abs(v_left - top_r) < 7.0 and v_left >= 0.5 and v_right >= 0.5
    if v_left >= 0.5:
        dy_l = 2.6 if not close else (7.2 if v_left >= top_r else 2.4)
        ax.text(x_left, v_left + dy_l, f"{v_left:.1f}%", ha="center", va="bottom",
                fontsize=6.5, color=clr_left, fontweight="bold")
    if v_right >= 0.5:
        dy_r = 3.0 if not close else (7.4 if top_r > v_left else 2.8)
        ax.text(x_right, top_r + dy_r, f"{v_right:.1f}%", ha="center", va="bottom",
                fontsize=6.5, color=clr_right, fontweight="bold")


def make_figure2_posterior_pt_true():
    """Figure 2: P(pT_true | 40 < pT_reco < 80, Delta r, c) before & after w_gen + angular tilt Delta P."""
    cat_labels = ["Unm.\n(fake)", "5–20\nGeV", "20–40\nGeV", "40–80\nGeV", "80–120\nGeV", ">120\nGeV"]
    idx = np.arange(len(cat_labels))
    bw = 0.36

    fig = plt.figure(figsize=(17.8, 12.2))
    gs = fig.add_gridspec(
        3, 4,
        height_ratios=[1.05, 1.05, 1.05],
        hspace=0.36,
        wspace=0.20,
        left=0.056,
        right=0.984,
        top=0.888,
        bottom=0.062,
    )
    fig.suptitle(
        r"Conditional Posterior $P(p_{\mathrm{T}}^{\mathrm{true}}\,|\,40 < p_{\mathrm{T}}^{\mathrm{reco}} < 80\;\mathrm{GeV},\,\Delta r,\,c)$ Before vs. After $w_{\mathrm{gen}}$ (with Unmatched Separated)",
        fontsize=12.4, fontweight="bold", y=0.962,
    )
    fig.text(
        0.5, 0.927,
        r"In OO 0–30%, BOTH Unmatched (+14 pp) and 20–40 GeV feed-in (+11–18 pp) jump after $w_{\mathrm{gen}}$, but ONLY 20–40 GeV feed-in drives the large-$\Delta r$ shape drop ($\Delta P = +9.9$ pp vs. Unmatched $-1.6$ pp)",
        ha="center", va="center", fontsize=9.0, color="0.25",
    )

    print("\n==================== FIGURE 2: P(pT_true | reco 40-80) & <40 GeV TARGETED CHECK ====================")
    for col, (sys_name, ctag, clbl, _, _, _) in enumerate(CHANNELS):
        p_old = LEGACY_BASE / f"unfolding_control/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root"
        p_py = WEIGHTED_BASE / f"unfolding_control_pythia/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root"
        p_new = WEIGHTED_BASE / f"unfolding_control_dataMatched/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root"

        s_old, l_old, _, _, _ = extract_posterior_6cat(p_old)
        s_py, l_py, _, _, _ = extract_posterior_6cat(p_py)
        s_new, l_new, m_ed, t_ed, t_chk = extract_posterior_6cat(p_new)

        d_old = l_old - s_old
        d_py = l_py - s_py
        d_new = l_new - s_new

        print(f"\n--- {clbl} (m_edges={list(m_ed[:6])}, t_edges={list(t_ed[:6])}) ---")
        print("  Categories: [Unm, 5-20, 20-40, 40-80, 80-120, >120] (%)")
        print(f"    Small Dr OLD(w=1) : {np.round(s_old, 1)}")
        print(f"    Small Dr After w  : {np.round(s_py, 1)}  (w*f: {np.round(s_new, 1)})")
        print(f"    Large Dr OLD(w=1) : {np.round(l_old, 1)}")
        print(f"    Large Dr After w  : {np.round(l_py, 1)}  (w*f: {np.round(l_new, 1)})")
        print(f"    Tilt (L-S) OLD    : {np.round(d_old, 1)} pp")
        print(f"    Tilt (L-S) After w: {np.round(d_py, 1)} pp  (w*f: {np.round(d_new, 1)} pp)")
        print("  Targeted check (N5 unfoldedCounts vs retainedResponseTruth prior):")
        for lo, hi, us, ps in t_chk:
            print(f"    truth [{lo:3d},{hi:3d}): unfolded={us:10.3e} | prior={ps:10.3e}")

        # --- Row 0: Small Delta r [0.01, 0.05] ---
        ax0 = fig.add_subplot(gs[0, col])
        ax0.bar(idx - bw / 2, s_old, width=bw, color="#d62728", alpha=0.80, edgecolor="#8c1616",
                hatch="///", lw=0.8, label=r"Before $w_{\mathrm{gen}}$ (OLD, $w_{\mathrm{gen}}=1$)")
        ax0.bar(idx + bw / 2, s_py, width=bw, color="#1f77b4", alpha=0.86, edgecolor="#144d75",
                lw=0.8, label=r"After $w_{\mathrm{gen}}$ (PYTHIA8)")
        ax0.plot(idx + bw / 2, s_new, "D", ms=4.0, color="#2ca02c", mec="#0f4d0f", mew=0.7, zorder=6,
                 label=r"After $w_{\mathrm{gen}}\cdot f(p_{\mathrm{T}})$ (NEW)")
        for bi in (0, 2, 3, 4):
            annotate_bar_pair(ax0, idx[bi] - bw / 2, idx[bi] + bw / 2, s_old[bi], s_py[bi], s_new[bi])
        ax0.set_ylim(0, 110)
        ax0.set_xticks(idx)
        ax0.set_xticklabels(cat_labels, fontsize=7.9)
        ax0.set_title(rf"{clbl} — Small $\Delta r \in [0.01, 0.05]$", fontsize=10.0, fontweight="bold")
        if col == 0:
            ax0.set_ylabel(r"$P(p_{\mathrm{T}}^{\mathrm{true}}\,|\,\mathrm{reco}\;40\text{–}80)$ [%]")
            ax0.legend(loc="upper left", fontsize=7.1)
        ax0.grid(axis="y", ls=":", alpha=0.45)

        # --- Row 1: Large Delta r [0.20, 0.40] ---
        ax1 = fig.add_subplot(gs[1, col])
        ax1.bar(idx - bw / 2, l_old, width=bw, color="#d62728", alpha=0.80, edgecolor="#8c1616",
                hatch="///", lw=0.8)
        ax1.bar(idx + bw / 2, l_py, width=bw, color="#1f77b4", alpha=0.86, edgecolor="#144d75", lw=0.8)
        ax1.plot(idx + bw / 2, l_new, "D", ms=4.0, color="#2ca02c", mec="#0f4d0f", mew=0.7, zorder=6)
        for bi in (0, 2, 3, 4):
            annotate_bar_pair(ax1, idx[bi] - bw / 2, idx[bi] + bw / 2, l_old[bi], l_py[bi], l_new[bi])
        ax1.set_ylim(0, 110)
        ax1.set_xticks(idx)
        ax1.set_xticklabels(cat_labels, fontsize=7.9)
        ax1.set_title(rf"{clbl} — Large $\Delta r \in [0.20, 0.40]$", fontsize=10.0, fontweight="bold")
        if col == 0:
            ax1.set_ylabel(r"$P(p_{\mathrm{T}}^{\mathrm{true}}\,|\,\mathrm{reco}\;40\text{–}80)$ [%]")
        ax1.grid(axis="y", ls=":", alpha=0.45)
        ax1.text(
            0.03, 0.95,
            f"After $w_{{\\mathrm{{gen}}}}$:\n"
            f"Unm: {l_old[0]:.1f}% → {l_py[0]:.1f}%\n"
            f"20–40: {l_old[2]:.1f}% → {l_py[2]:.1f}%",
            transform=ax1.transAxes, fontsize=6.8, va="top",
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.72", alpha=0.93),
        )

        # --- Row 2: Angular Tilt Delta P = P(large) - P(small) ---
        ax2 = fig.add_subplot(gs[2, col])
        ax2.axhline(0.0, color="0.25", lw=1.0, zorder=2)
        ax2.bar(idx - bw / 2, d_old, width=bw, color="#d62728", alpha=0.80, edgecolor="#8c1616",
                hatch="///", lw=0.8, label=r"Before $w_{\mathrm{gen}}$ (OLD)")
        ax2.bar(idx + bw / 2, d_py, width=bw, color="#1f77b4", alpha=0.86, edgecolor="#144d75",
                lw=0.8, label=r"After $w_{\mathrm{gen}}$ (PYTHIA8)")
        ax2.plot(idx + bw / 2, d_new, "D", ms=4.0, color="#2ca02c", mec="#0f4d0f", mew=0.7, zorder=6,
                 label=r"After $w_{\mathrm{gen}}\cdot f(p_{\mathrm{T}})$")

        for bi in (0, 2, 3, 4):
            for x_pos, val, v_mk, clr in [
                (idx[bi] - bw / 2, d_old[bi], None, "#a51818"),
                (idx[bi] + bw / 2, d_py[bi], d_new[bi], "#124e82"),
            ]:
                if abs(val) >= 0.8:
                    anchor = (max(val, v_mk) if val >= 0 else min(val, v_mk)) if v_mk is not None else val
                    va = "bottom" if val >= 0 else "top"
                    off = 0.75 if val >= 0 else -0.75
                    ax2.text(x_pos, anchor + off, f"{val:+.1f}", ha="center", va=va,
                             fontsize=6.5, color=clr, fontweight="bold")

        ax2.set_ylim(-14.5, 14.5)
        ax2.set_xticks(idx)
        ax2.set_xticklabels(cat_labels, fontsize=7.9)
        ax2.set_title(rf"{clbl} — Angular Tilt $\Delta P = P(\mathrm{{large}}) - P(\mathrm{{small}})$", fontsize=9.8, fontweight="bold")
        if col == 0:
            ax2.set_ylabel(r"$\Delta P = P(\mathrm{large}) - P(\mathrm{small})$ [pp]")
            ax2.legend(loc="upper right", fontsize=6.9)
        ax2.grid(axis="y", ls=":", alpha=0.45)
        ax2.text(
            0.03, 0.05,
            f"After $w_{{\\mathrm{{gen}}}}$ tilt:\n"
            f"20–40: {d_py[2]:+.1f} pp\n"
            f"Unm: {d_py[0]:+.1f} pp | 40–80: {d_py[3]:+.1f} pp",
            transform=ax2.transAxes, fontsize=6.7, va="bottom",
            bbox=dict(boxstyle="round,pad=0.21", fc="#f7fbff", ec="#8fb4d4", alpha=0.94),
        )

    out_png = OUT_DIR / "P_pTtrue_given_reco40to80_BeforeAfter_wgen_ByCentrality.png"
    art_png = ARTIFACT_DIR / out_png.name
    fig.savefig(out_png, dpi=200)
    shutil.copy2(out_png, art_png)
    plt.close(fig)
    print(f"\nSaved Figure 2: {out_png}")


def main():
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    make_figure1_before_weighting()
    make_figure2_posterior_pt_true()

    sys.stdout.flush()
    os._exit(0)


if __name__ == "__main__":
    main()
