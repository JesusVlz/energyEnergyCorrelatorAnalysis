#!/usr/bin/env python3
"""Per-centrality inclusive jet pT weighting QA and Summary6 (40-80 GeV) large-Delta r diagnosis.

Produces two PNG-only figures (NO PDFs, per user standing instruction):
  1. figures/jetQA/DATA/inclusiveJetPt_BeforeAfter_Weighting_ByCentrality_OO.png
     - OO 0-30%, 30-50%, 50-90%: 5-GeV inclusiveJet spectra, DATA/MC before vs after shared 0-90% f(pT),
       and exact unfolding prior fractions (OLD w_gen=1, PYTHIA w_gen, NEW w_gen*f(pT), DATA).
  2. figures/jetQA/DATA/Summary6_40to80_LargeDeltaR_ByCentrality_Diagnosis.png
     - OO 0-30%, 30-50%, 50-90%, and pp at 40 < pT^jet < 80 GeV (n=1, pT_trk > 2 GeV):
       Row 0: Step-by-step Unfolded/Raw decomposition (OLD -> PYTHIA -> NEW inclusive -> K=1 -> K_fit).
       Row 1: Reco 40-80 GeV response-matrix composition vs Delta r (<40 feed-in, 40-80 purity, >80, fakes).
       Row 2: Purity(40-80) / Truth_Eff(40-80) transfer shape vs B_mix / Raw subtraction lever arm.

Read-only with respect to all existing ROOT and JSON inputs.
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

FITS_JSON = REPO / "projected/weighted_responses_20261201/jet_pt_weight_fits.json"

OO_DATA_RAW = "/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_merged.root"
MC_BASE = "/eos/user/j/jvelazqu/HIN/eec-outputs/weightedResponses_20261201"
OO_MC_WGEN_RAW = f"{MC_BASE}/OOMC_wgen_jetQA_raw.root"
OO_MC_NEW_RAW = f"{MC_BASE}/OOMC_wgen_dataMatched_raw.root"

LEGACY_BASE = REPO / "projected/AN_latest_DATA_20261201"
WEIGHTED_BASE = REPO / "projected/AN_weighted_DATA_20261201"

# Native AN reporting window: 1-based bins 5..27 -> 0-based indices 4..26 (Delta r in [0.0073, 0.398])
WIN = slice(4, 27)
ANCHOR_BIN = 14  # Delta r ~ 0.063 (mid-angle reference for Purity/Truth_Eff shape)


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


def read_oo_inclusive_jet_cent(path: str, clo: float, chi: float):
    """Project 5-GeV inclusiveJet pT spectrum for a given OO centrality interval [clo, chi]%."""
    f = ROOT.TFile.Open(path, "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open {path}")
    h = f.Get("inclusiveJet")
    if not h:
        f.Close()
        raise RuntimeError(f"Missing inclusiveJet in {path}")
    ax_c = h.GetAxis(4)
    ax_c.SetRange(ax_c.FindBin(clo), ax_c.FindBin(chi))
    hp = h.Projection(0)
    edges, vals, errs = th1_to_arrays(hp)
    f.Close()
    return edges, vals, errs


def eval_log_poly(pt_gev: np.ndarray, fit_info: dict) -> np.ndarray:
    lo, hi = fit_info["clamp_gev"]
    coeffs = fit_info["log_poly_coeffs"]
    x = np.log(np.clip(pt_gev, lo, hi) / 80.0)
    log_w = np.zeros_like(x, dtype=float)
    for k, ck in enumerate(coeffs):
        log_w += float(ck) * (x ** k)
    return np.exp(log_w)


def normalize_in_mask(vals, errs, mask):
    s = float(vals[mask].sum())
    if s <= 0:
        raise RuntimeError("Nonpositive normalization sum")
    return vals / s, errs / s, s


def ratio_with_err(num, e_num, den, e_den):
    r = np.full_like(num, np.nan, dtype=float)
    er = np.full_like(num, np.nan, dtype=float)
    ok = (num > 0) & (den > 0)
    r[ok] = num[ok] / den[ok]
    er[ok] = r[ok] * np.sqrt((e_num[ok] / num[ok]) ** 2 + (e_den[ok] / den[ok]) ** 2)
    return r, er


def collapse_5bin_fractions(hist_1d, pt_edges: np.ndarray, ndr: int):
    n_j = len(pt_edges) - 1
    if hist_1d.GetNbinsX() != n_j * ndr:
        raise RuntimeError(f"Flattened bin mismatch: {hist_1d.GetNbinsX()} != {n_j} * {ndr}")
    j_sums = np.array(
        [sum(float(hist_1d.GetBinContent(j * ndr + b + 1)) for b in range(ndr)) for j in range(n_j)],
        dtype=float,
    )
    targets = [(40.0, 80.0), (80.0, 120.0), (120.0, 160.0), (160.0, 200.0)]
    out = np.zeros(5, dtype=float)
    for idx, (lo, hi) in enumerate(targets):
        matches = [j for j in range(n_j) if abs(pt_edges[j] - lo) < 0.1 and abs(pt_edges[j + 1] - hi) < 0.1]
        if matches:
            out[idx] = sum(j_sums[j] for j in matches)
    out[4] = sum(j_sums[j] for j in range(n_j) if pt_edges[j] >= 199.9)
    return out / out.sum()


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


def load_prior_fractions(sys_name: str, ctag: str):
    paths = {
        "old": LEGACY_BASE / f"unfolding_control/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root",
        "pythia": WEIGHTED_BASE / f"unfolding_control_pythia/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root",
        "new": WEIGHTED_BASE / f"unfolding_control_dataMatched/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root",
    }
    res = {}
    for stage, p in paths.items():
        f = ROOT.TFile.Open(str(p), "READ")
        if not f or f.IsZombie():
            raise RuntimeError(f"Cannot open {p}")
        m_ed = read_tvector(f, "MeasuredJetPtEdges")
        t_ed = read_tvector(f, "TruthJetPtEdges")
        dr_ed = read_tvector(f, "DeltaREdges")
        ndr = len(dr_ed) - 1
        res[f"mc_{stage}"] = collapse_5bin_fractions(f.Get("retainedResponseTruth"), t_ed, ndr)
        if stage == "new":
            res["data"] = collapse_5bin_fractions(f.Get("measuredCounts"), m_ed, ndr)
        f.Close()
    return res


def make_figure1_oo_by_centrality(fits):
    """Figure 1: OO per-centrality (0-30%, 30-50%, 50-90%) inclusive jet pT weighting & priors."""
    fit_info = fits["OO"]["fit_0_90"]
    lo, hi = fit_info["clamp_gev"]
    cents = [
        ("OO 0–30%", "C0-30", 1.0, 29.0),
        ("OO 30–50%", "C30-50", 31.0, 49.0),
        ("OO 50–90%", "C50-90", 51.0, 89.0),
    ]

    fig = plt.figure(figsize=(16.4, 11.8))
    gs = fig.add_gridspec(
        3, 3,
        height_ratios=[1.10, 1.02, 1.05],
        hspace=0.34,
        wspace=0.22,
        left=0.062,
        right=0.982,
        top=0.892,
        bottom=0.060,
    )
    fig.suptitle(
        r"OO Inclusive Jet $p_{\mathrm{T}}$ Weighting by Centrality (0–30%, 30–50%, 50–90%) Used in Summary6 ($\sqrt{s_{\mathrm{NN}}}=5.36\;\mathrm{TeV}$)",
        fontsize=12.4, fontweight="bold", y=0.962,
    )
    fig.text(
        0.5, 0.927,
        r"Shared OO (0–90%) quartic $\log p_{\mathrm{T}}$ weight $f(p_{\mathrm{T}})$ closes $[40, 80)$ GeV to $1.00\pm 0.01$ in every centrality; residual centrality slope appears only at $p_{\mathrm{T}}>120$ GeV",
        ha="center", va="center", fontsize=9.2, color="0.25",
    )

    bin_labels_5 = ["40–80", "80–120", "120–160", "160–200", ">200"]
    guide_edges = (40, 80, 120, 160, 200)
    pt_smooth = np.linspace(lo, hi, 400)
    f_smooth_raw = eval_log_poly(pt_smooth, fit_info)

    print("\n==================== FIGURE 1: OO BY CENTRALITY ====================")
    for col, (clbl, ctag, clo, chi) in enumerate(cents):
        edges, d_val, d_err = read_oo_inclusive_jet_cent(OO_DATA_RAW, clo, chi)
        _, w_val, w_err = read_oo_inclusive_jet_cent(OO_MC_WGEN_RAW, clo, chi)
        _, n_val, n_err = read_oo_inclusive_jet_cent(OO_MC_NEW_RAW, clo, chi)
        centers = 0.5 * (edges[:-1] + edges[1:])
        widths = np.diff(edges)
        m = (edges[:-1] >= lo - 1e-6) & (edges[1:] <= hi + 1e-6)

        d_norm, d_enorm, d_sum = normalize_in_mask(d_val, d_err, m)
        w_norm, w_enorm, _ = normalize_in_mask(w_val, w_err, m)
        n_norm, n_enorm, _ = normalize_in_mask(n_val, n_err, m)

        r_bef, er_bef = ratio_with_err(d_norm, d_enorm, w_norm, w_enorm)
        r_aft, er_aft = ratio_with_err(d_norm, d_enorm, n_norm, n_enorm)

        f_c = eval_log_poly(centers, fit_info)
        c_norm = float(w_val[m].sum() / (w_val[m] * f_c[m]).sum())
        f_smooth_scaled = c_norm * f_smooth_raw

        priors = load_prior_fractions("OO", ctag)

        m40_80 = (edges[:-1] >= 40 - 1e-6) & (edges[1:] <= 80 + 1e-6)
        m160_200 = (edges[:-1] >= 160 - 1e-6) & (edges[1:] <= 200 + 1e-6)
        r40_b = float(d_norm[m40_80].sum() / w_norm[m40_80].sum())
        r40_a = float(d_norm[m40_80].sum() / n_norm[m40_80].sum())
        r160_b = float(d_norm[m160_200].sum() / w_norm[m160_200].sum())
        r160_a = float(d_norm[m160_200].sum() / n_norm[m160_200].sum())

        print(f"  {clbl} (DATA jets [40,200) = {d_sum:,.0f}):")
        print(f"    [40, 80)  closure: {r40_b:.4f} -> {r40_a:.4f}")
        print(f"    [160,200) closure: {r160_b:.4f} -> {r160_a:.4f}")
        print(f"    Prior 40-80 / >200: OLD={priors['mc_old'][0]*100:.1f}%/{priors['mc_old'][4]*100:.1f}% | NEW={priors['mc_new'][0]*100:.1f}%/{priors['mc_new'][4]*100:.1f}% | DATA={priors['data'][0]*100:.1f}%")

        x = centers[m]
        wb = widths[m]

        # --- Row 0: 5-GeV Spectra ---
        ax0 = fig.add_subplot(gs[0, col])
        for xe in guide_edges:
            ax0.axvline(xe, color="0.82", ls=":", lw=0.8, zorder=0)
        ax0.errorbar(x, w_norm[m] / wb, yerr=w_enorm[m] / wb, fmt="s--", ms=3.8, mfc="none", mew=1.05, lw=1.2,
                     color="#1f77b4", elinewidth=0.85, zorder=3, label=r"MC before $f(p_{\mathrm{T}})$ ($w_{\mathrm{gen}}$)")
        ax0.errorbar(x, n_norm[m] / wb, yerr=n_enorm[m] / wb, fmt="-", lw=1.8,
                     color="#2ca02c", elinewidth=0.85, zorder=4, label=r"MC after $w_{\mathrm{gen}}\cdot f(p_{\mathrm{T}})$")
        ax0.errorbar(x, d_norm[m] / wb, yerr=d_enorm[m] / wb, fmt="o", ms=3.2,
                     color="#111111", elinewidth=0.85, zorder=5, label=f"{clbl} DATA")
        ax0.set_yscale("log")
        ax0.set_xlim(36, 204)
        ax0.set_ylim(1.2e-5, 2.0e-1)
        ax0.set_xlabel(r"Reco Jet $p_{\mathrm{T}}$ [GeV]")
        if col == 0:
            ax0.set_ylabel(r"$(1/N)\,\mathrm{d}N / \mathrm{d}p_{\mathrm{T}}^{\mathrm{jet}}$ [$\mathrm{GeV}^{-1}$]")
        ax0.set_title(f"{clbl}: Inclusive Jet $p_{{\\mathrm{{T}}}}$ Spectrum", fontsize=10.2, fontweight="bold")
        ax0.legend(loc="upper right", fontsize=7.6)
        ax0.text(
            0.03, 0.06,
            f"DATA jets [40, 200) GeV: {d_sum/1e6:.2f}M\n"
            "Normalized to unit sum (5 GeV bins)",
            transform=ax0.transAxes, fontsize=7.4, va="bottom",
            bbox=dict(boxstyle="round,pad=0.23", fc="white", ec="0.72", alpha=0.92),
        )

        # --- Row 1: DATA / MC ---
        ax1 = fig.add_subplot(gs[1, col])
        ax1.axhspan(0.95, 1.05, color="0.90", alpha=0.75, zorder=0, label=r"$\pm 5\%$ band")
        ax1.axhline(1.0, color="0.35", ls="--", lw=1.0, zorder=1)
        for xe in guide_edges:
            ax1.axvline(xe, color="0.82", ls=":", lw=0.8, zorder=0)
        ax1.errorbar(x, r_bef[m], yerr=er_bef[m], fmt="s", ms=4.0, mfc="none", mew=1.1,
                     color="#1f77b4", elinewidth=0.9, zorder=3, label=r"Before $f(p_{\mathrm{T}})$: DATA / MC ($w_{\mathrm{gen}}$)")
        ax1.plot(pt_smooth, f_smooth_scaled, "-", lw=2.0, color="#d62728", zorder=4,
                 label=r"Shared 0–90% fit $c_{\mathrm{norm}}\cdot f(p_{\mathrm{T}})$")
        ax1.errorbar(x, r_aft[m], yerr=er_aft[m], fmt="o", ms=3.5,
                     color="#2ca02c", elinewidth=0.9, zorder=5, label=r"After $w_{\mathrm{gen}}\cdot f(p_{\mathrm{T}})$ (actual)")
        ax1.set_xlim(36, 204)
        ax1.set_ylim(0.65, 1.72)
        ax1.set_xlabel(r"Reco Jet $p_{\mathrm{T}}$ [GeV]")
        if col == 0:
            ax1.set_ylabel("DATA / MC (Normalized)")
        ax1.set_title(f"{clbl}: DATA / MC Before vs After $f(p_{{\\mathrm{{T}}}})$", fontsize=10.2, fontweight="bold")
        if col == 0:
            ax1.legend(loc="upper left", fontsize=7.3)
        ax1.text(
            0.03, 0.05,
            f"[40, 80) GeV: {r40_b:.3f} → {r40_a:.3f} (closed)\n"
            f"[160, 200) GeV: {r160_b:.3f} → {r160_a:.3f}",
            transform=ax1.transAxes, fontsize=7.5, va="bottom",
            bbox=dict(boxstyle="round,pad=0.24", fc="white", ec="0.72", alpha=0.93),
        )

        # --- Row 2: Unfolding Prior Fractions ---
        ax2 = fig.add_subplot(gs[2, col])
        idx = np.arange(5)
        bw = 0.19
        ax2.bar(idx - 1.5 * bw, priors["mc_old"], width=bw, color="#d62728", alpha=0.82,
                edgecolor="#8c1616", hatch="///", lw=0.8, label=r"OLD MC ($w_{\mathrm{gen}}=1$)")
        ax2.bar(idx - 0.5 * bw, priors["mc_pythia"], width=bw, color="#1f77b4", alpha=0.84,
                edgecolor="#144d75", lw=0.8, label=r"MC ($w_{\mathrm{gen}}$ only)")
        ax2.bar(idx + 0.5 * bw, priors["mc_new"], width=bw, color="#2ca02c", alpha=0.88,
                edgecolor="#1b6b1b", lw=0.8, label=r"NEW MC ($w_{\mathrm{gen}}\cdot f$)")
        dv = priors["data"].copy()
        ax2.bar(idx + 1.5 * bw, np.where(dv > 0, dv, np.nan), width=bw, color="#222222", alpha=0.88,
                edgecolor="black", lw=0.8, label="DATA (measured)")

        for bi in (0, 4):
            vo = priors["mc_old"][bi]
            vn = priors["mc_new"][bi]
            vd = priors["data"][bi]
            ax2.text(idx[bi] - 1.5 * bw, vo * 1.16, f"{vo*100:.1f}%", ha="center", va="bottom",
                     fontsize=6.8, color="#a51818", fontweight="bold")
            if vd > 0:
                ax2.text(idx[bi] + 0.45 * bw, vn * 1.15, f"{vn*100:.1f}%", ha="right", va="bottom",
                         fontsize=6.7, color="#1a6b1a", fontweight="bold")
                ax2.text(idx[bi] + 1.55 * bw, vd * 1.52, f"{vd*100:.1f}%", ha="center", va="bottom",
                         fontsize=6.7, color="#111111", fontweight="bold")
            else:
                ax2.text(idx[bi] + 0.5 * bw, vn * 1.16, f"{vn*100:.1f}%", ha="center", va="bottom",
                         fontsize=6.8, color="#1a6b1a", fontweight="bold")

        ax2.text(idx[4] + 1.5 * bw, 0.0052, "N/A\n(<200)", ha="center", va="bottom", fontsize=6.1, color="0.40")
        ax2.set_yscale("log")
        ax2.set_xlim(-0.55, 4.65)
        ax2.set_ylim(3.5e-3, 14.0)
        ax2.set_xticks(idx)
        ax2.set_xticklabels([f"{lbl}\nGeV" for lbl in bin_labels_5], fontsize=8.3)
        if col == 0:
            ax2.set_ylabel("EEC Pair-Weight Fraction")
        ax2.set_title(f"{clbl}: Unfolding Prior $p_{{\\mathrm{{T}}}}$ Fractions", fontsize=10.2, fontweight="bold")
        ax2.legend(loc="upper center", fontsize=7.0, ncol=2, columnspacing=0.9)
        ax2.grid(axis="y", which="major", ls=":", alpha=0.45)

        ax2.text(
            0.50, 0.56,
            f"OLD: {priors['mc_old'][0]*100:.1f}% (40–80) vs {priors['mc_old'][4]*100:.1f}% (>200)\n"
            f"NEW: {priors['mc_new'][0]*100:.1f}% vs DATA {priors['data'][0]*100:.1f}%",
            transform=ax2.transAxes, fontsize=7.0, ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.22", fc="#fff8f8", ec="#d49a9a", alpha=0.94),
        )

    out_png = OUT_DIR / "inclusiveJetPt_BeforeAfter_Weighting_ByCentrality_OO.png"
    art_png = ARTIFACT_DIR / out_png.name
    fig.savefig(out_png, dpi=200)
    shutil.copy2(out_png, art_png)
    plt.close(fig)
    print(f"Saved Figure 1: {out_png}")


def make_figure2_summary6_40to80_diagnosis():
    """Figure 2: Direct 4-column diagnosis of Summary6 middle-left (40-80 GeV, n=1, pT_trk > 2 GeV)."""
    k_old = load_k_factors(LEGACY_BASE / "background_iteration_derivation.json")
    k_py = load_k_factors(WEIGHTED_BASE / "bg_pythia/background_iteration_derivation.json")
    k_new = load_k_factors(WEIGHTED_BASE / "bg_dataMatched/background_iteration_derivation.json")

    channels = [
        ("OO", "C0-30", "OO 0–30%", 0, 0, True),
        ("OO", "C30-50", "OO 30–50%", 1, 0, True),
        ("OO", "C50-90", "OO 50–90%", 2, 0, True),
        ("pp", "C-1-100", "pp (Inclusive)", 0, 4, False),
    ]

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
        r"Why OO 0–30% Drops at Large $\Delta r$ in Summary6 Middle-Left ($40 < p_{\mathrm{T}}^{\mathrm{jet}} < 80\;\mathrm{GeV}$, $n=1$, $p_{\mathrm{T}}^{\mathrm{trk}} > 2\;\mathrm{GeV}$)",
        fontsize=12.6, fontweight="bold", y=0.962,
    )
    fig.text(
        0.5, 0.927,
        r"Monotonic centrality progression (0–30% $\rightarrow$ 30–50% $\rightarrow$ 50–90% $\rightarrow$ pp): driven by $w_{\mathrm{gen}}$ restoring steep $<40$ GeV upward feed-in + central $B_{\mathrm{mix}}/\mathrm{Raw}$ lever arm (NOT by $f(p_{\mathrm{T}})$)",
        ha="center", va="center", fontsize=9.1, color="0.25",
    )

    print("\n==================== FIGURE 2: SUMMARY6 40-80 GeV DIAGNOSIS ====================")
    for col, (sys_name, ctag, clbl, ic, joff, is_oo) in enumerate(channels):
        # Load raw DATA histograms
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

        stage_data = {}
        for stage, cdir, kmap in [
            ("old", LEGACY_BASE / "unfolding_control/data", k_old),
            ("pythia", WEIGHTED_BASE / "unfolding_control_pythia/data", k_py),
            ("new", WEIGHTED_BASE / "unfolding_control_dataMatched/data", k_new),
        ]:
            fu = ROOT.TFile.Open(str(cdir / f"{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root"), "READ")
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

            nx_a = mA.GetNbinsX()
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
                    # Apples-to-apples across OO and pp: probability truth 40-80 is reconstructed at reco >= 40 GeV
                    rec_t = sum(
                        float(mA.GetBinContent(mj_i * ndr + k + 1, col_t))
                        for mj_i in range(len(m_ed) - 1) if m_ed[mj_i] >= 39.9
                        for k in range(ndr)
                    )
                    eff40[b] = rec_t / tt
            fu.Close()

            ys = float(np.sum(u * w) / np.sum(raw * w))
            kv = kmap.get((sys_name, ctag, 1, "mixed", 5, 40))
            kv = float(kv) if kv is not None else 1.0
            q_u_inc = u / np.sum(u[WIN] * w[WIN])
            s_u_k1 = u - ys * bmix if is_oo else u.copy()
            s_u_kf = u - kv * ys * bmix if is_oo else u.copy()
            q_u_k1 = s_u_k1 / np.sum(s_u_k1[WIN] * w[WIN])
            q_u_kf = s_u_kf / np.sum(s_u_kf[WIN] * w[WIN])

            stage_data[stage] = {
                "kv": kv,
                "r_inc": q_u_inc / q_raw_inc,
                "r_k1": q_u_k1 / q_raw_sig,
                "r_kf": q_u_kf / q_raw_sig,
                "lt40": lt40,
                "in40": in40,
                "gt80": gt80,
                "fake": fake,
                "eff40": eff40,
            }

        sd_o = stage_data["old"]
        sd_p = stage_data["pythia"]
        sd_n = stage_data["new"]
        b_hi = 26  # Delta r = 0.371
        b_lo = 5   # Delta r = 0.011

        p_over_e = sd_n["in40"] / np.maximum(sd_n["eff40"], 1e-12)
        p_over_e_norm = p_over_e / p_over_e[ANCHOR_BIN]

        print(
            f"  {clbl:14s}: OLD={sd_o['r_kf'][b_hi]:.3f} | PYTHIA={sd_p['r_kf'][b_hi]:.3f} | "
            f"NEW U_inc={sd_n['r_inc'][b_hi]:.3f} | NEW K=1={sd_n['r_k1'][b_hi]:.3f} | "
            f"NEW final(K={sd_n['kv']:.3f})={sd_n['r_kf'][b_hi]:.3f} | "
            f"<40: {sd_n['lt40'][b_lo]*100:.1f}%->{sd_n['lt40'][b_hi]*100:.1f}% | "
            f"P/eff(0.37/0.063)={p_over_e_norm[b_hi]:.3f} | B_mix/Raw={bmix_frac[b_hi]:.1f}%"
        )

        # ==================== Row 0: Unfolded / Raw Step-by-Step ====================
        ax0 = fig.add_subplot(gs[0, col])
        ax0.axhspan(0.98, 1.02, color="0.91", alpha=0.75, zorder=0)
        ax0.axhline(1.0, color="0.35", ls=":", lw=1.0, zorder=1)
        ax0.plot(dr_w, sd_o["r_kf"][WIN], "--", lw=1.45, color="#d62728", alpha=0.85,
                 label=r"OLD ($w_{\mathrm{gen}}=1$) final")
        ax0.plot(dr_w, sd_p["r_kf"][WIN], ":", lw=2.0, color="#1f77b4", zorder=4,
                 label=r"PYTHIA ($w_{\mathrm{gen}}$ only) final")
        ax0.plot(dr_w, sd_n["r_inc"][WIN], "-.", lw=1.6, color="#7b3294", zorder=3,
                 label=r"NEW inclusive ($U_{\mathrm{inc}}/\mathrm{Raw}_{\mathrm{inc}}$)")
        if is_oo:
            ax0.plot(dr_w, sd_n["r_k1"][WIN], "-", lw=1.25, color="#ff7f0e", alpha=0.90, zorder=3,
                     label=r"NEW signal ($K=1$, +bg lever)")
        ax0.plot(dr_w, sd_n["r_kf"][WIN], "o-", ms=3.2, lw=1.8, color="#b2182b", zorder=5,
                 label=r"NEW final (Summary6, $K_{\mathrm{fit}}$)")

        ax0.set_xscale("log")
        ax0.set_xlim(0.0068, 0.44)
        ax0.set_ylim(0.84, 1.21)
        ax0.set_title(f"{clbl}", fontsize=10.8, fontweight="bold")
        if col == 0:
            ax0.set_ylabel(r"Unfolded / Raw ($\hat{S}_{\mathrm{unf}} / \hat{S}_{\mathrm{Raw}}$)")
            ax0.legend(loc="upper right", fontsize=6.7)
        else:
            ax0.tick_params(labelleft=True)

        if is_oo:
            txt0 = (
                f"At $\\Delta r=0.371$:\n"
                f"OLD ($w=1$): {sd_o['r_kf'][b_hi]:.3f} | PYTHIA ($w$): {sd_p['r_kf'][b_hi]:.3f}\n"
                f"NEW $U_{{\\mathrm{{inc}}}}$: {sd_n['r_inc'][b_hi]:.3f} | $K=1$: {sd_n['r_k1'][b_hi]:.3f}\n"
                f"NEW final ($K={sd_n['kv']:.2f}$): {sd_n['r_kf'][b_hi]:.3f}"
            )
        else:
            txt0 = (
                f"At $\\Delta r=0.371$ (unsubtracted):\n"
                f"OLD ($w=1$): {sd_o['r_kf'][b_hi]:.3f} | PYTHIA ($w$): {sd_p['r_kf'][b_hi]:.3f}\n"
                f"NEW final ($w\\cdot f$): {sd_n['r_kf'][b_hi]:.3f}"
            )
        ax0.text(
            0.03, 0.04, txt0,
            transform=ax0.transAxes, fontsize=6.8, va="bottom",
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.72", alpha=0.93),
        )

        # ==================== Row 1: Response Composition ====================
        ax1 = fig.add_subplot(gs[1, col])
        ax1.plot(dr_w, sd_n["in40"][WIN] * 100.0, "o-", ms=2.8, lw=1.7, color="#2ca02c",
                 label=r"NEW Truth 40–80 (Purity)")
        ax1.plot(dr_w, sd_n["lt40"][WIN] * 100.0, "s-", ms=2.8, lw=1.7, color="#d62728",
                 label=r"NEW Truth $<40$ GeV feed-in")
        ax1.plot(dr_w, sd_o["lt40"][WIN] * 100.0, "--", lw=1.45, color="#d62728", alpha=0.75,
                 label=r"OLD ($w=1$) Truth $<40$ GeV")
        ax1.plot(dr_w, sd_n["fake"][WIN] * 100.0, "^-", ms=2.7, lw=1.45, color="#ff7f0e",
                 label=r"NEW Fake / unmatched reco")
        ax1.plot(dr_w, sd_n["gt80"][WIN] * 100.0, "-", lw=1.35, color="#1f77b4",
                 label=r"NEW Truth $>80$ GeV migr.")

        ax1.set_xscale("log")
        ax1.set_xlim(0.0068, 0.44)
        ax1.set_ylim(0, 108)
        if col == 0:
            ax1.set_ylabel("Reco 40–80 Composition [%]")
            ax1.legend(loc="upper center", fontsize=6.5, ncol=2, columnspacing=0.8)
        ax1.grid(axis="y", ls=":", alpha=0.4)

        d_lt = (sd_n["lt40"][b_hi] - sd_n["lt40"][b_lo]) * 100.0
        ax1.text(
            0.50, 0.44,
            f"NEW $<40$ GeV feed-in: {sd_n['lt40'][b_lo]*100:.1f}% → {sd_n['lt40'][b_hi]*100:.1f}% (+{d_lt:.1f} pp)\n"
            f"Purity@0.371: {sd_n['in40'][b_hi]*100:.1f}% | Fake: {sd_n['fake'][b_hi]*100:.1f}%",
            transform=ax1.transAxes, fontsize=6.8, ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.22", fc="#fffaf5", ec="#d8b08c", alpha=0.94),
        )

        # ==================== Row 2: Purity/Truth_Eff vs B_mix/Raw ====================
        ax2 = fig.add_subplot(gs[2, col])
        ax2_r = ax2.twinx()

        # Right axis: B_mix / Raw shaded area in lower band
        ax2_r.fill_between(dr_w, 0.0, bmix_frac[WIN], color="#6b7280", alpha=0.22, zorder=1)
        l_bg, = ax2_r.plot(dr_w, bmix_frac[WIN], "-", lw=1.25, color="#4b5563", zorder=2,
                           label=r"$B_{\mathrm{mix}}/\mathrm{Raw}$ (right axis)")
        ax2_r.set_ylim(0, 52)
        ax2_r.tick_params(axis="y", colors="#4b5563", labelsize=8.0)
        if col == 3:
            ax2_r.set_ylabel(r"$B_{\mathrm{mix}} / \mathrm{Raw}$ [%]", color="#4b5563")
        else:
            ax2_r.set_yticklabels([])

        # Left axis: Purity, Truth_Eff, and Normalized Purity/Truth_Eff
        ax2.axhline(1.0, color="0.35", ls=":", lw=1.0, zorder=2)
        l_pur, = ax2.plot(dr_w, sd_n["in40"][WIN], "-", lw=1.45, color="#2ca02c", zorder=3,
                          label="Purity(40–80)")
        l_eff, = ax2.plot(dr_w, sd_n["eff40"][WIN], "--", lw=1.45, color="#1f77b4", zorder=3,
                          label=r"Eff. $\epsilon(\mathrm{reco}\geq 40\,|\,40\text{–}80)$")
        l_rat, = ax2.plot(dr_w, p_over_e_norm[WIN], "o-", ms=3.0, lw=1.9, color="#111111", zorder=5,
                          label=r"Norm. Purity/$\epsilon$ (ref $\Delta r=0.063$)")

        ax2.set_xscale("log")
        ax2.set_xlim(0.0068, 0.44)
        ax2.set_ylim(0.45, 1.15)
        ax2.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax2.set_ylabel("Purity, Efficiency & Transfer Shape")
            handles = [l_rat, l_pur, l_eff, l_bg]
            labels = [h.get_label() for h in handles]
            ax2.legend(handles, labels, loc="lower left", fontsize=6.5)

        if col > 0:
            ax2.text(
                0.04, 0.06,
                f"Norm. Purity/$\\epsilon$ @0.371 = {p_over_e_norm[b_hi]:.3f}\n"
                f"$B_{{\\mathrm{{mix}}}}/\\mathrm{{Raw}}$ @0.371 = {bmix_frac[b_hi]:.1f}%",
                transform=ax2.transAxes, fontsize=6.9, va="bottom",
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.72", alpha=0.93),
            )
        else:
            ax2.text(
                0.97, 0.96,
                f"Norm. Purity/$\\epsilon$ @0.371 = {p_over_e_norm[b_hi]:.3f}\n"
                f"$B_{{\\mathrm{{mix}}}}/\\mathrm{{Raw}}$ @0.371 = {bmix_frac[b_hi]:.1f}%",
                transform=ax2.transAxes, fontsize=6.9, ha="right", va="top",
                bbox=dict(boxstyle="round,pad=0.22", fc="#fff8f8", ec="#d49a9a", alpha=0.94),
            )

    out_png = OUT_DIR / "Summary6_40to80_LargeDeltaR_ByCentrality_Diagnosis.png"
    art_png = ARTIFACT_DIR / out_png.name
    fig.savefig(out_png, dpi=200)
    shutil.copy2(out_png, art_png)
    plt.close(fig)
    print(f"Saved Figure 2: {out_png}")


def main():
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    fits = json.loads(FITS_JSON.read_text())
    make_figure1_oo_by_centrality(fits)
    make_figure2_summary6_40to80_diagnosis()

    sys.stdout.flush()
    os._exit(0)


if __name__ == "__main__":
    main()
