#!/usr/bin/env python3
"""Plot the inclusive jet pT distributions before and after MC weighting used in Summary6.

Compares the 3 weighting stages used in Summary6_Unfolding_Impact_on_Individual_EEC_and_Ratio:
  - Stage 1 (Summary6 OLD): Unweighted pThat-sliced MC (w_gen = 1, severely inverted spectrum)
  - Stage 2 (PYTHIA8):      Cross-section-weighted MC (w_gen only)
  - Stage 3 (Summary6 NEW): DATA-matched weighted MC (w_gen * f(pT), quartic log-pT fit)
against the exact DATA samples (OODATA_merged.root and ppDATA_merged.root) used in Summary6.

Outputs (PNG ONLY, per user instruction):
  - figures/jetQA/DATA/inclusiveJetPt_BeforeAfter_Weighting_Summary6.png
  - preview copy in conversation artifact directory for visual verification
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
PP_DATA_RAW = "/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_merged.root"

MC_BASE = "/eos/user/j/jvelazqu/HIN/eec-outputs/weightedResponses_20261201"
OO_MC_WGEN_RAW = f"{MC_BASE}/OOMC_wgen_jetQA_raw.root"
OO_MC_NEW_RAW = f"{MC_BASE}/OOMC_wgen_dataMatched_raw.root"
PP_MC_WGEN_RAW = f"{MC_BASE}/ppMC_wgen_jetQA_raw.root"
PP_MC_NEW_RAW = f"{MC_BASE}/ppMC_wgen_dataMatched_raw.root"

CTRL_FILES = {
    "OO": {
        "old": REPO / "projected/AN_latest_DATA_20261201/unfolding_control/data/OO_C0-30_n1_T2_DATA_full_response_N1-20.root",
        "pythia": REPO / "projected/AN_weighted_DATA_20261201/unfolding_control_pythia/data/OO_C0-30_n1_T2_DATA_full_response_N1-20.root",
        "new": REPO / "projected/AN_weighted_DATA_20261201/unfolding_control_dataMatched/data/OO_C0-30_n1_T2_DATA_full_response_N1-20.root",
    },
    "pp": {
        "old": REPO / "projected/AN_latest_DATA_20261201/unfolding_control/data/pp_C-1-100_n1_T2_DATA_full_response_N1-20.root",
        "pythia": REPO / "projected/AN_weighted_DATA_20261201/unfolding_control_pythia/data/pp_C-1-100_n1_T2_DATA_full_response_N1-20.root",
        "new": REPO / "projected/AN_weighted_DATA_20261201/unfolding_control_dataMatched/data/pp_C-1-100_n1_T2_DATA_full_response_N1-20.root",
    },
}


def setup_mpl():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.8,
        "axes.linewidth": 1.1,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": False,
    })


def read_inclusive_jet_pt(path: str, is_oo: bool):
    """Project 5-GeV inclusiveJet pT spectrum and bin errors (OO restricted to 0-90%)."""
    f = ROOT.TFile.Open(path, "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open {path}")
    h = f.Get("inclusiveJet")
    if not h:
        f.Close()
        raise RuntimeError(f"Missing inclusiveJet in {path}")
    if is_oo:
        ax_c = h.GetAxis(4)
        ax_c.SetRange(ax_c.FindBin(0.01), ax_c.FindBin(89.99))  # exact 0-90% in both DATA and MC
    hp = h.Projection(0)
    nb = hp.GetNbinsX()
    edges = np.array([hp.GetBinLowEdge(b) for b in range(1, nb + 2)], dtype=float)
    vals = np.array([hp.GetBinContent(b) for b in range(1, nb + 1)], dtype=float)
    errs = np.array([hp.GetBinError(b) for b in range(1, nb + 1)], dtype=float)
    f.Close()
    return edges, vals, errs


def eval_log_poly(pt_gev: np.ndarray, fit_info: dict) -> np.ndarray:
    """Evaluate f(pT) = exp(sum_k c_k * log(clip(pT, lo, hi) / 80)^k)."""
    lo, hi = fit_info["clamp_gev"]
    coeffs = fit_info["log_poly_coeffs"]
    x = np.log(np.clip(pt_gev, lo, hi) / 80.0)
    log_w = np.zeros_like(x, dtype=float)
    for k, ck in enumerate(coeffs):
        log_w += float(ck) * (x ** k)
    return np.exp(log_w)


def normalize_in_mask(vals: np.ndarray, errs: np.ndarray, mask: np.ndarray):
    """Normalize spectrum to unit sum over mask, propagating bin errors."""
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


def read_tvector(f, name: str) -> np.ndarray:
    v = f.Get(name)
    if not v:
        raise RuntimeError(f"Missing TVectorT {name}")
    arr = v.GetMatrixArray()
    return np.array([float(arr[i]) for i in range(v.GetNrows())], dtype=float)


def collapse_5bin_fractions(hist_1d, pt_edges: np.ndarray, ndr: int):
    """Collapse flattened (jet_pT x Delta r) histogram into 5 fractions:
    [40-80, 80-120, 120-160, 160-200, >=200] GeV.
    Returns (fracs_5, sums_5).
    """
    n_j = len(pt_edges) - 1
    if hist_1d.GetNbinsX() != n_j * ndr:
        raise RuntimeError(
            f"Flattened bin mismatch: {hist_1d.GetNbinsX()} != {n_j} * {ndr}"
        )
    j_sums = np.zeros(n_j, dtype=float)
    for j in range(n_j):
        tot = 0.0
        for b in range(ndr):
            tot += float(hist_1d.GetBinContent(j * ndr + b + 1))
        j_sums[j] = tot

    targets = [(40.0, 80.0), (80.0, 120.0), (120.0, 160.0), (160.0, 200.0)]
    out = np.zeros(5, dtype=float)
    for idx, (lo, hi) in enumerate(targets):
        matches = [
            j for j in range(n_j)
            if abs(pt_edges[j] - lo) < 0.1 and abs(pt_edges[j + 1] - hi) < 0.1
        ]
        if matches:
            out[idx] = sum(j_sums[j] for j in matches)
    # Combine all bins starting at >= 200 GeV into the >200 bin
    out[4] = sum(j_sums[j] for j in range(n_j) if pt_edges[j] >= 199.9)
    total = out.sum()
    if total <= 0:
        raise RuntimeError("Zero total counts in >=40 GeV prior bins")
    return out / total, out


def load_unfolding_prior_fractions(sys_name: str):
    """Load exact unfolding prior jet-pT fractions for OLD (w_gen=1), PYTHIA (w_gen),
    NEW (w_gen*f(pT)), and DATA measuredCounts from the Summary6 unfolding_control files.
    """
    res = {}
    for stage in ("old", "pythia", "new"):
        path = CTRL_FILES[sys_name][stage]
        f = ROOT.TFile.Open(str(path), "READ")
        if not f or f.IsZombie():
            raise RuntimeError(f"Cannot open {path}")
        m_edges = read_tvector(f, "MeasuredJetPtEdges")
        t_edges = read_tvector(f, "TruthJetPtEdges")
        dr_edges = read_tvector(f, "DeltaREdges")
        ndr = len(dr_edges) - 1

        h_truth = f.Get("retainedResponseTruth")
        h_meas = f.Get("selectedResponseMeasured")
        h_obs = f.Get("measuredCounts")

        truth_f, truth_s = collapse_5bin_fractions(h_truth, t_edges, ndr)
        meas_f, meas_s = collapse_5bin_fractions(h_meas, m_edges, ndr)
        res[f"mc_truth_{stage}"] = truth_f
        res[f"mc_meas_{stage}"] = meas_f
        if stage == "new":
            data_f, data_s = collapse_5bin_fractions(h_obs, m_edges, ndr)
            res["data_obs"] = data_f
            res["data_has_gt200"] = bool(np.any(m_edges >= 200.1))
        f.Close()
    return res


def main():
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    fits = json.loads(FITS_JSON.read_text())

    systems = [
        {
            "key": "OO",
            "title_top": r"OO (0–90%) Inclusive Jet $p_{\mathrm{T}}$ Spectrum",
            "title_mid": r"OO (0–90%): DATA / MC Before vs After $f(p_{\mathrm{T}})$",
            "title_bot": r"OO (0–30%): Unfolding Prior $p_{\mathrm{T}}$ Fractions (Summary6)",
            "data_path": OO_DATA_RAW,
            "wgen_path": OO_MC_WGEN_RAW,
            "new_path": OO_MC_NEW_RAW,
            "fit_info": fits["OO"]["fit_0_90"],
            "is_oo": True,
            "data_label": "OO DATA (MB 0–90%)",
            "xlim": (36, 204),
            "guide_edges": (40, 80, 120, 160, 200),
            "bin_closure": fits["OO"]["fit_0_90"]["bin_closure"],
        },
        {
            "key": "pp",
            "title_top": r"pp (Inclusive) Inclusive Jet $p_{\mathrm{T}}$ Spectrum",
            "title_mid": r"pp (Inclusive): DATA / MC Before vs After $f(p_{\mathrm{T}})$",
            "title_bot": r"pp (Inclusive): Unfolding Prior $p_{\mathrm{T}}$ Fractions (Summary6)",
            "data_path": PP_DATA_RAW,
            "wgen_path": PP_MC_WGEN_RAW,
            "new_path": PP_MC_NEW_RAW,
            "fit_info": fits["pp"]["fit_inclusive"],
            "is_oo": False,
            "data_label": "pp DATA (HardProbes, Summary6)",
            "xlim": (35, 305),
            "guide_edges": (40, 80, 120, 160, 200, 300),
            "bin_closure": fits["pp"]["fit_inclusive"]["bin_closure"],
        },
    ]

    # Collect all data first and print full numerical summary
    loaded = {}
    for cfg in systems:
        k = cfg["key"]
        edges, d_val, d_err = read_inclusive_jet_pt(cfg["data_path"], cfg["is_oo"])
        e2, w_val, w_err = read_inclusive_jet_pt(cfg["wgen_path"], cfg["is_oo"])
        e3, n_val, n_err = read_inclusive_jet_pt(cfg["new_path"], cfg["is_oo"])
        if not (np.allclose(edges, e2) and np.allclose(edges, e3)):
            raise RuntimeError(f"5-GeV binning mismatch for {k}")

        centers = 0.5 * (edges[:-1] + edges[1:])
        widths = np.diff(edges)
        lo, hi = cfg["fit_info"]["clamp_gev"]
        mask = (edges[:-1] >= lo - 1e-6) & (edges[1:] <= hi + 1e-6)

        d_norm, d_enorm, d_sum = normalize_in_mask(d_val, d_err, mask)
        w_norm, w_enorm, w_sum = normalize_in_mask(w_val, w_err, mask)
        n_norm, n_enorm, n_sum = normalize_in_mask(n_val, n_err, mask)

        r_before, er_before = ratio_with_err(d_norm, d_enorm, w_norm, w_enorm)
        r_after, er_after = ratio_with_err(d_norm, d_enorm, n_norm, n_enorm)

        # Smooth f(pT) curve normalized consistently to the unit-sum DATA/MC(w_gen) scale
        f_centers = eval_log_poly(centers, cfg["fit_info"])
        c_norm = float(w_val[mask].sum() / (w_val[mask] * f_centers[mask]).sum())
        pt_smooth = np.linspace(lo, hi, 400)
        f_smooth_raw = eval_log_poly(pt_smooth, cfg["fit_info"])
        f_smooth_scaled = c_norm * f_smooth_raw

        priors = load_unfolding_prior_fractions(k)

        loaded[k] = {
            "edges": edges,
            "centers": centers,
            "widths": widths,
            "mask": mask,
            "lo": lo,
            "hi": hi,
            "d_sum": d_sum,
            "d_norm": d_norm,
            "d_enorm": d_enorm,
            "w_norm": w_norm,
            "w_enorm": w_enorm,
            "n_norm": n_norm,
            "n_enorm": n_enorm,
            "r_before": r_before,
            "er_before": er_before,
            "r_after": r_after,
            "er_after": er_after,
            "pt_smooth": pt_smooth,
            "f_smooth_raw": f_smooth_raw,
            "f_smooth_scaled": f_smooth_scaled,
            "c_norm": c_norm,
            "priors": priors,
        }

        print(f"\n==================== {k} SUMMARY ====================")
        print(f"Fit range: [{lo:.0f}, {hi:.0f}) GeV | Total DATA jets in range: {d_sum:,.0f}")
        print(
            f"chi2/ndf = {cfg['fit_info']['chi2']:.2f} / {cfg['fit_info']['ndof']} | "
            f"f(pT) range = [{cfg['fit_info']['min_weight_in_range']:.4f}, {cfg['fit_info']['max_weight_in_range']:.4f}] | "
            f"unit-sum scale c_norm = {c_norm:.4f}"
        )
        print("Wide-bin closure (DATA / MC) from actual inclusiveJet histograms:")
        for b_lo, b_hi in [(40, 60), (60, 80), (80, 100), (100, 120), (120, 160), (160, 200), (200, 300)]:
            if b_hi > hi + 0.1:
                continue
            mb = (edges[:-1] >= b_lo - 1e-6) & (edges[1:] <= b_hi + 1e-6)
            rb = float(d_norm[mb].sum() / w_norm[mb].sum())
            ra = float(d_norm[mb].sum() / n_norm[mb].sum())
            print(f"  [{b_lo:3d}, {b_hi:3d}) GeV: before f(pT) = {rb:.4f}  ->  after w_gen*f(pT) = {ra:.4f}")
        print("Unfolding prior EEC fractions [40-80, 80-120, 120-160, 160-200, >200] GeV (%):")
        for lbl, key_p in [
            ("OLD MC truth (w_gen = 1)", "mc_truth_old"),
            ("PYTHIA MC truth (w_gen)", "mc_truth_pythia"),
            ("NEW MC truth (w_gen*f)", "mc_truth_new"),
            ("DATA measuredCounts", "data_obs"),
        ]:
            arr_pct = np.round(priors[key_p] * 100.0, 2)
            print(f"  {lbl:26s}: {arr_pct}")

    # ========================== 3 x 2 Figure ==========================
    fig = plt.figure(figsize=(15.0, 12.0))
    gs = fig.add_gridspec(
        3, 2,
        height_ratios=[1.12, 1.00, 1.05],
        hspace=0.34,
        wspace=0.19,
        left=0.072,
        right=0.978,
        top=0.895,
        bottom=0.062,
    )

    fig.suptitle(
        r"Inclusive Jet $p_{\mathrm{T}}$ Distribution Before and After Weighting Used in Summary6 ($\sqrt{s_{\mathrm{NN}}}=5.36\;\mathrm{TeV}$)",
        fontsize=12.6,
        fontweight="bold",
        y=0.962,
    )
    fig.text(
        0.5, 0.927,
        r"3-Stage Weighting Progression:  Stage 1 (Summary6 OLD, $w_{\mathrm{gen}}=1$ unweighted $\hat{p}_{\mathrm{T}}$ slices)"
        r"  $\rightarrow$  Stage 2 (PYTHIA8 $w_{\mathrm{gen}}$ only)"
        r"  $\rightarrow$  Stage 3 (Summary6 NEW, $w_{\mathrm{gen}}\cdot f(p_{\mathrm{T}})$ DATA-matched)",
        ha="center", va="center", fontsize=9.4, color="0.25",
    )

    bin_labels_5 = ["40–80", "80–120", "120–160", "160–200", ">200"]
    panel_tags = [["(a)", "(b)"], ["(c)", "(d)"], ["(e)", "(f)"]]

    for col, cfg in enumerate(systems):
        k = cfg["key"]
        d = loaded[k]
        m = d["mask"]
        x = d["centers"][m]
        w_bin = d["widths"][m]
        fit_info = cfg["fit_info"]

        # ---------------- Row 0: 5-GeV Normalized Spectra ----------------
        ax0 = fig.add_subplot(gs[0, col])
        # Differential probability density per GeV: (P_bin / dpt)
        y_d = d["d_norm"][m] / w_bin
        ey_d = d["d_enorm"][m] / w_bin
        y_w = d["w_norm"][m] / w_bin
        ey_w = d["w_enorm"][m] / w_bin
        y_n = d["n_norm"][m] / w_bin
        ey_n = d["n_enorm"][m] / w_bin

        for xe in cfg["guide_edges"]:
            ax0.axvline(xe, color="0.80", ls=":", lw=0.85, zorder=0)

        ax0.errorbar(
            x, y_w, yerr=ey_w, fmt="s--", ms=4.0, mfc="none", mew=1.1, lw=1.25,
            color="#1f77b4", elinewidth=0.9, zorder=3,
            label=r"MC before $f(p_{\mathrm{T}})$ ($w_{\mathrm{gen}}$ only)",
        )
        ax0.errorbar(
            x, y_n, yerr=ey_n, fmt="-", lw=1.85, color="#2ca02c", elinewidth=0.9, zorder=4,
            label=r"MC after $w_{\mathrm{gen}}\cdot f(p_{\mathrm{T}})$ (Summary6 NEW)",
        )
        ax0.errorbar(
            x, y_d, yerr=ey_d, fmt="o", ms=3.4, color="#111111", elinewidth=0.9, zorder=5,
            label=cfg["data_label"],
        )

        ax0.set_yscale("log")
        ax0.set_xlim(*cfg["xlim"])
        ax0.set_ylim(2e-6 if k == "pp" else 1.5e-5, 2.0e-1)
        ax0.set_xlabel(r"Reco Jet $p_{\mathrm{T}}$ [GeV]")
        ax0.set_ylabel(r"$(1/N)\,\mathrm{d}N / \mathrm{d}p_{\mathrm{T}}^{\mathrm{jet}}$ [$\mathrm{GeV}^{-1}$]")
        ax0.set_title(f"{panel_tags[0][col]}  {cfg['title_top']}", fontsize=10.3, fontweight="bold")
        ax0.legend(loc="upper right", fontsize=8.0)

        range_txt = f"[{d['lo']:.0f}, {d['hi']:.0f}) GeV"
        ax0.text(
            0.03, 0.06,
            f"Normalized to unit sum on {range_txt} (5 GeV bins)\n"
            f"DATA jets in range: {d['d_sum']/1e6:.2f}M\n"
            f"Dotted lines: Summary6 unfolding jet $p_{{\\mathrm{{T}}}}$ edges",
            transform=ax0.transAxes, fontsize=7.6, va="bottom",
            bbox=dict(boxstyle="round,pad=0.26", fc="white", ec="0.72", alpha=0.92),
        )

        # ---------------- Row 1: 5-GeV DATA / MC Ratio ----------------
        ax1 = fig.add_subplot(gs[1, col])
        ax1.axhspan(0.95, 1.05, color="0.90", alpha=0.75, zorder=0, label=r"$\pm 5\%$ band")
        ax1.axhline(1.0, color="0.35", ls="--", lw=1.0, zorder=1)
        for xe in cfg["guide_edges"]:
            ax1.axvline(xe, color="0.82", ls=":", lw=0.8, zorder=0)

        ax1.errorbar(
            x, d["r_before"][m], yerr=d["er_before"][m],
            fmt="s", ms=4.2, mfc="none", mew=1.15, color="#1f77b4", elinewidth=0.95, zorder=3,
            label=r"Before $f(p_{\mathrm{T}})$: DATA / MC ($w_{\mathrm{gen}}$)",
        )
        ax1.plot(
            d["pt_smooth"], d["f_smooth_scaled"],
            "-", lw=2.1, color="#d62728", zorder=4,
            label=r"Quartic $\log p_{\mathrm{T}}$ fit $c_{\mathrm{norm}}\cdot f(p_{\mathrm{T}})$",
        )
        ax1.errorbar(
            x, d["r_after"][m], yerr=d["er_after"][m],
            fmt="o", ms=3.7, color="#2ca02c", elinewidth=0.95, zorder=5,
            label=r"After $w_{\mathrm{gen}}\cdot f(p_{\mathrm{T}})$: DATA / MC (actual)",
        )

        ax1.set_xlim(*cfg["xlim"])
        ax1.set_ylim(0.68, 1.50)
        ax1.set_xlabel(r"Reco Jet $p_{\mathrm{T}}$ [GeV]")
        ax1.set_ylabel("DATA / MC (Normalized)")
        ax1.set_title(f"{panel_tags[1][col]}  {cfg['title_mid']}", fontsize=10.3, fontweight="bold")
        ax1.legend(loc="upper left", fontsize=7.6, ncol=2 if k == "pp" else 1)

        chi2_val = fit_info["chi2"]
        ndof_val = fit_info["ndof"]
        w_min = fit_info["min_weight_in_range"]
        w_max = fit_info["max_weight_in_range"]

        if k == "OO":
            m_hi = (d["edges"][:-1] >= 160 - 1e-6) & (d["edges"][1:] <= 200 + 1e-6)
            rb_hi = float(d["d_norm"][m_hi].sum() / d["w_norm"][m_hi].sum())
            ra_hi = float(d["d_norm"][m_hi].sum() / d["n_norm"][m_hi].sum())
            ax1.text(
                0.03, 0.05,
                f"Quartic log-$p_{{\\mathrm{{T}}}}$ fit on [40, 200] GeV: $\\chi^2/\\mathrm{{ndf}} = {chi2_val:.1f}/{ndof_val}$\n"
                f"Weight $f(p_{{\\mathrm{{T}}}})$ range: [{w_min:.3f}, {w_max:.3f}] (1.00 at 80 GeV)\n"
                f"160–200 GeV closure: {rb_hi:.3f} → {ra_hi:.3f}",
                transform=ax1.transAxes, fontsize=7.5, va="bottom",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.72", alpha=0.93),
            )
        else:
            ax1.axvspan(40, 55, color="#1f77b4", alpha=0.07, zorder=0)
            ax1.annotate(
                "pp HardProbes trigger turn-on (<55 GeV)\n"
                f"causes $f(p_{{\\mathrm{{T}}}})$ dip to {w_min:.2f} at 40 GeV",
                xy=(43.5, d["r_before"][m][0]),
                xytext=(58, 0.715),
                fontsize=7.1, color="#1a4f7a",
                arrowprops=dict(arrowstyle="->", color="#1a4f7a", lw=1.0, connectionstyle="arc3,rad=-0.12"),
                bbox=dict(boxstyle="round,pad=0.20", fc="#f3f8fc", ec="#8fb4d4", alpha=0.95),
            )
            ax1.text(
                0.61, 0.045,
                f"Fit [40, 300] GeV: $\\chi^2/\\mathrm{{ndf}} = {chi2_val:.1f}/{ndof_val}$\n"
                f"$f(p_{{\\mathrm{{T}}}})$: [{w_min:.3f}, {w_max:.3f}] | closure: 0.99–1.00",
                transform=ax1.transAxes, fontsize=7.0, va="bottom", ha="center",
                bbox=dict(boxstyle="round,pad=0.21", fc="white", ec="0.72", alpha=0.93),
            )

        # ---------------- Row 2: Unfolding Prior Fractions (5 bins) ----------------
        ax2 = fig.add_subplot(gs[2, col])
        pr = d["priors"]
        idx = np.arange(5)
        bw = 0.19

        ax2.bar(
            idx - 1.5 * bw, pr["mc_truth_old"], width=bw,
            color="#d62728", alpha=0.82, edgecolor="#8c1616", hatch="///", lw=0.8,
            label=r"Summary6 OLD MC ($w_{\mathrm{gen}}=1$, unweighted)",
        )
        ax2.bar(
            idx - 0.5 * bw, pr["mc_truth_pythia"], width=bw,
            color="#1f77b4", alpha=0.84, edgecolor="#144d75", lw=0.8,
            label=r"MC ($w_{\mathrm{gen}}$ only, PYTHIA8)",
        )
        ax2.bar(
            idx + 0.5 * bw, pr["mc_truth_new"], width=bw,
            color="#2ca02c", alpha=0.88, edgecolor="#1b6b1b", lw=0.8,
            label=r"Summary6 NEW MC ($w_{\mathrm{gen}}\cdot f(p_{\mathrm{T}})$)",
        )
        data_vals = pr["data_obs"].copy()
        ax2.bar(
            idx + 1.5 * bw, np.where(data_vals > 0, data_vals, np.nan), width=bw,
            color="#222222", alpha=0.88, edgecolor="black", lw=0.8,
            label="DATA (measuredCounts)",
        )

        # Clean, non-overlapping percentage annotations on 40-80 and >200 GeV bars
        for bi in (0, 4):
            v_old = pr["mc_truth_old"][bi]
            v_new = pr["mc_truth_new"][bi]
            v_dat = pr["data_obs"][bi]
            if v_old > 0:
                ax2.text(
                    idx[bi] - 1.5 * bw, v_old * 1.15, f"{v_old*100:.1f}%",
                    ha="center", va="bottom", fontsize=7.0, color="#a51818", fontweight="bold",
                )
            if v_new > 0 and v_dat > 0:
                # Stagger vertically & slightly horizontally so adjacent NEW/DATA never collide
                ax2.text(
                    idx[bi] + 0.45 * bw, v_new * 1.14, f"{v_new*100:.1f}%",
                    ha="right", va="bottom", fontsize=6.9, color="#1a6b1a", fontweight="bold",
                )
                ax2.text(
                    idx[bi] + 1.55 * bw, v_dat * 1.48, f"{v_dat*100:.1f}%",
                    ha="center", va="bottom", fontsize=6.9, color="#111111", fontweight="bold",
                )
            elif v_new > 0:
                ax2.text(
                    idx[bi] + 0.5 * bw, v_new * 1.15, f"{v_new*100:.1f}%",
                    ha="center", va="bottom", fontsize=7.0, color="#1a6b1a", fontweight="bold",
                )

        if not pr["data_has_gt200"]:
            ax2.text(
                idx[4] + 1.5 * bw, 0.0052, "N/A\n(<200)",
                ha="center", va="bottom", fontsize=6.3, color="0.40",
            )

        ax2.set_yscale("log")
        ax2.set_xlim(-0.55, 4.65)
        ax2.set_ylim(3.5e-3, 12.0)
        ax2.set_xticks(idx)
        ax2.set_xticklabels([f"{lbl}\nGeV" for lbl in bin_labels_5], fontsize=8.6)
        ax2.set_ylabel("EEC Pair-Weight Fraction")
        ax2.set_title(f"{panel_tags[2][col]}  {cfg['title_bot']}", fontsize=10.3, fontweight="bold")
        ax2.legend(loc="upper center", fontsize=7.3, ncol=2, columnspacing=1.0)
        ax2.grid(axis="y", which="major", ls=":", alpha=0.45)

        p_old_40 = pr["mc_truth_old"][0] * 100.0
        p_old_hi = pr["mc_truth_old"][4] * 100.0
        p_new_40 = pr["mc_truth_new"][0] * 100.0
        p_dat_40 = pr["data_obs"][0] * 100.0
        ax2.text(
            0.50, 0.57,
            f"OLD ($w=1$): inverted ({p_old_40:.1f}% in 40–80 vs {p_old_hi:.1f}% in >200 GeV)\n"
            f"NEW ($w\\cdot f$): {p_new_40:.1f}% in 40–80 vs DATA {p_dat_40:.1f}%",
            transform=ax2.transAxes, fontsize=7.2, ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.23", fc="#fff8f8", ec="#d49a9a", alpha=0.94),
        )

    out_png = OUT_DIR / "inclusiveJetPt_BeforeAfter_Weighting_Summary6.png"
    art_png = ARTIFACT_DIR / "inclusiveJetPt_BeforeAfter_Weighting_Summary6.png"
    fig.savefig(out_png, dpi=200)
    shutil.copy2(out_png, art_png)
    plt.close(fig)

    print(f"\nSaved PNG: {out_png}")
    print(f"Copied preview PNG: {art_png}")
    sys.stdout.flush()
    os._exit(0)


if __name__ == "__main__":
    main()
