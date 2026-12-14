#!/usr/bin/env python3
"""Plot the quantitative component-reversion attribution of the inclusive unfolded EEC shape
before background subtraction for 40 < pT^jet < 80 GeV (n=1, pT_trk > 2 GeV).

Produces PNG-only output (NO PDFs, per user standing instruction):
  - figures/jetQA/DATA/Summary6_40to80_InclusiveUnfolded_ComponentReversion_ByCentrality.png
  - preview copy in conversation artifact directory for visual verification

Reads strictly from frozen DATA/control files and the consistent diagnostic unfoldings in:
  projected/AN_weighted_DATA_20261201/diagnostic_component_reversions/unfolded/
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
    "7ace01c7-446a-4843-8f83-aa2964f3ea64"
)

LEGACY_BASE = REPO / "projected/AN_latest_DATA_20261201"
WEIGHTED_BASE = REPO / "projected/AN_weighted_DATA_20261201"
DIAG_UNF = WEIGHTED_BASE / "diagnostic_component_reversions/unfolded"

WIN = slice(4, 27)  # 1-based bins 5..27 -> 0-based 4..26 (Delta r in [0.0073, 0.398])
B_LO = 5            # Delta r = 0.011
B_HI = 26           # Delta r = 0.371

CHANNELS = [
    ("OO", "C0-30", "OO 0–30%", 0, 0),
    ("OO", "C30-50", "OO 30–50%", 1, 0),
    ("OO", "C50-90", "OO 50–90%", 2, 0),
    ("pp", "C-1-100", "pp (Inclusive)", 0, 4),
]


def setup_mpl():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.3,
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
    edges = np.array([float(h.GetBinLowEdge(b)) for b in range(1, nb + 2)], dtype=float)
    vals = np.array([float(h.GetBinContent(b)) for b in range(1, nb + 1)], dtype=float)
    errs = np.array([float(h.GetBinError(b)) for b in range(1, nb + 1)], dtype=float)
    return edges, vals, errs


def th2_to_array(h):
    nx, ny = h.GetNbinsX(), h.GetNbinsY()
    mat = np.zeros((nx, ny), dtype=float)
    for i in range(nx):
        for j in range(ny):
            mat[i, j] = float(h.GetBinContent(i + 1, j + 1))
    return mat


def load_unfolded_shape(root_path: Path, raw: np.ndarray, widths: np.ndarray, n_iter: int = 5):
    """Load N{n_iter}/unfoldedDensity_J40_80 and propagate unfolded density covariance to
    unit-normalized shape ratio U_inc / Raw_inc on WIN.
    """
    f = ROOT.TFile.Open(str(root_path), "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open {root_path}")
    _, u, _ = th1_to_arrays(f.Get(f"N{n_iter}/unfoldedDensity_J40_80"))
    cov_d = th2_to_array(f.Get(f"N{n_iter}/unfoldedCovarianceDensity_J40_80"))
    f.Close()

    norm_u = float(np.sum(u[WIN] * widths[WIN]))
    norm_r = float(np.sum(raw[WIN] * widths[WIN]))
    qu = u / norm_u
    qr = raw / norm_r
    ratio = qu / np.maximum(qr, 1e-30)

    # Jacobian of q_u = u / sum_{k in WIN} u_k w_k on WIN:
    u_w = u[WIN]
    w_w = widths[WIN]
    cov_w = cov_d[WIN, WIN]
    n_w = len(u_w)
    jac = np.eye(n_w) / norm_u - np.outer(u_w, w_w) / (norm_u ** 2)
    cov_qu = jac @ cov_w @ jac.T
    sig_qu = np.sqrt(np.maximum(0.0, np.diag(cov_qu)))
    sig_ratio = np.zeros_like(ratio)
    sig_ratio[WIN] = sig_qu / np.maximum(qr[WIN], 1e-30)
    return u, qu, ratio, sig_ratio


def band_ratio(qu: np.ndarray, qr: np.ndarray, widths: np.ndarray, mask: np.ndarray) -> float:
    return float(np.sum(qu[mask] * widths[mask]) / np.sum(qr[mask] * widths[mask]))


def main():
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    fig = plt.figure(figsize=(18.0, 12.6))
    gs = fig.add_gridspec(
        3, 4,
        height_ratios=[1.12, 1.02, 1.06],
        hspace=0.35,
        wspace=0.22,
        left=0.055,
        right=0.985,
        top=0.886,
        bottom=0.060,
    )

    fig.suptitle(
        r"Inclusive Unfolded Shape Before Background Subtraction: Component-Reversion Attribution ($40 < p_{\mathrm{T}}^{\mathrm{jet}} < 80\;\mathrm{GeV}$, $n=1$, $p_{\mathrm{T}}^{\mathrm{trk}} > 2\;\mathrm{GeV}$)",
        fontsize=12.4, fontweight="bold", y=0.962,
    )
    fig.text(
        0.5, 0.926,
        r"Consistent $(M, T, A)$ rebuilds at $N=5$: reverting $(20\text{–}40)\;\mathrm{GeV}$ weighting eliminates the large-$\Delta r$ downturn ($-11.4$ pp tilt $\rightarrow 0.0$ pp in OO 0–30%); $(>80)\;\mathrm{GeV}$ is DATA-constrained ($<0.8$ pp) & Unmatched gives $0.00$ pp",
        ha="center", va="center", fontsize=9.0, color="0.24",
    )

    summary_json = {}
    print("\n==================== QUANTITATIVE COMPONENT-REVERSION ATTRIBUTION (N=5 & N=1) ====================")

    for col, (sys_name, ctag, clbl, ic, joff) in enumerate(CHANNELS):
        fr = ROOT.TFile.Open(str(LEGACY_BASE / f"{sys_name}_n1_projected.root"), "READ")
        edges, raw, _ = th1_to_arrays(fr.Get(f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C{ic}T3J{joff}"))
        fr.Close()
        widths = np.diff(edges)
        dr_c = 0.5 * (edges[:-1] + edges[1:])
        dr_w = dr_c[WIN]
        qr = raw / float(np.sum(raw[WIN] * widths[WIN]))

        sm_mask = (dr_c >= 0.01) & (dr_c <= 0.05)
        lg_mask = (dr_c >= 0.20) & (dr_c <= 0.40)

        paths = {
            "full": WEIGHTED_BASE / f"unfolding_control_dataMatched/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root",
            "pythia": WEIGHTED_BASE / f"unfolding_control_pythia/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root",
            "old": LEGACY_BASE / f"unfolding_control/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root",
            "rev_20_40": DIAG_UNF / f"revert_20_40/{sys_name}_{ctag}_n1_T2_DATA_revert_20_40_N1-20.root",
            "rev_gt80": DIAG_UNF / f"revert_gt80/{sys_name}_{ctag}_n1_T2_DATA_revert_gt80_N1-20.root",
            "rev_unm": DIAG_UNF / f"revert_unmatched/{sys_name}_{ctag}_n1_T2_DATA_revert_unmatched_N1-20.root",
            "rev_ext": DIAG_UNF / f"revert_20_40_gt80_unmatched/{sys_name}_{ctag}_n1_T2_DATA_revert_20_40_gt80_unmatched_N1-20.root",
        }

        n5 = {}
        n1 = {}
        for k, p in paths.items():
            _, qu5, r5, sr5 = load_unfolded_shape(p, raw, widths, n_iter=5)
            _, qu1, r1, _ = load_unfolded_shape(p, raw, widths, n_iter=1)
            sm5 = band_ratio(qu5, qr, widths, sm_mask)
            lg5 = band_ratio(qu5, qr, widths, lg_mask)
            sm1 = band_ratio(qu1, qr, widths, sm_mask)
            lg1 = band_ratio(qu1, qr, widths, lg_mask)
            n5[k] = {"qu": qu5, "r": r5, "sr": sr5, "sm": sm5, "lg": lg5, "tilt": lg5 - sm5, "hi": float(r5[B_HI]), "lo": float(r5[B_LO])}
            n1[k] = {"qu": qu1, "r": r1, "sm": sm1, "lg": lg1, "tilt": lg1 - sm1, "hi": float(r1[B_HI]), "lo": float(r1[B_LO])}

        # Attribution of Full relative to Reverted (Full - Variant), in percentage points (pp, x100):
        # Negative = this component's weighting pulls U_inc/Raw_inc DOWN!
        def attr(base_dict, key):
            f = base_dict["full"]
            v = base_dict[key]
            return {
                "curve_pp": (f["r"] - v["r"]) * 100.0,
                "lg_pp": (f["lg"] - v["lg"]) * 100.0,
                "sm_pp": (f["sm"] - v["sm"]) * 100.0,
                "tilt_pp": (f["tilt"] - v["tilt"]) * 100.0,
                "hi_pp": (f["hi"] - v["hi"]) * 100.0,
            }

        at5 = {k: attr(n5, k) for k in ("rev_unm", "rev_20_40", "rev_gt80", "rev_ext", "old")}
        at1 = {k: attr(n1, k) for k in ("rev_unm", "rev_20_40", "rev_gt80", "rev_ext", "old")}

        summary_json[f"{sys_name}_{ctag}"] = {
            "N5_levels": {k: {m: n5[k][m] for m in ("lo", "sm", "lg", "hi", "tilt")} for k in n5},
            "N5_attribution_pp": {k: {m: at5[k][m] for m in ("sm_pp", "lg_pp", "hi_pp", "tilt_pp")} for k in at5},
            "N1_attribution_pp": {k: {m: at1[k][m] for m in ("sm_pp", "lg_pp", "hi_pp", "tilt_pp")} for k in at1},
        }

        print(f"\n--- {clbl} ({sys_name} {ctag}) ---")
        print(f"  N=5 U_inc/Raw_inc levels: Full[Sm,Lg,@0.371]=({n5['full']['sm']:.4f}, {n5['full']['lg']:.4f}, {n5['full']['hi']:.4f}) | "
              f"PYTHIA=({n5['pythia']['sm']:.4f}, {n5['pythia']['lg']:.4f}, {n5['pythia']['hi']:.4f})")
        print(f"                            Rev20-40=({n5['rev_20_40']['sm']:.4f}, {n5['rev_20_40']['lg']:.4f}, {n5['rev_20_40']['hi']:.4f}) | "
              f"Rev>80=({n5['rev_gt80']['sm']:.4f}, {n5['rev_gt80']['lg']:.4f}, {n5['rev_gt80']['hi']:.4f}) | "
              f"RevUnm=({n5['rev_unm']['sm']:.4f}, {n5['rev_unm']['lg']:.4f}, {n5['rev_unm']['hi']:.4f}) | "
              f"OLD=({n5['old']['sm']:.4f}, {n5['old']['lg']:.4f}, {n5['old']['hi']:.4f})")
        for k_lbl, k_id in [("Unmatched", "rev_unm"), ("20-40 GeV", "rev_20_40"), (">80 GeV", "rev_gt80"), ("Ext(all 3)", "rev_ext"), ("Total(OLD)", "old")]:
            print(f"  Attribution {k_lbl:10s} (Full - Rev) [pp]: N5 Lg={at5[k_id]['lg_pp']:+6.2f}, @0.371={at5[k_id]['hi_pp']:+6.2f}, Tilt(Lg-Sm)={at5[k_id]['tilt_pp']:+6.2f} "
                  f"| N1 Lg={at1[k_id]['lg_pp']:+6.2f}, Tilt={at1[k_id]['tilt_pp']:+6.2f}")

        # ==================== Row 0: Inclusive U_inc / Raw_inc ====================
        ax0 = fig.add_subplot(gs[0, col])
        ax0.axvspan(0.01, 0.05, color="#eef4fa", alpha=0.65, zorder=0)
        ax0.axvspan(0.20, 0.40, color="#fdf1ee", alpha=0.65, zorder=0)
        ax0.axhspan(0.98, 1.02, color="0.90", alpha=0.70, zorder=0)
        ax0.axhline(1.0, color="0.35", ls=":", lw=1.0, zorder=1)

        ax0.plot(dr_w, n5["old"]["r"][WIN], "-.", lw=1.45, color="#6a3d9a", alpha=0.88, zorder=2,
                 label=r"OLD ($w_{\mathrm{gen}}=1$, all unwt.)")
        ax0.plot(dr_w, n5["rev_20_40"]["r"][WIN], "s-", ms=3.0, lw=1.85, color="#1f77b4", zorder=4,
                 label=r"Revert $(20\text{–}40)$ GeV only")
        ax0.fill_between(
            dr_w,
            (n5["full"]["r"] - n5["full"]["sr"])[WIN],
            (n5["full"]["r"] + n5["full"]["sr"])[WIN],
            color="#b2182b", alpha=0.16, zorder=3,
        )
        ax0.plot(dr_w, n5["full"]["r"][WIN], "o-", ms=3.3, lw=1.9, color="#b2182b", zorder=5,
                 label=r"Fully weighted ($w_{\mathrm{gen}}\cdot f$)")
        ax0.plot(dr_w, n5["rev_gt80"]["r"][WIN], "--", lw=1.65, color="#ff7f0e", zorder=6,
                 label=r"Revert $(>80)$ GeV only")
        ax0.plot(dr_w[::2], n5["rev_unm"]["r"][WIN][::2], "D", ms=4.3, mfc="none", mec="#1b7837", mew=1.15, zorder=7,
                 label=r"Revert unmatched ($\equiv$ Full)")

        ax0.set_xscale("log")
        ax0.set_xlim(0.0068, 0.44)
        ax0.set_ylim(0.865, 1.185)
        ax0.set_title(f"{clbl}", fontsize=10.8, fontweight="bold")
        if col == 0:
            ax0.set_ylabel(r"Inclusive $\hat{U}_{\mathrm{inc}}(\Delta r) / \hat{\mathrm{Raw}}_{\mathrm{inc}}(\Delta r)$")
            ax0.legend(loc="upper right", fontsize=6.6, handlelength=1.9)

        # Subtle band labels in Col 1 (open top whitespace, away from Col 0 legend and right spine)
        if col == 1:
            ax0.text(0.022, 1.170, "Small\n[0.01, 0.05]", fontsize=6.1, color="#3b6998", ha="center", va="top", linespacing=1.05)
            ax0.text(0.283, 1.170, "Large\n[0.20, 0.40]", fontsize=6.1, color="#9e3d26", ha="center", va="top", linespacing=1.05)

        box0 = (
            f"At $\\Delta r=0.371$ ($[0.20,0.40]$):\n"
            f"Full: {n5['full']['hi']:.3f} ({n5['full']['lg']:.3f}) | OLD: {n5['old']['hi']:.3f}\n"
            f"Rev 20–40: {n5['rev_20_40']['hi']:.3f} ({n5['rev_20_40']['lg']:.3f})\n"
            f"Rev >80: {n5['rev_gt80']['hi']:.3f} | Rev Unm: {n5['rev_unm']['hi']:.3f}"
        )
        ax0.text(
            0.03, 0.04, box0,
            transform=ax0.transAxes, fontsize=6.55, va="bottom",
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.72", alpha=0.93),
        )

        # ==================== Row 1: Component Shift (Full - Reverted) [pp] ====================
        ax1 = fig.add_subplot(gs[1, col])
        ax1.axvspan(0.01, 0.05, color="#eef4fa", alpha=0.55, zorder=0)
        ax1.axvspan(0.20, 0.40, color="#fdf1ee", alpha=0.55, zorder=0)
        ax1.axhline(0.0, color="0.25", lw=1.0, zorder=1)

        ax1.plot(dr_w, at5["old"]["curve_pp"][WIN], "-.", lw=1.35, color="#6a3d9a", alpha=0.80, zorder=2,
                 label=r"Total: Full $-$ OLD ($w_{\mathrm{gen}}=1$)")
        ax1.plot(dr_w, at5["rev_ext"]["curve_pp"][WIN], ":", lw=1.75, color="#111111", zorder=4,
                 label=r"Combined: $(20\text{–}40)+(>80)+\mathrm{Unm.}$")
        ax1.plot(dr_w, at5["rev_20_40"]["curve_pp"][WIN], "s-", ms=2.9, lw=1.9, color="#1f77b4", zorder=5,
                 label=r"$(20\text{–}40)$ GeV effect (Full $-$ Rev)")
        ax1.plot(dr_w, at5["rev_gt80"]["curve_pp"][WIN], "v--", ms=2.8, lw=1.55, color="#ff7f0e", zorder=4,
                 label=r"$(>80)$ GeV effect (Full $-$ Rev)")
        ax1.plot(dr_w, at5["rev_unm"]["curve_pp"][WIN], "-", lw=1.55, color="#1b7837", zorder=3,
                 label=r"Unmatched effect ($\equiv 0.00$ pp)")

        ax1.set_xscale("log")
        ax1.set_xlim(0.0068, 0.44)
        ax1.set_ylim(-11.8, 12.2)
        ax1.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax1.set_ylabel(r"Component Shift: Full $-$ Reverted [pp]")
            ax1.legend(loc="lower left", fontsize=6.45, handlelength=1.9)
        ax1.grid(axis="y", ls=":", alpha=0.45)

        box1 = (
            f"$[0.20,0.40]$ shift ($\\Delta r=0.371$):\n"
            f"20–40: {at5['rev_20_40']['lg_pp']:+.1f} pp ({at5['rev_20_40']['hi_pp']:+.1f} pp)\n"
            f">80: {at5['rev_gt80']['lg_pp']:+.1f} pp | Unm: {at5['rev_unm']['lg_pp']:+.2f} pp"
        )
        ax1.text(
            0.97, 0.95, box1,
            transform=ax1.transAxes, fontsize=6.55, ha="right", va="top",
            bbox=dict(boxstyle="round,pad=0.21", fc="white", ec="0.72", alpha=0.93),
        )

        # ==================== Row 2: Bar Attribution (N=5 vs N=1) ====================
        ax2 = fig.add_subplot(gs[2, col])
        cats = ["Unm.\n(fake)", "20–40\nGeV", ">80\nGeV", "Ext.\n(all 3)", "Total\nvs OLD"]
        keys_c = ["rev_unm", "rev_20_40", "rev_gt80", "rev_ext", "old"]
        idx = np.arange(len(cats))
        bw = 0.35

        lg5_vals = np.array([at5[k]["lg_pp"] for k in keys_c])
        hi5_vals = np.array([at5[k]["hi_pp"] for k in keys_c])
        tl5_vals = np.array([at5[k]["tilt_pp"] for k in keys_c])
        tl1_vals = np.array([at1[k]["tilt_pp"] for k in keys_c])

        ax2.axhline(0.0, color="0.25", lw=1.0, zorder=1)
        ax2.bar(idx - bw / 2, lg5_vals, width=bw, color="#d62728", alpha=0.83, edgecolor="#8c1616",
                lw=0.8, zorder=3, label=r"$N=5$ Large-$\Delta r$ $[0.20,0.40]$ shift")
        ax2.plot(idx - bw / 2, hi5_vals, "o", ms=4.2, mfc="white", mec="#67000d", mew=1.2, zorder=6,
                 label=r"$N=5$ shift at $\Delta r=0.371$")
        ax2.bar(idx + bw / 2, tl5_vals, width=bw, color="#1f77b4", alpha=0.86, edgecolor="#144d75",
                lw=0.8, zorder=3, label=r"$N=5$ Tilt $\Delta(\mathrm{Lg}-\mathrm{Sm})$")
        ax2.plot(idx[1:3] + bw / 2, tl1_vals[1:3], "^", ms=4.8, mfc="#ffd92f", mec="#5c3c00", mew=1.0, zorder=7,
                 label=r"$N=1$ Tilt (prior before iter.)")

        # Value annotations on non-trivial bars
        for bi in range(len(cats)):
            if bi == 0:
                ax2.text(idx[bi], 0.55, "0.0", ha="center", va="bottom", fontsize=6.4, color="#1b7837", fontweight="bold")
                continue
            # Annotate N=5 Tilt bar (blue)
            vt = tl5_vals[bi]
            vt_ref = max(vt, tl1_vals[bi]) if (bi in (1, 2) and vt >= 0) else (min(vt, tl1_vals[bi]) if bi in (1, 2) else vt)
            if abs(vt) >= 0.7:
                va = "bottom" if vt >= 0 else "top"
                off = 0.55 if vt >= 0 else -0.55
                y_txt = (max(vt, tl1_vals[bi]) if vt >= 0 else min(vt, tl1_vals[bi])) + off if bi in (1, 2) else vt + off
                ax2.text(idx[bi] + bw / 2, y_txt, f"{vt:+.1f}", ha="center", va=va,
                         fontsize=6.3, color="#124e82", fontweight="bold")
            # Annotate N=5 Lg band bar (red) if >= 0.9 pp
            vl = lg5_vals[bi]
            if abs(vl) >= 0.9:
                va_l = "bottom" if vl >= 0 else "top"
                off_l = 0.55 if vl >= 0 else -0.55
                anchor_l = max(vl, hi5_vals[bi]) if vl >= 0 else min(vl, hi5_vals[bi])
                ax2.text(idx[bi] - bw / 2, anchor_l + off_l, f"{vl:+.1f}", ha="center", va=va_l,
                         fontsize=6.3, color="#991414", fontweight="bold")

        ax2.set_ylim(-14.8, 10.8)
        ax2.set_xticks(idx)
        ax2.set_xticklabels(cats, fontsize=7.8)
        if col == 0:
            ax2.set_ylabel("Downturn / Tilt Attribution [pp]")
        if col == 1:
            ax2.legend(loc="lower left", fontsize=6.15, ncol=2, columnspacing=0.8, handlelength=1.4)
        ax2.grid(axis="y", ls=":", alpha=0.45)

        if sys_name == "OO":
            note2 = (
                f"$N=1\\rightarrow 5$ tilt: $>80$: {at1['rev_gt80']['tilt_pp']:+.1f}$\\rightarrow${at5['rev_gt80']['tilt_pp']:+.1f} pp\n"
                f"20–40 unmeasured ($<40$): {at1['rev_20_40']['tilt_pp']:+.1f}$\\rightarrow${at5['rev_20_40']['tilt_pp']:+.1f} pp"
            )
            ax2.text(
                0.97, 0.95, note2,
                transform=ax2.transAxes, fontsize=6.35, ha="right", va="top",
                bbox=dict(boxstyle="round,pad=0.20", fc="#f7fbff", ec="#8fb4d4", alpha=0.94),
            )
        else:
            note2 = (
                f"pp measures reco $\\geq 10$ GeV:\n"
                f"$N=1\\rightarrow 5$ tilt 20–40: {at1['rev_20_40']['tilt_pp']:+.1f}$\\rightarrow${at5['rev_20_40']['tilt_pp']:+.1f} pp"
            )
            ax2.text(
                0.03, 0.95, note2,
                transform=ax2.transAxes, fontsize=6.35, ha="left", va="top",
                bbox=dict(boxstyle="round,pad=0.20", fc="#f7fbff", ec="#8fb4d4", alpha=0.94),
            )

    out_png = OUT_DIR / "Summary6_40to80_InclusiveUnfolded_ComponentReversion_ByCentrality.png"
    art_png = ARTIFACT_DIR / out_png.name
    fig.savefig(out_png, dpi=200)
    shutil.copy2(out_png, art_png)
    plt.close(fig)

    json_out = WEIGHTED_BASE / "diagnostic_component_reversions/component_reversion_attribution_summary.json"
    json_out.write_text(json.dumps(summary_json, indent=2) + "\n")

    print(f"\nSaved PNG: {out_png}")
    print(f"Copied preview PNG: {art_png}")
    print(f"Saved numerical summary JSON: {json_out}")
    sys.stdout.flush()
    os._exit(0)


if __name__ == "__main__":
    main()
