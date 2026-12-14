#!/usr/bin/env python3
"""Apply the exact legacy Run-2 PbPb unfolded background subtraction formula to weighted Run-3 OO data
and compare directly against the current Run-3 Summary6 prescription (n=1, pT_trk > 2 GeV).

Exact Run-2 PbPb prescription (EECHistogramManager.cxx L950-L1005 & EECSignalToBackgroundUnfoldingScale.cxx):
  1. Two-cone Mixed-Cone background:
       B_mix,Run2 = 0.5*(SigMix1 + SigMix2) + 0.5*(Mix1xMix1 + Mix2xMix2) - Mix1xMix2
  2. DATA signal-to-background ratio vs DATA mean jet pT:
       R_S/B(pT) = Integral(S_raw, Dr<0.40) / Integral(B_mix,Run2, Dr<0.40)
     fitted with weighted pol2 (0-30%, 30-50%) and pol1 (50-90%).
  3. Mean jet-pT upshift from 1D jet-pT response matrix in weighted MC (oneDimensionalJetPtUnfoldingResponse):
       delta = (<pT_gen | gen_bin> - <pT_gen | reco_bin>) / <pT_gen | reco_bin>
     evaluated both as Run-2's constant-per-centrality shift (mean across 40-160 GeV) and bin-by-bin.
  4. Background scale factor:
       K_Run2 = R_S/B(mu_reco) / R_S/B(mu_reco * (1 + delta))
  5. Unfolded signal:
       S(Dr) = U_inc(Dr) - K_Run2 * y_scale * B_mix,Run2(Dr),  y_scale = Int(U_inc)/Int(Raw).

Outputs (PNG ONLY, per user instruction):
  - figures/jetQA/DATA/Run2PbPb_vs_Run3_BackgroundMethod_Comparison_OO.png
  - preview copy in conversation artifact directory for visual verification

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

OO_DATA_RAW = "/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_merged.root"
OO_MC_NEW_RAW = "/eos/user/j/jvelazqu/HIN/eec-outputs/weightedResponses_20261201/OOMC_wgen_dataMatched_raw.root"

# Native AN reporting window: 1-based bins 5..27 -> 0-based indices 4..26 (Delta r in [0.0073, 0.398])
WIN = slice(4, 27)
ALL_BINS = [(40, 80), (80, 120), (120, 160), (160, 200)]
REP_BINS = [(40, 80), (80, 120), (120, 160)]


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


def load_run3_k_and_shifts():
    d = json.loads((WEIGHTED_BASE / "bg_dataMatched/background_iteration_derivation.json").read_text())
    k_map, shift_map = {}, {}
    for rec in d["factor_records"]:
        if rec["system"] == "OO" and int(rec["weight"]) == 1 and rec["method"] == "mixed" and int(rec["iteration"]) == 5:
            c = rec["centrality"]
            ctag = f"C{int(c[0])}-{int(c[1])}"
            jlo = int(rec["jet_pt_GeV"][0])
            k_map[(ctag, jlo)] = float(rec["K"])
            shift_map[ctag] = float(rec["relative_shift"])
    return k_map, shift_map


def compute_mc_response_mean_pt_shifts():
    """Exact Run-2 Step 1: <pT_gen | gen_bin> vs <pT_gen | reco_bin> from weighted 1D jet-pT response."""
    f = ROOT.TFile.Open(OO_MC_NEW_RAW, "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open {OO_MC_NEW_RAW}")
    h_resp = f.Get("oneDimensionalJetPtUnfoldingResponse")
    h_inc = f.Get("inclusiveJet")
    ax0 = h_resp.GetAxis(0)
    resp_edges = np.array([ax0.GetBinLowEdge(b) for b in range(1, ax0.GetNbins() + 2)], dtype=float)

    out = {}
    for ctag, clo, chi in [("C0-30", 1.0, 29.0), ("C30-50", 31.0, 49.0), ("C50-90", 51.0, 89.0)]:
        ax_ci = h_inc.GetAxis(4)
        ax_ci.SetRange(ax_ci.FindBin(clo), ax_ci.FindBin(chi))
        hp = h_inc.Projection(0)
        pe, pv, _ = th1_to_arrays(hp)
        pc = 0.5 * (pe[:-1] + pe[1:])

        bin_means = []
        for j in range(len(resp_edges) - 1):
            lo, hi = resp_edges[j], resp_edges[j + 1]
            m = (pe[:-1] >= lo - 1e-6) & (pe[1:] <= min(hi, 500.0) + 1e-6)
            if m.any() and pv[m].sum() > 0:
                bin_means.append(float(np.sum(pc[m] * pv[m]) / pv[m].sum()))
            else:
                bin_means.append(0.5 * (lo + min(hi, 600.0)))
        bin_means = np.array(bin_means, dtype=float)

        ax_cr = h_resp.GetAxis(2)
        ax_cr.SetRange(ax_cr.FindBin(clo), ax_cr.FindBin(chi))
        h2 = h_resp.Projection(0, 1)  # y = axis0 (reco), x = axis1 (gen)
        M = np.array(
            [[float(h2.GetBinContent(ix + 1, iy + 1)) for ix in range(len(resp_edges) - 1)]
             for iy in range(len(resp_edges) - 1)],
            dtype=float,
        )

        deltas = {}
        for lo, hi in REP_BINS:
            j_idx = next(i for i in range(len(resp_edges) - 1) if abs(resp_edges[i] - lo) < 0.1)
            w_gen = M[j_idx, :]
            mu_gen_given_reco = float(np.sum(bin_means * w_gen) / w_gen.sum())
            mu_gen_true = float(bin_means[j_idx])
            deltas[lo] = (mu_gen_true - mu_gen_given_reco) / mu_gen_given_reco

        out[ctag] = {
            "bin_shifts": deltas,
            "const_shift": float(np.mean([deltas[lo] for lo, _ in REP_BINS])),
        }
    f.Close()
    return out


def normalize_win(s: np.ndarray, w: np.ndarray) -> np.ndarray:
    area = float(np.sum(s[WIN] * w[WIN]))
    if area <= 0:
        raise RuntimeError(f"Nonpositive window area {area}")
    return s / area


def main():
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    k_r3, shift_r3 = load_run3_k_and_shifts()
    mc_shifts = compute_mc_response_mean_pt_shifts()

    cents = [
        ("OO 0–30%", "C0-30", 0, 1.0, 29.0, 2),
        ("OO 30–50%", "C30-50", 1, 31.0, 49.0, 2),
        ("OO 50–90%", "C50-90", 2, 51.0, 89.0, 1),
    ]

    # Load DATA mean jet pT, raw + two-cone/single-cone backgrounds, and Run-2 R_S/B fits
    f_oo_raw = ROOT.TFile.Open(str(LEGACY_BASE / "OO_n1_projected.root"), "READ")
    f_oo_inc = ROOT.TFile.Open(OO_DATA_RAW, "READ")
    h_inc_d = f_oo_inc.Get("inclusiveJet")

    oo_fits = {}
    oo_hists = {}
    for clbl, ctag, ic, clo, chi, deg in cents:
        ax_c = h_inc_d.GetAxis(4)
        ax_c.SetRange(ax_c.FindBin(clo), ax_c.FindBin(chi))
        hp = h_inc_d.Projection(0)
        pe, pv, _ = th1_to_arrays(hp)
        pc = 0.5 * (pe[:-1] + pe[1:])

        mus, rsb, ersb = [], [], []
        for j, (lo, hi) in enumerate(ALL_BINS):
            m = (pe[:-1] >= lo - 1e-6) & (pe[1:] <= hi + 1e-6)
            mus.append(float(np.sum(pc[m] * pv[m]) / pv[m].sum()))

            e, raw, eraw = th1_to_arrays(f_oo_raw.Get(f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C{ic}T3J{j}"))
            _, jm1, ejm1 = th1_to_arrays(f_oo_raw.Get(f"energyEnergyCorrelator/SignalMixedConePair/energyEnergyCorrelatorSignalMixedConePair_C{ic}T3J{j}"))
            _, jm2, ejm2 = th1_to_arrays(f_oo_raw.Get(f"energyEnergyCorrelator/SignalSecondMixedConePair/energyEnergyCorrelatorSignalSecondMixedConePair_C{ic}T3J{j}"))
            _, m11, em11 = th1_to_arrays(f_oo_raw.Get(f"energyEnergyCorrelator/MixedConePair/energyEnergyCorrelatorMixedConePair_C{ic}T3J{j}"))
            h_m22 = f_oo_raw.Get(f"energyEnergyCorrelator/SecondMixedConePair/energyEnergyCorrelatorSecondMixedConePair_C{ic}T3J{j}")
            if not h_m22:
                raise RuntimeError(f"Missing SecondMixedConePair_C{ic}T3J{j}")
            _, m22, em22 = th1_to_arrays(h_m22)
            _, m12, em12 = th1_to_arrays(f_oo_raw.Get(f"energyEnergyCorrelator/MixedMixedConePair/energyEnergyCorrelatorMixedMixedConePair_C{ic}T3J{j}"))

            b_r3 = 0.5 * (jm1 + jm2) + m11 - m12
            b_r2 = 0.5 * (jm1 + jm2) + 0.5 * (m11 + m22) - m12
            eb_r2 = np.sqrt(0.25 * (ejm1 ** 2 + ejm2 ** 2) + 0.25 * (em11 ** 2 + em22 ** 2) + em12 ** 2)
            w = np.diff(e)
            top = int(np.where(e[1:] <= 0.40)[0][-1]) + 1
            I_raw = float(np.sum(raw[:top] * w[:top]))
            eI_raw = float(np.sqrt(np.sum((eraw[:top] * w[:top]) ** 2)))
            I_bg = float(np.sum(b_r2[:top] * w[:top]))
            eI_bg = float(np.sqrt(np.sum((eb_r2[:top] * w[:top]) ** 2)))
            if I_bg <= 0:
                raise RuntimeError(f"Nonpositive background integral C{ic}J{j}")
            rsb.append((I_raw - I_bg) / I_bg)
            ersb.append((I_raw / I_bg) * np.sqrt((eI_raw / I_raw) ** 2 + (eI_bg / I_bg) ** 2))

            if j < 3:
                oo_hists[(ctag, lo)] = {
                    "edges": e,
                    "w": w,
                    "raw": raw,
                    "b_r3": b_r3,
                    "b_r2": b_r2,
                }

        mus = np.array(mus, dtype=float)
        rsb = np.array(rsb, dtype=float)
        ersb = np.array(ersb, dtype=float)
        coeffs = np.polyfit(mus, rsb, deg, w=1.0 / ersb)
        poly = np.poly1d(coeffs)

        d_const = mc_shifts[ctag]["const_shift"]
        d_bins = mc_shifts[ctag]["bin_shifts"]
        k_r2_const = {}
        k_r2_bin = {}
        for j, (lo, _) in enumerate(REP_BINS):
            mu = mus[j]
            k_r2_const[lo] = float(poly(mu) / poly(mu * (1.0 + d_const)))
            k_r2_bin[lo] = float(poly(mu) / poly(mu * (1.0 + d_bins[lo])))

        oo_fits[ctag] = {
            "clbl": clbl,
            "deg": deg,
            "mus": mus,
            "rsb": rsb,
            "ersb": ersb,
            "poly": poly,
            "d_r3": shift_r3[ctag],
            "d_const": d_const,
            "d_bins": d_bins,
            "k_r2_const": k_r2_const,
            "k_r2_bin": k_r2_bin,
        }
    f_oo_raw.Close()
    f_oo_inc.Close()

    # Load unfolded N=5 OO and pp densities (weighted dataMatched, Summary6 NEW)
    for _, ctag, _, _, _, _ in cents:
        fu = ROOT.TFile.Open(str(WEIGHTED_BASE / f"unfolding_control_dataMatched/data/OO_{ctag}_n1_T2_DATA_full_response_N1-20.root"), "READ")
        for lo, hi in REP_BINS:
            _, u, _ = th1_to_arrays(fu.Get(f"N5/unfoldedDensity_J{lo}_{hi}"))
            oo_hists[(ctag, lo)]["u"] = u
        fu.Close()

    f_pp_raw = ROOT.TFile.Open(str(LEGACY_BASE / "pp_n1_projected.root"), "READ")
    fu_pp = ROOT.TFile.Open(str(WEIGHTED_BASE / "unfolding_control_dataMatched/data/pp_C-1-100_n1_T2_DATA_full_response_N1-20.root"), "READ")
    pp_hists = {}
    for j, (lo, hi) in enumerate(REP_BINS):
        e, raw_p, _ = th1_to_arrays(f_pp_raw.Get(f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C0T3J{j+4}"))
        _, u_p, _ = th1_to_arrays(fu_pp.Get(f"N5/unfoldedDensity_J{lo}_{hi}"))
        w = np.diff(e)
        pp_hists[lo] = {
            "edges": e,
            "w": w,
            "q_raw": normalize_win(raw_p, w),
            "q_unf": normalize_win(u_p, w),
        }
    f_pp_raw.Close()
    fu_pp.Close()

    # Compute normalized signals & print complete numerical summary
    sig = {}
    print("\n==================== EXACT RUN-2 PbPb vs RUN-3 COMPARISON (n=1, pT_trk > 2 GeV) ====================")
    for _, ctag, _, _, _, _ in cents:
        fi = oo_fits[ctag]
        print(f"\n--- {fi['clbl']} (Run-2 pol{fi['deg']} on R_S/B | shift: Run3={fi['d_r3']*100:+.2f}%, Run2_const={fi['d_const']*100:+.2f}%) ---")
        for lo, hi in REP_BINS:
            h = oo_hists[(ctag, lo)]
            w = h["w"]
            ys = float(np.sum(h["u"] * w) / np.sum(h["raw"] * w))
            q_raw_r3 = normalize_win(h["raw"] - h["b_r3"], w)
            q_raw_r2 = normalize_win(h["raw"] - h["b_r2"], w)
            q_r3 = normalize_win(h["u"] - k_r3[(ctag, lo)] * ys * h["b_r3"], w)
            q_r2c = normalize_win(h["u"] - fi["k_r2_const"][lo] * ys * h["b_r2"], w)
            q_r2b = normalize_win(h["u"] - fi["k_r2_bin"][lo] * ys * h["b_r2"], w)
            sig[(ctag, lo)] = {
                "q_raw_r3": q_raw_r3,
                "q_raw_r2": q_raw_r2,
                "q_r3": q_r3,
                "q_r2c": q_r2c,
                "q_r2b": q_r2b,
                "ur_r3": q_r3 / q_raw_r3,
                "ur_r2c": q_r2c / q_raw_r2,
                "ur_r2b": q_r2b / q_raw_r2,
                "pp_r3": q_r3 / pp_hists[lo]["q_unf"],
                "pp_r2c": q_r2c / pp_hists[lo]["q_unf"],
                "pp_r2b": q_r2b / pp_hists[lo]["q_unf"],
            }
            b_hi = 26
            print(
                f"  [{lo:3d},{hi:3d}): K_Run3={k_r3[(ctag,lo)]:.4f} | K_Run2(const)={fi['k_r2_const'][lo]:.4f} | K_Run2(bin)={fi['k_r2_bin'][lo]:.4f}  ||  "
                f"@0.371 U/Raw: {sig[(ctag,lo)]['ur_r3'][b_hi]:.4f} -> {sig[(ctag,lo)]['ur_r2c'][b_hi]:.4f} / {sig[(ctag,lo)]['ur_r2b'][b_hi]:.4f}  |  "
                f"OO/pp: {sig[(ctag,lo)]['pp_r3'][b_hi]:.4f} -> {sig[(ctag,lo)]['pp_r2c'][b_hi]:.4f} / {sig[(ctag,lo)]['pp_r2b'][b_hi]:.4f}  "
                f"(Run2/Run3={q_r2c[b_hi]/q_r3[b_hi]:.4f} / {q_r2b[b_hi]/q_r3[b_hi]:.4f})"
            )

    print("\n--- R_CP = OO(0-30%) / OO(50-90%) at Delta r = 0.371 ---")
    for lo, hi in REP_BINS:
        rcp_r3 = float(sig[("C0-30", lo)]["q_r3"][26] / sig[("C50-90", lo)]["q_r3"][26])
        rcp_r2c = float(sig[("C0-30", lo)]["q_r2c"][26] / sig[("C50-90", lo)]["q_r2c"][26])
        rcp_r2b = float(sig[("C0-30", lo)]["q_r2b"][26] / sig[("C50-90", lo)]["q_r2b"][26])
        print(f"  [{lo:3d},{hi:3d}): Run-3={rcp_r3:.4f} -> Run-2(const)={rcp_r2c:.4f} | Run-2(bin)={rcp_r2b:.4f}")

    # ========================== 3 x 3 Comparison Figure ==========================
    fig = plt.figure(figsize=(16.2, 12.0))
    gs = fig.add_gridspec(
        3, 3,
        height_ratios=[1.02, 1.05, 1.08],
        hspace=0.35,
        wspace=0.20,
        left=0.062,
        right=0.982,
        top=0.892,
        bottom=0.058,
    )
    fig.suptitle(
        r"Exact Legacy Run-2 PbPb Background Method Applied to Run-3 OO vs. Current Summary6 ($n=1$, $p_{\mathrm{T}}^{\mathrm{trk}} > 2\;\mathrm{GeV}$)",
        fontsize=12.4, fontweight="bold", y=0.962,
    )
    fig.text(
        0.5, 0.927,
        r"Run-2 PbPb: 2-cone $B_{\mathrm{mix}}$ + $R_{\mathrm{S/B}}(p_{\mathrm{T}})$ pol2/pol1 + 1D response $\Delta\langle p_{\mathrm{T}}\rangle$  vs.  Run-3 Summary6: single-cone $B_{\mathrm{mix}}$ + EEC peak-shift $K_{\mathrm{fit}}$",
        ha="center", va="center", fontsize=9.2, color="0.25",
    )

    # ---------------- Row 0: Run-2 PbPb R_S/B(pT) fits & K factors ----------------
    for col, (_, ctag, _, _, _, _) in enumerate(cents):
        ax0 = fig.add_subplot(gs[0, col])
        fi = oo_fits[ctag]
        pt_grid = np.linspace(42, 190, 300)
        y_fit = fi["poly"](pt_grid)

        ax0.plot(pt_grid, y_fit, "-", lw=2.0, color="#1f77b4", zorder=3,
                 label=f"Run-2 PbPb pol{fi['deg']} fit")
        ax0.errorbar(fi["mus"], fi["rsb"], yerr=fi["ersb"], fmt="ko", ms=4.6, elinewidth=1.1, zorder=5,
                     label=r"OO DATA $R_{\mathrm{S/B}} = S_{\mathrm{raw}} / B_{\mathrm{mix,2cone}}$")

        # Mark 40-80 GeV mean pT and its Run-3 vs Run-2 upshifted locations
        mu0 = fi["mus"][0]
        mu_r3 = mu0 * (1.0 + fi["d_r3"])
        mu_r2 = mu0 * (1.0 + fi["d_const"])
        y0 = float(fi["poly"](mu0))
        y_r3 = float(fi["poly"](mu_r3))
        y_r2 = float(fi["poly"](mu_r2))
        ax0.plot([mu0, mu0], [0, y0], ":", color="0.45", lw=1.0)
        ax0.plot(mu_r3, y_r3, "ro", ms=5.0, zorder=6, label=rf"Run-3 peak shift ({fi['d_r3']*100:+.1f}%)")
        ax0.plot(mu_r2, y_r2, "bs", ms=5.0, zorder=6, label=rf"Run-2 1D-resp shift ({fi['d_const']*100:+.1f}%)")
        ax0.annotate(
            "", xy=(mu_r2, y_r2), xytext=(mu0, y0),
            arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=1.2, shrinkA=3, shrinkB=4),
        )

        ax0.set_xlim(38, 195)
        ax0.set_ylim(0, float(max(fi["rsb"])) * 1.22)
        ax0.set_xlabel(r"Mean Jet $p_{\mathrm{T}}$ [GeV]")
        if col == 0:
            ax0.set_ylabel(r"Signal / Background  $R_{\mathrm{S/B}}(\Delta r < 0.4)$")
        ax0.set_title(f"{fi['clbl']}: Run-2 $R_{{\\mathrm{{S/B}}}}(p_{{\\mathrm{{T}}}})$ Fit & $K$ Scale", fontsize=10.2, fontweight="bold")
        ax0.legend(loc="upper left", fontsize=7.1)
        ax0.grid(ls=":", alpha=0.35)

        k_tbl = (
            f"Jet $p_{{\\mathrm{{T}}}}$  | $K_{{\\mathrm{{Run3}}}}$ | $K_{{\\mathrm{{Run2,c}}}}$ | $K_{{\\mathrm{{Run2,b}}}}$\n"
            f"40–80   | {k_r3[(ctag,40)]:.3f} |  {fi['k_r2_const'][40]:.3f}  |  {fi['k_r2_bin'][40]:.3f}\n"
            f"80–120  | {k_r3[(ctag,80)]:.3f} |  {fi['k_r2_const'][80]:.3f}  |  {fi['k_r2_bin'][80]:.3f}\n"
            f"120–160 | {k_r3[(ctag,120)]:.3f} |  {fi['k_r2_const'][120]:.3f}  |  {fi['k_r2_bin'][120]:.3f}"
        )
        ax0.text(
            0.97, 0.05, k_tbl,
            transform=ax0.transAxes, fontsize=6.9, family="monospace",
            ha="right", va="bottom",
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.72", alpha=0.94),
        )

    # ---------------- Row 1 & Row 2: Unfolded/Raw and OO/pp + R_CP ----------------
    edges = oo_hists[("C0-30", 40)]["edges"]
    dr_w = (0.5 * (edges[:-1] + edges[1:]))[WIN]
    b_hi = 26

    for col, (lo, hi) in enumerate(REP_BINS):
        s0 = sig[("C0-30", lo)]
        s30 = sig[("C30-50", lo)]
        s50 = sig[("C50-90", lo)]
        pp_ur = pp_hists[lo]["q_unf"] / pp_hists[lo]["q_raw"]

        # --- Row 1: Unfolded / Raw ---
        ax1 = fig.add_subplot(gs[1, col])
        ax1.axhspan(0.98, 1.02, color="0.91", alpha=0.75, zorder=0)
        ax1.axhline(1.0, color="0.35", ls=":", lw=1.0, zorder=1)

        ax1.plot(dr_w, pp_ur[WIN], "-", lw=1.2, color="#222222", alpha=0.75, label="pp New (ref.)")
        ax1.plot(dr_w, s50["ur_r3"][WIN], ":", lw=1.35, color="#2ca02c", label="OO 50–90% Run-3")
        ax1.plot(dr_w, s50["ur_r2c"][WIN], "-", lw=1.2, color="#2ca02c", alpha=0.85, label="OO 50–90% Run-2")
        ax1.plot(dr_w, s30["ur_r3"][WIN], ":", lw=1.35, color="#ff7f0e", label="OO 30–50% Run-3")
        ax1.plot(dr_w, s30["ur_r2c"][WIN], "-", lw=1.25, color="#ff7f0e", alpha=0.90, label="OO 30–50% Run-2")
        ax1.plot(dr_w, s0["ur_r3"][WIN], "o-", ms=3.0, lw=1.7, color="#d62728", zorder=4,
                 label=r"OO 0–30% Run-3 (Summary6)")
        ax1.plot(dr_w, s0["ur_r2c"][WIN], "s-", ms=3.0, lw=1.7, color="#1f77b4", zorder=5,
                 label=r"OO 0–30% Run-2 (const $\Delta p_{\mathrm{T}}$)")
        ax1.plot(dr_w, s0["ur_r2b"][WIN], "--", lw=1.5, color="#1f77b4", zorder=5,
                 label=r"OO 0–30% Run-2 (bin $\Delta p_{\mathrm{T}}$)")

        ax1.set_xscale("log")
        ax1.set_xlim(0.0068, 0.44)
        ax1.set_ylim(0.86, 1.15)
        if col == 0:
            ax1.set_ylabel(r"Unfolded / Raw ($\hat{S}_{\mathrm{unf}} / \hat{S}_{\mathrm{Raw}}$)")
            ax1.legend(loc="upper right", fontsize=6.4, ncol=2, columnspacing=0.7)
        ax1.set_title(rf"${lo} < p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} < {hi}\;\mathrm{{GeV}}$: Unfolded / Raw", fontsize=10.2, fontweight="bold")

        lift_c = (s0["q_r2c"][b_hi] / s0["q_r3"][b_hi] - 1.0) * 100.0
        lift_b = (s0["q_r2b"][b_hi] / s0["q_r3"][b_hi] - 1.0) * 100.0
        ax1.text(
            0.03, 0.05,
            f"OO 0–30% at $\\Delta r=0.371$:\n"
            f"Run-3: {s0['ur_r3'][b_hi]:.3f} → Run-2: {s0['ur_r2c'][b_hi]:.3f} (const) / {s0['ur_r2b'][b_hi]:.3f} (bin)\n"
            f"Change (Run-2 / Run-3): {lift_c:+.1f}% / {lift_b:+.1f}%",
            transform=ax1.transAxes, fontsize=7.0, va="bottom",
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.72", alpha=0.93),
        )

        # --- Row 2: Final OO / pp & R_CP ---
        ax2 = fig.add_subplot(gs[2, col])
        ax2.axhline(1.0, color="0.35", ls="--", lw=1.0, zorder=1)

        rcp_r3 = s0["q_r3"] / s50["q_r3"]
        rcp_r2c = s0["q_r2c"] / s50["q_r2c"]
        rcp_r2b = s0["q_r2b"] / s50["q_r2b"]

        ax2.plot(dr_w, s50["pp_r2c"][WIN], "^-", ms=2.6, lw=1.2, color="#2ca02c", alpha=0.80,
                 label=r"OO 50–90% / pp (Run-2 $\approx$ Run-3)")
        ax2.plot(dr_w, rcp_r3[WIN], ":", lw=1.6, color="#7b3294",
                 label=r"$R_{\mathrm{CP}}$ (0–30 / 50–90) Run-3")
        ax2.plot(dr_w, rcp_r2c[WIN], "-", lw=1.75, color="#7b3294",
                 label=r"$R_{\mathrm{CP}}$ (0–30 / 50–90) Run-2")
        ax2.plot(dr_w, s0["pp_r3"][WIN], "o-", ms=3.0, lw=1.75, color="#d62728", zorder=4,
                 label=r"OO 0–30% / pp — Run-3 (Summary6)")
        ax2.plot(dr_w, s0["pp_r2c"][WIN], "s-", ms=3.0, lw=1.75, color="#1f77b4", zorder=5,
                 label=r"OO 0–30% / pp — Run-2 (const)")
        ax2.plot(dr_w, s0["pp_r2b"][WIN], "--", lw=1.5, color="#1f77b4", zorder=5,
                 label=r"OO 0–30% / pp — Run-2 (bin)")

        ax2.set_xscale("log")
        ax2.set_xlim(0.0068, 0.44)
        ax2.set_ylim(0.86, 1.25)
        ax2.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax2.set_ylabel(r"Ratio ($\mathrm{OO}/\mathrm{pp}$ and $R_{\mathrm{CP}}$)")
            ax2.legend(loc="upper right", fontsize=6.6)
        ax2.set_title(rf"${lo} < p_{{\mathrm{{T}}}}^{{\mathrm{{jet}}}} < {hi}\;\mathrm{{GeV}}$: $\mathrm{{OO}}/\mathrm{{pp}}$ and $R_{{\mathrm{{CP}}}}$", fontsize=10.2, fontweight="bold")

        if col == 2:
            ax2.text(
                0.97, 0.96,
                f"At $\\Delta r=0.371$:\n"
                f"OO 0–30%/pp: {s0['pp_r3'][b_hi]:.3f} (Run-3) → {s0['pp_r2c'][b_hi]:.3f} / {s0['pp_r2b'][b_hi]:.3f} (Run-2)\n"
                f"$R_{{\\mathrm{{CP}}}}$: {rcp_r3[b_hi]:.3f} (Run-3) → {rcp_r2c[b_hi]:.3f} / {rcp_r2b[b_hi]:.3f} (Run-2)",
                transform=ax2.transAxes, fontsize=7.0, ha="right", va="top",
                bbox=dict(boxstyle="round,pad=0.22", fc="#f7fbff", ec="#8fb4d4", alpha=0.94),
            )
        else:
            ax2.text(
                0.03, 0.05,
                f"At $\\Delta r=0.371$:\n"
                f"OO 0–30%/pp: {s0['pp_r3'][b_hi]:.3f} (Run-3) → {s0['pp_r2c'][b_hi]:.3f} / {s0['pp_r2b'][b_hi]:.3f} (Run-2)\n"
                f"$R_{{\\mathrm{{CP}}}}$: {rcp_r3[b_hi]:.3f} (Run-3) → {rcp_r2c[b_hi]:.3f} / {rcp_r2b[b_hi]:.3f} (Run-2)",
                transform=ax2.transAxes, fontsize=7.0, va="bottom",
                bbox=dict(boxstyle="round,pad=0.22", fc="#f7fbff", ec="#8fb4d4", alpha=0.94),
            )

    out_png = OUT_DIR / "Run2PbPb_vs_Run3_BackgroundMethod_Comparison_OO.png"
    art_png = ARTIFACT_DIR / out_png.name
    fig.savefig(out_png, dpi=200)
    shutil.copy2(out_png, art_png)
    plt.close(fig)
    print(f"\nSaved PNG: {out_png}")
    print(f"Copied preview PNG: {art_png}")
    sys.stdout.flush()
    os._exit(0)


if __name__ == "__main__":
    main()
