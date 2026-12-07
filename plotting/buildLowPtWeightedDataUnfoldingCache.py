#!/usr/bin/env python3
"""LEGACY BASELINE ARCHIVE: Post-unfolding K-scaled subtraction (OO only) with inclusive SubeventCut=2 responses.

IMPORTANT PROVENANCE NOTE:
  This script preserves the historical pre-PR7 post-unfolding subtraction baseline
  (pipeline_id = LEGACY_POST_SUBTRACT_INCLUSIVE_SUBEVENT2_BASELINE) for before/after
  comparison only. Do NOT use its outputs as results of the pre-subtracted pure-signal
  methodology; use plotting/buildMethodologyFixedUnfoldingCache.py instead.

Strictly read-only with respect to all DATA and MC ROOT files.
Writes compressed NPZ bundle + JSON summary into:
  projected/unfolded_DATA/

Inputs:
  - OO DATA:   /eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_lowpt_merged.root
  - pp ZB DATA:/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_ZeroBiasPlusForward1_lowpt_merged.root
  - OO MC:     output/OOMC_weighted/projected/OO_lowpt_wgen_{dataMatched,pythiaPrior}_n{1,2}.root
               output/OOMC_weighted/OOMC_lowpt_wgen_{dataMatched,pythiaPrior}_merged.root
  - pp MC:     output/ppMC_weighted/projected/pp_lowpt_wgen_{dataMatched,pythiaPrior}_n{1,2}.root
               output/ppMC_weighted/ppMC_lowpt_wgen_{dataMatched,pythiaPrior}_merged.root
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
import sys
import time

import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
ROOT.gSystem.Load("libRooUnfold")

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
OUT_DIR = REPO / "projected" / "unfolded_DATA"

OO_DATA_PATH = "/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_lowpt_merged.root"
PP_DATA_PATH = "/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_ZeroBiasPlusForward1_lowpt_merged.root"

MC_PROJ = {
    ("OO", "dataMatched", 1): REPO / "projected/MC_responses/OO_lowpt_wgen_dataMatched_n1.root",
    ("OO", "dataMatched", 2): REPO / "projected/MC_responses/OO_lowpt_wgen_dataMatched_n2.root",
    ("OO", "pythiaPrior", 1): REPO / "projected/MC_responses/OO_lowpt_wgen_pythiaPrior_n1.root",
    ("OO", "pythiaPrior", 2): REPO / "projected/MC_responses/OO_lowpt_wgen_pythiaPrior_n2.root",
    ("pp", "dataMatched", 1): REPO / "projected/MC_responses/pp_lowpt_wgen_dataMatched_n1.root",
    ("pp", "dataMatched", 2): REPO / "projected/MC_responses/pp_lowpt_wgen_dataMatched_n2.root",
    ("pp", "pythiaPrior", 1): REPO / "projected/MC_responses/pp_lowpt_wgen_pythiaPrior_n1.root",
    ("pp", "pythiaPrior", 2): REPO / "projected/MC_responses/pp_lowpt_wgen_pythiaPrior_n2.root",
}

MC_RAW = {
    ("OO", "dataMatched"): REPO / "output/OOMC_weighted/OOMC_lowpt_wgen_dataMatched_merged.root",
    ("OO", "pythiaPrior"): REPO / "output/OOMC_weighted/OOMC_lowpt_wgen_pythiaPrior_merged.root",
    ("pp", "dataMatched"): REPO / "output/ppMC_weighted/ppMC_lowpt_wgen_dataMatched_merged.root",
    ("pp", "pythiaPrior"): REPO / "output/ppMC_weighted/ppMC_lowpt_wgen_pythiaPrior_merged.root",
}

# Exact native binning
JET_EDGES = np.array([5., 10., 20., 30., 40., 60., 80., 100., 200., 300., 500., 5020.], dtype=float)
ANALYSIS_JBINS = [2, 3, 4, 5, 6, 7]  # 20-30, 30-40, 40-60, 60-80, 80-100, 100-200 GeV
FIT_JBINS = [2, 3, 4, 5, 6, 7, 8]    # plus 200-300 GeV control for Run-2 R_S/B fit
DIAG_JBINS = [2, 3, 4, 5]            # 20-30, 30-40, 40-60, 60-80 GeV for detailed low-pT diagnostics
N_DR = 32
N_JET = 11
N_FLAT = N_JET * N_DR  # 352
WIN = slice(4, 27)     # 0-based 4..26 -> Delta r in [0.0073205, 0.397647]

TRACK_SPECS = [
    (0, 0.5, "T0p5"),
    (1, 1.0, "T1p0"),
    (2, 1.5, "T1p5"),
    (3, 2.0, "T2p0"),
    (4, 3.0, "T3p0"),
]
FULL_T_INDICES = (0, 1, 3)  # Full scan + replicas + pythiaPrior for >0.5, >1.0, >2.0 GeV

# (system, ctag, label, data_c_1b, mc_c_tag, clo, chi)
CHANNELS = [
    ("OO", "C0-30", "OO 0–30%", 1, "C1", 1.0, 29.0),
    ("OO", "C30-50", "OO 30–50%", 2, "C2", 31.0, 49.0),
    ("OO", "C50-90", "OO 50–90%", 3, "C3", 51.0, 89.0),
    ("pp", "C-1-100", "pp ZB", 1, "C0", -1.0, 100.0),
]


def reset_thn(h) -> None:
    for i in range(h.GetNdimensions()):
        h.GetAxis(i).SetRange(0, 0)


def th1_arrays(h):
    n = h.GetNbinsX()
    edges = np.array([float(h.GetBinLowEdge(b)) for b in range(1, n + 2)], dtype=float)
    val = np.array([float(h.GetBinContent(b)) for b in range(1, n + 1)], dtype=float)
    err = np.array([float(h.GetBinError(b)) for b in range(1, n + 1)], dtype=float)
    return edges, val, err


def th2_arrays(h):
    nx, ny = h.GetNbinsX(), h.GetNbinsY()
    val = np.zeros((nx, ny), dtype=float)
    err = np.zeros((nx, ny), dtype=float)
    for i in range(nx):
        for j in range(ny):
            val[i, j] = float(h.GetBinContent(i + 1, j + 1))
            err[i, j] = float(h.GetBinError(i + 1, j + 1))
    return val, err


def project_eec_1d(h_eec, j_lo_1b: int, j_hi_1b: int, t_idx: int, c_1b: int, p_1b: int, power: int):
    """Project 1D Delta-r counts & errors (unscaled by bin width)."""
    reset_thn(h_eec)
    h_eec.GetAxis(1).SetRange(j_lo_1b, j_hi_1b)
    h_eec.GetAxis(2).SetRange(t_idx + 1, h_eec.GetAxis(2).GetNbins() + 1)
    h_eec.GetAxis(3).SetRange(c_1b, c_1b)
    h_eec.GetAxis(4).SetRange(p_1b, p_1b)
    h_eec.GetAxis(6).SetRange(power, power)
    hp = h_eec.Projection(0, "E")
    edges, c_val, c_err = th1_arrays(hp)
    reset_thn(h_eec)
    return edges, c_val, c_err


def project_cov_slice(h_cov, t_idx: int, c_1b: int, power: int) -> np.ndarray:
    """Exact threshold-resolved 352x352 measured covariance matrix (axis 2 bin = t_idx + 1 ONLY)."""
    reset_thn(h_cov)
    h_cov.GetAxis(2).SetRange(t_idx + 1, t_idx + 1)
    h_cov.GetAxis(3).SetRange(c_1b, c_1b)
    h_cov.GetAxis(4).SetRange(power, power)
    hp2 = h_cov.Projection(1, 0, "E")
    mat = np.zeros((N_FLAT, N_FLAT), dtype=float)
    for i in range(N_FLAT):
        for j in range(N_FLAT):
            mat[i, j] = float(hp2.GetBinContent(i + 1, j + 1))
    reset_thn(h_cov)
    mat = 0.5 * (mat + mat.T)
    # Zero rows/cols below 20 GeV reco guard (jbin 0 and 1 -> indices 0..63)
    mat[:2 * N_DR, :] = 0.0
    mat[:, :2 * N_DR] = 0.0
    diag = np.diag(mat)
    if not np.all(np.isfinite(mat)):
        raise RuntimeError(f"Non-finite covariance entry for t_idx={t_idx}, c={c_1b}, n={power}")
    if np.min(diag) < -1e-6 * max(1.0, float(np.max(diag))):
        raise RuntimeError(f"Negative covariance diagonal {np.min(diag)} for t_idx={t_idx}, c={c_1b}, n={power}")
    np.fill_diagonal(mat, np.maximum(0.0, diag))
    return mat


def compute_data_mean_pts(f_data, is_oo: bool) -> dict[str, np.ndarray]:
    """Compute DATA mean jet pT for each jet bin 0..10 and each centrality."""
    h_inc = f_data.Get("inclusiveJet")
    out = {}
    specs = [("C0-30", 1), ("C30-50", 2), ("C50-90", 3)] if is_oo else [("C-1-100", 1)]
    for ctag, c_1b in specs:
        reset_thn(h_inc)
        if is_oo:
            h_inc.GetAxis(4).SetRange(c_1b, c_1b)
        hp = h_inc.Projection(0)
        pe, pv, _ = th1_arrays(hp)
        pc = 0.5 * (pe[:-1] + pe[1:])
        mus = np.zeros(N_JET, dtype=float)
        counts = np.zeros(N_JET, dtype=float)
        for jb in range(N_JET):
            lo, hi = JET_EDGES[jb], min(JET_EDGES[jb + 1], 500.0)
            m = (pe[:-1] >= lo - 1e-5) & (pe[1:] <= hi + 1e-5)
            tot = float(pv[m].sum()) if m.any() else 0.0
            counts[jb] = tot
            mus[jb] = float(np.sum(pc[m] * pv[m]) / tot) if tot > 0 else 0.5 * (JET_EDGES[jb] + min(JET_EDGES[jb + 1], 600.0))
        out[ctag] = (mus, counts)
    reset_thn(h_inc)
    return out


def compute_mc_1d_shifts() -> dict[tuple[str, str, str], dict]:
    """Compute Run-2 mean jet-pT upshifts delta_j from 1D jet-pT response in weighted MC."""
    out = {}
    for sys_name in ("OO", "pp"):
        for prior in ("dataMatched", "pythiaPrior"):
            f = ROOT.TFile.Open(str(MC_RAW[(sys_name, prior)]), "READ")
            if not f or f.IsZombie():
                raise RuntimeError(f"Cannot open {MC_RAW[(sys_name, prior)]}")
            h_r1d = f.Get("oneDimensionalJetPtUnfoldingResponse")
            h_inc = f.Get("inclusiveJet")
            ax0 = h_r1d.GetAxis(0)
            r_edges = np.array([float(ax0.GetBinLowEdge(b)) for b in range(1, ax0.GetNbins() + 2)], dtype=float)
            if len(r_edges) != len(JET_EDGES) or not np.allclose(r_edges, JET_EDGES, atol=1e-2):
                raise RuntimeError(f"1D response edges mismatch in {sys_name}/{prior}: {r_edges}")

            cspecs = (
                [("C0-30", 1.0, 29.0), ("C30-50", 31.0, 49.0), ("C50-90", 51.0, 89.0)]
                if sys_name == "OO"
                else [("C-1-100", -0.5, 99.5)]
            )
            for ctag, clo, chi in cspecs:
                reset_thn(h_inc)
                if sys_name == "OO":
                    ax_ci = h_inc.GetAxis(4)
                    ax_ci.SetRange(ax_ci.FindBin(clo), ax_ci.FindBin(chi))
                hp = h_inc.Projection(0)
                pe, pv, _ = th1_arrays(hp)
                pc = 0.5 * (pe[:-1] + pe[1:])

                bin_means = np.zeros(N_JET, dtype=float)
                for jb in range(N_JET):
                    lo, hi = JET_EDGES[jb], min(JET_EDGES[jb + 1], 500.0)
                    m = (pe[:-1] >= lo - 1e-5) & (pe[1:] <= hi + 1e-5)
                    if m.any() and pv[m].sum() > 0:
                        bin_means[jb] = float(np.sum(pc[m] * pv[m]) / pv[m].sum())
                    else:
                        bin_means[jb] = 0.5 * (JET_EDGES[jb] + min(JET_EDGES[jb + 1], 600.0))

                reset_thn(h_r1d)
                if sys_name == "OO":
                    ax_cr = h_r1d.GetAxis(2)
                    ax_cr.SetRange(ax_cr.FindBin(clo), ax_cr.FindBin(chi))
                h2 = h_r1d.Projection(0, 1)  # y = axis0 (reco), x = axis1 (gen)
                M = np.array(
                    [[float(h2.GetBinContent(ix + 1, iy + 1)) for ix in range(N_JET)] for iy in range(N_JET)],
                    dtype=float,
                )

                deltas = {}
                mu_gen_given_reco = {}
                for jb in FIT_JBINS:
                    wg = M[jb, :]
                    if wg.sum() <= 0:
                        raise RuntimeError(f"Empty 1D reco row jb={jb} in {sys_name} {ctag} {prior}")
                    mg = float(np.sum(bin_means * wg) / wg.sum())
                    mu_gen_given_reco[jb] = mg
                    deltas[jb] = (float(bin_means[jb]) - mg) / mg

                const_shift = float(np.mean([deltas[jb] for jb in ANALYSIS_JBINS]))
                out[(sys_name, ctag, prior)] = {
                    "bin_means_mc": bin_means,
                    "mu_gen_given_reco": mu_gen_given_reco,
                    "deltas": deltas,
                    "const_shift": const_shift,
                    "M_1d": M,
                }
            f.Close()
    return out


def fit_run2_k_factors(
    mus: np.ndarray,
    rsb: np.ndarray,
    ersb: np.ndarray,
    shifts_info: dict,
    sys_name: str,
    ctag: str,
) -> dict:
    """Fit DATA R_S/B(mu_reco) across FIT_JBINS (20-300 GeV) and compute Run-2 K factors."""
    valid = np.array([
        (jb in FIT_JBINS) and np.isfinite(rsb[jb]) and (rsb[jb] > 0.0) and np.isfinite(ersb[jb]) and (ersb[jb] > 0.0)
        for jb in range(N_JET)
    ], dtype=bool)
    idx = np.where(valid)[0]
    if len(idx) < 4:
        raise RuntimeError(f"Too few valid R_S/B bins ({len(idx)}) for {sys_name} {ctag}")

    x_mu = mus[idx]
    y_r = rsb[idx]
    ey_r = ersb[idx]

    # Log-log pol2: ln R_S/B = c0 + c1 ln(pT) + c2 (ln pT)^2 (strictly positive everywhere)
    w_log = np.minimum(y_r / ey_r, 500.0)
    deg_log = 2 if len(idx) >= 5 else 1
    c_log = np.polyfit(np.log(x_mu), np.log(y_r), deg_log, w=w_log)
    p_log = np.poly1d(c_log)

    # Linear-space Run-2 pol2 (0-30, 30-50) / pol1 (50-90, pp) for cross-check & systematic envelope
    deg_lin = 2 if (sys_name == "OO" and ctag in ("C0-30", "C30-50")) else 1
    w_lin = 1.0 / np.maximum(ey_r, 1e-6 * np.abs(y_r))
    c_lin = np.polyfit(x_mu, y_r, deg_lin, w=w_lin)
    p_lin = np.poly1d(c_lin)

    deltas = shifts_info["deltas"]
    d_const = shifts_info["const_shift"]

    k_nom, k_lin, k_const, k_env_lo, k_env_hi = {}, {}, {}, {}, {}
    for jb in ANALYSIS_JBINS:
        mu = float(mus[jb])
        d_bin = float(deltas[jb])
        kn = float(np.exp(p_log(np.log(mu)) - p_log(np.log(mu * (1.0 + d_bin)))))
        kc = float(np.exp(p_log(np.log(mu)) - p_log(np.log(mu * (1.0 + d_const)))))
        v0, v1 = float(p_lin(mu)), float(p_lin(mu * (1.0 + d_bin)))
        kl = float(v0 / v1) if (v0 > 0.0 and v1 > 0.0) else kn

        kn = float(np.clip(kn, 0.35, 1.40))
        kc = float(np.clip(kc, 0.35, 1.40))
        kl = float(np.clip(kl, 0.35, 1.40))
        cands = [0.95 * kn, 1.05 * kn, kc, kl]
        k_nom[jb] = kn
        k_lin[jb] = kl
        k_const[jb] = kc
        k_env_lo[jb] = float(min(cands))
        k_env_hi[jb] = float(max(cands))

    return {
        "fit_jbins": [int(i) for i in idx],
        "c_log": [float(c) for c in c_log],
        "c_lin": [float(c) for c in c_lin],
        "deg_log": deg_log,
        "deg_lin": deg_lin,
        "k_nom": k_nom,
        "k_lin": k_lin,
        "k_const": k_const,
        "k_env_lo": k_env_lo,
        "k_env_hi": k_env_hi,
    }


def bayes_unfold_numpy(A: np.ndarray, T: np.ndarray, obs: np.ndarray, n_iter: int = 5) -> np.ndarray:
    """Exact NumPy mirror of RooUnfoldBayes(niter=n_iter, smoothit=False, handleFakes=False)."""
    P = np.zeros_like(A, dtype=float)
    pos_T = T > 0
    P[:, pos_T] = A[:, pos_T] / T[pos_T]
    eff = P.sum(axis=0)
    pos_eff = eff > 0

    n_hat = T.copy()
    for _ in range(n_iter):
        folded = P @ n_hat
        ratio = np.zeros_like(obs, dtype=float)
        pos_f = folded > 0
        ratio[pos_f] = obs[pos_f] / folded[pos_f]
        upd = P.T @ ratio
        n_next = np.zeros_like(n_hat)
        n_next[pos_eff] = n_hat[pos_eff] * upd[pos_eff] / eff[pos_eff]
        n_hat = n_next
    return n_hat


def compute_refold_metrics(
    A: np.ndarray,
    T: np.ndarray,
    u_counts: np.ndarray,
    obs_counts: np.ndarray,
    obs_err_counts: np.ndarray,
    dr_w: np.ndarray,
) -> tuple[dict[int, np.ndarray], dict[int, float], dict[int, float]]:
    """Forward-fold unfolded counts through P = A / T and compute shapeRatio, AN chi2, yield ratio."""
    P = np.zeros_like(A, dtype=float)
    pos_T = T > 0
    P[:, pos_T] = A[:, pos_T] / T[pos_T]
    ref_counts = P @ u_counts

    shape_ratios = {}
    chi2s = {}
    yield_ratios = {}
    for jb in ANALYSIS_JBINS:
        sl = slice(jb * N_DR, (jb + 1) * N_DR)
        rc = ref_counts[sl]
        mc = obs_counts[sl]
        me = obs_err_counts[sl]

        y_ref = float(rc[WIN].sum())
        y_meas = float(mc[WIN].sum())
        yr = y_ref / y_meas if y_meas > 0 else float("nan")
        yield_ratios[jb] = yr

        r_sh = np.zeros(N_DR, dtype=float)
        chi2 = 0.0
        if y_ref > 0 and y_meas > 0:
            ref_norm = (rc / dr_w) / y_ref
            meas_norm = (mc / dr_w) / y_meas
            meas_norm_err = (me / dr_w) / y_meas
            ok = meas_norm > 0
            r_sh[ok] = ref_norm[ok] / meas_norm[ok]
            ok_w = ok.copy()
            mask_w = np.zeros(N_DR, dtype=bool)
            mask_w[WIN] = True
            ok_w &= mask_w & (meas_norm_err > 0)
            chi2 = float(np.sum(((ref_norm[ok_w] - meas_norm[ok_w]) / meas_norm_err[ok_w]) ** 2))
        shape_ratios[jb] = r_sh
        chi2s[jb] = chi2
    return shape_ratios, chi2s, yield_ratios


def make_root_response_and_unfold(
    hM_tpl: ROOT.TH1D,
    hT_tpl: ROOT.TH1D,
    hA_tpl: ROOT.TH2D,
    obs_counts: np.ndarray,
    obs_err_counts: np.ndarray,
    cov_counts: np.ndarray,
    iters: list[int],
    cov_iters: set[int],
    dr_w: np.ndarray,
    handle_fakes: bool = False,
) -> dict:
    """Run RooUnfoldBayes on 352-bin DATA vector with exact measured covariance."""
    hM = hM_tpl.Clone("tmp_hM")
    hT = hT_tpl.Clone("tmp_hT")
    hA = hA_tpl.Clone("tmp_hA")
    # Clean flow bins
    hM.SetBinContent(0, 0.0); hM.SetBinError(0, 0.0)
    hM.SetBinContent(N_FLAT + 1, 0.0); hM.SetBinError(N_FLAT + 1, 0.0)
    hT.SetBinContent(0, 0.0); hT.SetBinError(0, 0.0)
    hT.SetBinContent(N_FLAT + 1, 0.0); hT.SetBinError(N_FLAT + 1, 0.0)
    for ix in range(N_FLAT + 2):
        hA.SetBinContent(ix, 0, 0.0); hA.SetBinError(ix, 0, 0.0)
        hA.SetBinContent(ix, N_FLAT + 1, 0.0); hA.SetBinError(ix, N_FLAT + 1, 0.0)
    for iy in range(N_FLAT + 2):
        hA.SetBinContent(0, iy, 0.0); hA.SetBinError(0, iy, 0.0)
        hA.SetBinContent(N_FLAT + 1, iy, 0.0); hA.SetBinError(N_FLAT + 1, iy, 0.0)

    # Zero measured & response rows below 20 GeV reco guard (jbin 0, 1)
    for i in range(1, 2 * N_DR + 1):
        hM.SetBinContent(i, 0.0); hM.SetBinError(i, 0.0)
        for j in range(1, N_FLAT + 1):
            hA.SetBinContent(i, j, 0.0); hA.SetBinError(i, j, 0.0)

    hObs = hM.Clone("tmp_hObs")
    hObs.Reset()
    for i in range(N_FLAT):
        hObs.SetBinContent(i + 1, float(obs_counts[i]))
        hObs.SetBinError(i + 1, float(obs_err_counts[i]))

    tmat = ROOT.TMatrixD(N_FLAT, N_FLAT)
    for i in range(N_FLAT):
        for j in range(N_FLAT):
            if cov_counts[i, j] != 0.0:
                tmat[i][j] = float(cov_counts[i, j])

    roo_resp = ROOT.RooUnfoldResponse(hM, hT, hA)

    # Extract numpy copies for forward refolding
    A_np, _ = th2_arrays(hA)
    _, T_np, _ = th1_arrays(hT)

    out_u_dens = {}
    out_u_cov = {}
    out_ref_ratio = {}
    out_ref_chi2 = {}
    out_ref_yratio = {}

    for it in iters:
        ub = ROOT.RooUnfoldBayes(roo_resp, hObs, it)
        ub.SetVerbose(-1)
        ub.HandleFakes(handle_fakes)
        if it in cov_iters:
            ub.SetMeasuredCov(tmat)
            hu = ub.Hunfold(ROOT.RooUnfolding.kCovariance)
            ecov = ub.Eunfold(ROOT.RooUnfolding.kCovariance)
            u_counts = np.array([float(hu.GetBinContent(i + 1)) for i in range(N_FLAT)], dtype=float)
            cov_blocks = {}
            for jb in ANALYSIS_JBINS:
                off = jb * N_DR
                blk = np.zeros((N_DR, N_DR), dtype=float)
                for a in range(N_DR):
                    for b in range(N_DR):
                        blk[a, b] = float(ecov(off + a, off + b)) / (dr_w[a] * dr_w[b])
                blk = 0.5 * (blk + blk.T)
                diag = np.diag(blk)
                if not np.all(np.isfinite(blk)):
                    raise RuntimeError(f"Non-finite unfolded covariance at N={it}, jb={jb}")
                if np.min(diag) < -1e-6 * max(1.0, float(np.max(diag))):
                    raise RuntimeError(f"Negative unfolded diag variance {np.min(diag)} at N={it}, jb={jb}")
                np.fill_diagonal(blk, np.maximum(0.0, diag))
                cov_blocks[jb] = blk
            out_u_cov[it] = cov_blocks
        else:
            hu = ub.Hunfold()
            u_counts = np.array([float(hu.GetBinContent(i + 1)) for i in range(N_FLAT)], dtype=float)

        dens_blocks = {}
        for jb in ANALYSIS_JBINS:
            off = jb * N_DR
            dens_blocks[jb] = u_counts[off:off + N_DR] / dr_w
        out_u_dens[it] = dens_blocks

        sr, ch, yr = compute_refold_metrics(A_np, T_np, u_counts, obs_counts, obs_err_counts, dr_w)
        out_ref_ratio[it] = sr
        out_ref_chi2[it] = ch
        out_ref_yratio[it] = yr

    return {
        "u_dens": out_u_dens,
        "u_cov": out_u_cov,
        "ref_ratio": out_ref_ratio,
        "ref_chi2": out_ref_chi2,
        "ref_yratio": out_ref_yratio,
    }


def run_mc_replicas_numpy(
    A_nom: np.ndarray,
    A_err: np.ndarray,
    T_nom: np.ndarray,
    obs_counts: np.ndarray,
    dr_w: np.ndarray,
    n_rep: int = 25,
    seed: int = 42,
    n_iter: int = 5,
) -> dict[int, np.ndarray]:
    """Evaluate 25 seeded MC response statistics replicas using exact NumPy mirror of RooUnfoldBayes."""
    rng = np.random.default_rng(seed)
    ms_nom = np.maximum(0.0, T_nom - A_nom.sum(axis=0))
    nz_i, nz_j = np.nonzero(A_nom > 0)
    nz_val = A_nom[nz_i, nz_j]
    nz_err = A_err[nz_i, nz_j]

    reps = {jb: np.zeros((n_rep, N_DR), dtype=float) for jb in ANALYSIS_JBINS}
    for r in range(n_rep):
        A_rep = A_nom.copy()
        A_rep[nz_i, nz_j] = np.maximum(0.0, nz_val + rng.normal(0.0, nz_err))
        T_rep = A_rep.sum(axis=0) + ms_nom
        u_c = bayes_unfold_numpy(A_rep, T_rep, obs_counts, n_iter=n_iter)
        for jb in ANALYSIS_JBINS:
            off = jb * N_DR
            reps[jb][r] = u_c[off:off + N_DR] / dr_w
    return reps


def run_component_reversions(
    A_full: np.ndarray, T_full: np.ndarray, M_full: np.ndarray,
    A_pyth: np.ndarray, T_pyth: np.ndarray, M_pyth: np.ndarray,
    obs_counts: np.ndarray,
    dr_w: np.ndarray,
    hM_tpl: ROOT.TH1D, hT_tpl: ROOT.TH1D, hA_tpl: ROOT.TH2D,
    n_iter: int = 5,
) -> dict:
    """Compute exact component-reversion & 2x2 factorial unfoldings for DIAG_JBINS (20-30..60-80 GeV)."""
    F_full = np.maximum(0.0, M_full - A_full.sum(axis=1))
    Miss_full = np.maximum(0.0, T_full - A_full.sum(axis=0))
    F_pyth = np.maximum(0.0, M_pyth - A_pyth.sum(axis=1))
    Miss_pyth = np.maximum(0.0, T_pyth - A_pyth.sum(axis=0))

    results = {}
    for jb_target in DIAG_JBINS:
        sl_t = slice(jb_target * N_DR, (jb_target + 1) * N_DR)
        # Fixed per-channel normalization anchor on diagonal truth bin jb_target
        s_full = float(T_full[sl_t].sum())
        s_pyth = float(T_pyth[sl_t].sum())
        alpha = s_full / s_pyth if s_pyth > 0 else 1.0

        A_p = A_pyth * alpha
        Miss_p = Miss_pyth * alpha
        F_p = F_pyth * alpha

        # Column masks for truth groups relative to jb_target
        mask_L = np.zeros(N_FLAT, dtype=bool)
        mask_S = np.zeros(N_FLAT, dtype=bool)
        mask_H = np.zeros(N_FLAT, dtype=bool)
        mask_L[:jb_target * N_DR] = True
        mask_S[jb_target * N_DR:(jb_target + 1) * N_DR] = True
        mask_H[(jb_target + 1) * N_DR:] = True

        variants = {
            "11_full": set(),
            "01_revL": {"L"},
            "10_revS": {"S"},
            "00_revLS": {"L", "S"},
            "revH": {"H"},
            "revF": {"F"},
            "revLHF": {"L", "H", "F"},
            "pythia_all": {"L", "S", "H", "F"},
        }
        v_out = {}
        for vname, rev_set in variants.items():
            A_v = A_full.copy()
            Miss_v = Miss_full.copy()
            F_v = F_full.copy()
            if "L" in rev_set:
                A_v[:, mask_L] = A_p[:, mask_L]
                Miss_v[mask_L] = Miss_p[mask_L]
            if "S" in rev_set:
                A_v[:, mask_S] = A_p[:, mask_S]
                Miss_v[mask_S] = Miss_p[mask_S]
            if "H" in rev_set:
                A_v[:, mask_H] = A_p[:, mask_H]
                Miss_v[mask_H] = Miss_p[mask_H]
            if "F" in rev_set:
                F_v[:] = F_p[:]
            T_v = A_v.sum(axis=0) + Miss_v
            u_c = bayes_unfold_numpy(A_v, T_v, obs_counts, n_iter=n_iter)
            v_out[vname] = u_c[sl_t] / dr_w

            # Also check RooUnfoldBayes with handleFakes=True for 11_full and revF
            if vname in ("11_full", "revF"):
                M_v = A_v.sum(axis=1) + F_v
                hM = hM_tpl.Clone("tmp_fM"); hT = hT_tpl.Clone("tmp_fT"); hA = hA_tpl.Clone("tmp_fA")
                hObs = hM_tpl.Clone("tmp_fO")
                hM.Reset(); hT.Reset(); hA.Reset(); hObs.Reset()
                for i in range(N_FLAT):
                    hM.SetBinContent(i + 1, float(M_v[i]))
                    hT.SetBinContent(i + 1, float(T_v[i]))
                    hObs.SetBinContent(i + 1, float(obs_counts[i]))
                nz_i, nz_j = np.nonzero(A_v > 0)
                for ii, jj in zip(nz_i, nz_j):
                    hA.SetBinContent(int(ii) + 1, int(jj) + 1, float(A_v[ii, jj]))
                resp = ROOT.RooUnfoldResponse(hM, hT, hA)
                for hf_tag, hf_flag in (("hf0", False), ("hf1", True)):
                    ub = ROOT.RooUnfoldBayes(resp, hObs, n_iter)
                    ub.SetVerbose(-1)
                    ub.HandleFakes(hf_flag)
                    hu = ub.Hunfold()
                    uc = np.array([float(hu.GetBinContent(jb_target * N_DR + b + 1)) for b in range(N_DR)], dtype=float)
                    v_out[f"{vname}_{hf_tag}"] = uc / dr_w

        results[jb_target] = v_out
    return results


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("[cache] Step 1/4: Computing MC 1D jet-pT response shifts...", flush=True)
    mc_shifts = compute_mc_1d_shifts()

    f_oo_data = ROOT.TFile.Open(OO_DATA_PATH, "READ")
    f_pp_data = ROOT.TFile.Open(PP_DATA_PATH, "READ")
    if not f_oo_data or f_oo_data.IsZombie() or not f_pp_data or f_pp_data.IsZombie():
        raise RuntimeError("Cannot open DATA ROOT files")

    data_files = {"OO": f_oo_data, "pp": f_pp_data}
    data_eecs = {"OO": f_oo_data.Get("energyEnergyCorrelator"), "pp": f_pp_data.Get("energyEnergyCorrelator")}
    data_covs = {"OO": f_oo_data.Get("jetPtUnfoldingCovariance"), "pp": f_pp_data.Get("jetPtUnfoldingCovariance")}

    mean_pts = {
        "OO": compute_data_mean_pts(f_oo_data, True),
        "pp": compute_data_mean_pts(f_pp_data, False),
    }

    # Open projected MC files
    mc_files = {k: ROOT.TFile.Open(str(p), "READ") for k, p in MC_PROJ.items()}
    for k, f in mc_files.items():
        if not f or f.IsZombie():
            raise RuntimeError(f"Cannot open projected MC {k}: {MC_PROJ[k]}")

    # Storage dictionaries
    npz_data: dict[str, np.ndarray] = {}
    summary: dict = {
        "jet_edges": [float(x) for x in JET_EDGES],
        "analysis_jbins": ANALYSIS_JBINS,
        "fit_jbins": FIT_JBINS,
        "diag_jbins": DIAG_JBINS,
        "win_slice": [WIN.start, WIN.stop],
        "track_specs": [{"idx": idx, "pt_min": pt, "tag": tag} for idx, pt, tag in TRACK_SPECS],
        "data_mean_pt": {},
        "data_jet_counts": {},
        "mc_1d_shifts": {},
        "run2_k_fits": {},
        "unfolding_qa": {},
    }

    for sys_name in ("OO", "pp"):
        for ctag, (mus, cnts) in mean_pts[sys_name].items():
            summary["data_mean_pt"][f"{sys_name}_{ctag}"] = [round(float(x), 3) for x in mus]
            summary["data_jet_counts"][f"{sys_name}_{ctag}"] = [int(round(float(x))) for x in cnts]
            npz_data[f"mu_data__{sys_name}__{ctag}"] = mus
            npz_data[f"jet_counts_data__{sys_name}__{ctag}"] = cnts

    for (sys_name, ctag, prior), sinfo in mc_shifts.items():
        summary["mc_1d_shifts"][f"{sys_name}_{ctag}_{prior}"] = {
            "const_shift": round(sinfo["const_shift"], 5),
            "deltas": {f"J{int(JET_EDGES[jb])}_{int(JET_EDGES[jb+1])}": round(v, 5) for jb, v in sinfo["deltas"].items()},
        }
        npz_data[f"mc_1d_M__{sys_name}__{ctag}__{prior}"] = sinfo["M_1d"]
        npz_data[f"mc_1d_bmeans__{sys_name}__{ctag}__{prior}"] = sinfo["bin_means_mc"]

    dr_edges_ref = None
    dr_w_ref = None
    numpy_parity_checked = False

    print("[cache] Step 2/4: Extracting DATA projections, covariance slices, Run-2 K fits, and unfolding...", flush=True)
    for sys_name, ctag, clbl, c_data_1b, c_mc_tag, _, _ in CHANNELS:
        h_eec = data_eecs[sys_name]
        h_cov = data_covs[sys_name]
        mus_ch = mean_pts[sys_name][ctag][0]

        for power in (1, 2):
            for t_idx, t_pt, t_tag in TRACK_SPECS:
                is_full_t = t_idx in FULL_T_INDICES
                # 1. Extract all-jet stabilized pure-UE shapes (jbin 2..10 -> 1-based 3..11) for pairings 5, 7, 8
                ue_all = {}
                for p_1b in (5, 7, 8):
                    edges, c_all, e_all = project_eec_1d(h_eec, 3, 11, t_idx, c_data_1b, p_1b, power)
                    if dr_edges_ref is None:
                        dr_edges_ref = edges.copy()
                        dr_w_ref = np.diff(edges)
                        npz_data["dr_edges"] = dr_edges_ref
                    stab_lo = int(np.searchsorted(edges, 0.008, side="right")) - 1
                    stab_hi = int(np.searchsorted(edges, 0.39, side="right"))
                    area_all = float(c_all[stab_lo:stab_hi].sum())
                    ue_all[p_1b] = (c_all, e_all, area_all, stab_lo, stab_hi)

                obs_counts = np.zeros(N_FLAT, dtype=float)
                obs_err_counts = np.zeros(N_FLAT, dtype=float)
                rsb_arr = np.full(N_JET, np.nan, dtype=float)
                ersb_arr = np.full(N_JET, np.nan, dtype=float)

                # Project all reco jet bins jbin 2..10 (20..5020 GeV) for SignalConePair, and 2..8 for B_mix
                for jb in range(2, N_JET):
                    _, raw_c, raw_e = project_eec_1d(h_eec, jb + 1, jb + 1, t_idx, c_data_1b, 1, power)
                    obs_counts[jb * N_DR:(jb + 1) * N_DR] = raw_c
                    obs_err_counts[jb * N_DR:(jb + 1) * N_DR] = raw_e

                    if jb in FIT_JBINS:
                        _, jm1_c, jm1_e = project_eec_1d(h_eec, jb + 1, jb + 1, t_idx, c_data_1b, 4, power)
                        _, jm2_c, jm2_e = project_eec_1d(h_eec, jb + 1, jb + 1, t_idx, c_data_1b, 6, power)

                        ue_bin = {}
                        for p_1b in (5, 7, 8):
                            _, bc, be = project_eec_1d(h_eec, jb + 1, jb + 1, t_idx, c_data_1b, p_1b, power)
                            c_all, e_all, area_all, stab_lo, stab_hi = ue_all[p_1b]
                            target = float(bc[stab_lo:stab_hi].sum())
                            if target > 0.0 and area_all > 0.0:
                                sc = target / area_all
                                e_target = math.sqrt(float(np.sum(be[stab_lo:stab_hi] ** 2)))
                                bc_s = c_all * sc
                                # Propagate both shape error and bin-integral scale error
                                rel_sc = e_target / target
                                be_s = np.sqrt((e_all * sc) ** 2 + (bc_s * rel_sc) ** 2)
                                ue_bin[p_1b] = (bc_s, be_s)
                            else:
                                ue_bin[p_1b] = (bc, be)

                        m11_c, m11_e = ue_bin[5]
                        m12_c, m12_e = ue_bin[7]
                        m22_c, m22_e = ue_bin[8]

                        bmix_c = 0.5 * (jm1_c + jm2_c) + 0.5 * (m11_c + m22_c) - m12_c
                        bmix_v_c = 0.25 * (jm1_e ** 2 + jm2_e ** 2 + m11_e ** 2 + m22_e ** 2) + m12_e ** 2

                        raw_d = raw_c / dr_w_ref
                        raw_v_d = (raw_e / dr_w_ref) ** 2
                        bmix_d = bmix_c / dr_w_ref
                        bmix_v_d = bmix_v_c / (dr_w_ref ** 2)

                        npz_data[f"raw_d__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"] = raw_d
                        npz_data[f"raw_v__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"] = raw_v_d
                        npz_data[f"bmix_d__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"] = bmix_d
                        npz_data[f"bmix_v__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"] = bmix_v_d

                        # R_S/B over Delta r < 0.40 (bins 0..26 inclusive)
                        top = 27
                        I_raw = float(raw_c[:top].sum())
                        eI_raw = math.sqrt(float(np.sum(raw_e[:top] ** 2)))
                        I_bg = float(bmix_c[:top].sum())
                        eI_bg = math.sqrt(float(np.sum(bmix_v_c[:top])))
                        if I_bg > 0.0 and I_raw > I_bg:
                            rsb_arr[jb] = (I_raw - I_bg) / I_bg
                            ersb_arr[jb] = (I_raw / I_bg) * math.hypot(eI_raw / I_raw, eI_bg / I_bg)

                npz_data[f"obs_counts__{sys_name}__{ctag}__n{power}__{t_tag}"] = obs_counts
                npz_data[f"rsb__{sys_name}__{ctag}__n{power}__{t_tag}"] = rsb_arr
                npz_data[f"ersb__{sys_name}__{ctag}__n{power}__{t_tag}"] = ersb_arr

                # 2. Run-2 K fits for both priors
                priors_to_run = ("dataMatched", "pythiaPrior") if is_full_t else ("dataMatched",)
                for prior in priors_to_run:
                    kinfo = fit_run2_k_factors(mus_ch, rsb_arr, ersb_arr, mc_shifts[(sys_name, ctag, prior)], sys_name, ctag)
                    summary["run2_k_fits"][f"{sys_name}_{ctag}_n{power}_{t_tag}_{prior}"] = kinfo

                # 3. Exact measured covariance slice
                cov_counts = project_cov_slice(h_cov, t_idx, c_data_1b, power)

                # 4. Unfold with dataMatched (and pythiaPrior for T0, T1, T3)
                for prior in priors_to_run:
                    fmc = mc_files[(sys_name, prior, power)]
                    tag_mc = f"{c_mc_tag}T{t_idx}"
                    hM = fmc.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{tag_mc}")
                    hT = fmc.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{tag_mc}")
                    hA = fmc.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{tag_mc}")
                    if not (hM and hT and hA):
                        raise RuntimeError(f"Missing response histograms {tag_mc} in {sys_name}/{prior}/n{power}")

                    # Save compact response arrays for T0 and T3 (used in diagnostics & posterior plots)
                    if t_idx in (0, 3) and power == 1:
                        A_raw, A_raw_err = th2_arrays(hA)
                        _, M_raw, _ = th1_arrays(hM)
                        _, T_raw, _ = th1_arrays(hT)
                        A_raw[:2 * N_DR, :] = 0.0
                        M_raw[:2 * N_DR] = 0.0
                        npz_data[f"mc_A__{sys_name}__{ctag}__n{power}__{t_tag}__{prior}"] = A_raw
                        npz_data[f"mc_M__{sys_name}__{ctag}__n{power}__{t_tag}__{prior}"] = M_raw
                        npz_data[f"mc_T__{sys_name}__{ctag}__n{power}__{t_tag}__{prior}"] = T_raw

                    if is_full_t:
                        iters = list(range(1, 17))
                        cov_iters = {4, 5, 6, 7, 8} if prior == "dataMatched" else {5}
                    else:
                        iters = [5]
                        cov_iters = {5}

                    ures = make_root_response_and_unfold(
                        hM, hT, hA, obs_counts, obs_err_counts, cov_counts,
                        iters=iters, cov_iters=cov_iters, dr_w=dr_w_ref, handle_fakes=False,
                    )
                    for it in iters:
                        for jb in ANALYSIS_JBINS:
                            npz_data[f"u_d__{sys_name}__{ctag}__n{power}__{t_tag}__{prior}__N{it}__J{jb}"] = ures["u_dens"][it][jb]
                            npz_data[f"ref_sh__{sys_name}__{ctag}__n{power}__{t_tag}__{prior}__N{it}__J{jb}"] = ures["ref_ratio"][it][jb]
                            if it in cov_iters:
                                npz_data[f"u_cov__{sys_name}__{ctag}__n{power}__{t_tag}__{prior}__N{it}__J{jb}"] = ures["u_cov"][it][jb]

                    # Save refolding chi2 & yield ratios in JSON
                    qa_key = f"{sys_name}_{ctag}_n{power}_{t_tag}_{prior}"
                    summary["unfolding_qa"][qa_key] = {
                        f"J{jb}": {
                            "ref_chi2_by_N": [round(float(ures["ref_chi2"][it][jb]), 3) for it in iters],
                            "ref_yratio_N5": round(float(ures["ref_yratio"][5][jb]), 5),
                            "y_scale_N5": round(
                                float(np.sum(ures["u_dens"][5][jb] * dr_w_ref) / max(np.sum(obs_counts[jb * N_DR:(jb + 1) * N_DR]), 1e-30)),
                                5,
                            ),
                        }
                        for jb in ANALYSIS_JBINS
                    }

                    # Verify NumPy mirror parity once & run 25 MC replicas for dataMatched on T0, T1, T3
                    if prior == "dataMatched" and is_full_t:
                        A_np, A_err_np = th2_arrays(hA)
                        _, T_np, _ = th1_arrays(hT)
                        A_np[:2 * N_DR, :] = 0.0
                        A_err_np[:2 * N_DR, :] = 0.0
                        if not numpy_parity_checked:
                            u_np = bayes_unfold_numpy(A_np, T_np, obs_counts, n_iter=5)
                            max_rel = max(
                                float(np.max(np.abs(u_np[jb * N_DR:(jb + 1) * N_DR] / dr_w_ref - ures["u_dens"][5][jb])) / max(float(np.max(ures["u_dens"][5][jb])), 1e-30))
                                for jb in ANALYSIS_JBINS
                            )
                            print(f"[cache] NumPy vs RooUnfoldBayes(N=5, handleFakes=False) max rel diff = {max_rel:.3e}", flush=True)
                            if max_rel > 1e-6:
                                raise RuntimeError(f"NumPy mirror parity failed: {max_rel}")
                            numpy_parity_checked = True

                        reps = run_mc_replicas_numpy(A_np, A_err_np, T_np, obs_counts, dr_w_ref, n_rep=25, seed=40 + power, n_iter=5)
                        for jb in ANALYSIS_JBINS:
                            npz_data[f"mc_reps__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"] = reps[jb]

                        # Also store handleFakes=True at N=5 for diagnostic cross-check
                        if t_idx in (0, 3) and power == 1:
                            ures_hf = make_root_response_and_unfold(
                                hM, hT, hA, obs_counts, obs_err_counts, cov_counts,
                                iters=[5], cov_iters=set(), dr_w=dr_w_ref, handle_fakes=True,
                            )
                            for jb in ANALYSIS_JBINS:
                                npz_data[f"u_d_hf1__{sys_name}__{ctag}__n{power}__{t_tag}__N5__J{jb}"] = ures_hf["u_dens"][5][jb]

                # 5. Component reversion & 2x2 factorial diagnostics for n=1, T3 and T0
                if power == 1 and t_idx in (0, 3):
                    tag_mc = f"{c_mc_tag}T{t_idx}"
                    f_full = mc_files[(sys_name, "dataMatched", 1)]
                    f_pyth = mc_files[(sys_name, "pythiaPrior", 1)]
                    hM_f = f_full.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{tag_mc}")
                    hT_f = f_full.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{tag_mc}")
                    hA_f = f_full.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{tag_mc}")
                    hM_p = f_pyth.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{tag_mc}")
                    hT_p = f_pyth.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{tag_mc}")
                    hA_p = f_pyth.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{tag_mc}")

                    A_f, _ = th2_arrays(hA_f); _, M_f, _ = th1_arrays(hM_f); _, T_f, _ = th1_arrays(hT_f)
                    A_p, _ = th2_arrays(hA_p); _, M_p, _ = th1_arrays(hM_p); _, T_p, _ = th1_arrays(hT_p)
                    A_f[:2 * N_DR, :] = 0.0; M_f[:2 * N_DR] = 0.0
                    A_p[:2 * N_DR, :] = 0.0; M_p[:2 * N_DR] = 0.0

                    comp_res = run_component_reversions(
                        A_f, T_f, M_f, A_p, T_p, M_p, obs_counts, dr_w_ref, hM_f, hT_f, hA_f, n_iter=5
                    )
                    for jb_t, vdict in comp_res.items():
                        for vname, arr in vdict.items():
                            npz_data[f"comp__{sys_name}__{ctag}__{t_tag}__J{jb_t}__{vname}"] = arr

                print(f"[cache] Done {sys_name} {ctag} n={power} {t_tag} ({time.time() - t0:.1f}s)", flush=True)

    print("[cache] Step 3/4: Saving compressed NPZ bundle and JSON summary...", flush=True)
    summary["pipeline_id"] = "LEGACY_POST_SUBTRACT_INCLUSIVE_SUBEVENT2_BASELINE"
    npz_path = OUT_DIR / "lowpt_data_unfolding_bundle.npz"
    json_path = OUT_DIR / "lowpt_data_summary.json"
    np.savez_compressed(str(npz_path), **npz_data)
    json_path.write_text(json.dumps(summary, indent=2) + "\n")

    # Quick signal positivity audit across all channels/powers/thresholds/jet bins
    print("[cache] Step 4/4: Auditing signal positivity across all 6 jet bins & 5 track thresholds...", flush=True)
    neg_count = 0
    for sys_name, ctag, _, _, _, _, _ in CHANNELS:
        is_oo = sys_name == "OO"
        for power in (1, 2):
            for t_idx, _, t_tag in TRACK_SPECS:
                kinfo = summary["run2_k_fits"][f"{sys_name}_{ctag}_n{power}_{t_tag}_dataMatched"]
                for jb in ANALYSIS_JBINS:
                    u = npz_data[f"u_d__{sys_name}__{ctag}__n{power}__{t_tag}__dataMatched__N5__J{jb}"]
                    r = npz_data[f"raw_d__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
                    b = npz_data[f"bmix_d__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
                    ys = float(np.sum(u * dr_w_ref) / np.sum(r * dr_w_ref))
                    kv = kinfo["k_nom"][jb] if is_oo else 0.0
                    s = u - kv * ys * b
                    area = float(np.sum(s[WIN] * dr_w_ref[WIN]))
                    min_s = float(np.min(s[WIN]))
                    if area <= 0 or min_s <= 0:
                        neg_count += 1
                        print(f"  WARN: {sys_name} {ctag} n={power} {t_tag} J{jb}: area={area:.3e}, min_s={min_s:.3e}, K={kv:.3f}")
    print(f"[cache] Audit complete: {neg_count} non-positive bin warnings. Saved {len(npz_data)} arrays -> {npz_path} ({npz_path.stat().st_size / 1e6:.2f} MB) in {time.time() - t0:.1f}s.", flush=True)

    for f in mc_files.values():
        f.Close()
    f_oo_data.Close()
    f_pp_data.Close()


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
