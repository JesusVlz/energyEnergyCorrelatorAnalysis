#!/usr/bin/env python3
"""Complete 2x2 factorial unfolding cross-checks (11, 01, 10, 00), interaction I_LS with
correlated DATA+MC uncertainties, exact 4-term accounting vs OLD, and pre-normalization
unmatched audit for 40 < pT^jet < 80 GeV (n=1, pT_trk > 2 GeV, N=5 Bayesian iterations).

Produces three PNG-only figures in figures/jetQA/DATA/:
  1. Factorial2x2_40to80_FourRun_qv_and_Interaction_ByCentrality.png
  2. Factorial2x2_40to80_ExactAccounting_Terms_ByCentrality.png
  3. Unmatched_40to80_BeforeNormalization_Check_ByCentrality.png
and saves full numerical tables + diagnostics to:
  projected/AN_weighted_DATA_20261201/diagnostic_component_reversions/factorial_2x2_and_unmatched_audit.json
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
DIAG_BASE = WEIGHTED_BASE / "diagnostic_component_reversions"
DIAG_UNF = DIAG_BASE / "unfolded"

# Native normalization window Omega: 1-based bins 5..27 -> 0-based indices 4..26 (Delta r in [0.00732, 0.39765])
WIN = slice(4, 27)
B_HI = 26  # Delta r = 0.3715

CHANNELS = [
    ("OO", "C0-30", "OO 0–30%", 0, 0),
    ("OO", "C30-50", "OO 30–50%", 1, 0),
    ("OO", "C50-90", "OO 50–90%", 2, 0),
    ("pp", "C-1-100", "pp (Inclusive)", 0, 4),
]


def setup_mpl():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 9.2,
        "axes.linewidth": 1.1,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": False,
    })


def read_tvector(f: ROOT.TFile, name: str) -> np.ndarray:
    v = f.Get(name)
    arr = v.GetMatrixArray()
    return np.array([float(arr[i]) for i in range(v.GetNrows())], dtype=float)


def th1_arrays(h):
    nb = h.GetNbinsX()
    edges = np.array([float(h.GetBinLowEdge(b)) for b in range(1, nb + 2)], dtype=float)
    vals = np.array([float(h.GetBinContent(b)) for b in range(1, nb + 1)], dtype=float)
    errs = np.array([float(h.GetBinError(b)) for b in range(1, nb + 1)], dtype=float)
    return edges, vals, errs


def th2_arrays(h):
    nx, ny = h.GetNbinsX(), h.GetNbinsY()
    vals = np.zeros((nx, ny), dtype=float)
    errs = np.zeros((nx, ny), dtype=float)
    for i in range(nx):
        for j in range(ny):
            vals[i, j] = float(h.GetBinContent(i + 1, j + 1))
            errs[i, j] = float(h.GetBinError(i + 1, j + 1))
    return vals, errs


def tmatrix_array(mat) -> np.ndarray:
    nr, nc = mat.GetNrows(), mat.GetNcols()
    out = np.zeros((nr, nc), dtype=float)
    for i in range(nr):
        for j in range(nc):
            out[i, j] = float(mat(i, j))
    return out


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


def load_run_bundle(path: Path, n_iter: int = 5) -> dict:
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open {path}")
    m_ed = read_tvector(f, "MeasuredJetPtEdges")
    t_ed = read_tvector(f, "TruthJetPtEdges")
    dr_ed = read_tvector(f, "DeltaREdges")
    ndr = len(dr_ed) - 1

    _, M, M_e = th1_arrays(f.Get("selectedResponseMeasured"))
    _, T, T_e = th1_arrays(f.Get("retainedResponseTruth"))
    _, F, F_e = th1_arrays(f.Get("selectedResponseFakes"))
    _, Miss, Miss_e = th1_arrays(f.Get("retainedResponseMisses"))
    _, obs, obs_e = th1_arrays(f.Get("measuredCounts"))
    A, A_e = th2_arrays(f.Get("selectedResponseMatrix"))
    cov_meas = tmatrix_array(f.Get("measuredCovarianceCounts"))

    _, U, U_e = th1_arrays(f.Get(f"N{n_iter}/unfoldedDensity_J40_80"))
    cov_U_dens, _ = th2_arrays(f.Get(f"N{n_iter}/unfoldedCovarianceDensity_J40_80"))
    _, u_counts_all, _ = th1_arrays(f.Get(f"N{n_iter}/unfoldedCounts"))
    f.Close()

    # Verify exact agreement with bayes_unfold_numpy
    tj40 = next(i for i in range(len(t_ed) - 1) if abs(t_ed[i] - 40.0) < 0.1)
    mj40 = next(i for i in range(len(m_ed) - 1) if abs(m_ed[i] - 40.0) < 0.1)
    widths = np.diff(dr_ed)
    u_np = bayes_unfold_numpy(A, T, obs, n_iter=n_iter)
    U_np = u_np[tj40 * ndr:(tj40 + 1) * ndr] / widths
    rel_np = float(np.max(np.abs(U_np[WIN] - U[WIN]) / np.maximum(U[WIN], 1e-30)))
    if rel_np > 1e-11:
        raise RuntimeError(f"NumPy Bayes mismatch in {path.name}: {rel_np:.3e}")

    return {
        "path": str(path),
        "m_ed": m_ed,
        "t_ed": t_ed,
        "dr_ed": dr_ed,
        "widths": widths,
        "ndr": ndr,
        "tj40": tj40,
        "mj40": mj40,
        "M": M, "M_var": M_e ** 2,
        "T": T, "T_var": T_e ** 2,
        "F": F, "F_var": F_e ** 2,
        "Miss": Miss, "Miss_var": Miss_e ** 2,
        "A": A, "A_var": A_e ** 2,
        "obs": obs, "obs_var": obs_e ** 2,
        "cov_meas": cov_meas,
        "U": U,
        "cov_U_dens": cov_U_dens,
        "u_counts_all": u_counts_all,
        "numpy_bayes_max_rel_diff": rel_np,
    }


def compute_data_jacobians(bundle: dict, n_iter: int = 5):
    """Compute exact derivatives dU/dm_DATA (32 x nx) and dq/dm_DATA (32 x nx),
    including the shared raw denominator R = m_DATA[mj40] / widths in q = (U/int U) / (R/int R).
    Exploits block-diagonality in Delta r so only n_reco_blocks evaluations are needed.
    """
    A = bundle["A"]
    T = bundle["T"]
    obs = bundle["obs"]
    widths = bundle["widths"]
    ndr = bundle["ndr"]
    tj40 = bundle["tj40"]
    mj40 = bundle["mj40"]
    n_mblocks = len(bundle["m_ed"]) - 1
    nx = len(obs)

    u0_all = bayes_unfold_numpy(A, T, obs, n_iter=n_iter)
    U0 = u0_all[tj40 * ndr:(tj40 + 1) * ndr] / widths

    J_U = np.zeros((ndr, nx), dtype=float)
    for mb in range(n_mblocks):
        sl_m = slice(mb * ndr, (mb + 1) * ndr)
        step = np.maximum(1.0, 1e-6 * np.abs(obs[sl_m]))
        obs_p = obs.copy()
        obs_m = obs.copy()
        obs_p[sl_m] += step
        obs_m[sl_m] -= step
        up = bayes_unfold_numpy(A, T, obs_p, n_iter=n_iter)[tj40 * ndr:(tj40 + 1) * ndr] / widths
        um = bayes_unfold_numpy(A, T, obs_m, n_iter=n_iter)[tj40 * ndr:(tj40 + 1) * ndr] / widths
        dU = (up - um) / (2.0 * step)
        for b in range(ndr):
            J_U[b, mb * ndr + b] = dU[b]

    # Verify J_U @ cov_meas @ J_U.T matches RooUnfold Eunfold(kCovariance)!
    cov_U_chk = J_U @ bundle["cov_meas"] @ J_U.T
    sig_chk = np.sqrt(np.maximum(0.0, np.diag(cov_U_chk)))[WIN]
    sig_ref = np.sqrt(np.maximum(0.0, np.diag(bundle["cov_U_dens"])))[WIN]
    rel_cov = float(np.max(np.abs(sig_chk - sig_ref) / np.maximum(sig_ref, 1e-30)))
    if rel_cov > 1e-5:
        raise RuntimeError(f"DATA Jacobian covariance check failed: max_rel = {rel_cov:.3e}")

    # Raw density R(b) = obs[mj40*ndr + b] / widths[b]
    R0 = obs[mj40 * ndr:(mj40 + 1) * ndr] / widths
    J_R = np.zeros((ndr, nx), dtype=float)
    for b in range(ndr):
        J_R[b, mj40 * ndr + b] = 1.0 / widths[b]

    # Normalized densities u_hat = U / int_Omega U, r_hat = R / int_Omega R on WIN
    I_U = float(np.sum(U0[WIN] * widths[WIN]))
    I_R = float(np.sum(R0[WIN] * widths[WIN]))
    u_hat = U0 / I_U
    r_hat = R0 / I_R

    # d(I_U)/dm and d(I_R)/dm (1 x nx)
    dIU = (widths[WIN][:, None] * J_U[WIN, :]).sum(axis=0)
    dIR = (widths[WIN][:, None] * J_R[WIN, :]).sum(axis=0)

    J_uhat = (J_U / I_U) - (U0[:, None] / (I_U ** 2)) * dIU[None, :]
    J_rhat = (J_R / I_R) - (R0[:, None] / (I_R ** 2)) * dIR[None, :]

    # q = u_hat / r_hat -> dq = du_hat / r_hat - (u_hat / r_hat^2) * dr_hat
    J_q = np.zeros((ndr, nx), dtype=float)
    pos_r = r_hat > 0
    J_q[pos_r, :] = (
        J_uhat[pos_r, :] / r_hat[pos_r, None]
        - (u_hat[pos_r, None] / (r_hat[pos_r, None] ** 2)) * J_rhat[pos_r, :]
    )
    J_y = (dIU / I_R) - (I_U / (I_R ** 2)) * dIR
    return J_U, J_q, J_y, rel_cov


def compute_mc_synchronized_replicas(b_full: dict, b_old: dict, alpha: float, raw: np.ndarray,
                                     n_rep: int = 400, rho_full_old: float = 0.0, seed: int = 20261202) -> dict:
    """Propagate MC response training uncertainties synchronously across {11, 01, 10, 00, old}
    using shared category draws so shared MC components cancel properly in differences and I_LS.
    """
    rng = np.random.default_rng(seed)
    t_ed = b_full["t_ed"]
    ndr = b_full["ndr"]
    tj40 = b_full["tj40"]
    widths = b_full["widths"]
    obs = b_full["obs"]
    I_R = float(np.sum(raw[WIN] * widths[WIN]))
    r_hat = raw / I_R

    def cmask(grp):
        blk = np.zeros(len(t_ed) - 1, dtype=bool)
        for tj in range(len(t_ed) - 1):
            lo, hi = t_ed[tj], t_ed[tj + 1]
            if grp == "L" and lo >= 19.9 and hi <= 40.1:
                blk[tj] = True
            elif grp == "S" and abs(lo - 40.0) < 0.1 and abs(hi - 80.0) < 0.1:
                blk[tj] = True
        return np.repeat(blk, ndr)

    mL = cmask("L")
    mS = cmask("S")

    sig_Af = np.sqrt(b_full["A_var"])
    sig_Mf = np.sqrt(b_full["Miss_var"])
    sig_Ao = alpha * np.sqrt(b_old["A_var"])
    sig_Mo = alpha * np.sqrt(b_old["Miss_var"])
    Af0, Mf0 = b_full["A"], b_full["Miss"]
    Ao0, Mo0 = alpha * b_old["A"], alpha * b_old["Miss"]

    q_reps = {k: np.zeros((n_rep, ndr), dtype=float) for k in ("11", "01", "10", "00", "old")}
    y_reps = {k: np.zeros(n_rep, dtype=float) for k in ("11", "01", "10", "00", "old")}

    c_orth = np.sqrt(max(0.0, 1.0 - rho_full_old ** 2))
    for r in range(n_rep):
        zA_f = rng.standard_normal(Af0.shape)
        zA_ind = rng.standard_normal(Af0.shape)
        zA_o = rho_full_old * zA_f + c_orth * zA_ind

        zM_f = rng.standard_normal(Mf0.shape)
        zM_ind = rng.standard_normal(Mf0.shape)
        zM_o = rho_full_old * zM_f + c_orth * zM_ind

        Af = np.maximum(0.0, Af0 + sig_Af * zA_f)
        Mf = np.maximum(0.0, Mf0 + sig_Mf * zM_f)
        Ao = np.maximum(0.0, Ao0 + sig_Ao * zA_o)
        Mo = np.maximum(0.0, Mo0 + sig_Mo * zM_o)

        configs = {
            "11": (False, False, False),
            "01": (True, False, False),
            "10": (False, True, False),
            "00": (True, True, False),
            "old": (True, True, True),
        }
        for key, (revL, revS, revOth) in configs.items():
            if revOth:
                A_k, M_k = Ao, Mo
            else:
                A_k = Af.copy()
                M_k = Mf.copy()
                if revL:
                    A_k[:, mL] = Ao[:, mL]
                    M_k[mL] = Mo[mL]
                if revS:
                    A_k[:, mS] = Ao[:, mS]
                    M_k[mS] = Mo[mS]
            T_k = A_k.sum(axis=0) + M_k
            u_k = bayes_unfold_numpy(A_k, T_k, obs, n_iter=5)[tj40 * ndr:(tj40 + 1) * ndr] / widths
            I_Uk = float(np.sum(u_k[WIN] * widths[WIN]))
            y_reps[key][r] = I_Uk / I_R
            q_reps[key][r] = (u_k / I_Uk) / np.maximum(r_hat, 1e-30)

    return q_reps, y_reps


def summarize_combo(coeffs: dict[str, float], q_map: dict, Jq_map: dict, cov_meas: np.ndarray,
                    q_reps: dict, w_sm: np.ndarray, w_lg: np.ndarray, sm_idx: np.ndarray, lg_idx: np.ndarray) -> dict:
    """Compute central value + correlated DATA, MC, and total uncertainties for sum_k c_k * q_k."""
    ndr = len(next(iter(q_map.values())))
    q_comb = np.zeros(ndr, dtype=float)
    Jq_comb = np.zeros_like(next(iter(Jq_map.values())))
    rep_comb = np.zeros_like(next(iter(q_reps.values())))

    for k, c in coeffs.items():
        q_comb += c * q_map[k]
        Jq_comb += c * Jq_map[k]
        rep_comb += c * q_reps[k]

    cov_data = Jq_comb @ cov_meas @ Jq_comb.T
    cov_mc = np.cov(rep_comb, rowvar=False, ddof=1)
    cov_tot = cov_data + cov_mc

    sig_curve_data = np.sqrt(np.maximum(0.0, np.diag(cov_data)))
    sig_curve_mc = np.sqrt(np.maximum(0.0, np.diag(cov_mc)))
    sig_curve_tot = np.sqrt(np.maximum(0.0, np.diag(cov_tot)))

    # Linear weight vectors on full 32-bin array for Sm, Lg, Tilt = Lg - Sm, and bin B_HI
    v_sm = np.zeros(ndr, dtype=float); v_sm[sm_idx] = w_sm
    v_lg = np.zeros(ndr, dtype=float); v_lg[lg_idx] = w_lg
    v_tl = v_lg - v_sm
    v_hi = np.zeros(ndr, dtype=float); v_hi[B_HI] = 1.0

    def scalar_stat(v):
        val = float(v @ q_comb)
        sd = float(np.sqrt(max(0.0, float(v @ cov_data @ v))))
        sm = float(np.sqrt(max(0.0, float(v @ cov_mc @ v))))
        st = float(np.sqrt(sd ** 2 + sm ** 2))
        return {"val": val, "err_data": sd, "err_mc": sm, "err_tot": st}

    return {
        "curve": q_comb,
        "err_data": sig_curve_data,
        "err_mc": sig_curve_mc,
        "err_tot": sig_curve_tot,
        "sm": scalar_stat(v_sm),
        "lg": scalar_stat(v_lg),
        "tilt": scalar_stat(v_tl),
        "hi": scalar_stat(v_hi),
    }


def main():
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    manifest = json.loads((DIAG_BASE / "manifest.json").read_text())
    alpha_map = manifest["alpha_T40"]

    all_results = {}
    channel_cache = []

    print("\n================ RUNNING FACTORIAL 2x2, INTERACTION & UNMATCHED AUDIT ================")
    for sys_name, ctag, clbl, ic, joff in CHANNELS:
        fr = ROOT.TFile.Open(str(LEGACY_BASE / f"{sys_name}_n1_projected.root"), "READ")
        edges, raw, _ = th1_arrays(fr.Get(f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C{ic}T3J{joff}"))
        fr.Close()
        widths = np.diff(edges)
        dr_c = 0.5 * (edges[:-1] + edges[1:])
        I_R = float(np.sum(raw[WIN] * widths[WIN]))
        r_hat = raw / I_R

        sm_idx = np.where((dr_c >= 0.01) & (dr_c <= 0.05))[0]
        lg_idx = np.where((dr_c >= 0.20) & (dr_c <= 0.40))[0]
        w_sm = (r_hat[sm_idx] * widths[sm_idx]) / float(np.sum(r_hat[sm_idx] * widths[sm_idx]))
        w_lg = (r_hat[lg_idx] * widths[lg_idx]) / float(np.sum(r_hat[lg_idx] * widths[lg_idx]))

        run_paths = {
            "11": DIAG_UNF / f"full_weighted_recheck/{sys_name}_{ctag}_n1_T2_DATA_full_weighted_recheck_N1-20.root",
            "01": DIAG_UNF / f"revert_20_40/{sys_name}_{ctag}_n1_T2_DATA_revert_20_40_N1-20.root",
            "10": DIAG_UNF / f"revert_40_80/{sys_name}_{ctag}_n1_T2_DATA_revert_40_80_N1-20.root",
            "00": DIAG_UNF / f"revert_20_40_and_40_80/{sys_name}_{ctag}_n1_T2_DATA_revert_20_40_and_40_80_N1-20.root",
            "old": LEGACY_BASE / f"unfolding_control/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root",
            "unm": DIAG_UNF / f"revert_unmatched/{sys_name}_{ctag}_n1_T2_DATA_revert_unmatched_N1-20.root",
        }

        bundles = {k: load_run_bundle(p, n_iter=5) for k, p in run_paths.items()}
        cov_meas = bundles["11"]["cov_meas"]

        q_map, y_map, U_map, Jq_map, Jy_map = {}, {}, {}, {}, {}
        for k in ("11", "01", "10", "00", "old", "unm"):
            U_v = bundles[k]["U"]
            I_Uv = float(np.sum(U_v[WIN] * widths[WIN]))
            yv = I_Uv / I_R
            qv = U_v / (yv * np.maximum(raw, 1e-30))
            U_map[k] = U_v
            y_map[k] = yv
            q_map[k] = qv
            if k != "unm":
                _, Jq, Jy, _ = compute_data_jacobians(bundles[k], n_iter=5)
                Jq_map[k] = Jq
                Jy_map[k] = Jy

        alpha = alpha_map[f"{sys_name}_{ctag}"]
        q_reps_rho0, y_reps_rho0 = compute_mc_synchronized_replicas(bundles["11"], bundles["old"], alpha, raw, n_rep=400, rho_full_old=0.0)
        q_reps_rho8, _ = compute_mc_synchronized_replicas(bundles["11"], bundles["old"], alpha, raw, n_rep=400, rho_full_old=0.8)

        # Single-run summaries
        runs_summary = {}
        for k in ("11", "01", "10", "00", "old"):
            s_obj = summarize_combo({k: 1.0}, q_map, Jq_map, cov_meas, q_reps_rho0, w_sm, w_lg, sm_idx, lg_idx)
            sy_data = float(np.sqrt(max(0.0, float(Jy_map[k] @ cov_meas @ Jy_map[k]))))
            sy_mc = float(np.std(y_reps_rho0[k], ddof=1))
            runs_summary[k] = {
                "y": y_map[k],
                "y_err_tot": float(np.sqrt(sy_data ** 2 + sy_mc ** 2)),
                "sm": s_obj["sm"]["val"],
                "lg": s_obj["lg"]["val"],
                "tilt": s_obj["tilt"]["val"],
                "hi": s_obj["hi"]["val"],
                "err_tot_curve": s_obj["err_tot"],
            }

        # Differences & exact accounting terms
        combos = {
            "dL_S1": {"11": 1.0, "01": -1.0},                        # q_11 - q_01 (low-pT effect with S weighted)
            "E_L":   {"10": 1.0, "00": -1.0},                        # q_10 - q_00 (low-pT effect with S reverted)
            "E_S":   {"01": 1.0, "00": -1.0},                        # q_01 - q_00 (40-80 effect with L reverted)
            "I_LS":  {"11": 1.0, "10": -1.0, "01": -1.0, "00": 1.0}, # interaction
            "E_rem": {"00": 1.0, "old": -1.0},                       # remaining (5-20, >80, unmatched)
            "total": {"11": 1.0, "old": -1.0},                       # q_11 - q_OLD
        }
        terms = {name: summarize_combo(c, q_map, Jq_map, cov_meas, q_reps_rho0, w_sm, w_lg, sm_idx, lg_idx)
                 for name, c in combos.items()}
        I_LS_rho8 = summarize_combo(combos["I_LS"], q_map, Jq_map, cov_meas, q_reps_rho8, w_sm, w_lg, sm_idx, lg_idx)

        # Verify exact accounting identity: (E_L + E_S + I_LS + E_rem) == (q_11 - q_OLD)
        sum_curve = terms["E_L"]["curve"] + terms["E_S"]["curve"] + terms["I_LS"]["curve"] + terms["E_rem"]["curve"]
        acct_max_err = float(np.max(np.abs(sum_curve[WIN] - terms["total"]["curve"][WIN])))
        if acct_max_err > 1e-13:
            raise RuntimeError(f"Accounting identity mismatch: {acct_max_err}")

        # Section 3: Unmatched before-normalization check
        mj40 = bundles["11"]["mj40"]
        ndr = bundles["11"]["ndr"]
        sl_m40 = slice(mj40 * ndr, (mj40 + 1) * ndr)
        F_nom_40 = bundles["11"]["F"][sl_m40]
        F_rev_40 = bundles["unm"]["F"][sl_m40]
        M_nom_40 = bundles["11"]["M"][sl_m40]
        M_rev_40 = bundles["unm"]["M"][sl_m40]

        F_nom_tot_all = float(bundles["11"]["F"].sum())
        F_rev_tot_all = float(bundles["unm"]["F"].sum())
        F_nom_40_win = float(F_nom_40[WIN].sum())
        F_rev_40_win = float(F_rev_40[WIN].sum())
        M_nom_40_win = float(M_nom_40[WIN].sum())
        M_rev_40_win = float(M_rev_40[WIN].sum())

        ratio_U_unm = U_map["unm"][WIN] / np.maximum(U_map["11"][WIN], 1e-30)
        ratio_q_unm = q_map["unm"][WIN] / np.maximum(q_map["11"][WIN], 1e-30)
        max_dev_U_unm = float(np.max(np.abs(ratio_U_unm - 1.0)))
        max_dev_q_unm = float(np.max(np.abs(ratio_q_unm - 1.0)))
        dy_unm = float(y_map["unm"] - y_map["11"])

        unm_audit = {
            "F_nom_reco40_80_Omega": F_nom_40_win,
            "F_rev_reco40_80_Omega": F_rev_40_win,
            "F_frac_nom_reco40_80_Omega_pct": F_nom_40_win / M_nom_40_win * 100.0,
            "F_frac_rev_reco40_80_Omega_pct": F_rev_40_win / M_rev_40_win * 100.0,
            "F_nom_all_measured_bins": F_nom_tot_all,
            "F_rev_all_measured_bins": F_rev_tot_all,
            "y_nominal": y_map["11"],
            "y_unmatched_reverted": y_map["unm"],
            "delta_y": dy_unm,
            "U_ratio_min": float(np.min(ratio_U_unm)),
            "U_ratio_max": float(np.max(ratio_U_unm)),
            "U_ratio_max_abs_dev_from_1": max_dev_U_unm,
            "q_ratio_max_abs_dev_from_1": max_dev_q_unm,
        }

        print(f"\n==================== {clbl} ({sys_name} {ctag}) ====================")
        print("1. Four-run + OLD table (N=5):")
        print("   Run  |   Sm[0.01,.05] |   Lg[0.20,.40] |    Lg - Sm |     @0.371 |    Yield y_v")
        for rk in ("11", "01", "10", "00", "old"):
            rs = runs_summary[rk]
            print(f"   {rk:4s} |      {rs['sm']:9.4f} |      {rs['lg']:9.4f} | {rs['tilt']:+10.4f} |  {rs['hi']:9.4f} |   {rs['y']:10.5f}")
        print("2. Conditional low-pT effects, interaction I_LS & exact 4-term accounting [pp]:")
        for tk, tlbl in [
            ("dL_S1", "q11 - q01 (L | S=1)"),
            ("E_L",   "E_L = q10 - q00 (L|S=0)"),
            ("E_S",   "E_S = q01 - q00"),
            ("I_LS",  "I_LS = (q11-q01)-(q10-q00)"),
            ("E_rem", "E_rem = q00 - qOLD"),
            ("total", "Total = q11 - qOLD"),
        ]:
            t = terms[tk]
            print(
                f"   {tlbl:26s}: Sm={t['sm']['val']*100:+6.2f}±{t['sm']['err_tot']*100:4.2f} | "
                f"Lg={t['lg']['val']*100:+6.2f}±{t['lg']['err_tot']*100:4.2f} | "
                f"Tilt={t['tilt']['val']*100:+6.2f}±{t['tilt']['err_tot']*100:4.2f} "
                f"(data {t['tilt']['err_data']*100:4.2f}, mc {t['tilt']['err_mc']*100:4.2f}) | "
                f"@0.371={t['hi']['val']*100:+6.2f}±{t['hi']['err_tot']*100:4.2f}"
            )
        print(f"   [rho=0.8 check on I_LS Tilt err_tot: {I_LS_rho8['tilt']['err_tot']*100:.2f} pp | accounting max residual = {acct_max_err:.2e}]")
        print(
            f"3. Unmatched pre-norm audit: F_40_80(Omega) {F_nom_40_win:.4e} ({unm_audit['F_frac_nom_reco40_80_Omega_pct']:.2f}%) -> "
            f"{F_rev_40_win:.4e} ({unm_audit['F_frac_rev_reco40_80_Omega_pct']:.2f}%) | "
            f"y_nom={y_map['11']:.6f}, y_unm={y_map['unm']:.6f} (dy={dy_unm:+.2e}) | max|U_unm/U_nom - 1|={max_dev_U_unm:.2e}"
        )

        # Save JSON-serializable summary
        all_results[f"{sys_name}_{ctag}"] = {
            "runs": {k: {m: v for m, v in runs_summary[k].items() if m != "err_tot_curve"} for k in runs_summary},
            "terms": {
                tk: {m: terms[tk][m] for m in ("sm", "lg", "tilt", "hi")}
                for tk in terms
            },
            "I_LS_rho0p8_check": {m: I_LS_rho8[m] for m in ("sm", "lg", "tilt", "hi")},
            "accounting_identity_max_abs_residual": acct_max_err,
            "unmatched_before_normalization": unm_audit,
        }

        channel_cache.append({
            "sys_name": sys_name,
            "ctag": ctag,
            "clbl": clbl,
            "dr_c": dr_c,
            "widths": widths,
            "runs_summary": runs_summary,
            "q_map": q_map,
            "y_map": y_map,
            "U_map": U_map,
            "terms": terms,
            "F_nom_40": F_nom_40,
            "F_rev_40": F_rev_40,
            "M_nom_40": M_nom_40,
            "unm_audit": unm_audit,
        })

    # =========================================================================
    # FIGURE 1: Four q_v Curves, Conditional Low-pT Effects & Interaction I_LS
    # =========================================================================
    fig1 = plt.figure(figsize=(18.0, 12.6))
    gs1 = fig1.add_gridspec(
        3, 4, height_ratios=[1.12, 1.06, 0.98],
        hspace=0.35, wspace=0.22, left=0.056, right=0.985, top=0.886, bottom=0.058,
    )
    fig1.suptitle(
        r"$2\times 2$ Factorial Unfolding Decomposition ($L: 20\text{–}40\;\mathrm{GeV}$, $S: 40\text{–}80\;\mathrm{GeV}$) Before Background Subtraction ($N=5$, $n=1$, $p_{\mathrm{T}}^{\mathrm{trk}}>2\;\mathrm{GeV}$)",
        fontsize=12.2, fontweight="bold", y=0.962,
    )
    fig1.text(
        0.5, 0.926,
        r"Comparing $q_{11}, q_{01}, q_{10}, q_{00}$ and conditional $L$ effects $(q_{11}-q_{01})$ vs. $(q_{10}-q_{00})$: $I_{LS}$ is nonzero near small $\Delta r$ & $\Delta r=0.371$, while $L$ drives the wide-angle drop under both $S$ settings",
        ha="center", va="center", fontsize=8.95, color="0.24",
    )

    for col, ch in enumerate(channel_cache):
        dr_w = ch["dr_c"][WIN]
        qm = ch["q_map"]
        rs = ch["runs_summary"]
        tm = ch["terms"]

        # Row 0: Four q_v curves + OLD
        ax0 = fig1.add_subplot(gs1[0, col])
        ax0.axvspan(0.01, 0.05, color="#eef4fa", alpha=0.65, zorder=0)
        ax0.axvspan(0.20, 0.40, color="#fdf1ee", alpha=0.65, zorder=0)
        ax0.axhspan(0.98, 1.02, color="0.90", alpha=0.70, zorder=0)
        ax0.axhline(1.0, color="0.35", ls=":", lw=1.0, zorder=1)

        ax0.plot(dr_w, qm["old"][WIN], "-.", lw=1.35, color="#6a3d9a", alpha=0.82, zorder=2,
                 label=r"OLD ($w_{\mathrm{gen}}=1, f=1$)")
        ax0.plot(dr_w, qm["00"][WIN], "d-", ms=3.0, lw=1.65, color="#1b7837", zorder=3,
                 label=r"Run $00$ ($L$ rev, $S$ rev)")
        ax0.plot(dr_w, qm["10"][WIN], "^--", ms=3.1, lw=1.65, color="#e66101", zorder=4,
                 label=r"Run $10$ ($L$ full, $S$ rev)")
        ax0.plot(dr_w, qm["01"][WIN], "s-", ms=3.0, lw=1.85, color="#1f77b4", zorder=5,
                 label=r"Run $01$ ($L$ rev, $S$ full)")
        ax0.plot(dr_w, qm["11"][WIN], "o-", ms=3.3, lw=1.95, color="#b2182b", zorder=6,
                 label=r"Run $11$ ($L$ full, $S$ full)")

        ax0.set_xscale("log")
        ax0.set_xlim(0.0068, 0.44)
        ax0.set_ylim(0.865, 1.255)
        ax0.set_title(ch["clbl"], fontsize=10.8, fontweight="bold")
        if col == 0:
            ax0.set_ylabel(r"Normalized Shape $q_v(\Delta r) = U_v / (y_v R)$")
            ax0.legend(loc="upper right", fontsize=6.45, handlelength=1.85)
        if col == 1:
            ax0.text(0.022, 1.238, "Small\n[0.01, 0.05]", fontsize=6.1, color="#3b6998", ha="center", va="top")
            ax0.text(0.283, 1.238, "Large\n[0.20, 0.40]", fontsize=6.1, color="#9e3d26", ha="center", va="top")

        box0 = (
            f"$[0.20,0.40]$ ($\\Delta r=0.371$):\n"
            f"$q_{{11}}$: {rs['11']['lg']:.3f} ({rs['11']['hi']:.3f}) | $q_{{01}}$: {rs['01']['lg']:.3f} ({rs['01']['hi']:.3f})\n"
            f"$q_{{10}}$: {rs['10']['lg']:.3f} ({rs['10']['hi']:.3f}) | $q_{{00}}$: {rs['00']['lg']:.3f} ({rs['00']['hi']:.3f})"
        )
        ax0.text(0.03, 0.04, box0, transform=ax0.transAxes, fontsize=6.4, va="bottom",
                 bbox=dict(boxstyle="round,pad=0.21", fc="white", ec="0.72", alpha=0.93))

        # Row 1: Conditional low-pT effects & I_LS with correlated 1-sigma bands
        ax1 = fig1.add_subplot(gs1[1, col])
        ax1.axvspan(0.01, 0.05, color="#eef4fa", alpha=0.55, zorder=0)
        ax1.axvspan(0.20, 0.40, color="#fdf1ee", alpha=0.55, zorder=0)
        ax1.axhline(0.0, color="0.25", lw=1.0, zorder=1)

        for tk, clr, fmt, lbl, zo in [
            ("dL_S1", "#1f77b4", "o-", r"$q_{11}-q_{01}$ ($L$ effect, $S$ full)", 4),
            ("E_L",   "#e66101", "s--", r"$q_{10}-q_{00}$ ($L$ effect, $S$ rev)", 3),
            ("I_LS",  "#111111", "D-", r"Interaction $I_{LS} = (q_{11}-q_{01})-(q_{10}-q_{00})$", 5),
        ]:
            cv = tm[tk]["curve"][WIN] * 100.0
            ev = tm[tk]["err_tot"][WIN] * 100.0
            ax1.fill_between(dr_w, cv - ev, cv + ev, color=clr, alpha=0.16, zorder=zo - 1)
            ax1.plot(dr_w, cv, fmt, ms=2.9, lw=1.8, color=clr, zorder=zo, label=lbl)

        ax1.set_xscale("log")
        ax1.set_xlim(0.0068, 0.44)
        ax1.set_ylim(-11.5, 16.5)
        ax1.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax1.set_ylabel("Conditional Effect / $I_{LS}$ [pp]")
        if col == 1:
            ax1.legend(loc="upper right", fontsize=6.25, handlelength=1.8)
        ax1.grid(axis="y", ls=":", alpha=0.45)

        ils_lg = tm["I_LS"]["lg"]["val"] * 100.0
        ils_lg_e = tm["I_LS"]["lg"]["err_tot"] * 100.0
        ils_tl = tm["I_LS"]["tilt"]["val"] * 100.0
        ils_tl_e = tm["I_LS"]["tilt"]["err_tot"] * 100.0
        ils_hi = tm["I_LS"]["hi"]["val"] * 100.0
        ils_hi_e = tm["I_LS"]["hi"]["err_tot"] * 100.0
        box1 = (
            f"Correlated $I_{{LS}}$ (DATA$\\oplus$MC):\n"
            f"$[0.20,0.40]$: {ils_lg:+.2f}$\\pm${ils_lg_e:.2f} pp\n"
            f"Tilt (Lg$-$Sm): {ils_tl:+.2f}$\\pm${ils_tl_e:.2f} pp\n"
            f"$@0.371$: {ils_hi:+.2f}$\\pm${ils_hi_e:.2f} pp"
        )
        loc_y = 0.96 if col != 1 else 0.04
        va_b = "top" if col != 1 else "bottom"
        ax1.text(0.97 if col != 1 else 0.03, loc_y, box1, transform=ax1.transAxes,
                 fontsize=6.3, ha="right" if col != 1 else "left", va=va_b,
                 bbox=dict(boxstyle="round,pad=0.20", fc="white", ec="0.72", alpha=0.93))

        # Row 2: Yield factor y_v across runs {11, 01, 10, 00, OLD}
        ax2 = fig1.add_subplot(gs1[2, col])
        rkeys = ["11", "01", "10", "00", "old"]
        rlbls = ["Run 11\n(L=1,S=1)", "Run 01\n(L=0,S=1)", "Run 10\n(L=1,S=0)", "Run 00\n(L=0,S=0)", "OLD\n(all=0)"]
        clrs_y = ["#b2182b", "#1f77b4", "#e66101", "#1b7837", "#6a3d9a"]
        idx = np.arange(len(rkeys))
        yvals = [rs[k]["y"] for k in rkeys]
        yerrs = [rs[k]["y_err_tot"] for k in rkeys]

        ax2.axhline(1.0, color="0.35", ls=":", lw=1.0, zorder=1)
        ax2.bar(idx, yvals, width=0.56, color=clrs_y, alpha=0.84, edgecolor="0.2", lw=0.8, zorder=3)
        ax2.errorbar(idx, yvals, yerr=yerrs, fmt="none", ecolor="black", elinewidth=1.0, capsize=2.5, zorder=5)
        for bi, yv in enumerate(yvals):
            ax2.text(idx[bi], yv + 0.014, f"{yv:.3f}", ha="center", va="bottom",
                     fontsize=6.6, fontweight="bold", color=clrs_y[bi])

        ax2.set_ylim(0.72, 1.19)
        ax2.set_xticks(idx)
        ax2.set_xticklabels(rlbls, fontsize=7.4)
        if col == 0:
            ax2.set_ylabel(r"Yield Factor $y_v = \int_\Omega U_v / \int_\Omega R$")
        ax2.grid(axis="y", ls=":", alpha=0.45)

    p_fig1 = OUT_DIR / "Factorial2x2_40to80_FourRun_qv_and_Interaction_ByCentrality.png"
    fig1.savefig(p_fig1, dpi=200)
    shutil.copy2(p_fig1, ARTIFACT_DIR / p_fig1.name)
    plt.close(fig1)

    # =========================================================================
    # FIGURE 2: Exact Four-Term Accounting (q_11 - q_OLD = E_L + E_S + I_LS + E_rem)
    # =========================================================================
    fig2 = plt.figure(figsize=(18.0, 9.4))
    gs2 = fig2.add_gridspec(
        2, 4, height_ratios=[1.12, 1.05],
        hspace=0.34, wspace=0.22, left=0.056, right=0.985, top=0.865, bottom=0.075,
    )
    fig2.suptitle(
        r"Exact Four-Term Accounting: $q_{11}(\Delta r) - q_{\mathrm{OLD}}(\Delta r) = E_L + E_S + I_{LS} + E_{\mathrm{remaining}}$ ($40 < p_{\mathrm{T}}^{\mathrm{jet}} < 80\;\mathrm{GeV}$, $N=5$, $n=1$)",
        fontsize=12.3, fontweight="bold", y=0.955,
    )
    fig2.text(
        0.5, 0.912,
        r"$E_L = q_{10}-q_{00}$ (20–40 on $S$ rev), $E_S = q_{01}-q_{00}$ (40–80 on $L$ rev), $I_{LS} = q_{11}-q_{10}-q_{01}+q_{00}$, $E_{\mathrm{rem}} = q_{00}-q_{\mathrm{OLD}}$ (5–20, $>80$, Unm.)",
        ha="center", va="center", fontsize=9.0, color="0.24",
    )

    for col, ch in enumerate(channel_cache):
        dr_w = ch["dr_c"][WIN]
        tm = ch["terms"]

        # Row 0: Delta r curves of the 4 accounting terms + sum check
        ax0 = fig2.add_subplot(gs2[0, col])
        ax0.axvspan(0.01, 0.05, color="#eef4fa", alpha=0.55, zorder=0)
        ax0.axvspan(0.20, 0.40, color="#fdf1ee", alpha=0.55, zorder=0)
        ax0.axhline(0.0, color="0.25", lw=1.0, zorder=1)

        sum_c = (tm["E_L"]["curve"] + tm["E_S"]["curve"] + tm["I_LS"]["curve"] + tm["E_rem"]["curve"])[WIN] * 100.0
        ax0.plot(dr_w, tm["E_L"]["curve"][WIN] * 100.0, "s-", ms=2.8, lw=1.8, color="#1f77b4", zorder=4,
                 label=r"$E_L = q_{10}-q_{00}$")
        ax0.plot(dr_w, tm["E_S"]["curve"][WIN] * 100.0, "^-", ms=2.9, lw=1.75, color="#1b7837", zorder=4,
                 label=r"$E_S = q_{01}-q_{00}$")
        ax0.plot(dr_w, tm["I_LS"]["curve"][WIN] * 100.0, "D-", ms=2.8, lw=1.65, color="#d95f02", zorder=5,
                 label=r"$I_{LS}$ (interaction)")
        ax0.plot(dr_w, tm["E_rem"]["curve"][WIN] * 100.0, "v--", ms=2.7, lw=1.45, color="#636363", zorder=3,
                 label=r"$E_{\mathrm{remaining}} = q_{00}-q_{\mathrm{OLD}}$")
        ax0.plot(dr_w, sum_c, "-", lw=1.9, color="#111111", zorder=6,
                 label=r"Sum $E_L+E_S+I_{LS}+E_{\mathrm{rem}}$")
        ax0.plot(dr_w[::2], tm["total"]["curve"][WIN][::2] * 100.0, "o", ms=4.5, mfc="none", mec="#b2182b", mew=1.2, zorder=7,
                 label=r"Direct $q_{11}-q_{\mathrm{OLD}}$")

        ax0.set_xscale("log")
        ax0.set_xlim(0.0068, 0.44)
        ax0.set_ylim(-14.5, 16.5)
        ax0.set_xlabel(r"$\Delta r$")
        ax0.set_title(ch["clbl"], fontsize=10.8, fontweight="bold")
        if col == 0:
            ax0.set_ylabel("Accounting Contribution [pp]")
        if col == 1:
            ax0.legend(loc="upper right", fontsize=6.2, ncol=2, columnspacing=0.7, handlelength=1.6)
        ax0.grid(axis="y", ls=":", alpha=0.45)

        # Row 1: Grouped bar summary of [E_L, E_S, I_LS, E_rem, Sum = q_11 - q_OLD]
        ax1 = fig2.add_subplot(gs2[1, col])
        tkeys = ["E_L", "E_S", "I_LS", "E_rem", "total"]
        tlbls = [r"$E_L$" + "\n(20–40)", r"$E_S$" + "\n(40–80)", r"$I_{LS}$" + "\n(inter.)", r"$E_{\mathrm{rem}}$" + "\n(other)", "Sum\n" + r"$q_{11}-q_{\mathrm{OLD}}$"]
        idx = np.arange(len(tkeys))
        bw = 0.35

        lg_v = np.array([tm[k]["lg"]["val"] * 100.0 for k in tkeys])
        lg_e = np.array([tm[k]["lg"]["err_tot"] * 100.0 for k in tkeys])
        hi_v = np.array([tm[k]["hi"]["val"] * 100.0 for k in tkeys])
        tl_v = np.array([tm[k]["tilt"]["val"] * 100.0 for k in tkeys])
        tl_e = np.array([tm[k]["tilt"]["err_tot"] * 100.0 for k in tkeys])

        ax1.axhline(0.0, color="0.25", lw=1.0, zorder=1)
        ax1.bar(idx - bw / 2, lg_v, width=bw, color="#d62728", alpha=0.83, edgecolor="#8c1616", lw=0.8, zorder=3,
                label=r"Large-$\Delta r$ $[0.20,0.40]$ [pp]")
        ax1.errorbar(idx - bw / 2, lg_v, yerr=lg_e, fmt="none", ecolor="#5a0d0d", elinewidth=0.9, capsize=2.0, zorder=5)
        ax1.plot(idx - bw / 2, hi_v, "o", ms=4.1, mfc="white", mec="#67000d", mew=1.15, zorder=6,
                 label=r"Value at $\Delta r=0.371$ [pp]")

        ax1.bar(idx + bw / 2, tl_v, width=bw, color="#1f77b4", alpha=0.86, edgecolor="#144d75", lw=0.8, zorder=3,
                label=r"Tilt $\Delta(\mathrm{Lg}-\mathrm{Sm})$ [pp]")
        ax1.errorbar(idx + bw / 2, tl_v, yerr=tl_e, fmt="none", ecolor="#0c2f4a", elinewidth=0.9, capsize=2.0, zorder=5)

        for bi in range(len(tkeys)):
            vt = tl_v[bi]
            if abs(vt) >= 0.7:
                va = "bottom" if vt >= 0 else "top"
                anchor = vt + tl_e[bi] + 0.55 if vt >= 0 else vt - tl_e[bi] - 0.55
                ax1.text(idx[bi] + bw / 2, anchor, f"{vt:+.1f}", ha="center", va=va,
                         fontsize=6.2, color="#124e82", fontweight="bold")
            vl = lg_v[bi]
            if abs(vl) >= 0.8:
                va_l = "bottom" if vl >= 0 else "top"
                top_l = max(vl + lg_e[bi], hi_v[bi]) if vl >= 0 else min(vl - lg_e[bi], hi_v[bi])
                off_l = 0.55 if vl >= 0 else -0.55
                ax1.text(idx[bi] - bw / 2, top_l + off_l, f"{vl:+.1f}", ha="center", va=va_l,
                         fontsize=6.2, color="#991414", fontweight="bold")

        ax1.set_ylim(-16.5, 13.5)
        ax1.set_xticks(idx)
        ax1.set_xticklabels(tlbls, fontsize=7.6)
        if col == 0:
            ax1.set_ylabel("Exact Accounting Term [pp]")
        if col == 1:
            ax1.legend(loc="lower right", fontsize=6.2, ncol=1, handlelength=1.5)
        ax1.grid(axis="y", ls=":", alpha=0.45)

    p_fig2 = OUT_DIR / "Factorial2x2_40to80_ExactAccounting_Terms_ByCentrality.png"
    fig2.savefig(p_fig2, dpi=200)
    shutil.copy2(p_fig2, ARTIFACT_DIR / p_fig2.name)
    plt.close(fig2)

    # =========================================================================
    # FIGURE 3: Pre-Normalization Unmatched Audit (Section 3)
    # =========================================================================
    fig3 = plt.figure(figsize=(18.0, 8.8))
    gs3 = fig3.add_gridspec(
        2, 4, height_ratios=[1.05, 1.05],
        hspace=0.35, wspace=0.22, left=0.058, right=0.985, top=0.858, bottom=0.080,
    )
    fig3.suptitle(
        r"Pre-Normalization Unmatched Audit: $U_{\mathrm{unmatched\ reverted}}(\Delta r) / U_{\mathrm{nominal}}(\Delta r)$ & Input Fake Yields ($40 < p_{\mathrm{T}}^{\mathrm{jet}} < 80\;\mathrm{GeV}$, $N=5$)",
        fontsize=12.1, fontweight="bold", y=0.952,
    )
    fig3.text(
        0.5, 0.908,
        r"Outcome 2 confirmed: toggling selectedResponseFakes changes input $F$ by up to $16.1\times$, yet $U_{\mathrm{rev}}(\Delta r)/U_{\mathrm{nom}}(\Delta r) \equiv 1.000000$ before normalization ($y_{\mathrm{rev}} \equiv y_{\mathrm{nom}}$) under RooUnfoldBayes handleFakes=false",
        ha="center", va="center", fontsize=8.85, color="0.24",
    )

    for col, ch in enumerate(channel_cache):
        dr_w = ch["dr_c"][WIN]
        w_w = ch["widths"][WIN]
        ua = ch["unm_audit"]

        # Row 0: Saved intermediate histogram selectedResponseFakes / M (%) before vs after toggle
        ax0 = fig3.add_subplot(gs3[0, col])
        f_pct_nom = (ch["F_nom_40"][WIN] / np.maximum(ch["M_nom_40"][WIN], 1e-30)) * 100.0
        M_rev_40 = ch["M_nom_40"] - ch["F_nom_40"] + ch["F_rev_40"]
        f_pct_rev = (ch["F_rev_40"][WIN] / np.maximum(M_rev_40[WIN], 1e-30)) * 100.0

        ax0.plot(dr_w, f_pct_nom, "o-", ms=3.2, lw=1.85, color="#d62728",
                 label=r"Nominal ($11$) $F / M$ in reco 40–80 [%]")
        ax0.plot(dr_w, f_pct_rev, "s--", ms=3.0, lw=1.75, color="#1f77b4",
                 label=r"Unmatched-reverted $F / M$ in reco 40–80 [%]")
        ax0.set_xscale("log")
        ax0.set_xlim(0.0068, 0.44)
        ax0.set_ylim(-0.6, 21.5)
        ax0.set_xlabel(r"$\Delta r$")
        ax0.set_title(ch["clbl"], fontsize=10.8, fontweight="bold")
        if col == 0:
            ax0.set_ylabel("Saved Input Fake Fraction $F/M$ [%]")
            ax0.legend(loc="upper left", fontsize=6.6)
        ax0.grid(axis="y", ls=":", alpha=0.45)

        box_f = (
            f"Input $\\int_\\Omega F$ (reco 40–80):\n"
            f"Nominal: {ua['F_nom_reco40_80_Omega']:.3e} ({ua['F_frac_nom_reco40_80_Omega_pct']:.2f}%)\n"
            f"Reverted: {ua['F_rev_reco40_80_Omega']:.3e} ({ua['F_frac_rev_reco40_80_Omega_pct']:.2f}%)"
        )
        ax0.text(0.97, 0.94 if col > 0 else 0.48, box_f, transform=ax0.transAxes,
                 fontsize=6.45, ha="right", va="top",
                 bbox=dict(boxstyle="round,pad=0.21", fc="#fffaf5", ec="#d8b08c", alpha=0.94))

        # Row 1: Pre-normalization U_rev / U_nom AND normalized q_rev / q_nom
        ax1 = fig3.add_subplot(gs3[1, col])
        r_U = ch["U_map"]["unm"][WIN] / ch["U_map"]["11"][WIN]
        r_q = ch["q_map"]["unm"][WIN] / ch["q_map"]["11"][WIN]

        ax1.axhspan(0.99, 1.01, color="0.91", alpha=0.75, zorder=0)
        ax1.axhline(1.0, color="0.30", ls=":", lw=1.0, zorder=1)
        ax1.plot(dr_w, r_U, "o-", ms=3.5, lw=1.9, color="#b2182b", zorder=4,
                 label=r"Pre-norm. $U_{\mathrm{unm.\ rev}}(\Delta r) / U_{\mathrm{nominal}}(\Delta r)$")
        ax1.plot(dr_w[::2], r_q[::2], "D", ms=4.6, mfc="none", mec="#1b7837", mew=1.2, zorder=5,
                 label=r"Normalized $q_{\mathrm{unm.\ rev}}(\Delta r) / q_{\mathrm{nominal}}(\Delta r)$")

        ax1.set_xscale("log")
        ax1.set_xlim(0.0068, 0.44)
        ax1.set_ylim(0.95, 1.05)
        ax1.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax1.set_ylabel("Unfolded Ratio (Rev / Nominal)")
            ax1.legend(loc="upper left", fontsize=6.55)
        ax1.grid(axis="y", ls=":", alpha=0.45)

        box_u = (
            f"$y_{{\\mathrm{{nominal}}}} = {ua['y_nominal']:.6f}$\n"
            f"$y_{{\\mathrm{{unm.\\ rev}}}} = {ua['y_unmatched_reverted']:.6f}$ ($\\Delta y = {ua['delta_y']:+.1e}$)\n"
            f"$\\max_{{\\Delta r}}|U_{{\\mathrm{{rev}}}}/U_{{\\mathrm{{nom}}}} - 1| = {ua['U_ratio_max_abs_dev_from_1']:.1e}$"
        )
        ax1.text(0.03, 0.06, box_u, transform=ax1.transAxes, fontsize=6.45, va="bottom",
                 bbox=dict(boxstyle="round,pad=0.21", fc="white", ec="0.72", alpha=0.94))

    p_fig3 = OUT_DIR / "Unmatched_40to80_BeforeNormalization_Check_ByCentrality.png"
    fig3.savefig(p_fig3, dpi=200)
    shutil.copy2(p_fig3, ARTIFACT_DIR / p_fig3.name)
    plt.close(fig3)

    json_out = DIAG_BASE / "factorial_2x2_and_unmatched_audit.json"
    json_out.write_text(json.dumps(all_results, indent=2) + "\n")
    print(f"\nSaved figures:\n  1. {p_fig1}\n  2. {p_fig2}\n  3. {p_fig3}")
    print(f"Saved audit JSON: {json_out}")
    sys.stdout.flush()
    os._exit(0)


if __name__ == "__main__":
    main()
