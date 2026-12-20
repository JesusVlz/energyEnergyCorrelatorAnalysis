#!/usr/bin/env python3
"""Build the verified pre-subtracted signal-extraction Run-3 OO & ppRef 5.36 TeV EEC unfolding cache.

Estimator:
  q_new = N[ U_signal( Raw - B_mix ) ]   (symmetric across OO and ppRef, fixed independent of output values)

Strict Dual-Role Provenance & Contract Enforcement:
  - Separates two distinct response roles:
      (1) Immutable inclusive reference (--legacy-inclusive-mc-dir, SubeventCut == 2) used strictly for
          legacy POST baselines, Step-3 inclusive PRE diagnostics, and legacy RooUnfold parity checks.
      (2) Active PRE signal response (--signal-mc-dir): uses native UnfoldingResponseSubeventCut == 0
          histograms when present (response_mode = NATIVE_SUBEVENT0_MC), or requires explicit
          --allow-collinear-anchored-surrogate when given inclusive SubeventCut == 2 OO inputs
          (response_mode = COLLINEAR_ANCHORED_SURROGATE_FROM_INCLUSIVE_SUBEVENT2_MC).
  - Validates every MC file (dataMatched, pythiaPrior, halfA, halfB) independently against its own
    JCard (DataType, JetPtBinEdgesEEC, TrackPtBinEdgesEEC, WeightExponent, CentralityBinEdges).
  - Hashes all ROOT, NPZ, and JSON inputs consumed by the cache in input_manifest_sha256.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np
import uproot

DEFAULT_REPO = Path(__file__).resolve().parent.parent

JET_EDGES = np.array([5., 10., 20., 30., 40., 60., 80., 100., 200., 300., 500., 5020.], dtype=float)
EXPECTED_TRACK_EDGES = np.array([0.5, 1.0, 1.5, 2.0, 3.0, 300.0], dtype=float)
N_JET = 11
N_DR = 32
N_FLAT = N_JET * N_DR  # 352

SIDEBAND_JBINS = [2]                 # [20, 30) GeV lower migration sideband
REPORTED_JBINS = [3, 4, 5, 6, 7]     # [30,40), [40,60), [60,80), [80,100), [100,200) GeV
ANALYSIS_JBINS = [2, 3, 4, 5, 6, 7]  # Lower sideband + reported jet bins

WIN = slice(4, 27)   # Delta r in [0.0073205, 0.397647] (23 bins, standard normalization domain)
COL = slice(4, 10)   # Delta r in [0.0073205, 0.02951] (collinear anchor window, UE < 0.25%)

REG_COL = slice(4, 11)   # [0.0073, 0.034] collinear summary region
REG_MID = slice(12, 19)  # [0.046, 0.126]  intermediate dip summary region
REG_WID = slice(21, 27)  # [0.169, 0.398]  wide-angle medium-wake summary region

TRACK_SPECS = [
    (0, 0.5, "T0p5"),
    (1, 1.0, "T1p0"),
    (2, 1.5, "T1p5"),
    (3, 2.0, "T2p0"),
    (4, 3.0, "T3p0"),
]

# (sys_name, ctag, label, data_c_idx, mc_c_tag_when_5bin, mc_c_tag_when_3bin)
CHANNELS = [
    ("OO", "C0-30", "OO 0–30%", 0, "C1", "C0"),
    ("OO", "C30-50", "OO 30–50%", 1, "C2", "C1"),
    ("OO", "C50-90", "OO 50–90%", 2, "C3", "C2"),
    ("pp", "C-1-100", "ppRef", 0, "C0", "C0"),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for blk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(blk)
    return h.hexdigest()


def read_jcard_vector(f_root, key: str) -> list[float] | None:
    full_key = f"JCard/{key}"
    if full_key not in f_root:
        return None
    obj = f_root[full_key]
    arr = np.asarray(obj.member("fElements"), dtype=float)
    return [float(x) for x in arr]


def resolve_mc_centrality_tag(f_mc, sys_name: str, ctag_5bin: str, ctag_3bin: str, path_label: str = "") -> str:
    """Resolve and strictly validate CentralityBinEdges on each individual MC response file."""
    cedges = read_jcard_vector(f_mc, "CentralityBinEdges")
    if cedges is None:
        raise ValueError(f"MC response {path_label} lacks JCard/CentralityBinEdges")
    arr = np.asarray(cedges, dtype=float)
    if sys_name != "OO":
        if arr.shape == (2,) and np.allclose(arr, [-1.0, 100.0], atol=1e-4):
            return "C0"
        raise ValueError(f"ppRef MC response {path_label} has unexpected CentralityBinEdges={cedges}")
    if arr.shape == (4,) and np.allclose(arr, [0.0, 30.0, 50.0, 90.0], atol=1e-4):
        return ctag_3bin
    if arr.shape == (6,) and np.allclose(arr, [-1.0, 0.0, 30.0, 50.0, 90.0, 100.0], atol=1e-4):
        return ctag_5bin
    raise ValueError(f"OO MC response {path_label} has unsupported CentralityBinEdges={cedges}")


def validate_mc_jcard_common(f_mc, path_label: str, sys_name: str, power: int) -> None:
    """Validate DataType, WeightExponent, JetPtBinEdgesEEC, and TrackPtBinEdgesEEC on an MC file."""
    dtype = read_jcard_vector(f_mc, "DataType")
    want_dtype = 10 if sys_name == "OO" else 12
    if dtype is None or int(round(dtype[0])) != want_dtype:
        raise ValueError(f"MC response {path_label} has DataType={dtype}, expected [{want_dtype}]")
    wexp = read_jcard_vector(f_mc, "WeightExponent")
    if wexp is None or not any(abs(x - float(power)) < 1e-4 for x in wexp):
        raise ValueError(f"MC response {path_label} has WeightExponent={wexp}, incompatible with n={power}")
    jedges = read_jcard_vector(f_mc, "JetPtBinEdgesEEC")
    if jedges is None or len(jedges) != len(JET_EDGES) or not np.allclose(jedges, JET_EDGES, atol=1e-4):
        raise ValueError(f"MC response {path_label} has incompatible JetPtBinEdgesEEC={jedges}")
    tedges = read_jcard_vector(f_mc, "TrackPtBinEdgesEEC")
    if tedges is None or len(tedges) != len(EXPECTED_TRACK_EDGES) or not np.allclose(tedges, EXPECTED_TRACK_EDGES, atol=1e-4):
        raise ValueError(f"MC response {path_label} has incompatible TrackPtBinEdgesEEC={tedges}")


def check_mc_signal_response_provenance(f_mc, path_label: str, is_oo: bool, allow_surrogate: bool) -> str:
    """Verify JCard/UnfoldingResponseSubeventCut (or SubeventCut) provenance on a PRE signal response."""
    explicit_sub = read_jcard_vector(f_mc, "UnfoldingResponseSubeventCut")
    global_sub = read_jcard_vector(f_mc, "SubeventCut")
    if explicit_sub is not None:
        val = int(round(explicit_sub[0]))
        if val == 0:
            return "NATIVE_SUBEVENT0_MC"
        if not is_oo and val == 2:
            return "NATIVE_VACUUM_PP_MC"
        raise ValueError(
            f"MC response {path_label} has UnfoldingResponseSubeventCut={val} (!= 0); incompatible with PRE signal unfolding."
        )
    if global_sub is None:
        raise ValueError(f"MC response {path_label} lacks both UnfoldingResponseSubeventCut and SubeventCut in JCard.")
    gval = int(round(global_sub[0]))
    if gval == 1:
        raise ValueError(f"MC response {path_label} has UE-only SubeventCut=1; invalid for signal unfolding.")
    if gval == 0:
        return "NATIVE_SUBEVENT0_MC"
    if not is_oo and gval == 2:
        return "NATIVE_VACUUM_PP_MC"
    if not allow_surrogate:
        raise ValueError(
            f"Heavy-ion MC response {path_label} has inclusive SubeventCut={gval} and lacks UnfoldingResponseSubeventCut=0. "
            f"Supply regenerated pure-signal (UnfoldingResponseSubeventCut=0) MC responses, or pass "
            f"--allow-collinear-anchored-surrogate explicitly to evaluate the collinear-anchored surrogate."
        )
    return "COLLINEAR_ANCHORED_SURROGATE_FROM_INCLUSIVE_SUBEVENT2_MC"


def check_mc_inclusive_reference_provenance(f_mc, path_label: str, is_oo: bool) -> str:
    """Verify that the immutable legacy inclusive reference has inclusive subevent provenance (2 for OO)."""
    explicit_sub = read_jcard_vector(f_mc, "UnfoldingResponseSubeventCut")
    global_sub = read_jcard_vector(f_mc, "SubeventCut")
    eff = int(round(explicit_sub[0])) if explicit_sub is not None else (int(round(global_sub[0])) if global_sub is not None else -1)
    if eff == 1:
        raise ValueError(f"Inclusive reference {path_label} has UE-only subevent selector=1.")
    if is_oo and eff != 2:
        raise ValueError(
            f"Legacy inclusive OO reference {path_label} must have inclusive subevent selector=2 (got {eff}); "
            f"keep --legacy-inclusive-mc-dir pointing to the immutable inclusive reference."
        )
    return "INCLUSIVE_SUBEVENT2_MC" if is_oo else "VACUUM_PP_MC"


def diag_to_flat(Ad: np.ndarray) -> np.ndarray:
    """Expand block-diagonal (N_JET, N_JET, N_DR) response into flattened (352, 352) matrix."""
    A = np.zeros((N_FLAT, N_FLAT), dtype=float)
    for b in range(N_DR):
        A[b::N_DR, b::N_DR] = Ad[:, :, b]
    return A


def bayes_unfold_flat(A: np.ndarray, T: np.ndarray, obs: np.ndarray, n_iter: int = 5) -> np.ndarray:
    """Exact flattened NumPy mirror of RooUnfoldBayes(niter=n_iter, smoothit=False)."""
    P = np.zeros_like(A, dtype=float)
    pos_T = T > 0.0
    P[:, pos_T] = A[:, pos_T] / T[pos_T]
    eff = P.sum(axis=0)
    pos_eff = eff > 0.0

    n_hat = T.copy()
    for _ in range(n_iter):
        folded = P @ n_hat
        ratio = np.zeros_like(obs, dtype=float)
        pos_f = folded > 0.0
        ratio[pos_f] = obs[pos_f] / folded[pos_f]
        upd = P.T @ ratio
        n_next = np.zeros_like(n_hat)
        n_next[pos_eff] = n_hat[pos_eff] * upd[pos_eff] / eff[pos_eff]
        n_hat = n_next
    return n_hat


def bayes_unfold_roounfold_fakes(
    Ad: np.ndarray,
    T2: np.ndarray,
    obs2: np.ndarray,
    M2: np.ndarray,
    n_iter: int = 5,
) -> np.ndarray:
    """Exact mirror of RooUnfold 3.0.5 RooUnfoldBayes(handleFakes=True):
    appends a single global (_nt + 1)-th fake cause initialized to F_i = M_i - sum_j A_{ij}
    whose yield updates iteratively alongside the physical truth causes.
    """
    A_flat = diag_to_flat(Ad)
    T_flat = np.maximum(T2.copy(), Ad.sum(axis=0)).reshape(N_FLAT)
    M_flat = M2.reshape(N_FLAT)
    fakes_flat = np.maximum(0.0, M_flat - A_flat.sum(axis=1))
    f_sum = float(np.sum(fakes_flat))
    if f_sum <= 0.0:
        return bayes_unfold_flat(A_flat, T_flat, obs2.reshape(N_FLAT), n_iter=n_iter).reshape(N_JET, N_DR)
    A_ext = np.zeros((N_FLAT, N_FLAT + 1), dtype=float)
    A_ext[:, :N_FLAT] = A_flat
    A_ext[:, N_FLAT] = fakes_flat
    T_ext = np.zeros(N_FLAT + 1, dtype=float)
    T_ext[:N_FLAT] = T_flat
    T_ext[N_FLAT] = f_sum
    u_ext = bayes_unfold_flat(A_ext, T_ext, obs2.reshape(N_FLAT), n_iter=n_iter)
    return u_ext[:N_FLAT].reshape(N_JET, N_DR)


def bayes_unfold_diag(
    Ad: np.ndarray,
    T2: np.ndarray,
    obs2: np.ndarray,
    n_iter: int = 5,
    M2_for_fakes: np.ndarray | None = None,
) -> np.ndarray:
    """Vectorized mirror exploiting exact block-diagonality of A in Delta-r bin b (0..31).

    When M2_for_fakes is supplied (HandleFakes=True), delegates to bayes_unfold_roounfold_fakes
    to match RooUnfold 3.0.5's iterative global fake cause identically.
    """
    if M2_for_fakes is not None:
        return bayes_unfold_roounfold_fakes(Ad, T2, obs2, M2_for_fakes, n_iter=n_iter)

    P = np.zeros_like(Ad, dtype=float)
    pos_T = T2 > 0.0
    P[:, pos_T] = Ad[:, pos_T] / T2[None, pos_T]
    eff = P.sum(axis=0)  # (N_JET, N_DR)
    pos_eff = eff > 0.0

    n_hat = T2.copy()
    for _ in range(n_iter):
        folded = np.einsum("rjb,jb->rb", P, n_hat)
        ratio = np.zeros_like(obs2, dtype=float)
        pos_f = folded > 0.0
        ratio[pos_f] = obs2[pos_f] / folded[pos_f]
        upd = np.einsum("rjb,rb->jb", P, ratio)
        n_next = np.zeros_like(n_hat)
        n_next[pos_eff] = n_hat[pos_eff] * upd[pos_eff] / eff[pos_eff]
        n_hat = n_next
    return n_hat


def bayes_unfold_1d(M1d: np.ndarray, T1d: np.ndarray, obs1d: np.ndarray, n_iter: int = 4) -> np.ndarray:
    """1D inclusive jet-pT Bayesian unfolding for data-driven truth jet-spectrum prior check."""
    P = np.zeros_like(M1d, dtype=float)
    pos_T = T1d > 0.0
    P[:, pos_T] = M1d[:, pos_T] / T1d[pos_T]
    eff = P.sum(axis=0)
    pos_eff = eff > 0.0
    n_hat = T1d.copy()
    for _ in range(n_iter):
        folded = P @ n_hat
        ratio = np.where(folded > 0.0, obs1d / np.maximum(folded, 1e-30), 0.0)
        upd = P.T @ ratio
        n_hat = np.where(pos_eff, n_hat * upd / np.maximum(eff, 1e-30), 0.0)
    return n_hat


def evaluate_dual_role_response_isolation(
    Ad_inc: np.ndarray,
    T2_inc: np.ndarray,
    Ad_sig: np.ndarray,
    T2_sig: np.ndarray,
    s_reco2_counts: np.ndarray,
    dr_w: np.ndarray,
    n_iter: int = 5,
) -> dict:
    """Verify flat-vs-block parity independently on (Ad_inc, T2_inc) and (Ad_sig, T2_sig),
    and compute both Step-3 (PRE + inclusive response) and Step-4 (PRE + signal response)
    so replacing the signal response never breaks algorithm parity or alters Step-3.
    """
    u_inc_diag = bayes_unfold_diag(Ad_inc, T2_inc, s_reco2_counts, n_iter=n_iter)
    u_inc_flat = bayes_unfold_flat(diag_to_flat(Ad_inc), T2_inc.reshape(N_FLAT), s_reco2_counts.reshape(N_FLAT), n_iter=n_iter)
    inc_parity = float(np.max(np.abs(u_inc_diag.reshape(N_FLAT) - u_inc_flat) / np.maximum(u_inc_flat, 1e-30)))

    u_sig_diag = bayes_unfold_diag(Ad_sig, T2_sig, s_reco2_counts, n_iter=n_iter)
    u_sig_flat = bayes_unfold_flat(diag_to_flat(Ad_sig), T2_sig.reshape(N_FLAT), s_reco2_counts.reshape(N_FLAT), n_iter=n_iter)
    sig_parity = float(np.max(np.abs(u_sig_diag.reshape(N_FLAT) - u_sig_flat) / np.maximum(u_sig_flat, 1e-30)))

    if inc_parity > 1e-12 or sig_parity > 1e-12:
        raise RuntimeError(f"Block-vs-flat algorithm parity failure: inc={inc_parity}, sig={sig_parity}")

    q_inc_by_jb = {}
    q_sig_by_jb = {}
    for jb in REPORTED_JBINS:
        q_inc_by_jb[jb], _, _ = normalize_on_win(u_inc_diag[jb] / dr_w, None, dr_w)
        q_sig_by_jb[jb], _, _ = normalize_on_win(u_sig_diag[jb] / dr_w, None, dr_w)

    return {
        "inc_diag_vs_flat_rel_diff": inc_parity,
        "sig_diag_vs_flat_rel_diff": sig_parity,
        "u2_presub_inc": u_inc_diag,
        "u2_presub_sig": u_sig_diag,
        "q_inc_by_jb": q_inc_by_jb,
        "q_sig_by_jb": q_sig_by_jb,
    }


def compute_unfolded_jacobian_and_cov(
    Ad: np.ndarray,
    T2: np.ndarray,
    obs2: np.ndarray,
    cov_meas: np.ndarray,
    dr_w: np.ndarray,
    n_iter: int = 5,
    jbins: list[int] = ANALYSIS_JBINS,
) -> tuple[np.ndarray, dict[int, np.ndarray], np.ndarray]:
    """Compute unfolded counts u2 (N_JET, N_DR), truth-density covariances per jet bin, and
    count-space Jacobian dU_counts[jt, jr, b] = d(u2[jt, b]) / d(obs2[jr, b]).
    """
    u2_nom = bayes_unfold_diag(Ad, T2, obs2, n_iter=n_iter)
    dU_counts = np.zeros((N_JET, N_JET, N_DR), dtype=float)
    for jr in range(2, N_JET):
        step = np.maximum(1.0, 1e-6 * np.abs(obs2[jr, :]))
        obs_p = obs2.copy()
        obs_m = obs2.copy()
        obs_p[jr, :] += step
        obs_m[jr, :] -= step
        up = bayes_unfold_diag(Ad, T2, obs_p, n_iter=n_iter)
        um = bayes_unfold_diag(Ad, T2, obs_m, n_iter=n_iter)
        dU_counts[:, jr, :] = (up - um) / (2.0 * step[None, :])

    dU_dens = dU_counts / dr_w[None, None, :]
    cov_by_jb: dict[int, np.ndarray] = {}
    for jt in jbins:
        J_jt = np.zeros((N_DR, N_FLAT), dtype=float)
        for jr in range(2, N_JET):
            for b in range(N_DR):
                J_jt[b, jr * N_DR + b] = dU_dens[jt, jr, b]
        cov_jt = J_jt @ cov_meas @ J_jt.T
        cov_jt = 0.5 * (cov_jt + cov_jt.T)
        cov_by_jb[jt] = cov_jt
    return u2_nom, cov_by_jb, dU_counts


def normalize_on_win(s_dens: np.ndarray, cov_dens: np.ndarray | None, dr_w: np.ndarray):
    """Unit-area normalize density s_dens on WIN and propagate full 32x32 covariance."""
    w_win = np.zeros_like(dr_w)
    w_win[WIN] = dr_w[WIN]
    area = float(np.sum(s_dens * w_win))
    if area <= 0.0:
        raise RuntimeError(f"Non-positive normalization integral on WIN: {area}")
    q = s_dens / area
    if cov_dens is None:
        return q, None, area
    jac = np.eye(len(dr_w)) / area - np.outer(q, w_win) / area
    cov_q = jac @ cov_dens @ jac.T
    cov_q = 0.5 * (cov_q + cov_q.T)
    return q, cov_q, area


def extract_diag_mc(f_mc, tag_mc: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Extract (Ad, Adv, T2, T2v, M2) from projected MC response ROOT file."""
    hA = f_mc[f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{tag_mc}"]
    hT = f_mc[f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{tag_mc}"]
    hM = f_mc[f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{tag_mc}"]

    A4 = hA.values().reshape(N_JET, N_DR, N_JET, N_DR)
    A4v = hA.variances().reshape(N_JET, N_DR, N_JET, N_DR)
    Ad = np.zeros((N_JET, N_JET, N_DR), dtype=float)
    Adv = np.zeros((N_JET, N_JET, N_DR), dtype=float)
    for b in range(N_DR):
        Ad[:, :, b] = A4[:, b, :, b]
        Adv[:, :, b] = A4v[:, b, :, b]
    Ad[:2, :, :] = 0.0
    Adv[:2, :, :] = 0.0

    T2 = hT.values().reshape(N_JET, N_DR).copy()
    T2v = hT.variances().reshape(N_JET, N_DR).copy()
    M2 = hM.values().reshape(N_JET, N_DR).copy()
    M2[:2, :] = 0.0
    return Ad, Adv, T2, T2v, M2


def construct_pure_signal_response(
    is_oo: bool,
    response_mode: str,
    Ad_sys: np.ndarray,
    Adv_sys: np.ndarray,
    T2_sys: np.ndarray,
    T2v_sys: np.ndarray,
    Ad_pp: np.ndarray,
    Adv_pp: np.ndarray,
    T2_pp: np.ndarray,
    T2v_pp: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return native (Ad, Adv, T2, T2v) when response_mode is NATIVE_SUBEVENT0_MC / NATIVE_VACUUM_PP_MC,
    or construct the collinear-anchored surrogate when response_mode is COLLINEAR_ANCHORED_SURROGATE.
    """
    if (not is_oo) or response_mode == "NATIVE_SUBEVENT0_MC":
        Ad_p = Ad_sys.copy()
        Adv_p = Adv_sys.copy()
        T2_p = np.maximum(T2_sys.copy(), Ad_p.sum(axis=0))
        T2v_p = T2v_sys.copy()
        return Ad_p, Adv_p, T2_p, T2v_p

    Ad_p = np.zeros_like(Ad_sys)
    Adv_p = np.zeros_like(Adv_sys)
    T2_p = np.zeros_like(T2_sys)
    T2v_p = np.zeros_like(T2v_sys)

    for jt in range(N_JET):
        it_oo = float(T2_sys[jt, COL].sum())
        it_pp = float(T2_pp[jt, COL].sum())
        vt_oo = float(T2v_sys[jt, COL].sum())
        if it_oo > 0.0 and it_pp > 0.0:
            sc_t = it_oo / it_pp
            T2_p[jt, :] = sc_t * T2_pp[jt, :]
            T2v_p[jt, :] = (sc_t ** 2) * T2v_pp[jt, :] + (T2_pp[jt, :] / it_pp) ** 2 * vt_oo

        for jr in range(2, N_JET):
            ia_oo = float(Ad_sys[jr, jt, COL].sum())
            if ia_oo <= 0.0 or it_pp <= 0.0:
                continue
            va_oo = float(Adv_sys[jr, jt, COL].sum())
            ia_pp = float(Ad_pp[jr, jt, COL].sum())
            if ia_pp >= 0.01 * it_pp:
                tmpl = Ad_pp[jr, jt, :]
                tmpl_v = Adv_pp[jr, jt, :]
                i_tmpl = ia_pp
            else:
                tmpl = T2_pp[jt, :]
                tmpl_v = T2v_pp[jt, :]
                i_tmpl = it_pp
            sc_a = ia_oo / i_tmpl
            Ad_p[jr, jt, :] = sc_a * tmpl
            Adv_p[jr, jt, :] = (sc_a ** 2) * tmpl_v + (tmpl / i_tmpl) ** 2 * va_oo

        col_sum = Ad_p[:, jt, :].sum(axis=0)
        T2_p[jt, :] = np.maximum(T2_p[jt, :], col_sum)

    return Ad_p, Adv_p, T2_p, T2v_p


def reweight_response_truth_prior(
    Ad: np.ndarray, Adv: np.ndarray, T2: np.ndarray, T2v: np.ndarray, weights_1d: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Multiply truth jet-pT columns jt by positive 1D truth-prior reweighting factors weights_1d[jt]."""
    w = np.maximum(weights_1d, 1e-6)
    Ad_w = Ad * w[None, :, None]
    Adv_w = Adv * (w[None, :, None] ** 2)
    T2_w = T2 * w[:, None]
    T2v_w = T2v * (w[:, None] ** 2)
    return Ad_w, Adv_w, T2_w, T2v_w


def tabulate_fake_and_miss_fractions(Ad: np.ndarray, T2: np.ndarray, M2: np.ndarray | None, dr_w: np.ndarray) -> dict[str, dict[str, float]]:
    """Measure weighted unmatched-reco fraction F/M and truth-miss fraction (T - sum_r A)/T on WIN."""
    out = {}
    for jb in REPORTED_JBINS:
        t_sum = float(np.sum(T2[jb, WIN]))
        a_col_sum = float(np.sum(Ad[:, jb, WIN]))
        miss_pct = 100.0 * max(0.0, t_sum - a_col_sum) / max(t_sum, 1e-30)
        rec = {"miss_over_T_pct": round(miss_pct, 4)}
        if M2 is not None:
            m_sum = float(np.sum(M2[jb, WIN]))
            a_row_sum = float(np.sum(Ad[jb, :, WIN]))
            fake_pct = 100.0 * max(0.0, m_sum - a_row_sum) / max(m_sum, 1e-30)
            rec["fake_over_M_pct"] = round(fake_pct, 4)
        out[f"J{jb}"] = rec
    return out


def load_data_channel(f_data, c_idx: int, t_idx: int, dr_w: np.ndarray, strict_positivity: bool = False):
    """Preflight and extract raw/mixed-cone densities across ALL active reco bins jb=2..10 (20-5020 GeV)."""
    raw2_d = np.zeros((N_JET, N_DR), dtype=float)
    raw2_v_d = np.zeros((N_JET, N_DR), dtype=float)
    bmix2_d = np.zeros((N_JET, N_DR), dtype=float)
    bmix2_v_d = np.zeros((N_JET, N_DR), dtype=float)
    jm1_d = np.zeros((N_JET, N_DR), dtype=float)
    jm2_d = np.zeros((N_JET, N_DR), dtype=float)
    m11_d = np.zeros((N_JET, N_DR), dtype=float)
    m22_d = np.zeros((N_JET, N_DR), dtype=float)
    m12_d = np.zeros((N_JET, N_DR), dtype=float)
    jm1_v_d = np.zeros((N_JET, N_DR), dtype=float)
    jm2_v_d = np.zeros((N_JET, N_DR), dtype=float)
    m11_v_d = np.zeros((N_JET, N_DR), dtype=float)
    m22_v_d = np.zeros((N_JET, N_DR), dtype=float)
    m12_v_d = np.zeros((N_JET, N_DR), dtype=float)

    m22_policy = None
    for jb in range(2, N_JET):
        tag = f"C{c_idx}T{t_idx}J{jb}"
        req_keys = [
            f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_{tag}",
            f"energyEnergyCorrelator/SignalMixedConePair/energyEnergyCorrelatorSignalMixedConePair_{tag}",
            f"energyEnergyCorrelator/SignalSecondMixedConePair/energyEnergyCorrelatorSignalSecondMixedConePair_{tag}",
            f"energyEnergyCorrelator/MixedConePair/energyEnergyCorrelatorMixedConePair_{tag}",
            f"energyEnergyCorrelator/MixedMixedConePair/energyEnergyCorrelatorMixedMixedConePair_{tag}",
        ]
        for rk in req_keys:
            if rk not in f_data:
                raise RuntimeError(f"Missing required mixed-cone histogram {rk}")

        h_raw = f_data[req_keys[0]]
        jm1 = f_data[req_keys[1]]
        jm2 = f_data[req_keys[2]]
        m11 = f_data[req_keys[3]]
        m12 = f_data[req_keys[4]]
        k_m22 = f"energyEnergyCorrelator/SecondMixedConePair/energyEnergyCorrelatorSecondMixedConePair_{tag}"
        has_m22 = k_m22 in f_data
        if m22_policy is None:
            m22_policy = has_m22
        elif has_m22 != m22_policy:
            raise RuntimeError(f"Inconsistent SecondMixedConePair availability at {tag}")

        raw2_d[jb, :] = h_raw.values()
        raw2_v_d[jb, :] = h_raw.variances()
        jm1_d[jb, :], jm1_v_d[jb, :] = jm1.values(), jm1.variances()
        jm2_d[jb, :], jm2_v_d[jb, :] = jm2.values(), jm2.variances()
        m11_d[jb, :], m11_v_d[jb, :] = m11.values(), m11.variances()
        m12_d[jb, :], m12_v_d[jb, :] = m12.values(), m12.variances()
        if has_m22:
            m22 = f_data[k_m22]
            m22_d[jb, :], m22_v_d[jb, :] = m22.values(), m22.variances()
            bmix2_d[jb, :] = 0.5 * (jm1_d[jb] + jm2_d[jb]) + 0.5 * (m11_d[jb] + m22_d[jb]) - m12_d[jb]
            bmix2_v_d[jb, :] = 0.25 * (jm1_v_d[jb] + jm2_v_d[jb] + m11_v_d[jb] + m22_v_d[jb]) + m12_v_d[jb]
        else:
            m22_d[jb, :], m22_v_d[jb, :] = m11_d[jb].copy(), m11_v_d[jb].copy()
            bmix2_d[jb, :] = 0.5 * (jm1_d[jb] + jm2_d[jb]) + m11_d[jb] - m12_d[jb]
            bmix2_v_d[jb, :] = 0.25 * (jm1_v_d[jb] + jm2_v_d[jb]) + m11_v_d[jb] + m12_v_d[jb]

        if not (np.all(np.isfinite(raw2_d[jb])) and np.all(np.isfinite(bmix2_d[jb])) and np.all(bmix2_v_d[jb] >= 0.0)):
            raise RuntimeError(f"Nonfinite or negative-variance values in {tag}")

    h_cov = f_data[f"jetPtUnfoldingCovariance/jetPtUnfoldingCovariance_C{c_idx}T{t_idx}"]
    cov_raw = h_cov.values().copy()
    cov_raw = 0.5 * (cov_raw + cov_raw.T)
    cov_raw[:2 * N_DR, :] = 0.0
    cov_raw[:, :2 * N_DR] = 0.0
    np.fill_diagonal(cov_raw, np.maximum(0.0, np.diag(cov_raw)))

    signed_s_reco2_d = raw2_d - bmix2_d
    signed_s_reco2_counts = signed_s_reco2_d * dr_w[None, :]

    checked_20_300_in_cone = int(signed_s_reco2_counts[2:9, :27].size)
    neg_20_300_in_cone = int(np.sum(signed_s_reco2_counts[2:9, :27] < -1e-15))
    if neg_20_300_in_cone > 0:
        raise RuntimeError(f"Detected {neg_20_300_in_cone} negative pre-subtracted cells inside physical 20-300 GeV, deltaR<=0.4 cone!")
    neg_20_300_outer_dr = int(np.sum(signed_s_reco2_counts[2:9, 27:] < -1e-15))
    neg_300_5020_tail = int(np.sum(signed_s_reco2_counts[9:, :] < -1e-15))
    if strict_positivity and (neg_20_300_outer_dr + neg_300_5020_tail) > 0:
        raise RuntimeError(
            f"Strict positivity failure: {neg_20_300_outer_dr} outer-dr and {neg_300_5020_tail} >=300 GeV negative cells "
            f"(omit --strict-positivity to match explicit tail truncation -n 1)."
        )

    s_reco2_counts = np.maximum(0.0, signed_s_reco2_counts)
    s_reco2_counts_zero_hi_tail = s_reco2_counts.copy()
    s_reco2_counts_zero_hi_tail[9:, :] = 0.0
    raw2_counts = np.maximum(0.0, raw2_d * dr_w[None, :])

    bmix_count_var_flat = (bmix2_v_d * (dr_w[None, :] ** 2)).reshape(N_FLAT)
    bmix_count_var_flat[:2 * N_DR] = 0.0
    cov_pre = cov_raw + np.diag(bmix_count_var_flat)

    return {
        "raw2_d": raw2_d,
        "raw2_v_d": raw2_v_d,
        "bmix2_d": bmix2_d,
        "bmix2_v_d": bmix2_v_d,
        "jm1_d": jm1_d, "jm1_v_d": jm1_v_d,
        "jm2_d": jm2_d, "jm2_v_d": jm2_v_d,
        "m11_d": m11_d, "m11_v_d": m11_v_d,
        "m22_d": m22_d, "m22_v_d": m22_v_d,
        "m12_d": m12_d, "m12_v_d": m12_v_d,
        "has_m22": bool(m22_policy),
        "signed_s_reco2_d": signed_s_reco2_d,
        "signed_s_reco2_counts": signed_s_reco2_counts,
        "s_reco2_d": np.maximum(0.0, signed_s_reco2_d),
        "s_reco2_counts": s_reco2_counts,
        "s_reco2_counts_zero_hi_tail": s_reco2_counts_zero_hi_tail,
        "raw2_counts": raw2_counts,
        "cov_raw": cov_raw,
        "cov_pre": cov_pre,
        "checked_20_300_in_cone": checked_20_300_in_cone,
        "neg_20_300_in_cone": neg_20_300_in_cone,
        "neg_20_300_outer_dr": neg_20_300_outer_dr,
        "neg_300_5020_tail": neg_300_5020_tail,
    }


def bound_omitted_mixed_cone_covariance(
    Ad: np.ndarray,
    T2: np.ndarray,
    obs2: np.ndarray,
    cov_raw: np.ndarray,
    bmix2_v_d: np.ndarray,
    dr_w: np.ndarray,
    n_iter: int = 5,
) -> dict:
    """Parametric scenario sensitivity bounds on normalized unfolded sigma(q) for omitted
    off-diagonal V_B, donor-pool reuse inflation (1x vs 2x V_B), and signal-background
    cross-covariance C_RB (rho_RB in {-0.35, +0.35}).

    NOTE: These are parametric scenario bounds borrowing the empirical within-jet Raw angular
    correlation matrix rho_R; a measured bound requires joint event/donor mixing ledgers.
    """
    bmix_var_flat = (bmix2_v_d * (dr_w[None, :] ** 2)).reshape(N_FLAT)
    bmix_var_flat[:2 * N_DR] = 0.0
    sig_r = np.sqrt(np.maximum(0.0, np.diag(cov_raw)))
    sig_b = np.sqrt(np.maximum(0.0, bmix_var_flat))

    denom = np.outer(sig_r, sig_r)
    rho_R = np.where(denom > 0.0, cov_raw / np.maximum(denom, 1e-30), 0.0)
    np.fill_diagonal(rho_R, 1.0)

    cov_nom = cov_raw + np.diag(bmix_var_flat)
    u2, cov_u_nom, _ = compute_unfolded_jacobian_and_cov(Ad, T2, obs2, cov_nom, dr_w, n_iter=n_iter, jbins=REPORTED_JBINS)

    def eval_scenario(donor_reuse_mult: float) -> dict[str, dict[str, float]]:
        sig_b_eff = np.sqrt(donor_reuse_mult) * sig_b
        V_B_corr = rho_R * np.outer(sig_b_eff, sig_b_eff)
        C_RB_unit = rho_R * np.outer(sig_r, sig_b_eff)
        cov_hi = cov_raw + V_B_corr + 0.35 * (C_RB_unit + C_RB_unit.T)
        cov_lo = cov_raw + V_B_corr - 0.35 * (C_RB_unit + C_RB_unit.T)
        vals, vecs = np.linalg.eigh(0.5 * (cov_lo + cov_lo.T))
        cov_lo = (vecs * np.maximum(vals, 0.0)) @ vecs.T

        _, cov_u_hi, _ = compute_unfolded_jacobian_and_cov(Ad, T2, obs2, cov_hi, dr_w, n_iter=n_iter, jbins=REPORTED_JBINS)
        _, cov_u_lo, _ = compute_unfolded_jacobian_and_cov(Ad, T2, obs2, cov_lo, dr_w, n_iter=n_iter, jbins=REPORTED_JBINS)
        scen = {}
        for jb in REPORTED_JBINS:
            u_d = u2[jb] / dr_w
            _, cq_nom, _ = normalize_on_win(u_d, cov_u_nom[jb], dr_w)
            _, cq_hi, _ = normalize_on_win(u_d, cov_u_hi[jb], dr_w)
            _, cq_lo, _ = normalize_on_win(u_d, cov_u_lo[jb], dr_w)
            sn = np.sqrt(np.maximum(np.diag(cq_nom)[WIN], 1e-30))
            sh = np.sqrt(np.maximum(np.diag(cq_hi)[WIN], 0.0))
            sl = np.sqrt(np.maximum(np.diag(cq_lo)[WIN], 0.0))
            scen[f"J{jb}"] = {
                "median_sigma_ratio_hi_rho_minus0p35": round(float(np.median(sh / sn)), 4),
                "median_sigma_ratio_lo_rho_plus0p35": round(float(np.median(sl / sn)), 4),
                "max_sigma_inflation_pct": round(float(100.0 * np.max(sh / sn - 1.0)), 2),
            }
        return scen

    s1 = eval_scenario(1.0)
    s2 = eval_scenario(2.0)
    out: dict = {
        "bound_type": "PARAMETRIC_SCENARIO_SENSITIVITY_BOUND; borrows Raw rho_R; measured bound requires joint event/donor ledger",
        "scenario_1x_VB_rho0p35": s1,
        "scenario_2x_donorReuse_VB_rho0p35": s2,
    }
    for jb in REPORTED_JBINS:
        out[f"J{jb}"] = s2[f"J{jb}"]
    return out


def run_mc_replicas_and_coupled_refold_cov(
    Ad: np.ndarray,
    Adv: np.ndarray,
    T2: np.ndarray,
    T2v: np.ndarray,
    obs2: np.ndarray,
    dr_w: np.ndarray,
    n_rep: int = 250,
    n_iter: int = 5,
    seed: int = 20261203,
    jbins: list[int] = ANALYSIS_JBINS,
) -> tuple[dict[int, np.ndarray], np.ndarray]:
    """Generate n_rep Gaussian MC statistical replicas of (Ad, Miss), propagating each replica
    BOTH into normalized unfolded spectra q_reps AND jointly into refolded P^(r) u^(r) so
    response perturbations vary u(y, P) and P coherently (giving exact zero variance on a
    1-bin invertible efficiency problem u = y/eps => eps * u == y).
    """
    rng = np.random.default_rng(seed)
    sig_A = np.sqrt(np.maximum(0.0, Adv))
    miss0 = np.maximum(0.0, T2 - Ad.sum(axis=0))
    miss_v = np.maximum(0.0, T2v - Adv.sum(axis=0))
    sig_miss = np.sqrt(miss_v)

    w_win = np.zeros_like(dr_w)
    w_win[WIN] = dr_w[WIN]

    q_reps = {jb: np.zeros((n_rep, N_DR), dtype=float) for jb in jbins}
    folded_reps = np.zeros((n_rep, N_FLAT), dtype=float)
    active_zero = Ad.shape[0] >= 3 and np.all(Ad[:2] == 0.0)

    for r in range(n_rep):
        Ad_r = np.maximum(0.0, Ad + sig_A * rng.standard_normal(Ad.shape))
        if active_zero:
            Ad_r[:2, :, :] = 0.0
        miss_r = np.maximum(0.0, miss0 + sig_miss * rng.standard_normal(miss0.shape))
        T2_r = Ad_r.sum(axis=0) + miss_r
        u2_r = bayes_unfold_diag(Ad_r, T2_r, obs2, n_iter=n_iter)

        P_r = np.zeros_like(Ad_r, dtype=float)
        pos_Tr = T2_r > 0.0
        P_r[:, pos_Tr] = Ad_r[:, pos_Tr] / T2_r[None, pos_Tr]
        f2_r = np.einsum("rjb,jb->rb", P_r, u2_r)
        folded_reps[r, :] = f2_r.reshape(-1)

        for jb in jbins:
            u_d = u2_r[jb, :] / dr_w
            area = float(np.sum(u_d * w_win))
            if area > 0.0:
                q_reps[jb][r, :] = u_d / area

    cov_mc_folded = np.cov(folded_reps, rowvar=False, ddof=1)
    if cov_mc_folded.ndim == 0:
        cov_mc_folded = np.array([[float(cov_mc_folded)]], dtype=float)
    cov_mc_folded = 0.5 * (cov_mc_folded + cov_mc_folded.T)
    return q_reps, cov_mc_folded


def compute_refolding(
    Ad: np.ndarray,
    T2: np.ndarray,
    u2: np.ndarray,
    dU_counts: np.ndarray | None,
    obs2: np.ndarray,
    cov_obs: np.ndarray,
    cov_mc_folded: np.ndarray | None = None,
):
    """Refold u2 through P = Ad / T2 and compute:
      1) Per-jet-bin fractional RMS residual (%) and uncalibrated data-only Q_data/23.
      2) Conditional coupled quadratic form Q_coupled/rank using
         V_res = (P J_U - I) V_obs (P J_U - I)^T + Cov_MC(P^(r) u^(r)),
         where P^(r) and u^(r) vary jointly on each MC response draw.
    """
    P = np.zeros_like(Ad, dtype=float)
    pos_T = T2 > 0.0
    P[:, pos_T] = Ad[:, pos_T] / T2[None, pos_T]
    folded2 = np.einsum("rjb,jb->rb", P, u2)

    V_res_full = None
    if dU_counts is not None:
        PJ = np.einsum("rkb,kjb->rjb", P, dU_counts)
        M_op = np.zeros((N_FLAT, N_FLAT), dtype=float)
        for b in range(N_DR):
            for jr in range(2, N_JET):
                for jj in range(2, N_JET):
                    M_op[jr * N_DR + b, jj * N_DR + b] = PJ[jr, jj, b] - (1.0 if jr == jj else 0.0)
        V_res_full = M_op @ cov_obs @ M_op.T
        if cov_mc_folded is not None:
            V_res_full = V_res_full + cov_mc_folded
        V_res_full = 0.5 * (V_res_full + V_res_full.T)

    out = {}
    ndf = WIN.stop - WIN.start
    for jb in ANALYSIS_JBINS:
        f_w = folded2[jb, WIN]
        o_w = obs2[jb, WIN]
        ratio = np.where(o_w > 0.0, f_w / np.maximum(o_w, 1e-30), 1.0)
        rms_pct = 100.0 * float(np.sqrt(np.mean((ratio - 1.0) ** 2)))

        sl = slice(jb * N_DR + WIN.start, jb * N_DR + WIN.stop)
        cov_sub = cov_obs[sl, sl]
        diff = f_w - o_w
        try:
            q_naive = float(diff @ np.linalg.solve(cov_sub + 1e-12 * np.eye(ndf), diff)) / ndf
        except np.linalg.LinAlgError:
            q_naive = float(np.sum((diff ** 2) / np.maximum(np.diag(cov_sub), 1e-30))) / ndf

        chi2_corr_ndf = q_naive
        ndf_eff = ndf
        if V_res_full is not None:
            v_block = V_res_full[sl, sl]
            evals, evecs = np.linalg.eigh(v_block)
            thresh = 1e-6 * max(float(np.max(evals)), 1e-30)
            keep = evals > thresh
            ndf_eff = max(int(np.sum(keep)), 1)
            proj = evecs[:, keep].T @ diff
            chi2_corr_ndf = float(np.sum((proj ** 2) / evals[keep])) / ndf_eff

        out[jb] = {
            "ratio_full": np.where(obs2[jb, :] > 0.0, folded2[jb, :] / np.maximum(obs2[jb, :], 1e-30), 1.0),
            "rms_pct": rms_pct,
            "chi2_ndf": q_naive,
            "uncalibrated_data_only_q_over_nbins": q_naive,
            "coupled_conditional_q_over_rank": chi2_corr_ndf,
            "correlated_data_plus_mc_chi2_ndf": chi2_corr_ndf,
            "effective_ndf": ndf_eff,
        }
    return out


def region_means(arr: np.ndarray) -> list[float]:
    return [
        round(float(np.mean(arr[REG_COL])), 4),
        round(float(np.mean(arr[REG_MID])), 4),
        round(float(np.mean(arr[REG_WID])), 4),
    ]


def resolve_signal_mc_file(signal_mc_dir: Path, legacy_mc_dir: Path, sys_name: str, stem_middle: str, pwr: int) -> Path:
    """Locate native signal response (<sys>_lowpt_signalResponse_<stem>_n<pwr>.root) if present
    in signal_mc_dir, otherwise fall back to <sys>_lowpt_wgen_<stem>_n<pwr>.root in signal_mc_dir or legacy_mc_dir.
    """
    candidates = [
        signal_mc_dir / f"{sys_name}_lowpt_signalResponse_{stem_middle}_n{pwr}.root",
        signal_mc_dir / f"{sys_name}_lowpt_wgen_{stem_middle}_n{pwr}.root",
        legacy_mc_dir / f"{sys_name}_lowpt_wgen_{stem_middle}_n{pwr}.root",
    ]
    for c in candidates:
        if c.is_file():
            return c
    raise FileNotFoundError(f"Could not locate signal MC response for {sys_name} {stem_middle} n={pwr}: tried {candidates}")


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=Path, default=DEFAULT_REPO, help="Workspace root containing projected/ inputs")
    p.add_argument(
        "--signal-mc-dir",
        type=Path,
        default=None,
        help="Directory containing native PRE signal responses (defaults to <repo>/projected/MC_responses)",
    )
    p.add_argument(
        "--legacy-inclusive-mc-dir",
        type=Path,
        default=None,
        help="Directory containing immutable inclusive SubeventCut=2 reference responses for legacy POST / Step-3 checks",
    )
    p.add_argument(
        "--allow-collinear-anchored-surrogate",
        action="store_true",
        help="Explicitly permit constructing the collinear-anchored signal-response surrogate when signal OO MC has SubeventCut=2",
    )
    p.add_argument(
        "--strict-positivity",
        action="store_true",
        help="Fail on any negative outer-dr or >=300 GeV tail cell (matches C++ -n 0 strict default)",
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()
    t0 = time.time()
    repo = args.repo.resolve()
    data_dir = repo / "projected" / "DATA"
    legacy_mc_dir = (args.legacy_inclusive_mc_dir or (repo / "projected" / "MC_responses")).resolve()
    signal_mc_dir = (args.signal_mc_dir or legacy_mc_dir).resolve()
    old_unf_dir = repo / "projected" / "unfolded_DATA"
    out_dir = repo / "projected" / "unfolded_DATA_methodology_fixed"
    out_dir.mkdir(parents=True, exist_ok=True)

    old_npz_path = old_unf_dir / "lowpt_data_unfolding_bundle.npz"
    old_sum_path = old_unf_dir / "lowpt_data_summary.json"
    old_npz = np.load(str(old_npz_path))
    old_sum = json.loads(old_sum_path.read_text())
    dr_edges = old_npz["dr_edges"].copy()
    dr_w = np.diff(dr_edges)
    dr_centers = np.sqrt(np.maximum(dr_edges[:-1], 1e-5) * dr_edges[1:])
    wide_020_040 = (dr_centers >= 0.20) & (dr_centers <= 0.40)

    manifest_paths: dict[str, Path] = {
        "OO_DATA_n1": data_dir / "OO_lowpt_DATA_n1_projected.root",
        "OO_DATA_n2": data_dir / "OO_lowpt_DATA_n2_projected.root",
        "pp_DATA_n1": data_dir / "ppZB_lowpt_DATA_n1_projected.root",
        "pp_DATA_n2": data_dir / "ppZB_lowpt_DATA_n2_projected.root",
        "MC_1D_resp": legacy_mc_dir / "MC_1Dresponse_and_inclusiveJet_projections.root",
        "LEGACY_UNFOLDED_NPZ": old_npz_path,
        "LEGACY_UNFOLDED_SUMMARY_JSON": old_sum_path,
    }
    for fit_sys in ("OO", "pp"):
        fit_json = legacy_mc_dir / f"jet_pt_weight_fit_{fit_sys}_lowpt.json"
        if fit_json.is_file():
            manifest_paths[f"JET_PT_WEIGHT_FIT_{fit_sys}_JSON"] = fit_json

    for sys_name in ("OO", "pp"):
        for prior in ("dataMatched", "pythiaPrior"):
            for pwr in (1, 2):
                manifest_paths[f"LEGACY_INC_{sys_name}_MC_{prior}_n{pwr}"] = legacy_mc_dir / f"{sys_name}_lowpt_wgen_{prior}_n{pwr}.root"
                manifest_paths[f"SIGNAL_{sys_name}_MC_{prior}_n{pwr}"] = resolve_signal_mc_file(signal_mc_dir, legacy_mc_dir, sys_name, prior, pwr)
        for half in ("halfA", "halfB"):
            manifest_paths[f"SIGNAL_{sys_name}_MC_{half}_n1"] = resolve_signal_mc_file(
                signal_mc_dir, legacy_mc_dir, sys_name, f"dataMatched_{half}", 1
            )

    def rel_or_abs(p: Path) -> str:
        try:
            return str(p.relative_to(repo))
        except ValueError:
            return str(p)

    input_manifest = {k: {"path": rel_or_abs(p), "sha256": sha256_file(p)} for k, p in manifest_paths.items()}

    data_files = {
        ("OO", 1): uproot.open(str(manifest_paths["OO_DATA_n1"])),
        ("OO", 2): uproot.open(str(manifest_paths["OO_DATA_n2"])),
        ("pp", 1): uproot.open(str(manifest_paths["pp_DATA_n1"])),
        ("pp", 2): uproot.open(str(manifest_paths["pp_DATA_n2"])),
    }

    legacy_inc_files = {}
    signal_mc_files = {}
    response_modes = {}
    for sys_name in ("OO", "pp"):
        is_oo = sys_name == "OO"
        for prior in ("dataMatched", "pythiaPrior"):
            for pwr in (1, 2):
                lkey = f"LEGACY_INC_{sys_name}_MC_{prior}_n{pwr}"
                f_leg = uproot.open(str(manifest_paths[lkey]))
                validate_mc_jcard_common(f_leg, manifest_paths[lkey].name, sys_name, pwr)
                response_modes[lkey] = check_mc_inclusive_reference_provenance(f_leg, manifest_paths[lkey].name, is_oo)
                legacy_inc_files[(sys_name, prior, pwr)] = f_leg

                skey = f"SIGNAL_{sys_name}_MC_{prior}_n{pwr}"
                f_sig = uproot.open(str(manifest_paths[skey]))
                validate_mc_jcard_common(f_sig, manifest_paths[skey].name, sys_name, pwr)
                response_modes[skey] = check_mc_signal_response_provenance(
                    f_sig, manifest_paths[skey].name, is_oo, args.allow_collinear_anchored_surrogate
                )
                signal_mc_files[(sys_name, prior, pwr)] = f_sig

        for half in ("halfA", "halfB"):
            skey = f"SIGNAL_{sys_name}_MC_{half}_n1"
            f_sig = uproot.open(str(manifest_paths[skey]))
            validate_mc_jcard_common(f_sig, manifest_paths[skey].name, sys_name, 1)
            response_modes[skey] = check_mc_signal_response_provenance(
                f_sig, manifest_paths[skey].name, is_oo, args.allow_collinear_anchored_surrogate
            )
            signal_mc_files[(sys_name, half, 1)] = f_sig

    f_1d = uproot.open(str(manifest_paths["MC_1D_resp"]))

    overall_oo_mode = response_modes["SIGNAL_OO_MC_dataMatched_n1"]
    pipeline_id = (
        "PRE_UNFOLDING_MIXED_CONE_NATIVE_SUBEVENT0_V3"
        if overall_oo_mode == "NATIVE_SUBEVENT0_MC"
        else "PRE_UNFOLDING_MIXED_CONE_SIGNAL_SURROGATE_V3"
    )

    archived_weight_diagnostics = {}
    if "JET_PT_WEIGHT_FIT_OO_JSON" in manifest_paths:
        oo_fit_doc = json.loads(manifest_paths["JET_PT_WEIGHT_FIT_OO_JSON"].read_text())
        archived_weight_diagnostics["OO_archived_producer_fit"] = {
            "clamp_gev": oo_fit_doc["fit_0_90"]["clamp_gev"],
            "log_poly_coeffs": oo_fit_doc["fit_0_90"]["log_poly_coeffs"],
            "f_at_20GeV": oo_fit_doc["fit_0_90"]["f_at_lo"],
            "note": "Archived OOMC_lowpt_wgen_dataMatched used [20, 240] GeV 6-coeff polynomial + RejectEmbeddedOutlierJets=1",
        }

    # Precompute 1D data-driven truth-prior variation weights relative to pythiaPrior (matched-matrix sensitivity study)
    truth_1d_weights: dict[tuple[str, str], np.ndarray] = {}
    for sys_name, ctag, _, c_idx, _, _ in CHANNELS:
        h_jdata = data_files[(sys_name, 1)][f"inclusiveJet/inclusiveJetPt_C{c_idx}"] if f"inclusiveJet/inclusiveJetPt_C{c_idx}" in data_files[(sys_name, 1)] else None
        M1d_pyth = f_1d[f"oneDimJetPtResp_{sys_name}_pythiaPrior_{ctag}"].values().T.copy()
        M1d_pyth[:2, :] = 0.0
        T1d_pyth = np.maximum(M1d_pyth.sum(axis=0), 1e-12)
        if h_jdata is not None:
            je = h_jdata.axis().edges()
            jv = h_jdata.values()
            jw = np.diff(je)
            obs1d = np.zeros(N_JET, dtype=float)
            for jb in range(2, N_JET):
                lo, hi = JET_EDGES[jb], JET_EDGES[jb + 1]
                m = (je[:-1] >= lo - 1e-4) & (je[1:] <= hi + 1e-4)
                obs1d[jb] = float(np.sum(jv[m] * jw[m]))
            u1d = bayes_unfold_1d(M1d_pyth, T1d_pyth, obs1d, n_iter=4)
            r1d = np.where(T1d_pyth > 0.0, u1d / T1d_pyth, 1.0)
            if r1d[4] > 0.0:
                r1d = r1d / r1d[4]
            r1d[:2] = r1d[2]
            r1d[8:] = r1d[7]
            truth_1d_weights[(sys_name, ctag)] = np.clip(r1d, 0.2, 5.0)
        else:
            truth_1d_weights[(sys_name, ctag)] = np.ones(N_JET, dtype=float)

    npz_out: dict[str, np.ndarray] = {
        "dr_edges": dr_edges,
        "jet_edges": JET_EDGES,
    }
    summary: dict = {
        "pipeline_id": pipeline_id,
        "oo_response_mode": overall_oo_mode,
        "nominal_pp_subtraction_convention": "SYMMETRIC_PRE_UNFOLDING_MIXED_CONE_FIXED_BY_DEFINITION",
        "input_manifest_sha256": input_manifest,
        "mc_response_provenance_modes": response_modes,
        "archived_lowpt_weight_fit_diagnostics": archived_weight_diagnostics,
        "parity_checks": {},
        "positivity_and_truncation_audit": {
            "total_checked_cells_20_300GeV_in_cone": 0,
            "negative_cells_20_300GeV_in_cone": 0,
            "negative_cells_20_300GeV_outer_dr": 0,
            "negative_cells_300_5020GeV_tail": 0,
            "strict_native_failure_threshold_counts": -1e-15,
            "max_rel_effect_clip_vs_signed_on_WIN_pct": 0.0,
            "max_rel_effect_sub_vs_raw_300_5020_on_WIN_pct": 0.0,
            "max_rel_effect_zeroing_entire_300_5020_signal_pct": 0.0,
        },
        "mc_fake_and_miss_fractions_T2p0_n1": {},
        "handle_fakes_sensitivity_T2p0_n1": {},
        "covariance_approximation_bounds_T2p0_n1": {},
        "combined_40_80GeV_unfolded_over_reco_T2p0_n1": {},
        "factorial_decomposition_T1p0_n1": {},
        "refolding_qa": {
            "_note": "coupled_conditional_q_over_rank propagates MC perturbations jointly through unfold u(y,P) and refold P u(y,P); conditional diagnostic, not a calibrated coverage p-value."
        },
        "split_closure_halfA_halfB_n1": {},
        "physics_ratios_summary": {},
    }

    parity_checked = False
    fact_store: dict[str, np.ndarray] = {}

    print(f"[fixed-cache] Running {pipeline_id} ({overall_oo_mode})...", flush=True)
    pp_sig_cache: dict[tuple[str, int, int], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    for prior in ("dataMatched", "pythiaPrior"):
        for power in (1, 2):
            f_pp_s = signal_mc_files[("pp", prior, power)]
            resolve_mc_centrality_tag(f_pp_s, "pp", "C0", "C0", f"SIGNAL_pp_{prior}_n{power}")
            for t_idx, _, _ in TRACK_SPECS:
                pp_sig_cache[(prior, power, t_idx)] = extract_diag_mc(f_pp_s, f"C0T{t_idx}")

    for sys_name, ctag, clbl, c_data_idx, c_mc_5, c_mc_3 in CHANNELS:
        is_oo = sys_name == "OO"
        for power in (1, 2):
            f_data = data_files[(sys_name, power)]
            f_leg_dm = legacy_inc_files[(sys_name, "dataMatched", power)]
            f_sig_dm = signal_mc_files[(sys_name, "dataMatched", power)]
            f_sig_py = signal_mc_files[(sys_name, "pythiaPrior", power)]

            c_leg_dm = resolve_mc_centrality_tag(f_leg_dm, sys_name, c_mc_5, c_mc_3, f"LEGACY_INC_{sys_name}_dm_n{power}")
            c_sig_dm = resolve_mc_centrality_tag(f_sig_dm, sys_name, c_mc_5, c_mc_3, f"SIGNAL_{sys_name}_dm_n{power}")
            c_sig_py = resolve_mc_centrality_tag(f_sig_py, sys_name, c_mc_5, c_mc_3, f"SIGNAL_{sys_name}_py_n{power}")

            resp_mode_dm = response_modes[f"SIGNAL_{sys_name}_MC_dataMatched_n{power}"]
            resp_mode_py = response_modes[f"SIGNAL_{sys_name}_MC_pythiaPrior_n{power}"]

            for t_idx, t_pt, t_tag in TRACK_SPECS:
                dch = load_data_channel(f_data, c_data_idx, t_idx, dr_w, strict_positivity=args.strict_positivity)
                summary["positivity_and_truncation_audit"]["total_checked_cells_20_300GeV_in_cone"] += dch["checked_20_300_in_cone"]
                summary["positivity_and_truncation_audit"]["negative_cells_20_300GeV_in_cone"] += dch["neg_20_300_in_cone"]
                summary["positivity_and_truncation_audit"]["negative_cells_20_300GeV_outer_dr"] += dch["neg_20_300_outer_dr"]
                summary["positivity_and_truncation_audit"]["negative_cells_300_5020GeV_tail"] += dch["neg_300_5020_tail"]

                # Immutable legacy inclusive reference (strictly separated from active PRE signal response)
                Ad_inc_dm, Adv_inc_dm, T2_inc_dm, T2v_inc_dm, M2_inc_dm = extract_diag_mc(f_leg_dm, f"{c_leg_dm}T{t_idx}")
                T2_inc_dm_eff = np.maximum(T2_inc_dm, Ad_inc_dm.sum(axis=0))

                # Active PRE signal response inputs
                Ad_sig_dm_raw, Adv_sig_dm_raw, T2_sig_dm_raw, T2v_sig_dm_raw, M2_sig_dm_raw = extract_diag_mc(f_sig_dm, f"{c_sig_dm}T{t_idx}")
                Ad_sig_py_raw, Adv_sig_py_raw, T2_sig_py_raw, T2v_sig_py_raw, M2_sig_py_raw = extract_diag_mc(f_sig_py, f"{c_sig_py}T{t_idx}")
                Ad_pp_dm, Adv_pp_dm, T2_pp_dm, T2v_pp_dm, _ = pp_sig_cache[("dataMatched", power, t_idx)]
                Ad_pp_py, Adv_pp_py, T2_pp_py, T2v_pp_py, _ = pp_sig_cache[("pythiaPrior", power, t_idx)]

                Ad_dm, Adv_dm, T2_dm, T2v_dm = construct_pure_signal_response(
                    is_oo, resp_mode_dm, Ad_sig_dm_raw, Adv_sig_dm_raw, T2_sig_dm_raw, T2v_sig_dm_raw, Ad_pp_dm, Adv_pp_dm, T2_pp_dm, T2v_pp_dm
                )
                Ad_py, Adv_py, T2_py, T2v_py = construct_pure_signal_response(
                    is_oo, resp_mode_py, Ad_sig_py_raw, Adv_sig_py_raw, T2_sig_py_raw, T2v_sig_py_raw, Ad_pp_py, Adv_pp_py, T2_pp_py, T2v_pp_py
                )
                Ad_t1d, Adv_t1d, T2_t1d, T2v_t1d = reweight_response_truth_prior(
                    Ad_py, Adv_py, T2_py, T2v_py, truth_1d_weights[(sys_name, ctag)]
                )

                # Dual-role algorithm parity check: compare flat vs block independently on legacy inclusive AND on active signal response
                if not parity_checked and is_oo and ctag == "C0-30" and power == 1 and t_tag == "T2p0":
                    raw_diff = float(np.max(np.abs(dch["raw2_d"][4, WIN] - old_npz["raw_d__OO__C0-30__n1__T2p0__J4"][WIN]) / old_npz["raw_d__OO__C0-30__n1__T2p0__J4"][WIN]))
                    bm_diff = float(np.max(np.abs(dch["bmix2_d"][4, WIN] - old_npz["bmix_d__OO__C0-30__n1__T2p0__J4"][WIN]) / old_npz["bmix_d__OO__C0-30__n1__T2p0__J4"][WIN]))
                    A_old_ref = old_npz["mc_A__OO__C0-30__n1__T2p0__dataMatched"]
                    T_old_ref = old_npz["mc_T__OO__C0-30__n1__T2p0__dataMatched"]
                    obs_old_ref = old_npz["obs_counts__OO__C0-30__n1__T2p0"]

                    u_flat_leg = bayes_unfold_flat(A_old_ref, T_old_ref, obs_old_ref, n_iter=5)
                    u_diag_leg = bayes_unfold_diag(Ad_inc_dm, T2_inc_dm_eff, obs_old_ref.reshape(N_JET, N_DR), n_iter=5).reshape(N_FLAT)
                    leg_diag_vs_flat = float(np.max(np.abs(u_diag_leg - u_flat_leg) / np.maximum(u_flat_leg, 1e-30)))

                    u_flat_sig = bayes_unfold_flat(diag_to_flat(Ad_dm), T2_dm.reshape(N_FLAT), dch["s_reco2_counts"].reshape(N_FLAT), n_iter=5)
                    u_diag_sig = bayes_unfold_diag(Ad_dm, T2_dm, dch["s_reco2_counts"], n_iter=5).reshape(N_FLAT)
                    sig_diag_vs_flat = float(np.max(np.abs(u_diag_sig - u_flat_sig) / np.maximum(u_flat_sig, 1e-30)))

                    _, cov_chk, _ = compute_unfolded_jacobian_and_cov(
                        Ad_inc_dm, T2_inc_dm_eff, obs_old_ref.reshape(N_JET, N_DR), dch["cov_raw"], dr_w, n_iter=5, jbins=[4]
                    )
                    cov_ref = old_npz["u_cov__OO__C0-30__n1__T2p0__dataMatched__N5__J4"]
                    cov_rel_diff = float(np.max(
                        np.abs(np.sqrt(np.diag(cov_chk[4])[WIN]) - np.sqrt(np.diag(cov_ref)[WIN]))
                        / np.sqrt(np.diag(cov_ref)[WIN])
                    ))
                    summary["parity_checks"] = {
                        "raw_density_rel_diff_vs_old_cache": raw_diff,
                        "bmix_density_rel_diff_vs_old_cache": bm_diff,
                        "legacy_inclusive_diag_vs_352x352_rel_diff": leg_diag_vs_flat,
                        "active_signal_diag_vs_352x352_rel_diff": sig_diag_vs_flat,
                        "legacy_jacobian_cov_vs_RooUnfold_Eunfold_rel_diff": cov_rel_diff,
                    }
                    if raw_diff > 1e-12 or bm_diff > 1e-12 or leg_diag_vs_flat > 1e-12 or sig_diag_vs_flat > 1e-12 or cov_rel_diff > 1e-5:
                        raise RuntimeError(f"Parity check failed: {summary['parity_checks']}")
                    parity_checked = True

                krec = old_sum["run2_k_fits"][f"{sys_name}_{ctag}_n{power}_{t_tag}_dataMatched"]
                for jb in ANALYSIS_JBINS:
                    raw_d = dch["raw2_d"][jb, :]
                    bm_d = dch["bmix2_d"][jb, :]
                    bm_v = dch["bmix2_v_d"][jb, :]
                    s_pre_d = dch["s_reco2_d"][jb, :]
                    s_pre_v = dch["raw2_v_d"][jb, :] + bm_v
                    q_unc, cov_q_unc, _ = normalize_on_win(s_pre_d, np.diag(s_pre_v), dr_w)

                    u_old = old_npz[f"u_d__{sys_name}__{ctag}__n{power}__{t_tag}__dataMatched__N5__J{jb}"]
                    cov_u_old = old_npz[f"u_cov__{sys_name}__{ctag}__n{power}__{t_tag}__dataMatched__N5__J{jb}"]
                    ys_old = float(np.sum(u_old * dr_w) / max(np.sum(raw_d * dr_w), 1e-30))
                    kv_old = float(krec["k_nom"][str(jb)]) if is_oo else 0.0
                    s_old = u_old - kv_old * ys_old * bm_d
                    cov_s_old = cov_u_old + np.diag(((kv_old * ys_old) ** 2) * bm_v)
                    q_old, cov_q_old, _ = normalize_on_win(s_old, cov_s_old, dr_w)

                    base = f"{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"
                    npz_out[f"raw_d__{base}"] = raw_d
                    npz_out[f"bmix_d__{base}"] = bm_d
                    npz_out[f"signed_s_reco_d__{base}"] = dch["signed_s_reco2_d"][jb, :]
                    npz_out[f"q_uncorr_sub__{base}"] = q_unc
                    npz_out[f"q_uncorr_sub_err__{base}"] = np.sqrt(np.maximum(0.0, np.diag(cov_q_unc)))
                    npz_out[f"q_old__{base}"] = q_old
                    npz_out[f"q_old_err__{base}"] = np.sqrt(np.maximum(0.0, np.diag(cov_q_old)))

                u2_nom, cov_u_nom, dU_counts_nom = compute_unfolded_jacobian_and_cov(
                    Ad_dm, T2_dm, dch["s_reco2_counts"], dch["cov_pre"], dr_w, n_iter=5, jbins=ANALYSIS_JBINS
                )

                u2_signed = bayes_unfold_diag(Ad_dm, T2_dm, dch["signed_s_reco2_counts"], n_iter=5)
                s_raw_hi = dch["s_reco2_counts"].copy()
                s_raw_hi[9:, :] = dch["raw2_counts"][9:, :]
                u2_raw_hi = bayes_unfold_diag(Ad_dm, T2_dm, s_raw_hi, n_iter=5)
                u2_zero_hi = bayes_unfold_diag(Ad_dm, T2_dm, dch["s_reco2_counts_zero_hi_tail"], n_iter=5)
                pa = summary["positivity_and_truncation_audit"]
                for jb in REPORTED_JBINS:
                    q_a, _, _ = normalize_on_win(u2_nom[jb] / dr_w, None, dr_w)
                    q_s, _, _ = normalize_on_win(u2_signed[jb] / dr_w, None, dr_w)
                    q_r, _, _ = normalize_on_win(u2_raw_hi[jb] / dr_w, None, dr_w)
                    q_z, _, _ = normalize_on_win(u2_zero_hi[jb] / dr_w, None, dr_w)
                    denom = np.maximum(q_a[WIN], 1e-30)
                    pa["max_rel_effect_clip_vs_signed_on_WIN_pct"] = round(
                        max(pa["max_rel_effect_clip_vs_signed_on_WIN_pct"], 100.0 * float(np.max(np.abs(q_a[WIN] - q_s[WIN]) / denom))), 6
                    )
                    pa["max_rel_effect_sub_vs_raw_300_5020_on_WIN_pct"] = round(
                        max(pa["max_rel_effect_sub_vs_raw_300_5020_on_WIN_pct"], 100.0 * float(np.max(np.abs(q_a[WIN] - q_r[WIN]) / denom))), 6
                    )
                    pa["max_rel_effect_zeroing_entire_300_5020_signal_pct"] = round(
                        max(pa["max_rel_effect_zeroing_entire_300_5020_signal_pct"], 100.0 * float(np.max(np.abs(q_a[WIN] - q_z[WIN]) / denom))), 4
                    )

                if power == 1 and t_tag == "T2p0":
                    summary["mc_fake_and_miss_fractions_T2p0_n1"][f"{sys_name}_{ctag}"] = {
                        "inclusive_Subevent2_input": tabulate_fake_and_miss_fractions(Ad_inc_dm, T2_inc_dm_eff, M2_inc_dm, dr_w),
                        "signal_response_used": tabulate_fake_and_miss_fractions(
                            Ad_dm, T2_dm, M2_sig_dm_raw if resp_mode_dm != "COLLINEAR_ANCHORED_SURROGATE_FROM_INCLUSIVE_SUBEVENT2_MC" else None, dr_w
                        ),
                    }
                    if not is_oo or resp_mode_dm == "NATIVE_SUBEVENT0_MC":
                        u2_hf_true = bayes_unfold_roounfold_fakes(Ad_dm, T2_dm, dch["s_reco2_counts"], M2_sig_dm_raw, n_iter=5)
                        hf_rec = {"implementation": "ROOUNFOLD_3_0_5_ITERATIVE_GLOBAL_FAKE_CAUSE"}
                        for jb in REPORTED_JBINS:
                            qa, _, _ = normalize_on_win(u2_nom[jb] / dr_w, None, dr_w)
                            qb, _, _ = normalize_on_win(u2_hf_true[jb] / dr_w, None, dr_w)
                            hf_rec[f"J{jb}_rms_pct"] = round(100.0 * float(np.sqrt(np.mean(((qb[WIN] - qa[WIN]) / qa[WIN]) ** 2))), 5)
                        summary["handle_fakes_sensitivity_T2p0_n1"][f"{sys_name}_{ctag}"] = hf_rec
                    summary["covariance_approximation_bounds_T2p0_n1"][f"{sys_name}_{ctag}"] = bound_omitted_mixed_cone_covariance(
                        Ad_dm, T2_dm, dch["s_reco2_counts"], dch["cov_raw"], dch["bmix2_v_d"], dr_w, n_iter=5
                    )

                    # Combined 40-80 GeV (J4 + J5 summed before normalization) PRE diagnostic: inclusive vs signal response
                    u2_pre_inc_t2 = bayes_unfold_diag(Ad_inc_dm, T2_inc_dm_eff, dch["s_reco2_counts"], n_iter=5)
                    q_reco_40_80, _, _ = normalize_on_win((dch["s_reco2_counts"][4] + dch["s_reco2_counts"][5]) / dr_w, None, dr_w)
                    q_inc_40_80, _, _ = normalize_on_win((u2_pre_inc_t2[4] + u2_pre_inc_t2[5]) / dr_w, None, dr_w)
                    q_sig_40_80, _, _ = normalize_on_win((u2_nom[4] + u2_nom[5]) / dr_w, None, dr_w)
                    r_inc_rec = q_inc_40_80 / np.maximum(q_reco_40_80, 1e-30)
                    r_sig_rec = q_sig_40_80 / np.maximum(q_reco_40_80, 1e-30)
                    summary["combined_40_80GeV_unfolded_over_reco_T2p0_n1"][f"{sys_name}_{ctag}"] = {
                        "at_dr_0p371_bin26": {
                            "PRE_inclusive_response": round(float(r_inc_rec[26]), 4),
                            "PRE_signal_response": round(float(r_sig_rec[26]), 4),
                            "shift_pp": round(100.0 * float(r_sig_rec[26] - r_inc_rec[26]), 2),
                        },
                        "width_weighted_mean_0p20_to_0p40": {
                            "PRE_inclusive_response": round(float(np.sum(r_inc_rec[wide_020_040] * dr_w[wide_020_040]) / np.sum(dr_w[wide_020_040])), 4),
                            "PRE_signal_response": round(float(np.sum(r_sig_rec[wide_020_040] * dr_w[wide_020_040]) / np.sum(dr_w[wide_020_040])), 4),
                            "shift_pp": round(
                                100.0 * float(
                                    (np.sum((r_sig_rec[wide_020_040] - r_inc_rec[wide_020_040]) * dr_w[wide_020_040]))
                                    / np.sum(dr_w[wide_020_040])
                                ),
                                2,
                            ),
                        },
                    }

                u2_by_iter = {it: bayes_unfold_diag(Ad_dm, T2_dm, dch["s_reco2_counts"], n_iter=it) for it in range(2, 10)}
                u2_py = bayes_unfold_diag(Ad_py, T2_py, dch["s_reco2_counts"], n_iter=5)
                u2_t1d = bayes_unfold_diag(Ad_t1d, T2_t1d, dch["s_reco2_counts"], n_iter=5)
                u2_nosub = bayes_unfold_diag(Ad_dm, T2_dm, dch["raw2_counts"], n_iter=5) if not is_oo else None
                q_mc_reps, cov_mc_folded_fix = run_mc_replicas_and_coupled_refold_cov(
                    Ad_dm, Adv_dm, T2_dm, T2v_dm, dch["s_reco2_counts"], dr_w,
                    n_rep=250, n_iter=5, seed=10000 + 1000 * power + 100 * t_idx + c_data_idx,
                )

                # Store factorial intermediates for n=1, T1p0 using IMMUTABLE inclusive reference for Step 3
                if power == 1 and t_tag == "T1p0" and ctag in ("C0-30", "C50-90", "C-1-100"):
                    dual = evaluate_dual_role_response_isolation(Ad_inc_dm, T2_inc_dm_eff, Ad_dm, T2_dm, dch["s_reco2_counts"], dr_w, n_iter=5)
                    for jb in REPORTED_JBINS:
                        fact_store[f"presub_inc__{sys_name}__{ctag}__J{jb}"] = dual["q_inc_by_jb"][jb]
                        fact_store[f"presub_sig_dm__{sys_name}__{ctag}__J{jb}"] = dual["q_sig_by_jb"][jb]
                        fact_store[f"presub_sig_t1d__{sys_name}__{ctag}__J{jb}"] = normalize_on_win(u2_t1d[jb] / dr_w, None, dr_w)[0]
                        fact_store[f"presub_sig_py__{sys_name}__{ctag}__J{jb}"] = normalize_on_win(u2_py[jb] / dr_w, None, dr_w)[0]

                ref_fixed = compute_refolding(Ad_dm, T2_dm, u2_nom, dU_counts_nom, dch["s_reco2_counts"], dch["cov_pre"], cov_mc_folded_fix)
                _, cov_mc_folded_old = run_mc_replicas_and_coupled_refold_cov(
                    Ad_inc_dm, Adv_inc_dm, T2_inc_dm_eff, T2v_inc_dm, dch["raw2_counts"], dr_w,
                    n_rep=250, n_iter=5, seed=50000 + 1000 * power + 100 * t_idx + c_data_idx,
                )
                u2_old_raw, _, dU_old_raw = compute_unfolded_jacobian_and_cov(
                    Ad_inc_dm, T2_inc_dm_eff, dch["raw2_counts"], dch["cov_raw"], dr_w, n_iter=5, jbins=ANALYSIS_JBINS
                )
                ref_old = compute_refolding(Ad_inc_dm, T2_inc_dm_eff, u2_old_raw, dU_old_raw, dch["raw2_counts"], dch["cov_raw"], cov_mc_folded_old)

                qa_key = f"{sys_name}_{ctag}_n{power}_{t_tag}"
                summary["refolding_qa"][qa_key] = {}

                for jb in ANALYSIS_JBINS:
                    base = f"{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"
                    u_d = u2_nom[jb, :] / dr_w
                    q_nom, cov_q_nom, _ = normalize_on_win(u_d, cov_u_nom[jb], dr_w)
                    q_stat = np.sqrt(np.maximum(0.0, np.diag(cov_q_nom)))

                    q_n4, _, _ = normalize_on_win(u2_by_iter[4][jb, :] / dr_w, None, dr_w)
                    q_n6, _, _ = normalize_on_win(u2_by_iter[6][jb, :] / dr_w, None, dr_w)
                    syst_iter = np.maximum(np.abs(q_n4 - q_nom), np.abs(q_n6 - q_nom))

                    q_py, _, _ = normalize_on_win(u2_py[jb, :] / dr_w, None, dr_w)
                    q_t1d, _, _ = normalize_on_win(u2_t1d[jb, :] / dr_w, None, dr_w)
                    syst_prior = np.maximum(np.abs(q_py - q_nom), np.abs(q_t1d - q_nom))

                    syst_mcstat = np.std(q_mc_reps[jb], axis=0, ddof=1)
                    syst_total = np.sqrt(syst_iter ** 2 + syst_prior ** 2 + syst_mcstat ** 2)

                    npz_out[f"q_fix__{base}"] = q_nom
                    npz_out[f"q_fix_cov__{base}"] = cov_q_nom
                    npz_out[f"q_fix_stat__{base}"] = q_stat
                    npz_out[f"q_fix_syst_iter__{base}"] = syst_iter
                    npz_out[f"q_fix_syst_prior__{base}"] = syst_prior
                    npz_out[f"q_fix_syst_mcstat__{base}"] = syst_mcstat
                    npz_out[f"q_fix_syst__{base}"] = syst_total
                    npz_out[f"q_fix_pythiaPrior__{base}"] = q_py
                    npz_out[f"q_fix_truth1dPrior__{base}"] = q_t1d
                    npz_out[f"refold_ratio_fix__{base}"] = ref_fixed[jb]["ratio_full"]
                    npz_out[f"refold_ratio_old__{base}"] = ref_old[jb]["ratio_full"]

                    for it in range(2, 10):
                        q_it, _, _ = normalize_on_win(u2_by_iter[it][jb, :] / dr_w, None, dr_w)
                        npz_out[f"q_fix_N{it}__{base}"] = q_it

                    if u2_nosub is not None:
                        q_ns, _, _ = normalize_on_win(u2_nosub[jb, :] / dr_w, None, dr_w)
                        npz_out[f"q_fix_pp_nosub__{base}"] = q_ns

                    if jb in REPORTED_JBINS:
                        summary["refolding_qa"][qa_key][f"J{jb}"] = {
                            "fixed_rms_pct": round(ref_fixed[jb]["rms_pct"], 3),
                            "fixed_chi2_ndf": round(ref_fixed[jb]["chi2_ndf"], 3),
                            "fixed_uncalibrated_q_over_nbins": round(ref_fixed[jb]["uncalibrated_data_only_q_over_nbins"], 3),
                            "fixed_coupled_conditional_q_over_rank": round(ref_fixed[jb]["coupled_conditional_q_over_rank"], 3),
                            "fixed_correlated_data_plus_mc_chi2_ndf": round(ref_fixed[jb]["correlated_data_plus_mc_chi2_ndf"], 3),
                            "fixed_effective_ndf": ref_fixed[jb]["effective_ndf"],
                            "old_rms_pct": round(ref_old[jb]["rms_pct"], 3),
                            "old_chi2_ndf": round(ref_old[jb]["chi2_ndf"], 3),
                            "old_coupled_conditional_q_over_rank": round(ref_old[jb]["coupled_conditional_q_over_rank"], 3),
                            "old_correlated_data_plus_mc_chi2_ndf": round(ref_old[jb]["correlated_data_plus_mc_chi2_ndf"], 3),
                            "prior_shift_rms_pct": round(100.0 * float(np.sqrt(np.mean(((q_py[WIN] - q_nom[WIN]) / q_nom[WIN]) ** 2))), 3),
                        }

    # Build 7-step factorial table on n=1, T1p0
    for jb in REPORTED_JBINS:
        o_old = npz_out[f"q_old__OO__C0-30__n1__T1p0__J{jb}"]
        c_old = npz_out[f"q_old__OO__C50-90__n1__T1p0__J{jb}"]
        p_old = npz_out[f"q_old__pp__C-1-100__n1__T1p0__J{jb}"]

        u_p_dm5 = old_npz[f"u_d__pp__C-1-100__n1__T1p0__dataMatched__N5__J{jb}"]
        r_p_raw = old_npz[f"raw_d__pp__C-1-100__n1__T1p0__J{jb}"]
        b_p_mix = old_npz[f"bmix_d__pp__C-1-100__n1__T1p0__J{jb}"]
        ys_p5 = float(np.sum(u_p_dm5 * dr_w) / max(np.sum(r_p_raw * dr_w), 1e-30))
        p_post_sym, _, _ = normalize_on_win(u_p_dm5 - 1.0 * ys_p5 * b_p_mix, None, dr_w)

        def jussi_exact_q(sn, ct):
            ud = old_npz[f"u_d__{sn}__{ct}__n1__T1p0__pythiaPrior__N4__J{jb}"]
            rd = old_npz[f"raw_d__{sn}__{ct}__n1__T1p0__J{jb}"]
            bd = old_npz[f"bmix_d__{sn}__{ct}__n1__T1p0__J{jb}"]
            ys = float(np.sum(ud * dr_w) / max(np.sum(rd * dr_w), 1e-30))
            kv = float(old_sum["run2_k_fits"][f"{sn}_{ct}_n1_T1p0_pythiaPrior"]["k_lin"][str(jb)]) if sn == "OO" else 1.0
            return normalize_on_win(ud - kv * ys * bd, None, dr_w)[0]

        o_jus = jussi_exact_q("OO", "C0-30")
        c_jus = jussi_exact_q("OO", "C50-90")
        p_jus = jussi_exact_q("pp", "C-1-100")

        o_s3 = fact_store[f"presub_inc__OO__C0-30__J{jb}"]
        c_s3 = fact_store[f"presub_inc__OO__C50-90__J{jb}"]
        p_s3 = fact_store[f"presub_inc__pp__C-1-100__J{jb}"]

        o_s4 = fact_store[f"presub_sig_dm__OO__C0-30__J{jb}"]
        c_s4 = fact_store[f"presub_sig_dm__OO__C50-90__J{jb}"]
        p_s4 = fact_store[f"presub_sig_dm__pp__C-1-100__J{jb}"]

        o_s5 = fact_store[f"presub_sig_t1d__OO__C0-30__J{jb}"]
        c_s5 = fact_store[f"presub_sig_t1d__OO__C50-90__J{jb}"]
        p_s5 = fact_store[f"presub_sig_t1d__pp__C-1-100__J{jb}"]

        o_s6 = fact_store[f"presub_sig_py__OO__C0-30__J{jb}"]
        c_s6 = fact_store[f"presub_sig_py__OO__C50-90__J{jb}"]
        p_s6 = fact_store[f"presub_sig_py__pp__C-1-100__J{jb}"]

        summary["factorial_decomposition_T1p0_n1"][f"J{jb}"] = {
            "OO_over_pp_col_mid_wide": {
                "step0_old_post_ppOff_inc_dm": region_means(o_old / p_old),
                "step1_post_ppOn_inc_dm": region_means(o_old / p_post_sym),
                "step2_jussi_post_ppOn_inc_pythia": region_means(o_jus / p_jus),
                "step3_presub_inc_dm": region_means(o_s3 / p_s3),
                "step4_presub_sig_dm_nominal": region_means(o_s4 / p_s4),
                "step5_presub_sig_data1dFit": region_means(o_s5 / p_s5),
                "step6_presub_sig_pythiaPrior": region_means(o_s6 / p_s6),
            },
            "R_CP_col_mid_wide": {
                "step0_old_post_inc_dm": region_means(o_old / c_old),
                "step2_jussi_post_inc_pythia": region_means(o_jus / c_jus),
                "step3_presub_inc_dm": region_means(o_s3 / c_s3),
                "step4_presub_sig_dm_nominal": region_means(o_s4 / c_s4),
                "step5_presub_sig_data1dFit": region_means(o_s5 / c_s5),
                "step6_presub_sig_pythiaPrior": region_means(o_s6 / c_s6),
            },
        }

    print("[fixed-cache] Step 2/3: Running response-marginal Half-A <-> Half-B split closure (n=1)...", flush=True)
    for t_idx, _, t_tag in TRACK_SPECS:
        f_pp_ha = signal_mc_files[("pp", "halfA", 1)]
        f_pp_hb = signal_mc_files[("pp", "halfB", 1)]
        resolve_mc_centrality_tag(f_pp_ha, "pp", "C0", "C0", "SIGNAL_pp_halfA_n1")
        resolve_mc_centrality_tag(f_pp_hb, "pp", "C0", "C0", "SIGNAL_pp_halfB_n1")
        rmode_pp_a = response_modes["SIGNAL_pp_MC_halfA_n1"]
        rmode_pp_b = response_modes["SIGNAL_pp_MC_halfB_n1"]

        Ad_pp_A, v1, T2_pp_A, v2, _ = extract_diag_mc(f_pp_ha, f"C0T{t_idx}")
        Ad_pp_B, v3, T2_pp_B, v4, _ = extract_diag_mc(f_pp_hb, f"C0T{t_idx}")
        Ad_pp_Ap, _, T2_pp_Ap, _ = construct_pure_signal_response(False, rmode_pp_a, Ad_pp_A, v1, T2_pp_A, v2, Ad_pp_A, v1, T2_pp_A, v2)
        Ad_pp_Bp, _, T2_pp_Bp, _ = construct_pure_signal_response(False, rmode_pp_b, Ad_pp_B, v3, T2_pp_B, v4, Ad_pp_B, v3, T2_pp_B, v4)

        for sys_name, ctag, _, _, c_mc_5, c_mc_3 in CHANNELS:
            is_oo = sys_name == "OO"
            f_ha = signal_mc_files[(sys_name, "halfA", 1)]
            f_hb = signal_mc_files[(sys_name, "halfB", 1)]
            c_mc_a = resolve_mc_centrality_tag(f_ha, sys_name, c_mc_5, c_mc_3, f"SIGNAL_{sys_name}_halfA_n1")
            c_mc_b = resolve_mc_centrality_tag(f_hb, sys_name, c_mc_5, c_mc_3, f"SIGNAL_{sys_name}_halfB_n1")
            rmode_ha = response_modes[f"SIGNAL_{sys_name}_MC_halfA_n1"]
            rmode_hb = response_modes[f"SIGNAL_{sys_name}_MC_halfB_n1"]

            Ad_A_raw, va1, T2_A_raw, va2, _ = extract_diag_mc(f_ha, f"{c_mc_a}T{t_idx}")
            Ad_B_raw, vb1, T2_B_raw, vb2, _ = extract_diag_mc(f_hb, f"{c_mc_b}T{t_idx}")
            Ad_Ap, _, T2_Ap, T2v_Ap = construct_pure_signal_response(is_oo, rmode_ha, Ad_A_raw, va1, T2_A_raw, va2, Ad_pp_Ap, v1, T2_pp_Ap, v2)
            Ad_Bp, _, T2_Bp, T2v_Bp = construct_pure_signal_response(is_oo, rmode_hb, Ad_B_raw, vb1, T2_B_raw, vb2, Ad_pp_Bp, v3, T2_pp_Bp, v4)

            obs_A = Ad_Ap.sum(axis=1)
            obs_B = Ad_Bp.sum(axis=1)
            u_AB = bayes_unfold_diag(Ad_Bp, T2_Bp, obs_A, n_iter=5)
            u_BA = bayes_unfold_diag(Ad_Ap, T2_Ap, obs_B, n_iter=5)

            sc_key = f"{sys_name}_{ctag}_{t_tag}"
            summary["split_closure_halfA_halfB_n1"][sc_key] = {
                "closure_definition": "RESPONSE_MARGINAL_SPLIT_CLOSURE (obs_A = sum_jt A_halfA, unfolded with Half-B vs T_halfA; tests migration regularization only)"
            }
            for jb in REPORTED_JBINS:
                q_uAB, _, _ = normalize_on_win(u_AB[jb, :] / dr_w, None, dr_w)
                q_tA, _, _ = normalize_on_win(T2_Ap[jb, :] / dr_w, None, dr_w)
                q_uBA, _, _ = normalize_on_win(u_BA[jb, :] / dr_w, None, dr_w)
                q_tB, _, _ = normalize_on_win(T2_Bp[jb, :] / dr_w, None, dr_w)

                r_AB = q_uAB / np.maximum(q_tA, 1e-30)
                r_BA = q_uBA / np.maximum(q_tB, 1e-30)
                r_sym = 0.5 * (r_AB + r_BA)
                rms_AB = 100.0 * float(np.sqrt(np.mean((r_AB[WIN] - 1.0) ** 2)))
                rms_BA = 100.0 * float(np.sqrt(np.mean((r_BA[WIN] - 1.0) ** 2)))
                rms_quad = float(np.sqrt(0.5 * (rms_AB ** 2 + rms_BA ** 2)))
                tA_rel = np.sqrt(np.maximum(0.0, T2v_Ap[jb, :])) / np.maximum(T2_Ap[jb, :], 1e-30)
                tB_rel = np.sqrt(np.maximum(0.0, T2v_Bp[jb, :])) / np.maximum(T2_Bp[jb, :], 1e-30)
                r_err = 0.5 * np.sqrt(2.0 * (tA_rel ** 2 + tB_rel ** 2))

                base = f"{sys_name}__{ctag}__n1__{t_tag}__J{jb}"
                npz_out[f"split_closure_ratio__{base}"] = r_sym
                npz_out[f"split_closure_AB__{base}"] = r_AB
                npz_out[f"split_closure_BA__{base}"] = r_BA
                npz_out[f"split_closure_err__{base}"] = r_err
                summary["split_closure_halfA_halfB_n1"][sc_key][f"J{jb}_rms_pct"] = round(rms_quad, 3)
                summary["split_closure_halfA_halfB_n1"][sc_key][f"J{jb}_AB_rms_pct"] = round(rms_AB, 3)
                summary["split_closure_halfA_halfB_n1"][sc_key][f"J{jb}_BA_rms_pct"] = round(rms_BA, 3)

    print("[fixed-cache] Step 3/3: Computing physics ratios summary and writing archive...", flush=True)
    for power in (1, 2):
        for _, _, t_tag in TRACK_SPECS:
            rkey = f"n{power}_{t_tag}"
            summary["physics_ratios_summary"][rkey] = {}
            for jb in REPORTED_JBINS:
                o_c0_fix = npz_out[f"q_fix__OO__C0-30__n{power}__{t_tag}__J{jb}"]
                o_c3_fix = npz_out[f"q_fix__OO__C50-90__n{power}__{t_tag}__J{jb}"]
                pp_fix = npz_out[f"q_fix__pp__C-1-100__n{power}__{t_tag}__J{jb}"]

                o_c0_old = npz_out[f"q_old__OO__C0-30__n{power}__{t_tag}__J{jb}"]
                o_c3_old = npz_out[f"q_old__OO__C50-90__n{power}__{t_tag}__J{jb}"]
                pp_old = npz_out[f"q_old__pp__C-1-100__n{power}__{t_tag}__J{jb}"]

                o_c0_unc = npz_out[f"q_uncorr_sub__OO__C0-30__n{power}__{t_tag}__J{jb}"]
                o_c3_unc = npz_out[f"q_uncorr_sub__OO__C50-90__n{power}__{t_tag}__J{jb}"]
                pp_unc = npz_out[f"q_uncorr_sub__pp__C-1-100__n{power}__{t_tag}__J{jb}"]

                def sdiv(a: np.ndarray, b: np.ndarray) -> np.ndarray:
                    return np.divide(a, b, out=np.zeros_like(a), where=b > 0)

                summary["physics_ratios_summary"][rkey][f"J{jb}_{int(JET_EDGES[jb])}_{int(JET_EDGES[jb+1])}"] = {
                    "R_CP_0_30_over_50_90": {
                        "uncorr_col_mid_wide": region_means(sdiv(o_c0_unc, o_c3_unc)),
                        "old_col_mid_wide": region_means(sdiv(o_c0_old, o_c3_old)),
                        "fixed_col_mid_wide": region_means(sdiv(o_c0_fix, o_c3_fix)),
                    },
                    "OO_0_30_over_pp": {
                        "uncorr_col_mid_wide": region_means(sdiv(o_c0_unc, pp_unc)),
                        "old_col_mid_wide": region_means(sdiv(o_c0_old, pp_old)),
                        "fixed_col_mid_wide": region_means(sdiv(o_c0_fix, pp_fix)),
                    },
                    "OO_50_90_over_pp": {
                        "uncorr_col_mid_wide": region_means(sdiv(o_c3_unc, pp_unc)),
                        "old_col_mid_wide": region_means(sdiv(o_c3_old, pp_old)),
                        "fixed_col_mid_wide": region_means(sdiv(o_c3_fix, pp_fix)),
                    },
                }

    npz_path = out_dir / "methodology_fixed_bundle.npz"
    json_path = out_dir / "methodology_fixed_summary.json"
    np.savez_compressed(str(npz_path), **npz_out)
    json_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(
        f"[fixed-cache] Saved {len(npz_out)} arrays -> {npz_path} "
        f"({npz_path.stat().st_size / 1e6:.2f} MB) and {json_path} in {time.time() - t0:.1f}s.",
        flush=True,
    )


if __name__ == "__main__":
    main()
