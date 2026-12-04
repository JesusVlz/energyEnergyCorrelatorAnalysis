#!/usr/bin/env python3
"""Build the verified pre-subtracted signal-extraction Run-3 OO & ppRef 5.36 TeV EEC unfolding cache.

Estimator:
  q_new = N[ U_signal( Raw - B_mix ) ]   (symmetric across OO and ppRef, fixed independent of output values)

Strict Provenance & Contract Enforcement:
  - Inspects JCard/UnfoldingResponseSubeventCut and JCard/SubeventCut in every MC response ROOT file.
  - When native UnfoldingResponseSubeventCut == 0 (or SubeventCut == 0) MC responses are supplied,
    uses their native (A, T, M) histograms directly (response_mode = NATIVE_SUBEVENT0_MC).
  - When existing inclusive SubeventCut == 2 MC responses are supplied (e.g. CERNBox archive
    a6774eb8...), refuses to proceed unless --allow-collinear-anchored-surrogate is explicitly passed,
    and stamps response_mode = COLLINEAR_ANCHORED_SURROGATE_FROM_INCLUSIVE_SUBEVENT2_MC with full
    input SHA-256 manifests.

Comprehensive Audits & Diagnostics:
  1. Full 352-cell (jb=2..10, dr=0..31) signed Raw - B_mix positivity and tail-truncation audit.
  2. Explicit tabulation of unmatched reco fraction F/M and miss fraction (T - sum_r A)/T, plus
     HandleFakes=True vs HandleFakes=False sensitivity.
  3. 7-step factorial isolation separating pp subtraction symmetry, pre- vs post-subtraction,
     signal vs inclusive response, and low-pT truth-prior weighting (dataMatched vs 1D data fit vs pythiaPrior).
  4. Correlated refolding chi2_corr/ndf_eff using V_refold = (P J_U - I) V_obs (P J_U - I)^T + V_MC^refold
     alongside the uncalibrated data-only quadratic form.
  5. Quantitative Cauchy-Schwarz + empirical-rho bound on omitted mixed-cone covariance terms
     V_B^(off-diag) - C_RB - C_RB^T.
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


def resolve_mc_centrality_tag(f_mc, sys_name: str, ctag_5bin: str, ctag_3bin: str) -> str:
    if sys_name != "OO":
        return "C0"
    cedges = read_jcard_vector(f_mc, "CentralityBinEdges")
    if cedges is not None and len(cedges) == 4:
        return ctag_3bin
    return ctag_5bin


def check_mc_signal_response_provenance(f_mc, path_label: str, is_oo: bool, allow_surrogate: bool) -> str:
    """Verify JCard/UnfoldingResponseSubeventCut (or SubeventCut) provenance on MC response."""
    explicit_sub = read_jcard_vector(f_mc, "UnfoldingResponseSubeventCut")
    global_sub = read_jcard_vector(f_mc, "SubeventCut")
    if explicit_sub is not None:
        val = int(round(explicit_sub[0]))
        if val == 0:
            return "NATIVE_SUBEVENT0_MC"
        raise ValueError(
            f"MC response {path_label} has UnfoldingResponseSubeventCut={val} (!= 0); incompatible with PRE signal unfolding."
        )
    if global_sub is None:
        raise ValueError(f"MC response {path_label} lacks both UnfoldingResponseSubeventCut and SubeventCut in JCard.")
    gval = int(round(global_sub[0]))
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


def bayes_unfold_flat(A: np.ndarray, T: np.ndarray, obs: np.ndarray, n_iter: int = 5) -> np.ndarray:
    """Exact 352x352 NumPy mirror of RooUnfoldBayes(niter=n_iter, smoothit=False, handleFakes=False)."""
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


def bayes_unfold_diag(
    Ad: np.ndarray,
    T2: np.ndarray,
    obs2: np.ndarray,
    n_iter: int = 5,
    M2_for_fakes: np.ndarray | None = None,
) -> np.ndarray:
    """Vectorized mirror exploiting exact block-diagonality of A in Delta-r bin b (0..31).

    If M2_for_fakes is supplied (HandleFakes=True), mirrors RooUnfoldBayes fake handling by
    including fakes F = max(0, M2 - sum_jt Ad) in the forward prediction folded = P @ n_hat + F.
    """
    P = np.zeros_like(Ad, dtype=float)
    pos_T = T2 > 0.0
    P[:, pos_T] = Ad[:, pos_T] / T2[None, pos_T]
    eff = P.sum(axis=0)  # (N_JET, N_DR)
    pos_eff = eff > 0.0
    fakes = np.maximum(0.0, M2_for_fakes - Ad.sum(axis=1)) if M2_for_fakes is not None else None

    n_hat = T2.copy()
    for _ in range(n_iter):
        folded = np.einsum("rjb,jb->rb", P, n_hat)
        if fakes is not None:
            folded = folded + fakes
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
    # Enforce >= 20 GeV reco guard (bins 0=[5,10), 1=[10,20) zeroed)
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


def load_data_channel(f_data, c_idx: int, t_idx: int, dr_w: np.ndarray):
    """Preflight and extract raw/mixed-cone densities across ALL active reco bins jb=2..10 (20-5020 GeV)."""
    raw2_d = np.zeros((N_JET, N_DR), dtype=float)
    raw2_v_d = np.zeros((N_JET, N_DR), dtype=float)
    bmix2_d = np.zeros((N_JET, N_DR), dtype=float)
    bmix2_v_d = np.zeros((N_JET, N_DR), dtype=float)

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
        if has_m22:
            m22 = f_data[k_m22]
            bmix2_d[jb, :] = 0.5 * (jm1.values() + jm2.values()) + 0.5 * (m11.values() + m22.values()) - m12.values()
            bmix2_v_d[jb, :] = 0.25 * (jm1.variances() + jm2.variances() + m11.variances() + m22.variances()) + m12.variances()
        else:
            bmix2_d[jb, :] = 0.5 * (jm1.values() + jm2.values()) + m11.values() - m12.values()
            bmix2_v_d[jb, :] = 0.25 * (jm1.variances() + jm2.variances()) + m11.variances() + m12.variances()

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

    # Detailed signed-cell audit across physical domain vs outer/overflow tail
    neg_20_300_in_cone = int(np.sum(signed_s_reco2_counts[2:9, :27] < -1e-15))
    if neg_20_300_in_cone > 0:
        raise RuntimeError(f"Detected {neg_20_300_in_cone} negative pre-subtracted cells inside physical 20-300 GeV, deltaR<=0.4 cone!")
    neg_20_300_outer_dr = int(np.sum(signed_s_reco2_counts[2:9, 27:] < -1e-15))
    neg_300_5020_tail = int(np.sum(signed_s_reco2_counts[9:, :] < -1e-15))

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
        "signed_s_reco2_d": signed_s_reco2_d,
        "signed_s_reco2_counts": signed_s_reco2_counts,
        "s_reco2_d": np.maximum(0.0, signed_s_reco2_d),
        "s_reco2_counts": s_reco2_counts,
        "s_reco2_counts_zero_hi_tail": s_reco2_counts_zero_hi_tail,
        "raw2_counts": raw2_counts,
        "cov_raw": cov_raw,
        "cov_pre": cov_pre,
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
) -> dict[str, dict[str, float]]:
    """Bound the impact of omitted off-diagonal V_B and signal-background cross-covariance C_RB
    in V_{R-B} = V_R + V_B - C_RB - C_RB^T on the normalized unfolded uncertainty sigma(q).
    """
    bmix_var_flat = (bmix2_v_d * (dr_w[None, :] ** 2)).reshape(N_FLAT)
    bmix_var_flat[:2 * N_DR] = 0.0
    sig_r = np.sqrt(np.maximum(0.0, np.diag(cov_raw)))
    sig_b = np.sqrt(np.maximum(0.0, bmix_var_flat))

    # Empirical within-jet correlation matrix rho_R extracted from cov_raw
    denom = np.outer(sig_r, sig_r)
    rho_R = np.where(denom > 0.0, cov_raw / np.maximum(denom, 1e-30), 0.0)
    np.fill_diagonal(rho_R, 1.0)

    # Model structured V_B with the same off-diagonal angular correlation pattern as Raw:
    V_B_corr = rho_R * np.outer(sig_b, sig_b)
    # Cauchy-Schwarz cross-term envelope for rho_RB in {-0.35, 0.0, +0.35}
    C_RB_unit = rho_R * np.outer(sig_r, sig_b)

    cov_nom = cov_raw + np.diag(bmix_var_flat)
    cov_hi = cov_raw + V_B_corr + 0.35 * (C_RB_unit + C_RB_unit.T)  # anti-correlated R,B inflates V_{R-B}
    cov_lo = cov_raw + V_B_corr - 0.35 * (C_RB_unit + C_RB_unit.T)  # positively correlated R,B reduces V_{R-B}
    # Project cov_lo onto PSD cone
    vals, vecs = np.linalg.eigh(0.5 * (cov_lo + cov_lo.T))
    cov_lo = (vecs * np.maximum(vals, 0.0)) @ vecs.T

    u2, cov_u_nom, _ = compute_unfolded_jacobian_and_cov(Ad, T2, obs2, cov_nom, dr_w, n_iter=n_iter, jbins=REPORTED_JBINS)
    _, cov_u_hi, _ = compute_unfolded_jacobian_and_cov(Ad, T2, obs2, cov_hi, dr_w, n_iter=n_iter, jbins=REPORTED_JBINS)
    _, cov_u_lo, _ = compute_unfolded_jacobian_and_cov(Ad, T2, obs2, cov_lo, dr_w, n_iter=n_iter, jbins=REPORTED_JBINS)

    out = {}
    for jb in REPORTED_JBINS:
        u_d = u2[jb] / dr_w
        _, cq_nom, _ = normalize_on_win(u_d, cov_u_nom[jb], dr_w)
        _, cq_hi, _ = normalize_on_win(u_d, cov_u_hi[jb], dr_w)
        _, cq_lo, _ = normalize_on_win(u_d, cov_u_lo[jb], dr_w)
        sn = np.sqrt(np.maximum(np.diag(cq_nom)[WIN], 1e-30))
        sh = np.sqrt(np.maximum(np.diag(cq_hi)[WIN], 0.0))
        sl = np.sqrt(np.maximum(np.diag(cq_lo)[WIN], 0.0))
        out[f"J{jb}"] = {
            "median_sigma_ratio_hi_rho_minus0p35": round(float(np.median(sh / sn)), 4),
            "median_sigma_ratio_lo_rho_plus0p35": round(float(np.median(sl / sn)), 4),
            "max_sigma_inflation_pct": round(float(100.0 * np.max(sh / sn - 1.0)), 2),
        }
    return out


def run_mc_replicas(
    Ad: np.ndarray,
    Adv: np.ndarray,
    T2: np.ndarray,
    T2v: np.ndarray,
    obs2: np.ndarray,
    dr_w: np.ndarray,
    n_rep: int = 200,
    n_iter: int = 5,
    seed: int = 20261203,
) -> dict[int, np.ndarray]:
    """Generate n_rep Gaussian MC statistical replicas of (Ad, Miss) -> normalized unfolded spectra."""
    rng = np.random.default_rng(seed)
    sig_A = np.sqrt(np.maximum(0.0, Adv))
    miss0 = np.maximum(0.0, T2 - Ad.sum(axis=0))
    miss_v = np.maximum(0.0, T2v - Adv.sum(axis=0))
    sig_miss = np.sqrt(miss_v)

    w_win = np.zeros_like(dr_w)
    w_win[WIN] = dr_w[WIN]

    q_reps = {jb: np.zeros((n_rep, N_DR), dtype=float) for jb in ANALYSIS_JBINS}
    for r in range(n_rep):
        Ad_r = np.maximum(0.0, Ad + sig_A * rng.standard_normal(Ad.shape))
        Ad_r[:2, :, :] = 0.0
        miss_r = np.maximum(0.0, miss0 + sig_miss * rng.standard_normal(miss0.shape))
        T2_r = Ad_r.sum(axis=0) + miss_r
        u2_r = bayes_unfold_diag(Ad_r, T2_r, obs2, n_iter=n_iter)
        for jb in ANALYSIS_JBINS:
            u_d = u2_r[jb, :] / dr_w
            area = float(np.sum(u_d * w_win))
            q_reps[jb][r, :] = u_d / max(area, 1e-30)
    return q_reps


def compute_refolding(
    Ad: np.ndarray,
    Adv: np.ndarray,
    T2: np.ndarray,
    T2v: np.ndarray,
    u2: np.ndarray,
    dU_counts: np.ndarray | None,
    obs2: np.ndarray,
    cov_obs: np.ndarray,
):
    """Refold u2 through P = Ad / T2 and compute BOTH:
      1) Per-jet-bin fractional RMS residual (%) and uncalibrated data-only quadratic form Q_data/23.
      2) Correlated residual chi2_corr/ndf_eff accounting for V_res = (P J_U - I) V_obs (P J_U - I)^T + V_MC^refold.
    """
    P = np.zeros_like(Ad, dtype=float)
    pos_T = T2 > 0.0
    P[:, pos_T] = Ad[:, pos_T] / T2[None, pos_T]
    folded2 = np.einsum("rjb,jb->rb", P, u2)

    # First-order MC statistical variance on folded2[jr, b] = sum_jt (Ad[jr,jt,b]/T2[jt,b]) u2[jt,b]
    # Note T2 = sum_r Ad + Miss => Var(p_rj) approx p_rj(1 - p_rj) * Adv_rj / Ad_rj^2 + ...
    var_mc_folded = np.zeros((N_JET, N_DR), dtype=float)
    for jr in range(2, N_JET):
        for jt in range(N_JET):
            mask = T2[jt, :] > 0.0
            if not np.any(mask):
                continue
            p = np.where(mask, Ad[jr, jt, :] / np.maximum(T2[jt, :], 1e-30), 0.0)
            v_other = np.maximum(0.0, T2v[jt, :] - Adv[jr, jt, :])
            var_p = np.where(
                mask,
                ((1.0 - p) ** 2 * Adv[jr, jt, :] + (p ** 2) * v_other) / np.maximum(T2[jt, :] ** 2, 1e-30),
                0.0,
            )
            var_mc_folded[jr, :] += var_p * (u2[jt, :] ** 2)

    # Build full 352x352 (P J_U - I) operator if dU_counts is provided
    V_res_full = None
    if dU_counts is not None:
        PJ = np.einsum("rkb,kjb->rjb", P, dU_counts)  # d(folded[jr,b]) / d(obs[jj,b])
        M_op = np.zeros((N_FLAT, N_FLAT), dtype=float)
        for b in range(N_DR):
            for jr in range(2, N_JET):
                for jj in range(2, N_JET):
                    M_op[jr * N_DR + b, jj * N_DR + b] = PJ[jr, jj, b] - (1.0 if jr == jj else 0.0)
        V_res_full = M_op @ cov_obs @ M_op.T + np.diag(var_mc_folded.reshape(N_FLAT))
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
            "chi2_ndf": q_naive,  # retained key for backward compatibility with Fig4
            "uncalibrated_data_only_q_over_nbins": q_naive,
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


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=Path, default=DEFAULT_REPO, help="Workspace root containing projected/ inputs")
    p.add_argument(
        "--allow-collinear-anchored-surrogate",
        action="store_true",
        help="Explicitly permit constructing the collinear-anchored signal-response surrogate when MC files have SubeventCut=2",
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()
    t0 = time.time()
    repo = args.repo.resolve()
    data_dir = repo / "projected" / "DATA"
    mc_dir = repo / "projected" / "MC_responses"
    old_unf_dir = repo / "projected" / "unfolded_DATA"
    out_dir = repo / "projected" / "unfolded_DATA_methodology_fixed"
    out_dir.mkdir(parents=True, exist_ok=True)

    old_npz = np.load(str(old_unf_dir / "lowpt_data_unfolding_bundle.npz"))
    old_sum = json.loads((old_unf_dir / "lowpt_data_summary.json").read_text())
    dr_edges = old_npz["dr_edges"].copy()
    dr_w = np.diff(dr_edges)

    manifest_paths = {
        "OO_DATA_n1": data_dir / "OO_lowpt_DATA_n1_projected.root",
        "OO_DATA_n2": data_dir / "OO_lowpt_DATA_n2_projected.root",
        "pp_DATA_n1": data_dir / "ppZB_lowpt_DATA_n1_projected.root",
        "pp_DATA_n2": data_dir / "ppZB_lowpt_DATA_n2_projected.root",
        "MC_1D_resp": mc_dir / "MC_1Dresponse_and_inclusiveJet_projections.root",
    }
    for sys_name in ("OO", "pp"):
        for prior in ("dataMatched", "pythiaPrior"):
            for pwr in (1, 2):
                manifest_paths[f"{sys_name}_MC_{prior}_n{pwr}"] = mc_dir / f"{sys_name}_lowpt_wgen_{prior}_n{pwr}.root"
        for half in ("halfA", "halfB"):
            manifest_paths[f"{sys_name}_MC_{half}_n1"] = mc_dir / f"{sys_name}_lowpt_wgen_dataMatched_{half}_n1.root"

    input_manifest = {k: {"path": str(p.relative_to(repo)), "sha256": sha256_file(p)} for k, p in manifest_paths.items()}

    data_files = {
        ("OO", 1): uproot.open(str(manifest_paths["OO_DATA_n1"])),
        ("OO", 2): uproot.open(str(manifest_paths["OO_DATA_n2"])),
        ("pp", 1): uproot.open(str(manifest_paths["pp_DATA_n1"])),
        ("pp", 2): uproot.open(str(manifest_paths["pp_DATA_n2"])),
    }
    mc_files = {}
    response_modes = {}
    for sys_name in ("OO", "pp"):
        is_oo = sys_name == "OO"
        for prior in ("dataMatched", "pythiaPrior"):
            for pwr in (1, 2):
                key = f"{sys_name}_MC_{prior}_n{pwr}"
                mc_files[(sys_name, prior, pwr)] = uproot.open(str(manifest_paths[key]))
                response_modes[key] = check_mc_signal_response_provenance(
                    mc_files[(sys_name, prior, pwr)], manifest_paths[key].name, is_oo, args.allow_collinear_anchored_surrogate
                )
        for half in ("halfA", "halfB"):
            key = f"{sys_name}_MC_{half}_n1"
            mc_files[(sys_name, half, 1)] = uproot.open(str(manifest_paths[key]))
            response_modes[key] = check_mc_signal_response_provenance(
                mc_files[(sys_name, half, 1)], manifest_paths[key].name, is_oo, args.allow_collinear_anchored_surrogate
            )
    f_1d = uproot.open(str(manifest_paths["MC_1D_resp"]))

    overall_oo_mode = response_modes["OO_MC_dataMatched_n1"]
    pipeline_id = (
        "PRE_UNFOLDING_MIXED_CONE_NATIVE_SUBEVENT0_V2"
        if overall_oo_mode == "NATIVE_SUBEVENT0_MC"
        else "PRE_UNFOLDING_MIXED_CONE_SIGNAL_SURROGATE_V2"
    )

    # Precompute 1D data-driven truth-prior reweighting factors relative to pythiaPrior across [20, 300) GeV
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
        "parity_checks": {},
        "positivity_and_truncation_audit": {
            "negative_cells_20_300GeV_in_cone": 0,
            "negative_cells_20_300GeV_outer_dr": 0,
            "negative_cells_300_5020GeV_tail": 0,
            "max_rel_effect_clip_vs_signed_on_WIN_pct": 0.0,
            "max_rel_effect_sub_vs_raw_300_5020_on_WIN_pct": 0.0,
            "max_rel_effect_zeroing_entire_300_5020_signal_pct": 0.0,
        },
        "mc_fake_and_miss_fractions_T2p0_n1": {},
        "handle_fakes_sensitivity_T2p0_n1": {},
        "covariance_approximation_bounds_T2p0_n1": {},
        "factorial_decomposition_T1p0_n1": {},
        "refolding_qa": {},
        "split_closure_halfA_halfB_n1": {},
        "physics_ratios_summary": {},
    }

    parity_checked = False
    fact_store: dict[str, np.ndarray] = {}

    print(f"[fixed-cache] Running {pipeline_id} ({overall_oo_mode})...", flush=True)
    pp_mc_cache: dict[tuple[str, int, int], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
    for prior in ("dataMatched", "pythiaPrior"):
        for power in (1, 2):
            for t_idx, _, _ in TRACK_SPECS:
                pp_mc_cache[(prior, power, t_idx)] = extract_diag_mc(mc_files[("pp", prior, power)], f"C0T{t_idx}")

    for sys_name, ctag, clbl, c_data_idx, c_mc_5, c_mc_3 in CHANNELS:
        is_oo = sys_name == "OO"
        for power in (1, 2):
            f_data = data_files[(sys_name, power)]
            f_mc_dm = mc_files[(sys_name, "dataMatched", power)]
            f_mc_py = mc_files[(sys_name, "pythiaPrior", power)]
            c_mc_tag_dm = resolve_mc_centrality_tag(f_mc_dm, sys_name, c_mc_5, c_mc_3)
            c_mc_tag_py = resolve_mc_centrality_tag(f_mc_py, sys_name, c_mc_5, c_mc_3)
            resp_mode = response_modes[f"{sys_name}_MC_dataMatched_n{power}"]

            for t_idx, t_pt, t_tag in TRACK_SPECS:
                dch = load_data_channel(f_data, c_data_idx, t_idx, dr_w)
                summary["positivity_and_truncation_audit"]["negative_cells_20_300GeV_in_cone"] += dch["neg_20_300_in_cone"]
                summary["positivity_and_truncation_audit"]["negative_cells_20_300GeV_outer_dr"] += dch["neg_20_300_outer_dr"]
                summary["positivity_and_truncation_audit"]["negative_cells_300_5020GeV_tail"] += dch["neg_300_5020_tail"]

                if not parity_checked and is_oo and ctag == "C0-30" and power == 1 and t_tag == "T2p0":
                    raw_diff = float(np.max(np.abs(dch["raw2_d"][4, WIN] - old_npz["raw_d__OO__C0-30__n1__T2p0__J4"][WIN]) / old_npz["raw_d__OO__C0-30__n1__T2p0__J4"][WIN]))
                    bm_diff = float(np.max(np.abs(dch["bmix2_d"][4, WIN] - old_npz["bmix_d__OO__C0-30__n1__T2p0__J4"][WIN]) / old_npz["bmix_d__OO__C0-30__n1__T2p0__J4"][WIN]))
                    A_old_ref = old_npz["mc_A__OO__C0-30__n1__T2p0__dataMatched"]
                    T_old_ref = old_npz["mc_T__OO__C0-30__n1__T2p0__dataMatched"]
                    obs_old_ref = old_npz["obs_counts__OO__C0-30__n1__T2p0"]
                    u_flat_chk = bayes_unfold_flat(A_old_ref, T_old_ref, obs_old_ref, n_iter=5)
                    Ad_chk, _, T2_chk, _, _ = extract_diag_mc(f_mc_dm, f"{c_mc_tag_dm}T3")
                    u_diag_chk = bayes_unfold_diag(Ad_chk, T2_chk, obs_old_ref.reshape(N_JET, N_DR), n_iter=5).reshape(N_FLAT)
                    diag_vs_flat = float(np.max(np.abs(u_diag_chk - u_flat_chk) / np.maximum(u_flat_chk, 1e-30)))

                    _, cov_chk, _ = compute_unfolded_jacobian_and_cov(
                        Ad_chk, T2_chk, obs_old_ref.reshape(N_JET, N_DR), dch["cov_raw"], dr_w, n_iter=5, jbins=[4]
                    )
                    cov_ref = old_npz["u_cov__OO__C0-30__n1__T2p0__dataMatched__N5__J4"]
                    cov_rel_diff = float(np.max(
                        np.abs(np.sqrt(np.diag(cov_chk[4])[WIN]) - np.sqrt(np.diag(cov_ref)[WIN]))
                        / np.sqrt(np.diag(cov_ref)[WIN])
                    ))
                    summary["parity_checks"] = {
                        "raw_density_rel_diff_vs_old_cache": raw_diff,
                        "bmix_density_rel_diff_vs_old_cache": bm_diff,
                        "diag_unfold_vs_352x352_rel_diff": diag_vs_flat,
                        "jacobian_cov_vs_RooUnfold_Eunfold_rel_diff": cov_rel_diff,
                    }
                    if raw_diff > 1e-12 or bm_diff > 1e-12 or diag_vs_flat > 1e-12 or cov_rel_diff > 1e-5:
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

                Ad_dm_raw, Adv_dm_raw, T2_dm_raw, T2v_dm_raw, M2_dm_raw = extract_diag_mc(f_mc_dm, f"{c_mc_tag_dm}T{t_idx}")
                Ad_py_raw, Adv_py_raw, T2_py_raw, T2v_py_raw, M2_py_raw = extract_diag_mc(f_mc_py, f"{c_mc_tag_py}T{t_idx}")
                Ad_pp_dm, Adv_pp_dm, T2_pp_dm, T2v_pp_dm, _ = pp_mc_cache[("dataMatched", power, t_idx)]
                Ad_pp_py, Adv_pp_py, T2_pp_py, T2v_pp_py, _ = pp_mc_cache[("pythiaPrior", power, t_idx)]

                Ad_dm, Adv_dm, T2_dm, T2v_dm = construct_pure_signal_response(
                    is_oo, resp_mode, Ad_dm_raw, Adv_dm_raw, T2_dm_raw, T2v_dm_raw, Ad_pp_dm, Adv_pp_dm, T2_pp_dm, T2v_pp_dm
                )
                Ad_py, Adv_py, T2_py, T2v_py = construct_pure_signal_response(
                    is_oo, resp_mode, Ad_py_raw, Adv_py_raw, T2_py_raw, T2v_py_raw, Ad_pp_py, Adv_pp_py, T2_pp_py, T2v_pp_py
                )
                Ad_t1d, Adv_t1d, T2_t1d, T2v_t1d = reweight_response_truth_prior(
                    Ad_py, Adv_py, T2_py, T2v_py, truth_1d_weights[(sys_name, ctag)]
                )

                u2_nom, cov_u_nom, dU_counts_nom = compute_unfolded_jacobian_and_cov(
                    Ad_dm, T2_dm, dch["s_reco2_counts"], dch["cov_pre"], dr_w, n_iter=5, jbins=ANALYSIS_JBINS
                )

                # Quantify (a) max(0, Raw-B) vs signed Raw-B, (b) subtracting vs leaving Raw in 300-5020 GeV, and (c) total 300-5020 GeV feed-down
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

                # Tabulate F/M, Miss/T, HandleFakes sensitivity, and covariance bounds on benchmark T2p0 n=1
                if power == 1 and t_tag == "T2p0":
                    summary["mc_fake_and_miss_fractions_T2p0_n1"][f"{sys_name}_{ctag}"] = {
                        "inclusive_Subevent2_input": tabulate_fake_and_miss_fractions(Ad_dm_raw, T2_dm_raw, M2_dm_raw, dr_w),
                        "signal_response_used": tabulate_fake_and_miss_fractions(
                            Ad_dm, T2_dm, M2_dm_raw if resp_mode != "COLLINEAR_ANCHORED_SURROGATE_FROM_INCLUSIVE_SUBEVENT2_MC" else None, dr_w
                        ),
                    }
                    if not is_oo or resp_mode == "NATIVE_SUBEVENT0_MC":
                        u2_hf_true = bayes_unfold_diag(Ad_dm, T2_dm, dch["s_reco2_counts"], n_iter=5, M2_for_fakes=M2_dm_raw)
                        hf_rec = {}
                        for jb in REPORTED_JBINS:
                            qa, _, _ = normalize_on_win(u2_nom[jb] / dr_w, None, dr_w)
                            qb, _, _ = normalize_on_win(u2_hf_true[jb] / dr_w, None, dr_w)
                            hf_rec[f"J{jb}_rms_pct"] = round(100.0 * float(np.sqrt(np.mean(((qb[WIN] - qa[WIN]) / qa[WIN]) ** 2))), 4)
                        summary["handle_fakes_sensitivity_T2p0_n1"][f"{sys_name}_{ctag}"] = hf_rec
                    summary["covariance_approximation_bounds_T2p0_n1"][f"{sys_name}_{ctag}"] = bound_omitted_mixed_cone_covariance(
                        Ad_dm, T2_dm, dch["s_reco2_counts"], dch["cov_raw"], dch["bmix2_v_d"], dr_w, n_iter=5
                    )

                u2_by_iter = {it: bayes_unfold_diag(Ad_dm, T2_dm, dch["s_reco2_counts"], n_iter=it) for it in range(2, 10)}
                u2_py = bayes_unfold_diag(Ad_py, T2_py, dch["s_reco2_counts"], n_iter=5)
                u2_t1d = bayes_unfold_diag(Ad_t1d, T2_t1d, dch["s_reco2_counts"], n_iter=5)
                u2_nosub = bayes_unfold_diag(Ad_dm, T2_dm, dch["raw2_counts"], n_iter=5) if not is_oo else None
                q_mc_reps = run_mc_replicas(
                    Ad_dm, Adv_dm, T2_dm, T2v_dm, dch["s_reco2_counts"], dr_w,
                    n_rep=200, n_iter=5, seed=10000 + 1000 * power + 100 * t_idx + c_data_idx,
                )

                # Store factorial intermediates for n=1, T1p0
                if power == 1 and t_tag == "T1p0" and ctag in ("C0-30", "C50-90", "C-1-100"):
                    u2_presub_inc = bayes_unfold_diag(Ad_dm_raw, T2_dm_raw, dch["s_reco2_counts"], n_iter=5)
                    for jb in REPORTED_JBINS:
                        fact_store[f"presub_inc__{sys_name}__{ctag}__J{jb}"] = normalize_on_win(u2_presub_inc[jb] / dr_w, None, dr_w)[0]
                        fact_store[f"presub_sig_dm__{sys_name}__{ctag}__J{jb}"] = normalize_on_win(u2_nom[jb] / dr_w, None, dr_w)[0]
                        fact_store[f"presub_sig_t1d__{sys_name}__{ctag}__J{jb}"] = normalize_on_win(u2_t1d[jb] / dr_w, None, dr_w)[0]
                        fact_store[f"presub_sig_py__{sys_name}__{ctag}__J{jb}"] = normalize_on_win(u2_py[jb] / dr_w, None, dr_w)[0]

                ref_fixed = compute_refolding(Ad_dm, Adv_dm, T2_dm, T2v_dm, u2_nom, dU_counts_nom, dch["s_reco2_counts"], dch["cov_pre"])
                u2_old_raw, _, dU_old_raw = compute_unfolded_jacobian_and_cov(
                    Ad_dm_raw, T2_dm_raw, dch["raw2_counts"], dch["cov_raw"], dr_w, n_iter=5, jbins=ANALYSIS_JBINS
                )
                ref_old = compute_refolding(Ad_dm_raw, Adv_dm_raw, T2_dm_raw, T2v_dm_raw, u2_old_raw, dU_old_raw, dch["raw2_counts"], dch["cov_raw"])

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
                            "fixed_correlated_data_plus_mc_chi2_ndf": round(ref_fixed[jb]["correlated_data_plus_mc_chi2_ndf"], 3),
                            "fixed_effective_ndf": ref_fixed[jb]["effective_ndf"],
                            "old_rms_pct": round(ref_old[jb]["rms_pct"], 3),
                            "old_chi2_ndf": round(ref_old[jb]["chi2_ndf"], 3),
                            "old_correlated_data_plus_mc_chi2_ndf": round(ref_old[jb]["correlated_data_plus_mc_chi2_ndf"], 3),
                            "prior_shift_rms_pct": round(100.0 * float(np.sqrt(np.mean(((q_py[WIN] - q_nom[WIN]) / q_nom[WIN]) ** 2))), 3),
                        }

    # Build 7-step factorial table on n=1, T1p0
    for jb in REPORTED_JBINS:
        o_old = npz_out[f"q_old__OO__C0-30__n1__T1p0__J{jb}"]
        c_old = npz_out[f"q_old__OO__C50-90__n1__T1p0__J{jb}"]
        p_old = npz_out[f"q_old__pp__C-1-100__n1__T1p0__J{jb}"]

        # Step 1: Post-Sub with symmetric pp subtraction ON (dataMatched, N=5)
        u_p_dm5 = old_npz[f"u_d__pp__C-1-100__n1__T1p0__dataMatched__N5__J{jb}"]
        r_p_raw = old_npz[f"raw_d__pp__C-1-100__n1__T1p0__J{jb}"]
        b_p_mix = old_npz[f"bmix_d__pp__C-1-100__n1__T1p0__J{jb}"]
        ys_p5 = float(np.sum(u_p_dm5 * dr_w) / max(np.sum(r_p_raw * dr_w), 1e-30))
        p_post_sym, _, _ = normalize_on_win(u_p_dm5 - 1.0 * ys_p5 * b_p_mix, None, dr_w)

        # Step 2: Jussi exact (pythiaPrior, N=4, symmetric pp sub ON, k_lin)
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
        Ad_pp_A, v1, T2_pp_A, v2, _ = extract_diag_mc(mc_files[("pp", "halfA", 1)], f"C0T{t_idx}")
        Ad_pp_B, v3, T2_pp_B, v4, _ = extract_diag_mc(mc_files[("pp", "halfB", 1)], f"C0T{t_idx}")
        Ad_pp_Ap, _, T2_pp_Ap, _ = construct_pure_signal_response(False, "NATIVE_VACUUM_PP_MC", Ad_pp_A, v1, T2_pp_A, v2, Ad_pp_A, v1, T2_pp_A, v2)
        Ad_pp_Bp, _, T2_pp_Bp, _ = construct_pure_signal_response(False, "NATIVE_VACUUM_PP_MC", Ad_pp_B, v3, T2_pp_B, v4, Ad_pp_B, v3, T2_pp_B, v4)

        for sys_name, ctag, _, _, c_mc_5, c_mc_3 in CHANNELS:
            is_oo = sys_name == "OO"
            f_ha = mc_files[(sys_name, "halfA", 1)]
            f_hb = mc_files[(sys_name, "halfB", 1)]
            c_mc_a = resolve_mc_centrality_tag(f_ha, sys_name, c_mc_5, c_mc_3)
            c_mc_b = resolve_mc_centrality_tag(f_hb, sys_name, c_mc_5, c_mc_3)
            rmode_h = response_modes[f"{sys_name}_MC_halfA_n1"]

            Ad_A_raw, va1, T2_A_raw, va2, _ = extract_diag_mc(f_ha, f"{c_mc_a}T{t_idx}")
            Ad_B_raw, vb1, T2_B_raw, vb2, _ = extract_diag_mc(f_hb, f"{c_mc_b}T{t_idx}")
            Ad_Ap, _, T2_Ap, T2v_Ap = construct_pure_signal_response(is_oo, rmode_h, Ad_A_raw, va1, T2_A_raw, va2, Ad_pp_Ap, v1, T2_pp_Ap, v2)
            Ad_Bp, _, T2_Bp, T2v_Bp = construct_pure_signal_response(is_oo, rmode_h, Ad_B_raw, vb1, T2_B_raw, vb2, Ad_pp_Bp, v3, T2_pp_Bp, v4)

            obs_A = Ad_Ap.sum(axis=1)
            obs_B = Ad_Bp.sum(axis=1)
            u_AB = bayes_unfold_diag(Ad_Bp, T2_Bp, obs_A, n_iter=5)
            u_BA = bayes_unfold_diag(Ad_Ap, T2_Ap, obs_B, n_iter=5)

            sc_key = f"{sys_name}_{ctag}_{t_tag}"
            summary["split_closure_halfA_halfB_n1"][sc_key] = {
                "closure_definition": "RESPONSE_MARGINAL_SPLIT_CLOSURE (obs_A = sum_jt A_halfA, unfolded with Half-B vs T_halfA; see makeMethodSuperiorityProof.py for full signal+B_mix chain closure)"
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
