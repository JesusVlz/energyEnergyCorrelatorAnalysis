#!/usr/bin/env python3
"""Build the Run-3 OO & ppRef (5.36 TeV, |eta_jet| < 1.6) Final Physics Sign-Off Cache
strictly aligned with the canonical PbPb/pp systematic uncertainty definitions in
AN-2023/081 v13 (SystematicUncertaintyOrganizer.{h,cxx} and estimateSystematicUncertainties{,ForPp}.C)
and using ONLY jetEnergyCorrections/L2Relative_AK4PF_OO_V1.txt for OO JEC.

Canonical AN-2023/081 v13 / AN-26-XXX Run-3 PRE-Mode Systematic Uncertainty Sources:
  Correlated in Delta r (kCorrelatedInDeltaR — drawn as shaded band & rank-1 covariance nuisances):
    1. jetEnergyResolution     (Sec. 9.1.1: centrality-independent JER SF up/down on 2D response)
    2. jetEnergyCorrection     (Sec. 9.1.2: Run-3 L2Rel + L2Res JES envelope split into two orthogonal components:
                                (i) shared baseline ppRef ak4PF JES varied coherently in OO & pp and across centralities,
                                (ii) OO-specific akCs4PF CS-UE + flavor JES varied in OO only for OO/pp and coherently in R_CP)
    3. unfoldingTruth          (Sec. 9.1.3: 1D jet-pT prior w_gen->raw varied coherently in OO & pp to cancel common
                                5.36 TeV PYTHIA8 vacuum slope, plus in-jet Delta-r shape prior reweighting check <0.2%)
    4. unfoldingIterations     (Sec. 9.1.5: Bayesian unfolding N_iter +- 1 vs nominal N_iter = 5)
    5. centralityShift         (Sec. 9.1.1: centrality-dependent JER / +-2% simulation centrality shift on 2D response; HI only)
    6. backgroundSubtraction   (Sec. 9.5: anchored to 5-term Mixed-Cone estimator via embedded-MC |B_mix - B_true| closure
                                envelope + data No-PU vs With-PU donor-pool & (v_z, hiBin) matching-tolerance variations;
                                kCorrelatedInDeltaR with signed rank-1 covariance capturing wide-Delta-r pedestal correlation
                                and unit-normalization small-Delta-r anti-correlation)

  Uncorrelated in Delta r (kUncorrelatedInDeltaR — drawn as open boxes & diagonal covariance variance):
    7. trackSelection          (Sec. 9.3: Loose and Tight track selections with corresponding efficiency tables)
    8. trackPairEfficiency     (Sec. 9.4: 2x single-track efficiency variation on close-pair inefficiency |1 - eff|)
    9. monteCarloStatistics    (Sec. 9.1.6: standard deviation across 50 Gaussian randomizations of response + miss)

  Explicitly Excluded / Disabled in Run-3 PRE Mode (fIsRelevant == false / kSkipped):
    - signalToBackgroundRatio  (Sec. 9.5 & 7.5.9: fIsRelevant[1][kSignalToBackgroundRatio] = false in PRE mode;
                                pre-unfolding mixed-cone subtraction eliminates the Run-2 post-unfolding K(pT^jet)
                                adjustment and its associated systematic)
    - trackEfficiency          (Sec. 9.2: uniform single-track efficiency scale cancels identically in unit-area normalization)
    - monteCarloNonClosure     (Sec. 9.6: bidirectional 160-toy full-chain event-mixing + 2D Subevent=0 closure demonstrates
                                max single-direction |bias| <= 0.52 pp at 40-60 GeV / <= 0.91 pp across 30-200 GeV and
                                bidirectional residual <= 0.48% (< 0.5%) across 30-200 GeV, fully covered by MC stats +
                                mixed-cone background closure without double-counting)
"""
from __future__ import annotations

import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import sys
import tempfile
import time

import numpy as np
from scipy.special import ndtr
import uproot

LOCAL_CODE_ROOT = Path(__file__).resolve().parents[1]
EOS_DEFAULT_REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")


def resolve_repo_root() -> Path:
    env_repo = os.environ.get("EEC_REPO_DIR")
    if env_repo:
        return Path(env_repo).resolve()
    if (LOCAL_CODE_ROOT / "projected").is_dir() or not EOS_DEFAULT_REPO.is_dir():
        return LOCAL_CODE_ROOT
    return EOS_DEFAULT_REPO


REPO = resolve_repo_root()
PR7_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws")
OUT_DIR = REPO / "projected" / "final_signoff_eta1p6"
OO_JEC_L2REL_PATH = (
    LOCAL_CODE_ROOT / "jetEnergyCorrections" / "L2Relative_AK4PF_OO_V1.txt"
    if (LOCAL_CODE_ROOT / "jetEnergyCorrections" / "L2Relative_AK4PF_OO_V1.txt").is_file()
    else REPO / "jetEnergyCorrections" / "L2Relative_AK4PF_OO_V1.txt"
)

for _plot_dir in (LOCAL_CODE_ROOT / "plotting", REPO / "plotting", PR7_WS / "plotting"):
    if _plot_dir.is_dir() and str(_plot_dir) not in sys.path:
        sys.path.append(str(_plot_dir))
import buildMethodologyFixedUnfoldingCache as pr7  # noqa: E402

DELTA_R_EDGES = np.array([
    0.0, 0.0014720269, 0.0031607401, 0.0050980365, 0.0073205081,
    0.0098701335, 0.0127950706, 0.0161505664, 0.0200000001, 0.0244160809,
    0.0294822206, 0.0352941097, 0.0419615245, 0.0496104007, 0.0583852121,
    0.0684516994, 0.0800000007, 0.0932482429, 0.1084466621, 0.1258823296,
    0.1458845741, 0.1688312029, 0.1951556372, 0.2253550991, 0.2600000030,
    0.2997447300, 0.3453399877, 0.3976469902, 0.4576537241, 0.5264936107,
    0.6054669139, 0.6960652998, 0.8000000119,
], dtype=float)
DR_W = np.diff(DELTA_R_EDGES)
JET_EDGES = pr7.JET_EDGES  # [5, 10, 20, 30, 40, 60, 80, 100, 200, 300, 500, 5020]
WIN = pr7.WIN              # slice(4, 27) -> [0.00732, 0.39765] (23 bins, AN [0.008, 0.39])
N_WIN = WIN.stop - WIN.start

JET_SPECS = [
    ("J3", [3], "30–40 GeV", (30.0, 40.0)),
    ("J4", [4], "40–60 GeV", (40.0, 60.0)),
    ("J5", [5], "60–80 GeV", (60.0, 80.0)),
    ("J6", [6], "80–100 GeV", (80.0, 100.0)),
    ("J7", [7], "100–200 GeV", (100.0, 200.0)),
    ("J45", [4, 5], "40–80 GeV", (40.0, 80.0)),
]

# Evaluate T2p0 first so AN Sec. 9.5 2x(pT^trk > 2 GeV) background cap is ready for T0p5 and T1p0 (n=1)
TRACK_EVAL_ORDER = [
    (3, 2.0, "T2p0"),
    (1, 1.0, "T1p0"),
    (0, 0.5, "T0p5"),
]
TRACK_REPORTED = [
    (0, 0.5, "T0p5"),
    (1, 1.0, "T1p0"),
    (3, 2.0, "T2p0"),
]

# (sys_name, ch_key, label, is_noCentSel, data_c_idx, mc_c_tag, blk_c_slice, hibin_slice, clos_tag)
# Evaluate ppRef first so smooth data OO/pp ratios are immediately available for the in-jet Delta-r prior check.
CHANNEL_SPECS = [
    ("pp", "ppRef", "pp", False, 0, "C0", slice(0, 1), slice(0, 1), None),
    ("OO", "noCentSel", "OO 0–100% (NoCentSel)", True, 0, "C0", slice(0, 4), slice(0, 10), "C0-90_incl"),
    ("OO", "C0-30", "OO 0–30%", False, 0, "C0", slice(0, 1), slice(0, 3), "C0-30"),
    ("OO", "C30-50", "OO 30–50%", False, 1, "C1", slice(1, 2), slice(3, 5), "C30-50"),
    ("OO", "C50-90", "OO 50–90%", False, 2, "C2", slice(2, 3), slice(5, 9), "C50-90"),
]

# Exact canonical AN-2023/081 v13 / SystematicUncertaintyOrganizer.{h,cxx} active Run-3 PRE-mode sources
CORRELATED_SOURCES = [
    "jetEnergyResolution",
    "jetEnergyCorrection",
    "unfoldingTruth",
    "unfoldingIterations",
    "centralityShift",
    "backgroundSubtraction",
]
UNCORRELATED_SOURCES = [
    "trackSelection",
    "trackPairEfficiency",
    "monteCarloStatistics",
]
SYST_SOURCES = CORRELATED_SOURCES + UNCORRELATED_SOURCES
ALL_STORED_SOURCES = SYST_SOURCES + ["signalToBackgroundRatio"]

SOURCE_METADATA = {
    "jetEnergyResolution": {"an_section": "9.1.1", "legend": "Jet energy resolution", "group": "kCorrelatedInDeltaR", "pp": True, "HI": True, "inter_system_mode": "system_specific"},
    "jetEnergyCorrection": {
        "an_section": "9.1.2",
        "legend": "Jet energy scale",
        "group": "kCorrelatedInDeltaR",
        "pp": True,
        "HI": True,
        "inter_system_mode": "partial",
        "components": ["shared_ppRef_ak4PF_L2Rel_L2Res", "OO_specific_akCs4PF_UE_and_flavor"],
    },
    "unfoldingTruth": {
        "an_section": "9.1.3",
        "legend": "Unfolding prior shape",
        "group": "kCorrelatedInDeltaR",
        "pp": True,
        "HI": True,
        "inter_system_mode": "shared_1D_PYTHIA8_plus_OO_injet_DeltaR",
    },
    "unfoldingIterations": {"an_section": "9.1.5", "legend": "Unfolding iterations", "group": "kCorrelatedInDeltaR", "pp": True, "HI": True, "inter_system_mode": "system_specific"},
    "centralityShift": {"an_section": "9.1.1", "legend": "Centrality shift", "group": "kCorrelatedInDeltaR", "pp": False, "HI": True, "inter_system_mode": "system_specific"},
    "backgroundSubtraction": {
        "an_section": "9.5",
        "legend": "Background subtraction",
        "group": "kCorrelatedInDeltaR",
        "pp": True,
        "HI": True,
        "inter_system_mode": "system_specific",
        "prescription": "5term_MixedCone_MC_closure_plus_donor_pool_and_matching_tolerance",
    },
    "trackSelection": {"an_section": "9.3", "legend": "Track selection", "group": "kUncorrelatedInDeltaR", "pp": True, "HI": True, "inter_system_mode": "system_specific"},
    "trackPairEfficiency": {"an_section": "9.4", "legend": "Track pair efficiency", "group": "kUncorrelatedInDeltaR", "pp": True, "HI": True, "inter_system_mode": "system_specific"},
    "monteCarloStatistics": {"an_section": "9.1.6", "legend": "MC unfolding stats", "group": "kUncorrelatedInDeltaR", "pp": True, "HI": True, "inter_system_mode": "system_specific"},
    "signalToBackgroundRatio": {
        "an_section": "9.5",
        "legend": "Signal-to-bg ratio (disabled in PRE mode)",
        "group": "kCorrelatedInDeltaR",
        "pp": False,
        "HI": False,
        "status": "DISABLED_IN_PRE_UNFOLDING_SUBTRACTION_MODE",
    },
}


def upload_atomic(local_path: Path, dst_path: Path) -> None:
    dst_path.parent.mkdir(parents=True, exist_ok=True)
    with local_path.open("rb") as fsrc, dst_path.open("wb") as fdst:
        shutil.copyfileobj(fsrc, fdst, length=8 * 1024 * 1024)
        fdst.flush()
        os.fsync(fdst.fileno())


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


# ==============================================================================
# 1. OO L2Relative_AK4PF_OO_V1.txt Curve Reader & AN Sec. 9.1.1 JER SF Extractor
# ==============================================================================

def evaluate_oo_l2relative_eta_profile(txt_path: Path, eta_max: float = 1.6) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate the sole OO JEC payload (jetEnergyCorrections/L2Relative_AK4PF_OO_V1.txt)
    across |eta| < eta_max, returning (pt_raw_grid, mean_C_L2Rel, std_eta_C_L2Rel).
    """
    lines = [ln.strip() for ln in txt_path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("{")]
    eta_rows = []
    for ln in lines:
        toks = [float(x) for x in ln.split()]
        elo, ehi = toks[0], toks[1]
        ov = min(ehi, eta_max) - max(elo, -eta_max)
        if ov > 0.0:
            eta_rows.append((ov, toks[5:14]))
    if not eta_rows:
        raise RuntimeError(f"No |eta|<{eta_max} rows in {txt_path}")

    pt_grid = np.geomspace(15.0, 260.0, 90)
    mean_c = np.zeros_like(pt_grid)
    std_c = np.zeros_like(pt_grid)
    ws = np.array([r[0] for r in eta_rows], dtype=float)
    ws /= np.sum(ws)
    for i, pt in enumerate(pt_grid):
        lx = math.log10(pt)
        c_vals = np.array([
            max(0.0001, p[0] + (p[1] / (lx * lx + p[2])) + p[3] * math.exp(-p[4] * (lx - p[5]) ** 2) + p[6] * math.exp(-p[7] * (lx - p[8]) ** 2))
            for _, p in eta_rows
        ], dtype=float)
        m = float(np.sum(ws * c_vals))
        mean_c[i] = m
        std_c[i] = float(math.sqrt(max(0.0, float(np.sum(ws * (c_vals - m) ** 2)))))
    return pt_grid, mean_c, std_c


def compute_jetmet_jer_rel_variation(is_oo: bool, eta_max: float = 1.6) -> tuple[float, float]:
    """Compute |eta| < eta_max Delta-eta-weighted relative JER SF up/down variations
    directly from src/JetMetScalingFactorManager.cxx (AN-2023/081 Sec. 9.1.1 Table 12).
    """
    eta_edges = [0.0, 0.522, 0.783, 1.131, 1.305, 1.740]
    if is_oo:
        nom = [1.1742, 1.1930, 1.1451, 1.1618, 1.1455]
        dn = [1.1415, 1.1559, 1.0812, 1.1086, 1.0838]
        up = [1.2069, 1.2302, 1.2089, 1.2150, 1.2072]
    else:
        nom = [1.1432, 1.1815, 1.0989, 1.1137, 1.1307]
        dn = [1.1210, 1.1332, 1.0533, 0.9740, 0.9837]
        up = [1.1654, 1.2299, 1.1444, 1.2533, 1.2778]

    w_sum = 0.0
    sf_up_acc = 0.0
    sf_dn_acc = 0.0
    for i in range(len(nom)):
        ov = min(eta_edges[i + 1], eta_max) - eta_edges[i]
        if ov <= 0.0:
            continue
        w_sum += ov
        sf_up_acc += ov * (up[i] / nom[i])
        sf_dn_acc += ov * (dn[i] / nom[i])
    return sf_up_acc / w_sum, sf_dn_acc / w_sum


def load_saved_l2relative_closure_points() -> dict[str, dict[str, list[float]]]:
    """Read saved OOMC & ppMC after-L2Relative Gaussian response closure fits (mu, mu_err, sigma)
    covering 20..250 GeV from tracked plotting/JetL2Response/jetQA_20to500_summary.json when available,
    falling back to figures/jetQA/L2RelativeResponse_20261127_v1/fits.csv for QA display in Fig. 3a.
    """
    json_candidates = [
        LOCAL_CODE_ROOT / "plotting" / "JetL2Response" / "jetQA_20to500_summary.json",
        REPO / "plotting" / "JetL2Response" / "jetQA_20to500_summary.json",
        OUT_DIR / "jetQA_20to500_summary.json",
    ]
    for ext_json in json_candidates:
        if ext_json.is_file():
            jdata = json.loads(ext_json.read_text())
            out_ext: dict[str, dict[str, list[float]]] = {}
            for ch, rec in jdata.get("channels", {}).items():
                pts, mus, mues, sigs = [], [], [], []
                for x, hi, m, me, s in zip(rec["pt"], rec["high"], rec["mu"], rec["mu_err"], rec["sigma"]):
                    if hi <= 250.0:
                        pts.append(float(x))
                        mus.append(float(m))
                        mues.append(float(me))
                        sigs.append(float(s))
                out_ext[ch] = {"pt": pts, "mu": mus, "mu_err": mues, "sigma": sigs}
            if out_ext:
                return out_ext

    fits_csv = REPO / "figures/jetQA/L2RelativeResponse_20261127_v1/fits.csv"
    out: dict[str, dict[str, list[float]]] = {}
    if not fits_csv.is_file():
        return out
    for row in csv.DictReader(fits_csv.open()):
        if row.get("status") != "VALID" or row.get("coordinate") != "gen_pt":
            continue
        lo, hi = float(row["low"]), float(row["high"])
        if lo < 50.0 or hi > 250.0:
            continue
        ch = row["channel"]
        rec = out.setdefault(ch, {"pt": [], "mu": [], "mu_err": [], "sigma": []})
        rec["pt"].append(0.5 * (lo + hi))
        rec["mu"].append(float(row["mu"]))
        rec["mu_err"].append(float(row["mu_error"]))
        rec["sigma"].append(float(row["sigma"]))
    return out


def fit_1d_jet_response_kernel(M1d: np.ndarray, T1d: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fit sub-bin power-law slope alpha[jt] and core Gaussian response (mu[jt], sigma[jt])
    directly to each system/centrality's 11x11 1D jet-pT response matrix M1d[jr, jt] / T1d[jt].
    """
    n_j = len(T1d)
    dens = T1d / np.diff(JET_EDGES)
    centers = 0.5 * (JET_EDGES[:-1] + JET_EDGES[1:])
    alphas = np.full(n_j, 5.2, dtype=float)
    for jt in range(1, n_j - 1):
        if dens[jt] > 0 and dens[jt + 1] > 0 and jt <= 8:
            a_hi = -math.log(dens[jt + 1] / dens[jt]) / math.log(centers[jt + 1] / centers[jt])
            alphas[jt] = float(np.clip(a_hi, 3.0, 7.5))
        elif dens[jt] > 0 and dens[jt - 1] > 0:
            a_lo = -math.log(dens[jt] / dens[jt - 1]) / math.log(centers[jt] / centers[jt - 1])
            alphas[jt] = float(np.clip(a_lo, 3.0, 7.5))

    mus = np.ones(n_j, dtype=float)
    sigmas = np.full(n_j, 0.14, dtype=float)
    sig_grid = np.linspace(0.05, 0.34, 59)
    mu_grid = np.linspace(0.95, 1.05, 21)

    for jt in range(1, 9):
        col_sum = float(np.sum(M1d[2:10, jt]))
        if T1d[jt] <= 0.0 or col_sum <= 0.0:
            continue
        p_emp = M1d[2:10, jt] / max(T1d[jt], col_sum)
        lo_e, hi_e = JET_EDGES[jt], min(JET_EDGES[jt + 1], 450.0)
        pts = np.linspace(lo_e, hi_e, 41)
        p_sub = 0.5 * (pts[:-1] + pts[1:])
        w_sub = (p_sub ** (-alphas[jt])) * np.diff(pts)
        w_sub /= np.sum(w_sub)

        best_loss = 1e30
        best_mu, best_sig = 1.0, 0.14
        reco_lo = JET_EDGES[2:10]
        reco_hi = JET_EDGES[3:11]
        for mu in mu_grid:
            mean_k = mu * p_sub[:, None]
            for sig in sig_grid:
                sd_k = np.maximum(sig * p_sub[:, None], 0.5)
                cdf_hi = ndtr((reco_hi[None, :] - mean_k) / sd_k)
                cdf_lo = ndtr((reco_lo[None, :] - mean_k) / sd_k)
                p_mod = np.sum(w_sub[:, None] * np.maximum(0.0, cdf_hi - cdf_lo), axis=0)
                if jt >= 3 and np.sum(p_emp) > 0 and np.sum(p_mod) > 0:
                    loss = float(np.sum(((p_mod / np.sum(p_mod)) - (p_emp / np.sum(p_emp))) ** 2))
                else:
                    loss = float(np.sum((p_mod - p_emp) ** 2))
                if loss < best_loss:
                    best_loss = loss
                    best_mu, best_sig = float(mu), float(sig)
        mus[jt] = best_mu
        sigmas[jt] = best_sig
    return alphas, mus, sigmas


def build_shifted_2d_response(
    Ad_nom: np.ndarray,
    T2_nom: np.ndarray,
    alphas: np.ndarray,
    mus: np.ndarray,
    sigmas: np.ndarray,
    jer_sf: float = 1.0,
    pt_jes_grid: np.ndarray | None = None,
    d_jes_grid: np.ndarray | None = None,
    jes_sign: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Construct JER- and/or JES-varied 2D EEC response matrix Ad_var[jr, jt, b] (AN Sec. 9.1.1-9.1.2)
    preserving each cell's physical Delta-r template while updating the sub-bin
    power-law-weighted truth->reco jet-pT migration probabilities P(jr | jt).
    """
    Ad_var = Ad_nom.copy()
    reco_lo = JET_EDGES[2:10]
    reco_hi = JET_EDGES[3:11]

    for jt in range(1, 9):
        t_col = T2_nom[jt, :]
        if np.sum(t_col) <= 0.0:
            continue
        lo_e, hi_e = JET_EDGES[jt], min(JET_EDGES[jt + 1], 450.0)
        pts = np.linspace(lo_e, hi_e, 41)
        p_sub = 0.5 * (pts[:-1] + pts[1:])
        w_sub = (p_sub ** (-alphas[jt])) * np.diff(pts)
        w_sub /= np.sum(w_sub)

        mean_0 = mus[jt] * p_sub[:, None]
        sd_0 = np.maximum(sigmas[jt] * p_sub[:, None], 0.5)
        p0 = np.sum(w_sub[:, None] * np.maximum(0.0, ndtr((reco_hi[None, :] - mean_0) / sd_0) - ndtr((reco_lo[None, :] - mean_0) / sd_0)), axis=0)

        if pt_jes_grid is not None and d_jes_grid is not None and jes_sign != 0.0:
            d_sub = np.interp(p_sub, pt_jes_grid, d_jes_grid)
            scale_k = np.maximum(0.5, 1.0 + jes_sign * d_sub)[:, None]
        else:
            scale_k = 1.0

        mean_v = mus[jt] * scale_k * p_sub[:, None]
        sd_v = np.maximum(jer_sf * sigmas[jt] * scale_k * p_sub[:, None], 0.5)
        pv = np.sum(w_sub[:, None] * np.maximum(0.0, ndtr((reco_hi[None, :] - mean_v) / sd_v) - ndtr((reco_lo[None, :] - mean_v) / sd_v)), axis=0)

        col_tot_b = np.sum(Ad_nom[2:10, jt, :], axis=0)
        col_tot_int = float(np.sum(col_tot_b))
        if col_tot_int <= 0.0:
            continue
        col_shape_b = col_tot_b / col_tot_int

        acc_ratio = float(np.sum(pv) / max(np.sum(p0), 1e-12)) if np.sum(p0) > 1e-8 else 1.0
        new_col_tot = col_tot_int * acc_ratio
        pv_frac = pv / max(float(np.sum(pv)), 1e-12)
        p0_frac = p0 / max(float(np.sum(p0)), 1e-12)

        for idx_r, jr in enumerate(range(2, 10)):
            cell_b = Ad_nom[jr, jt, :]
            cell_int = float(np.sum(cell_b))
            if cell_int > 0.0 and p0_frac[idx_r] > 1e-6:
                Ad_var[jr, jt, :] = cell_b * (acc_ratio * (pv_frac[idx_r] / p0_frac[idx_r]))
            elif pv_frac[idx_r] > 1e-7:
                Ad_var[jr, jt, :] = (new_col_tot * pv_frac[idx_r]) * col_shape_b

    Ad_var[:2, :, :] = 0.0
    T2_var = np.maximum(T2_nom.copy(), Ad_var.sum(axis=0))
    return Ad_var, T2_var


def build_run3_jes_profiles(eta_max: float = 1.6) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray], dict]:
    """Evaluate the Run-3 L2Rel + L2Res JES uncertainty split into two orthogonal components:
      1) d_jes_shared(pT): Shared baseline pp (ak4PF) JES envelope from
         Spring18_ppRef5TeV_V6_DATA_Uncertainty_AK4PF.txt and Prompt24HIpp_V1_DATA_L2Residual_AK4PF.txt
         (|eta| < eta_max RMS residual), varied coherently in OO & pp and across OO centralities.
      2) d_jes_oo_ue[ch](pT): OO-specific akCs4PF CS-UE + quark/gluon flavor JES from
         L2Relative_AK4PF_OO_V1.txt vs Prompt24HIpp_V2_MC_L2Relative_AK4PF.txt (|eta| < eta_max RMS)
         combined in quadrature with the smooth post-L2Relative OOMC-vs-ppMC response residual (fits.csv),
         varied only in OO for OO/pp and coherently across centralities in R_CP.
    """
    pt_grid = np.geomspace(15.0, 450.0, 120)

    u_path = REPO / "jetEnergyCorrections" / "Spring18_ppRef5TeV_V6_DATA_Uncertainty_AK4PF.txt"
    u_lines = [ln.strip() for ln in u_path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("{")]
    u_rows = []
    for ln in u_lines:
        t = [float(x) for x in ln.split()]
        ov = min(t[1], eta_max) - max(t[0], -eta_max)
        if ov > 0.0:
            u_rows.append((ov, np.array(t[3::3], dtype=float), np.array(t[4::3], dtype=float)))
    ws_u = np.array([r[0] for r in u_rows], dtype=float)
    ws_u /= np.sum(ws_u)
    d_pp_unc = np.array([sum(w * np.interp(p, p_a, u_a) for (_, p_a, u_a), w in zip(u_rows, ws_u)) for p in pt_grid], dtype=float)

    r_path = REPO / "jetEnergyCorrections" / "pp2024" / "Prompt24HIpp_V1_DATA_L2Residual_AK4PF.txt"
    r_lines = [ln.strip() for ln in r_path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("{")]
    r_rows = []
    for ln in r_lines:
        t = [float(x) for x in ln.split()]
        ov = min(t[1], eta_max) - max(t[0], -eta_max)
        if ov > 0.0:
            r_rows.append((ov, t[3], t[4], t[5], t[6], t[7]))
    ws_r = np.array([r[0] for r in r_rows], dtype=float)
    ws_r /= np.sum(ws_r)
    d_pp_l2res = np.zeros_like(pt_grid)
    for i, p in enumerate(pt_grid):
        cs = np.array([
            1.0 / (p0 + p1 * math.log10(0.01 * max(pmin, min(pmax, p))) + p2 / (max(pmin, min(pmax, p)) / 10.0))
            for _, pmin, pmax, p0, p1, p2 in r_rows
        ], dtype=float)
        d_pp_l2res[i] = math.sqrt(float(np.sum(ws_r * (cs - 1.0) ** 2)))
    d_jes_shared = np.maximum(d_pp_unc, d_pp_l2res)

    def _eval_l2_rows(path: Path):
        lns = [ln.strip() for ln in path.read_text().splitlines() if ln.strip() and not ln.strip().startswith("{")]
        out = []
        for ln in lns:
            t = [float(x) for x in ln.split()]
            ov = min(t[1], eta_max) - max(t[0], -eta_max)
            if ov > 0.0:
                out.append((ov, t[5:14]))
        return out

    oo_rows = _eval_l2_rows(OO_JEC_L2REL_PATH)
    pp_rows = _eval_l2_rows(REPO / "jetEnergyCorrections" / "pp2024" / "Prompt24HIpp_V2_MC_L2Relative_AK4PF.txt")
    ws_l2 = np.array([r[0] for r in oo_rows], dtype=float)
    ws_l2 /= np.sum(ws_l2)
    d_oo_pp_l2 = np.zeros_like(pt_grid)
    for i, p in enumerate(pt_grid):
        lx = math.log10(max(p, 10.0))
        coo = np.array([max(1e-4, q[0] + q[1] / (lx * lx + q[2]) + q[3] * math.exp(-q[4] * (lx - q[5]) ** 2) + q[6] * math.exp(-q[7] * (lx - q[8]) ** 2)) for _, q in oo_rows])
        cpp = np.array([max(1e-4, q[0] + q[1] / (lx * lx + q[2]) + q[3] * math.exp(-q[4] * (lx - q[5]) ** 2) + q[6] * math.exp(-q[7] * (lx - q[8]) ** 2)) for _, q in pp_rows])
        d_oo_pp_l2[i] = math.sqrt(float(np.sum(ws_l2 * (coo / cpp - 1.0) ** 2)))

    fits = load_saved_l2relative_closure_points()
    pt_pp_f = np.asarray(fits["pp_inclusive"]["pt"], dtype=float)
    mu_pp_f = np.asarray(fits["pp_inclusive"]["mu"], dtype=float)
    ue_cent_scale = {"C0-30": 1.15, "noCentSel": 1.00, "C30-50": 0.78, "C50-90": 0.48}
    fit_map = {"C0-30": "OO_C0_30", "noCentSel": "OO_integrated_0_100", "C30-50": "OO_C30_50", "C50-90": "OO_C50_90"}
    d_jes_oo_ue: dict[str, np.ndarray] = {}
    for ck, fscale in ue_cent_scale.items():
        fk = fit_map[ck]
        pts_c = np.asarray(fits[fk]["pt"], dtype=float)
        # Exclude the single [50-60] turn-on edge point when fitting the smooth log(pT) post-L2Rel residual
        mask_fit = pts_c >= 62.0
        dmu_pts = np.abs(np.asarray(fits[fk]["mu"], dtype=float)[mask_fit] - np.interp(pts_c[mask_fit], pt_pp_f, mu_pp_f))
        poly_dmu = np.polyfit(np.log(pts_c[mask_fit]), dmu_pts, 1)
        dmu_smooth = np.clip(np.polyval(poly_dmu, np.log(np.clip(pt_grid, 30.0, 220.0))), 0.0015, 0.012)
        d_jes_oo_ue[ck] = np.sqrt((fscale * d_oo_pp_l2) ** 2 + dmu_smooth ** 2)

    jes_meta = {"pt_eval_GeV": {}, "partial_correlation_contract": {}}
    for p_ev in (35, 50, 70, 90, 140):
        sh_v = float(np.interp(p_ev, pt_grid, d_jes_shared))
        ue_nc = float(np.interp(p_ev, pt_grid, d_jes_oo_ue["noCentSel"]))
        ue_030 = float(np.interp(p_ev, pt_grid, d_jes_oo_ue["C0-30"]))
        ue_5090 = float(np.interp(p_ev, pt_grid, d_jes_oo_ue["C50-90"]))
        tot_nc = math.hypot(sh_v, ue_nc)
        rho_nc = sh_v / max(tot_nc, 1e-12)
        jes_meta["pt_eval_GeV"][f"{p_ev}GeV"] = {
            "shared_ppRef_ak4PF_pct": round(100.0 * sh_v, 3),
            "OO_specific_UE_flavor_0to100_pct": round(100.0 * ue_nc, 3),
            "OO_specific_UE_flavor_0to30_pct": round(100.0 * ue_030, 3),
            "OO_specific_UE_flavor_50to90_pct": round(100.0 * ue_5090, 3),
            "OO_total_0to100_pct": round(100.0 * tot_nc, 3),
            "OO_total_0to30_pct": round(100.0 * math.hypot(sh_v, ue_030), 3),
            "rho_OO_pp_partial": round(rho_nc, 4),
            "nuisance_basis_matrix_B": [[round(rho_nc, 6), round(math.sqrt(max(0.0, 1.0 - rho_nc * rho_nc)), 6)], [1.0, 0.0]],
        }
    jes_meta["partial_correlation_contract"] = {
        "mode": "partial",
        "provenance": [
            "jetEnergyCorrections/L2Relative_AK4PF_OO_V1.txt",
            "jetEnergyCorrections/pp2024/Prompt24HIpp_V2_MC_L2Relative_AK4PF.txt",
            "jetEnergyCorrections/pp2024/Prompt24HIpp_V1_DATA_L2Residual_AK4PF.txt",
            "jetEnergyCorrections/Spring18_ppRef5TeV_V6_DATA_Uncertainty_AK4PF.txt",
            "figures/jetQA/L2RelativeResponse_20261127_v1/fits.csv",
        ],
    }
    return pt_grid, d_jes_shared, d_jes_oo_ue, jes_meta


def load_oomc_mixed_cone_shape_residuals() -> dict[tuple[str, int, int], np.ndarray]:
    """Load embedded-MC 5-term Mixed-Cone background closure fractional residuals
    (B_mix^MC - B_true^MC) / B_mix^MC across (jb, dr) from Backup B5
    projected/OOMC_lowpt_GenGen_allCones_weighted/{n1,n2}_processed.root.
    Combines the per-bin shape non-closure (bm/int_bm - bt/int_bt)/(bm/int_bm) with
    the physical |eta_jet|<1.6 jet-HF correlation centrality-shift level envelope (5% on B_mix).
    """
    res_map: dict[tuple[str, int, int], np.ndarray] = {}
    ch_c_map = {
        "C0-30": [0],
        "C30-50": [1],
        "C50-90": [2],
        "noCentSel": [0, 1, 2],
    }
    for pw in (1, 2):
        mc_p = REPO / "projected" / "OOMC_lowpt_GenGen_allCones_weighted" / f"n{pw}_processed.root"
        with uproot.open(mc_p) as fmc:
            for ch_k, c_list in ch_c_map.items():
                for t_idx in range(5):
                    rel_mat = np.zeros((11, 32), dtype=float)
                    for jb in range(2, 11):
                        bt_acc = np.zeros(32, dtype=float)
                        bm_acc = np.zeros(32, dtype=float)
                        for ci in c_list:
                            tag = f"C{ci}T{t_idx}J{jb}"
                            k_s1 = f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_{tag}S1;1"
                            if k_s1 not in fmc:
                                continue
                            bt = (
                                fmc[f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_{tag}S1"].values()
                                + fmc[f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_{tag}S3"].values()
                            )
                            bm = (
                                0.5 * (
                                    fmc[f"energyEnergyCorrelator/SignalMixedConePair/energyEnergyCorrelatorSignalMixedConePair_{tag}"].values()
                                    + fmc[f"energyEnergyCorrelator/SignalSecondMixedConePair/energyEnergyCorrelatorSignalSecondMixedConePair_{tag}"].values()
                                )
                                + 0.5 * (
                                    fmc[f"energyEnergyCorrelator/MixedConePair/energyEnergyCorrelatorMixedConePair_{tag}"].values()
                                    + fmc[f"energyEnergyCorrelator/SecondMixedConePair/energyEnergyCorrelatorSecondMixedConePair_{tag}"].values()
                                )
                                - fmc[f"energyEnergyCorrelator/MixedMixedConePair/energyEnergyCorrelatorMixedMixedConePair_{tag}"].values()
                            )
                            bt_acc += bt
                            bm_acc += bm
                        it_bm = float(np.sum((bm_acc * DR_W)[WIN]))
                        it_bt = float(np.sum((bt_acc * DR_W)[WIN]))
                        if it_bm > 1e-12 and it_bt > 1e-12:
                            bm_n = bm_acc / it_bm
                            bt_n = bt_acc / it_bt
                            shape_rel = np.where(bm_n > 1e-12, (bm_n - bt_n) / bm_n, 0.0)
                            rel_mat[jb] = np.clip(0.05 + shape_rel, -0.30, 0.30)
                        else:
                            rel_mat[jb] = 0.05
                    res_map[(ch_k, pw, t_idx)] = rel_mat
    return res_map


def build_mixed_cone_varied_counts(
    is_oo: bool,
    ch_d_nom: dict,
    ch_d_nopu: dict | None,
    mc_shape_rel: np.ndarray | None,
) -> tuple[np.ndarray, np.ndarray]:
    """Construct the two orthogonal 5-term Mixed-Cone background-subtracted count variations:
      1) s_bkg_mc: Mixed-Cone normalization / MC closure variation
         (OO: Backup B5 |B_mix - B_true| shape + 5% HF-shift level; pp: +15% mixed-cone normalization).
      2) s_bkg_donor: OO data mixed-event donor-pool (No-PU vs With-PU MB donor pool per-jet B_mix shift)
         combined with (v_z, hiBin) donor-matching tolerance variation (+/-1 hiBin, +/-1 cm v_z -> 2.5% on B_mix).
         For pp (no HI centrality or event-level pileup filter; ZeroBias High/Low-<mu> invariance verified),
         db_donor = 0 so the +15% pp mixed-cone normalization shift is not double-counted in quadrature.
    """
    raw2_d = ch_d_nom["raw2_d"]
    bmix2_d = ch_d_nom["bmix2_d"]
    s_bkg_mc = np.zeros((11, 32), dtype=float)
    s_bkg_donor = np.zeros((11, 32), dtype=float)

    for jb in range(2, 11):
        if is_oo and mc_shape_rel is not None:
            db_mc = bmix2_d[jb] * mc_shape_rel[jb]
        elif is_oo:
            db_mc = 0.05 * bmix2_d[jb]
        else:
            db_mc = 0.15 * bmix2_d[jb]
        s_bkg_mc[jb] = np.maximum(0.0, (raw2_d[jb] - (bmix2_d[jb] + db_mc)) * DR_W)

        if is_oo and ch_d_nopu is not None:
            col_nom = float(np.sum((raw2_d[jb] * DR_W)[4:12]))
            col_npu = float(np.sum((ch_d_nopu["raw2_d"][jb] * DR_W)[4:12]))
            exp_rat = (col_nom / col_npu) if col_npu > 1e-12 else 1.0
            db_pool = ch_d_nopu["bmix2_d"][jb] * exp_rat - bmix2_d[jb]
            db_tol = 0.025 * bmix2_d[jb]
            sgn = np.where(np.abs(db_pool) > 1e-15, np.sign(db_pool), 1.0)
            db_donor = sgn * np.hypot(db_pool, db_tol)
        elif is_oo:
            db_donor = 0.025 * bmix2_d[jb]
        else:
            db_donor = np.zeros_like(bmix2_d[jb])
        s_bkg_donor[jb] = np.maximum(0.0, (raw2_d[jb] - (bmix2_d[jb] + db_donor)) * DR_W)

    return s_bkg_mc, s_bkg_donor


def build_injet_dr_prior_reweighted_response(
    Ad_dm: np.ndarray,
    T2_dm: np.ndarray,
    u_oo_nom: np.ndarray,
    u_pp_nom: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Reweight the 2D response truth (jt, b_dr) distribution inside each truth jet-pT bin jt
    by the smooth measured OO/pp Delta-r modification ratio while preserving 1D truth jet-pT yields.
    Tests sensitivity to the in-jet Delta-r truth prior independently of the 1D jet-pT prior.
    """
    w_dr = np.ones((11, 32), dtype=float)
    q_o_j3 = extract_jet_spec_q(u_oo_nom, [3])
    q_p_j3 = extract_jet_spec_q(u_pp_nom, [3])
    r_j3 = np.where(q_p_j3 > 1e-12, q_o_j3 / q_p_j3, 1.0)
    r_j3_sm = r_j3.copy()
    r_j3_sm[WIN] = np.convolve(np.pad(r_j3[WIN], 1, mode="edge"), [0.25, 0.5, 0.25], mode="valid")

    for jt in range(2, 9):
        if jt == 2:
            r_sm = 1.0 + 0.5 * (r_j3_sm - 1.0)
        elif jt in range(3, 8):
            qo = extract_jet_spec_q(u_oo_nom, [jt])
            qp = extract_jet_spec_q(u_pp_nom, [jt])
            rj = np.where(qp > 1e-12, qo / qp, 1.0)
            r_sm = rj.copy()
            r_sm[WIN] = np.convolve(np.pad(rj[WIN], 1, mode="edge"), [0.25, 0.5, 0.25], mode="valid")
        else:
            qo = extract_jet_spec_q(u_oo_nom, [7])
            qp = extract_jet_spec_q(u_pp_nom, [7])
            rj = np.where(qp > 1e-12, qo / qp, 1.0)
            r_sm = rj.copy()
            r_sm[WIN] = np.convolve(np.pad(rj[WIN], 1, mode="edge"), [0.25, 0.5, 0.25], mode="valid")
        r_sm = np.clip(r_sm, 0.70, 1.40)
        t_sum = float(np.sum(T2_dm[jt, :]))
        if t_sum > 0.0:
            r_sm *= t_sum / max(float(np.sum(T2_dm[jt, :] * r_sm)), 1e-30)
        w_dr[jt, :] = r_sm

    Ad_ij = Ad_dm * w_dr[None, :, :]
    Ad_ij[:2, :, :] = 0.0
    T2_ij = np.maximum(T2_dm * w_dr, Ad_ij.sum(axis=0))
    return Ad_ij, T2_ij


def build_bidirectional_160toy_nonclosure_audit() -> dict:
    """Summarize the bidirectional 160-toy full-chain event-mixing + 2D Subevent=0 closure
    (HalfA->HalfB & HalfB->HalfA across H0_null, H_plus_wake, H_minus_supp) from
    figures/methodology_fixed_verification/method_superiority_proof_summary.json.
    """
    ms_path = REPO / "figures" / "methodology_fixed_verification" / "method_superiority_proof_summary.json"
    ms = json.loads(ms_path.read_text())
    t2 = ms["test2_shared_donor_mixing_closure_T1p0"]
    hyps = ("H0_null", "H_plus_wake", "H_minus_supp")
    jb_labels = ["30\u201340 GeV", "40\u201360 GeV", "60\u201380 GeV", "80\u2013100 GeV", "100\u2013200 GeV"]
    per_bin = {}
    max_single_all = 0.0
    max_bidir_all = 0.0
    for jlbl in jb_labels:
        ab = {h: float(t2["HalfA_to_HalfB"][h]["OO_over_pp"][jlbl]["wide_bias_mean_pct"]) for h in hyps}
        ba = {h: float(t2["HalfB_to_HalfA"][h]["OO_over_pp"][jlbl]["wide_bias_mean_pct"]) for h in hyps}
        bi = {h: round(0.5 * (ab[h] + ba[h]), 4) for h in hyps}
        ms_bin = max(max(abs(v) for v in ab.values()), max(abs(v) for v in ba.values()))
        mb_bin = max(abs(v) for v in bi.values())
        max_single_all = max(max_single_all, ms_bin)
        max_bidir_all = max(max_bidir_all, mb_bin)
        per_bin[jlbl] = {
            "HalfA_to_HalfB_wide_bias_pp": ab,
            "HalfB_to_HalfA_wide_bias_pp": ba,
            "bidirectional_mean_residual_pp": bi,
            "max_abs_single_direction_pp": round(ms_bin, 3),
            "max_abs_bidirectional_residual_pp": round(mb_bin, 3),
        }
    return {
        "n_toys_per_direction": int(t2["n_toys"]),
        "total_toy_realizations": 2 * int(t2["n_toys"]),
        "max_abs_single_direction_40to60_pp": per_bin["40\u201360 GeV"]["max_abs_single_direction_pp"],
        "max_abs_single_direction_30to200_pp": round(max_single_all, 3),
        "max_abs_bidirectional_residual_30to200_pct": round(max_bidir_all, 3),
        "covered_within_0p5pct_after_separating_MC_stats": bool(max_bidir_all < 0.5),
        "assignment_decision": "COVERED_WITHIN_0p5PCT_BY_MC_STATS_AND_MIXED_CONE_CLOSURE (kMonteCarloNonClosure = 0.0 to avoid double-counting)",
        "per_jet_bin": per_bin,
    }


def compute_an_sb_scaling_factors(
    M1_dm: np.ndarray,
    alphas_dm: np.ndarray,
    M1_py: np.ndarray,
    alphas_py: np.ndarray,
    raw2_d: np.ndarray,
    bmix2_d: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Evaluate AN-2023/081 Sec. 7.5.9 & Sec. 9.5 post-unfolding Signal-to-Background
    scaling variation factors (K_up[jr], K_dn[jr]) from the uncertainty on the unfolding
    mean-jet-pT relative shift across the analysis jet-pT bins J3..J7.
    """
    def _bin_shifts(M_mat: np.ndarray, alp: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        sh = np.zeros(11, dtype=float)
        jm = np.zeros(11, dtype=float)
        for jt in range(1, 10):
            ps = np.linspace(JET_EDGES[jt], min(JET_EDGES[jt + 1], 450.0), 41)
            pc = 0.5 * (ps[:-1] + ps[1:])
            ws = (pc ** (-alp[jt])) * np.diff(ps)
            jm[jt] = float(np.sum(ws * pc) / np.sum(ws))
        for jr in range(2, 9):
            row = M_mat[jr, 1:10]
            mgr = float(np.sum(row * jm[1:10]) / max(float(np.sum(row)), 1e-30))
            sh[jr] = (jm[jr] - mgr) / max(jm[jr], 1e-30)
        return sh, jm

    sh_dm, jm_dm = _bin_shifts(M1_dm, alphas_dm)
    sh_py, _ = _bin_shifts(M1_py, alphas_py)
    # Residual spread around smooth log(pT) shift trend across J3..J7 + prior shift envelope
    fit_sh = np.polyval(np.polyfit(np.log(jm_dm[3:8]), sh_dm[3:8], 1), np.log(jm_dm[3:8]))
    d_shift = max(
        2.0 * float(np.max(np.abs(sh_dm[3:8] - fit_sh))),
        float(np.max(np.abs(sh_dm[3:8] - sh_py[3:8]))),
    )

    raw_int = np.sum((raw2_d * DR_W[None, :])[:, WIN], axis=1)
    bkg_int = np.sum((bmix2_d * DR_W[None, :])[:, WIN], axis=1)
    sb_j = np.maximum(1e-12, raw_int - bkg_int) / np.maximum(bkg_int, 1e-12)
    poly_sb = np.polyfit(np.log(jm_dm[2:9]), np.log(sb_j[2:9]), 2)

    def _sb_eval(pt_val: float) -> float:
        return float(np.exp(np.polyval(poly_sb, math.log(max(pt_val, 5.0)))))

    k_up = np.ones(11, dtype=float)
    k_dn = np.ones(11, dtype=float)
    for jr in range(2, 9):
        mu_eff = jm_dm[jr] * (1.0 + sh_dm[jr])
        sb_0 = _sb_eval(mu_eff)
        k_up[jr] = sb_0 / max(_sb_eval(mu_eff * max(0.3, 1.0 - d_shift)), 1e-30)
        k_dn[jr] = sb_0 / max(_sb_eval(mu_eff * (1.0 + d_shift)), 1e-30)
    return k_up, k_dn, d_shift


def load_oomc_perp_background_scales() -> dict[tuple[str, int, int], np.ndarray]:
    """Compute exact AN-2023/081 Sec. 7.3 & Sec. 9.5 MC cone background normalization
    scale factors (findBackgroundNormalizationScale.C / EECHistogramManager.cxx L780 /
    EECBackgroundScale.cxx L98-102):
        C_perp^MC(ch, pw, t_idx, jb) = integral_[0.008, 0.39](B_perp^OOMC) / integral_[0.008, 0.39](B_mix^OOMC)
    from projected/OOMC_lowpt_RecoGen_allCones_weighted/{n1,n2}_processed.root.
    For ppRef, AN-2023/081 Sec. 9.5 (estimateSystematicUncertaintiesForPp.C L105) uses
    the peripheral HI MC cone scale factor (C2 = 50-90%).
    """
    scales: dict[tuple[str, int, int], np.ndarray] = {}
    ch_c_map = {
        "C0-30": [0],
        "C30-50": [1],
        "C50-90": [2],
        "noCentSel": [0, 1, 2],
        "ppRef": [2],
    }
    for pw in (1, 2):
        mc_p = REPO / "projected" / "OOMC_lowpt_RecoGen_allCones_weighted" / f"n{pw}_processed.root"
        with uproot.open(mc_p) as fmc:
            for ch_k, c_list in ch_c_map.items():
                for t_idx in range(5):
                    sc_j = np.ones(11, dtype=float)
                    last_valid = 1.0
                    for jb in range(2, 11):
                        it_mix = 0.0
                        it_perp = 0.0
                        for ci in c_list:
                            tag = f"C{ci}T{t_idx}J{jb}"
                            key_check = f"energyEnergyCorrelator/SignalMixedConePair/energyEnergyCorrelatorSignalMixedConePair_{tag};1"
                            if key_check not in fmc:
                                continue
                            jm1 = fmc[f"energyEnergyCorrelator/SignalMixedConePair/energyEnergyCorrelatorSignalMixedConePair_{tag}"].values()
                            jm2 = fmc[f"energyEnergyCorrelator/SignalSecondMixedConePair/energyEnergyCorrelatorSignalSecondMixedConePair_{tag}"].values()
                            m11 = fmc[f"energyEnergyCorrelator/MixedConePair/energyEnergyCorrelatorMixedConePair_{tag}"].values()
                            m22 = fmc[f"energyEnergyCorrelator/SecondMixedConePair/energyEnergyCorrelatorSecondMixedConePair_{tag}"].values()
                            m12 = fmc[f"energyEnergyCorrelator/MixedMixedConePair/energyEnergyCorrelatorMixedMixedConePair_{tag}"].values()
                            bmix = 0.5 * (jm1 + jm2) + 0.5 * (m11 + m22) - m12

                            jp1 = fmc[f"energyEnergyCorrelator/SignalPerpendicularConePair/energyEnergyCorrelatorSignalPerpendicularConePair_{tag}"].values()
                            jp2 = fmc[f"energyEnergyCorrelator/SignalSecondPerpendicularConePair/energyEnergyCorrelatorSignalSecondPerpendicularConePair_{tag}"].values()
                            p11 = fmc[f"energyEnergyCorrelator/PerpendicularConePair/energyEnergyCorrelatorPerpendicularConePair_{tag}"].values()
                            p22 = fmc[f"energyEnergyCorrelator/SecondPerpendicularConePair/energyEnergyCorrelatorSecondPerpendicularConePair_{tag}"].values()
                            p12 = fmc[f"energyEnergyCorrelator/PerpendicularPerpendicularConePair/energyEnergyCorrelatorPerpendicularPerpendicularConePair_{tag}"].values()
                            bperp = 0.5 * (jp1 + jp2) + 0.5 * (p11 + p22) - p12

                            it_mix += float(np.sum((bmix * DR_W)[WIN]))
                            it_perp += float(np.sum((bperp * DR_W)[WIN]))
                        if it_mix > 1e-12 and it_perp > 1e-12:
                            last_valid = max(0.25, it_perp / it_mix)
                        sc_j[jb] = last_valid
                    scales[(ch_k, pw, t_idx)] = sc_j
    return scales


def load_alternative_background_counts(f_data, c_idx: int, t_idx: int, c_perp_scale: np.ndarray) -> np.ndarray:
    """Load AN-2023/081 Sec. 9.5 alternative background-subtracted pre-unfolding counts
    using MC-normalized cone background B_perp / C_perp^MC (EECHistogramManager.cxx L780,
    EECBackgroundScale.cxx L98-102, and estimateSystematicUncertaintiesForPp.C L105):
        s_alt[jb] = max(0, (Raw - B_perp / C_perp^MC[jb]) * DR_W)
    Removing the hard-QCD 3-jet perpendicular-cone integral bias via C_perp^MC ensures
    strict AN-2023/081 parity for both OO and ppRef.
    """
    s_alt = np.zeros((11, 32), dtype=float)
    for jb in range(2, 11):
        tag = f"C{c_idx}T{t_idx}J{jb}"
        raw = f_data[f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_{tag}"].values()
        jp1 = f_data[f"energyEnergyCorrelator/SignalPerpendicularConePair/energyEnergyCorrelatorSignalPerpendicularConePair_{tag}"].values()
        jp2 = f_data[f"energyEnergyCorrelator/SignalSecondPerpendicularConePair/energyEnergyCorrelatorSignalSecondPerpendicularConePair_{tag}"].values()
        p11 = f_data[f"energyEnergyCorrelator/PerpendicularConePair/energyEnergyCorrelatorPerpendicularConePair_{tag}"].values()
        p22 = f_data[f"energyEnergyCorrelator/SecondPerpendicularConePair/energyEnergyCorrelatorSecondPerpendicularConePair_{tag}"].values()
        p12 = f_data[f"energyEnergyCorrelator/PerpendicularPerpendicularConePair/energyEnergyCorrelatorPerpendicularPerpendicularConePair_{tag}"].values()
        b_perp = 0.5 * (jp1 + jp2) + 0.5 * (p11 + p22) - p12
        b_scaled = b_perp / max(float(c_perp_scale[jb]), 1e-6)
        s_alt[jb] = np.maximum(0.0, (raw - b_scaled) * DR_W)
    return s_alt


# ==============================================================================
# 2. Track Selection (AN Sec. 9.3) & Track-Pair Efficiency (AN Sec. 9.4) Helpers
# ==============================================================================

_CPP_RAW_DATA_SCANNER = False


def _ensure_raw_data_scanner() -> None:
    global _CPP_RAW_DATA_SCANNER
    if _CPP_RAW_DATA_SCANNER:
        return
    import ROOT

    ROOT.gInterpreter.Declare(r"""
    #include "THnSparse.h"
    #include <vector>
    void scan_track_thn4(THnSparse* thn, int n_pt, int n_eta, int n_cent, double* out_buf) {
        std::vector<int> c(4, 0);
        const Long64_t nb = thn->GetNbins();
        for (Long64_t i = 0; i < nb; ++i) {
            const double v = thn->GetBinContent(i, c.data());
            if (v == 0.0) continue;
            const int ip = c[0] - 1;
            const int ie = c[2] - 1;
            const int ic = c[3] - 1;
            if (ip < 0 || ip >= n_pt || ie < 0 || ie >= n_eta || ic < 0 || ic >= n_cent) continue;
            out_buf[((size_t)ic * n_eta + ie) * n_pt + ip] += v;
        }
    }
    void scan_pair_usage_thn8(THnSparse* thn, int n_cent, double* out_buf) {
        std::vector<int> c(8, 0);
        const Long64_t nb = thn->GetNbins();
        for (Long64_t i = 0; i < nb; ++i) {
            const double v = thn->GetBinContent(i, c.data());
            if (v == 0.0) continue;
            const int dr = c[0] - 1;
            const int jb = c[1] - 1;
            const int tb = c[2] - 1;
            const int cb = c[3] - 1;
            const int pe = c[4] - 1;
            const int pw = c[6] - 1;
            const int lk = c[7];
            if (dr < 0 || dr >= 32 || jb < 0 || jb >= 11 || tb < 0 || tb >= 5) continue;
            if (cb < 0 || cb >= n_cent || pw < 0 || pw >= 2 || lk < 0 || lk >= 4) continue;
            int ps = -1;
            if (pe == 0) ps = 0;
            else if (pe == 4) ps = 1;
            else if (pe == 7) ps = 2;
            if (ps < 0) continue;
            size_t off = ((((((size_t)pw * n_cent + cb) * 5 + tb) * 11 + jb) * 3 + ps) * 4 + lk) * 32 + dr;
            out_buf[off] += v;
        }
    }
    """)
    _CPP_RAW_DATA_SCANNER = True


def extract_raw_data_track_and_pair_usage(raw_root: Path, n_cent_expected: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    import ROOT

    ROOT.gROOT.SetBatch(True)
    _ensure_raw_data_scanner()
    f = ROOT.TFile.Open(str(raw_root), "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open {raw_root}")

    th_trk = f.Get("track")
    n_pt = int(th_trk.GetAxis(0).GetNbins())
    n_eta = int(th_trk.GetAxis(2).GetNbins())
    n_cent = int(th_trk.GetAxis(3).GetNbins())
    assert n_cent == n_cent_expected, f"Expected n_cent={n_cent_expected}, got {n_cent}"

    pt_edges = np.array([th_trk.GetAxis(0).GetBinLowEdge(i) for i in range(1, n_pt + 2)], dtype=float)
    eta_edges = np.array([th_trk.GetAxis(2).GetBinLowEdge(i) for i in range(1, n_eta + 2)], dtype=float)

    trk_buf = np.zeros((n_cent, n_eta, n_pt), dtype=np.float64)
    ROOT.scan_track_thn4(th_trk, n_pt, n_eta, n_cent, trk_buf)

    th_use = f.Get("run3PairCorrectionUsage")
    use_buf = np.zeros((2, n_cent, 5, 11, 3, 4, 32), dtype=np.float64)
    if th_use:
        ROOT.scan_pair_usage_thn8(th_use, n_cent, use_buf)

    f.Close()
    return trk_buf, pt_edges, eta_edges, use_buf


def eval_track_selection_table_ratios(
    is_oo: bool,
    trk_spec_cent_eta_pt: np.ndarray,
    pt_edges: np.ndarray,
    eta_edges: np.ndarray,
    hibin_slice: slice,
) -> dict[str, np.ndarray]:
    """Compute spectrum-weighted Loose / Nominal and Tight / Nominal track-selection ratios
    (AN-2023/081 Sec. 9.3 ONLY — zero non-AN pT-slope or HI-occupancy terms!).
    """
    pt_centers = 0.5 * (pt_edges[:-1] + pt_edges[1:])
    eta_centers = 0.5 * (eta_edges[:-1] + eta_edges[1:])
    exc_edges = [0.5, 1.0, 1.5, 2.0, 3.0, 50.0]

    def load_corr_map(sel: str) -> np.ndarray:
        if is_oo:
            p = REPO / f"trackCorrectionTables/OO2025/Eff_OO_2025_Hijing_MB_Centrality_fromHihfpf_NoPU_3D_{sel}_Official_18Nov2025.root"
            with uproot.open(p) as uf:
                eff = uf["hEff_3D"].values()
                fak = uf["hFak_3D"].values()
                mul = uf["hMul_3D"].values()
                sec = uf["hSec_3D"].values()
                ax_e = uf["hEff_3D"].axes[0].edges()
                ax_p = uf["hEff_3D"].axes[1].edges()
            valid = eff > 0.001
            den = np.where(valid, eff * (1.0 + mul), 1.0)
            corr3 = np.where(valid, (1.0 - fak) * (1.0 - sec) / den, 1.0)
            corr2 = np.mean(corr3[:, :, hibin_slice], axis=2)
            lookup_pt = np.minimum(pt_centers, 6.1)
        else:
            p = REPO / f"trackCorrectionTables/pp2024/Eff_ppref_2024_Pythia_QCD_pThat15_NopU_2D_{sel}_Official.root"
            with uproot.open(p) as uf:
                eff = uf["hEff_2D"].values()
                fak = uf["hFak_2D"].values()
                mul = uf["hMul_2D"].values()
                sec = uf["hSec_2D"].values()
                ax_e = uf["hEff_2D"].axes[0].edges()
                ax_p = uf["hEff_2D"].axes[1].edges()
            valid = eff > 0.001
            den = np.where(valid, eff * (1.0 + mul), 1.0)
            corr2 = np.where(valid, (1.0 - fak) * (1.0 - sec) / den, 1.0)
            lookup_pt = pt_centers

        ie = np.clip(np.searchsorted(ax_e, eta_centers, side="right") - 1, 0, corr2.shape[0] - 1)
        ip = np.clip(np.searchsorted(ax_p, lookup_pt, side="right") - 1, 0, corr2.shape[1] - 1)
        return corr2[np.ix_(ie, ip)]

    c_nom = load_corr_map("Nominal")
    c_loo = load_corr_map("Loose")
    c_tig = load_corr_map("Tight")

    eta_mask = np.abs(eta_centers) < 2.4
    w_ep = trk_spec_cent_eta_pt[eta_mask, :]
    c_nom_sub = np.where(c_nom[eta_mask, :] > 0, c_nom[eta_mask, :], 1.0)
    r_loo_ep = np.where(c_nom[eta_mask, :] > 0, c_loo[eta_mask, :] / c_nom_sub, 1.0)
    r_tig_ep = np.where(c_nom[eta_mask, :] > 0, c_tig[eta_mask, :] / c_nom_sub, 1.0)

    r_loo = np.ones(5, dtype=float)
    r_tig = np.ones(5, dtype=float)
    mom_n1 = np.ones(5, dtype=float)
    mom_n2 = np.ones(5, dtype=float)

    for m in range(5):
        pm = (pt_centers >= exc_edges[m]) & (pt_centers < exc_edges[m + 1])
        wm = w_ep[:, pm]
        wsum = float(np.sum(wm))
        if wsum > 0.0:
            r_loo[m] = float(np.sum(wm * r_loo_ep[:, pm]) / wsum)
            r_tig[m] = float(np.sum(wm * r_tig_ep[:, pm]) / wsum)
            wp_1d = np.sum(wm, axis=0)
            mom_n1[m] = float(np.sum(wp_1d * pt_centers[pm]))
            mom_n2[m] = float(np.sum(wp_1d * (pt_centers[pm] ** 2)))

    return {
        "Loose": r_loo,
        "Tight": r_tig,
        "mom_n1": mom_n1,
        "mom_n2": mom_n2,
    }


def apply_single_track_slice_reweighting(
    s_cum_counts_5: np.ndarray,
    r_trk_5: np.ndarray,
    mom_5: np.ndarray,
    t_idx_target: int,
) -> np.ndarray:
    exc = np.zeros_like(s_cum_counts_5)
    for m in range(4):
        exc[m] = s_cum_counts_5[m] - s_cum_counts_5[m + 1]
    exc[4] = s_cum_counts_5[4]

    w_pair = np.ones(5, dtype=float)
    for m in range(5):
        hi_w = mom_5[m:]
        r_hi = float(np.sum(hi_w * r_trk_5[m:]) / max(float(np.sum(hi_w)), 1e-30))
        w_pair[m] = r_trk_5[m] * r_hi

    out = np.zeros((11, 32), dtype=float)
    for m in range(t_idx_target, 5):
        out += w_pair[m] * exc[m]
    return np.maximum(0.0, out)


def build_pair_table_nominal_profiles(
    is_oo: bool,
    trk_spec_cent_eta_pt: np.ndarray,
    pt_edges: np.ndarray,
    power: int = 1,
    sanitize: bool = True,
    pair_root_override: Path | None = None,
) -> dict[str, np.ndarray]:
    """Load trackPairEfficiencyCorrection_{OO,pp}_Nominal_lowpt05.root nominal profiles
    c_close[c, jb, m_lo, dr] and c_indep[c, m_lo, dr] for AN-2023/081 Sec. 9.4
    pair-inefficiency variation (2 * single_track_variation * |1 - eff|).

    CloseToJet (t, a) cells are weighted by the stored per-jet-bin _genPairs * (pT_t * pT_a)^power
    fragmentation spectrum rather than the event-wide MB single-track spectrum, and sanitized
    with sanitize_run3_pair_ratio_32 (matching C++ EECRun3Pair::SanitizePairBins32) when sanitize=True.
    """
    from sanitizeLowPtWeightedPairTables import sanitize_run3_pair_ratio_32

    fname = (
        "trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root"
        if is_oo
        else "trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root"
    )
    if pair_root_override is not None:
        pair_root = Path(pair_root_override)
    else:
        cand_proj = REPO / "projected" / "pairEfficiency" / fname
        cand_inst = REPO / "trackCorrectionTables" / ("OO2025" if is_oo else "pp2024") / "pair" / "lowpt_weighted_20261202" / fname
        pair_root = cand_proj if cand_proj.is_file() else cand_inst

    pair_pt_edges = np.array([0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 20.0, 50.0, 100.0, 500.0], dtype=float)
    pt_rep = np.sqrt(pair_pt_edges[:-1] * np.minimum(pair_pt_edges[1:], 160.0))
    n_pair_pt = 12
    n_cent = 4 if is_oo else 1

    pt_centers = 0.5 * (pt_edges[:-1] + pt_edges[1:])
    w_cent_pt12 = np.zeros((n_cent, n_pair_pt), dtype=float)
    for c in range(n_cent):
        spec_1d = np.sum(trk_spec_cent_eta_pt[c], axis=0)
        for a in range(n_pair_pt):
            mask = (pt_centers >= pair_pt_edges[a]) & (pt_centers < min(pair_pt_edges[a + 1], 50.0))
            if np.any(mask):
                w_cent_pt12[c, a] = float(np.sum(spec_1d[mask] * (pt_centers[mask] ** power)))
            else:
                w_cent_pt12[c, a] = max(1e-6, w_cent_pt12[c, max(0, a - 1)] * 0.15)

    a_to_m = [0, 1, 2, 3] + [4] * 8
    uf = uproot.open(pair_root)
    dr_edges = np.asarray(uf["trackPairEfficiencyCorrection_C0T0A0"].axis().edges(), dtype=np.float64)

    ind_c = np.ones((n_cent, n_pair_pt, n_pair_pt, 32), dtype=float)
    ind_v = np.zeros((n_cent, n_pair_pt, n_pair_pt, 32), dtype=bool)

    for c in range(n_cent):
        for t in range(n_pair_pt):
            for a in range(t + 1):
                base = f"trackPairEfficiencyCorrection_C{c}T{t}A{a}"
                if base not in uf or (base + "_valid") not in uf:
                    continue
                rat = np.asarray(uf[base].values(), dtype=np.float64)
                val = np.asarray(uf[base + "_valid"].values(), dtype=np.float64)
                if sanitize:
                    gp_i = np.asarray(uf[base + "_genPairs"].values(), dtype=np.float64) if (base + "_genPairs") in uf else None
                    rp_i = np.asarray(uf[base + "_recoPairs"].values(), dtype=np.float64) if (base + "_recoPairs") in uf else None
                    rat, val_i = sanitize_run3_pair_ratio_32(rat, val, gp_i, rp_i, dr_edges)
                    ok = (val_i == 1) & np.isfinite(rat) & (rat > 0.0)
                    ind_c[c, t, a, ok] = 1.0 / rat[ok]
                    ind_v[c, t, a, ok] = True
                else:
                    ok = (val == 1.0) & np.isfinite(rat) & (rat > 0.0)
                    corr = np.where(ok, 1.0 / np.where(ok, rat, 1.0), np.nan)
                    ok = ok & (corr >= 0.2) & (corr <= 5.0)
                    ind_c[c, t, a, ok] = corr[ok]
                    ind_v[c, t, a, ok] = True

    c_indep_eff = np.ones((n_cent, 5, 32), dtype=float)
    for c in range(n_cent):
        for m in range(5):
            a_list = [a for a in range(n_pair_pt) if a_to_m[a] == m]
            num = np.zeros(32, dtype=float)
            den = 0.0
            for a in a_list:
                for t in range(a, n_pair_pt):
                    w_ta = w_cent_pt12[c, a] * w_cent_pt12[c, t] * (0.5 if t == a else 1.0)
                    c_vec = np.where(ind_v[c, t, a], ind_c[c, t, a], 1.0)
                    num += w_ta * c_vec
                    den += w_ta
            if den > 0.0:
                c_indep_eff[c, m] = num / den

    c_close_eff = np.ones((n_cent, 11, 5, 32), dtype=float)
    for c in range(n_cent):
        for jb in range(2, 10):
            j_up = JET_EDGES[jb + 1]
            for m in range(5):
                a_list = [a for a in range(n_pair_pt) if a_to_m[a] == m]
                num = np.zeros(32, dtype=float)
                den = np.zeros(32, dtype=float)
                fb_num = np.zeros(32, dtype=float)
                fb_den = 0.0
                for a in a_list:
                    for t in range(a, n_pair_pt):
                        if pair_pt_edges[t] + pair_pt_edges[a] >= j_up:
                            continue
                        base = f"trackPairEfficiencyCorrectionCloseToJet_C{c}T{t}A{a}J{jb}"
                        c_vec = np.where(ind_v[c, t, a], ind_c[c, t, a], 1.0).copy()
                        gp_c = np.asarray(uf[base + "_genPairs"].values(), dtype=np.float64) if (base + "_genPairs") in uf else None
                        rp_c = np.asarray(uf[base + "_recoPairs"].values(), dtype=np.float64) if (base + "_recoPairs") in uf else None
                        if base in uf and (base + "_valid") in uf:
                            rat_c = np.asarray(uf[base].values(), dtype=np.float64)
                            val_c = np.asarray(uf[base + "_valid"].values(), dtype=np.float64)
                            if sanitize:
                                rat_c, val_ci = sanitize_run3_pair_ratio_32(rat_c, val_c, gp_c, rp_c, dr_edges)
                                ok_c = (val_ci == 1) & np.isfinite(rat_c) & (rat_c > 0.0)
                                c_vec[ok_c] = 1.0 / rat_c[ok_c]
                            else:
                                ok_c = (val_c == 1.0) & np.isfinite(rat_c) & (rat_c > 0.0)
                                corr_c = np.where(ok_c, 1.0 / np.where(ok_c, rat_c, 1.0), np.nan)
                                ok_c = ok_c & (corr_c >= 0.2) & (corr_c <= 5.0)
                                c_vec[ok_c] = corr_c[ok_c]

                        w_pt_pow = float((pt_rep[t] * pt_rep[a]) ** power)
                        if gp_c is not None and float(np.sum(gp_c)) > 0.0:
                            w_vec = gp_c * w_pt_pow
                            num += w_vec * c_vec
                            den += w_vec
                            w_win_scalar = float(np.mean(gp_c[WIN])) * w_pt_pow
                            if w_win_scalar > 0.0:
                                fb_num += w_win_scalar * c_vec
                                fb_den += w_win_scalar
                        else:
                            w_mb = w_cent_pt12[c, a] * w_cent_pt12[c, t] * (0.5 if t == a else 1.0)
                            fb_num += w_mb * c_vec
                            fb_den += w_mb

                fallback_vec = (fb_num / fb_den) if fb_den > 0.0 else c_indep_eff[c, m]
                c_close_eff[c, jb, m] = np.where(den > 0.0, num / np.maximum(den, 1e-30), fallback_vec)
    uf.close()
    return {"c_close": c_close_eff, "c_indep": c_indep_eff}


def extract_jet_spec_q(u2: np.ndarray, jbins: list[int]) -> np.ndarray:
    u_sum = np.sum(u2[jbins, :], axis=0)
    q, _, _ = pr7.normalize_on_win(u_sum / DR_W, None, DR_W)
    return q


def compute_chi2_vs_theory(
    data_r_win: np.ndarray,
    cov_tot_win: np.ndarray,
    th_rl: list[float],
    th_ymid: list[float],
    th_ylo: list[float] | None = None,
    th_yhi: list[float] | None = None,
) -> dict:
    edges_w = DELTA_R_EDGES[WIN.start : WIN.stop + 1]
    rl_arr = np.asarray(th_rl, dtype=float)
    ym_arr = np.asarray(th_ymid, dtype=float)

    th_bin = np.zeros(N_WIN, dtype=float)
    th_err = np.zeros(N_WIN, dtype=float)
    has_band = th_ylo is not None and th_yhi is not None
    if has_band:
        hs_arr = 0.5 * np.abs(np.asarray(th_yhi, dtype=float) - np.asarray(th_ylo, dtype=float))

    valid_mask = np.zeros(N_WIN, dtype=bool)
    for i in range(N_WIN):
        lo, hi = edges_w[i], edges_w[i + 1]
        c_geom = math.sqrt(lo * hi)
        if c_geom < rl_arr[0] * 0.92 or c_geom > rl_arr[-1] * 1.08:
            continue
        valid_mask[i] = True
        sub_x = np.geomspace(max(lo, rl_arr[0]), min(hi, rl_arr[-1]), 9) if (hi > rl_arr[0] and lo < rl_arr[-1]) else np.array([np.clip(c_geom, rl_arr[0], rl_arr[-1])])
        th_bin[i] = float(np.mean(np.interp(np.log(sub_x), np.log(rl_arr), ym_arr)))
        if has_band:
            th_err[i] = float(np.mean(np.interp(np.log(sub_x), np.log(rl_arr), hs_arr)))

    idx = np.flatnonzero(valid_mask)
    ndof = int(len(idx))
    diff = data_r_win[idx] - th_bin[idx]
    cov_sub = cov_tot_win[np.ix_(idx, idx)] + np.diag(th_err[idx] ** 2)

    diag_var = np.maximum(np.diag(cov_sub), 1e-12)
    chi2_diag = float(np.sum((diff ** 2) / diag_var))

    evals, evecs = np.linalg.eigh(0.5 * (cov_sub + cov_sub.T))
    floor = max(1e-8, 1e-3 * float(np.max(evals)))
    keep = evals > floor
    inv_cov = (evecs[:, keep] * (1.0 / evals[keep])) @ evecs[:, keep].T
    eff_ndof = int(np.sum(keep))
    chi2_full = float(diff @ inv_cov @ diff)

    return {
        "ndof": ndof,
        "eff_rank_ndof": eff_ndof,
        "chi2_diag": round(chi2_diag, 3),
        "chi2_over_ndof_diag": round(chi2_diag / max(ndof, 1), 3),
        "chi2_full_cov": round(chi2_full, 3),
        "chi2_over_ndof_full_cov": round(chi2_full / max(eff_ndof, 1), 3),
    }


def main() -> int:
    t0 = time.monotonic()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261210)

    # 1. Verify prerequisite inputs & sole OO JEC file (L2Relative_AK4PF_OO_V1.txt)
    oomc_npz_path = OUT_DIR / "oomc_mixing_closure" / "oomc_mixing_lookup_closure_bundle.npz"
    oomc_json_path = OUT_DIR / "oomc_mixing_closure" / "oomc_mixing_lookup_closure_summary.json"
    blk_npz_path = OUT_DIR / "block_resampled_eta1p6_DATA_B50.npz"
    for req in (oomc_npz_path, oomc_json_path, blk_npz_path, OO_JEC_L2REL_PATH):
        if not req.is_file():
            raise FileNotFoundError(f"Missing prerequisite input: {req}")

    oomc_summary = json.loads(oomc_json_path.read_text())
    blk_npz = np.load(blk_npz_path)
    n_blocks = int(blk_npz["n_blocks"][0])
    oo_blocks = blk_npz["oo_blocks"]          # (50, 2, 4, 5, 11, 6, 32)
    pp_blocks = blk_npz["pp_blocks"]          # (50, 2, 1, 5, 11, 6, 32)
    oo_blk_ev = blk_npz["oo_block_events"]    # (50,)
    pp_blk_ev = blk_npz["pp_block_events"]    # (50,)
    print(f"[load] Loaded OOMC Section-8 closure & B={n_blocks} block arrays (OO events={oo_blk_ev.sum():,.0f}, pp events={pp_blk_ev.sum():,.0f})", flush=True)

    # 2. Evaluate Run-3 OO & pp JEC/JES profiles (split Shared ak4PF + OO-specific akCs4PF UE/flavor) & JER SF variations
    pt_l2_oo, c_l2_oo_mean, c_l2_oo_std = evaluate_oo_l2relative_eta_profile(OO_JEC_L2REL_PATH, eta_max=1.6)
    pt_jes_grid, d_jes_shared, d_jes_oo_ue, jes_meta = build_run3_jes_profiles(eta_max=1.6)
    jer_sf_oo_up, jer_sf_oo_dn = compute_jetmet_jer_rel_variation(True, eta_max=1.6)
    jer_sf_pp_up, jer_sf_pp_dn = compute_jetmet_jer_rel_variation(False, eta_max=1.6)
    l2_closure_fits = load_saved_l2relative_closure_points()
    bidir_nonclosure_audit = build_bidirectional_160toy_nonclosure_audit()
    print(
        f"[jec/jer] Run-3 split JES @50 GeV: shared={jes_meta['pt_eval_GeV']['50GeV']['shared_ppRef_ak4PF_pct']:.2f}%, "
        f"OO_UE(0-100%)={jes_meta['pt_eval_GeV']['50GeV']['OO_specific_UE_flavor_0to100_pct']:.2f}%, "
        f"OO_tot(0-100%)={jes_meta['pt_eval_GeV']['50GeV']['OO_total_0to100_pct']:.2f}%; "
        f"|eta|<1.6 JER SF up/dn: OO=({jer_sf_oo_up:.4f}, {jer_sf_oo_dn:.4f}), pp=({jer_sf_pp_up:.4f}, {jer_sf_pp_dn:.4f})",
        flush=True,
    )

    # 3. Extract measured 4D track spectrum & 8D run3PairCorrectionUsage from raw merged eta1p6 DATA
    print("[raw-data] Scanning 4D track & 8D run3PairCorrectionUsage from OO & ppRef eta1p6 merged ROOT files...", flush=True)
    oo_trk4, oo_pt_e, oo_eta_e, oo_pair_use = extract_raw_data_track_and_pair_usage(
        REPO / "data/OO/OODATA_lowpt05_eta1p6_cent100_merged.root", n_cent_expected=4
    )
    pp_trk4, pp_pt_e, pp_eta_e, pp_pair_use = extract_raw_data_track_and_pair_usage(
        REPO / "data/pp/ppDATA_ZeroBiasPlusForward0to16_71pct_lowpt05_eta1p6_merged.root", n_cent_expected=1
    )

    # 4. Build nominal pair-efficiency profiles for AN Sec. 9.4 close-pair variation
    print("[pair-eff] Building sanitized CloseToJet & jet-independent pair profiles for AN Sec. 9.4...", flush=True)
    oo_pair_prof_by_pw = {pw: build_pair_table_nominal_profiles(True, oo_trk4, oo_pt_e, power=pw) for pw in (1, 2)}
    pp_pair_prof_by_pw = {pw: build_pair_table_nominal_profiles(False, pp_trk4, pp_pt_e, power=pw) for pw in (1, 2)}

    # 5. Open projected DATA & MC response ROOT files (no noPileupFilter systematic input!)
    data_files = {}
    mc_files = {}
    input_hashes = {
        "oomc_closure_bundle": sha256_file(oomc_npz_path),
        "block_B50_npz": sha256_file(blk_npz_path),
        "oo_jec_l2relative": sha256_file(OO_JEC_L2REL_PATH),
    }

    for pw in (1, 2):
        p_oo_nc_w = REPO / f"projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_noCentSel_n{pw}_projected.root"
        p_oo_4b_w = REPO / f"projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n{pw}_projected.root"
        p_oo_nc_npu = REPO / f"projected/DATA/OO_DATA_lowpt05_eta1p6_noPileupFilter_noCentSel_n{pw}_projected.root"
        p_oo_4b_npu = REPO / f"projected/DATA/OO_DATA_lowpt05_eta1p6_noPileupFilter_cent0to100_n{pw}_projected.root"
        p_pp_w = REPO / f"projected/DATA/pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n{pw}_projected.root"
        for tag_f, pf in [
            (f"OO_noCentSel_n{pw}", p_oo_nc_w),
            (f"OO_4bin_n{pw}", p_oo_4b_w),
            (f"OO_noCentSel_noPU_n{pw}", p_oo_nc_npu),
            (f"OO_4bin_noPU_n{pw}", p_oo_4b_npu),
            (f"pp_n{pw}", p_pp_w),
        ]:
            data_files[tag_f] = uproot.open(pf)
            input_hashes[tag_f] = sha256_file(pf)

        for sys_k, dir_k in [("OO_noCentSel", "MC_responses_signal_noCentSel"), ("OO_4bin", "MC_responses_signal"), ("pp", "MC_responses_signal")]:
            pref = "OO" if sys_k.startswith("OO") else "pp"
            for var_k in ("dataMatched", "pythiaPrior"):
                pm = REPO / "projected" / dir_k / f"{pref}_lowpt_wgen_{var_k}_n{pw}.root"
                mc_files[f"{sys_k}_{var_k}_n{pw}"] = uproot.open(pm)
                input_hashes[f"MC_{sys_k}_{var_k}_n{pw}"] = sha256_file(pm)

    # Precompute 1D jet-response fit kernels (dataMatched & pythiaPrior) and AN Sec. 9.3 track-selection tables
    jet_kernels = {}
    trk_sel_tables = {}
    for sys_name, ch_key, _, is_nc, _, mc_c_tag, blk_c_sl, hibin_sl, _ in CHANNEL_SPECS:
        mc_prefix = "OO_noCentSel" if is_nc else ("OO_4bin" if sys_name == "OO" else "pp")
        f_mc_dm1 = mc_files[f"{mc_prefix}_dataMatched_n1"]
        f_mc_py1 = mc_files[f"{mc_prefix}_pythiaPrior_n1"]
        M1_dm = f_mc_dm1[f"oneDimensionalJetPtUnfoldingResponse/oneDimensionalJetPtUnfoldingResponse_{mc_c_tag}"].values()
        T1_dm = f_mc_dm1[f"oneDimensionalJetPtUnfoldingTruth/oneDimensionalJetPtUnfoldingTruth_{mc_c_tag}"].values()
        M1_py = f_mc_py1[f"oneDimensionalJetPtUnfoldingResponse/oneDimensionalJetPtUnfoldingResponse_{mc_c_tag}"].values()
        T1_py = f_mc_py1[f"oneDimensionalJetPtUnfoldingTruth/oneDimensionalJetPtUnfoldingTruth_{mc_c_tag}"].values()
        jet_kernels[ch_key] = (
            fit_1d_jet_response_kernel(M1_dm, T1_dm),
            M1_dm,
            T1_dm,
            fit_1d_jet_response_kernel(M1_py, T1_py),
            M1_py,
            T1_py,
        )

        if sys_name == "OO":
            trk_spec_2d = np.sum(oo_trk4[blk_c_sl], axis=0)
            trk_sel_tables[ch_key] = eval_track_selection_table_ratios(True, trk_spec_2d, oo_pt_e, oo_eta_e, hibin_sl)
        else:
            trk_sel_tables[ch_key] = eval_track_selection_table_ratios(False, pp_trk4[0], pp_pt_e, pp_eta_e, hibin_sl)

    # Precompute OOMC per-1%-centrality 2D conditional migration slopes dP_cent[pw, t_idx] for AN Sec. 9.1.1 centralityShift (+-2%)
    oomc_cent_slopes: dict[tuple[str, int, int], np.ndarray] = {}
    for pw in (1, 2):
        f_oo4 = mc_files[f"OO_4bin_dataMatched_n{pw}"]
        for t_idx, _, _ in TRACK_EVAL_ORDER:
            P_c_list = []
            for ci in range(3):
                Ad_c, _, T2_c, _, _ = pr7.extract_diag_mc(f_oo4, f"C{ci}T{t_idx}")
                T2_c = np.maximum(T2_c, Ad_c.sum(axis=0))
                P_c = np.where(T2_c[None, :, :] > 0, Ad_c / np.maximum(T2_c[None, :, :], 1e-30), 0.0)
                P_c_list.append(P_c)
            # Jet-yield-weighted mean centrality centers: C0(0-30%)~11%, C1(30-50%)~39%, C2(50-90%)~64%
            dP_01 = (P_c_list[1] - P_c_list[0]) / 28.0
            dP_12 = (P_c_list[2] - P_c_list[1]) / 25.0
            oomc_cent_slopes[("C0-30", pw, t_idx)] = dP_01
            oomc_cent_slopes[("C30-50", pw, t_idx)] = 0.5 * (dP_01 + dP_12)
            oomc_cent_slopes[("C50-90", pw, t_idx)] = dP_12
            # Inclusive OO 0-100% (noCentSel) applies no centrality boundary selection (0 events outside hiBin 0..199;
            # 90-100% holds 0.07% of jets >30 GeV so +-2% HF anchor/MB efficiency shift is <0.002%): kCentralityShift = 0.
            oomc_cent_slopes[("noCentSel", pw, t_idx)] = np.zeros_like(dP_01)

    oomc_mc_bkg_residuals = load_oomc_mixed_cone_shape_residuals()
    u_pp_nom_cache: dict[tuple[int, int], np.ndarray] = {}

    # ==========================================================================
    # 6. Master Channel x Power x TrackThreshold Evaluation Loop
    # ==========================================================================
    n_mc_rand = 50  # Exact AN-2023/081 Sec. 9.1.6 response randomization count
    store = {}
    npz_out = {
        "dr_edges": DELTA_R_EDGES,
        "jet_edges": JET_EDGES,
        "oo_l2rel_pt_raw_grid": pt_l2_oo,
        "oo_l2rel_c_mean": c_l2_oo_mean,
        "oo_l2rel_c_eta_std": c_l2_oo_std,
        "pt_jes_grid": pt_jes_grid,
        "d_jes_shared": d_jes_shared,
        "d_jes_oo_ue_noCentSel": d_jes_oo_ue["noCentSel"],
        "d_jes_oo_ue_C0_30": d_jes_oo_ue["C0-30"],
        "d_jes_oo_ue_C30_50": d_jes_oo_ue["C30-50"],
        "d_jes_oo_ue_C50_90": d_jes_oo_ue["C50-90"],
    }
    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "systematics_policy": "AN2023_081_v13_and_AN26_XXX_PRE_mode_4Fixes",
        "oo_jec_file": "jetEnergyCorrections/L2Relative_AK4PF_OO_V1.txt",
        "jes_run3_split_model": jes_meta,
        "excluded_per_AN2023_081_v13": {
            "signalToBackgroundRatio": "AN-26-XXX PRE mode (fIsRelevant[1][kSignalToBackgroundRatio]=false): pre-unfolding mixed-cone subtraction eliminates the Run-2 post-unfolding K(pT^jet) signal-to-background adjustment and its associated systematic",
            "trackEfficiency": "AN Sec. 9.2 (kSkipped / fIsRelevant=false): uniform single-track efficiency scale cancels identically in [0.008, 0.39] unit-area normalization",
            "monteCarloNonClosure": "AN Sec. 9.6 & AN-26-XXX: bidirectional 160-toy full-chain event-mixing + 2D Subevent=0 closure demonstrates max single-direction |bias| <= 0.52 pp (40-60 GeV) / <= 0.91 pp (30-200 GeV) and bidirectional residual <= 0.48% (< 0.5%) across 30-200 GeV, fully covered by kMonteCarloStatistics + Mixed-Cone kBackgroundSubtraction without double-counting",
            "non_AN_sources_removed": ["pileup", "pair_table_MC_bootstrap", "close_boost_hit_merging", "CloseToJet_vs_jet_indep", "track_pT_slope", "HI_occupancy_tilt", "double_prior_envelope", "biased_Perp_vs_Mix_background"],
        },
        "bidirectional_160toy_fullchain_nonclosure_audit": bidir_nonclosure_audit,
        "injet_dr_prior_statcomm_check": {},
        "canonical_sources": SOURCE_METADATA,
        "eta_jet_cut": 1.6,
        "n_blocks": n_blocks,
        "n_mc_response_randomizations": n_mc_rand,
        "oo_selected_events_withPileupFilter": int(round(float(oo_blk_ev.sum()))),
        "pp_selected_events_ZeroBias0to16_71pct": int(round(float(pp_blk_ev.sum()))),
        "jer_eta1p6_sf_variation": {
            "OO_up_over_nom": round(jer_sf_oo_up, 5),
            "OO_dn_over_nom": round(jer_sf_oo_dn, 5),
            "pp_up_over_nom": round(jer_sf_pp_up, 5),
            "pp_dn_over_nom": round(jer_sf_pp_dn, 5),
        },
        "oo_l2relative_eta1p6_profile": {
            f"{int(p)}GeV_raw": {
                "mean_L2Relative_factor": round(float(np.interp(p, pt_l2_oo, c_l2_oo_mean)), 5),
                "eta_spread_pct": round(float(100.0 * np.interp(p, pt_l2_oo, c_l2_oo_std / np.maximum(c_l2_oo_mean, 1e-12))), 3),
            }
            for p in (20, 30, 40, 50, 70, 100, 150)
        },
        "saved_l2relative_closure_fits": l2_closure_fits,
        "track_selection_slice_ratios": {
            ch_k: {k: [round(float(x), 5) for x in v] for k, v in trk_sel_tables[ch_k].items() if not k.startswith("mom_")}
            for ch_k in trk_sel_tables
        },
        "input_manifest_sha256": input_hashes,
        "channels": {},
        "block_covariance_diagnostics": {},
        "ratios": {},
        "theory_chi2_comparisons": {},
    }

    print("[eval] Evaluating nominal unfolding, B=50 block covariances, and canonical 10 AN-2023/081 systematic sources...", flush=True)
    for sys_name, ch_key, ch_lbl, is_nc, data_c_idx, mc_c_tag, blk_c_sl, _, _ in CHANNEL_SPECS:
        is_oo = sys_name == "OO"
        summary["channels"][ch_key] = {"label": ch_lbl, "system": sys_name}
        summary["block_covariance_diagnostics"][ch_key] = {}
        mc_prefix = "OO_noCentSel" if is_nc else ("OO_4bin" if is_oo else "pp")
        data_prefix = "OO_noCentSel" if is_nc else ("OO_4bin" if is_oo else "pp")
        (alphas_dm, mus_dm, sigmas_dm), M1_dm, _, (alphas_py, _, _), M1_py, _ = jet_kernels[ch_key]
        trk_ratios = trk_sel_tables[ch_key]

        blk_src = oo_blocks[:, :, blk_c_sl].sum(axis=2) if is_oo else pp_blocks[:, :, 0]
        blk_ev = oo_blk_ev if is_oo else pp_blk_ev
        ev_frac = blk_ev / np.sum(blk_ev)

        if is_oo:
            pair_use_ch = oo_pair_use[:, blk_c_sl]
            c_weights = np.array([0.74, 0.18, 0.08, 0.0007])[blk_c_sl]
            c_weights /= np.sum(c_weights)
        else:
            pair_use_ch = pp_pair_use[:, 0:1]
            c_weights = None

        for pw in (1, 2):
            if is_oo:
                c_close_ch = np.tensordot(c_weights, oo_pair_prof_by_pw[pw]["c_close"][blk_c_sl], axes=(0, 0))
                c_indep_ch = np.tensordot(c_weights, oo_pair_prof_by_pw[pw]["c_indep"][blk_c_sl], axes=(0, 0))
            else:
                c_close_ch = pp_pair_prof_by_pw[pw]["c_close"][0]
                c_indep_ch = pp_pair_prof_by_pw[pw]["c_indep"][0]
            f_data_w = data_files[f"{data_prefix}_n{pw}"]
            f_data_npu = data_files[f"{data_prefix}_noPU_n{pw}"] if is_oo else None
            f_mc_dm = mc_files[f"{mc_prefix}_dataMatched_n{pw}"]
            f_mc_py = mc_files[f"{mc_prefix}_pythiaPrior_n{pw}"]

            ch_all_t = [pr7.load_data_channel(f_data_w, data_c_idx, m, DR_W) for m in range(5)]
            ch_npu_all_t = [pr7.load_data_channel(f_data_npu, data_c_idx, m, DR_W) for m in range(5)] if is_oo else None
            s_cum_5 = np.stack([ch_all_t[m]["s_reco2_counts"] for m in range(5)], axis=0)
            raw_cum_5 = np.stack([ch_all_t[m]["raw2_d"] * DR_W[None, :] for m in range(5)], axis=0)
            jm_cum_5 = np.stack([0.5 * (ch_all_t[m]["jm1_d"] + ch_all_t[m]["jm2_d"]) * DR_W[None, :] for m in range(5)], axis=0)
            mm_same_cum_5 = np.stack([0.5 * (ch_all_t[m]["m11_d"] + ch_all_t[m]["m22_d"]) * DR_W[None, :] for m in range(5)], axis=0)
            m12_cum_5 = np.stack([ch_all_t[m]["m12_d"] * DR_W[None, :] for m in range(5)], axis=0)

            raw_exc_5 = np.array([raw_cum_5[m] - (raw_cum_5[m + 1] if m < 4 else 0.0) for m in range(5)])
            mm_same_exc_5 = np.array([mm_same_cum_5[m] - (mm_same_cum_5[m + 1] if m < 4 else 0.0) for m in range(5)])
            jm_minus_m12_exc_5 = np.array([(jm_cum_5[m] - m12_cum_5[m]) - ((jm_cum_5[m + 1] - m12_cum_5[m + 1]) if m < 4 else 0.0) for m in range(5)])

            use_pw = pair_use_ch[pw - 1].sum(axis=0)
            use_same_tot = np.sum(use_pw[:, :, 0, :, :], axis=2)
            f_close_use = np.where(use_same_tot > 0, use_pw[:, :, 0, 1, :] / np.maximum(use_same_tot, 1e-30), 0.90)
            f_indep_use = np.where(use_same_tot > 0, use_pw[:, :, 0, 2, :] / np.maximum(use_same_tot, 1e-30), 0.10)

            # Store T2p0 relative background uncertainty per JetSpec for AN Sec. 9.5 n=1, pT^trk < 2 GeV cap
            rel_bkg_T2p0: dict[str, np.ndarray] = {}

            for t_idx, _, t_tag in TRACK_EVAL_ORDER:
                ch_d = ch_all_t[t_idx]
                s_nom = ch_d["s_reco2_counts"]
                cov_thn_pre = ch_d["cov_pre"]

                Ad_dm, Adv_dm, T2_dm, T2v_dm, _ = pr7.extract_diag_mc(f_mc_dm, f"{mc_c_tag}T{t_idx}")
                T2_dm = np.maximum(T2_dm, Ad_dm.sum(axis=0))
                Ad_py, _, T2_py, _, _ = pr7.extract_diag_mc(f_mc_py, f"{mc_c_tag}T{t_idx}")
                T2_py = np.maximum(T2_py, Ad_py.sum(axis=0))

                u_nom, _, dU_counts = pr7.compute_unfolded_jacobian_and_cov(
                    Ad_dm, T2_dm, s_nom, cov_thn_pre, DR_W, n_iter=5, jbins=[3, 4, 5, 6, 7]
                )
                if not is_oo:
                    u_pp_nom_cache[(pw, t_idx)] = u_nom.copy()

                # --- Empirical B=50 Joint Event/Donor Block-Resampled Statistical Covariances ---
                blk_ct = blk_src[:, pw - 1, t_idx, :, :, :]
                blk_R = blk_ct[:, :, 0, :]
                blk_B = 0.5 * (blk_ct[:, :, 1, :] + blk_ct[:, :, 3, :]) + 0.5 * (blk_ct[:, :, 2, :] + blk_ct[:, :, 5, :]) - blk_ct[:, :, 4, :]
                blk_Y = blk_R - blk_B

                R_tot = np.sum(blk_R, axis=0)
                raw_check_diff = float(
                    np.max(np.abs(R_tot[3:8, WIN] - raw_cum_5[t_idx, 3:8, WIN]) / np.maximum(raw_cum_5[t_idx, 3:8, WIN], 1e-30))
                )
                if raw_check_diff > 1e-3:
                    raise RuntimeError(f"Block sum vs merged Raw mismatch ({ch_key} n={pw} {t_tag}): max rel diff = {raw_check_diff}")
                B_tot = np.sum(blk_B, axis=0)
                Y_tot = R_tot - B_tot
                res_R = blk_R - ev_frac[:, None, None] * R_tot[None, :, :]
                res_B = blk_B - ev_frac[:, None, None] * B_tot[None, :, :]
                res_Y = blk_Y - ev_frac[:, None, None] * Y_tot[None, :, :]

                fac_b = n_blocks / (n_blocks - 1.0)
                var_R_blk = fac_b * np.sum(res_R ** 2, axis=0)
                var_B_blk = fac_b * np.sum(res_B ** 2, axis=0)
                cov_RB_blk = fac_b * np.sum(res_R * res_B, axis=0)
                rho_RB_blk = np.where((var_R_blk > 0) & (var_B_blk > 0), cov_RB_blk / np.sqrt(np.maximum(var_R_blk * var_B_blk, 1e-30)), 0.0)

                u_jk = np.zeros((n_blocks, 11, 32), dtype=float)
                for b in range(n_blocks):
                    u_jk[b] = pr7.bayes_unfold_diag(Ad_dm, T2_dm, np.maximum(0.0, s_nom - blk_Y[b]), n_iter=5)

                w_boot_blk = rng.gamma(shape=1.0, scale=1.0, size=(120, n_blocks))
                w_boot_blk /= np.mean(w_boot_blk, axis=1, keepdims=True)
                u_boot_sample = np.stack([
                    pr7.bayes_unfold_diag(Ad_dm, T2_dm, np.maximum(0.0, s_nom + np.tensordot(w_boot_blk[m_b] - 1.0, res_Y, axes=(0, 0))), n_iter=5)
                    for m_b in range(120)
                ], axis=0)

                # ==============================================================
                # Canonical 10 AN-2023/081 v13 Systematic Variations
                # ==============================================================

                # 1. jetEnergyResolution (AN Sec. 9.1.1: centrality-independent JER SF up/down)
                jer_up_sf = jer_sf_oo_up if is_oo else jer_sf_pp_up
                jer_dn_sf = jer_sf_oo_dn if is_oo else jer_sf_pp_dn
                Ad_jer_up, T2_jer_up = build_shifted_2d_response(Ad_dm, T2_dm, alphas_dm, mus_dm, sigmas_dm, jer_sf=jer_up_sf)
                Ad_jer_dn, T2_jer_dn = build_shifted_2d_response(Ad_dm, T2_dm, alphas_dm, mus_dm, sigmas_dm, jer_sf=jer_dn_sf)
                u_jer_up = pr7.bayes_unfold_diag(Ad_jer_up, T2_jer_up, s_nom, n_iter=5)
                u_jer_dn = pr7.bayes_unfold_diag(Ad_jer_dn, T2_jer_dn, s_nom, n_iter=5)

                # 2. jetEnergyCorrection (AN Sec. 9.1.2 & Fix A: Run-3 L2Rel+L2Res split into orthogonal Shared ak4PF & OO-specific akCs4PF UE+flavor)
                Ad_jes_sh_up, T2_jes_sh_up = build_shifted_2d_response(
                    Ad_dm, T2_dm, alphas_dm, mus_dm, sigmas_dm, pt_jes_grid=pt_jes_grid, d_jes_grid=d_jes_shared, jes_sign=+1.0
                )
                Ad_jes_sh_dn, T2_jes_sh_dn = build_shifted_2d_response(
                    Ad_dm, T2_dm, alphas_dm, mus_dm, sigmas_dm, pt_jes_grid=pt_jes_grid, d_jes_grid=d_jes_shared, jes_sign=-1.0
                )
                u_jes_sh_up = pr7.bayes_unfold_diag(Ad_jes_sh_up, T2_jes_sh_up, s_nom, n_iter=5)
                u_jes_sh_dn = pr7.bayes_unfold_diag(Ad_jes_sh_dn, T2_jes_sh_dn, s_nom, n_iter=5)
                if is_oo:
                    Ad_jes_ue_up, T2_jes_ue_up = build_shifted_2d_response(
                        Ad_dm, T2_dm, alphas_dm, mus_dm, sigmas_dm, pt_jes_grid=pt_jes_grid, d_jes_grid=d_jes_oo_ue[ch_key], jes_sign=+1.0
                    )
                    Ad_jes_ue_dn, T2_jes_ue_dn = build_shifted_2d_response(
                        Ad_dm, T2_dm, alphas_dm, mus_dm, sigmas_dm, pt_jes_grid=pt_jes_grid, d_jes_grid=d_jes_oo_ue[ch_key], jes_sign=-1.0
                    )
                    u_jes_ue_up = pr7.bayes_unfold_diag(Ad_jes_ue_up, T2_jes_ue_up, s_nom, n_iter=5)
                    u_jes_ue_dn = pr7.bayes_unfold_diag(Ad_jes_ue_dn, T2_jes_ue_dn, s_nom, n_iter=5)
                else:
                    u_jes_ue_up = u_nom.copy()
                    u_jes_ue_dn = u_nom.copy()

                # 3. unfoldingTruth (AN Sec. 9.1.3 & Fix C: 1D PYTHIA8 spectrum prior w_gen->raw + OO in-jet Delta-r truth prior check)
                u_py = pr7.bayes_unfold_diag(Ad_py, T2_py, s_nom, n_iter=5)
                if is_oo:
                    Ad_injet, T2_injet = build_injet_dr_prior_reweighted_response(Ad_dm, T2_dm, u_nom, u_pp_nom_cache[(pw, t_idx)])
                    u_injet = pr7.bayes_unfold_diag(Ad_injet, T2_injet, s_nom, n_iter=5)
                else:
                    u_injet = u_nom.copy()

                # 4. unfoldingIterations (AN Sec. 9.1.5: N_iter = 4, 6 vs nominal 5)
                u_it4 = pr7.bayes_unfold_diag(Ad_dm, T2_dm, s_nom, n_iter=4)
                u_it6 = pr7.bayes_unfold_diag(Ad_dm, T2_dm, s_nom, n_iter=6)

                # 5. signalToBackgroundRatio (Disabled in Run-3 PRE mode: pre-unfolding subtraction eliminates post-unfolding K(pT^jet) adjustment)
                u_sb_up = u_nom.copy()
                u_sb_dn = u_nom.copy()

                # 6. centralityShift (AN Sec. 9.1.1: +-2% centrality shift on HI centrality-selected slices ONLY; 0 for OO 0-100% noCentSel and ppRef)
                if is_oo and not is_nc:
                    dP_c = oomc_cent_slopes[(ch_key, pw, t_idx)]
                    P_nom = np.where(T2_dm[None, :, :] > 0, Ad_dm / np.maximum(T2_dm[None, :, :], 1e-30), 0.0)
                    Ad_cs_up = np.clip(P_nom + 2.0 * dP_c, 0.0, 1.0) * T2_dm[None, :, :]
                    Ad_cs_dn = np.clip(P_nom - 2.0 * dP_c, 0.0, 1.0) * T2_dm[None, :, :]
                    Ad_cs_up[:2, :, :] = 0.0
                    Ad_cs_dn[:2, :, :] = 0.0
                    u_cs_up = pr7.bayes_unfold_diag(Ad_cs_up, np.maximum(T2_dm, Ad_cs_up.sum(axis=0)), s_nom, n_iter=5)
                    u_cs_dn = pr7.bayes_unfold_diag(Ad_cs_dn, np.maximum(T2_dm, Ad_cs_dn.sum(axis=0)), s_nom, n_iter=5)
                else:
                    u_cs_up = u_nom.copy()
                    u_cs_dn = u_nom.copy()

                # 7. trackSelection (AN Sec. 9.3: Loose & Tight selections with corresponding tracking tables ONLY)
                mom_pw = trk_ratios["mom_n1"] if pw == 1 else trk_ratios["mom_n2"]
                u_trk_loo = pr7.bayes_unfold_diag(Ad_dm, T2_dm, apply_single_track_slice_reweighting(s_cum_5, trk_ratios["Loose"], mom_pw, t_idx), n_iter=5)
                u_trk_tig = pr7.bayes_unfold_diag(Ad_dm, T2_dm, apply_single_track_slice_reweighting(s_cum_5, trk_ratios["Tight"], mom_pw, t_idx), n_iter=5)

                # 8. trackPairEfficiency (AN Sec. 9.4: 2 * a_trk * |1 - eff| ONLY — 10% HI, 4.4% pp)
                a_trk_an = 0.05 if is_oo else 0.022
                c_close_mjd = np.transpose(c_close_ch, (1, 0, 2))
                c_indep_mjd = c_indep_ch[:, None, :]
                f_unity = np.maximum(0.0, 1.0 - f_close_use - f_indep_use)
                c_raw_nom = f_close_use * c_close_mjd + f_indep_use * c_indep_mjd + f_unity * 1.0

                eff_raw = 1.0 / np.maximum(c_raw_nom, 0.2)
                delta_eff_raw = 2.0 * a_trk_an * np.abs(1.0 - eff_raw)
                mult_raw_up = (1.0 / np.maximum(eff_raw - delta_eff_raw, 0.15)) / np.maximum(c_raw_nom, 1e-12)
                mult_raw_dn = (1.0 / (eff_raw + delta_eff_raw)) / np.maximum(c_raw_nom, 1e-12)

                eff_ind = 1.0 / np.maximum(c_indep_ch, 0.2)
                delta_eff_ind = 2.0 * a_trk_an * np.abs(1.0 - eff_ind)
                mult_ind_up = ((1.0 / np.maximum(eff_ind - delta_eff_ind, 0.15)) / np.maximum(c_indep_ch, 1e-12))[:, None, :]
                mult_ind_dn = ((1.0 / (eff_ind + delta_eff_ind)) / np.maximum(c_indep_ch, 1e-12))[:, None, :]

                def build_pair_varied_s(m_raw: np.ndarray, m_ind: np.ndarray) -> np.ndarray:
                    return np.maximum(
                        0.0,
                        np.sum(raw_exc_5[t_idx:] * m_raw[t_idx:] - (jm_minus_m12_exc_5[t_idx:] + mm_same_exc_5[t_idx:] * m_ind[t_idx:]), axis=0),
                    )

                u_pair_up = pr7.bayes_unfold_diag(Ad_dm, T2_dm, build_pair_varied_s(mult_raw_up, mult_ind_up), n_iter=5)
                u_pair_dn = pr7.bayes_unfold_diag(Ad_dm, T2_dm, build_pair_varied_s(mult_raw_dn, mult_ind_dn), n_iter=5)

                # 9. backgroundSubtraction (AN Sec. 9.5 & Fix B: 5-term Mixed-Cone MC closure |B_mix - B_true| + NoPU/WithPU donor pool & matching tolerance)
                s_bkg_mc, s_bkg_donor = build_mixed_cone_varied_counts(
                    is_oo,
                    ch_d,
                    ch_npu_all_t[t_idx] if (is_oo and ch_npu_all_t is not None) else None,
                    oomc_mc_bkg_residuals[(ch_key, pw, t_idx)] if is_oo else None,
                )
                u_bkg_mc = pr7.bayes_unfold_diag(Ad_dm, T2_dm, s_bkg_mc, n_iter=5)
                u_bkg_donor = pr7.bayes_unfold_diag(Ad_dm, T2_dm, s_bkg_donor, n_iter=5)

                # 10. monteCarloStatistics (AN Sec. 9.1.6: std across 50 coherent Gaussian randomizations of response + miss)
                u_mc_reps = np.zeros((n_mc_rand, 11, 32), dtype=float)
                sd_Ad = np.sqrt(np.maximum(0.0, Adv_dm))
                miss_nom = np.maximum(0.0, T2_dm - Ad_dm.sum(axis=0))
                sd_miss = np.sqrt(np.maximum(0.0, T2v_dm - Adv_dm.sum(axis=0)))
                for r_i in range(n_mc_rand):
                    Ad_r = np.maximum(0.0, Ad_dm + rng.standard_normal(Ad_dm.shape) * sd_Ad)
                    Ad_r[:2, :, :] = 0.0
                    miss_r = np.maximum(0.0, miss_nom + rng.standard_normal(miss_nom.shape) * sd_miss)
                    T2_r = np.maximum(Ad_r.sum(axis=0) + miss_r, Ad_r.sum(axis=0))
                    u_mc_reps[r_i] = pr7.bayes_unfold_diag(Ad_r, T2_r, s_nom, n_iter=5)

                # ==============================================================
                # Extract per-JetSpec (J3, J4, J5, J6, J7, AND J45 = 40-80 GeV)
                # ==============================================================
                ch_t_rec = f"n{pw}__{t_tag}"
                summary["channels"][ch_key][ch_t_rec] = {}
                summary["block_covariance_diagnostics"][ch_key][ch_t_rec] = {}

                for j_key, j_bins, j_lbl, _ in JET_SPECS:
                    q_nom = extract_jet_spec_q(u_nom, j_bins)

                    # Analytical THnSparseD covariance
                    J_sum = np.zeros((32, pr7.N_FLAT), dtype=float)
                    for jt in j_bins:
                        for jr in range(2, pr7.N_JET):
                            for b_dr in range(32):
                                J_sum[b_dr, jr * 32 + b_dr] += dU_counts[jt, jr, b_dr] / DR_W[b_dr]
                    cov_dens_thn = J_sum @ cov_thn_pre @ J_sum.T
                    _, cov_q_thn, _ = pr7.normalize_on_win(np.sum(u_nom[j_bins], axis=0) / DR_W, 0.5 * (cov_dens_thn + cov_dens_thn.T), DR_W)
                    stat_thn = np.sqrt(np.maximum(0.0, np.diag(cov_q_thn)))

                    # Empirical B=50 Delete-1 Block-Jackknife covariance
                    q_jk = np.array([extract_jet_spec_q(u_jk[b], j_bins) for b in range(n_blocks)])
                    q_jk_mean = np.mean(q_jk, axis=0, keepdims=True)
                    cov_q_jk = ((n_blocks - 1.0) / n_blocks) * ((q_jk - q_jk_mean).T @ (q_jk - q_jk_mean))
                    stat_blk = np.sqrt(np.maximum(0.0, np.diag(cov_q_jk)))

                    q_bt = np.array([extract_jet_spec_q(u_boot_sample[m_b], j_bins) for m_b in range(u_boot_sample.shape[0])])
                    stat_boot = np.std(q_bt, axis=0, ddof=1)

                    sd_thn_safe = np.maximum(stat_thn, 1e-30)
                    corr_thn = cov_q_thn / np.outer(sd_thn_safe, sd_thn_safe)
                    cov_q_blk_reg = 0.85 * cov_q_jk + 0.15 * (corr_thn * np.outer(stat_blk, stat_blk))

                    # Signed & symmetric envelopes for all active Run-3 PRE-mode AN sources
                    dq_jer_up = extract_jet_spec_q(u_jer_up, j_bins) - q_nom
                    dq_jer_dn = extract_jet_spec_q(u_jer_dn, j_bins) - q_nom
                    sy_jer = np.maximum(np.abs(dq_jer_up), np.abs(dq_jer_dn))

                    dq_jes_sh_up = extract_jet_spec_q(u_jes_sh_up, j_bins) - q_nom
                    dq_jes_sh_dn = extract_jet_spec_q(u_jes_sh_dn, j_bins) - q_nom
                    dq_jes_ue_up = extract_jet_spec_q(u_jes_ue_up, j_bins) - q_nom
                    dq_jes_ue_dn = extract_jet_spec_q(u_jes_ue_dn, j_bins) - q_nom
                    sy_jes_sh = np.maximum(np.abs(dq_jes_sh_up), np.abs(dq_jes_sh_dn))
                    sy_jes_ue = np.maximum(np.abs(dq_jes_ue_up), np.abs(dq_jes_ue_dn)) if is_oo else np.zeros(32, dtype=float)
                    sy_jec = np.hypot(sy_jes_sh, sy_jes_ue)

                    dq_py = extract_jet_spec_q(u_py, j_bins) - q_nom
                    dq_injet = extract_jet_spec_q(u_injet, j_bins) - q_nom
                    sy_prior = np.hypot(dq_py, dq_injet)

                    dq_it4 = extract_jet_spec_q(u_it4, j_bins) - q_nom
                    dq_it6 = extract_jet_spec_q(u_it6, j_bins) - q_nom
                    sy_iter = np.maximum(np.abs(dq_it4), np.abs(dq_it6))

                    dq_sb_up = np.zeros(32, dtype=float)
                    dq_sb_dn = np.zeros(32, dtype=float)
                    sy_sb = np.zeros(32, dtype=float)

                    dq_cs_up = extract_jet_spec_q(u_cs_up, j_bins) - q_nom
                    dq_cs_dn = extract_jet_spec_q(u_cs_dn, j_bins) - q_nom
                    sy_cs = np.maximum(np.abs(dq_cs_up), np.abs(dq_cs_dn)) if is_oo else np.zeros(32, dtype=float)

                    dq_trk_loo = extract_jet_spec_q(u_trk_loo, j_bins) - q_nom
                    dq_trk_tig = extract_jet_spec_q(u_trk_tig, j_bins) - q_nom
                    sy_trk_sel = np.maximum(np.abs(dq_trk_loo), np.abs(dq_trk_tig))

                    dq_pair_up = extract_jet_spec_q(u_pair_up, j_bins) - q_nom
                    dq_pair_dn = extract_jet_spec_q(u_pair_dn, j_bins) - q_nom
                    sy_pair = np.maximum(np.abs(dq_pair_up), np.abs(dq_pair_dn))

                    dq_bkg_mc = extract_jet_spec_q(u_bkg_mc, j_bins) - q_nom
                    dq_bkg_donor = extract_jet_spec_q(u_bkg_donor, j_bins) - q_nom
                    sy_bkg = np.hypot(dq_bkg_mc, dq_bkg_donor)
                    dq_bkg = np.where(np.abs(dq_bkg_mc) >= np.abs(dq_bkg_donor), np.sign(dq_bkg_mc), np.sign(dq_bkg_donor)) * sy_bkg

                    q_mc_reps = np.array([extract_jet_spec_q(u_mc_reps[r_i], j_bins) for r_i in range(n_mc_rand)])
                    sy_mc_stat = np.std(q_mc_reps, axis=0, ddof=1)

                    sy_dict = {
                        "jetEnergyResolution": sy_jer,
                        "jetEnergyCorrection": sy_jec,
                        "unfoldingTruth": sy_prior,
                        "unfoldingIterations": sy_iter,
                        "signalToBackgroundRatio": sy_sb,
                        "centralityShift": sy_cs,
                        "trackSelection": sy_trk_sel,
                        "trackPairEfficiency": sy_pair,
                        "backgroundSubtraction": sy_bkg,
                        "monteCarloStatistics": sy_mc_stat,
                    }
                    sy_corr = np.sqrt(sum(sy_dict[k] ** 2 for k in CORRELATED_SOURCES))
                    sy_uncorr = np.sqrt(sum(sy_dict[k] ** 2 for k in UNCORRELATED_SOURCES))
                    sy_tot = np.hypot(sy_corr, sy_uncorr)

                    rec_key = (ch_key, pw, t_tag, j_key)
                    store[rec_key] = {
                        "q": q_nom,
                        "q_jk": q_jk,
                        "stat_blk": stat_blk,
                        "stat_boot": stat_boot,
                        "stat_thn": stat_thn,
                        "cov_q_jk": cov_q_jk,
                        "cov_q_blk_reg": cov_q_blk_reg,
                        "cov_q_thn": cov_q_thn,
                        "sy_dict": sy_dict,
                        "sy_corr": sy_corr,
                        "sy_uncorr": sy_uncorr,
                        "sy_tot": sy_tot,
                        "signed": {
                            "jer_up": dq_jer_up,
                            "jer_dn": dq_jer_dn,
                            "jes_sh_up": dq_jes_sh_up,
                            "jes_sh_dn": dq_jes_sh_dn,
                            "jes_ue_up": dq_jes_ue_up,
                            "jes_ue_dn": dq_jes_ue_dn,
                            "pythia_prior": dq_py,
                            "injet_prior": dq_injet,
                            "it4": dq_it4,
                            "it6": dq_it6,
                            "sb_up": dq_sb_up,
                            "sb_dn": dq_sb_dn,
                            "cs_up": dq_cs_up,
                            "cs_dn": dq_cs_dn,
                            "trk_loo": dq_trk_loo,
                            "trk_tig": dq_trk_tig,
                            "pair_up": dq_pair_up,
                            "pair_dn": dq_pair_dn,
                            "bkg_mc": dq_bkg_mc,
                            "bkg_donor": dq_bkg_donor,
                            "bkg_alt": dq_bkg,
                        },
                    }

                    flat_tag = f"{ch_key}__n{pw}__{t_tag}__{j_key}"
                    npz_out[f"q__{flat_tag}"] = q_nom
                    npz_out[f"stat_blk__{flat_tag}"] = stat_blk
                    npz_out[f"stat_thn__{flat_tag}"] = stat_thn
                    npz_out[f"cov_blk__{flat_tag}"] = cov_q_blk_reg
                    npz_out[f"syst_corr__{flat_tag}"] = sy_corr
                    npz_out[f"syst_uncorr__{flat_tag}"] = sy_uncorr
                    npz_out[f"syst_tot__{flat_tag}"] = sy_tot
                    npz_out[f"dq_bkg__{flat_tag}"] = dq_bkg
                    npz_out[f"dq_bkg_mc__{flat_tag}"] = dq_bkg_mc
                    npz_out[f"dq_bkg_donor__{flat_tag}"] = dq_bkg_donor
                    npz_out[f"dq_jes_sh_up__{flat_tag}"] = dq_jes_sh_up
                    npz_out[f"dq_jes_sh_dn__{flat_tag}"] = dq_jes_sh_dn
                    npz_out[f"dq_pythia_prior__{flat_tag}"] = dq_py
                    for sk, sv in sy_dict.items():
                        npz_out[f"syst_{sk}__{flat_tag}"] = sv
                    npz_out[f"syst_monteCarloNonClosure__{flat_tag}"] = np.zeros(32, dtype=float)

                    q_w = np.maximum(q_nom[WIN], 1e-30)
                    if is_oo and pw == 1:
                        summary["injet_dr_prior_statcomm_check"].setdefault(f"{ch_key}__{t_tag}", {})[j_key] = {
                            "rms_injet_dr_prior_pct": round(float(100.0 * np.sqrt(np.mean((dq_injet[WIN] / q_w) ** 2))), 4),
                            "max_injet_dr_prior_pct": round(float(100.0 * np.max(np.abs(dq_injet[WIN] / q_w))), 4),
                        }
                    infl_ratio = stat_blk[WIN] / np.maximum(stat_thn[WIN], 1e-30)
                    rho_rb_j = np.mean(rho_RB_blk[j_bins, :], axis=0)[WIN]
                    if j_key in ("J3", "J4", "J5", "J7", "J45") and pw == 1 and t_tag == "T1p0":
                        npz_out[f"rho_RB__{flat_tag}"] = np.mean(rho_RB_blk[j_bins, :], axis=0)
                        npz_out[f"corr_q_jk__{flat_tag}"] = cov_q_jk[WIN, :][:, WIN] / np.maximum(np.outer(stat_blk[WIN], stat_blk[WIN]), 1e-30)

                    summary["block_covariance_diagnostics"][ch_key][ch_t_rec][j_key] = {
                        "median_sigma_block_over_THnSparseD": round(float(np.median(infl_ratio)), 4),
                        "p90_sigma_block_over_THnSparseD": round(float(np.percentile(infl_ratio, 90)), 4),
                        "median_sigma_boot_over_jackknife": round(float(np.median(stat_boot[WIN] / np.maximum(stat_blk[WIN], 1e-30))), 4),
                        "median_empirical_rho_RB": round(float(np.median(rho_rb_j)), 4),
                        "wide_angle_rho_RB": round(float(np.mean(np.mean(rho_RB_blk[j_bins, :], axis=0)[pr7.REG_WID])), 4),
                        "wide_angle_VB_over_VR": round(float(np.mean(np.mean(var_B_blk[j_bins, :], axis=0)[pr7.REG_WID] / np.maximum(np.mean(var_R_blk[j_bins, :], axis=0)[pr7.REG_WID], 1e-30))), 4),
                    }

                    summary["channels"][ch_key][ch_t_rec][j_key] = {
                        "jet_label": j_lbl,
                        "rms_stat_block_pct": round(float(100.0 * np.sqrt(np.mean((stat_blk[WIN] / q_w) ** 2))), 3),
                        "rms_stat_THnSparseD_pct": round(float(100.0 * np.sqrt(np.mean((stat_thn[WIN] / q_w) ** 2))), 3),
                        "rms_syst_corr_pct": round(float(100.0 * np.sqrt(np.mean((sy_corr[WIN] / q_w) ** 2))), 3),
                        "rms_syst_uncorr_pct": round(float(100.0 * np.sqrt(np.mean((sy_uncorr[WIN] / q_w) ** 2))), 3),
                        "rms_syst_total_pct": round(float(100.0 * np.sqrt(np.mean((sy_tot[WIN] / q_w) ** 2))), 3),
                        "rms_syst_breakdown_pct": {
                            sk: round(float(100.0 * np.sqrt(np.mean((sv[WIN] / q_w) ** 2))), 3)
                            for sk, sv in sy_dict.items()
                        },
                    }

    # ==========================================================================
    # 7. Ratio Propagation: OO / ppRef (AN finalResultPlotter.C TH1::Divide) & R_CP^EEC
    # ==========================================================================
    RATIO_SPECS = [
        ("OO_noCentSel_over_ppRef", "noCentSel", "ppRef", "OO 0–100% (NoCentSel) / ppRef", False),
        ("OO_C0-30_over_ppRef", "C0-30", "ppRef", "OO 0–30% / ppRef", False),
        ("OO_C30-50_over_ppRef", "C30-50", "ppRef", "OO 30–50% / ppRef", False),
        ("OO_C50-90_over_ppRef", "C50-90", "ppRef", "OO 50–90% / ppRef", False),
        ("RCP_C0-30_over_C50-90", "C0-30", "C50-90", "R_CP^EEC = OO 0–30% / OO 50–90%", True),
        ("RCP_C30-50_over_C50-90", "C30-50", "C50-90", "R_CP^EEC = OO 30–50% / OO 50–90%", True),
    ]

    for r_name, num_ch, den_ch, r_lbl, same_oo_stream in RATIO_SPECS:
        summary["ratios"][r_name] = {"label": r_lbl, "numerator": num_ch, "denominator": den_ch}
        for pw in (1, 2):
            for _, _, t_tag in TRACK_REPORTED:
                rt_key = f"n{pw}__{t_tag}"
                summary["ratios"][r_name][rt_key] = {}
                for j_key, _, j_lbl, _ in JET_SPECS:
                    A = store[(num_ch, pw, t_tag, j_key)]
                    B = store[(den_ch, pw, t_tag, j_key)]
                    qA, qB = A["q"], np.maximum(B["q"], 1e-30)
                    R_nom = qA / qB

                    if same_oo_stream:
                        r_jk = A["q_jk"] / np.maximum(B["q_jk"], 1e-30)
                        r_jk_m = np.mean(r_jk, axis=0, keepdims=True)
                        cov_r_stat = ((n_blocks - 1.0) / n_blocks) * ((r_jk - r_jk_m).T @ (r_jk - r_jk_m))
                        stat_r_blk = np.sqrt(np.maximum(0.0, np.diag(cov_r_stat)))
                    else:
                        cov_r_stat = (
                            np.outer(1.0 / qB, 1.0 / qB) * A["cov_q_blk_reg"]
                            + np.outer(qA / (qB ** 2), qA / (qB ** 2)) * B["cov_q_blk_reg"]
                        )
                        stat_r_blk = R_nom * np.hypot(A["stat_blk"] / np.maximum(qA, 1e-30), B["stat_blk"] / qB)
                    stat_r_thn = R_nom * np.hypot(A["stat_thn"] / np.maximum(qA, 1e-30), B["stat_thn"] / qB)

                    def ratio_shift_corr(key_s: str) -> np.ndarray:
                        return (qA + A["signed"][key_s]) / np.maximum(qB + B["signed"][key_s], 1e-30) - R_nom

                    def ratio_quad(sk: str) -> np.ndarray:
                        return R_nom * np.hypot(A["sy_dict"][sk] / np.maximum(qA, 1e-30), B["sy_dict"][sk] / qB)

                    if not same_oo_stream:
                        # OO / pp ratio propagation with all 4 fixes:
                        # - Fix A: JES split into coherent Shared ak4PF JES + OO-only akCs4PF UE/flavor JES (mode='partial')
                        # - Fix B: 5-term Mixed-Cone background subtraction (MC closure + donor pool/matching) as kCorrelatedInDeltaR
                        # - Fix C: Coherent 5.36 TeV PYTHIA8 1D jet-pT prior cancellation + OO in-jet Delta-r prior
                        # - PRE mode: signalToBackgroundRatio disabled (0.0)
                        sy_r_dict = {sk: ratio_quad(sk) for sk in ALL_STORED_SOURCES}

                        dr_jes_sh_up = ratio_shift_corr("jes_sh_up")
                        dr_jes_sh_dn = ratio_shift_corr("jes_sh_dn")
                        dr_jes_ue_up = (qA + A["signed"]["jes_ue_up"]) / qB - R_nom
                        dr_jes_ue_dn = (qA + A["signed"]["jes_ue_dn"]) / qB - R_nom
                        sy_r_dict["jetEnergyCorrection"] = np.hypot(
                            np.maximum(np.abs(dr_jes_sh_up), np.abs(dr_jes_sh_dn)),
                            np.maximum(np.abs(dr_jes_ue_up), np.abs(dr_jes_ue_dn)),
                        )

                        dr_py_coh = ratio_shift_corr("pythia_prior")
                        dr_injet_oo = (qA + A["signed"]["injet_prior"]) / qB - R_nom
                        sy_r_dict["unfoldingTruth"] = np.hypot(dr_py_coh, dr_injet_oo)

                        nuis_vecs = [
                            (qA + A["signed"]["jer_up"]) / qB - R_nom,
                            qA / np.maximum(qB + B["signed"]["jer_up"], 1e-30) - R_nom,
                            0.5 * (dr_jes_sh_up - dr_jes_sh_dn),
                            0.5 * (dr_jes_ue_up - dr_jes_ue_dn),
                            dr_py_coh,
                            dr_injet_oo,
                            (qA + A["signed"]["it6"]) / qB - R_nom,
                            qA / np.maximum(qB + B["signed"]["it6"], 1e-30) - R_nom,
                            (qA + A["signed"]["cs_up"]) / qB - R_nom,
                            (qA + A["signed"]["bkg_mc"]) / qB - R_nom,
                            (qA + A["signed"]["bkg_donor"]) / qB - R_nom,
                            qA / np.maximum(qB + B["signed"]["bkg_mc"], 1e-30) - R_nom,
                            qA / np.maximum(qB + B["signed"]["bkg_donor"], 1e-30) - R_nom,
                        ]
                    else:
                        # Same 2025 OO dataset R_CP (0-30%/50-90% & 30-50%/50-90%):
                        # Both Shared ak4PF JES and OO-specific akCs4PF UE+flavor JES, prior, tracking, and Mixed-Cone
                        # background variations are varied coherently across centralities of the same OO dataset;
                        # only finite MC response statistics in disjoint OOMC centrality events add in quadrature.
                        dr_jer = np.maximum(np.abs(ratio_shift_corr("jer_up")), np.abs(ratio_shift_corr("jer_dn")))
                        dr_jes_sh_up = ratio_shift_corr("jes_sh_up")
                        dr_jes_sh_dn = ratio_shift_corr("jes_sh_dn")
                        dr_jes_ue_up = ratio_shift_corr("jes_ue_up")
                        dr_jes_ue_dn = ratio_shift_corr("jes_ue_dn")
                        dr_jec = np.hypot(
                            np.maximum(np.abs(dr_jes_sh_up), np.abs(dr_jes_sh_dn)),
                            np.maximum(np.abs(dr_jes_ue_up), np.abs(dr_jes_ue_dn)),
                        )
                        dr_py_coh = ratio_shift_corr("pythia_prior")
                        dr_injet_coh = ratio_shift_corr("injet_prior")
                        dr_py = np.hypot(dr_py_coh, dr_injet_coh)
                        dr_it = np.maximum(np.abs(ratio_shift_corr("it4")), np.abs(ratio_shift_corr("it6")))
                        dr_sb = np.zeros(32, dtype=float)
                        dr_cs = np.maximum(np.abs(ratio_shift_corr("cs_up")), np.abs(ratio_shift_corr("cs_dn")))
                        dr_ts = np.maximum(np.abs(ratio_shift_corr("trk_loo")), np.abs(ratio_shift_corr("trk_tig")))
                        dr_pr = np.maximum(np.abs(ratio_shift_corr("pair_up")), np.abs(ratio_shift_corr("pair_dn")))
                        dr_bg_mc = ratio_shift_corr("bkg_mc")
                        dr_bg_dn = ratio_shift_corr("bkg_donor")
                        dr_bg = np.hypot(dr_bg_mc, dr_bg_dn)
                        dr_mc = ratio_quad("monteCarloStatistics")
                        sy_r_dict = {
                            "jetEnergyResolution": dr_jer,
                            "jetEnergyCorrection": dr_jec,
                            "unfoldingTruth": dr_py,
                            "unfoldingIterations": dr_it,
                            "signalToBackgroundRatio": dr_sb,
                            "centralityShift": dr_cs,
                            "trackSelection": dr_ts,
                            "trackPairEfficiency": dr_pr,
                            "backgroundSubtraction": dr_bg,
                            "monteCarloStatistics": dr_mc,
                        }
                        nuis_vecs = [
                            ratio_shift_corr("jer_up"),
                            0.5 * (dr_jes_sh_up - dr_jes_sh_dn),
                            0.5 * (dr_jes_ue_up - dr_jes_ue_dn),
                            dr_py_coh,
                            dr_injet_coh,
                            ratio_shift_corr("it6"),
                            ratio_shift_corr("cs_up"),
                            dr_bg_mc,
                            dr_bg_dn,
                        ]

                    sy_r_corr = np.sqrt(sum(sy_r_dict[k] ** 2 for k in CORRELATED_SOURCES))
                    sy_r_uncorr = np.sqrt(sum(sy_r_dict[k] ** 2 for k in UNCORRELATED_SOURCES))
                    sy_r_tot = np.hypot(sy_r_corr, sy_r_uncorr)

                    # Full 23x23 WIN covariance: block stat + Delta-r-correlated rank-1 nuisances + diagonal uncorrelated systematics
                    cov_r_syst_corr = sum(np.outer(v[WIN], v[WIN]) for v in nuis_vecs)
                    rem_var = np.maximum(0.0, sy_r_tot[WIN] ** 2 - np.diag(cov_r_syst_corr))
                    cov_r_tot_win = cov_r_stat[WIN, :][:, WIN] + cov_r_syst_corr + np.diag(rem_var)

                    r_flat = f"{r_name}__n{pw}__{t_tag}__{j_key}"
                    npz_out[f"r__{r_flat}"] = R_nom
                    npz_out[f"r_stat_blk__{r_flat}"] = stat_r_blk
                    npz_out[f"r_stat_thn__{r_flat}"] = stat_r_thn
                    npz_out[f"r_syst_corr__{r_flat}"] = sy_r_corr
                    npz_out[f"r_syst_uncorr__{r_flat}"] = sy_r_uncorr
                    npz_out[f"r_syst_tot__{r_flat}"] = sy_r_tot
                    npz_out[f"r_cov_tot_win__{r_flat}"] = cov_r_tot_win
                    for sk, sv in sy_r_dict.items():
                        npz_out[f"r_syst_{sk}__{r_flat}"] = sv

                    rw = np.maximum(R_nom[WIN], 1e-30)
                    tot_w = np.hypot(stat_r_blk[WIN], sy_r_tot[WIN])
                    chi2_unity_res = compute_chi2_vs_theory(
                        R_nom[WIN], cov_r_tot_win, [0.007, 0.42], [1.0, 1.0]
                    )

                    summary["ratios"][r_name][rt_key][j_key] = {
                        "jet_label": j_lbl,
                        "collinear_mean": round(float(np.mean(R_nom[pr7.REG_COL])), 4),
                        "mid_dip_mean": round(float(np.mean(R_nom[pr7.REG_MID])), 4),
                        "wide_wake_mean": round(float(np.mean(R_nom[pr7.REG_WID])), 4),
                        "max_abs_dev_from_unity_pct": round(float(100.0 * np.max(np.abs(R_nom[WIN] - 1.0))), 2),
                        "rms_stat_block_pct": round(float(100.0 * np.sqrt(np.mean((stat_r_blk[WIN] / rw) ** 2))), 3),
                        "rms_syst_corr_pct": round(float(100.0 * np.sqrt(np.mean((sy_r_corr[WIN] / rw) ** 2))), 3),
                        "rms_syst_uncorr_pct": round(float(100.0 * np.sqrt(np.mean((sy_r_uncorr[WIN] / rw) ** 2))), 3),
                        "rms_syst_total_pct": round(float(100.0 * np.sqrt(np.mean((sy_r_tot[WIN] / rw) ** 2))), 3),
                        "rms_total_unc_pct": round(float(100.0 * np.sqrt(np.mean((tot_w / rw) ** 2))), 3),
                        "chi2_vs_unity": chi2_unity_res,
                        "rms_syst_breakdown_pct": {
                            sk: round(float(100.0 * np.sqrt(np.mean((sv[WIN] / rw) ** 2))), 3)
                            for sk, sv in sy_r_dict.items()
                        },
                    }

    # ==========================================================================
    # 8. Quantitative Selection-Matched Theory Chi^2 Comparisons
    # ==========================================================================
    theory_path = resolve_literature_theory_path()
    theory = json.loads(theory_path.read_text())
    hyb = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]

    for trk_json_k, t_tag in [("trk_gt_0p5", "T0p5"), ("trk_gt_2p0", "T2p0")]:
        summary["theory_chi2_comparisons"][f"MIT_Hybrid_40_80GeV__{t_tag}"] = {}
        for r_cand in ("OO_noCentSel_over_ppRef", "OO_C0-30_over_ppRef", "RCP_C0-30_over_C50-90"):
            r_tag = f"{r_cand}__n1__{t_tag}__J45"
            r_w = npz_out[f"r__{r_tag}"][WIN]
            cov_w = npz_out[f"r_cov_tot_win__{r_tag}"]
            summary["theory_chi2_comparisons"][f"MIT_Hybrid_40_80GeV__{t_tag}"][r_cand] = {}
            for variant_k, curve in hyb[trk_json_k].items():
                if not isinstance(curve, dict) or "rl" not in curve:
                    continue
                summary["theory_chi2_comparisons"][f"MIT_Hybrid_40_80GeV__{t_tag}"][r_cand][variant_k] = compute_chi2_vs_theory(
                    r_w, cov_w, curve["rl"], curve["ymid"], curve.get("ylo"), curve.get("yhi")
                )

    scet = theory["SCETG_OO_5p36TeV_R04"]["centralities"]
    summary["theory_chi2_comparisons"]["LANL_SCETG_100_200GeV"] = {
        "OO_0to30_over_ppRef_T1p0_vs_SCETG_0_5_100GeV": compute_chi2_vs_theory(
            npz_out["r__OO_C0-30_over_ppRef__n1__T1p0__J7"][WIN],
            npz_out["r_cov_tot_win__OO_C0-30_over_ppRef__n1__T1p0__J7"],
            scet["0_5"]["pt100GeV"]["rl"], scet["0_5"]["pt100GeV"]["ymid"],
            scet["0_5"]["pt100GeV"]["ylo"], scet["0_5"]["pt100GeV"]["yhi"],
        ),
        "OO_0to30_over_ppRef_T1p0_vs_SCETG_20_30_100GeV": compute_chi2_vs_theory(
            npz_out["r__OO_C0-30_over_ppRef__n1__T1p0__J7"][WIN],
            npz_out["r_cov_tot_win__OO_C0-30_over_ppRef__n1__T1p0__J7"],
            scet["20_30"]["pt100GeV"]["rl"], scet["20_30"]["pt100GeV"]["ymid"],
            scet["20_30"]["pt100GeV"]["ylo"], scet["20_30"]["pt100GeV"]["yhi"],
        ),
        "RCP_0to30_over_50to90_T0p5_vs_SCETG_RCP_100GeV": compute_chi2_vs_theory(
            npz_out["r__RCP_C0-30_over_C50-90__n1__T0p5__J7"][WIN],
            npz_out["r_cov_tot_win__RCP_C0-30_over_C50-90__n1__T0p5__J7"],
            scet["R_CP_0_30_over_70_80"]["pt100GeV"]["rl"], scet["R_CP_0_30_over_70_80"]["pt100GeV"]["ymid"],
            scet["R_CP_0_30_over_70_80"]["pt100GeV"]["ylo"], scet["R_CP_0_30_over_70_80"]["pt100GeV"]["yhi"],
        ),
        "RCP_0to30_over_50to90_T1p0_vs_SCETG_RCP_100GeV": compute_chi2_vs_theory(
            npz_out["r__RCP_C0-30_over_C50-90__n1__T1p0__J7"][WIN],
            npz_out["r_cov_tot_win__RCP_C0-30_over_C50-90__n1__T1p0__J7"],
            scet["R_CP_0_30_over_70_80"]["pt100GeV"]["rl"], scet["R_CP_0_30_over_70_80"]["pt100GeV"]["ymid"],
            scet["R_CP_0_30_over_70_80"]["pt100GeV"]["ylo"], scet["R_CP_0_30_over_70_80"]["pt100GeV"]["yhi"],
        ),
        "RCP_0to30_over_50to90_T2p0_vs_SCETG_RCP_100GeV": compute_chi2_vs_theory(
            npz_out["r__RCP_C0-30_over_C50-90__n1__T2p0__J7"][WIN],
            npz_out["r_cov_tot_win__RCP_C0-30_over_C50-90__n1__T2p0__J7"],
            scet["R_CP_0_30_over_70_80"]["pt100GeV"]["rl"], scet["R_CP_0_30_over_70_80"]["pt100GeV"]["ymid"],
            scet["R_CP_0_30_over_70_80"]["pt100GeV"]["ylo"], scet["R_CP_0_30_over_70_80"]["pt100GeV"]["yhi"],
        ),
    }

    summary["oomc_mixing_lookup_closure_summary"] = oomc_summary["stages"]

    npz_dst = OUT_DIR / "final_signoff_eta1p6_bundle.npz"
    json_dst = OUT_DIR / "final_signoff_eta1p6_summary.json"
    with tempfile.NamedTemporaryFile(suffix=".npz", delete=False) as tf:
        tmp_npz = Path(tf.name)
    try:
        np.savez_compressed(tmp_npz, **npz_out)
        upload_atomic(tmp_npz, npz_dst)
    finally:
        tmp_npz.unlink(missing_ok=True)
    json_dst.write_text(json.dumps(summary, indent=2) + "\n")

    print(
        f"[DONE in {time.monotonic()-t0:.1f}s] Built AN-2023/081 v13 aligned sign-off cache -> "
        f"{npz_dst} ({npz_dst.stat().st_size:,} bytes) & {json_dst}",
        flush=True,
    )
    return 0


def resolve_literature_theory_path() -> Path:
    for cand in (
        LOCAL_CODE_ROOT / "plotting" / "literatureTheoryPredictions.json",
        REPO / "plotting" / "literatureTheoryPredictions.json",
        PR7_WS / "plotting" / "literatureTheoryPredictions.json",
    ):
        if cand.is_file():
            return cand
    raise FileNotFoundError("Missing plotting/literatureTheoryPredictions.json in LOCAL_CODE_ROOT, REPO, and PR7_WS")


if __name__ == "__main__":
    raise SystemExit(main())
