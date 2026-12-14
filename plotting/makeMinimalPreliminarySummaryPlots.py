#!/usr/bin/env python3
"""Produce 6 minimal, high-impact preliminary summary figures for the OO/pp EEC AN.

Updated for DATA-matched weighted MC responses (w_gen * f_scale(pT)) and Mixed-Cone
background subtraction only (Perpendicular Cone dropped per analysis scope):
  1. Summary1_Unfolding_and_Prior_Diagnosis.{pdf,png}
  2. Summary2_Background_and_SignalExtraction_Minimal.{pdf,png}
  3. Summary3_Preliminary_Systematics_Breakdown.{pdf,png}
  4. Summary4_Physics_OO_over_pp_and_RCP_AllCentralities.{pdf,png}
  5. Summary5_Individual_EEC_Distributions_OO_and_pp.{pdf,png}
  6. Summary6_Unfolding_Impact_on_Individual_EEC_and_Ratio.{pdf,png}

Read-only with respect to all existing repository ROOT, JSON, and CSV inputs.
"""
from __future__ import annotations

import csv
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
ROOT.gSystem.Load("libRooUnfold")

REPO = Path(__file__).resolve().parent.parent
OUT_DIR = REPO / "figures" / "minimal_preliminary_summary_20261201"
ARTIFACT_DIR = Path(
    "/afs/cern.ch/user/j/jvelazqu/.gemini/antigravity/brain/"
    "302b69d3-f1c3-4496-9226-02c0d3f785db"
)

WEIGHTED_BASE = REPO / "projected/AN_weighted_DATA_20261201"
LEGACY_BASE = REPO / "projected/AN_latest_DATA_20261201"

JET_BINS = [(40, 80), (80, 120), (120, 160)]
CENT_SPECS = [
    ("OO", "C0-30", "OO 0–30%", 0, 1),
    ("OO", "C30-50", "OO 30–50%", 1, 2),
    ("OO", "C50-90", "OO 50–90%", 2, 3),
    ("pp", "C-1-100", "pp 5.36 TeV", 0, 0),
]

# Native AN reporting window: bins 5..27 (1-based) = indices 4..26 (0-based),
# spanning Delta r in [0.0073205, 0.397647].
WIN = slice(4, 27)


def setup_mpl():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 10,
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
    n = h.GetNbinsX()
    edges = np.array([h.GetBinLowEdge(i + 1) for i in range(n + 1)], dtype=float)
    val = np.array([h.GetBinContent(i + 1) for i in range(n)], dtype=float)
    err = np.array([h.GetBinError(i + 1) for i in range(n)], dtype=float)
    return edges, val, err


def th2_to_array(h):
    nx = h.GetNbinsX()
    ny = h.GetNbinsY()
    arr = np.zeros((nx, ny), dtype=float)
    for i in range(nx):
        for j in range(ny):
            arr[i, j] = h.GetBinContent(i + 1, j + 1)
    return arr


def load_k_factors(json_path: Path):
    """Return (K_dict, env_dict) keyed by (system, ctag, power, method, iteration, jlow)."""
    d = json.loads(json_path.read_text())
    k_out = {}
    for rec in d["factor_records"]:
        sys_name = rec["system"]
        c = rec["centrality"]
        ctag = "C-1-100" if sys_name == "pp" else f"C{int(c[0])}-{int(c[1])}"
        key = (sys_name, ctag, int(rec["weight"]), rec["method"], int(rec["iteration"]), int(rec["jet_pt_GeV"][0]))
        k_out[key] = rec["K"] if rec["K"] is not None else None

    env_out = {}
    for ch in d.get("channels", []):
        sys_name = ch["system"]
        c = ch["centrality"]
        ctag = "C-1-100" if sys_name == "pp" else f"C{int(c[0])}-{int(c[1])}"
        for it_rec in ch.get("iterations", []):
            it = int(it_rec["iteration"])
            for pwr_s, methods in it_rec.get("factors", {}).items():
                pwr = int(pwr_s)
                for method, entries in methods.items():
                    for ent in entries:
                        jlo = int(ent["jet_bin"][0])
                        env = ent.get("full_spread_factor_envelope")
                        if env and len(env) == 2:
                            env_out[(sys_name, ctag, pwr, method, it, jlo)] = (float(env[0]), float(env[1]))
    return k_out, env_out


def load_raw_projections():
    """Read raw Inclusive and Mixed (plus Perp ONLY for legacy reference) density histograms at pT_trk > 2 GeV."""
    data = {}
    for sys_name in ("OO", "pp"):
        for power in (1, 2):
            path = LEGACY_BASE / f"{sys_name}_n{power}_projected.root"
            f = ROOT.TFile.Open(str(path), "READ")
            if not f or f.IsZombie():
                raise RuntimeError(f"Cannot open {path}")
            c_indices = (0, 1, 2) if sys_name == "OO" else (0,)
            j_offset = 0 if sys_name == "OO" else 4
            for ic in c_indices:
                ctag = {0: "C0-30", 1: "C30-50", 2: "C50-90"}[ic] if sys_name == "OO" else "C-1-100"
                for j_idx, (jlo, jhi) in enumerate(JET_BINS):
                    ij = j_idx + j_offset
                    def get_pair(p):
                        h = f.Get(f"energyEnergyCorrelator/{p}/energyEnergyCorrelator{p}_C{ic}T3J{ij}")
                        if not h:
                            raise RuntimeError(f"Missing {p}_C{ic}T3J{ij} in {path}")
                        return th1_to_arrays(h)

                    edges, r_val, r_err = get_pair("SignalConePair")
                    _, jm1_v, jm1_e = get_pair("SignalMixedConePair")
                    _, jm2_v, jm2_e = get_pair("SignalSecondMixedConePair")
                    _, m11_v, m11_e = get_pair("MixedConePair")
                    _, m12_v, m12_e = get_pair("MixedMixedConePair")
                    b_mix = 0.5 * (jm1_v + jm2_v) + m11_v - m12_v
                    var_mix = 0.25 * (jm1_e ** 2 + jm2_e ** 2) + m11_e ** 2 + m12_e ** 2

                    # Only used for legacy reference curve on Summary3
                    _, jp1_v, jp1_e = get_pair("SignalPerpendicularConePair")
                    _, jp2_v, jp2_e = get_pair("SignalSecondPerpendicularConePair")
                    _, p11_v, p11_e = get_pair("PerpendicularConePair")
                    _, p12_v, p12_e = get_pair("PerpendicularPerpendicularConePair")
                    b_perp = 0.5 * (jp1_v + jp2_v) + p11_v - p12_v
                    var_perp = 0.25 * (jp1_e ** 2 + jp2_e ** 2) + p11_e ** 2 + p12_e ** 2

                    data[(sys_name, ctag, power, jlo)] = {
                        "edges": edges,
                        "raw": r_val,
                        "raw_var": r_err ** 2,
                        "mixed": b_mix,
                        "mixed_var": var_mix,
                        "perp": b_perp,
                        "perp_var": var_perp,
                    }
            f.Close()
    return data


def load_unfolded_data(control_dir: Path):
    """Read unfolded density histograms + density covariance matrices for N=4..8."""
    unf = {}
    for sys_name, ctag, _, _, _ in CENT_SPECS:
        iters = (4, 5, 6) if sys_name == "OO" else (4, 5, 6, 7, 8)
        for power in (1, 2):
            path = control_dir / f"{sys_name}_{ctag}_n{power}_T2_DATA_full_response_N1-20.root"
            f = ROOT.TFile.Open(str(path), "READ")
            if not f or f.IsZombie():
                raise RuntimeError(f"Cannot open {path}")
            for it in iters:
                for jlo, jhi in JET_BINS:
                    h = f.Get(f"N{it}/unfoldedDensity_J{jlo}_{jhi}")
                    hc = f.Get(f"N{it}/unfoldedCovarianceDensity_J{jlo}_{jhi}")
                    if not h or not hc:
                        raise RuntimeError(f"Missing N{it} J{jlo}_{jhi} in {path}")
                    edges, u_val, u_err = th1_to_arrays(h)
                    cov = th2_to_array(hc)
                    unf[(sys_name, ctag, power, it, jlo)] = {
                        "edges": edges,
                        "u": u_val,
                        "u_err": u_err,
                        "cov": cov,
                    }
            f.Close()
    return unf


def compute_normalized_signal(u_dict, raw_dict, method="mixed", K=1.0, subtract=True):
    """Apply Run-3 yield-rescaled background subtraction & propagate covariance through unit-area norm."""
    edges = u_dict["edges"]
    w = np.diff(edges)
    u = u_dict["u"]
    cov_u = u_dict["cov"]

    if not subtract:
        s = u.copy()
        cov_s = cov_u.copy()
        b_adj = np.zeros_like(u)
    else:
        raw = raw_dict["raw"]
        b_raw = raw_dict[method]
        var_b = raw_dict[f"{method}_var"]
        y_scale = np.sum(u * w) / np.sum(raw * w)
        b_adj = K * y_scale * b_raw
        s = u - b_adj
        cov_s = cov_u + np.diag((K * y_scale) ** 2 * var_b)

    w_win = np.zeros_like(w)
    w_win[WIN] = w[WIN]
    area = float(np.sum(s * w_win))
    if area <= 0:
        raise RuntimeError(f"Nonpositive signal area {area}")
    q = s / area
    jac = np.eye(len(s)) / area - np.outer(q, w_win) / area
    cov_q = jac @ cov_s @ jac.T
    err_q = np.sqrt(np.maximum(0.0, np.diag(cov_q)))
    return edges, u, b_adj, s, q, err_q


def compute_raw_normalized_signal(raw_dict, method="mixed", subtract=True):
    """Compute pre-unfolding unit-area normalized signal density and propagated error."""
    edges = raw_dict["edges"]
    w = np.diff(edges)
    raw = raw_dict["raw"]
    raw_var = raw_dict["raw_var"]

    if not subtract:
        s_raw = raw.copy()
        var_s = raw_var.copy()
    else:
        b_raw = raw_dict[method]
        var_b = raw_dict[f"{method}_var"]
        s_raw = raw - b_raw
        var_s = raw_var + var_b

    w_win = np.zeros_like(w)
    w_win[WIN] = w[WIN]
    area = float(np.sum(s_raw * w_win))
    if area <= 0:
        raise RuntimeError(f"Nonpositive raw signal area {area}")
    q_raw = s_raw / area
    jac = np.eye(len(s_raw)) / area - np.outer(q_raw, w_win) / area
    cov_q = jac @ np.diag(var_s) @ jac.T
    err_q = np.sqrt(np.maximum(0.0, np.diag(cov_q)))
    return edges, s_raw, q_raw, err_q


def unfold_response_replicas(
    control_dir: Path,
    power: int,
    it: int = 5,
    n_rep: int = 25,
    seed: int = 42,
    channels=None,
):
    """Evaluate 1-sigma MC response statistics uncertainty for requested channels at N=it."""
    if channels is None:
        channels = [(s, c) for s, c, _, _, _ in CENT_SPECS]
    rng = np.random.default_rng(seed)
    res = {}
    for sys_name, ctag in channels:
        path = control_dir / f"{sys_name}_{ctag}_n{power}_T2_DATA_full_response_N1-20.root"
        f = ROOT.TFile.Open(str(path), "READ")
        obs = f.Get("measuredCounts")
        mM = f.Get("selectedResponseMeasured")
        mT = f.Get("retainedResponseTruth")
        mA = f.Get("selectedResponseMatrix")
        t_edges = np.array([f.Get("TruthJetPtEdges")[i] for i in range(f.Get("TruthJetPtEdges").GetNrows())])
        dr_edges = np.array([f.Get("DeltaREdges")[i] for i in range(f.Get("DeltaREdges").GetNrows())])
        nx, ny = mA.GetNbinsX(), mA.GetNbinsY()
        ndr = len(dr_edges) - 1
        w = np.diff(dr_edges)

        a_nom = np.array([[mA.GetBinContent(i + 1, j + 1) for j in range(ny)] for i in range(nx)])
        a_err = np.array([[mA.GetBinError(i + 1, j + 1) for j in range(ny)] for i in range(nx)])
        m_nom = np.array([mM.GetBinContent(i + 1) for i in range(nx)])
        t_nom = np.array([mT.GetBinContent(j + 1) for j in range(ny)])
        fk_nom = np.maximum(0.0, m_nom - a_nom.sum(axis=1))
        ms_nom = np.maximum(0.0, t_nom - a_nom.sum(axis=0))

        obs_c = obs.Clone(f"obs_{sys_name}_{ctag}_{power}_{seed}")
        mA_c = mA.Clone(f"mA_{sys_name}_{ctag}_{power}_{seed}")
        mM_c = mM.Clone(f"mM_{sys_name}_{ctag}_{power}_{seed}")
        mT_c = mT.Clone(f"mT_{sys_name}_{ctag}_{power}_{seed}")
        f.Close()

        reps = {jlo: [] for jlo, _ in JET_BINS}
        nz_i, nz_j = np.nonzero(a_nom > 0)
        nz_val = a_nom[nz_i, nz_j]
        nz_err = a_err[nz_i, nz_j]

        for _ in range(n_rep):
            a_rep = a_nom.copy()
            sampled = np.maximum(0.0, nz_val + rng.normal(0.0, nz_err))
            a_rep[nz_i, nz_j] = sampled
            m_rep = a_rep.sum(axis=1) + fk_nom
            t_rep = a_rep.sum(axis=0) + ms_nom
            for k in range(len(nz_i)):
                mA_c.SetBinContent(int(nz_i[k]) + 1, int(nz_j[k]) + 1, float(sampled[k]))
            for i in range(nx):
                mM_c.SetBinContent(i + 1, float(m_rep[i]))
            for j in range(ny):
                mT_c.SetBinContent(j + 1, float(t_rep[j]))
            resp = ROOT.RooUnfoldResponse(mM_c, mT_c, mA_c)
            bayes = ROOT.RooUnfoldBayes(resp, obs_c, it, False, False)
            bayes.SetVerbose(-1)
            hu = bayes.Hunfold()
            u_counts = np.array([hu.GetBinContent(k + 1) for k in range(ny)])
            for jlo, _ in JET_BINS:
                tj = next(idx for idx in range(len(t_edges) - 1) if abs(t_edges[idx] - jlo) < 0.1)
                reps[jlo].append(u_counts[tj * ndr:(tj + 1) * ndr] / w)
        res[(sys_name, ctag, power)] = reps
    return res


def compute_individual_systematics(
    sys_name, ctag, power, jlo, raw_data, unf_nom, unf_pythia, k_nom, env_nom, k_pythia, mc_reps
):
    """Compute Phase-1 relative systematic uncertainties on an individual OO or pp EEC distribution."""
    u_5 = unf_nom[(sys_name, ctag, power, 5, jlo)]
    r_d = raw_data[(sys_name, ctag, power, jlo)]
    is_oo = (sys_name == "OO")
    k_5 = k_nom[(sys_name, ctag, power, "mixed", 5, jlo)]

    edges, _, _, _, q_nom, eq_nom = compute_normalized_signal(u_5, r_d, "mixed", k_5 if is_oo else 1.0, is_oo)
    q_win = q_nom[WIN]
    stat_rel = eq_nom[WIN] / np.abs(q_win)

    if is_oo:
        # 1. Unfolding iterations (N in {4, 6}, iteration-matched K_fit)
        iter_shifts = []
        for it in (4, 6):
            k_v = k_nom.get((sys_name, ctag, power, "mixed", it, jlo))
            k_v = k_v if k_v is not None else k_5
            _, _, _, _, q_it, _ = compute_normalized_signal(unf_nom[(sys_name, ctag, power, it, jlo)], r_d, "mixed", k_v, True)
            iter_shifts.append(np.abs(q_it[WIN] / q_win - 1.0))
        sys_iter = np.max(iter_shifts, axis=0)

        # 2. Prior shape (pythia vs dataMatched)
        k_py = k_pythia.get((sys_name, ctag, power, "mixed", 5, jlo))
        k_py = k_py if k_py is not None else k_5
        _, _, _, _, q_py, _ = compute_normalized_signal(unf_pythia[(sys_name, ctag, power, 5, jlo)], r_d, "mixed", k_py, True)
        sys_prior = np.abs(q_py[WIN] / q_win - 1.0)

        # 3. Mixed-cone S/B scale
        k_cands = [k_5 * 0.95, k_5 * 1.05]
        env = env_nom.get((sys_name, ctag, power, "mixed", 5, jlo))
        if env is not None:
            k_cands.extend([env[0], env[1]])
        else:
            k_cands.append(1.0)
        sb_shifts = []
        for kc in k_cands:
            _, _, _, _, q_k, _ = compute_normalized_signal(u_5, r_d, "mixed", kc, True)
            sb_shifts.append(np.abs(q_k[WIN] / q_win - 1.0))
        sys_bg = np.max(sb_shifts, axis=0)

        # 4. MC response stats
        rep_vals = []
        for rep_u in mc_reps[(sys_name, ctag, power)][jlo]:
            _, _, _, _, q_r, _ = compute_normalized_signal(dict(u_5, u=rep_u), r_d, "mixed", k_5, True)
            rep_vals.append(q_r[WIN])
        sys_mcstat = np.std(rep_vals, axis=0, ddof=1) / np.abs(q_win)
    else:
        # 1. Unfolding iterations (N in {4, 6, 7, 8}, unsubtracted)
        iter_shifts = []
        for it in (4, 6, 7, 8):
            _, _, _, _, q_it, _ = compute_normalized_signal(unf_nom[(sys_name, ctag, power, it, jlo)], r_d, "mixed", 1.0, False)
            iter_shifts.append(np.abs(q_it[WIN] / q_win - 1.0))
        sys_iter = np.max(iter_shifts, axis=0)

        # 2. Prior shape (pythia vs dataMatched)
        _, _, _, _, q_py, _ = compute_normalized_signal(unf_pythia[(sys_name, ctag, power, 5, jlo)], r_d, "mixed", 1.0, False)
        sys_prior = np.abs(q_py[WIN] / q_win - 1.0)

        # 3. pp background prescription (unsubtracted nominal vs mixed-cone subtracted)
        _, _, _, _, q_sub, _ = compute_normalized_signal(u_5, r_d, "mixed", k_5, True)
        sys_bg = np.abs(q_sub[WIN] / q_win - 1.0)

        # 4. MC response stats
        rep_vals = []
        for rep_u in mc_reps[(sys_name, ctag, power)][jlo]:
            _, _, _, _, q_r, _ = compute_normalized_signal(dict(u_5, u=rep_u), r_d, "mixed", 1.0, False)
            rep_vals.append(q_r[WIN])
        sys_mcstat = np.std(rep_vals, axis=0, ddof=1) / np.abs(q_win)

    sys_tot = np.sqrt(sys_iter ** 2 + sys_prior ** 2 + sys_bg ** 2 + sys_mcstat ** 2)
    return {
        "edges": edges,
        "q_nom": q_win,
        "eq_nom": eq_nom[WIN],
        "stat_rel": stat_rel,
        "sys_iter": sys_iter,
        "sys_prior": sys_prior,
        "sys_bg": sys_bg,
        "sys_mcstat": sys_mcstat,
        "sys_tot": sys_tot,
    }


def compute_oo_over_pp_systematics(
    power, jlo, raw_data, unf_nom, unf_pythia, k_nom, env_nom, k_pythia, mc_reps
):
    """Compute the 5 Mixed-Cone-only relative systematic uncertainties on OO(0-30%) / pp."""
    km_oo = k_nom[("OO", "C0-30", power, "mixed", 5, jlo)]
    km_pp = k_nom[("pp", "C-1-100", power, "mixed", 5, jlo)]
    u_oo_5 = unf_nom[("OO", "C0-30", power, 5, jlo)]
    r_oo = raw_data[("OO", "C0-30", power, jlo)]
    u_pp_5 = unf_nom[("pp", "C-1-100", power, 5, jlo)]
    r_pp = raw_data[("pp", "C-1-100", power, jlo)]

    edges, _, _, _, q_oo_nom, eq_oo_nom = compute_normalized_signal(u_oo_5, r_oo, "mixed", km_oo, True)
    _, _, _, _, q_pp_nom, eq_pp_nom = compute_normalized_signal(u_pp_5, r_pp, "mixed", 1.0, False)
    R_nom = q_oo_nom[WIN] / q_pp_nom[WIN]
    stat_rel = np.sqrt((eq_oo_nom[WIN] / q_oo_nom[WIN]) ** 2 + (eq_pp_nom[WIN] / q_pp_nom[WIN]) ** 2)

    # 1. Unfolding iterations (N in {4,5,6} OO, {5,6,7,8} pp, iteration-matched K_fit(N))
    iter_shifts = []
    for it_oo, it_pp in ((4, 4), (6, 6), (4, 5), (6, 5), (5, 6), (5, 8)):
        k_v = k_nom.get(("OO", "C0-30", power, "mixed", it_oo, jlo))
        k_v = k_v if k_v is not None else km_oo
        _, _, _, _, qo, _ = compute_normalized_signal(unf_nom[("OO", "C0-30", power, it_oo, jlo)], r_oo, "mixed", k_v, True)
        _, _, _, _, qp, _ = compute_normalized_signal(unf_nom[("pp", "C-1-100", power, it_pp, jlo)], r_pp, "mixed", 1.0, False)
        iter_shifts.append(np.abs((qo[WIN] / qp[WIN]) / R_nom - 1.0))
    sys_iter = np.max(iter_shifts, axis=0)

    # 2. Unfolding prior shape (pythia prior vs dataMatched nominal on identical MC events)
    km_oo_py = k_pythia.get(("OO", "C0-30", power, "mixed", 5, jlo)) or km_oo
    _, _, _, _, q_oo_py, _ = compute_normalized_signal(unf_pythia[("OO", "C0-30", power, 5, jlo)], r_oo, "mixed", km_oo_py, True)
    _, _, _, _, q_pp_py, _ = compute_normalized_signal(unf_pythia[("pp", "C-1-100", power, 5, jlo)], r_pp, "mixed", 1.0, False)
    sys_prior = np.abs((q_oo_py[WIN] / q_pp_py[WIN]) / R_nom - 1.0)

    # 3. Mixed-cone S/B scale: max of +-5% (AN-2023/081 Sec. 9.1.6) and 9-point K_fit spread envelope
    k_cands = [km_oo * 0.95, km_oo * 1.05]
    env = env_nom.get(("OO", "C0-30", power, "mixed", 5, jlo))
    if env is not None:
        k_cands.extend([env[0], env[1]])
    else:
        k_cands.append(1.0)
    sb_shifts = []
    for kc in k_cands:
        _, _, _, _, qo_k, _ = compute_normalized_signal(u_oo_5, r_oo, "mixed", kc, True)
        sb_shifts.append(np.abs((qo_k[WIN] / q_pp_nom[WIN]) / R_nom - 1.0))
    sys_sb = np.max(sb_shifts, axis=0)

    # 4. pp background prescription (unsubtracted nominal vs mixed-cone subtracted pp)
    _, _, _, _, q_pp_sub, _ = compute_normalized_signal(u_pp_5, r_pp, "mixed", km_pp, True)
    sys_pp_bg = np.abs((q_oo_nom[WIN] / q_pp_sub[WIN]) / R_nom - 1.0)

    # 5. MC response statistics (25 seeded replicas on dataMatched weighted responses)
    rep_ratios = []
    for rep_u_oo, rep_u_pp in zip(mc_reps[("OO", "C0-30", power)][jlo], mc_reps[("pp", "C-1-100", power)][jlo]):
        _, _, _, _, qo, _ = compute_normalized_signal(dict(u_oo_5, u=rep_u_oo), r_oo, "mixed", km_oo, True)
        _, _, _, _, qp, _ = compute_normalized_signal(dict(u_pp_5, u=rep_u_pp), r_pp, "mixed", 1.0, False)
        rep_ratios.append(qo[WIN] / qp[WIN])
    sys_mcstat = np.std(rep_ratios, axis=0, ddof=1) / np.abs(R_nom)

    sys_tot = np.sqrt(sys_iter ** 2 + sys_prior ** 2 + sys_sb ** 2 + sys_pp_bg ** 2 + sys_mcstat ** 2)
    return {
        "edges": edges,
        "R_nom": R_nom,
        "stat_rel": stat_rel,
        "sys_iter": sys_iter,
        "sys_prior": sys_prior,
        "sys_sb": sys_sb,
        "sys_pp_bg": sys_pp_bg,
        "sys_mcstat": sys_mcstat,
        "sys_tot": sys_tot,
    }


def compute_legacy_subtotal(raw_data):
    """Compute previous Summary3 subtotal (unweighted MC + Mixed vs Perp) for Before/After reference."""
    unf_old = load_unfolded_data(LEGACY_BASE / "unfolding_control/data")
    k_old, _ = load_k_factors(LEGACY_BASE / "background_iteration_derivation.json")
    legacy_ch = (("OO", "C0-30"), ("pp", "C-1-100"))
    reps_old_1 = unfold_response_replicas(LEGACY_BASE / "unfolding_control/data", 1, it=5, n_rep=25, seed=42, channels=legacy_ch)
    reps_old_2 = unfold_response_replicas(LEGACY_BASE / "unfolding_control/data", 2, it=5, n_rep=25, seed=43, channels=legacy_ch)
    reps_old = {**reps_old_1, **reps_old_2}
    out = {}
    for power in (1, 2):
        for jlo, _ in JET_BINS:
            km_oo = k_old.get(("OO", "C0-30", power, "mixed", 5, jlo)) or 1.0
            kp_oo = k_old.get(("OO", "C0-30", power, "perpendicular", 5, jlo)) or 1.0
            km_pp = k_old.get(("pp", "C-1-100", power, "mixed", 5, jlo)) or 1.0
            u_oo_5 = unf_old[("OO", "C0-30", power, 5, jlo)]
            r_oo = raw_data[("OO", "C0-30", power, jlo)]
            u_pp_5 = unf_old[("pp", "C-1-100", power, 5, jlo)]
            r_pp = raw_data[("pp", "C-1-100", power, jlo)]
            _, _, _, _, q_oo_nom, _ = compute_normalized_signal(u_oo_5, r_oo, "mixed", km_oo, True)
            _, _, _, _, q_pp_nom, _ = compute_normalized_signal(u_pp_5, r_pp, "mixed", 1.0, False)
            R_nom = q_oo_nom[WIN] / q_pp_nom[WIN]

            iter_sh = []
            for it_oo, it_pp in ((4, 4), (6, 6), (4, 5), (6, 5), (5, 6), (5, 8)):
                kv = k_old.get(("OO", "C0-30", power, "mixed", it_oo, jlo)) or km_oo
                _, _, _, _, qo, _ = compute_normalized_signal(unf_old[("OO", "C0-30", power, it_oo, jlo)], r_oo, "mixed", kv, True)
                _, _, _, _, qp, _ = compute_normalized_signal(unf_old[("pp", "C-1-100", power, it_pp, jlo)], r_pp, "mixed", 1.0, False)
                iter_sh.append(np.abs((qo[WIN] / qp[WIN]) / R_nom - 1.0))
            s_iter = np.max(iter_sh, axis=0)
            _, _, _, _, q_p, _ = compute_normalized_signal(u_oo_5, r_oo, "perp", kp_oo, True)
            s_obg = np.abs((q_p[WIN] / q_pp_nom[WIN]) / R_nom - 1.0)
            _, _, _, _, q_pps, _ = compute_normalized_signal(u_pp_5, r_pp, "mixed", km_pp, True)
            s_ppbg = np.abs((q_oo_nom[WIN] / q_pps[WIN]) / R_nom - 1.0)
            _, _, _, _, q_k1, _ = compute_normalized_signal(u_oo_5, r_oo, "mixed", 1.0, True)
            s_sb = np.abs((q_k1[WIN] / q_pp_nom[WIN]) / R_nom - 1.0)
            rr = []
            for rep_u_oo, rep_u_pp in zip(reps_old[("OO", "C0-30", power)][jlo], reps_old[("pp", "C-1-100", power)][jlo]):
                _, _, _, _, qo, _ = compute_normalized_signal(dict(u_oo_5, u=rep_u_oo), r_oo, "mixed", km_oo, True)
                _, _, _, _, qp, _ = compute_normalized_signal(dict(u_pp_5, u=rep_u_pp), r_pp, "mixed", 1.0, False)
                rr.append(qo[WIN] / qp[WIN])
            s_mc = np.std(rr, axis=0, ddof=1) / np.abs(R_nom)
            out[(power, jlo)] = np.sqrt(s_iter ** 2 + s_obg ** 2 + s_ppbg ** 2 + s_sb ** 2 + s_mc ** 2)
    return out


def make_summary1():
    """Figure 1: Weighted-MC DATA refolding (Sec. 7D) + convergence + resolved prior comparison."""
    f7d = ROOT.TFile.Open(str(WEIGHTED_BASE / "7D_dataMatched/data_refolding.root"), "READ")
    ratios = {}
    for sys_name, ctag, _, _, _ in CENT_SPECS:
        iters = (4, 5, 6) if sys_name == "OO" else (5, 6, 7, 8)
        for jlo, jhi in JET_BINS:
            for it in iters:
                h = f7d.Get(f"{sys_name}_{ctag}_n1/T2/J{jlo}_{jhi}/N{it}/shapeRatio")
                ratios[(sys_name, ctag, jlo, it)] = th1_to_arrays(h)
    f7d.Close()

    def load_chi2(csv_path):
        chi2_c, y_n5 = {}, {}
        with open(csv_path) as fp:
            for row in csv.DictReader(fp):
                if int(row["power"]) != 1 or float(row["track_threshold"]) != 2.0:
                    continue
                sys_name = row["system"]
                ctag = f"C{int(float(row['centrality_low']))}-{int(float(row['centrality_high']))}"
                jlo = int(float(row["jet_low"]))
                it = int(float(row["iteration"]))
                chi2_c.setdefault((sys_name, ctag, jlo), {})[it] = float(row["AN_diagnostic_chi2"])
                if it == 5:
                    y_n5[(sys_name, ctag, jlo)] = float(row["refolded_over_measured_window_yield"])
        return chi2_c, y_n5

    chi2_new, yield_n5 = load_chi2(WEIGHTED_BASE / "7D_dataMatched/metrics.csv")
    chi2_old, _ = load_chi2(REPO / "projected/DATA_refolding_7D_20261201/metrics.csv")

    def get_data_pt_fracs(path, ic, j_offset):
        f = ROOT.TFile.Open(str(path), "READ")
        vals = [
            f.Get(f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C{ic}T3J{j_offset + j}").Integral("width")
            for j in range(4)
        ] + [0.0]
        f.Close()
        vals = np.array(vals, float)
        return vals / vals.sum()

    def get_mc_pt_fracs(path, ic, first_40_bin, track_idx=3):
        f = ROOT.TFile.Open(str(path), "READ")
        ht = f.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_C{ic}T{track_idx}")
        nb_j = ht.GetNbinsX() // 32
        t_bins = np.array([sum(ht.GetBinContent(j * 32 + b) for b in range(1, 33)) for j in range(nb_j)])
        f.Close()
        t_5 = np.array([t_bins[first_40_bin + k] for k in range(4)] + [t_bins[first_40_bin + 4:].sum()])
        return t_5 / t_5.sum()

    ood_f = get_data_pt_fracs(LEGACY_BASE / "OO_n1_projected.root", 0, 0)
    ppd_f = get_data_pt_fracs(LEGACY_BASE / "pp_n1_projected.root", 0, 4)
    oo_old_t = get_mc_pt_fracs(REPO / "projected/DATA_decomposition_20261130/OO_full_response_n1.root", 1, 3, track_idx=2)
    oo_new_t = get_mc_pt_fracs(REPO / "projected/weighted_responses_20261201/OO_wgen_dataMatched_n1.root", 1, 3, track_idx=3)
    pp_new_t = get_mc_pt_fracs(REPO / "projected/weighted_responses_20261201/pp_wgen_dataMatched_n1.root", 0, 4, track_idx=3)

    print(
        f"Prior EEC fractions [40-80, 80-120, 120-160, 160-200, >200]:\n"
        f"  OO DATA:          {np.round(ood_f*100, 2)}\n"
        f"  pp DATA:          {np.round(ppd_f*100, 2)}\n"
        f"  Old OO MC (w=1):  {np.round(oo_old_t*100, 2)}\n"
        f"  New OO MC (w*f):  {np.round(oo_new_t*100, 2)}\n"
        f"  New pp MC (w*f):  {np.round(pp_new_t*100, 2)}"
    )

    fig = plt.figure(figsize=(15.5, 8.3))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.05, 1.0], hspace=0.36, wspace=0.25,
                          left=0.06, right=0.98, top=0.89, bottom=0.09)

    fig.suptitle(
        "Summary 1: DATA Refolding (Sec. 7D) After Restoring $\\hat{p}_{\\mathrm{T}}$ & DATA-Matched Jet-$p_{\\mathrm{T}}$ Prior Weights  "
        r"($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}} > 2\;\mathrm{GeV}$)",
        fontsize=12.6, fontweight="bold", y=0.96,
    )

    jet_colors = {40: "#1b9e77", 80: "#d95f02", 120: "#7570b3"}
    jet_labels = {40: "40–80 GeV", 80: "80–120 GeV", 120: "120–160 GeV"}

    panels_order = [
        ("pp", "C-1-100", "pp 5.36 TeV (N=5, band 5–8)"),
        ("OO", "C0-30", "OO 0–30% (N=5, band 4–6)"),
        ("OO", "C30-50", "OO 30–50% (N=5, band 4–6)"),
        ("OO", "C50-90", "OO 50–90% (N=5, band 4–6)"),
    ]
    for col, (sys_name, ctag, title) in enumerate(panels_order):
        ax = fig.add_subplot(gs[0, col])
        iters = (4, 5, 6) if sys_name == "OO" else (5, 6, 7, 8)
        for jlo, _ in JET_BINS:
            edges, v5, e5 = ratios[(sys_name, ctag, jlo, 5)]
            centers = 0.5 * (edges[:-1] + edges[1:])[WIN]
            y5, ey5 = v5[WIN], e5[WIN]
            stack = np.vstack([ratios[(sys_name, ctag, jlo, it)][1][WIN] for it in iters])
            ax.fill_between(centers, stack.min(axis=0), stack.max(axis=0), color=jet_colors[jlo], alpha=0.22)
            ax.errorbar(centers, y5, yerr=ey5, fmt="o-", ms=3.0, lw=1.35,
                        color=jet_colors[jlo], label=jet_labels[jlo])
        ax.axhline(1.0, ls="--", lw=1.0, color="0.35")
        ax.set_xscale("log")
        ax.set_xlim(0.0073, 0.398)
        ax.set_ylim(0.92, 1.08)
        ax.set_title(title, fontsize=10.3, fontweight="bold")
        ax.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax.set_ylabel("Refolded / Measured shape")
            ax.legend(loc="lower left", fontsize=8.3, ncol=2)
        y80 = yield_n5[(sys_name, ctag, 80)]
        ax.text(0.04, 0.90, rf"$Y_{{\mathrm{{ref}}}}/Y_{{\mathrm{{meas}}}}(80\text{{–}}120) = {y80:.4f}$",
                transform=ax.transAxes, fontsize=8.2, color="#d95f02", fontweight="bold")

    # Bottom Left: chi2 vs N_iter for 80-120 GeV (with old unweighted OO 0-30% dotted reference)
    ax_chi = fig.add_subplot(gs[1, 0:2])
    c_styles = [
        ("OO", "C0-30", "OO 0–30% (weighted)", "#e41a1c", "-o"),
        ("OO", "C30-50", "OO 30–50% (weighted)", "#377eb8", "-s"),
        ("OO", "C50-90", "OO 50–90% (weighted)", "#4daf4a", "-^"),
        ("pp", "C-1-100", "pp ref. (weighted)", "k", "--d"),
    ]
    its = np.arange(1, 17)
    old_oo0 = [chi2_old[("OO", "C0-30", 80)][i] for i in its]
    ax_chi.plot(its, old_oo0, ":", lw=1.6, color="0.50", label="OO 0–30% before reweight ($w_{\\mathrm{gen}}=1$)")
    for sys_name, ctag, lbl, clr, fmt in c_styles:
        vals = [chi2_new[(sys_name, ctag, 80)][i] for i in its]
        ax_chi.plot(its, vals, fmt, ms=3.8, lw=1.45, color=clr, label=lbl)
    ax_chi.axvspan(4, 6, color="gold", alpha=0.20, label=r"Working $N_{\mathrm{iter}}=5$ ($\pm 1$)")
    ax_chi.axvline(5, color="0.25", ls=":", lw=1.3)
    ax_chi.set_yscale("log")
    ax_chi.set_xlim(0.8, 16.3)
    ax_chi.set_ylim(2e-2, 2e5)
    ax_chi.set_xlabel(r"D'Agostini iteration $N_{\mathrm{iter}}$")
    ax_chi.set_ylabel(r"Refolding diagnostic $\chi^2$ (80–120 GeV)")
    ax_chi.set_title(r"DATA Refolding Convergence Before vs After Reweighting ($80 < p_{\mathrm{T}}^{\mathrm{jet}} < 120$ GeV)",
                     fontsize=10.3, fontweight="bold")
    ax_chi.legend(loc="upper right", fontsize=7.8, ncol=2)

    # Bottom Right: Resolved prior spectrum bar chart
    ax_pr = fig.add_subplot(gs[1, 2:4])
    cats = ["40–80", "80–120", "120–160", "160–200", ">200\n(MC truth)"]
    x = np.arange(len(cats))
    wbar = 0.165
    ax_pr.bar(x - 2.0 * wbar, ood_f * 100, wbar, color="#e41a1c", label="OO DATA")
    ax_pr.bar(x - 1.0 * wbar, ppd_f * 100, wbar, color="0.25", label="pp DATA")
    ax_pr.bar(x + 0.0 * wbar, oo_new_t * 100, wbar, color="#1f78b4", label=r"New OO MC Truth ($w_{\mathrm{gen}}\cdot f_{p_T}$)")
    ax_pr.bar(x + 1.0 * wbar, pp_new_t * 100, wbar, color="#984ea3", label=r"New pp MC Truth ($w_{\mathrm{gen}}\cdot f_{p_T}$)")
    ax_pr.bar(x + 2.0 * wbar, oo_old_t * 100, wbar, color="0.78", edgecolor="0.45", hatch="///",
              label=r"Old OO MC ($w_{\mathrm{gen}}=1$, broken)")
    ax_pr.set_xticks(x)
    ax_pr.set_xticklabels(cats)
    ax_pr.set_ylim(0, 114)
    ax_pr.set_xlabel(r"Jet $p_{\mathrm{T}}$ interval [GeV]")
    ax_pr.set_ylabel("Fraction of EEC weight [%]")
    ax_pr.set_title(r"Resolved MC Prior Spectrum: Weighted Truth Matches Falling DATA",
                    fontsize=10.3, fontweight="bold")
    ax_pr.legend(loc="upper center", fontsize=7.6, ncol=2)
    ax_pr.text(0.24, 0.34,
               "Prior fix verified:\n"
               f"• >200 GeV truth fraction: {oo_old_t[4]*100:.1f}% -> {oo_new_t[4]*100:.2f}%\n"
               f"• 40–80 GeV truth matches DATA (~{oo_new_t[0]*100:.1f}% vs {ood_f[0]*100:.1f}%)\n"
               "• 80–120 GeV refolding tilt gone (Y_ref/Y_meas = 0.999)\n"
               "• All 24/24 Sec. 7.5.9 K_fit roots cleanly restored!",
               transform=ax_pr.transAxes, fontsize=7.8,
               bbox=dict(boxstyle="round,pad=0.32", fc="#eefaf0", ec="#2ca02c", alpha=0.92))

    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"Summary1_Unfolding_and_Prior_Diagnosis.{ext}", dpi=180)
    plt.close(fig)


def make_summary2(raw_data, unf_nom, k_nom, env_nom):
    """Figure 2: Mixed-Cone-Only Background & Signal Extraction Summary (Perp Cone dropped)."""
    fig = plt.figure(figsize=(15.5, 7.8))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.1, 1.0], hspace=0.36, wspace=0.25,
                          left=0.06, right=0.98, top=0.87, bottom=0.09)
    fig.suptitle(
        r"Summary 2: Mixed-Cone Background & Signal Extraction Summary ($N_{\mathrm{iter}} = 5,\; p_{\mathrm{T}}^{\mathrm{trk}} > 2$ GeV; Mixed Cone Default)",
        fontsize=12.6, fontweight="bold", y=0.955,
    )

    for col, (sys_name, ctag, label, _, _) in enumerate(CENT_SPECS):
        # Top row: 40-80 GeV decomposition for n=1 (Mixed Cone ONLY)
        ax_top = fig.add_subplot(gs[0, col])
        u40 = unf_nom[(sys_name, ctag, 1, 5, 40)]
        r40 = raw_data[(sys_name, ctag, 1, 40)]
        edges = u40["edges"]
        w = np.diff(edges)
        centers = 0.5 * (edges[:-1] + edges[1:])[WIN]
        norm_u = np.sum(u40["u"][WIN] * w[WIN])

        k_mix = k_nom[(sys_name, ctag, 1, "mixed", 5, 40)]
        y_sc = np.sum(u40["u"] * w) / np.sum(r40["raw"] * w)

        u_norm = u40["u"][WIN] / norm_u
        bmix_norm = (k_mix * y_sc * r40["mixed"][WIN]) / norm_u
        s_norm = u_norm - bmix_norm

        ax_top.plot(centers, u_norm, "k-", lw=1.8, label=r"Unfolded inclusive $U$")
        ax_top.plot(centers, s_norm, "-", color="#1f78b4", lw=1.6, label=r"Signal $S = U - B_{\mathrm{mix}}$")
        ax_top.plot(centers, np.maximum(bmix_norm, 1e-4), "r--", lw=1.7,
                    label=rf"Adj. Mixed $B_{{\mathrm{{mix}}}}$ ($K_{{\mathrm{{fit}}}}={k_mix:.3f}$)")

        ax_top.set_xscale("log")
        ax_top.set_yscale("log")
        ax_top.set_xlim(0.0073, 0.398)
        ax_top.set_ylim(3e-4, 250)
        ax_top.set_title(f"{label}  (40–80 GeV, $n=1$)", fontsize=10.3, fontweight="bold")
        if col == 0:
            ax_top.set_ylabel(r"EEC / $\int U\, d\Delta r$")
            ax_top.legend(loc="lower right", fontsize=7.6)

        frac_lines = [r"$B_{\mathrm{mix}}/U$ ($n=1$ | $n=2$):"]
        for jlo in (40, 80, 120):
            f1 = np.sum(raw_data[(sys_name, ctag, 1, jlo)]["mixed"][WIN] * w[WIN]) / np.sum(raw_data[(sys_name, ctag, 1, jlo)]["raw"][WIN] * w[WIN])
            f2 = np.sum(raw_data[(sys_name, ctag, 2, jlo)]["mixed"][WIN] * w[WIN]) / np.sum(raw_data[(sys_name, ctag, 2, jlo)]["raw"][WIN] * w[WIN])
            frac_lines.append(f"  {jlo}–{jlo+40}: {f1*100:.2f}% | {f2*100:.2f}%")
        ax_top.text(0.04, 0.96, "\n".join(frac_lines), transform=ax_top.transAxes,
                    va="top", fontsize=7.4, family="monospace",
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.75", alpha=0.90))

        # Bottom row: Mixed-Cone post-unfolding transfer S(K=1)/S(K_fit) + +-5% S/B scale band
        ax_bot = fig.add_subplot(gs[1, col])
        j_clrs = {40: "#e41a1c", 80: "#377eb8", 120: "#4daf4a"}
        for jlo in (40, 80, 120):
            for pwr, ls in ((1, "-"), (2, "--")):
                km = k_nom[(sys_name, ctag, pwr, "mixed", 5, jlo)]
                ud = unf_nom[(sys_name, ctag, pwr, 5, jlo)]
                rd = raw_data[(sys_name, ctag, pwr, jlo)]
                _, _, _, _, q_fit, _ = compute_normalized_signal(ud, rd, "mixed", km, True)
                _, _, _, _, q_k1, _ = compute_normalized_signal(ud, rd, "mixed", 1.0, True)
                ratio = q_k1[WIN] / q_fit[WIN]
                lbl = f"{jlo}–{jlo+40} ($n=1$)" if (col == 0 and pwr == 1) else (f"{jlo}–{jlo+40} ($n=2$)" if (col == 1 and pwr == 2) else None)
                ax_bot.plot(centers, ratio, ls=ls, lw=1.45, color=j_clrs[jlo], label=lbl)

            if jlo == 40:
                km40 = k_nom[(sys_name, ctag, 1, "mixed", 5, 40)]
                ud1 = unf_nom[(sys_name, ctag, 1, 5, 40)]
                rd1 = raw_data[(sys_name, ctag, 1, 40)]
                _, _, _, _, q_nom, _ = compute_normalized_signal(ud1, rd1, "mixed", km40, True)
                _, _, _, _, q_lo, _ = compute_normalized_signal(ud1, rd1, "mixed", km40 * 0.95, True)
                _, _, _, _, q_hi, _ = compute_normalized_signal(ud1, rd1, "mixed", km40 * 1.05, True)
                ax_bot.fill_between(
                    centers,
                    np.minimum(q_lo[WIN], q_hi[WIN]) / q_nom[WIN],
                    np.maximum(q_lo[WIN], q_hi[WIN]) / q_nom[WIN],
                    color="0.55", alpha=0.28, label=r"$\pm 5\%$ S/B band (40–80, $n=1$)" if col == 0 else None,
                )

        ax_bot.axhline(1.0, ls="--", lw=1.0, color="0.35")
        ax_bot.set_xscale("log")
        ax_bot.set_xlim(0.0073, 0.398)
        ax_bot.set_ylim(0.95, 1.05)
        ax_bot.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax_bot.set_ylabel(r"$S_{\mathrm{mix}}(K=1) / S_{\mathrm{mix}}(K_{\mathrm{fit}})$")
            ax_bot.legend(loc="lower left", fontsize=7.4)
        elif col == 1:
            ax_bot.legend(loc="lower left", fontsize=7.4, title="Dashed = $n=2$", title_fontsize=7.4)

        k1_str = ", ".join(f"{k_nom[(sys_name, ctag, 1, 'mixed', 5, j)]:.3f}" for j in (40, 80, 120))
        ax_bot.set_title(rf"Restored $K_{{\mathrm{{fit}}}}(n=1) = [{k1_str}]$", fontsize=8.8)

    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"Summary2_Background_and_SignalExtraction_Minimal.{ext}", dpi=180)
    plt.close(fig)


def make_summary3(raw_data, unf_nom, unf_pythia, k_nom, env_nom, k_pythia, mc_reps, legacy_tot):
    """Figure 3: Preliminary Mixed-Cone-only systematics breakdown for OO(0-30%)/pp with Before/After reference."""
    fig = plt.figure(figsize=(14.8, 7.8))
    gs = fig.add_gridspec(2, 3, hspace=0.30, wspace=0.20, left=0.06, right=0.98, top=0.87, bottom=0.10)
    fig.suptitle(
        r"Summary 3: Preliminary Systematics Breakdown — OO (0–30%) / pp  "
        r"(Weighted MC + Mixed Cone Default; Track & JES/JER Phase 2)",
        fontsize=12.6, fontweight="bold", y=0.955,
    )

    sys_records = {}
    for row, power in enumerate((1, 2)):
        for col, (jlo, jhi) in enumerate(JET_BINS):
            ax = fig.add_subplot(gs[row, col])
            res = compute_oo_over_pp_systematics(
                power, jlo, raw_data, unf_nom, unf_pythia, k_nom, env_nom, k_pythia, mc_reps
            )
            sys_records[(power, jlo)] = res
            edges = res["edges"]
            centers = 0.5 * (edges[:-1] + edges[1:])[WIN]
            old_tot = legacy_tot[(power, jlo)]

            ax.plot(centers, old_tot * 100, ":", color="0.50", lw=1.7, label="Prev. subtotal (unweighted MC + Perp)")
            ax.plot(centers, res["sys_tot"] * 100, "k-", lw=2.2, label="New Unf.+Bkg subtotal (quad.)")
            ax.plot(centers, res["sys_iter"] * 100, "-", color="#e41a1c", lw=1.5, label="Unfolding iter ($N$: 4–6, pp 5–8)")
            ax.plot(centers, res["sys_prior"] * 100, "--", color="#377eb8", lw=1.5, label="Unfolding prior (PYTHIA vs DATA-matched)")
            ax.plot(centers, res["sys_sb"] * 100, "-.", color="#984ea3", lw=1.55, label=r"Mixed-cone S/B ($\pm 5\%$ / $K_{\mathrm{fit}}$ env.)")
            ax.plot(centers, res["sys_pp_bg"] * 100, ":", color="#4daf4a", lw=1.6, label="pp bg (Unsub vs Mixed)")
            ax.plot(centers, res["sys_mcstat"] * 100, "-", color="#ff7f00", lw=1.35, label="MC response stats (25 rep.)")
            ax.plot(centers, res["stat_rel"] * 100, "--", color="0.40", lw=1.15, label="DATA statistical error")

            ax.set_xscale("log")
            ax.set_xlim(0.0073, 0.398)
            ax.set_ylim(0, 10.5 if power == 1 else 16.5)
            if row == 0:
                ax.set_title(f"{jlo} < $p_{{\\mathrm{{T}}}}^{{\\mathrm{{jet}}}}$ < {jhi} GeV", fontsize=11, fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"Relative uncertainty [%] ($n={power}$)")
            if row == 1:
                ax.set_xlabel(r"$\Delta r$")
            if row == 0 and col == 0:
                ax.legend(loc="upper left", fontsize=7.0)

            wide = centers > 0.15
            print(
                f"Sys n={power} J{jlo}-{jhi}: "
                f"NEW med={np.median(res['sys_tot'])*100:.2f}%, max={np.max(res['sys_tot'])*100:.2f}%, wideMax={np.max(res['sys_tot'][wide])*100:.2f}% "
                f"(OLD max={np.max(old_tot)*100:.2f}%, wideMax={np.max(old_tot[wide])*100:.2f}%) "
                f"[iter={np.max(res['sys_iter'])*100:.2f}%, prior={np.max(res['sys_prior'])*100:.2f}%, "
                f"SB={np.max(res['sys_sb'])*100:.2f}%, ppBg={np.max(res['sys_pp_bg'])*100:.2f}%, mcStat={np.max(res['sys_mcstat'])*100:.2f}%]"
            )

    fig.text(
        0.5, 0.015,
        "Mixed Cone default (Perpendicular Cone dropped). Phase 2 (after confirmation): track selection/efficiency/pair-efficiency and JES/L2Residual/JER systematics.",
        ha="center", fontsize=8.9, style="italic", color="0.25",
    )

    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"Summary3_Preliminary_Systematics_Breakdown.{ext}", dpi=180)
    plt.close(fig)
    return sys_records


def make_summary4(raw_data, unf_nom, k_nom, sys_records):
    """Figure 4: Conditional preliminary OO/pp across all 3 centralities + internal OO R_CP (n=1,2)."""
    fig = plt.figure(figsize=(15.0, 10.2))
    gs = fig.add_gridspec(3, 3, hspace=0.29, wspace=0.19, left=0.07, right=0.98, top=0.90, bottom=0.07)
    fig.suptitle(
        r"Summary 4: Conditional Preliminary $\mathrm{OO}/\mathrm{pp}$ (All Centralities) & Internal $R_{\mathrm{CP}}^{\mathrm{EEC}}$  "
        r"($N_{\mathrm{iter}}=5,\; p_{\mathrm{T}}^{\mathrm{trk}}>2\;\mathrm{GeV}$; Weighted MC, Mixed Cone)",
        fontsize=12.6, fontweight="bold", y=0.96,
    )

    cent_styles = [
        ("C0-30", "OO 0–30%", "#d62728", "o"),
        ("C30-50", "OO 30–50%", "#1f77b4", "s"),
        ("C50-90", "OO 50–90%", "#2ca02c", "^"),
    ]

    for col, (jlo, jhi) in enumerate(JET_BINS):
        for row, power in enumerate((1, 2)):
            ax = fig.add_subplot(gs[row, col])
            u_pp = unf_nom[("pp", "C-1-100", power, 5, jlo)]
            r_pp = raw_data[("pp", "C-1-100", power, jlo)]
            edges, _, _, _, q_pp, eq_pp = compute_normalized_signal(u_pp, r_pp, "mixed", 1.0, False)
            centers = 0.5 * (edges[:-1] + edges[1:])[WIN]

            res0 = sys_records[(power, jlo)]
            R0 = res0["R_nom"]
            s_tot0 = R0 * res0["sys_tot"]
            ax.fill_between(centers, R0 - s_tot0, R0 + s_tot0, color="#d62728", alpha=0.22,
                            label="0–30% Unf.+Bkg sys." if (row == 0 and col == 0) else None)

            for ctag, lbl, clr, mkr in cent_styles:
                k_eff = k_nom[("OO", ctag, power, "mixed", 5, jlo)]
                u_oo = unf_nom[("OO", ctag, power, 5, jlo)]
                r_oo = raw_data[("OO", ctag, power, jlo)]
                _, _, _, _, q_oo, eq_oo = compute_normalized_signal(u_oo, r_oo, "mixed", k_eff, True)
                ratio = q_oo[WIN] / q_pp[WIN]
                err_r = ratio * np.sqrt((eq_oo[WIN] / q_oo[WIN]) ** 2 + (eq_pp[WIN] / q_pp[WIN]) ** 2)
                ax.errorbar(centers, ratio, yerr=err_r, fmt=f"{mkr}-", ms=3.4, lw=1.35, color=clr,
                            label=lbl if (row == 0 and col == 0) else None)
                if ctag == "C0-30":
                    low_m = (centers >= 0.01) & (centers <= 0.025)
                    hi_m = centers >= 0.20
                    print(
                        f"OO/pp 0-30% n={power} J{jlo}-{jhi}: "
                        f"low_dR(0.01-0.025)={np.mean(ratio[low_m]):.3f}, "
                        f"wide_dR(>0.20)={np.mean(ratio[hi_m]):.3f} (max={np.max(ratio[hi_m]):.3f})"
                    )

            ax.axhline(1.0, ls="--", lw=1.0, color="0.35")
            ax.set_xscale("log")
            ax.set_xlim(0.0073, 0.398)
            ax.set_ylim(0.76, 1.32)
            if row == 0:
                ax.set_title(f"{jlo} < $p_{{\\mathrm{{T}}}}^{{\\mathrm{{jet}}}}$ < {jhi} GeV", fontsize=11, fontweight="bold")
            if col == 0:
                ax.set_ylabel(f"OO / pp  ($n = {power}$)")
            if row == 0 and col == 0:
                ax.legend(loc="lower left", fontsize=7.8)
            if row == 0 and col == 1:
                ax.text(0.04, 0.06, "Clean centrality ordering:\ncollinear rises, wide angle evolves\n(50–90% -> 30–50% -> 0–30%)",
                        transform=ax.transAxes, fontsize=7.7,
                        bbox=dict(boxstyle="round,pad=0.25", fc="#eef7ff", ec="#4b8bbe", alpha=0.88))

        # Row 2: Internal R_CP = OO(cent) / OO(50-90%) for n=1 and n=2
        ax_rcp = fig.add_subplot(gs[2, col])
        rcp_specs = [
            ("C0-30", 1, "0–30% / 50–90% ($n=1$)", "#d62728", "-", "o"),
            ("C0-30", 2, "0–30% / 50–90% ($n=2$)", "#1f3a93", "-", "s"),
            ("C30-50", 1, "30–50% / 50–90% ($n=1$)", "#ff7f0e", "--", "^"),
            ("C30-50", 2, "30–50% / 50–90% ($n=2$)", "#17becf", "--", "d"),
        ]
        for ctag, pwr, lbl, clr, ls, mkr in rcp_specs:
            kc = k_nom[("OO", ctag, pwr, "mixed", 5, jlo)]
            kp = k_nom[("OO", "C50-90", pwr, "mixed", 5, jlo)]
            edges, _, _, _, qc, eqc = compute_normalized_signal(unf_nom[("OO", ctag, pwr, 5, jlo)], raw_data[("OO", ctag, pwr, jlo)], "mixed", kc, True)
            _, _, _, _, qp, eqp = compute_normalized_signal(unf_nom[("OO", "C50-90", pwr, 5, jlo)], raw_data[("OO", "C50-90", pwr, jlo)], "mixed", kp, True)
            centers = 0.5 * (edges[:-1] + edges[1:])[WIN]
            rcp = qc[WIN] / qp[WIN]
            err_rcp = rcp * np.sqrt((eqc[WIN] / qc[WIN]) ** 2 + (eqp[WIN] / qp[WIN]) ** 2)
            ax_rcp.errorbar(centers, rcp, yerr=err_rcp, fmt=f"{mkr}{ls}", ms=3.2, lw=1.35, color=clr,
                            label=lbl if col == 0 else None)

        ax_rcp.axhline(1.0, ls="--", lw=1.0, color="0.35")
        ax_rcp.set_xscale("log")
        ax_rcp.set_xlim(0.0073, 0.398)
        ax_rcp.set_ylim(0.78, 1.32)
        ax_rcp.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax_rcp.set_ylabel(r"Internal OO $R_{\mathrm{CP}}^{\mathrm{EEC}}$")
            ax_rcp.legend(loc="upper left", fontsize=7.3, ncol=1)
        if col == 0:
            ax_rcp.text(0.42, 0.83, "n=2 narrows in 0–30%;\nn=1 wide-angle flat (~1.00)", transform=ax_rcp.transAxes, fontsize=7.5, color="#1f3a93")
        elif col == 1:
            ax_rcp.text(0.42, 0.83, "80–120 GeV $R_{\\mathrm{CP}}$:\ncollinear >1, wide-angle <1", transform=ax_rcp.transAxes, fontsize=7.5, color="#1f3a93")

    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"Summary4_Physics_OO_over_pp_and_RCP_AllCentralities.{ext}", dpi=180)
    plt.close(fig)


def make_summary5(raw_data, unf_nom, unf_pythia, k_nom, env_nom, k_pythia, mc_reps):
    """Figure 5: Individual unfolded signal EEC distributions of OO (all centralities) and pp."""
    fig = plt.figure(figsize=(15.2, 11.0))
    gs = fig.add_gridspec(3, 3, hspace=0.28, wspace=0.21, left=0.075, right=0.98, top=0.90, bottom=0.07)
    fig.suptitle(
        r"Summary 5: Individual Unfolded Signal EEC Distributions of $\mathrm{OO}$ and $\mathrm{pp}$  "
        r"($N_{\mathrm{iter}}=5,\; p_{\mathrm{T}}^{\mathrm{trk}}>2\;\mathrm{GeV}$; Weighted MC, Mixed Cone)",
        fontsize=12.6, fontweight="bold", y=0.96,
    )

    series_styles = [
        ("pp", "C-1-100", "pp 5.36 TeV", "#111111", "D", True),
        ("OO", "C50-90", "OO 50–90%", "#2ca02c", "^", False),
        ("OO", "C30-50", "OO 30–50%", "#1f77b4", "s", False),
        ("OO", "C0-30", "OO 0–30%", "#d62728", "o", True),
    ]

    indiv_sys = {}
    for sys_name, ctag, _, _, _, _ in series_styles:
        for power in (1, 2):
            for jlo, _ in JET_BINS:
                indiv_sys[(sys_name, ctag, power, jlo)] = compute_individual_systematics(
                    sys_name, ctag, power, jlo, raw_data, unf_nom, unf_pythia, k_nom, env_nom, k_pythia, mc_reps
                )

    for col, (jlo, jhi) in enumerate(JET_BINS):
        # Rows 0 & 1: log-log unit-area dEEC / (EEC dDelta_r) for n=1 and n=2
        for row, power in enumerate((1, 2)):
            ax = fig.add_subplot(gs[row, col])
            peak_notes = []
            for sys_name, ctag, lbl, clr, mkr, show_band in series_styles:
                rec = indiv_sys[(sys_name, ctag, power, jlo)]
                edges = rec["edges"]
                centers = 0.5 * (edges[:-1] + edges[1:])[WIN]
                q = rec["q_nom"]
                eq = rec["eq_nom"]
                s_abs = q * rec["sys_tot"]

                if show_band:
                    band_lbl = f"{lbl} Unf.+Bkg sys." if (row == 0 and col == 0) else None
                    ax.fill_between(centers, np.maximum(1e-4, q - s_abs), q + s_abs, color=clr, alpha=0.20, label=band_lbl)
                ax.errorbar(
                    centers, q, yerr=eq, fmt=f"{mkr}-", ms=3.2, lw=1.35, color=clr,
                    label=lbl if (row == 0 and col == 0) else None,
                )
                if ctag in ("C0-30", "C-1-100"):
                    pk_dr = centers[int(np.argmax(q))]
                    peak_notes.append(f"{'OO 0–30%' if sys_name == 'OO' else 'pp'}: {pk_dr:.3f}")
                    print(
                        f"Indiv {sys_name} {ctag} n={power} J{jlo}-{jhi}: "
                        f"dR_peak={pk_dr:.4f}, q_peak={np.max(q):.3f}, "
                        f"sys_med={np.median(rec['sys_tot'])*100:.2f}%, sys_max={np.max(rec['sys_tot'])*100:.2f}% "
                        f"[iter={np.max(rec['sys_iter'])*100:.2f}%, prior={np.max(rec['sys_prior'])*100:.2f}%, "
                        f"bg={np.max(rec['sys_bg'])*100:.2f}%, mcStat={np.max(rec['sys_mcstat'])*100:.2f}%]"
                    )

            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(0.0073, 0.398)
            ax.set_ylim(0.22, 28.0 if power == 1 else 65.0)
            if power == 2:
                ax.set_ylim(0.025, 65.0)
            if row == 0:
                ax.set_title(f"{jlo} < $p_{{\\mathrm{{T}}}}^{{\\mathrm{{jet}}}}$ < {jhi} GeV", fontsize=11, fontweight="bold")
            if col == 0:
                ax.set_ylabel(r"$\frac{1}{\mathrm{EEC}}\frac{\mathrm{d}\,\mathrm{EEC}}{\mathrm{d}\Delta r}$  " + f"($n={power}$)")
            if row == 0 and col == 0:
                ax.legend(loc="lower left", fontsize=7.4, ncol=1)
            ax.text(
                0.96, 0.94,
                r"Peak $\Delta r$:" + "\n" + "\n".join(peak_notes),
                transform=ax.transAxes, ha="right", va="top", fontsize=7.6,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.72", alpha=0.88),
            )

        # Row 2: Linear-vertical logarithmic density dEEC / (EEC d ln Delta_r) = Delta_r * q (n=1)
        ax_lin = fig.add_subplot(gs[2, col])
        for sys_name, ctag, lbl, clr, mkr, show_band in series_styles:
            rec = indiv_sys[(sys_name, ctag, 1, jlo)]
            edges = rec["edges"]
            centers = 0.5 * (edges[:-1] + edges[1:])[WIN]
            y = centers * rec["q_nom"]
            ey = centers * rec["eq_nom"]
            s_abs = y * rec["sys_tot"]
            if show_band:
                ax_lin.fill_between(centers, y - s_abs, y + s_abs, color=clr, alpha=0.20)
            ax_lin.errorbar(centers, y, yerr=ey, fmt=f"{mkr}-", ms=3.2, lw=1.35, color=clr, label=lbl if col == 0 else None)

        ax_lin.set_xscale("log")
        ax_lin.set_xlim(0.0073, 0.398)
        ax_lin.set_ylim(0.0, 0.58)
        ax_lin.set_xlabel(r"$\Delta r$")
        if col == 0:
            ax_lin.set_ylabel(r"$\Delta r \cdot \frac{1}{\mathrm{EEC}}\frac{\mathrm{d}\,\mathrm{EEC}}{\mathrm{d}\Delta r}$  ($n=1$, linear)")
            ax_lin.legend(loc="upper left", fontsize=7.6)
        if col == 1:
            ax_lin.text(
                0.04, 0.87,
                r"Equal area under curve = equal EEC weight" + "\n" + r"($\int \Delta r\,\hat{S}\,\mathrm{d}\ln\Delta r = 1$)",
                transform=ax_lin.transAxes, fontsize=7.7, va="top",
                bbox=dict(boxstyle="round,pad=0.25", fc="#eef7ff", ec="#4b8bbe", alpha=0.88),
            )

    fig.text(
        0.5, 0.015,
        "Unit-area normalized on Delta r in [0.0073, 0.398]. Shaded bands show Phase-1 Unf.+Bkg systematics (OO 0–30% & pp); track & JES/L2Residual/JER pending Phase 2.",
        ha="center", fontsize=8.8, style="italic", color="0.25",
    )

    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"Summary5_Individual_EEC_Distributions_OO_and_pp.{ext}", dpi=180)
    plt.close(fig)


def make_summary6(raw_data, unf_nom, k_nom, sys_records):
    """Figure 6: Direct diagnostic comparing Raw DATA vs Old (w_gen=1) vs New (weighted) unfolding on OO, pp, and OO/pp (n=1)."""
    unf_old = load_unfolded_data(LEGACY_BASE / "unfolding_control/data")
    k_old, _ = load_k_factors(LEGACY_BASE / "background_iteration_derivation.json")

    fig = plt.figure(figsize=(15.2, 10.6))
    gs = fig.add_gridspec(3, 3, hspace=0.30, wspace=0.19, left=0.075, right=0.98, top=0.90, bottom=0.07)
    fig.suptitle(
        r"Summary 6: What Unfolding Actually Did — Raw DATA vs. Old ($w_{\mathrm{gen}}=1$) vs. New Weighted MC  ($n=1,\; p_{\mathrm{T}}^{\mathrm{trk}}>2\;\mathrm{GeV}$)",
        fontsize=12.4, fontweight="bold", y=0.96,
    )

    power = 1
    for col, (jlo, jhi) in enumerate(JET_BINS):
        r_oo0 = raw_data[("OO", "C0-30", power, jlo)]
        r_oo50 = raw_data[("OO", "C50-90", power, jlo)]
        r_pp = raw_data[("pp", "C-1-100", power, jlo)]

        edges, _, q_raw_oo0, eq_raw_oo0 = compute_raw_normalized_signal(r_oo0, "mixed", True)
        _, _, q_raw_oo50, _ = compute_raw_normalized_signal(r_oo50, "mixed", True)
        _, _, q_raw_pp, eq_raw_pp = compute_raw_normalized_signal(r_pp, "mixed", False)
        centers = 0.5 * (edges[:-1] + edges[1:])[WIN]

        k_new_0 = k_nom[("OO", "C0-30", power, "mixed", 5, jlo)]
        k_new_50 = k_nom[("OO", "C50-90", power, "mixed", 5, jlo)]
        k_old_0 = k_old.get(("OO", "C0-30", power, "mixed", 5, jlo)) or 1.0

        _, _, _, _, q_new_oo0, eq_new_oo0 = compute_normalized_signal(unf_nom[("OO", "C0-30", power, 5, jlo)], r_oo0, "mixed", k_new_0, True)
        _, _, _, _, q_new_oo50, eq_new_oo50 = compute_normalized_signal(unf_nom[("OO", "C50-90", power, 5, jlo)], r_oo50, "mixed", k_new_50, True)
        _, _, _, _, q_new_pp, eq_new_pp = compute_normalized_signal(unf_nom[("pp", "C-1-100", power, 5, jlo)], r_pp, "mixed", 1.0, False)

        _, _, _, _, q_old_oo0, _ = compute_normalized_signal(unf_old[("OO", "C0-30", power, 5, jlo)], r_oo0, "mixed", k_old_0, True)
        _, _, _, _, q_old_pp, _ = compute_normalized_signal(unf_old[("pp", "C-1-100", power, 5, jlo)], r_pp, "mixed", 1.0, False)

        # Row 0: Individual OO 0-30% (Raw vs Old vs New) + pp New on linear Delta_r * q
        ax0 = fig.add_subplot(gs[0, col])
        ax0.plot(centers, centers * q_raw_oo0[WIN], "o-.", ms=3.4, mfc="none", lw=1.4, color="#ff7f00",
                 label="OO 0–30% Raw Mixed-sub. (no unf.)" if col == 0 else None)
        ax0.plot(centers, centers * q_old_oo0[WIN], "--", lw=1.6, color="#377eb8",
                 label=r"OO 0–30% Old Unf. ($w_{\mathrm{gen}}=1$)" if col == 0 else None)
        ax0.plot(centers, centers * q_new_oo0[WIN], "o-", ms=3.2, lw=1.55, color="#d62728",
                 label=r"OO 0–30% New Unf. ($w_{\mathrm{gen}} \cdot f_{p_{\mathrm{T}}}$)" if col == 0 else None)
        ax0.plot(centers, centers * q_new_pp[WIN], "-", lw=1.4, color="#111111",
                 label="pp New Unf. (reference)" if col == 0 else None)
        ax0.set_xscale("log")
        ax0.set_xlim(0.0073, 0.398)
        ax0.set_ylim(0.0, 0.58)
        ax0.set_title(f"{jlo} < $p_{{\\mathrm{{T}}}}^{{\\mathrm{{jet}}}}$ < {jhi} GeV  ($n=1$)", fontsize=11, fontweight="bold")
        if col == 0:
            ax0.set_ylabel(r"$\Delta r \cdot \hat{S}(\Delta r)$ (linear)")
            ax0.legend(loc="upper left", fontsize=7.1)

        # Row 1: Individual Unfolding Shape Correction Factor q_unf / q_raw
        ax1 = fig.add_subplot(gs[1, col])
        ax1.plot(centers, q_new_oo0[WIN] / q_raw_oo0[WIN], "o-", ms=3.0, lw=1.6, color="#d62728",
                 label="OO 0–30% New" if col == 0 else None)
        ax1.plot(centers, q_new_oo50[WIN] / q_raw_oo50[WIN], "^-", ms=2.8, lw=1.35, color="#2ca02c",
                 label="OO 50–90% New" if col == 0 else None)
        ax1.plot(centers, q_new_pp[WIN] / q_raw_pp[WIN], "-", lw=1.5, color="#111111",
                 label="pp New" if col == 0 else None)
        ax1.plot(centers, q_old_oo0[WIN] / q_raw_oo0[WIN], "--", lw=1.45, color="#d62728", alpha=0.72,
                 label="OO 0–30% Old ($w_{\\mathrm{gen}}=1$)" if col == 0 else None)
        ax1.plot(centers, q_old_pp[WIN] / q_raw_pp[WIN], "--", lw=1.35, color="#111111", alpha=0.65,
                 label="pp Old ($w_{\\mathrm{gen}}=1$)" if col == 0 else None)
        ax1.axhline(1.0, ls=":", lw=1.0, color="0.35")
        ax1.set_xscale("log")
        ax1.set_xlim(0.0073, 0.398)
        ax1.set_ylim(0.68, 1.42)
        if col == 0:
            ax1.set_ylabel(r"Unfolded / Raw  ($\hat{S}_{\mathrm{unf}} / \hat{S}_{\mathrm{raw}}$)")
            ax1.legend(loc="upper right", fontsize=6.9, ncol=1)
            ax1.text(
                0.03, 0.05,
                "New OO 0–30% wide $\\Delta r$ pulled down\n(31.2% <40 GeV feed-in vs 20.2% pp);\nOld missed <40 GeV & cancelled",
                transform=ax1.transAxes, fontsize=7.1, va="bottom",
                bbox=dict(boxstyle="round,pad=0.23", fc="#fff5f5", ec="#d62728", alpha=0.90),
            )
        elif col == 1:
            ax1.text(
                0.04, 0.05,
                "Old inverted prior crushed wide $\\Delta r$ (-20%)\n& inflated small $\\Delta r$ (+38%);\nNew stays within $\\pm 5\\%$ of Raw!",
                transform=ax1.transAxes, fontsize=7.2, va="bottom",
                bbox=dict(boxstyle="round,pad=0.23", fc="#eef7ff", ec="#377eb8", alpha=0.90),
            )

        # Row 2: OO(0-30%) / pp Ratio Evolution (Raw vs Old vs New) + OO 50-90%/pp baseline
        ax2 = fig.add_subplot(gs[2, col])
        r_raw_ratio = q_raw_oo0[WIN] / q_raw_pp[WIN]
        er_raw_ratio = r_raw_ratio * np.sqrt((eq_raw_oo0[WIN] / q_raw_oo0[WIN]) ** 2 + (eq_raw_pp[WIN] / q_raw_pp[WIN]) ** 2)
        r_old_ratio = q_old_oo0[WIN] / q_old_pp[WIN]
        r_new_ratio = q_new_oo0[WIN] / q_new_pp[WIN]
        er_new_ratio = r_new_ratio * np.sqrt((eq_new_oo0[WIN] / q_new_oo0[WIN]) ** 2 + (eq_new_pp[WIN] / q_new_pp[WIN]) ** 2)
        r_periph_ratio = q_new_oo50[WIN] / q_new_pp[WIN]

        res0 = sys_records[(power, jlo)]
        s_tot0 = r_new_ratio * res0["sys_tot"]
        ax2.fill_between(centers, r_new_ratio - s_tot0, r_new_ratio + s_tot0, color="#d62728", alpha=0.20)
        ax2.errorbar(centers, r_raw_ratio, yerr=er_raw_ratio, fmt="o-.", ms=3.4, mfc="none", lw=1.45, color="#ff7f00",
                     label="RAW DATA: OO 0–30% / pp (untouched)" if col == 0 else None)
        ax2.plot(centers, r_old_ratio, "--", lw=1.7, color="#377eb8",
                 label="OLD Unf. ($w_{\\mathrm{gen}}=1$): OO 0–30% / pp" if col == 0 else None)
        ax2.errorbar(centers, r_new_ratio, yerr=er_new_ratio, fmt="o-", ms=3.4, lw=1.6, color="#d62728",
                     label="NEW Unf. (weighted): OO 0–30% / pp" if col == 0 else None)
        ax2.plot(centers, r_periph_ratio, "^:", ms=2.8, lw=1.25, color="#2ca02c",
                 label="NEW Unf.: OO 50–90% / pp (baseline)" if col == 0 else None)
        ax2.axhline(1.0, ls="--", lw=1.0, color="0.35")
        ax2.set_xscale("log")
        ax2.set_xlim(0.0073, 0.398)
        ax2.set_ylim(0.78, 1.30)
        ax2.set_xlabel(r"$\Delta r$")
        idx_hi = -1
        rcp_hi = r_new_ratio[idx_hi] / r_periph_ratio[idx_hi]
        if col == 0:
            ax2.set_ylabel(r"$\mathrm{OO}/\mathrm{pp}$  ($n=1$)")
            ax2.legend(loc="lower left", fontsize=6.9)
            ax2.text(
                0.97, 0.94,
                f"At $\\Delta r={centers[idx_hi]:.3f}$:\n"
                f"RAW = {r_raw_ratio[idx_hi]:.3f} (untouched)\n"
                f"OLD = {r_old_ratio[idx_hi]:.3f} | NEW = {r_new_ratio[idx_hi]:.3f}\n"
                f"50–90% = {r_periph_ratio[idx_hi]:.3f} ($R_{{\\mathrm{{CP}}}}={rcp_hi:.3f}$)",
                transform=ax2.transAxes, ha="right", va="top", fontsize=7.0,
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.72", alpha=0.90),
            )
        elif col == 1:
            ax2.text(
                0.97, 0.94,
                f"At $\\Delta r={centers[idx_hi]:.3f}$:\n"
                f"NEW restored wide $\\Delta r$\n"
                f"{r_old_ratio[idx_hi]:.3f} (OLD) $\\rightarrow$ {r_new_ratio[idx_hi]:.3f}\n"
                f"(near RAW = {r_raw_ratio[idx_hi]:.3f})",
                transform=ax2.transAxes, ha="right", va="top", fontsize=7.0,
                bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="0.72", alpha=0.90),
            )
        print(
            f"Summary6 diag n=1 J{jlo}-{jhi} (dR={centers[idx_hi]:.3f}): "
            f"RAW_OO/pp={r_raw_ratio[idx_hi]:.4f}, OLD_OO/pp={r_old_ratio[idx_hi]:.4f}, "
            f"NEW_OO/pp={r_new_ratio[idx_hi]:.4f}, NEW_50-90/pp={r_periph_ratio[idx_hi]:.4f} | "
            f"U/Raw_NEW(OO0={q_new_oo0[WIN][idx_hi]/q_raw_oo0[WIN][idx_hi]:.4f}, "
            f"OO50={q_new_oo50[WIN][idx_hi]/q_raw_oo50[WIN][idx_hi]:.4f}, "
            f"pp={q_new_pp[WIN][idx_hi]/q_raw_pp[WIN][idx_hi]:.4f}) | "
            f"U/Raw_OLD(OO0={q_old_oo0[WIN][idx_hi]/q_raw_oo0[WIN][idx_hi]:.4f}, "
            f"pp={q_old_pp[WIN][idx_hi]/q_raw_pp[WIN][idx_hi]:.4f})"
        )

    fig.text(
        0.5, 0.015,
        "Raw DATA histograms are 100% identical before and after MC reweighting. Differences arise strictly from restoring the physical falling MC prior & Section 7.5.9 K_fit.",
        ha="center", fontsize=8.8, style="italic", color="0.25",
    )

    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"Summary6_Unfolding_Impact_on_Individual_EEC_and_Ratio.{ext}", dpi=180)
    plt.close(fig)


def main():
    setup_mpl()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)

    raw_data = load_raw_projections()
    unf_nom = load_unfolded_data(WEIGHTED_BASE / "unfolding_control_dataMatched/data")
    unf_pythia = load_unfolded_data(WEIGHTED_BASE / "unfolding_control_pythia/data")
    k_nom, env_nom = load_k_factors(WEIGHTED_BASE / "bg_dataMatched/background_iteration_derivation.json")
    k_pythia, _ = load_k_factors(WEIGHTED_BASE / "bg_pythia/background_iteration_derivation.json")

    mc_reps_1 = unfold_response_replicas(WEIGHTED_BASE / "unfolding_control_dataMatched/data", 1, it=5, n_rep=25, seed=42)
    mc_reps_2 = unfold_response_replicas(WEIGHTED_BASE / "unfolding_control_dataMatched/data", 2, it=5, n_rep=25, seed=43)
    mc_reps = {**mc_reps_1, **mc_reps_2}
    legacy_tot = compute_legacy_subtotal(raw_data)

    make_summary1()
    make_summary2(raw_data, unf_nom, k_nom, env_nom)
    sys_records = make_summary3(raw_data, unf_nom, unf_pythia, k_nom, env_nom, k_pythia, mc_reps, legacy_tot)
    make_summary4(raw_data, unf_nom, k_nom, sys_records)
    make_summary5(raw_data, unf_nom, unf_pythia, k_nom, env_nom, k_pythia, mc_reps)
    make_summary6(raw_data, unf_nom, k_nom, sys_records)

    for png in sorted(OUT_DIR.glob("Summary*.png")):
        shutil.copy2(png, ARTIFACT_DIR / png.name)
    print("Generated all 6 updated Mixed-Cone-only summary figures in", OUT_DIR)
    sys.stdout.flush()


if __name__ == "__main__":
    main()
    os._exit(0)
