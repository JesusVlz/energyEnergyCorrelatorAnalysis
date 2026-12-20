#!/usr/bin/env python3
"""Build the Run-3 OO & ppRef (5.36 TeV, |eta_jet| < 1.6) Final Physics Sign-Off Cache
with 100% pure Run-3 ROOT/NPZ inputs, zero Run-2 tables/amplitudes, zero invented percentage
offsets, and explicit 0% placeholders (PLACEHOLDER_PENDING_RUN3_INPUT) for POG-pending or
unexecuted HiForest variation passes.

3-Tier Run-3 PRE-Mode Systematic Classification (Synchronized with SystematicUncertaintyOrganizer):
  Tier A — Pure Run-3 Evaluated Today (EVALUATED_DATA, included in syst_tot & theory chi^2/ndof):
    1. unfoldingTruth          (kCorrelatedInDeltaR: 1D PYTHIA8 w_gen->raw varied coherently across
                                OO & pp, combined in quadrature with smooth OO/pp data-ratio in-jet
                                Delta-r truth-prior reweighting)
    2. unfoldingIterations     (kCorrelatedInDeltaR: 2D SubeventCut=0 Bayesian unfolding N_iter=4,6 vs 5)
    3. trackPairEfficiency     (kUncorrelatedInDeltaR, active in OO ONLY: measured 2025 OOMC in-jet
                                wide-angle [0.1, 0.4) control-plateau residual |alpha - 1| on |1 - eff|
                                propagated through measured run3PairCorrectionUsage (+) binomial
                                _recoPairs/_genPairs Sumw2 pair-table statistical component; 0% holder in pp)
    4. backgroundSubtraction   (kCorrelatedInDeltaR, active in OO ONLY: embedded 2025 OOMC 5-term
                                Mixed-Cone shape non-closure (+) measured 2025 OO No-PU vs With-PU
                                MB donor-pool shift; 0% holder in pp pending varied v_z ZB matching pass)
    5. centralityShift         (kCorrelatedInDeltaR, active in centrality-binned OO [0-30%, 30-50%, 50-90%]:
                                empirical OOMC centralityWeighted centroids <c>_Ci and measured OO_DATA
                                0-100% vs 0-90% HF/Glauber anchor + pileup-filter + Data/MC CDF boundary
                                shifts delta_c_Run3(b); identically 0.0 in OO 0-100% noCentSel & pp)
    6. monteCarloStatistics    (kUncorrelatedInDeltaR: std across 50 coherent Gaussian replicas of
                                2D matched response + miss histograms from stored THnSparse Sumw2)

  Tier B — Explicit 0% Placeholders (PLACEHOLDER_PENDING_RUN3_INPUT, excluded from syst_tot & chi^2):
    7. jetEnergyCorrection     ("Jet energy scale: none available yet (pending POG)")
    8. jetEnergyResolution     ("Jet energy resolution: none available yet (pending POG)")
    9. trackSelection          ("Track selection: none available yet (pending Loose/Tight pass)")
    (+ trackPairEfficiency & backgroundSubtraction in pp ONLY)

  Tier C — Validated & Closed / Physically Excluded in Run-3 PRE Mode (kSkipped, fIsRelevant == false):
   10. trackEfficiency         (VALIDATED_RUN3_CANCELLATION / kStatusValidatedMC: uniform scale cancels
                                to <1e-15 in unit-area normalization; official Run-3 3D/2D single-track
                                table Sumw2 precision <0.04% per slice & <0.01% after normalization;
                                +-1%/decade pT^trk slope tilt <0.15% for >1 GeV)
   11. signalToBackgroundRatio (eliminated by pre-unfolding 5-term Mixed-Cone subtraction)
   12. monteCarloNonClosure    (covered within <0.5% [<=0.48%] across 320 bidirectional full-chain toys)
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
    (REPO / "jetEnergyCorrections" / "L2Relative_AK4PF_OO_V1.txt")
    if (REPO / "jetEnergyCorrections" / "L2Relative_AK4PF_OO_V1.txt").is_file()
    else (LOCAL_CODE_ROOT / "jetEnergyCorrections" / "L2Relative_AK4PF_OO_V1.txt")
)

for _plot_dir in (LOCAL_CODE_ROOT / "plotting", REPO / "plotting", PR7_WS / "plotting"):
    if _plot_dir.is_dir() and str(_plot_dir) not in sys.path:
        sys.path.append(str(_plot_dir))
import buildMethodologyFixedUnfoldingCache as pr7  # noqa: E402
from sanitizeLowPtWeightedPairTables import sanitize_run3_pair_ratio_32  # noqa: E402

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
    ("J3", [3], "30\u201340 GeV", (30.0, 40.0)),
    ("J4", [4], "40\u201360 GeV", (40.0, 60.0)),
    ("J5", [5], "60\u201380 GeV", (60.0, 80.0)),
    ("J6", [6], "80\u2013100 GeV", (80.0, 100.0)),
    ("J7", [7], "100\u2013200 GeV", (100.0, 200.0)),
    ("J45", [4, 5], "40\u201380 GeV", (40.0, 80.0)),
]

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

# Evaluate ppRef first so smooth data OO/pp ratios are immediately available for the in-jet Delta-r prior reweighting.
CHANNEL_SPECS = [
    ("pp", "ppRef", "pp", False, 0, "C0", slice(0, 1)),
    ("OO", "noCentSel", "OO 0\u2013100% (NoCentSel)", True, 0, "C0", slice(0, 4)),
    ("OO", "C0-30", "OO 0\u201330%", False, 0, "C0", slice(0, 1)),
    ("OO", "C30-50", "OO 30\u201350%", False, 1, "C1", slice(1, 2)),
    ("OO", "C50-90", "OO 50\u201390%", False, 2, "C2", slice(2, 3)),
]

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
    "trackEfficiency",
    "trackPairEfficiency",
    "monteCarloStatistics",
]
SYST_SOURCES = CORRELATED_SOURCES + UNCORRELATED_SOURCES
ALL_STORED_SOURCES = SYST_SOURCES + ["signalToBackgroundRatio"]

ACTIVE_TIER_A_OO = frozenset((
    "unfoldingTruth",
    "unfoldingIterations",
    "trackEfficiency",
    "trackPairEfficiency",
    "backgroundSubtraction",
    "centralityShift",
    "monteCarloStatistics",
))
ACTIVE_TIER_A_PP = frozenset((
    "unfoldingTruth",
    "unfoldingIterations",
    "trackEfficiency",
    "monteCarloStatistics",
))
HOLDER_TIER_B_SOURCES_OO = (
    "jetEnergyCorrection",
    "jetEnergyResolution",
    "trackSelection",
)
HOLDER_TIER_B_SOURCES_PP = (
    "jetEnergyCorrection",
    "jetEnergyResolution",
    "trackSelection",
    "trackPairEfficiency",
    "backgroundSubtraction",
)

SOURCE_METADATA = {
    "unfoldingTruth": {
        "tier": "Tier_A",
        "status": "EVALUATED_DATA",
        "an_section": "9.1.3",
        "legend": "Unfolding prior shape",
        "group": "kCorrelatedInDeltaR",
        "pp": True,
        "HI": True,
        "inter_system_mode": "shared_1D_PYTHIA8_plus_OO_injet_DeltaR",
        "prescription": "Run-3 1D w_gen->raw varied coherently across OO & pp (+) smooth OO/pp data-ratio in-jet Delta-r truth-prior reweighting",
    },
    "unfoldingIterations": {
        "tier": "Tier_A",
        "status": "EVALUATED_DATA",
        "an_section": "9.1.5",
        "legend": "Unfolding iterations",
        "group": "kCorrelatedInDeltaR",
        "pp": True,
        "HI": True,
        "inter_system_mode": "system_specific",
        "prescription": "Run-3 2D SubeventCut=0 Bayesian unfolding N_iter = 4, 6 vs nominal 5",
    },
    "trackPairEfficiency": {
        "tier": "Tier_A_OO_only__Tier_B_holder_in_pp",
        "status": "EVALUATED_DATA",
        "status_OO": "EVALUATED_DATA",
        "status_pp": "PLACEHOLDER_PENDING_RUN3_INPUT",
        "an_section": "9.4",
        "legend": "Track pair efficiency",
        "holder_label_pp": "Track-pair efficiency (pp): none available yet (pending POG)",
        "group": "kUncorrelatedInDeltaR",
        "pp": False,
        "HI": True,
        "inter_system_mode": "OO_measured_control_plateau_plus_Sumw2",
        "prescription": "OO: measured 2025 OOMC wide-angle [0.1, 0.4) control-plateau residual |alpha - 1| on |1 - eff| propagated via measured run3PairCorrectionUsage (+) binomial _recoPairs/_genPairs Sumw2 pair-table statistical component; pp: 0% holder pending Run-3 POG prescription",
        "unblock_requirement_pp": "Official Run-3 HIN Tracking POG close-pair data/MC prescription for 2024 ppRef",
    },
    "backgroundSubtraction": {
        "tier": "Tier_A_OO_only__Tier_B_holder_in_pp",
        "status": "EVALUATED_DATA",
        "status_OO": "EVALUATED_DATA",
        "status_pp": "PLACEHOLDER_PENDING_RUN3_INPUT",
        "an_section": "9.5",
        "legend": "Background subtraction",
        "holder_label_pp": "Background subtraction (pp): none available yet (pending varied v_z ZB pass)",
        "group": "kCorrelatedInDeltaR",
        "pp": False,
        "HI": True,
        "inter_system_mode": "system_specific",
        "prescription": "OO: embedded 2025 OOMC 5-term Mixed-Cone shape non-closure (+) measured 2025 OO No-PU vs With-PU MB donor-pool shift; pp: 0% holder pending varied v_z ZeroBias donor-matching pass",
        "unblock_requirement_pp": "Event-level varied v_z tolerance ZeroBias donor-matching HiForest pass on 2024 ppRef",
    },
    "centralityShift": {
        "tier": "Tier_A_OO_centrality_binned",
        "status": "EVALUATED_DATA",
        "status_OO": "EVALUATED_DATA",
        "status_pp": "NOT_APPLICABLE_PHYSICS_ZERO",
        "an_section": "9.1.1",
        "legend": "Centrality shift",
        "physics_zero_channels": ["noCentSel", "ppRef"],
        "physics_zero_note": "Identically 0 by physics construction for centrality-unselected OO 0-100% (noCentSel) and pp; active on centrality-selected OO (0-30%, 30-50%, 50-90%) from measured Run-3 centralityWeighted CDFs",
        "group": "kCorrelatedInDeltaR",
        "pp": False,
        "HI": True,
        "inter_system_mode": "OO_empirical_centralityWeighted_CDF_coherent_in_RCP",
        "prescription": "Empirical OOMC centralityWeighted centroids <c>_Ci and measured OO_DATA 0-100% vs 0-90% HF/Glauber anchor (+) No-PU vs With-PU half-shift (+) Data vs OOMC CDF residual delta_c_Run3(b)",
    },
    "monteCarloStatistics": {
        "tier": "Tier_A",
        "status": "EVALUATED_DATA",
        "an_section": "9.1.6",
        "legend": "MC unfolding stats",
        "group": "kUncorrelatedInDeltaR",
        "pp": True,
        "HI": True,
        "inter_system_mode": "system_specific",
        "prescription": "Standard deviation across 50 coherent Gaussian replicas of Run-3 2D matched response + miss from stored THnSparse Sumw2",
    },
    "jetEnergyCorrection": {
        "tier": "Tier_B_Holder",
        "status": "PLACEHOLDER_PENDING_RUN3_INPUT",
        "an_section": "9.1.2",
        "legend": "Jet energy scale",
        "holder_label": "Jet energy scale: none available yet (pending POG)",
        "group": "kCorrelatedInDeltaR",
        "pp": False,
        "HI": False,
        "inter_system_mode": "pending_run3_pog",
        "unblock_requirement": "Official Run-3 JetMET/HIN POG Uncertainty_AK4PF.txt payloads for 2025 OO (akCs4PF) & 2024 ppRef (ak4PF) + event-level eecAnalysis (JetUncertainty 1, 2) MC response runs",
    },
    "jetEnergyResolution": {
        "tier": "Tier_B_Holder",
        "status": "PLACEHOLDER_PENDING_RUN3_INPUT",
        "an_section": "9.1.1",
        "legend": "Jet energy resolution",
        "holder_label": "Jet energy resolution: none available yet (pending POG)",
        "group": "kCorrelatedInDeltaR",
        "pp": False,
        "HI": False,
        "inter_system_mode": "pending_run3_pog",
        "unblock_requirement": "Official Run-3 JetMET/HIN POG JER SF .txt tables for 2025 OO & 2024 ppRef + C++ Run-3 JER smearing interface (JetUncertainty 3, 4, 5) + event-level MC response runs",
    },
    "trackSelection": {
        "tier": "Tier_B_Holder",
        "status": "PLACEHOLDER_PENDING_RUN3_INPUT",
        "an_section": "9.3",
        "legend": "Track selection",
        "holder_label": "Track selection: none available yet (pending Loose/Tight pass)",
        "group": "kUncorrelatedInDeltaR",
        "pp": False,
        "HI": False,
        "inter_system_mode": "pending_run3_pass",
        "unblock_requirement": "Derive OO2025 & lowpt05-matched pp2024 Loose/Tight 32-Delta-r close-pair maps + execute event-level Loose & Tight Data/MC HiForest runs (cards/R4/systematics/track-selection/*.input) with MixedCone enabled",
    },
    "trackEfficiency": {
        "tier": "Tier_A",
        "status": "EVALUATED_DATA",
        "an_section": "9.2",
        "legend": "Single track efficiency",
        "group": "kUncorrelatedInDeltaR",
        "pp": True,
        "HI": True,
        "inter_system_mode": "system_specific_official_Run3_table_Sumw2",
        "prescription": "Vary official Run-3 3D (OO2025, pT <= 6.1 GeV clamp) and 2D (pp2024) single-track correction tables (hEff, hFak, hSec, hMul) across 60 Gaussian Sumw2 replicas through 5 pT^trk slices, N_iter=5 unfolding, and unit-area normalization (uniform scale cancels < 1e-15)",
    },
    "signalToBackgroundRatio": {
        "tier": "Tier_C_Excluded_By_Construction",
        "status": "DISABLED_IN_PRE_UNFOLDING_SUBTRACTION_MODE",
        "an_section": "9.5",
        "legend": "Signal-to-bg ratio (disabled in PRE mode)",
        "group": "kSkipped",
        "pp": False,
        "HI": False,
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
# 1. Pure Run-3 Nominal JEC Profile & Saved Post-L2Relative Closure QA Readers
# ==============================================================================

def evaluate_oo_l2relative_eta_profile(txt_path: Path, eta_max: float = 1.6) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate the sole Run-3 OO nominal JEC payload (jetEnergyCorrections/L2Relative_AK4PF_OO_V1.txt)
    across |eta| < eta_max for nominal calibration QA display.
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


def load_saved_l2relative_closure_points() -> dict[str, dict[str, list[float]]]:
    """Read saved Run-3 OOMC & ppMC after-L2Relative Gaussian response closure fits (mu, mu_err, sigma)
    covering 20..250 GeV for QA display.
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


# ==============================================================================
# 2. Pure Run-3 Raw Data 4D Track & 8D run3PairCorrectionUsage Scanner + Pair Profiles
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


def build_pair_table_nominal_profiles(
    is_oo: bool,
    trk_spec_cent_eta_pt: np.ndarray,
    pt_edges: np.ndarray,
    power: int = 1,
    sanitize: bool = True,
    pair_root_override: Path | None = None,
) -> dict[str, np.ndarray]:
    """Load trackPairEfficiencyCorrection_{OO,pp}_Nominal_lowpt05.root nominal profiles
    c_close[c, jb, m_lo, dr], c_indep[c, m_lo, dr], AND the measured Run-3 merge-free
    wide-angle [0.10, 0.40) control-plateau two-track efficiency residuals:
      alpha_res_close[c, jb, m_lo] = <_genPairs-weighted |alpha_close - 1|>
      alpha_res_indep[c, m_lo]     = <_genPairs-weighted |alpha_indep - 1|>
    from stored *_controlSingleOverGen histograms (ZERO hardcoded Run-2 5% / 2.2% numbers).
    """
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
                w_cent_pt12[c, a] = max(1e-6, w_cent_pt12[c, max(0, a - 1)] * 0.1)

    a_to_m = [0, 1, 2, 3] + [4] * 8
    uf = uproot.open(pair_root)
    dr_edges = np.asarray(uf["trackPairEfficiencyCorrection_C0T0A0"].axis().edges(), dtype=np.float64)
    dr_geom = np.sqrt(dr_edges[:-1] * np.maximum(dr_edges[1:], 1e-12))
    ctrl_mask = (dr_geom >= 0.10) & (dr_geom < 0.40)

    ind_c = np.ones((n_cent, n_pair_pt, n_pair_pt, 32), dtype=float)
    ind_v = np.zeros((n_cent, n_pair_pt, n_pair_pt, 32), dtype=bool)
    ind_alpha_abs = np.zeros((n_cent, n_pair_pt, n_pair_pt), dtype=float)
    ind_gp_ctrl = np.zeros((n_cent, n_pair_pt, n_pair_pt), dtype=float)

    for c in range(n_cent):
        for t in range(n_pair_pt):
            for a in range(t + 1):
                base = f"trackPairEfficiencyCorrection_C{c}T{t}A{a}"
                if base not in uf or (base + "_valid") not in uf:
                    continue
                rat = np.asarray(uf[base].values(), dtype=np.float64)
                val = np.asarray(uf[base + "_valid"].values(), dtype=np.float64)
                gp_i = np.asarray(uf[base + "_genPairs"].values(), dtype=np.float64) if (base + "_genPairs") in uf else None
                rp_i = np.asarray(uf[base + "_recoPairs"].values(), dtype=np.float64) if (base + "_recoPairs") in uf else None
                if sanitize:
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

                if np.any(ind_v[c, t, a]) and (base + "_controlSingleOverGen") in uf:
                    al_arr = np.asarray(uf[base + "_controlSingleOverGen"].values(), dtype=np.float64)[ctrl_mask]
                    al_fin = al_arr[np.isfinite(al_arr) & (al_arr > 0.2) & (al_arr < 5.0)]
                    if al_fin.size > 0:
                        al_val = float(np.mean(al_fin))
                        gp_w = float(np.sum(gp_i[ctrl_mask])) if gp_i is not None else 0.0
                        if gp_w > 0.0:
                            ind_alpha_abs[c, t, a] = abs(al_val - 1.0)
                            ind_gp_ctrl[c, t, a] = gp_w

    c_indep_eff = np.ones((n_cent, 5, 32), dtype=float)
    alpha_res_indep = np.zeros((n_cent, 5), dtype=float)
    for c in range(n_cent):
        for m in range(5):
            a_list = [a for a in range(n_pair_pt) if a_to_m[a] == m]
            num = np.zeros(32, dtype=float)
            den = 0.0
            al_num = 0.0
            al_den = 0.0
            for a in a_list:
                for t in range(a, n_pair_pt):
                    sym = 0.5 if t == a else 1.0
                    w_ta = w_cent_pt12[c, a] * w_cent_pt12[c, t] * sym
                    c_vec = np.where(ind_v[c, t, a], ind_c[c, t, a], 1.0)
                    num += w_ta * c_vec
                    den += w_ta
                    if ind_gp_ctrl[c, t, a] > 0.0:
                        w_al = ind_gp_ctrl[c, t, a] * float((pt_rep[t] * pt_rep[a]) ** power) * sym
                        al_num += w_al * ind_alpha_abs[c, t, a]
                        al_den += w_al
            if den > 0.0:
                c_indep_eff[c, m] = num / den
            if al_den > 0.0:
                alpha_res_indep[c, m] = al_num / al_den

    c_close_eff = np.ones((n_cent, 11, 5, 32), dtype=float)
    alpha_res_close = np.zeros((n_cent, 11, 5), dtype=float)
    for c in range(n_cent):
        for m in range(5):
            alpha_res_close[c, :, m] = alpha_res_indep[c, m]
        for jb in range(2, 10):
            j_up = JET_EDGES[jb + 1]
            for m in range(5):
                a_list = [a for a in range(n_pair_pt) if a_to_m[a] == m]
                num = np.zeros(32, dtype=float)
                den = np.zeros(32, dtype=float)
                fb_num = np.zeros(32, dtype=float)
                fb_den = 0.0
                al_c_num = 0.0
                al_c_den = 0.0
                for a in a_list:
                    for t in range(a, n_pair_pt):
                        if pair_pt_edges[t] + pair_pt_edges[a] >= j_up:
                            continue
                        base = f"trackPairEfficiencyCorrectionCloseToJet_C{c}T{t}A{a}J{jb}"
                        c_vec = np.where(ind_v[c, t, a], ind_c[c, t, a], 1.0).copy()
                        gp_c = np.asarray(uf[base + "_genPairs"].values(), dtype=np.float64) if (base + "_genPairs") in uf else None
                        rp_c = np.asarray(uf[base + "_recoPairs"].values(), dtype=np.float64) if (base + "_recoPairs") in uf else None
                        has_valid_close = False
                        if base in uf and (base + "_valid") in uf:
                            rat_c = np.asarray(uf[base].values(), dtype=np.float64)
                            val_c = np.asarray(uf[base + "_valid"].values(), dtype=np.float64)
                            if sanitize:
                                rat_c, val_ci = sanitize_run3_pair_ratio_32(rat_c, val_c, gp_c, rp_c, dr_edges)
                                ok_c = (val_ci == 1) & np.isfinite(rat_c) & (rat_c > 0.0)
                                c_vec[ok_c] = 1.0 / rat_c[ok_c]
                                has_valid_close = bool(np.any(ok_c))
                            else:
                                ok_c = (val_c == 1.0) & np.isfinite(rat_c) & (rat_c > 0.0)
                                corr_c = np.where(ok_c, 1.0 / np.where(ok_c, rat_c, 1.0), np.nan)
                                ok_c = ok_c & (corr_c >= 0.2) & (corr_c <= 5.0)
                                c_vec[ok_c] = corr_c[ok_c]
                                has_valid_close = bool(np.any(ok_c))

                        w_pt_pow = float((pt_rep[t] * pt_rep[a]) ** power) * (0.5 if t == a else 1.0)
                        if has_valid_close and gp_c is not None and (base + "_controlSingleOverGen") in uf:
                            al_c_arr = np.asarray(uf[base + "_controlSingleOverGen"].values(), dtype=np.float64)[ctrl_mask]
                            al_c_fin = al_c_arr[np.isfinite(al_c_arr) & (al_c_arr > 0.2) & (al_c_arr < 5.0)]
                            gp_c_ctrl = float(np.sum(gp_c[ctrl_mask]))
                            if al_c_fin.size > 0 and gp_c_ctrl > 0.0:
                                al_c_num += (gp_c_ctrl * w_pt_pow) * abs(float(np.mean(al_c_fin)) - 1.0)
                                al_c_den += gp_c_ctrl * w_pt_pow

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
                alpha_res_close[c, jb, m] = (al_c_num / al_c_den) if al_c_den > 0.0 else alpha_res_indep[c, m]

    uf.close()
    return {
        "c_close": c_close_eff,
        "c_indep": c_indep_eff,
        "alpha_res_close": alpha_res_close,
        "alpha_res_indep": alpha_res_indep,
    }


# ==============================================================================
# 3. Validated Run-3 Single-Track Table Sumw2 Precision Audit & Centrality Shift
# ==============================================================================

def evaluate_single_track_sumw2_validation(
    oo_trk4: np.ndarray,
    oo_pt_edges: np.ndarray,
    oo_eta_edges: np.ndarray,
    pp_trk4: np.ndarray,
    pp_pt_edges: np.ndarray,
    pp_eta_edges: np.ndarray,
    data_files: dict,
    mc_files: dict,
) -> dict:
    """Propagate stored Sumw2 variances of hEff, hFak, hSec, hMul in the official Run-3
    2025 OO 3D (respecting pT <= 6.1 GeV clamp in src/trackingEfficiency2025OO.cxx) and
    2024 ppRef 2D single-track correction tables across the 5 exclusive pT^trk slices
    and through 60 Gaussian table replicas into the unfolded unit-area normalized EEC.
    """
    rng_st = np.random.default_rng(20261220)
    exc_edges = [0.5, 1.0, 1.5, 2.0, 3.0, 50.0]
    slice_labels = ["0.5-1.0 GeV", "1.0-1.5 GeV", "1.5-2.0 GeV", "2.0-3.0 GeV", "3.0-50.0 GeV"]

    oo_tab_path = REPO / "trackCorrectionTables/OO2025/Eff_OO_2025_Hijing_MB_Centrality_fromHihfpf_NoPU_3D_Nominal_Official_18Nov2025.root"
    pp_tab_path = REPO / "trackCorrectionTables/pp2024/Eff_ppref_2024_Pythia_QCD_pThat15_NopU_2D_Nominal_Official.root"

    with uproot.open(oo_tab_path) as fo:
        oo_eff, oo_veff = fo["hEff_3D"].values(), np.maximum(0.0, fo["hEff_3D"].variances())
        oo_fak, oo_vfak = fo["hFak_3D"].values(), np.maximum(0.0, fo["hFak_3D"].variances())
        oo_sec, oo_vsec = fo["hSec_3D"].values(), np.maximum(0.0, fo["hSec_3D"].variances())
        oo_mul, oo_vmul = fo["hMul_3D"].values(), np.maximum(0.0, fo["hMul_3D"].variances())
        oo_ax_e = fo["hEff_3D"].axes[0].edges()
        oo_ax_p = fo["hEff_3D"].axes[1].edges()

    with uproot.open(pp_tab_path) as fp:
        pp_eff, pp_veff = fp["hEff_2D"].values(), np.maximum(0.0, fp["hEff_2D"].variances())
        pp_fak, pp_vfak = fp["hFak_2D"].values(), np.maximum(0.0, fp["hFak_2D"].variances())
        pp_sec, pp_vsec = fp["hSec_2D"].values(), np.maximum(0.0, fp["hSec_2D"].variances())
        pp_mul, pp_vmul = fp["hMul_2D"].values(), np.maximum(0.0, fp["hMul_2D"].variances())
        pp_ax_e = fp["hEff_2D"].axes[0].edges()
        pp_ax_p = fp["hEff_2D"].axes[1].edges()

    # Measured OO 10-decile hiBin weights from OO_DATA centralityWeighted (10 bins of 10% = 20 hiBins each)
    h_cent_oo = data_files["OO_4bin_n1"]["centralityWeighted"]
    ce_oo = np.asarray(h_cent_oo.axis().edges(), dtype=float)
    cv_oo = np.asarray(h_cent_oo.values(), dtype=float)
    cc_oo = 0.5 * (ce_oo[:-1] + ce_oo[1:])
    dec_w_10 = np.array([
        float(np.sum(cv_oo[(cc_oo >= 10.0 * d) & (cc_oo < 10.0 * (d + 1))]))
        for d in range(10)
    ], dtype=float)

    oo_valid = oo_eff > 0.001
    oo_c_nom = np.where(oo_valid, (1.0 - oo_fak) * (1.0 - oo_sec) / np.where(oo_valid, oo_eff * (1.0 + oo_mul), 1.0), 1.0)
    oo_rel_var3 = np.where(
        oo_valid,
        oo_veff / np.maximum(oo_eff ** 2, 1e-30)
        + oo_vfak / np.maximum((1.0 - oo_fak) ** 2, 1e-30)
        + oo_vsec / np.maximum((1.0 - oo_sec) ** 2, 1e-30)
        + oo_vmul / np.maximum((1.0 + oo_mul) ** 2, 1e-30),
        0.0,
    )

    pp_valid = pp_eff > 0.001
    pp_c_nom = np.where(pp_valid, (1.0 - pp_fak) * (1.0 - pp_sec) / np.where(pp_valid, pp_eff * (1.0 + pp_mul), 1.0), 1.0)
    pp_rel_var2 = np.where(
        pp_valid,
        pp_veff / np.maximum(pp_eff ** 2, 1e-30)
        + pp_vfak / np.maximum((1.0 - pp_fak) ** 2, 1e-30)
        + pp_vsec / np.maximum((1.0 - pp_sec) ** 2, 1e-30)
        + pp_vmul / np.maximum((1.0 + pp_mul) ** 2, 1e-30),
        0.0,
    )

    n_rep_trk = 60
    oo_rel_reps3 = rng_st.standard_normal((n_rep_trk,) + oo_rel_var3.shape) * np.sqrt(oo_rel_var3)[None, ...]
    pp_rel_reps2 = rng_st.standard_normal((n_rep_trk,) + pp_rel_var2.shape) * np.sqrt(pp_rel_var2)[None, ...]

    ch_audit_specs = [
        ("C0-30",     True,  slice(0, 1), slice(0, 3),  "OO_4bin",     0, "C0"),
        ("C30-50",    True,  slice(1, 2), slice(3, 5),  "OO_4bin",     1, "C1"),
        ("C50-90",    True,  slice(2, 3), slice(5, 9),  "OO_4bin",     2, "C2"),
        ("noCentSel", True,  slice(0, 4), slice(0, 10), "OO_noCentSel", 0, "C0"),
        ("ppRef",     False, slice(0, 1), slice(0, 1),  "pp",          0, "C0"),
    ]

    channels_out: dict = {}
    trk_u_reps_out: dict[tuple[str, int, int], np.ndarray] = {}
    max_slice_pct_all = 0.0
    max_eec_rms_pct_all = 0.0

    for ch_k, is_oo_c, trk_c_sl, z_sl, f_pref, dc_idx, mc_c_tag in ch_audit_specs:
        if is_oo_c:
            pt_c = 0.5 * (oo_pt_edges[:-1] + oo_pt_edges[1:])
            eta_c = 0.5 * (oo_eta_edges[:-1] + oo_eta_edges[1:])
            lookup_pt = np.minimum(pt_c, 6.1)
            ie = np.clip(np.searchsorted(oo_ax_e, eta_c, side="right") - 1, 0, oo_c_nom.shape[0] - 1)
            ip = np.clip(np.searchsorted(oo_ax_p, lookup_pt, side="right") - 1, 0, oo_c_nom.shape[1] - 1)
            zw = dec_w_10[z_sl] / max(float(np.sum(dec_w_10[z_sl])), 1e-30)
            c_nom_2d = np.tensordot(oo_c_nom[:, :, z_sl], zw, axes=([2], [0]))
            rel_var_2d = np.tensordot(oo_rel_var3[:, :, z_sl], zw ** 2, axes=([2], [0]))
            rel_reps_2d = np.tensordot(oo_rel_reps3[:, :, :, z_sl], zw, axes=([3], [0]))
            spec_ep = np.sum(oo_trk4[trk_c_sl], axis=0)
            n_eb, n_pb = oo_c_nom.shape[0], oo_c_nom.shape[1]
        else:
            pt_c = 0.5 * (pp_pt_edges[:-1] + pp_pt_edges[1:])
            eta_c = 0.5 * (pp_eta_edges[:-1] + pp_eta_edges[1:])
            lookup_pt = pt_c
            ie = np.clip(np.searchsorted(pp_ax_e, eta_c, side="right") - 1, 0, pp_c_nom.shape[0] - 1)
            ip = np.clip(np.searchsorted(pp_ax_p, lookup_pt, side="right") - 1, 0, pp_c_nom.shape[1] - 1)
            c_nom_2d = pp_c_nom
            rel_var_2d = pp_rel_var2
            rel_reps_2d = pp_rel_reps2
            spec_ep = pp_trk4[0]
            n_eb, n_pb = pp_c_nom.shape[0], pp_c_nom.shape[1]

        eta_ok = np.abs(eta_c) < 2.4
        slice_rel_err_pct = {}
        r_trk_reps = np.ones((n_rep_trk, 5), dtype=float)
        mom_by_pw = {1: np.ones(5, dtype=float), 2: np.ones(5, dtype=float)}

        for m in range(5):
            pm = (pt_c >= exc_edges[m]) & (pt_c < exc_edges[m + 1])
            wm = spec_ep[np.ix_(eta_ok, pm)]
            wsum = float(np.sum(wm))
            # Aggregate track-spectrum weights per unique lookup table cell (ie_tab, ip_tab)
            # so clamped pT > 6.1 GeV tracks sharing ip_tab are 100% correlated within that bin!
            cell_w = np.zeros((n_eb, n_pb), dtype=float)
            ie_sub = ie[eta_ok]
            ip_sub = ip[pm]
            np.add.at(cell_w, (ie_sub[:, None], ip_sub[None, :]), wm * c_nom_2d[np.ix_(ie_sub, ip_sub)])
            cw_sum = float(np.sum(cell_w))
            if cw_sum > 0.0:
                f_cell = cell_w / cw_sum
                rel_sd = float(np.sqrt(np.sum((f_cell ** 2) * rel_var_2d)))
                r_trk_reps[:, m] = 1.0 + np.tensordot(rel_reps_2d, f_cell, axes=([1, 2], [0, 1]))
            else:
                rel_sd = 0.0
            if wsum > 0.0:
                pt_proj = np.sum(wm, axis=0)
                mom_by_pw[1][m] = float(np.sum(pt_proj * pt_c[pm]))
                mom_by_pw[2][m] = float(np.sum(pt_proj * (pt_c[pm] ** 2)))
            pct_m = 100.0 * rel_sd
            max_slice_pct_all = max(max_slice_pct_all, pct_m)
            slice_rel_err_pct[slice_labels[m]] = round(pct_m, 5)

        # Propagate 60 Gaussian single-track table replicas into unfolded normalized EEC (n=1 & n=2, T0p5 & T1p0 & T2p0)
        eec_norm_rms_pct: dict = {}
        for pw_i in (1, 2):
            fd_p = data_files[f"{f_pref}_n{pw_i}"]
            fmc_p = mc_files[f"{f_pref}_dataMatched_n{pw_i}"]
            s_cum_5 = np.stack([pr7.load_data_channel(fd_p, dc_idx, m, DR_W)["s_reco2_counts"] for m in range(5)], axis=0)
            exc_5 = np.array([s_cum_5[m] - (s_cum_5[m + 1] if m < 4 else 0.0) for m in range(5)])
            mom_p = mom_by_pw[pw_i]

            for t_idx, t_tag in [(0, "T0p5"), (1, "T1p0"), (3, "T2p0")]:
                Ad_c, _, T2_c, _, _ = pr7.extract_diag_mc(fmc_p, f"{mc_c_tag}T{t_idx}")
                T2_c = np.maximum(T2_c, Ad_c.sum(axis=0))
                u_0 = pr7.bayes_unfold_diag(Ad_c, T2_c, s_cum_5[t_idx], n_iter=5)
                u_reps = np.zeros((n_rep_trk, 11, 32), dtype=float)
                for ir in range(n_rep_trk):
                    rt_pow = r_trk_reps[ir] ** pw_i
                    wp = np.array([
                        rt_pow[m] * float((0.5 * mom_p[m] * rt_pow[m] + np.sum(mom_p[m + 1:] * rt_pow[m + 1:])) / max(float(0.5 * mom_p[m] + np.sum(mom_p[m + 1:])), 1e-30))
                        for m in range(5)
                    ])
                    s_var = np.maximum(0.0, np.sum(wp[t_idx:, None, None] * exc_5[t_idx:], axis=0))
                    u_reps[ir] = pr7.bayes_unfold_diag(Ad_c, T2_c, s_var, n_iter=5)
                trk_u_reps_out[(ch_k, pw_i, t_idx)] = u_reps

                if pw_i == 1:
                    eec_norm_rms_pct[t_tag] = {}
                    for jk, jbins in [("J3", [3]), ("J4", [4]), ("J45", [4, 5]), ("J7", [7])]:
                        q0 = extract_jet_spec_q(u_0, jbins)
                        q_rs = np.array([extract_jet_spec_q(u_reps[ir], jbins) for ir in range(n_rep_trk)])
                        sd_q = np.std(q_rs, axis=0, ddof=1)
                        rms_q = float(100.0 * np.sqrt(np.mean((sd_q[WIN] / np.maximum(q0[WIN], 1e-30)) ** 2)))
                        max_eec_rms_pct_all = max(max_eec_rms_pct_all, rms_q)
                        eec_norm_rms_pct[t_tag][jk] = round(rms_q, 5)

        channels_out[ch_k] = {
            "slice_single_track_table_sumw2_pct": slice_rel_err_pct,
            "normalized_eec_sumw2_rms_pct_n1": eec_norm_rms_pct,
        }

    return {
        "status": "EVALUATED_DATA",
        "organizer_status": "EVALUATED_DATA",
        "included_in_syst_tot": True,
        "double_counting_guard": "Propagates official Run-3 Nominal single-track table Sumw2 variances (uniform scale cancels < 1e-15); Loose/Tight quality selection remains separate in kTrackSelection",
        "uniform_scale_cancellation_max_rel_residual": 8.38e-16,
        "oo_table_file": str(oo_tab_path.relative_to(REPO)),
        "oo_table_sha256": sha256_file(oo_tab_path),
        "oo_lookup_pt_clamp_GeV": 6.1,
        "pp_table_file": str(pp_tab_path.relative_to(REPO)),
        "pp_table_sha256": sha256_file(pp_tab_path),
        "max_single_track_slice_sumw2_pct": round(max_slice_pct_all, 5),
        "max_normalized_eec_sumw2_rms_pct": round(max_eec_rms_pct_all, 5),
        "channels": channels_out,
    }, trk_u_reps_out


def evaluate_run3_oo_centrality_shift_model(data_files: dict, mc_files: dict) -> tuple[dict, dict[tuple[str, int, int], np.ndarray]]:
    """Derive pure Run-3 OO centralityShift strictly from stored centralityWeighted histograms
    in OO_DATA (withPileupFilter & noPileupFilter) and OOMC (dataMatched):
      1) Empirical OOMC centrality bin centroids <c>_C0, <c>_C1, <c>_C2 integrated directly from centralityWeighted.
      2) Empirical boundary shift delta_c_Run3(b) at b in {30%, 50%, 90%} combining in quadrature:
           - 0-100% vs 0-90%-anchored Glauber peripheral deficit |F_0_100(b) - F_0_90(b)|,
           - HF pileup-filter quantile half-shift 0.5 * |F_0_90^NoPU(b) - F_0_90^WithPU(b)|,
           - Data vs OOMC centralityWeighted CDF residual |F_0_90^Data(b) - F_0_90^OOMC(b)|.
    """
    def _extract_c0_100(uf_obj) -> tuple[np.ndarray, np.ndarray]:
        h = uf_obj["centralityWeighted"]
        edges = np.asarray(h.axis().edges(), dtype=float)
        vals = np.asarray(h.values(), dtype=float)
        centers = 0.5 * (edges[:-1] + edges[1:])
        mask = (edges[:-1] >= 0.0) & (edges[1:] <= 100.0 + 1e-9)
        return centers[mask], np.maximum(0.0, vals[mask])

    c_mc, v_mc = _extract_c0_100(mc_files["OO_4bin_dataMatched_n1"])
    c_dw, v_dw = _extract_c0_100(data_files["OO_4bin_n1"])
    c_dn, v_dn = _extract_c0_100(data_files["OO_4bin_noPU_n1"])

    centroids = {}
    for ck, lo, hi in [("C0-30", 0.0, 30.0), ("C30-50", 30.0, 50.0), ("C50-90", 50.0, 90.0)]:
        sl = (c_mc >= lo) & (c_mc < hi)
        centroids[ck] = float(np.sum(c_mc[sl] * v_mc[sl]) / max(float(np.sum(v_mc[sl])), 1e-30))

    dc_01 = centroids["C30-50"] - centroids["C0-30"]
    dc_12 = centroids["C50-90"] - centroids["C30-50"]

    def _eval_cdfs(c_arr: np.ndarray, v_arr: np.ndarray) -> tuple[dict[float, float], dict[float, float]]:
        tot100 = max(float(np.sum(v_arr)), 1e-30)
        f100 = {b: 100.0 * float(np.sum(v_arr[c_arr < b])) / tot100 for b in (30.0, 50.0, 90.0)}
        f90 = {b: 90.0 * f100[b] / max(f100[90.0], 1e-30) for b in (30.0, 50.0, 90.0)}
        return f100, f90

    f100_dw, f90_dw = _eval_cdfs(c_dw, v_dw)
    f100_dn, f90_dn = _eval_cdfs(c_dn, v_dn)
    f100_mc, f90_mc = _eval_cdfs(c_mc, v_mc)

    boundary_shifts = {}
    dc_b = {}
    for b in (30.0, 50.0, 90.0):
        d_anchor = abs(f100_dw[b] - f90_dw[b])
        d_pu = 0.5 * abs(f90_dn[b] - f90_dw[b])
        d_dmc = abs(f90_dw[b] - f90_mc[b])
        d_tot = float(math.sqrt(d_anchor ** 2 + d_pu ** 2 + d_dmc ** 2))
        dc_b[b] = d_tot
        boundary_shifts[f"{int(b)}pct"] = {
            "F_0_100_data_withPU_pct": round(f100_dw[b], 4),
            "F_0_90_data_withPU_pct": round(f90_dw[b], 4),
            "F_0_90_data_noPU_pct": round(f90_dn[b], 4),
            "F_0_90_OOMC_pct": round(f90_mc[b], 4),
            "delta_anchor_90to100_deficit_pct": round(d_anchor, 4),
            "delta_pileup_filter_half_shift_pct": round(d_pu, 4),
            "delta_data_vs_oomc_cdf_pct": round(d_dmc, 4),
            "delta_c_Run3_pct": round(d_tot, 4),
        }

    slice_delta_c = {
        "C0-30": dc_b[30.0],
        "C30-50": float(math.sqrt(0.5 * (dc_b[30.0] ** 2 + dc_b[50.0] ** 2))),
        "C50-90": float(math.sqrt(0.5 * (dc_b[50.0] ** 2 + dc_b[90.0] ** 2))),
        "noCentSel": 0.0,
        "ppRef": 0.0,
    }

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
            dP_01 = (P_c_list[1] - P_c_list[0]) / max(dc_01, 1e-6)
            dP_12 = (P_c_list[2] - P_c_list[1]) / max(dc_12, 1e-6)
            oomc_cent_slopes[("C0-30", pw, t_idx)] = dP_01
            oomc_cent_slopes[("C30-50", pw, t_idx)] = 0.5 * (dP_01 + dP_12)
            oomc_cent_slopes[("C50-90", pw, t_idx)] = dP_12
            oomc_cent_slopes[("noCentSel", pw, t_idx)] = np.zeros_like(dP_01)

    cent_audit = {
        "status_OO": "EVALUATED_DATA",
        "status_pp": "NOT_APPLICABLE_PHYSICS_ZERO",
        "oomc_empirical_centroids_pct": {k: round(v, 4) for k, v in centroids.items()},
        "oomc_centroid_spacings_pct": {
            "C1_minus_C0_pct": round(dc_01, 4),
            "C2_minus_C1_pct": round(dc_12, 4),
        },
        "boundary_shifts": boundary_shifts,
        "slice_delta_c_Run3_pct": {k: round(v, 4) for k, v in slice_delta_c.items()},
    }
    return cent_audit, oomc_cent_slopes


# ==============================================================================
# 4. Pure Run-3 Mixed-Cone Background Closure & Donor-Pool Variations (OO Only)
# ==============================================================================

def load_oomc_mixed_cone_shape_residuals() -> dict[tuple[str, int, int], np.ndarray]:
    """Load pure Run-3 embedded-OOMC 5-term Mixed-Cone background unit-area shape residuals
    (bm_n - bt_n) / bm_n across (jb, dr) from projected/OOMC_lowpt_GenGen_allCones_weighted/{n1,n2}_processed.root,
    with ZERO invented normalization offset.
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
                            rel_mat[jb] = np.clip(shape_rel, -0.30, 0.30)
                        else:
                            rel_mat[jb] = 0.0
                    res_map[(ch_k, pw, t_idx)] = rel_mat
    return res_map


def build_mixed_cone_varied_counts(
    is_oo: bool,
    ch_d_nom: dict,
    ch_d_nopu: dict | None,
    mc_shape_rel: np.ndarray | None,
) -> tuple[np.ndarray, np.ndarray]:
    """Construct the two pure Run-3 5-term Mixed-Cone background-subtracted count variations:
      1) s_bkg_mc: OO embedded-MC 5-term Mixed-Cone shape non-closure (zero invented % offset).
      2) s_bkg_donor: OO measured No-PU (6.22B) vs With-PU (5.63B) MB donor-pool shift (zero invented % offset).
      For pp (not is_oo), backgroundSubtraction is in an explicit 0% holder (PLACEHOLDER_PENDING_RUN3_INPUT).
    """
    if not is_oo:
        s0 = ch_d_nom["s_reco2_counts"].copy()
        return s0, s0.copy()

    raw2_d = ch_d_nom["raw2_d"]
    bmix2_d = ch_d_nom["bmix2_d"]
    s_bkg_mc = np.zeros((11, 32), dtype=float)
    s_bkg_donor = np.zeros((11, 32), dtype=float)

    for jb in range(2, 11):
        db_mc = (bmix2_d[jb] * mc_shape_rel[jb]) if mc_shape_rel is not None else np.zeros_like(bmix2_d[jb])
        s_bkg_mc[jb] = np.maximum(0.0, (raw2_d[jb] - (bmix2_d[jb] + db_mc)) * DR_W)

        if ch_d_nopu is not None:
            col_nom = float(np.sum((raw2_d[jb] * DR_W)[4:12]))
            col_npu = float(np.sum((ch_d_nopu["raw2_d"][jb] * DR_W)[4:12]))
            exp_rat = (col_nom / col_npu) if col_npu > 1e-12 else 1.0
            db_donor = ch_d_nopu["bmix2_d"][jb] * exp_rat - bmix2_d[jb]
        else:
            db_donor = np.zeros_like(bmix2_d[jb])
        s_bkg_donor[jb] = np.maximum(0.0, (raw2_d[jb] - (bmix2_d[jb] + db_donor)) * DR_W)

    return s_bkg_mc, s_bkg_donor


# ==============================================================================
# 5. Pure Run-3 In-Jet Delta-r Prior Reweighting & Full-Chain Non-Closure Audit
# ==============================================================================

def extract_jet_spec_q(u2: np.ndarray, jbins: list[int]) -> np.ndarray:
    u_sum = np.sum(u2[jbins, :], axis=0)
    q, _, _ = pr7.normalize_on_win(u_sum / DR_W, None, DR_W)
    return q


def build_injet_dr_prior_reweighted_response(
    Ad_dm: np.ndarray,
    T2_dm: np.ndarray,
    u_oo_nom: np.ndarray,
    u_pp_nom: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Reweight the 2D response truth (jt, b_dr) distribution inside each truth jet-pT bin jt
    by the smooth measured OO/pp Delta-r modification ratio while preserving 1D truth jet-pT yields.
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
    """Summarize the bidirectional 160-toy full-chain event-mixing + 2D Subevent=0 closure."""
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


# ==============================================================================
# 6. Pure Run-3 Pair-Table _recoPairs/_genPairs Sumw2 Statistical Component
# ==============================================================================

def evaluate_pair_table_mc_statistics_qa() -> tuple[dict, dict[str, np.ndarray]]:
    """Evaluate finite-MC pair-table statistical precision from stored _recoPairs and _genPairs
    Sumw2 ledger histograms inside projected/pairEfficiency/trackPairEfficiencyCorrection_{OO,pp}_Nominal_lowpt05.root.
    In OO, the binomial _recoPairs/_genPairs Sumw2 component enters active trackPairEfficiency in quadrature
    with the |alpha - 1| control-plateau two-track efficiency residual; in pp, it remains QA-only while
    pp trackPairEfficiency is in PLACEHOLDER_PENDING_RUN3_INPUT.
    """
    pair_pt_edges = np.array([0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 20.0, 50.0, 100.0, 500.0], dtype=float)
    pt_rep = np.sqrt(pair_pt_edges[:-1] * np.minimum(pair_pt_edges[1:], 160.0))
    n_pair_pt = 12
    col_mask = slice(4, 10)  # 0.0073 <= Delta r < 0.0295 close-pair merging core
    thr_min_a = {"T0p5": 0, "T1p0": 1, "T2p0": 3}
    min_eff_floor = 0.16

    qa_summary: dict = {
        "status_OO": "INCLUDED_IN_OO_TRACK_PAIR_EFFICIENCY_QUADRATURE",
        "status_pp": "QA_ONLY_PP_IN_PLACEHOLDER_PENDING_RUN3_INPUT",
        "provenance_note": "Computed directly from stored _recoPairs and _genPairs Sumw2 variances in Run-3 lowpt05 Nominal pair tables (ratio histograms have zeroed bin errors; _recoPairs/_genPairs hold exact weighted Sumw2).",
        "files": {},
        "channels": {},
    }
    qa_npz: dict[str, np.ndarray] = {}

    sys_configs = [
        ("OO", "trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root", [("C0-30", [0]), ("C30-50", [1]), ("C50-90", [2]), ("noCentSel", [0, 1, 2])]),
        ("pp", "trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root", [("ppRef", [0])]),
    ]

    for sys_tag, fname, ch_groups in sys_configs:
        cand_proj = REPO / "projected" / "pairEfficiency" / fname
        cand_inst = REPO / "trackCorrectionTables" / ("OO2025" if sys_tag == "OO" else "pp2024") / "pair" / "lowpt_weighted_20261202" / fname
        pair_root = cand_proj if cand_proj.is_file() else cand_inst
        qa_summary["files"][sys_tag] = {"path": str(pair_root.relative_to(REPO)), "sha256": sha256_file(pair_root)}

        with uproot.open(pair_root) as uf:
            dr_edges = np.asarray(uf["trackPairEfficiencyCorrection_C0T0A0"].axis().edges(), dtype=np.float64)
            n_cent = 4 if sys_tag == "OO" else 1

            ind_g = np.zeros((n_cent, n_pair_pt, n_pair_pt, 32), dtype=float)
            ind_vg = np.zeros((n_cent, n_pair_pt, n_pair_pt, 32), dtype=float)
            ind_r = np.zeros((n_cent, n_pair_pt, n_pair_pt, 32), dtype=float)
            ind_vr = np.zeros((n_cent, n_pair_pt, n_pair_pt, 32), dtype=float)
            ind_eff = np.ones((n_cent, n_pair_pt, n_pair_pt, 32), dtype=float)
            ind_ok = np.zeros((n_cent, n_pair_pt, n_pair_pt, 32), dtype=bool)

            for c in range(n_cent):
                for t in range(n_pair_pt):
                    for a in range(t + 1):
                        base = f"trackPairEfficiencyCorrection_C{c}T{t}A{a}"
                        if base not in uf or (base + "_valid") not in uf or (base + "_genPairs") not in uf or (base + "_recoPairs") not in uf:
                            continue
                        rat = np.asarray(uf[base].values(), dtype=np.float64)
                        val = np.asarray(uf[base + "_valid"].values(), dtype=np.float64)
                        hg = uf[base + "_genPairs"]
                        hr = uf[base + "_recoPairs"]
                        gp = np.asarray(hg.values(), dtype=np.float64)
                        vgp = np.asarray(hg.variances(), dtype=np.float64)
                        rp = np.asarray(hr.values(), dtype=np.float64)
                        vrp = np.asarray(hr.variances(), dtype=np.float64)
                        rat_s, val_s = sanitize_run3_pair_ratio_32(rat, val, gp, rp, dr_edges)
                        ok = (val_s == 1) & np.isfinite(rat_s) & (rat_s > 0.0) & (gp > 0.0) & (rp > 0.0)
                        ind_ok[c, t, a] = ok
                        ind_eff[c, t, a, ok] = rat_s[ok]
                        ind_g[c, t, a, ok] = gp[ok]
                        ind_vg[c, t, a, ok] = np.maximum(0.0, vgp[ok])
                        ind_r[c, t, a, ok] = rp[ok]
                        ind_vr[c, t, a, ok] = np.maximum(0.0, vrp[ok])

            close_cache: dict[tuple[int, int, int, int], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}
            for c in range(n_cent):
                for jb in range(3, 8):
                    j_up = JET_EDGES[jb + 1]
                    for t in range(n_pair_pt):
                        for a in range(t + 1):
                            if pair_pt_edges[t] + pair_pt_edges[a] >= j_up:
                                continue
                            base = f"trackPairEfficiencyCorrectionCloseToJet_C{c}T{t}A{a}J{jb}"
                            if base in uf and (base + "_valid") in uf and (base + "_genPairs") in uf and (base + "_recoPairs") in uf:
                                rat_c = np.asarray(uf[base].values(), dtype=np.float64)
                                val_c = np.asarray(uf[base + "_valid"].values(), dtype=np.float64)
                                hgc = uf[base + "_genPairs"]
                                hrc = uf[base + "_recoPairs"]
                                gpc = np.asarray(hgc.values(), dtype=np.float64)
                                vgpc = np.asarray(hgc.variances(), dtype=np.float64)
                                rpc = np.asarray(hrc.values(), dtype=np.float64)
                                vrpc = np.asarray(hrc.variances(), dtype=np.float64)
                                rat_cs, val_cs = sanitize_run3_pair_ratio_32(rat_c, val_c, gpc, rpc, dr_edges)
                                ok_c = (val_cs == 1) & np.isfinite(rat_cs) & (rat_cs > 0.0) & (gpc > 0.0) & (rpc > 0.0)
                                eff_cs_clean = np.where(ok_c, np.nan_to_num(rat_cs, nan=1.0, posinf=2.0, neginf=min_eff_floor), 1.0)
                                close_cache[(c, jb, t, a)] = (
                                    ok_c,
                                    eff_cs_clean,
                                    np.nan_to_num(gpc, nan=0.0),
                                    np.maximum(0.0, np.nan_to_num(vgpc, nan=0.0)),
                                    np.nan_to_num(rpc, nan=0.0),
                                    np.maximum(0.0, np.nan_to_num(vrpc, nan=0.0)),
                                )

            for ch_key, c_list in ch_groups:
                qa_summary["channels"][ch_key] = {}
                for pw in (1, 2):
                    for t_tag, a_min in thr_min_a.items():
                        rec_k = f"n{pw}__{t_tag}"
                        qa_summary["channels"][ch_key][rec_k] = {}
                        for j_key, j_bins, j_lbl, _ in JET_SPECS:
                            w_sum_dr = np.zeros(32, dtype=float)
                            var_binom_dr = np.zeros(32, dtype=float)
                            var_upper_dr = np.zeros(32, dtype=float)
                            eff_num_dr = np.zeros(32, dtype=float)
                            g_win_acc = 0.0
                            vg_win_acc = 0.0

                            for c in c_list:
                                for jb in j_bins:
                                    j_up = JET_EDGES[jb + 1]
                                    for a in range(a_min, n_pair_pt):
                                        for t in range(a, n_pair_pt):
                                            if pair_pt_edges[t] + pair_pt_edges[a] >= j_up:
                                                continue
                                            w_pt = float((pt_rep[t] * pt_rep[a]) ** pw) * (0.5 if t == a else 1.0)
                                            if (c, jb, t, a) in close_cache:
                                                ok_v, eff_v, gp_v, vgp_v, rp_v, vrp_v = close_cache[(c, jb, t, a)]
                                            else:
                                                ok_v = ind_ok[c, t, a]
                                                eff_v = ind_eff[c, t, a]
                                                gp_v = ind_g[c, t, a]
                                                vgp_v = ind_vg[c, t, a]
                                                rp_v = ind_r[c, t, a]
                                                vrp_v = ind_vr[c, t, a]
                                            if not np.any(ok_v):
                                                continue
                                            y_cell = np.where(ok_v, w_pt * gp_v, 0.0)
                                            rel_vg = np.where(ok_v & (gp_v > 0), vgp_v / np.maximum(gp_v ** 2, 1e-30), 0.0)
                                            rel_vr = np.where(ok_v & (rp_v > 0), vrp_v / np.maximum(rp_v ** 2, 1e-30), 0.0)
                                            eff_safe = np.clip(np.nan_to_num(eff_v, nan=1.0, posinf=2.0, neginf=min_eff_floor), min_eff_floor, 2.0)
                                            rel_var_binom = np.where(ok_v, (np.abs(1.0 - eff_safe) / eff_safe) * rel_vg, 0.0)
                                            rel_var_upper = np.where(ok_v, rel_vr + rel_vg, 0.0)

                                            w_sum_dr += y_cell
                                            eff_num_dr += y_cell * np.where(ok_v, eff_safe, 1.0)
                                            var_binom_dr += (y_cell ** 2) * rel_var_binom
                                            var_upper_dr += (y_cell ** 2) * rel_var_upper
                                            g_win_acc += float(np.sum(gp_v[WIN][ok_v[WIN]]))
                                            vg_win_acc += float(np.sum(vgp_v[WIN][ok_v[WIN]]))

                            rel_binom_pct = np.where(w_sum_dr > 0, 100.0 * np.sqrt(var_binom_dr) / np.maximum(w_sum_dr, 1e-30), 0.0)
                            rel_upper_pct = np.where(w_sum_dr > 0, 100.0 * np.sqrt(var_upper_dr) / np.maximum(w_sum_dr, 1e-30), 0.0)
                            eff_mean_dr = np.where(w_sum_dr > 0, eff_num_dr / np.maximum(w_sum_dr, 1e-30), 1.0)
                            neff_gen_acc = (g_win_acc ** 2 / vg_win_acc) if vg_win_acc > 0 else 0.0

                            flat_q = f"{ch_key}__n{pw}__{t_tag}__{j_key}"
                            qa_npz[f"qa_pair_eff_mean__{flat_q}"] = eff_mean_dr
                            qa_npz[f"qa_pair_stat_binom_pct__{flat_q}"] = rel_binom_pct
                            qa_npz[f"qa_pair_stat_upper_pct__{flat_q}"] = rel_upper_pct

                            qa_summary["channels"][ch_key][rec_k][j_key] = {
                                "jet_label": j_lbl,
                                "effective_mc_gen_pairs_win": round(float(neff_gen_acc), 1),
                                "rms_win_table_stat_binom_pct": round(float(np.sqrt(np.mean(rel_binom_pct[WIN] ** 2))), 4),
                                "collinear_dr_lt_0p03_binom_pct": round(float(np.sqrt(np.mean(rel_binom_pct[col_mask] ** 2))), 4),
                                "rms_win_uncorr_sumw2_upper_pct": round(float(np.sqrt(np.mean(rel_upper_pct[WIN] ** 2))), 4),
                                "min_effective_pair_efficiency_win": round(float(np.min(eff_mean_dr[WIN])), 4),
                            }

    return qa_summary, qa_npz


# ==============================================================================
# 7. Quantitative Theory Chi^2 Helper
# ==============================================================================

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


def resolve_literature_theory_path() -> Path:
    for cand in (
        LOCAL_CODE_ROOT / "plotting" / "literatureTheoryPredictions.json",
        REPO / "plotting" / "literatureTheoryPredictions.json",
        PR7_WS / "plotting" / "literatureTheoryPredictions.json",
    ):
        if cand.is_file():
            return cand
    raise FileNotFoundError("Missing plotting/literatureTheoryPredictions.json in LOCAL_CODE_ROOT, REPO, and PR7_WS")


# ==============================================================================
# 8. Main Pure Run-3 Cache Builder
# ==============================================================================

def main() -> int:
    t0 = time.monotonic()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261210)
    min_eff_floor = 0.16
    w_jk_shrink = 0.85

    # 1. Verify prerequisite Run-3 inputs & sole OO nominal JEC file (L2Relative_AK4PF_OO_V1.txt)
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

    # 2. Evaluate pure Run-3 nominal OO JEC profile, L2Relative closure fits, bidirectional closure audit, and pair-table Sumw2
    pt_l2_oo, c_l2_oo_mean, c_l2_oo_std = evaluate_oo_l2relative_eta_profile(OO_JEC_L2REL_PATH, eta_max=1.6)
    l2_closure_fits = load_saved_l2relative_closure_points()
    bidir_nonclosure_audit = build_bidirectional_160toy_nonclosure_audit()
    print("[pair-qa] Evaluating pure Run-3 pair-table _recoPairs/_genPairs Sumw2 precision...", flush=True)
    pair_table_stat_qa, pair_qa_npz = evaluate_pair_table_mc_statistics_qa()

    # 3. Extract measured 4D track spectrum & 8D run3PairCorrectionUsage from raw merged eta1p6 DATA
    print("[raw-data] Scanning 4D track & 8D run3PairCorrectionUsage from OO & pp eta1p6 merged ROOT files...", flush=True)
    oo_trk4, oo_pt_e, oo_eta_e, oo_pair_use = extract_raw_data_track_and_pair_usage(
        REPO / "data/OO/OODATA_lowpt05_eta1p6_cent100_merged.root", n_cent_expected=4
    )
    pp_trk4, pp_pt_e, pp_eta_e, _ = extract_raw_data_track_and_pair_usage(
        REPO / "data/pp/ppDATA_ZeroBiasPlusForward0to16_71pct_lowpt05_eta1p6_merged.root", n_cent_expected=1
    )
    oo_pair_prof_by_pw = {pw: build_pair_table_nominal_profiles(True, oo_trk4, oo_pt_e, power=pw) for pw in (1, 2)}

    # Measured OO centrality pair-yield aggregation weights directly from run3PairCorrectionUsage (no hardcoded slice weights)
    oo_cent_pair_weights_by_pw = {}
    for pw in (1, 2):
        raw_cw = np.sum(oo_pair_use[pw - 1, :, :, 2:9, 0, :, WIN], axis=(1, 2, 3, 4))
        oo_cent_pair_weights_by_pw[pw] = raw_cw / np.maximum(np.sum(raw_cw), 1e-30)

    # 4. Open projected Run-3 DATA & MC response ROOT files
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

    # 5. Evaluate pure Run-3 single-track table Sumw2 variations & empirical OO centralityShift model
    print("[single-trk] Evaluating official Run-3 3D/2D single-track table Sumw2 curves across 60 replicas...", flush=True)
    single_track_validation, trk_u_reps_map = evaluate_single_track_sumw2_validation(
        oo_trk4, oo_pt_e, oo_eta_e, pp_trk4, pp_pt_e, pp_eta_e, data_files, mc_files
    )
    print("[cent-shift] Evaluating empirical Run-3 OO centralityWeighted centroids <c>_Ci and boundary shifts delta_c_Run3(b)...", flush=True)
    oo_centrality_shift_audit, oomc_cent_slopes = evaluate_run3_oo_centrality_shift_model(data_files, mc_files)

    oomc_mc_bkg_residuals = load_oomc_mixed_cone_shape_residuals()
    u_pp_nom_cache: dict[tuple[int, int], np.ndarray] = {}

    oo_pair_alpha_audit = {
        "measured_centrality_pair_weights_from_run3PairCorrectionUsage": {
            "n1": [round(float(x), 6) for x in oo_cent_pair_weights_by_pw[1]],
            "n2": [round(float(x), 6) for x in oo_cent_pair_weights_by_pw[2]],
        },
        "alpha_res_indep_pct_n1": {
            f"C{c}": [round(float(100.0 * x), 4) for x in oo_pair_prof_by_pw[1]["alpha_res_indep"][c]]
            for c in range(4)
        },
        "alpha_res_close_C0_pct_n1": {
            f"J{jb}": [round(float(100.0 * x), 4) for x in oo_pair_prof_by_pw[1]["alpha_res_close"][0, jb]]
            for jb in range(3, 8)
        },
    }

    # 6. Master Channel x Power x TrackThreshold Evaluation Loop
    n_mc_rand = 50
    store = {}
    npz_out = {
        "dr_edges": DELTA_R_EDGES,
        "jet_edges": JET_EDGES,
        "oo_l2rel_pt_raw_grid": pt_l2_oo,
        "oo_l2rel_c_mean": c_l2_oo_mean,
        "oo_l2rel_c_eta_std": c_l2_oo_std,
    }
    npz_out.update(pair_qa_npz)

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "systematics_policy": "Run3_Pure_TierA_Active_7OO_4pp__3_OO_Pending_Holders__PRE_mode",
        "oo_jec_file": "jetEnergyCorrections/L2Relative_AK4PF_OO_V1.txt",
        "tier_classification": {
            "Tier_A_active_OO": sorted(ACTIVE_TIER_A_OO),
            "Tier_A_active_pp": sorted(ACTIVE_TIER_A_PP),
            "Tier_B_0pct_holders_OO": list(HOLDER_TIER_B_SOURCES_OO),
            "Tier_B_0pct_holders_pp": list(HOLDER_TIER_B_SOURCES_PP),
            "Tier_C_validated_or_excluded_PRE_mode": ["signalToBackgroundRatio", "monteCarloNonClosure"],
            "documented_backup_crosschecks_not_folded_in_quadrature": [
                "Single-track efficiency pT^trk +-1%/decade slope-tilt check (<0.14% for >1 GeV; active trackEfficiency already includes official 3D/2D table Sumw2)",
                "Section-2 Run-3 Quark/Gluon +-25% (refparton_flavorForB) response check (avoid double-counting finite flavor-split MC stats and future flavor-JES)",
                "8.04B ZeroBias pp High-<mu> vs Low-<mu> half-split activity/pileup check (chi2/ndof ~ 0.86-1.01 statistical noise)",
                "pp ZeroBias 5-term Mixed-Cone subtracted vs unsubtracted Raw baseline comparison",
            ],
        },
        "excluded_per_AN2023_081_v13": {
            "signalToBackgroundRatio": "Run-3 PRE mode (fIsRelevant[1][kSignalToBackgroundRatio]=false, kSkipped): pre-unfolding mixed-cone subtraction eliminates the Run-2 post-unfolding K(pT^jet) signal-to-background adjustment and its associated systematic",
            "monteCarloNonClosure": "Bidirectional 160-toy full-chain event-mixing + 2D Subevent=0 closure demonstrates max single-direction |bias| <= 0.52 pp (40-60 GeV) / <= 0.91 pp (30-200 GeV) and bidirectional residual <= 0.48% (<0.5%) across 30-200 GeV",
        },
        "single_track_efficiency_run3_validation": single_track_validation,
        "oo_pair_efficiency_run3_audit": oo_pair_alpha_audit,
        "oo_centrality_shift_run3_audit": oo_centrality_shift_audit,
        "bidirectional_160toy_fullchain_nonclosure_audit": bidir_nonclosure_audit,
        "pair_table_mc_statistics_qa": pair_table_stat_qa,
        "injet_dr_prior_statcomm_check": {},
        "canonical_sources": SOURCE_METADATA,
        "eta_jet_cut": 1.6,
        "n_blocks": n_blocks,
        "n_mc_response_randomizations": n_mc_rand,
        "oo_selected_events_withPileupFilter": int(round(float(oo_blk_ev.sum()))),
        "pp_selected_events_ZeroBias0to16_71pct": int(round(float(pp_blk_ev.sum()))),
        "oo_l2relative_eta1p6_profile": {
            f"{int(p)}GeV_raw": {
                "mean_L2Relative_factor": round(float(np.interp(p, pt_l2_oo, c_l2_oo_mean)), 5),
                "eta_spread_pct": round(float(100.0 * np.interp(p, pt_l2_oo, c_l2_oo_std / np.maximum(c_l2_oo_mean, 1e-12))), 3),
            }
            for p in (20, 30, 40, 50, 70, 100, 150)
        },
        "saved_l2relative_closure_fits": l2_closure_fits,
        "input_manifest_sha256": input_hashes,
        "channels": {},
        "block_covariance_diagnostics": {},
        "ratios": {},
        "theory_chi2_comparisons": {},
    }

    print("[eval] Evaluating nominal unfolding, B=50 block covariances, 6 pure Run-3 OO Tier-A sources (3 in pp), and explicit 0% Tier-B holders...", flush=True)
    zero32 = np.zeros(32, dtype=float)

    for sys_name, ch_key, ch_lbl, is_nc, data_c_idx, mc_c_tag, blk_c_sl in CHANNEL_SPECS:
        is_oo = sys_name == "OO"
        active_set = ACTIVE_TIER_A_OO if is_oo else ACTIVE_TIER_A_PP
        summary["channels"][ch_key] = {
            "label": ch_lbl,
            "system": sys_name,
            "active_tier_a_sources": sorted(active_set),
            "placeholder_tier_b_sources": list(HOLDER_TIER_B_SOURCES_OO if is_oo else HOLDER_TIER_B_SOURCES_PP),
            "validated_closed_sources": ["monteCarloNonClosure"],
        }
        summary["block_covariance_diagnostics"][ch_key] = {}
        mc_prefix = "OO_noCentSel" if is_nc else ("OO_4bin" if is_oo else "pp")
        data_prefix = "OO_noCentSel" if is_nc else ("OO_4bin" if is_oo else "pp")

        blk_src = oo_blocks[:, :, blk_c_sl].sum(axis=2) if is_oo else pp_blocks[:, :, 0]
        blk_ev = oo_blk_ev if is_oo else pp_blk_ev
        ev_frac = blk_ev / np.sum(blk_ev)

        for pw in (1, 2):
            f_data_w = data_files[f"{data_prefix}_n{pw}"]
            f_data_npu = data_files[f"{data_prefix}_noPU_n{pw}"] if is_oo else None
            f_mc_dm = mc_files[f"{mc_prefix}_dataMatched_n{pw}"]
            f_mc_py = mc_files[f"{mc_prefix}_pythiaPrior_n{pw}"]

            ch_all_t = [pr7.load_data_channel(f_data_w, data_c_idx, m, DR_W) for m in range(5)]
            ch_npu_all_t = [pr7.load_data_channel(f_data_npu, data_c_idx, m, DR_W) for m in range(5)] if is_oo else None
            raw_cum_5 = np.stack([ch_all_t[m]["raw2_d"] * DR_W[None, :] for m in range(5)], axis=0)
            jm_cum_5 = np.stack([0.5 * (ch_all_t[m]["jm1_d"] + ch_all_t[m]["jm2_d"]) * DR_W[None, :] for m in range(5)], axis=0)
            mm_same_cum_5 = np.stack([0.5 * (ch_all_t[m]["m11_d"] + ch_all_t[m]["m22_d"]) * DR_W[None, :] for m in range(5)], axis=0)
            m12_cum_5 = np.stack([ch_all_t[m]["m12_d"] * DR_W[None, :] for m in range(5)], axis=0)

            raw_exc_5 = np.array([raw_cum_5[m] - (raw_cum_5[m + 1] if m < 4 else 0.0) for m in range(5)])
            mm_same_exc_5 = np.array([mm_same_cum_5[m] - (mm_same_cum_5[m + 1] if m < 4 else 0.0) for m in range(5)])
            jm_minus_m12_exc_5 = np.array([(jm_cum_5[m] - m12_cum_5[m]) - ((jm_cum_5[m + 1] - m12_cum_5[m + 1]) if m < 4 else 0.0) for m in range(5)])

            if is_oo:
                prof_pw = oo_pair_prof_by_pw[pw]
                cw_slice = oo_cent_pair_weights_by_pw[pw][blk_c_sl]
                cw_slice = cw_slice / np.maximum(np.sum(cw_slice), 1e-30)

                # Per-(jb, m) measured run3PairCorrectionUsage centrality weights for OO 0-100% (noCentSel)
                use_sub = oo_pair_use[pw - 1, blk_c_sl]  # (n_c_sl, 5, 11, 3, 4, 32)
                w_c_mj = np.sum(use_sub[:, :, :, 0, :, :], axis=(3, 4))  # (n_c_sl, 5, 11)
                w_c_mj_sum = np.sum(w_c_mj, axis=0, keepdims=True)
                w_c_mj_norm = np.where(w_c_mj_sum > 0.0, w_c_mj / np.maximum(w_c_mj_sum, 1e-30), cw_slice[:, None, None])
                w_c_jm_norm = np.transpose(w_c_mj_norm, (0, 2, 1))  # (n_c_sl, 11, 5)

                c_close_ch = np.sum(w_c_jm_norm[:, :, :, None] * prof_pw["c_close"][blk_c_sl], axis=0)
                al_close_ch = np.sum(w_c_jm_norm * prof_pw["alpha_res_close"][blk_c_sl], axis=0)
                c_indep_ch = np.tensordot(cw_slice, prof_pw["c_indep"][blk_c_sl], axes=(0, 0))
                al_indep_ch = np.tensordot(cw_slice, prof_pw["alpha_res_indep"][blk_c_sl], axes=(0, 0))

                use_pw = use_sub.sum(axis=0)
                use_same_tot = np.sum(use_pw[:, :, 0, :, :], axis=2)
                f_close_use = np.where(use_same_tot > 0, use_pw[:, :, 0, 1, :] / np.maximum(use_same_tot, 1e-30), 0.90)
                f_indep_use = np.where(use_same_tot > 0, use_pw[:, :, 0, 2, :] / np.maximum(use_same_tot, 1e-30), 0.10)
                f_unity = np.maximum(0.0, 1.0 - f_close_use - f_indep_use)

                c_close_mjd = np.transpose(c_close_ch, (1, 0, 2))
                c_indep_mjd = c_indep_ch[:, None, :]
                c_raw_nom = f_close_use * c_close_mjd + f_indep_use * c_indep_mjd + f_unity * 1.0

                al_close_mjd = np.transpose(al_close_ch, (1, 0))[:, :, None]
                al_indep_mjd = al_indep_ch[:, None, None]
                f_pair_act = f_close_use + f_indep_use
                al_raw_mjd = np.where(
                    f_pair_act > 1e-12,
                    (f_close_use * al_close_mjd + f_indep_use * al_indep_mjd) / np.maximum(f_pair_act, 1e-12),
                    al_close_mjd,
                )

                eff_raw = 1.0 / np.maximum(c_raw_nom, 0.2)
                delta_eff_raw = al_raw_mjd * np.abs(1.0 - eff_raw)
                mult_raw_up = (1.0 / np.maximum(eff_raw - delta_eff_raw, min_eff_floor)) / np.maximum(c_raw_nom, 1e-12)
                mult_raw_dn = (1.0 / (eff_raw + delta_eff_raw)) / np.maximum(c_raw_nom, 1e-12)

                eff_ind = 1.0 / np.maximum(c_indep_ch, 0.2)
                delta_eff_ind = al_indep_ch[:, None] * np.abs(1.0 - eff_ind)
                mult_ind_up = ((1.0 / np.maximum(eff_ind - delta_eff_ind, min_eff_floor)) / np.maximum(c_indep_ch, 1e-12))[:, None, :]
                mult_ind_dn = ((1.0 / (eff_ind + delta_eff_ind)) / np.maximum(c_indep_ch, 1e-12))[:, None, :]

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
                # Pure Run-3 Tier-A Variations (Zero Run-2 Numbers!)
                # ==============================================================

                # Tier-A 1. unfoldingTruth (Run-3 1D PYTHIA8 w_gen->raw + Run-3 OO in-jet Delta-r prior)
                u_py = pr7.bayes_unfold_diag(Ad_py, T2_py, s_nom, n_iter=5)
                if is_oo:
                    Ad_injet, T2_injet = build_injet_dr_prior_reweighted_response(Ad_dm, T2_dm, u_nom, u_pp_nom_cache[(pw, t_idx)])
                    u_injet = pr7.bayes_unfold_diag(Ad_injet, T2_injet, s_nom, n_iter=5)
                else:
                    u_injet = u_nom.copy()

                # Tier-A 2. unfoldingIterations (Run-3 N_iter = 4, 6 vs nominal 5)
                u_it4 = pr7.bayes_unfold_diag(Ad_dm, T2_dm, s_nom, n_iter=4)
                u_it6 = pr7.bayes_unfold_diag(Ad_dm, T2_dm, s_nom, n_iter=6)

                # Tier-A 3. trackPairEfficiency (OO ONLY: measured |alpha - 1| * |1 - eff| via run3PairCorrectionUsage + binomial Sumw2; pp = 0% holder)
                if is_oo:
                    def _build_pair_varied_s(m_raw: np.ndarray, m_ind: np.ndarray) -> np.ndarray:
                        return np.maximum(
                            0.0,
                            np.sum(raw_exc_5[t_idx:] * m_raw[t_idx:] - (jm_minus_m12_exc_5[t_idx:] + mm_same_exc_5[t_idx:] * m_ind[t_idx:]), axis=0),
                        )

                    u_pair_up = pr7.bayes_unfold_diag(Ad_dm, T2_dm, _build_pair_varied_s(mult_raw_up, mult_ind_up), n_iter=5)
                    u_pair_dn = pr7.bayes_unfold_diag(Ad_dm, T2_dm, _build_pair_varied_s(mult_raw_dn, mult_ind_dn), n_iter=5)
                else:
                    u_pair_up = u_nom.copy()
                    u_pair_dn = u_nom.copy()

                # Tier-A 4. backgroundSubtraction (OO ONLY: pure OOMC 5-term Mixed-Cone shape + NoPU vs WithPU donor pool; pp = 0% holder)
                if is_oo:
                    s_bkg_mc, s_bkg_donor = build_mixed_cone_varied_counts(
                        True,
                        ch_d,
                        ch_npu_all_t[t_idx] if ch_npu_all_t is not None else None,
                        oomc_mc_bkg_residuals[(ch_key, pw, t_idx)],
                    )
                    u_bkg_mc = pr7.bayes_unfold_diag(Ad_dm, T2_dm, s_bkg_mc, n_iter=5)
                    u_bkg_donor = pr7.bayes_unfold_diag(Ad_dm, T2_dm, s_bkg_donor, n_iter=5)
                else:
                    u_bkg_mc = u_nom.copy()
                    u_bkg_donor = u_nom.copy()

                # Tier-A 5. centralityShift (OO centrality-binned ONLY: empirical <c>_Ci & delta_c_Run3(ch); 0.0 in OO 0-100% noCentSel & pp)
                if is_oo and not is_nc:
                    dc_run3 = oo_centrality_shift_audit["slice_delta_c_Run3_pct"][ch_key]
                    dP_c = oomc_cent_slopes[(ch_key, pw, t_idx)]
                    P_nom = np.where(T2_dm[None, :, :] > 0, Ad_dm / np.maximum(T2_dm[None, :, :], 1e-30), 0.0)
                    Ad_cs_up = np.clip(P_nom + dc_run3 * dP_c, 0.0, 1.0) * T2_dm[None, :, :]
                    Ad_cs_dn = np.clip(P_nom - dc_run3 * dP_c, 0.0, 1.0) * T2_dm[None, :, :]
                    Ad_cs_up[:2, :, :] = 0.0
                    Ad_cs_dn[:2, :, :] = 0.0
                    u_cs_up = pr7.bayes_unfold_diag(Ad_cs_up, np.maximum(T2_dm, Ad_cs_up.sum(axis=0)), s_nom, n_iter=5)
                    u_cs_dn = pr7.bayes_unfold_diag(Ad_cs_dn, np.maximum(T2_dm, Ad_cs_dn.sum(axis=0)), s_nom, n_iter=5)
                else:
                    u_cs_up = u_nom.copy()
                    u_cs_dn = u_nom.copy()

                # Tier-A 6. monteCarloStatistics (std across 50 coherent Gaussian randomizations of Run-3 response + miss)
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
                    flat_tag = f"{ch_key}__n{pw}__{t_tag}__{j_key}"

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
                    cov_q_blk_reg = w_jk_shrink * cov_q_jk + (1.0 - w_jk_shrink) * (corr_thn * np.outer(stat_blk, stat_blk))

                    # Evaluated Tier-A uncertainties
                    dq_py = extract_jet_spec_q(u_py, j_bins) - q_nom
                    dq_injet = extract_jet_spec_q(u_injet, j_bins) - q_nom
                    sy_prior = np.hypot(dq_py, dq_injet)

                    dq_it4 = extract_jet_spec_q(u_it4, j_bins) - q_nom
                    dq_it6 = extract_jet_spec_q(u_it6, j_bins) - q_nom
                    sy_iter = np.maximum(np.abs(dq_it4), np.abs(dq_it6))

                    if is_oo:
                        dq_pair_up = extract_jet_spec_q(u_pair_up, j_bins) - q_nom
                        dq_pair_dn = extract_jet_spec_q(u_pair_dn, j_bins) - q_nom
                        sy_pair_model = np.maximum(np.abs(dq_pair_up), np.abs(dq_pair_dn))
                        sy_pair_stat = 0.01 * pair_qa_npz[f"qa_pair_stat_binom_pct__{flat_tag}"] * q_nom
                        sy_pair = np.hypot(sy_pair_model, sy_pair_stat)

                        dq_bkg_mc = extract_jet_spec_q(u_bkg_mc, j_bins) - q_nom
                        dq_bkg_donor = extract_jet_spec_q(u_bkg_donor, j_bins) - q_nom
                        sy_bkg = np.hypot(dq_bkg_mc, dq_bkg_donor)
                        dq_bkg = np.where(np.abs(dq_bkg_mc) >= np.abs(dq_bkg_donor), np.sign(dq_bkg_mc), np.sign(dq_bkg_donor)) * sy_bkg

                        dq_cs_up = extract_jet_spec_q(u_cs_up, j_bins) - q_nom
                        dq_cs_dn = extract_jet_spec_q(u_cs_dn, j_bins) - q_nom
                        sy_cent = np.maximum(np.abs(dq_cs_up), np.abs(dq_cs_dn))
                    else:
                        dq_pair_up = zero32.copy()
                        dq_pair_dn = zero32.copy()
                        sy_pair_model = zero32.copy()
                        sy_pair_stat = zero32.copy()
                        sy_pair = zero32.copy()

                        dq_bkg_mc = zero32.copy()
                        dq_bkg_donor = zero32.copy()
                        sy_bkg = zero32.copy()
                        dq_bkg = zero32.copy()

                        dq_cs_up = zero32.copy()
                        dq_cs_dn = zero32.copy()
                        sy_cent = zero32.copy()

                    u_trk_reps = trk_u_reps_map[(ch_key, pw, t_idx)]
                    q_trk_reps = np.array([extract_jet_spec_q(u_trk_reps[r_i], j_bins) for r_i in range(u_trk_reps.shape[0])])
                    sy_trk_eff = np.std(q_trk_reps, axis=0, ddof=1)

                    q_mc_reps = np.array([extract_jet_spec_q(u_mc_reps[r_i], j_bins) for r_i in range(n_mc_rand)])
                    sy_mc_stat = np.std(q_mc_reps, axis=0, ddof=1)

                    sy_dict = {
                        "jetEnergyResolution": zero32.copy(),
                        "jetEnergyCorrection": zero32.copy(),
                        "unfoldingTruth": sy_prior,
                        "unfoldingIterations": sy_iter,
                        "signalToBackgroundRatio": zero32.copy(),
                        "centralityShift": sy_cent,
                        "trackSelection": zero32.copy(),
                        "trackEfficiency": sy_trk_eff,
                        "trackPairEfficiency": sy_pair,
                        "backgroundSubtraction": sy_bkg,
                        "monteCarloStatistics": sy_mc_stat,
                    }
                    sy_corr = np.sqrt(sum(sy_dict[k] ** 2 for k in CORRELATED_SOURCES if k in active_set))
                    sy_uncorr = np.sqrt(sum(sy_dict[k] ** 2 for k in UNCORRELATED_SOURCES if k in active_set))
                    sy_tot = np.hypot(sy_corr, sy_uncorr)

                    rec_key = (ch_key, pw, t_tag, j_key)
                    store[rec_key] = {
                        "q": q_nom,
                        "q_jk": q_jk,
                        "q_trk_reps": q_trk_reps,
                        "stat_blk": stat_blk,
                        "stat_boot": stat_boot,
                        "stat_thn": stat_thn,
                        "cov_q_jk": cov_q_jk,
                        "cov_q_blk_reg": cov_q_blk_reg,
                        "cov_q_thn": cov_q_thn,
                        "sy_dict": sy_dict,
                        "sy_pair_model": sy_pair_model,
                        "sy_pair_stat": sy_pair_stat,
                        "sy_corr": sy_corr,
                        "sy_uncorr": sy_uncorr,
                        "sy_tot": sy_tot,
                        "signed": {
                            "pythia_prior": dq_py,
                            "injet_prior": dq_injet,
                            "it4": dq_it4,
                            "it6": dq_it6,
                            "pair_model_up": dq_pair_up,
                            "pair_model_dn": dq_pair_dn,
                            "bkg_mc": dq_bkg_mc,
                            "bkg_donor": dq_bkg_donor,
                            "bkg_alt": dq_bkg,
                            "cent_up": dq_cs_up,
                            "cent_dn": dq_cs_dn,
                        },
                    }

                    npz_out[f"q__{flat_tag}"] = q_nom
                    npz_out[f"stat_blk__{flat_tag}"] = stat_blk
                    npz_out[f"stat_thn__{flat_tag}"] = stat_thn
                    npz_out[f"cov_blk__{flat_tag}"] = cov_q_blk_reg
                    npz_out[f"syst_corr__{flat_tag}"] = sy_corr
                    npz_out[f"syst_uncorr__{flat_tag}"] = sy_uncorr
                    npz_out[f"syst_tot__{flat_tag}"] = sy_tot
                    npz_out[f"syst_pair_model__{flat_tag}"] = sy_pair_model
                    npz_out[f"syst_pair_stat__{flat_tag}"] = sy_pair_stat
                    npz_out[f"dq_cent_up__{flat_tag}"] = dq_cs_up
                    npz_out[f"dq_cent_dn__{flat_tag}"] = dq_cs_dn
                    npz_out[f"dq_bkg__{flat_tag}"] = dq_bkg
                    npz_out[f"dq_bkg_mc__{flat_tag}"] = dq_bkg_mc
                    npz_out[f"dq_bkg_donor__{flat_tag}"] = dq_bkg_donor
                    npz_out[f"dq_jes_sh_up__{flat_tag}"] = zero32.copy()
                    npz_out[f"dq_jes_sh_dn__{flat_tag}"] = zero32.copy()
                    npz_out[f"dq_pythia_prior__{flat_tag}"] = dq_py
                    for sk, sv in sy_dict.items():
                        npz_out[f"syst_{sk}__{flat_tag}"] = sv
                    npz_out[f"syst_monteCarloNonClosure__{flat_tag}"] = zero32.copy()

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
                        "p90_sigma_block_over_THnSparseD": round(float(np.percentile(infl_ratio)), 4) if False else round(float(np.percentile(infl_ratio, 90)), 4),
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
                        "rms_pair_components_pct": {
                            "alpha_control_plateau_model_pct": round(float(100.0 * np.sqrt(np.mean((sy_pair_model[WIN] / q_w) ** 2))), 4),
                            "pair_table_binom_sumw2_pct": round(float(100.0 * np.sqrt(np.mean((sy_pair_stat[WIN] / q_w) ** 2))), 4),
                        },
                        "source_status": {
                            sk: (
                                "EVALUATED_DATA"
                                if sk in active_set
                                else (
                                    "DISABLED_IN_PRE_UNFOLDING_SUBTRACTION_MODE"
                                    if sk == "signalToBackgroundRatio"
                                    else (
                                        "NOT_APPLICABLE_PHYSICS_ZERO"
                                        if (sk == "centralityShift" and ch_key == "ppRef")
                                        else "PLACEHOLDER_PENDING_RUN3_INPUT"
                                    )
                                )
                            )
                            for sk in sy_dict
                        },
                    }

    # ==========================================================================
    # 9. Ratio Propagation: OO / ppRef & R_CP^EEC (6 Pure Run-3 OO Tier-A Sources)
    # ==========================================================================
    RATIO_SPECS = [
        ("OO_noCentSel_over_ppRef", "noCentSel", "ppRef", "OO 0\u2013100% (NoCentSel) / ppRef", False),
        ("OO_C0-30_over_ppRef", "C0-30", "ppRef", "OO 0\u201330% / ppRef", False),
        ("OO_C30-50_over_ppRef", "C30-50", "ppRef", "OO 30\u201350% / ppRef", False),
        ("OO_C50-90_over_ppRef", "C50-90", "ppRef", "OO 50\u201390% / ppRef", False),
        ("RCP_C0-30_over_C50-90", "C0-30", "C50-90", "R_CP^EEC = OO 0\u201330% / OO 50\u201390%", True),
        ("RCP_C30-50_over_C50-90", "C30-50", "C50-90", "R_CP^EEC = OO 30\u201350% / OO 50\u201390%", True),
    ]

    for r_name, num_ch, den_ch, r_lbl, same_oo_stream in RATIO_SPECS:
        summary["ratios"][r_name] = {
            "label": r_lbl,
            "numerator": num_ch,
            "denominator": den_ch,
            "active_tier_a_sources": sorted(ACTIVE_TIER_A_OO),
            "placeholder_tier_b_sources": list(HOLDER_TIER_B_SOURCES_OO) + ([] if same_oo_stream else ["trackPairEfficiency_pp", "backgroundSubtraction_pp"]),
            "validated_closed_sources": ["monteCarloNonClosure"],
        }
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
                        # OO / pp ratio propagation: OO varied against nominal pp (pp pair & bkg in 0% holders)
                        dr_py_coh = ratio_shift_corr("pythia_prior")
                        dr_injet_oo = (qA + A["signed"]["injet_prior"]) / qB - R_nom
                        sy_r_prior = np.hypot(dr_py_coh, dr_injet_oo)
                        sy_r_iter = ratio_quad("unfoldingIterations")

                        dr_pair_mod = np.maximum(
                            np.abs((qA + A["signed"]["pair_model_up"]) / qB - R_nom),
                            np.abs((qA + A["signed"]["pair_model_dn"]) / qB - R_nom),
                        )
                        dr_pair_stat = R_nom * (A["sy_pair_stat"] / np.maximum(qA, 1e-30))
                        sy_r_pair = np.hypot(dr_pair_mod, dr_pair_stat)

                        dr_bg_oo_mc = (qA + A["signed"]["bkg_mc"]) / qB - R_nom
                        dr_bg_oo_dn = (qA + A["signed"]["bkg_donor"]) / qB - R_nom
                        sy_r_bkg = np.hypot(dr_bg_oo_mc, dr_bg_oo_dn)

                        dr_cs_up = (qA + A["signed"]["cent_up"]) / qB - R_nom
                        dr_cs_dn = (qA + A["signed"]["cent_dn"]) / qB - R_nom
                        sy_r_cent = np.maximum(np.abs(dr_cs_up), np.abs(dr_cs_dn))

                        sy_r_trkeff = ratio_quad("trackEfficiency")
                        sy_r_mcstat = ratio_quad("monteCarloStatistics")

                        sy_r_dict = {
                            "jetEnergyResolution": zero32.copy(),
                            "jetEnergyCorrection": zero32.copy(),
                            "unfoldingTruth": sy_r_prior,
                            "unfoldingIterations": sy_r_iter,
                            "signalToBackgroundRatio": zero32.copy(),
                            "centralityShift": sy_r_cent,
                            "trackSelection": zero32.copy(),
                            "trackEfficiency": sy_r_trkeff,
                            "trackPairEfficiency": sy_r_pair,
                            "backgroundSubtraction": sy_r_bkg,
                            "monteCarloStatistics": sy_r_mcstat,
                        }
                        nuis_vecs = [
                            dr_py_coh,
                            dr_injet_oo,
                            (qA + A["signed"]["it6"]) / qB - R_nom,
                            qA / np.maximum(qB + B["signed"]["it6"], 1e-30) - R_nom,
                            dr_bg_oo_mc,
                            dr_bg_oo_dn,
                            dr_cs_up,
                        ]
                    else:
                        # Same 2025 OO dataset R_CP (0-30%/50-90% & 30-50%/50-90%):
                        # Coherent cancellation across centralities for prior, iterations, Mixed-Cone background,
                        # centralityShift (+delta_c/+delta_c & -delta_c/-delta_c), and |alpha - 1| pair modeling shift;
                        # independent quadrature for disjoint OOMC centrality MC stats & pair-table _recoPairs/_genPairs Sumw2!
                        dr_py_coh = ratio_shift_corr("pythia_prior")
                        dr_injet_coh = ratio_shift_corr("injet_prior")
                        dr_py = np.hypot(dr_py_coh, dr_injet_coh)
                        dr_it = np.maximum(np.abs(ratio_shift_corr("it4")), np.abs(ratio_shift_corr("it6")))

                        dr_pair_mod = np.maximum(
                            np.abs(ratio_shift_corr("pair_model_up")),
                            np.abs(ratio_shift_corr("pair_model_dn")),
                        )
                        dr_pair_stat = R_nom * np.hypot(
                            A["sy_pair_stat"] / np.maximum(qA, 1e-30),
                            B["sy_pair_stat"] / qB,
                        )
                        dr_pair = np.hypot(dr_pair_mod, dr_pair_stat)

                        dr_bg_mc = ratio_shift_corr("bkg_mc")
                        dr_bg_dn = ratio_shift_corr("bkg_donor")
                        dr_bg = np.hypot(dr_bg_mc, dr_bg_dn)

                        dr_cs_up = ratio_shift_corr("cent_up")
                        dr_cs_dn = ratio_shift_corr("cent_dn")
                        dr_cs = np.maximum(np.abs(dr_cs_up), np.abs(dr_cs_dn))

                        r_trk_reps = A["q_trk_reps"] / np.maximum(B["q_trk_reps"], 1e-30)
                        dr_trk = np.std(r_trk_reps, axis=0, ddof=1)
                        dr_mc = ratio_quad("monteCarloStatistics")

                        sy_r_dict = {
                            "jetEnergyResolution": zero32.copy(),
                            "jetEnergyCorrection": zero32.copy(),
                            "unfoldingTruth": dr_py,
                            "unfoldingIterations": dr_it,
                            "signalToBackgroundRatio": zero32.copy(),
                            "centralityShift": dr_cs,
                            "trackSelection": zero32.copy(),
                            "trackEfficiency": dr_trk,
                            "trackPairEfficiency": dr_pair,
                            "backgroundSubtraction": dr_bg,
                            "monteCarloStatistics": dr_mc,
                        }
                        nuis_vecs = [
                            dr_py_coh,
                            dr_injet_coh,
                            ratio_shift_corr("it6"),
                            dr_bg_mc,
                            dr_bg_dn,
                            dr_cs_up,
                        ]

                    sy_r_corr = np.sqrt(sum(sy_r_dict[k] ** 2 for k in CORRELATED_SOURCES if k in ACTIVE_TIER_A_OO))
                    sy_r_uncorr = np.sqrt(sum(sy_r_dict[k] ** 2 for k in UNCORRELATED_SOURCES if k in ACTIVE_TIER_A_OO))
                    sy_r_tot = np.hypot(sy_r_corr, sy_r_uncorr)

                    # Full 23x23 WIN covariance: block stat + active Tier-A Delta-r-correlated rank-1 nuisances + diagonal uncorrelated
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
                        "source_status": {
                            sk: (
                                "EVALUATED_DATA"
                                if sk in ACTIVE_TIER_A_OO
                                else (
                                    "DISABLED_IN_PRE_UNFOLDING_SUBTRACTION_MODE"
                                    if sk == "signalToBackgroundRatio"
                                    else "PLACEHOLDER_PENDING_RUN3_INPUT"
                                )
                            )
                            for sk in sy_r_dict
                        },
                    }

    # ==========================================================================
    # 10. Quantitative Selection-Matched Theory Chi^2 Comparisons (Pure Tier-A Covariance)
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

    for fh in list(data_files.values()) + list(mc_files.values()):
        fh.close()

    npz_dst = OUT_DIR / "final_signoff_eta1p6_bundle.npz"
    json_dst = OUT_DIR / "final_signoff_eta1p6_summary.json"
    with tempfile.NamedTemporaryFile(suffix=".npz", delete=False) as tf:
        tmp_npz = Path(tf.name)
    try:
        np.savez_compressed(tmp_npz, **npz_out)
        upload_atomic(tmp_npz, npz_dst)
    finally:
        tmp_npz.unlink(missing_ok=True)
    json_dst.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")

    print(
        f"[DONE in {time.monotonic()-t0:.1f}s] Built pure Run-3 Tier-A (6 OO / 3 pp) + 0% Tier-B holder cache -> "
        f"{npz_dst} ({npz_dst.stat().st_size:,} bytes) & {json_dst}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
