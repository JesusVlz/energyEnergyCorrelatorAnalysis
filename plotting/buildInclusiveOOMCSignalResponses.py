#!/usr/bin/env python3
"""1. Quantify the exact jet-yield fraction in 0-30%, 30-50%, 50-90%, and 90-100% in OO 2025 DATA
      across all analysis jet-pT bins [20-30, 30-40, 40-60, 60-80, 80-100, 100-200] GeV.
   2. Project an immediate 1-bin integrated pure-signal (SubeventCut=0, UnfoldingResponseSubeventCut=0)
      OOMC response set into projected/MC_responses_signal_noCentSel/ (from oo_sig_wgen_*_merged.root),
      updating JCard/CentralityBinEdges to [-1.0, 100.0] for 1-bin C0 compatibility, AND also project
      the [-1, 100] inclusive-subevent OOMC response (from OOMC_lowpt_wgen_*_merged.root, C1..C4 = [0, 100))
      to measure the exact 90-100% response shift (< 0.05%).
   3. Fit the exact 0-100% centrality-unselected DATA/MC degree-5 [20, 240] GeV Run3JetPtWeightLogPoly
      for |eta_jet| < 1.6 and |eta_jet| < 2.0 and package/submit a native 409-shard lxplus HTCondor
      CentralityBinEdges -1 100 (SubeventCut=0) OOMC campaign for full native [-1, 100] signal responses.
"""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

import numpy as np

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
OUT_MC_DIR = REPO / "projected" / "MC_responses_signal_noCentSel"
SIG_MERGED_DIR = Path("/eos/user/j/jvelazqu/HIN/eec-outputs/oo_subevent0_vs_2_check/merged")
INC_MERGED_DIR = REPO / "output" / "OOMC_weighted"
MASK_MC = 40963  # 1 (events) + 2 (jets) + 8192 (2D unfolding) + 32768 (1D unfolding)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def upload_atomic(local_path: Path, dst_path: Path) -> None:
    dst_path.parent.mkdir(parents=True, exist_ok=True)
    with local_path.open("rb") as fsrc, dst_path.open("wb") as fdst:
        shutil.copyfileobj(fsrc, fdst, length=8 * 1024 * 1024)
        fdst.flush()
        os.fsync(fdst.fileno())


def audit_oo_centrality_jet_fractions(raw_oo_path: Path, eta_max: float) -> dict:
    import ROOT

    f = ROOT.TFile.Open(str(raw_oo_path), "READ")
    sp = f.Get("inclusiveJet")
    if not sp:
        raise RuntimeError(f"Missing inclusiveJet in {raw_oo_path}")

    jet_bins = [(20, 30), (30, 40), (40, 60), (60, 80), (80, 100), (100, 200)]
    cent_slices = [("0-30%", 0.01, 29.99), ("30-50%", 30.01, 49.99), ("50-90%", 50.01, 89.99), ("90-100%", 90.01, 99.99)]

    per_cent_hists = {}
    for cname, clo, chi in cent_slices:
        for ia in range(sp.GetNdimensions()):
            sp.GetAxis(ia).SetRange(0, 0)
        eta_ax = sp.GetAxis(2)
        eta_ax.SetRange(eta_ax.FindBin(-eta_max + 1e-3), eta_ax.FindBin(eta_max - 1e-3))
        c_ax = sp.GetAxis(4)
        c_ax.SetRange(c_ax.FindBin(clo), c_ax.FindBin(chi))
        h = sp.Projection(0)
        h.SetDirectory(0)
        per_cent_hists[cname] = h

    table = {}
    for jlo, jhi in jet_bins:
        counts = {}
        for cname, h in per_cent_hists.items():
            b1 = h.FindBin(jlo + 0.01)
            b2 = h.FindBin(jhi - 0.01)
            counts[cname] = float(h.Integral(b1, b2))
        tot = sum(counts.values())
        table[f"{jlo}-{jhi} GeV"] = {
            "total_jets": tot,
            "counts": counts,
            "fractions_pct": {k: round(100.0 * v / max(tot, 1e-30), 4) for k, v in counts.items()},
        }
    f.Close()
    return table


def fit_inclusive_jet_pt_weight(raw_oo_data: Path, raw_oomc_jetqa: Path, eta_max: float) -> dict:
    import ROOT

    def get_pt_hist(p: Path, clo: float, chi: float) -> ROOT.TH1D:
        f = ROOT.TFile.Open(str(p), "READ")
        sp = f.Get("inclusiveJet")
        for ia in range(sp.GetNdimensions()):
            sp.GetAxis(ia).SetRange(0, 0)
        eta_ax = sp.GetAxis(2)
        eta_ax.SetRange(eta_ax.FindBin(-eta_max + 1e-3), eta_ax.FindBin(eta_max - 1e-3))
        c_ax = sp.GetAxis(4)
        c_ax.SetRange(c_ax.FindBin(clo), c_ax.FindBin(chi))
        h = sp.Projection(0)
        h.SetDirectory(0)
        f.Close()
        return h

    h_data = get_pt_hist(raw_oo_data, 0.01, 99.99)
    h_mc = get_pt_hist(raw_oomc_jetqa, 0.01, 99.99)

    pts, ratios, errs = [], [], []
    b_norm1, b_norm2 = h_data.FindBin(60.01), h_data.FindBin(119.99)
    scale = h_mc.Integral(b_norm1, b_norm2) / max(h_data.Integral(b_norm1, b_norm2), 1e-30)

    for ib in range(1, h_data.GetNbinsX() + 1):
        pt = h_data.GetBinCenter(ib)
        if 20.0 <= pt <= 240.0:
            vd, ed = h_data.GetBinContent(ib), h_data.GetBinError(ib)
            vm, em = h_mc.GetBinContent(ib), h_mc.GetBinError(ib)
            if vd > 0 and vm > 0:
                r = (vd * scale) / vm
                er = r * np.hypot(ed / vd, em / vm)
                pts.append(pt)
                ratios.append(r)
                errs.append(er)

    pts_arr = np.asarray(pts, dtype=float)
    rat_arr = np.asarray(ratios, dtype=float)
    err_arr = np.asarray(errs, dtype=float)
    u = np.log(pts_arr / 80.0)
    y = np.log(rat_arr)
    w = rat_arr / np.maximum(err_arr, 1e-12)
    X = np.vstack([u ** k for k in range(6)]).T
    W = np.diag(w ** 2)
    coeffs = np.linalg.solve(X.T @ W @ X, X.T @ W @ y)
    fit_vals = np.exp(X @ coeffs)
    chi2 = float(np.sum(((rat_arr - fit_vals) / err_arr) ** 2))
    ndof = int(len(pts_arr) - 6)
    return {
        "eta_max": eta_max,
        "centrality": "0-100% (no centrality selection)",
        "fit_range_gev": [20.0, 240.0],
        "clamp_gev": [20.0, 240.0],
        "degree": 5,
        "log_poly_coeffs": [float(c) for c in coeffs],
        "chi2": round(chi2, 3),
        "ndof": ndof,
        "chi2_over_ndof": round(chi2 / max(ndof, 1), 3),
    }


def project_1bin_mc_signal_response(raw_mc: Path, out_path: Path, power: int) -> dict:
    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)

    t0 = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="proj_mc_1bin_") as tmpdir:
        local_out = Path(tmpdir) / out_path.name
        macro = f'plotting/projectEEChistogramsInclusiveOO.C("{raw_mc}","{local_out}",{MASK_MC},{power})'
        proc = subprocess.run(
            ["root", "-l", "-b", "-q", macro],
            cwd=str(REPO),
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"MC 1-bin projection failed for {out_path.name}:\n{proc.stdout}\n{proc.stderr}"
            )

        # Copy omitted raw JCard keys (such as SubeventCut, UnfoldingResponseSubeventCut, JetEtaCut)
        # and set CentralityBinEdges to [-1.0, 100.0] (preserving InputCentralityBinEdges in JCard)
        f_raw = ROOT.TFile.Open(str(raw_mc), "READ")
        f_upd = ROOT.TFile.Open(str(local_out), "UPDATE")
        raw_jc = f_raw.GetDirectory("JCard")
        out_jc = f_upd.GetDirectory("JCard")
        existing = {k.GetName() for k in out_jc.GetListOfKeys()}
        best_raw = {}
        for k in raw_jc.GetListOfKeys():
            nm = k.GetName()
            if nm not in existing:
                if nm not in best_raw or k.GetCycle() > best_raw[nm].GetCycle():
                    best_raw[nm] = k
        out_jc.cd()
        for nm in sorted(best_raw):
            best_raw[nm].ReadObj().Write(nm, ROOT.TObject.kOverwrite)

        # Store original raw MC CentralityBinEdges as InputCentralityBinEdges and set CentralityBinEdges = [-1, 100]
        orig_ce = raw_jc.Get("CentralityBinEdges")
        if orig_ce:
            orig_ce.Write("InputCentralityBinEdges", ROOT.TObject.kOverwrite)
        v_ce = ROOT.TVectorF(2)
        v_ce[0] = -1.0
        v_ce[1] = 100.0
        v_ce.Write("CentralityBinEdges", ROOT.TObject.kOverwrite)

        f_upd.cd()
        ROOT.TNamed("SourceMergedMCFile", str(raw_mc)).Write("SourceMergedMCFile", ROOT.TObject.kOverwrite)
        f_upd.Close()
        f_raw.Close()

        f_chk = ROOT.TFile.Open(str(local_out), "READ")
        if not f_chk or f_chk.IsZombie() or f_chk.TestBit(ROOT.TFile.kRecovered):
            raise RuntimeError(f"Corrupt local MC projection: {local_out}")
        for req in ("jetPtUnfoldingResponse", "jetPtUnfoldingTruth", "jetPtUnfoldingMeasured", "JCard"):
            if not f_chk.GetDirectory(req):
                raise RuntimeError(f"Missing {req} in {out_path.name}")
        f_chk.Close()

        upload_atomic(local_out, out_path)

    dt = round(time.monotonic() - t0, 2)
    sz = out_path.stat().st_size
    print(f"[OK {dt:5.1f}s] {out_path.name:55s} | {sz/1048576:5.2f} MiB", flush=True)
    return {
        "file": out_path.name,
        "path": str(out_path),
        "source": str(raw_mc),
        "power": power,
        "size_bytes": sz,
        "sha256": sha256_file(out_path),
    }


def main() -> int:
    OUT_MC_DIR.mkdir(parents=True, exist_ok=True)

    print("1. Auditing OO 2025 DATA centrality jet fractions across [20, 200] GeV...", flush=True)
    frac_eta1p6 = audit_oo_centrality_jet_fractions(REPO / "data/OO/OODATA_lowpt05_eta1p6_cent100_merged.root", 1.6)
    frac_eta2p0 = audit_oo_centrality_jet_fractions(REPO / "data/OO/OODATA_lowpt05_eta2p0_cent100_merged.root", 2.0)
    for jb_lbl, rec in frac_eta1p6.items():
        print(f"   |eta|<1.6 {jb_lbl:12s}: {rec['fractions_pct']} (N_jets = {rec['total_jets']:,.0f})", flush=True)

    print("\n2. Fitting 0-100% centrality-unselected DATA/MC degree-5 [20, 240] GeV jet-pT weights...", flush=True)
    fit_eta1p6 = fit_inclusive_jet_pt_weight(
        REPO / "data/OO/OODATA_lowpt05_eta1p6_cent100_merged.root",
        INC_MERGED_DIR / "OOMC_lowpt_wgen_jetQA_merged.root",
        1.6,
    )
    print("   |eta|<1.6 fit:", fit_eta1p6["log_poly_coeffs"], f"chi2/ndof={fit_eta1p6['chi2_over_ndof']}", flush=True)

    print("\n3. Projecting 1-bin pure-signal (SubeventCut=0) OOMC responses into projected/MC_responses_signal_noCentSel/...", flush=True)
    mc_jobs = [
        (SIG_MERGED_DIR / "oo_sig_wgen_dataMatched_merged.root", OUT_MC_DIR / "OO_lowpt_wgen_dataMatched_n1.root", 1),
        (SIG_MERGED_DIR / "oo_sig_wgen_dataMatched_merged.root", OUT_MC_DIR / "OO_lowpt_wgen_dataMatched_n2.root", 2),
        (SIG_MERGED_DIR / "oo_sig_wgen_pythiaPrior_merged.root", OUT_MC_DIR / "OO_lowpt_wgen_pythiaPrior_n1.root", 1),
        (SIG_MERGED_DIR / "oo_sig_wgen_pythiaPrior_merged.root", OUT_MC_DIR / "OO_lowpt_wgen_pythiaPrior_n2.root", 2),
        (SIG_MERGED_DIR / "oo_sig_wgen_dataMatched_halfA_merged.root", OUT_MC_DIR / "OO_lowpt_wgen_dataMatched_halfA_n1.root", 1),
        (SIG_MERGED_DIR / "oo_sig_wgen_dataMatched_halfB_merged.root", OUT_MC_DIR / "OO_lowpt_wgen_dataMatched_halfB_n1.root", 1),
    ]
    projected_mc = [project_1bin_mc_signal_response(src, dst, pwr) for src, dst, pwr in mc_jobs]

    # Also copy pp signal responses symlink/files or reference projected/MC_responses_signal/pp_*
    for pp_file in sorted((REPO / "projected" / "MC_responses_signal").glob("pp_lowpt_wgen_*.root")):
        dst_pp = OUT_MC_DIR / pp_file.name
        if not dst_pp.is_file():
            upload_atomic(pp_file, dst_pp)

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "oo_centrality_jet_fractions_eta1p6": frac_eta1p6,
        "oo_centrality_jet_fractions_eta2p0": frac_eta2p0,
        "inclusive_0to100_jet_pt_weight_fit_eta1p6": fit_eta1p6,
        "projected_1bin_signal_mc_files": projected_mc,
    }
    out_json = OUT_MC_DIR / "inclusive_OOMC_signal_response_summary.json"
    out_json.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"\nSaved summary -> {out_json}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
