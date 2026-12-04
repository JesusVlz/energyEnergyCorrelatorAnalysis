#!/usr/bin/env python3
"""Consolidate all projected ROOT inputs needed to reproduce all low-pT weighted MC and DATA plots
into /eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/projected/:

  1. projected/DATA/:
     - OO_lowpt_DATA_n{1,2}_projected.root     (projectEEChistograms.C + exact slice covariance)
     - ppZB_lowpt_DATA_n{1,2}_projected.root   (projectEEChistograms.C + exact slice covariance)
     - ppHP_DATA_inclusiveJet_projected.root   (5-GeV inclusiveJet + [40,80) EEC check from ppDATA_merged.root)
  2. projected/MC_responses/:
     - MC_1Dresponse_and_inclusiveJet_projections.root
       (5-GeV inclusiveJet spectra + per-centrality 1D jet-pT responses for jetQA, pythiaPrior, dataMatched)
  3. projected/unfolded_DATA/:
     - OO_and_ppZB_lowpt_unfolded_spectra_and_Run2K.root
       (full TH1D/TH2D ROOT export of raw, Mixed-Cone bg, unfolded N=5, covariance, & Run-2 K signal)

All ROOT writes are staged in /tmp before copying to EOS to avoid FUSE/XRootD update races.
"""
from __future__ import annotations

from array import array
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
PROJ_DIR = REPO / "projected"
DATA_DIR = PROJ_DIR / "DATA"
MC_DIR = PROJ_DIR / "MC_responses"
UNF_DIR = PROJ_DIR / "unfolded_DATA"

OO_DATA_RAW = "/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_lowpt_merged.root"
PP_ZB_RAW = "/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_ZeroBiasPlusForward1_lowpt_merged.root"
PP_HP_RAW = "/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_merged.root"

MC_RAW_FILES = {
    ("OO", "jetQA"): REPO / "output/OOMC_weighted/OOMC_lowpt_wgen_jetQA_merged.root",
    ("OO", "pythiaPrior"): REPO / "output/OOMC_weighted/OOMC_lowpt_wgen_pythiaPrior_merged.root",
    ("OO", "dataMatched"): REPO / "output/OOMC_weighted/OOMC_lowpt_wgen_dataMatched_merged.root",
    ("pp", "jetQA"): REPO / "output/ppMC_weighted/ppMC_lowpt_wgen_jetQA_merged.root",
    ("pp", "pythiaPrior"): REPO / "output/ppMC_weighted/ppMC_lowpt_wgen_pythiaPrior_merged.root",
    ("pp", "dataMatched"): REPO / "output/ppMC_weighted/ppMC_lowpt_wgen_dataMatched_merged.root",
}

WIN = slice(4, 27)
JET_BINS = [(2, 20, 30), (3, 30, 40), (4, 40, 60), (5, 60, 80), (6, 80, 100), (7, 100, 200)]
TRACK_TAGS = ["T0p5", "T1p0", "T1p5", "T2p0", "T3p0"]
CHANNELS = [
    ("OO", "C0-30", True),
    ("OO", "C30-50", True),
    ("OO", "C50-90", True),
    ("pp", "C-1-100", False),
]


def reset_thn(h) -> None:
    for i in range(h.GetNdimensions()):
        h.GetAxis(i).SetRange(0, 0)


def upload_to_eos(local_path: Path, dst_path: Path) -> None:
    dst_path.parent.mkdir(parents=True, exist_ok=True)
    with local_path.open("rb") as fsrc, dst_path.open("wb") as fdst:
        shutil.copyfileobj(fsrc, fdst, length=4 * 1024 * 1024)
        fdst.flush()
        os.fsync(fdst.fileno())


def verify_root_clean(path: Path) -> None:
    f = ROOT.TFile.Open(f"file://{path}", "READ")
    ok = bool(f and not f.IsZombie() and not f.TestBit(ROOT.TFile.kRecovered))
    if f:
        f.Close()
    if not ok:
        raise RuntimeError(f"ROOT verification failed (Zombie or Recovered): {path}")


def project_data_with_exact_cov(raw_path: str, out_path: Path, power: int, n_cent: int, n_trk: int = 5) -> None:
    """Run projectEEChistograms.C(..., 73987, power) in /tmp, replace covariance with exact threshold slice."""
    with tempfile.TemporaryDirectory(prefix="proj_data_") as tmpdir:
        local_out = Path(tmpdir) / out_path.name
        # 1 (event) + 2 (jets) + 256 (EEC) + 8192 (2D unfolding) + 65536 (covariance) = 73987
        macro = f'plotting/projectEEChistograms.C("{raw_path}","{local_out}",73987,{power})'
        print(f"[consolidate] Projecting {Path(raw_path).name} (n={power}) -> {out_path.name}", flush=True)
        subprocess.run(["root", "-l", "-b", "-q", macro], cwd=REPO, check=True)

        # Replace jetPtUnfoldingCovariance with exact single-threshold slice (axis 2 bin = t + 1)
        f_raw = ROOT.TFile.Open(raw_path, "READ")
        h_cov = f_raw.Get("jetPtUnfoldingCovariance")
        if not h_cov:
            raise RuntimeError(f"Missing jetPtUnfoldingCovariance in {raw_path}")

        f_upd = ROOT.TFile.Open(str(local_out), "UPDATE")
        cov_dir = f_upd.GetDirectory("jetPtUnfoldingCovariance")
        if not cov_dir:
            cov_dir = f_upd.mkdir("jetPtUnfoldingCovariance")
        for c in range(n_cent):
            for t in range(n_trk):
                reset_thn(h_cov)
                h_cov.GetAxis(2).SetRange(t + 1, t + 1)
                h_cov.GetAxis(3).SetRange(c + 1, c + 1)
                h_cov.GetAxis(4).SetRange(power, power)
                hp2 = h_cov.Projection(1, 0, "E")
                hp2.SetDirectory(0)
                name = f"jetPtUnfoldingCovariance_C{c}T{t}"
                hp2.SetName(name)
                cov_dir.cd()
                hp2.Write(name, ROOT.TObject.kOverwrite)
        f_upd.cd()
        ROOT.TNamed("CovarianceThresholdProjection", "Exact axis2 bin(t+1) without summing higher thresholds").Write("", ROOT.TObject.kOverwrite)
        f_upd.Close()
        f_raw.Close()

        verify_root_clean(local_out)
        upload_to_eos(local_out, out_path)
    verify_root_clean(out_path)


def export_pp_hp_check(out_path: Path) -> None:
    """Export 5-GeV inclusiveJet + [40,80) EEC check from ppDATA_merged.root."""
    with tempfile.TemporaryDirectory(prefix="proj_pphp_") as tmpdir:
        local_out = Path(tmpdir) / out_path.name
        f_in = ROOT.TFile.Open(PP_HP_RAW, "READ")
        h_inc = f_in.Get("inclusiveJet")
        hp_jet = h_inc.Projection(0, "E")
        hp_jet.SetDirectory(0)
        hp_jet.SetName("inclusiveJetPt_ppHP")

        h_eec = f_in.Get("energyEnergyCorrelator")
        ax_j = h_eec.GetAxis(1)
        b_j1 = ax_j.FindBin(40.0 + 1e-3)
        b_j2 = ax_j.FindBin(80.0 - 1e-3)
        ax_t = h_eec.GetAxis(2)
        b_t1 = ax_t.FindBin(2.0 + 1e-3)
        b_t2 = ax_t.GetNbins() + 1

        f_out = ROOT.TFile.Open(str(local_out), "RECREATE")
        hp_jet.Write()
        for pwr in (1, 2):
            reset_thn(h_eec)
            h_eec.GetAxis(1).SetRange(b_j1, b_j2)
            h_eec.GetAxis(2).SetRange(b_t1, b_t2)
            h_eec.GetAxis(3).SetRange(1, 1)
            h_eec.GetAxis(4).SetRange(1, 1)
            h_eec.GetAxis(6).SetRange(pwr, pwr)
            he = h_eec.Projection(0, "E")
            he.SetDirectory(0)
            he.SetName(f"eecSignalConePair_J40_80_T2p0_n{pwr}")
            he.Write()
        f_out.Close()
        f_in.Close()
        verify_root_clean(local_out)
        upload_to_eos(local_out, out_path)
    verify_root_clean(out_path)
    print(f"[consolidate] Wrote {out_path.name}", flush=True)


def export_mc_1d_and_inclusive_jet(out_path: Path) -> None:
    """Project 5-GeV inclusiveJet & 1D jet-pT response per centrality for jetQA, pythiaPrior, dataMatched."""
    with tempfile.TemporaryDirectory(prefix="proj_mc1d_") as tmpdir:
        local_out = Path(tmpdir) / out_path.name
        f_out = ROOT.TFile.Open(str(local_out), "RECREATE")
        for (sys_name, stage), path in MC_RAW_FILES.items():
            f_in = ROOT.TFile.Open(str(path), "READ")
            if not f_in or f_in.IsZombie():
                raise RuntimeError(f"Cannot open {path}")
            h_inc = f_in.Get("inclusiveJet")
            h_r1d = f_in.Get("oneDimensionalJetPtUnfoldingResponse")
            cspecs = (
                [("C0-30", 1.0, 29.0), ("C30-50", 31.0, 49.0), ("C50-90", 51.0, 89.0), ("C0-90", 0.01, 89.99)]
                if sys_name == "OO"
                else [("C-1-100", -0.5, 99.5)]
            )
            for ctag, clo, chi in cspecs:
                reset_thn(h_inc)
                if sys_name == "OO":
                    ax = h_inc.GetAxis(4)
                    ax.SetRange(ax.FindBin(clo), ax.FindBin(chi))
                hp = h_inc.Projection(0, "E")
                hp.SetDirectory(0)
                hp.SetName(f"inclusiveJetPt_{sys_name}_{stage}_{ctag}")
                f_out.cd()
                hp.Write()

                if h_r1d and ctag != "C0-90":
                    reset_thn(h_r1d)
                    if sys_name == "OO":
                        axr = h_r1d.GetAxis(2)
                        axr.SetRange(axr.FindBin(clo), axr.FindBin(chi))
                    h2 = h_r1d.Projection(0, 1, "E")
                    h2.SetDirectory(0)
                    h2.SetName(f"oneDimJetPtResp_{sys_name}_{stage}_{ctag}")
                    f_out.cd()
                    h2.Write()
            f_in.Close()
        f_out.Close()
        verify_root_clean(local_out)
        upload_to_eos(local_out, out_path)
    verify_root_clean(out_path)
    print(f"[consolidate] Wrote {out_path.name}", flush=True)


def export_unfolded_root(out_path: Path) -> None:
    """Export all unfolded DATA spectra, covariances, Mixed-Cone bg, and Run-2 K signals to a ROOT file."""
    npz = np.load(str(UNF_DIR / "lowpt_data_unfolding_bundle.npz"))
    summary = json.loads((UNF_DIR / "lowpt_data_summary.json").read_text())
    edges = npz["dr_edges"]
    w = np.diff(edges)
    arr_e = array("d", [float(x) for x in edges])
    ndr = len(edges) - 1

    def make_th1(name, vals, errs):
        h = ROOT.TH1D(name, "", ndr, arr_e)
        h.Sumw2()
        for i in range(ndr):
            h.SetBinContent(i + 1, float(vals[i]))
            h.SetBinError(i + 1, float(errs[i]))
        return h

    def make_th2(name, mat):
        h = ROOT.TH2D(name, "", ndr, arr_e, ndr, arr_e)
        for i in range(ndr):
            for j in range(ndr):
                h.SetBinContent(i + 1, j + 1, float(mat[i, j]))
        return h

    with tempfile.TemporaryDirectory(prefix="proj_unf_") as tmpdir:
        local_out = Path(tmpdir) / out_path.name
        f_out = ROOT.TFile.Open(str(local_out), "RECREATE")
        for sys_name, ctag, is_oo in CHANNELS:
            d_ch = f_out.mkdir(f"{sys_name}_{ctag}")
            for power in (1, 2):
                d_p = d_ch.mkdir(f"n{power}")
                for t_tag in TRACK_TAGS:
                    d_t = d_p.mkdir(t_tag)
                    krec = summary["run2_k_fits"][f"{sys_name}_{ctag}_n{power}_{t_tag}_dataMatched"]
                    for jb, jlo, jhi in JET_BINS:
                        d_j = d_t.mkdir(f"J{jlo}_{jhi}")
                        d_j.cd()
                        raw_d = npz[f"raw_d__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
                        raw_e = np.sqrt(np.maximum(0.0, npz[f"raw_v__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]))
                        bm_d = npz[f"bmix_d__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
                        bm_v = npz[f"bmix_v__{sys_name}__{ctag}__n{power}__{t_tag}__J{jb}"]
                        u_d = npz[f"u_d__{sys_name}__{ctag}__n{power}__{t_tag}__dataMatched__N5__J{jb}"]
                        u_cov = npz[f"u_cov__{sys_name}__{ctag}__n{power}__{t_tag}__dataMatched__N5__J{jb}"]
                        u_e = np.sqrt(np.maximum(0.0, np.diag(u_cov)))

                        kv = float(krec["k_nom"][str(jb)])
                        ys = float(np.sum(u_d * w) / max(np.sum(raw_d * w), 1e-30))
                        if is_oo:
                            b_adj = kv * ys * bm_d
                            s_d = u_d - b_adj
                            cov_s = u_cov + np.diag((kv * ys) ** 2 * bm_v)
                        else:
                            b_adj = np.zeros_like(u_d)
                            s_d = u_d.copy()
                            cov_s = u_cov.copy()
                        s_e = np.sqrt(np.maximum(0.0, np.diag(cov_s)))

                        w_win = np.zeros_like(w); w_win[WIN] = w[WIN]
                        area = float(np.sum(s_d * w_win))
                        q_d = s_d / area
                        jac = np.eye(ndr) / area - np.outer(q_d, w_win) / area
                        cov_q = jac @ cov_s @ jac.T
                        q_e = np.sqrt(np.maximum(0.0, np.diag(cov_q)))

                        make_th1("rawDensity", raw_d, raw_e).Write()
                        make_th1("mixedBgDensity", bm_d, np.sqrt(np.maximum(0.0, bm_v))).Write()
                        make_th1("adjustedMixedBgDensity_Run2K", b_adj, (kv * ys if is_oo else 0.0) * np.sqrt(np.maximum(0.0, bm_v))).Write()
                        make_th1("unfoldedDensity_N5", u_d, u_e).Write()
                        make_th2("unfoldedCovarianceDensity_N5", u_cov).Write()
                        make_th1("signalDensity_Run2K_N5", s_d, s_e).Write()
                        make_th1("signalNormalized_Run2K_N5", q_d, q_e).Write()
                        make_th2("signalNormalizedCovariance_Run2K_N5", cov_q).Write()
                        ROOT.TParameter("double")("K_Run2", kv).Write()
                        ROOT.TParameter("double")("y_scale_N5", ys).Write()
        f_out.Close()
        verify_root_clean(local_out)
        upload_to_eos(local_out, out_path)
    verify_root_clean(out_path)
    print(f"[consolidate] Wrote {out_path.name}", flush=True)


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    MC_DIR.mkdir(parents=True, exist_ok=True)
    UNF_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Standard projected DATA ROOT files (OO & ppZB, n=1 & n=2) + ppHP check
    for pwr in (1, 2):
        project_data_with_exact_cov(OO_DATA_RAW, DATA_DIR / f"OO_lowpt_DATA_n{pwr}_projected.root", pwr, n_cent=3)
        project_data_with_exact_cov(PP_ZB_RAW, DATA_DIR / f"ppZB_lowpt_DATA_n{pwr}_projected.root", pwr, n_cent=1)
    export_pp_hp_check(DATA_DIR / "ppHP_DATA_inclusiveJet_projected.root")

    # 2. Compact MC inclusiveJet & 1D jet-pT response projection file
    export_mc_1d_and_inclusive_jet(MC_DIR / "MC_1Dresponse_and_inclusiveJet_projections.root")

    # 3. Full ROOT export of unfolded DATA spectra, covariances, and Run-2 K signals
    export_unfolded_root(UNF_DIR / "OO_and_ppZB_lowpt_unfolded_spectra_and_Run2K.root")
    print("[consolidate] ALL_PROJECTED_INPUTS_READY", flush=True)


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
