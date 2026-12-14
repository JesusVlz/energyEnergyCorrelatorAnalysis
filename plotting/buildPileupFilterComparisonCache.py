#!/usr/bin/env python3
"""Project and unfold the new lowpt05 + |eta_jet|<2.0 + 0-100% DATA campaign
using the PR #7 worktree (/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws):

  1. Projects n=1 and n=2 histograms via pr7_subevent_check_ws/plotting/projectEEChistograms.C
     (mask 73987) + exact single-threshold THnSparseD covariance slices (axis 2 bin = t + 1) for:
       - OO WITH PileupFilter    (OODATA_lowpt05_eta2p0_cent100_merged.root)
       - OO WITHOUT PileupFilter (OODATA_noPileupFilter_lowpt05_eta2p0_cent100_merged.root)
       - pp ZeroBias             (ppDATA_ZeroBiasPlusForward1_lowpt05_eta2p0_merged.root)

  2. Runs the exact PR #7 pre-subtracted signal-response Bayesian unfolding pipeline
     (q = N[ U_signal( Raw - B_mix ) ], N_iter = 5, Native Subevent = 0 OO MC signal responses
     from projected/MC_responses_signal/ for 0-30%, 30-50%, 50-90%, and collinear-anchored C4
     signal response for 90-100%, with full THnSparseD Jacobian statistical covariance +
     iteration/prior/MC-replica systematics) across all centralities, jet-pT bins, track-pT
     thresholds, and energy weights n = 1, 2.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np
import ROOT
import uproot

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

PR7_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws")
DATA_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")

sys.path.insert(0, str(PR7_WS / "plotting"))
import buildMethodologyFixedUnfoldingCache as pr7  # noqa: E402

RAW_INPUTS = {
    "OO_withPU": ("/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_lowpt05_eta2p0_cent100_merged.root", 4),
    "OO_noPU": ("/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_noPileupFilter_lowpt05_eta2p0_cent100_merged.root", 4),
    "pp": ("/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_ZeroBiasPlusForward1_lowpt05_eta2p0_merged.root", 1),
}

PROJ_OUT_DIR = DATA_WS / "projected" / "DATA_lowpt05_eta2p0_cent100"
UNF_OUT_DIR = DATA_WS / "projected" / "unfolded_DATA_pileupFilter_study"
SIGNAL_MC_DIR = DATA_WS / "projected" / "MC_responses_signal"
LEGACY_MC_DIR = DATA_WS / "projected" / "MC_responses"

OO_CENTRALITIES = [
    ("C0-30", "0–30%", 0, "native", "C0", "C1"),
    ("C30-50", "30–50%", 1, "native", "C1", "C2"),
    ("C50-90", "50–90%", 2, "native", "C2", "C3"),
    ("C90-100", "90–100%", 3, "surrogate_c4", "C4", "C4"),
]


def reset_thn(h) -> None:
    for i in range(h.GetNdimensions()):
        h.GetAxis(i).SetRange(0, 0)


def upload_to_eos(local_path: Path, dst_path: Path) -> None:
    dst_path.parent.mkdir(parents=True, exist_ok=True)
    with local_path.open("rb") as fsrc, dst_path.open("wb") as fdst:
        shutil.copyfileobj(fsrc, fdst, length=8 * 1024 * 1024)
        fdst.flush()
        os.fsync(fdst.fileno())


def verify_root_clean(path: Path) -> None:
    f = ROOT.TFile.Open(f"file://{path}", "READ")
    ok = bool(f and not f.IsZombie() and not f.TestBit(ROOT.TFile.kRecovered))
    if f:
        f.Close()
    if not ok:
        raise RuntimeError(f"Corrupt or recovered ROOT file: {path}")


def project_one_data(raw_path: str, out_path: Path, power: int, n_cent: int, n_trk: int = 5) -> None:
    raw_mtime = Path(raw_path).stat().st_mtime
    if out_path.is_file() and out_path.stat().st_size > 100_000 and out_path.stat().st_mtime >= raw_mtime:
        try:
            verify_root_clean(out_path)
            print(f"[project] Reusing up-to-date verified {out_path.name}", flush=True)
            return
        except Exception:
            out_path.unlink(missing_ok=True)

    with tempfile.TemporaryDirectory(prefix="pr7_proj_") as tmpdir:
        local_out = Path(tmpdir) / out_path.name
        macro = f'plotting/projectEEChistograms.C("{raw_path}","{local_out}",73987,{power})'
        print(f"[project] Running {PR7_WS.name}/{macro} -> {out_path.name}", flush=True)
        subprocess.run(["root", "-l", "-b", "-q", macro], cwd=str(PR7_WS), check=True)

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
        ROOT.TNamed(
            "CovarianceThresholdProjection",
            "Exact THnSparseD axis2 bin(t+1) without summing higher thresholds",
        ).Write("", ROOT.TObject.kOverwrite)
        f_upd.Close()
        f_raw.Close()

        verify_root_clean(local_out)
        upload_to_eos(local_out, out_path)
    verify_root_clean(out_path)


def extract_event_and_jet_qa(raw_path: str, is_oo: bool) -> dict:
    f = ROOT.TFile.Open(raw_path, "READ")
    nev = f.Get("nEvents")
    cov = f.Get("eventQA/eventCoverage")
    inc = f.Get("inclusiveJet")

    out = {
        "nEvents_bins": {
            "all_post_cent": float(nev.GetBinContent(1)),
            "triggered": float(nev.GetBinContent(2)),
            "pv": float(nev.GetBinContent(3)),
            "hf_coinc": float(nev.GetBinContent(4)),
            "cluster_compat": float(nev.GetBinContent(5)),
            "hbhe": float(nev.GetBinContent(6)),
            "beam_scraping": float(nev.GetBinContent(7)),
            "pileup_filter": float(nev.GetBinContent(8)),
            "vz_cut": float(nev.GetBinContent(9)),
        },
        "raw_read_events": float(cov.Integral(0, cov.GetNbinsX() + 1, 1, 1)),
        "selected_events_total": float(cov.Integral(0, cov.GetNbinsX() + 1, 4, 4)),
    }
    if is_oo:
        # eventQA/eventActivity axis 0 stores exact double-precision hiBin (0..199):
        # 0-59 (0-30%), 60-99 (30-50%), 100-179 (50-90%), 180-199 (90-100%)
        act = f.Get("eventQA/eventActivity")
        reset_thn(act)
        h_hibin = act.Projection(0, "E")
        h_hibin.SetDirectory(0)
        ax_x = h_hibin.GetXaxis()
        cent_slices = [
            ("C0-30", 0.0, 59.0, 0.01, 29.99),
            ("C30-50", 60.0, 99.0, 30.01, 49.99),
            ("C50-90", 100.0, 179.0, 50.01, 89.99),
            ("C90-100", 180.0, 199.0, 90.01, 99.99),
        ]
        ev_by_c = {}
        jet_by_c = {}
        for ctag, hlo, hhi, clo, chi in cent_slices:
            bx1 = ax_x.FindBin(hlo)
            bx2 = ax_x.FindBin(hhi)
            ev_by_c[ctag] = float(h_hibin.Integral(bx1, bx2))

            reset_thn(inc)
            ax_c = inc.GetAxis(4)
            ax_c.SetRange(ax_c.FindBin(clo), ax_c.FindBin(chi))
            hp = inc.Projection(0, "E")
            hp.SetDirectory(0)
            jcounts = {}
            for jb in pr7.REPORTED_JBINS:
                jlo, jhi = pr7.JET_EDGES[jb], pr7.JET_EDGES[jb + 1]
                b1 = hp.GetXaxis().FindBin(jlo + 1e-3)
                b2 = hp.GetXaxis().FindBin(jhi - 1e-3)
                jcounts[f"J{jb}"] = float(hp.Integral(b1, b2))
            jet_by_c[ctag] = jcounts
        out["selected_events_by_centrality"] = ev_by_c
        out["selected_jets_by_centrality"] = jet_by_c
    else:
        reset_thn(inc)
        hp = inc.Projection(0, "E")
        hp.SetDirectory(0)
        jcounts = {}
        for jb in pr7.REPORTED_JBINS:
            jlo, jhi = pr7.JET_EDGES[jb], pr7.JET_EDGES[jb + 1]
            b1 = hp.GetXaxis().FindBin(jlo + 1e-3)
            b2 = hp.GetXaxis().FindBin(jhi - 1e-3)
            jcounts[f"J{jb}"] = float(hp.Integral(b1, b2))
        out["selected_jets_by_centrality"] = {"C-1-100": jcounts}

    f.Close()
    return out


def main() -> None:
    t0 = time.time()
    PROJ_OUT_DIR.mkdir(parents=True, exist_ok=True)
    UNF_OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Step 1: Project all 3 merged files for n=1 and n=2 using PR #7 projectEEChistograms.C
    projected_paths: dict[tuple[str, int], Path] = {}
    for key, (raw_path, n_cent) in RAW_INPUTS.items():
        for power in (1, 2):
            stem = {
                "OO_withPU": f"OO_withPileupFilter_DATA_n{power}_projected.root",
                "OO_noPU": f"OO_noPileupFilter_DATA_n{power}_projected.root",
                "pp": f"ppZB_lowpt05_eta2p0_DATA_n{power}_projected.root",
            }[key]
            out_p = PROJ_OUT_DIR / stem
            project_one_data(raw_path, out_p, power, n_cent=n_cent, n_trk=5)
            projected_paths[(key, power)] = out_p

    # Extract event & jet yield QA directly from the 3 raw merged files
    print("[unfold] Extracting event & jet yield QA across centralities...", flush=True)
    qa_summary = {
        "OO_withPU": extract_event_and_jet_qa(RAW_INPUTS["OO_withPU"][0], is_oo=True),
        "OO_noPU": extract_event_and_jet_qa(RAW_INPUTS["OO_noPU"][0], is_oo=True),
        "pp": extract_event_and_jet_qa(RAW_INPUTS["pp"][0], is_oo=False),
    }

    # Step 2: Open projected DATA and PR #7 Native Subevent=0 MC signal responses
    old_npz = np.load(str(DATA_WS / "projected/unfolded_DATA/lowpt_data_unfolding_bundle.npz"))
    dr_edges = old_npz["dr_edges"].copy()
    dr_w = np.diff(dr_edges)

    data_uproot = {k: uproot.open(str(p)) for k, p in projected_paths.items()}
    sig_mc = {}
    inc_mc = {}
    for sys_name in ("OO", "pp"):
        for prior in ("dataMatched", "pythiaPrior"):
            for pwr in (1, 2):
                sig_mc[(sys_name, prior, pwr)] = uproot.open(
                    str(SIGNAL_MC_DIR / f"{sys_name}_lowpt_wgen_{prior}_n{pwr}.root")
                )
                inc_mc[(sys_name, prior, pwr)] = uproot.open(
                    str(LEGACY_MC_DIR / f"{sys_name}_lowpt_wgen_{prior}_n{pwr}.root")
                )
    f_1d = uproot.open(str(LEGACY_MC_DIR / "MC_1Dresponse_and_inclusiveJet_projections.root"))

    # Compute 1D data-driven truth-prior variation weights
    def compute_1d_prior_weights(dset_key: str, c_idx: int, sys_name: str, mc_ctag_1d: str) -> np.ndarray:
        f_d = data_uproot[(dset_key, 1)]
        k_d = f"inclusiveJet/inclusiveJetPt_C{c_idx}"
        k_py = f"inclusiveJetPt_{sys_name}_pythiaPrior_{mc_ctag_1d}"
        k_r1d = f"oneDimJetPtResp_{sys_name}_pythiaPrior_{mc_ctag_1d}"
        if k_d not in f_d or k_py not in f_1d or k_r1d not in f_1d:
            return np.ones(pr7.N_JET, dtype=float)
        obs_5gev = f_d[k_d].values()
        ehi = f_d[k_d].axis(0).edges()[1:]
        elo = f_d[k_d].axis(0).edges()[:-1]
        obs_11 = np.zeros(pr7.N_JET, dtype=float)
        for jb in range(2, pr7.N_JET):
            m = (elo >= pr7.JET_EDGES[jb] - 1e-3) & (ehi <= pr7.JET_EDGES[jb + 1] + 1e-3)
            obs_11[jb] = float(np.sum(obs_5gev[m]))
        M1d = f_1d[k_r1d].values().copy()
        M1d[:2, :] = 0.0
        T1d = np.maximum(M1d.sum(axis=0), 1e-12)
        u1d = pr7.bayes_unfold_1d(M1d, T1d, obs_11, n_iter=4)
        # Re-normalize relative to dataMatched vs pythiaPrior ratio on reported bins
        k_dm = f"oneDimJetPtResp_{sys_name}_dataMatched_{mc_ctag_1d}"
        T1d_dm = np.maximum(f_1d[k_dm].values().sum(axis=0), 1e-12)
        u_norm = u1d / max(float(np.sum(u1d[3:8])), 1e-30)
        dm_norm = T1d_dm / max(float(np.sum(T1d_dm[3:8])), 1e-30)
        w = np.ones(pr7.N_JET, dtype=float)
        for jb in range(2, 9):
            if dm_norm[jb] > 0 and u_norm[jb] > 0:
                w[jb] = np.clip(u_norm[jb] / dm_norm[jb], 0.25, 4.0)
        return w

    npz_out: dict[str, np.ndarray] = {
        "dr_edges": dr_edges,
        "jet_edges": pr7.JET_EDGES,
    }
    summary: dict = {
        "pipeline_id": "PR7_PRE_UNFOLDING_MIXED_CONE_NATIVE_SUBEVENT0_PILEUP_FILTER_STUDY",
        "pr7_worktree": str(PR7_WS),
        "inputs_sha256": {
            k: pr7.sha256_file(Path(p)) for k, (p, _) in RAW_INPUTS.items()
        },
        "qa": qa_summary,
        "shifts_noPU_vs_withPU": {},
    }

    # Unfold pp first (shared reference denominator for OO_withPU/pp and OO_noPU/pp)
    print("[unfold] Unfolding pp ZeroBias reference (n=1, 2; all 5 track thresholds)...", flush=True)
    w1d_pp = compute_1d_prior_weights("pp", 0, "pp", "C-1-100")
    for power in (1, 2):
        f_pp_dm = sig_mc[("pp", "dataMatched", power)]
        f_pp_py = sig_mc[("pp", "pythiaPrior", power)]
        for t_idx, _, t_tag in pr7.TRACK_SPECS:
            Ad_pp_dm, Adv_pp_dm, T2_pp_dm, T2v_pp_dm, _ = pr7.extract_diag_mc(f_pp_dm, f"C0T{t_idx}")
            Ad_pp_py, Adv_pp_py, T2_pp_py, T2v_pp_py, _ = pr7.extract_diag_mc(f_pp_py, f"C0T{t_idx}")
            Ad_dm, Adv_dm, T2_dm, T2v_dm = pr7.construct_pure_signal_response(
                False, "NATIVE_VACUUM_PP_MC", Ad_pp_dm, Adv_pp_dm, T2_pp_dm, T2v_pp_dm,
                Ad_pp_dm, Adv_pp_dm, T2_pp_dm, T2v_pp_dm,
            )
            Ad_py, _, T2_py, _ = pr7.construct_pure_signal_response(
                False, "NATIVE_VACUUM_PP_MC", Ad_pp_py, Adv_pp_py, T2_pp_py, T2v_pp_py,
                Ad_pp_py, Adv_pp_py, T2_pp_py, T2v_pp_py,
            )
            Ad_t1d, _, T2_t1d, _ = pr7.reweight_response_truth_prior(Ad_dm, Adv_dm, T2_dm, T2v_dm, w1d_pp)

            dch = pr7.load_data_channel(data_uproot[("pp", power)], 0, t_idx, dr_w, strict_positivity=False)
            u2_nom, cov_u_nom, _ = pr7.compute_unfolded_jacobian_and_cov(
                Ad_dm, T2_dm, dch["s_reco2_counts"], dch["cov_pre"], dr_w, n_iter=5, jbins=pr7.ANALYSIS_JBINS
            )
            u2_n4 = pr7.bayes_unfold_diag(Ad_dm, T2_dm, dch["s_reco2_counts"], n_iter=4)
            u2_n6 = pr7.bayes_unfold_diag(Ad_dm, T2_dm, dch["s_reco2_counts"], n_iter=6)
            u2_py = pr7.bayes_unfold_diag(Ad_py, T2_py, dch["s_reco2_counts"], n_iter=5)
            u2_t1d = pr7.bayes_unfold_diag(Ad_t1d, T2_t1d, dch["s_reco2_counts"], n_iter=5)
            q_mc_reps, _ = pr7.run_mc_replicas_and_coupled_refold_cov(
                Ad_dm, Adv_dm, T2_dm, T2v_dm, dch["s_reco2_counts"], dr_w,
                n_rep=150, n_iter=5, seed=30000 + 1000 * power + 100 * t_idx,
            )
            for jb in pr7.ANALYSIS_JBINS:
                base = f"pp__C-1-100__n{power}__{t_tag}__J{jb}"
                q_nom, cov_q, _ = pr7.normalize_on_win(u2_nom[jb] / dr_w, cov_u_nom[jb], dr_w)
                q_stat = np.sqrt(np.maximum(0.0, np.diag(cov_q)))
                q_n4, _, _ = pr7.normalize_on_win(u2_n4[jb] / dr_w, None, dr_w)
                q_n6, _, _ = pr7.normalize_on_win(u2_n6[jb] / dr_w, None, dr_w)
                q_py, _, _ = pr7.normalize_on_win(u2_py[jb] / dr_w, None, dr_w)
                q_t1d, _, _ = pr7.normalize_on_win(u2_t1d[jb] / dr_w, None, dr_w)
                s_iter = np.maximum(np.abs(q_n4 - q_nom), np.abs(q_n6 - q_nom))
                s_prior = np.maximum(np.abs(q_py - q_nom), np.abs(q_t1d - q_nom))
                s_mc = np.std(q_mc_reps[jb], axis=0, ddof=1)
                s_tot = np.sqrt(s_iter ** 2 + s_prior ** 2 + s_mc ** 2)
                q_sub_unc, _, _ = pr7.normalize_on_win(dch["s_reco2_d"][jb], None, dr_w)

                npz_out[f"q_fix__{base}"] = q_nom
                npz_out[f"q_fix_stat__{base}"] = q_stat
                npz_out[f"q_fix_syst__{base}"] = s_tot
                npz_out[f"q_uncorr_sub__{base}"] = q_sub_unc
                npz_out[f"raw_d__{base}"] = dch["raw2_d"][jb]
                npz_out[f"bmix_d__{base}"] = dch["bmix2_d"][jb]

    # Unfold OO_withPU and OO_noPU identically across all 4 centralities
    for dset_key in ("OO_withPU", "OO_noPU"):
        print(f"[unfold] Unfolding {dset_key} across C0-30, C30-50, C50-90, C90-100...", flush=True)
        for ctag, clabel, c_idx, mode_kind, mc_tag_sig, _ in OO_CENTRALITIES:
            mc_ctag_1d = ctag if ctag != "C90-100" else "C50-90"
            w1d_oo = compute_1d_prior_weights(dset_key, c_idx, "OO", mc_ctag_1d)
            for power in (1, 2):
                f_pp_dm = sig_mc[("pp", "dataMatched", power)]
                f_pp_py = sig_mc[("pp", "pythiaPrior", power)]
                if mode_kind == "native":
                    f_oo_dm = sig_mc[("OO", "dataMatched", power)]
                    f_oo_py = sig_mc[("OO", "pythiaPrior", power)]
                    rmode = "NATIVE_SUBEVENT0_MC"
                else:
                    f_oo_dm = inc_mc[("OO", "dataMatched", power)]
                    f_oo_py = inc_mc[("OO", "pythiaPrior", power)]
                    rmode = "COLLINEAR_ANCHORED_SURROGATE_FROM_INCLUSIVE_SUBEVENT2_MC"

                for t_idx, _, t_tag in pr7.TRACK_SPECS:
                    Ad_pp_dm, Adv_pp_dm, T2_pp_dm, T2v_pp_dm, _ = pr7.extract_diag_mc(f_pp_dm, f"C0T{t_idx}")
                    Ad_pp_py, Adv_pp_py, T2_pp_py, T2v_pp_py, _ = pr7.extract_diag_mc(f_pp_py, f"C0T{t_idx}")
                    Ad_s_dm, Adv_s_dm, T2_s_dm, T2v_s_dm, _ = pr7.extract_diag_mc(f_oo_dm, f"{mc_tag_sig}T{t_idx}")
                    Ad_s_py, Adv_s_py, T2_s_py, T2v_s_py, _ = pr7.extract_diag_mc(f_oo_py, f"{mc_tag_sig}T{t_idx}")

                    Ad_dm, Adv_dm, T2_dm, T2v_dm = pr7.construct_pure_signal_response(
                        True, rmode, Ad_s_dm, Adv_s_dm, T2_s_dm, T2v_s_dm,
                        Ad_pp_dm, Adv_pp_dm, T2_pp_dm, T2v_pp_dm,
                    )
                    Ad_py, _, T2_py, _ = pr7.construct_pure_signal_response(
                        True, rmode, Ad_s_py, Adv_s_py, T2_s_py, T2v_s_py,
                        Ad_pp_py, Adv_pp_py, T2_pp_py, T2v_pp_py,
                    )
                    Ad_t1d, _, T2_t1d, _ = pr7.reweight_response_truth_prior(Ad_dm, Adv_dm, T2_dm, T2v_dm, w1d_oo)

                    dch = pr7.load_data_channel(data_uproot[(dset_key, power)], c_idx, t_idx, dr_w, strict_positivity=False)
                    u2_nom, cov_u_nom, _ = pr7.compute_unfolded_jacobian_and_cov(
                        Ad_dm, T2_dm, dch["s_reco2_counts"], dch["cov_pre"], dr_w, n_iter=5, jbins=pr7.ANALYSIS_JBINS
                    )
                    u2_n4 = pr7.bayes_unfold_diag(Ad_dm, T2_dm, dch["s_reco2_counts"], n_iter=4)
                    u2_n6 = pr7.bayes_unfold_diag(Ad_dm, T2_dm, dch["s_reco2_counts"], n_iter=6)
                    u2_py = pr7.bayes_unfold_diag(Ad_py, T2_py, dch["s_reco2_counts"], n_iter=5)
                    u2_t1d = pr7.bayes_unfold_diag(Ad_t1d, T2_t1d, dch["s_reco2_counts"], n_iter=5)
                    q_mc_reps, _ = pr7.run_mc_replicas_and_coupled_refold_cov(
                        Ad_dm, Adv_dm, T2_dm, T2v_dm, dch["s_reco2_counts"], dr_w,
                        n_rep=150, n_iter=5, seed=40000 + 1000 * power + 100 * t_idx + c_idx,
                    )
                    for jb in pr7.ANALYSIS_JBINS:
                        base = f"{dset_key}__{ctag}__n{power}__{t_tag}__J{jb}"
                        q_nom, cov_q, _ = pr7.normalize_on_win(u2_nom[jb] / dr_w, cov_u_nom[jb], dr_w)
                        q_stat = np.sqrt(np.maximum(0.0, np.diag(cov_q)))
                        q_n4, _, _ = pr7.normalize_on_win(u2_n4[jb] / dr_w, None, dr_w)
                        q_n6, _, _ = pr7.normalize_on_win(u2_n6[jb] / dr_w, None, dr_w)
                        q_py, _, _ = pr7.normalize_on_win(u2_py[jb] / dr_w, None, dr_w)
                        q_t1d, _, _ = pr7.normalize_on_win(u2_t1d[jb] / dr_w, None, dr_w)
                        s_iter = np.maximum(np.abs(q_n4 - q_nom), np.abs(q_n6 - q_nom))
                        s_prior = np.maximum(np.abs(q_py - q_nom), np.abs(q_t1d - q_nom))
                        s_mc = np.std(q_mc_reps[jb], axis=0, ddof=1)
                        s_tot = np.sqrt(s_iter ** 2 + s_prior ** 2 + s_mc ** 2)
                        q_sub_unc, _, _ = pr7.normalize_on_win(dch["s_reco2_d"][jb], None, dr_w)

                        npz_out[f"q_fix__{base}"] = q_nom
                        npz_out[f"q_fix_stat__{base}"] = q_stat
                        npz_out[f"q_fix_syst__{base}"] = s_tot
                        npz_out[f"q_uncorr_sub__{base}"] = q_sub_unc
                        npz_out[f"raw_d__{base}"] = dch["raw2_d"][jb]
                        npz_out[f"bmix_d__{base}"] = dch["bmix2_d"][jb]

    # Step 3: Tabulate quantitative shifts (OO_noPU / OO_withPU - 1) across all bins
    for power in (1, 2):
        for _, _, t_tag in pr7.TRACK_SPECS:
            skey = f"n{power}_{t_tag}"
            summary["shifts_noPU_vs_withPU"][skey] = {}
            for ctag, _, _, _, _, _ in OO_CENTRALITIES:
                summary["shifts_noPU_vs_withPU"][skey][ctag] = {}
                for jb in pr7.REPORTED_JBINS:
                    qw = npz_out[f"q_fix__OO_withPU__{ctag}__n{power}__{t_tag}__J{jb}"]
                    qn = npz_out[f"q_fix__OO_noPU__{ctag}__n{power}__{t_tag}__J{jb}"]
                    qp = npz_out[f"q_fix__pp__C-1-100__n{power}__{t_tag}__J{jb}"]
                    rel_pct = 100.0 * (qn - qw) / np.maximum(qw, 1e-30)
                    rms_win = float(np.sqrt(np.mean(rel_pct[pr7.WIN] ** 2)))
                    col_pct = float(np.mean(rel_pct[pr7.REG_COL]))
                    mid_pct = float(np.mean(rel_pct[pr7.REG_MID]))
                    wid_pct = float(np.mean(rel_pct[pr7.REG_WID]))
                    rw_wid = float(np.mean((qw / np.maximum(qp, 1e-30))[pr7.REG_WID]))
                    rn_wid = float(np.mean((qn / np.maximum(qp, 1e-30))[pr7.REG_WID]))
                    summary["shifts_noPU_vs_withPU"][skey][ctag][f"J{jb}"] = {
                        "rms_pct_on_win": round(rms_win, 4),
                        "collinear_shift_pct": round(col_pct, 4),
                        "mid_shift_pct": round(mid_pct, 4),
                        "wide_shift_pct": round(wid_pct, 4),
                        "OO_withPU_over_pp_wide": round(rw_wid, 4),
                        "OO_noPU_over_pp_wide": round(rn_wid, 4),
                    }

    npz_path = UNF_OUT_DIR / "pileup_filter_unfolded_bundle.npz"
    json_path = UNF_OUT_DIR / "pileup_filter_summary.json"
    with tempfile.TemporaryDirectory(prefix="pr7_npz_") as tmpd:
        tmp_npz = Path(tmpd) / npz_path.name
        np.savez_compressed(str(tmp_npz), **npz_out)
        upload_to_eos(tmp_npz, npz_path)
    json_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(
        f"[unfold] DONE in {time.time() - t0:.1f}s -> {npz_path} ({npz_path.stat().st_size / 1e6:.2f} MB)",
        flush=True,
    )


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
