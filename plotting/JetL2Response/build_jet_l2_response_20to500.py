#!/usr/bin/env python3
"""Build post-L2Relative matched jet mean response (mu) and resolution (sigma)
across 20 <= p_{T,jet}^{gen} <= 500 GeV (48 bins of 10 GeV) for Run-3 OOMC
(0-100%, 0-30%, 30-50%, 50-90%, 90-100%) and ppMC (inclusive).
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import time

import ROOT

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
SCRATCH = Path(__file__).resolve().parents[2] / "projected" / "final_signoff_eta1p6"
SRC_CXX = SCRATCH / "compute_jet_l2_response_20to500.cxx"
BIN = Path("/tmp/compute_jet_l2_response_20to500")

OO_LIST = Path("/eos/user/j/jvelazqu/Foresting/OOMC/OOMC_QCD_dijet_pThat15_OO4cProd_prod_v1.txt")
PP_LIST = Path("/eos/user/j/jvelazqu/Foresting/ppMC/ppMC_QCD_pThat15to1200_PPrefProd_prod_v1.txt")

OUT_OO_ROOT = SCRATCH / "jetQA_20to500_numerical_OO.root"
OUT_PP_ROOT = SCRATCH / "jetQA_20to500_numerical_pp.root"
OUT_JSON = SCRATCH / "jetQA_20to500_summary.json"

N_BINS = 48
PT_MIN = 20.0
PT_MAX = 500.0
PT_STEP = 10.0


def ensure_binary() -> None:
    if BIN.exists() and BIN.stat().st_mtime >= SRC_CXX.stat().st_mtime:
        return
    cflags = subprocess.check_output(["root-config", "--cflags"], text=True).strip().split()
    libs = subprocess.check_output(["root-config", "--libs"], text=True).strip().split()
    srcs = [
        str(REPO / "src/ForestReader.cxx"),
        str(REPO / "src/HighForestReader.cxx"),
        str(REPO / "src/JetCorrector.cxx"),
        str(REPO / "src/Run3JetSelection.cxx"),
    ]
    cmd = ["g++", "-O2", "-g", "-Wall", "-Ddevelopment", f"-I{REPO}"] + cflags + [str(SRC_CXX)] + srcs + libs + ["-o", str(BIN)]
    subprocess.check_call(cmd, cwd=str(REPO))


def make_stratified_sublist(src_list: Path, n_select: int, dst_list: Path) -> int:
    lines = [ln.strip() for ln in src_list.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
    if n_select >= len(lines):
        selected = lines
    else:
        step = len(lines) / float(n_select)
        selected = [lines[min(int(round(i * step)), len(lines) - 1)] for i in range(n_select)]
        # Deduplicate while preserving order
        seen = set()
        selected = [x for x in selected if not (x in seen or seen.add(x))]
    dst_list.write_text("\n".join(selected) + "\n")
    return len(selected)


def run_worker(args: tuple[str, str, int, int, str]) -> tuple[str, str]:
    sys_name, list_path, start_idx, end_idx, out_root = args
    cmd = [str(BIN), "--scan", sys_name, list_path, str(start_idx), str(end_idx), "10.0", "1", out_root]
    res = subprocess.run(cmd, cwd=str(REPO), capture_output=True, text=True, check=True)
    return out_root, res.stdout.strip()


def merge_and_fit(
    sys_name: str,
    shard_files: list[str],
    channels: list[str],
    out_root_path: Path,
    write_top_level_alias: str | None = None,
) -> dict:
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)

    # Accumulate histograms across shards
    acc_hists: dict[str, list[ROOT.TH1D]] = {ch: [] for ch in channels}
    acc_fine: dict[str, list[ROOT.TH1D]] = {ch: [] for ch in channels}
    read_events = 0
    kept_events = 0

    for idx_f, sf in enumerate(shard_files):
        tf = ROOT.TFile.Open(sf, "READ")
        if not tf or tf.IsZombie():
            raise RuntimeError(f"Corrupt shard file: {sf}")
        hec = tf.Get("eventCounts")
        read_events += int(round(hec.GetBinContent(1)))
        kept_events += int(round(hec.GetBinContent(2)))
        for ch in channels:
            for b in range(N_BINS):
                h = tf.Get(f"{ch}_pt_{b}")
                hf = tf.Get(f"{ch}_ptfine_{b}")
                if idx_f == 0:
                    hc = h.Clone(f"{ch}_pt_{b}")
                    hc.SetDirectory(0)
                    acc_hists[ch].append(hc)
                    hfc = hf.Clone(f"{ch}_ptfine_{b}")
                    hfc.SetDirectory(0)
                    acc_fine[ch].append(hfc)
                else:
                    acc_hists[ch][b].Add(h)
                    acc_fine[ch][b].Add(hf)
        tf.Close()

    fout = ROOT.TFile.Open(str(out_root_path), "RECREATE")
    ROOT.TNamed("gen_pt_range_GeV", "20--500 GeV (48 bins of 10 GeV)").Write()
    ROOT.TNamed(
        "fit_definition",
        "Gaussian chi-square fit (ROOT QSN0R) on stored weighted reco/gen response: "
        "0.75 <= reco/gen <= 1.50 in [20,30] GeV (above HiForest rawpt>=15 GeV floor) and "
        "0.50 <= reco/gen <= 1.50 in [30,500] GeV.",
    ).Write()
    ROOT.TNamed("source_events", f"read={read_events}, kept={kept_events}, shards={len(shard_files)}").Write()

    summary_out: dict[str, dict] = {}

    for ch in channels:
        h_mu = ROOT.TH1D("mu_native_fit_summary", "", N_BINS, PT_MIN, PT_MAX)
        h_mu.SetDirectory(0)
        h_mu.Sumw2()
        h_sg = ROOT.TH1D("sigma_native_fit_summary", "", N_BINS, PT_MIN, PT_MAX)
        h_sg.SetDirectory(0)
        h_sg.Sumw2()

        g_mu = ROOT.TGraphErrors()
        g_mu.SetName("mu_original_graph")
        g_sg = ROOT.TGraphErrors()
        g_sg.SetName("sigma_original_graph")

        pts, lows, highs, mus, mu_errs, sigs, sig_errs, chi2_ndfs = [], [], [], [], [], [], [], []

        for b in range(N_BINS):
            lo = PT_MIN + b * PT_STEP
            hi = lo + PT_STEP
            center = 0.5 * (lo + hi)
            # In [20, 30] GeV, HiForest rawpt >= 15 GeV corresponds to recoPt >= ~17.8 GeV (17.8/24 = 0.74),
            # so fitting [0.75, 1.50] avoids artificial skim-threshold cliff truncation; all bins >= 30 GeV use [0.50, 1.50].
            fit_low = 0.75 if b == 0 else 0.50
            fit_high = 1.50

            h_resp = acc_hists[ch][b]
            fn = ROOT.TF1(f"fit_{ch}_{b}", "gaus", fit_low, fit_high)
            # Seed near peak for numerical stability
            fn.SetParameters(h_resp.GetMaximum(), 1.0, 0.12)
            res = h_resp.Fit(fn, "QSN0R", "", fit_low, fit_high)
            status = int(res)
            cov_status = res.CovMatrixStatus() if res.Get() else -1
            if status != 0 or not res.Get():
                raise RuntimeError(f"Fit failed for {ch} bin [{lo},{hi}]: status={status}, cov={cov_status}")

            mu = float(res.Parameter(1))
            mu_err = float(res.ParError(1))
            sigma = abs(float(res.Parameter(2)))
            sigma_err = float(res.ParError(2))
            ndf = int(res.Ndf())
            chi2 = float(res.Chi2())
            if not (math.isfinite(mu) and math.isfinite(sigma) and mu_err > 0 and sigma_err > 0 and sigma > 0):
                raise RuntimeError(f"Invalid fit parameters for {ch} bin [{lo},{hi}]")

            h_mu.SetBinContent(b + 1, mu)
            h_mu.SetBinError(b + 1, mu_err)
            h_sg.SetBinContent(b + 1, sigma)
            h_sg.SetBinError(b + 1, sigma_err)

            ip = g_mu.GetN()
            g_mu.SetPoint(ip, center, mu)
            g_mu.SetPointError(ip, 0.5 * PT_STEP, mu_err)
            g_sg.SetPoint(ip, center, sigma)
            g_sg.SetPointError(ip, 0.5 * PT_STEP, sigma_err)

            pts.append(center)
            lows.append(lo)
            highs.append(hi)
            mus.append(mu)
            mu_errs.append(mu_err)
            sigs.append(sigma)
            sig_errs.append(sigma_err)
            chi2_ndfs.append(chi2 / max(ndf, 1))

        d_ch = fout.mkdir(ch)
        d_ch.cd()
        h_mu.Write("mu_native_fit_summary")
        h_sg.Write("sigma_native_fit_summary")
        g_mu.Write("mu_original_graph")
        g_sg.Write("sigma_original_graph")
        d_src = d_ch.mkdir("source_distributions")
        d_src.cd()
        for b in range(N_BINS):
            acc_hists[ch][b].Write(f"pt_{b}")
            acc_fine[ch][b].Write(f"ptfine_{b}")

        if write_top_level_alias == ch:
            fout.cd()
            h_mu.Write("mu_native_fit_summary")
            h_sg.Write("sigma_native_fit_summary")
            g_mu.Write("mu_original_graph")
            g_sg.Write("sigma_original_graph")

        summary_out[ch] = {
            "n_points": len(pts),
            "pt": pts,
            "low": lows,
            "high": highs,
            "mu": mus,
            "mu_err": mu_errs,
            "sigma": sigs,
            "sigma_err": sig_errs,
            "chi2_over_ndf": chi2_ndfs,
            "read_events": read_events,
            "kept_events": kept_events,
        }
        print(
            f"[{ch}] {len(pts)} valid bins (20..500 GeV) | "
            f"[20-30]: mu={mus[0]:.4f}+-{mu_errs[0]:.4f}, sig={sigs[0]:.4f} | "
            f"[30-40]: mu={mus[1]:.4f}+-{mu_errs[1]:.4f}, sig={sigs[1]:.4f} | "
            f"[50-60]: mu={mus[3]:.4f}+-{mu_errs[3]:.4f}, sig={sigs[3]:.4f} | "
            f"[100-110]: mu={mus[8]:.4f}, sig={sigs[8]:.4f} | "
            f"[490-500]: mu={mus[-1]:.4f}+-{mu_errs[-1]:.4f}, sig={sigs[-1]:.4f}"
        )

    fout.Write()
    fout.Close()
    return summary_out


def main() -> None:
    t0 = time.time()
    ensure_binary()

    with tempfile.TemporaryDirectory(prefix="jet_l2_20to500_") as tmpdir:
        tmp = Path(tmpdir)
        oo_sub = tmp / "oo_files.txt"
        pp_sub = tmp / "pp_files.txt"

        # 48 OOMC files (~6.0M events, 12x old 4-file sample) & 64 ppMC files (~21M events)
        n_oo = make_stratified_sublist(OO_LIST, 48, oo_sub)
        n_pp = make_stratified_sublist(PP_LIST, 64, pp_sub)
        print(f"Selected stratified HiForest subsets: OOMC={n_oo} files, ppMC={n_pp} files")

        tasks: list[tuple[str, str, int, int, str]] = []
        oo_shards: list[str] = []
        pp_shards: list[str] = []

        oo_chunk = 3
        for idx, s in enumerate(range(0, n_oo, oo_chunk)):
            out_s = str(tmp / f"oo_shard_{idx:03d}.root")
            oo_shards.append(out_s)
            tasks.append(("OO", str(oo_sub), s, min(s + oo_chunk, n_oo), out_s))

        pp_chunk = 4
        for idx, s in enumerate(range(0, n_pp, pp_chunk)):
            out_s = str(tmp / f"pp_shard_{idx:03d}.root")
            pp_shards.append(out_s)
            tasks.append(("pp", str(pp_sub), s, min(s + pp_chunk, n_pp), out_s))

        print(f"Launching {len(tasks)} parallel C++ scan shards across 16 workers...")
        with ProcessPoolExecutor(max_workers=16) as pool:
            futs = [pool.submit(run_worker, t) for t in tasks]
            for i, fut in enumerate(as_completed(futs), 1):
                out_f, msg = fut.result()
                if i % 8 == 0 or i == len(tasks):
                    print(f"  [{i}/{len(tasks)}] {msg}")

        oo_summary = merge_and_fit(
            "OO",
            oo_shards,
            ["OO_integrated_0_100", "OO_C0_30", "OO_C30_50", "OO_C50_90", "OO_C90_100"],
            OUT_OO_ROOT,
        )
        pp_summary = merge_and_fit(
            "pp",
            pp_shards,
            ["pp_inclusive"],
            OUT_PP_ROOT,
            write_top_level_alias="pp_inclusive",
        )

    combined = {
        "schema": "run3_l2relative_matched_jet_response_20to500GeV_v1",
        "gen_pt_range_GeV": [20.0, 500.0],
        "bin_width_GeV": 10.0,
        "n_bins": 48,
        "min_reco_pt_GeV": 10.0,
        "jet_eta_cut": 1.6,
        "channels": {**oo_summary, **pp_summary},
    }
    OUT_JSON.write_text(json.dumps(combined, indent=2))
    print(f"Saved {OUT_OO_ROOT}, {OUT_PP_ROOT}, and {OUT_JSON} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
