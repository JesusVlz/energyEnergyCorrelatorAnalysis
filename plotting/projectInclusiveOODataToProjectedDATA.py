#!/usr/bin/env python3
"""Project 1-bin centrality-unselected (noCentSel, C0 = [0, 100]) OO DATA files
directly from our existing merged THnSparse ROOT files in data/OO/ into projected/DATA/,
and verify exact mathematical equivalence against summing the unnormalized 4-bin
projections (C0 + C1 + C2 + C3) + pr7.load_data_channel compatibility.
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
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

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
PR7_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws")
RAW_DIR = REPO / "data"
OUT_DIR = REPO / "projected" / "DATA"
BITMASK = 73987

OO_INCLUSIVE_DATASETS = [
    (
        "OO_eta1p6_withPU_noCentSel",
        "OO/OODATA_lowpt05_eta1p6_cent100_merged.root",
        "OO_DATA_lowpt05_eta1p6_withPileupFilter_noCentSel",
        "OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100",
        1.6,
        "withPileupFilter",
        "OO 2025 DATA 1-bin centrality-unselected (C0 = 0-100%, |eta_jet| < 1.6, pT_trk >= 0.5 GeV, With PileupFilter)",
    ),
    (
        "OO_eta1p6_noPU_noCentSel",
        "OO/OODATA_noPileupFilter_lowpt05_eta1p6_cent100_merged.root",
        "OO_DATA_lowpt05_eta1p6_noPileupFilter_noCentSel",
        "OO_DATA_lowpt05_eta1p6_noPileupFilter_cent0to100",
        1.6,
        "noPileupFilter",
        "OO 2025 DATA 1-bin centrality-unselected (C0 = 0-100%, |eta_jet| < 1.6, pT_trk >= 0.5 GeV, Without PileupFilter)",
    ),
    (
        "OO_eta2p0_withPU_noCentSel",
        "OO/OODATA_lowpt05_eta2p0_cent100_merged.root",
        "OO_DATA_lowpt05_eta2p0_withPileupFilter_noCentSel",
        "OO_DATA_lowpt05_eta2p0_withPileupFilter_cent0to100",
        2.0,
        "withPileupFilter",
        "OO 2025 DATA 1-bin centrality-unselected (C0 = 0-100%, |eta_jet| < 2.0, pT_trk >= 0.5 GeV, With PileupFilter)",
    ),
    (
        "OO_eta2p0_noPU_noCentSel",
        "OO/OODATA_noPileupFilter_lowpt05_eta2p0_cent100_merged.root",
        "OO_DATA_lowpt05_eta2p0_noPileupFilter_noCentSel",
        "OO_DATA_lowpt05_eta2p0_noPileupFilter_cent0to100",
        2.0,
        "noPileupFilter",
        "OO 2025 DATA 1-bin centrality-unselected (C0 = 0-100%, |eta_jet| < 2.0, pT_trk >= 0.5 GeV, Without PileupFilter)",
    ),
]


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


def project_one_inclusive(task: tuple) -> dict:
    import ROOT
    import uproot

    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)

    key, raw_rel, out_stem, split_stem, jet_eta, pu_mode, desc, power = task
    raw_path = RAW_DIR / raw_rel
    split_proj_path = OUT_DIR / f"{split_stem}_n{power}_projected.root"
    out_name = f"{out_stem}_n{power}_projected.root"
    out_path = OUT_DIR / out_name

    if not raw_path.is_file():
        raise FileNotFoundError(f"Missing raw merged file: {raw_path}")
    if not split_proj_path.is_file():
        raise FileNotFoundError(f"Missing 4-bin split reference file: {split_proj_path}")

    t0 = time.monotonic()
    need_project = True
    if out_path.is_file() and out_path.stat().st_size > 1_000_000 and out_path.stat().st_mtime >= raw_path.stat().st_mtime:
        try:
            with uproot.open(out_path) as u_chk:
                if "JCard/CentralityBinEdges" in u_chk and "jetPtUnfoldingCovariance/jetPtUnfoldingCovariance_C0T4" in u_chk:
                    need_project = False
        except Exception:
            need_project = True

    cent_edges = [0.0, 100.0]
    cov_integrals = {}
    ev_cov_f = ROOT.TFile.Open(str(raw_path), "READ")
    ev_cov = ev_cov_f.Get("eventQA/eventCoverage")
    selected_events = int(round(ev_cov.Integral(0, ev_cov.GetNbinsX() + 1, 4, 4))) if ev_cov else 0
    outside_0_100 = int(round(ev_cov.GetBinContent(3, 1) + ev_cov.GetBinContent(4, 1))) if ev_cov else 0
    ev_cov_f.Close()

    if need_project:
        with tempfile.TemporaryDirectory(prefix=f"proj_inc_{key}_n{power}_") as tmpdir:
            local_out = Path(tmpdir) / out_name
            macro = f'plotting/projectEEChistogramsInclusiveOO.C("{raw_path}","{local_out}",{BITMASK},{power})'
            proc = subprocess.run(
                ["root", "-l", "-b", "-q", macro],
                cwd=str(REPO),
                capture_output=True,
                text=True,
            )
            if proc.returncode != 0:
                raise RuntimeError(
                    f"projectEEChistogramsInclusiveOO.C failed on {out_name} (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}"
                )

            f_raw = ROOT.TFile.Open(str(raw_path), "READ")
            h_cov = f_raw.Get("jetPtUnfoldingCovariance")
            if not h_cov:
                raise RuntimeError(f"Missing jetPtUnfoldingCovariance in {raw_path}")
            n_cent_axes = h_cov.GetAxis(3).GetNbins()
            if outside_0_100 != 0:
                raise RuntimeError(f"Unexpected non-zero events outside hiBin 0..199 in {raw_path}: {outside_0_100}")

            f_upd = ROOT.TFile.Open(str(local_out), "UPDATE")
            cov_dir = f_upd.GetDirectory("jetPtUnfoldingCovariance")
            if not cov_dir:
                cov_dir = f_upd.mkdir("jetPtUnfoldingCovariance")

            for t in range(5):
                for ax in range(h_cov.GetNdimensions()):
                    h_cov.GetAxis(ax).SetRange(0, 0)
                h_cov.GetAxis(2).SetRange(t + 1, t + 1)
                h_cov.GetAxis(3).SetRange(1, n_cent_axes)
                h_cov.GetAxis(4).SetRange(power, power)
                hp2 = h_cov.Projection(1, 0, "E")
                hp2.SetDirectory(0)
                cname = f"jetPtUnfoldingCovariance_C0T{t}"
                hp2.SetName(cname)
                cov_integrals[f"C0T{t}"] = float(hp2.Integral())
                cov_dir.cd()
                hp2.Write(cname, ROOT.TObject.kOverwrite)

            raw_jcard = f_raw.GetDirectory("JCard")
            out_jcard = f_upd.GetDirectory("JCard")
            if raw_jcard and out_jcard:
                existing_keys = {k.GetName() for k in out_jcard.GetListOfKeys()}
                best_raw_keys = {}
                for k in raw_jcard.GetListOfKeys():
                    nm = k.GetName()
                    if nm not in existing_keys:
                        if nm not in best_raw_keys or k.GetCycle() > best_raw_keys[nm].GetCycle():
                            best_raw_keys[nm] = k
                out_jcard.cd()
                for nm in sorted(best_raw_keys):
                    best_raw_keys[nm].ReadObj().Write(nm, ROOT.TObject.kOverwrite)

            f_upd.cd()
            ROOT.TNamed(
                "CovarianceThresholdProjection",
                "Exact THnSparseD axis2 bin(t+1) integrated over full Axis 3 [0, 100) without summing higher thresholds",
            ).Write("CovarianceThresholdProjection", ROOT.TObject.kOverwrite)
            ROOT.TNamed("SourceMergedDataFile", str(raw_path)).Write(
                "SourceMergedDataFile", ROOT.TObject.kOverwrite
            )
            ROOT.TNamed("ProjectedDatasetDescription", desc).Write(
                "ProjectedDatasetDescription", ROOT.TObject.kOverwrite
            )
            f_upd.Close()
            f_raw.Close()

            f_local = ROOT.TFile.Open(str(local_out), "READ")
            if not f_local or f_local.IsZombie() or f_local.TestBit(ROOT.TFile.kRecovered):
                raise RuntimeError(f"Local projected ROOT file failed integrity check: {local_out}")
            v_cent = f_local.Get("JCard/CentralityBinEdges")
            cent_edges = [round(float(v_cent.GetMatrixArray()[i]), 4) for i in range(v_cent.GetNrows())]
            if cent_edges != [0.0, 100.0]:
                raise RuntimeError(f"Expected CentralityBinEdges [0.0, 100.0] in {out_name}, got {cent_edges}")
            f_local.Close()

            upload_atomic(local_out, out_path)

    # Verify EOS POSIX readability, JCard CentralityBinEdges == [0, 100], pr7.load_data_channel,
    # AND exact unnormalized count + covariance equality vs sum(C0..C3) of the 4-bin projection!
    sys.path.insert(0, str(PR7_WS / "plotting"))
    import buildMethodologyFixedUnfoldingCache as pr7  # noqa: E402

    dr_edges = np.array([
        0.0, 0.0014720269, 0.0031607401, 0.0050980365, 0.0073205081,
        0.0098701335, 0.0127950706, 0.0161505664, 0.0200000001, 0.0244160809,
        0.0294822206, 0.0352941097, 0.0419615245, 0.0496104007, 0.0583852121,
        0.0684516994, 0.0800000007, 0.0932482429, 0.1084466621, 0.1258823296,
        0.1458845741, 0.1688312029, 0.1951556372, 0.2253550991, 0.2600000030,
        0.2997447300, 0.3453399877, 0.3976469902, 0.4576537241, 0.5264936107,
        0.6054669139, 0.6960652998, 0.8000000119,
    ])
    dr_w = np.diff(dr_edges)

    max_rel_raw_diff = 0.0
    max_rel_jm_diff = 0.0
    max_rel_bmix_diff = 0.0
    max_rel_cov_diff = 0.0
    with uproot.open(out_path) as u_inc, uproot.open(split_proj_path) as u_split:
        eos_cent = pr7.read_jcard_vector(u_inc, "CentralityBinEdges")
        if eos_cent != [0.0, 100.0]:
            raise RuntimeError(f"EOS JCard CentralityBinEdges mismatch in {out_name}: {eos_cent}")
        for t in range(5):
            ch_inc = pr7.load_data_channel(u_inc, 0, t, dr_w)
            raw_sum = np.zeros_like(ch_inc["raw2_d"])
            jm_sum = np.zeros_like(ch_inc["jm1_d"])
            bmix_sum = np.zeros_like(ch_inc["bmix2_d"])
            cov_sum = np.zeros_like(ch_inc["cov_raw"])
            for c in range(4):
                ch_c = pr7.load_data_channel(u_split, c, t, dr_w)
                raw_sum += ch_c["raw2_d"]
                jm_sum += 0.5 * (ch_c["jm1_d"] + ch_c["jm2_d"])
                bmix_sum += ch_c["bmix2_d"]
                cov_sum += ch_c["cov_raw"]
            jm_inc = 0.5 * (ch_inc["jm1_d"] + ch_inc["jm2_d"])
            rel_raw = float(np.max(np.abs(ch_inc["raw2_d"] - raw_sum)) / max(float(np.max(np.abs(raw_sum))), 1e-30))
            rel_jm = float(np.max(np.abs(jm_inc - jm_sum)) / max(float(np.max(np.abs(jm_sum))), 1e-30))
            rel_bmix = float(np.max(np.abs(ch_inc["bmix2_d"] - bmix_sum)) / max(float(np.max(np.abs(bmix_sum))), 1e-30))
            rel_cov = float(np.max(np.abs(ch_inc["cov_raw"] - cov_sum)) / max(float(np.max(np.abs(cov_sum))), 1e-30))
            max_rel_raw_diff = max(max_rel_raw_diff, rel_raw)
            max_rel_jm_diff = max(max_rel_jm_diff, rel_jm)
            max_rel_bmix_diff = max(max_rel_bmix_diff, rel_bmix)
            max_rel_cov_diff = max(max_rel_cov_diff, rel_cov)
            # Raw, Signal-Mixed (JM), and THnSparseD Covariance are untouched by StabilizeBackground() -> < 1e-12
            if max(rel_raw, rel_jm, rel_cov) > 1e-12 or rel_bmix > 5e-3:
                raise RuntimeError(
                    f"Additivity check failed in {out_name} T{t}: "
                    f"rel_raw={rel_raw:.3e}, rel_jm={rel_jm:.3e}, rel_bmix={rel_bmix:.3e}, rel_cov={rel_cov:.3e}"
                )
            if not cov_integrals:
                cov_integrals[f"C0T{t}"] = float(np.sum(ch_inc["cov_raw"]))

    dt = round(time.monotonic() - t0, 2)
    sz = out_path.stat().st_size
    sha = sha256_file(out_path)
    print(
        f"[OK {dt:5.1f}s] {out_name:65s} | {sz/1048576:6.2f} MiB | "
        f"rel(raw,jm,cov,bmix)=({max_rel_raw_diff:.1e},{max_rel_jm_diff:.1e},{max_rel_cov_diff:.1e},{max_rel_bmix_diff:.1e})",
        flush=True,
    )
    return {
        "key": f"{key}_n{power}",
        "projected_file": out_name,
        "projected_path": str(out_path),
        "source_merged_file": f"data/{raw_rel}",
        "jet_eta_cut": jet_eta,
        "pileup_filter": pu_mode,
        "centrality_bin_edges": cent_edges,
        "weight_exponent": power,
        "selected_events": selected_events,
        "events_outside_hiBin_0_199": outside_0_100,
        "size_bytes": sz,
        "sha256": sha,
        "max_rel_diff_vs_post_StabilizeBackground_C0toC3_sum": {
            "raw_signal_cone": max_rel_raw_diff,
            "signal_mixed_cone_jm": max_rel_jm_diff,
            "mixed_cone_background_total": max_rel_bmix_diff,
            "unfolding_covariance": max_rel_cov_diff,
        },
        "cov_integrals": cov_integrals,
    }


def main() -> int:
    tasks = []
    for ds in OO_INCLUSIVE_DATASETS:
        for power in (1, 2):
            tasks.append((*ds, power))

    t0 = time.monotonic()
    results = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for res in ex.map(project_one_inclusive, tasks):
            results.append(res)

    manifest_path = OUT_DIR / "manifest_OO_noCentSel_1bin.json"
    manifest = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": round(time.monotonic() - t0, 2),
        "count": len(results),
        "files": results,
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"\nAll {len(results)} 1-bin noCentSel OO DATA files projected and verified in {manifest['elapsed_seconds']}s -> {manifest_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
