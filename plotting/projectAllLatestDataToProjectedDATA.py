#!/usr/bin/env python3
"""Project all latest merged OO and ppRef lowpt05 DATA files from data/{OO,pp}/
into projected/DATA/ with representative names for EEC and OO/pp ratio studies
(both |eta_jet| < 1.6 and |eta_jet| < 2.0, OO With/Without PileupFilter, and
ppRef ZeroBiasPlusForward0..16 71% + Forward1 baseline, for energy weights n=1 and n=2).

Every projected ROOT file includes:
  - projectEEChistograms.C(..., 73987, power):
      1 (events) + 2 (inclusiveJet) + 256 (1D EEC Signal/Reflected/Mixed cones)
      + 8192 (2D jet-pT unfolding distributions) + 65536 (jetPtUnfoldingCovariance)
  - Exact single-threshold THnSparseD covariance slices (axis 2 bin = t + 1)
    for all centrality bins (C0..C3 = 0-30, 30-50, 50-90, 90-100% in OO; C0 in pp)
    and all 5 track-pT thresholds (T0..T4 = 0.5, 1.0, 1.5, 2.0, 3.0 GeV)
  - Complete deduplicated raw JCard metadata + SourceMergedDataFile provenance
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
import tempfile
import time

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
RAW_DIR = REPO / "data"
OUT_DIR = REPO / "projected" / "DATA"
BITMASK = 73987

# (dataset_key, raw_rel_path, out_stem_without_power, system, jet_eta_cut, pileup_filter, n_cent, description)
DATASETS = [
    (
        "OO_eta1p6_withPU",
        "OO/OODATA_lowpt05_eta1p6_cent100_merged.root",
        "OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100",
        "OO",
        1.6,
        "withPileupFilter",
        4,
        "OO 2025 DATA (|eta_jet| < 1.6, pT_trk >= 0.5 GeV, 0-100% centrality, With PileupFilter, sanitized lowpt05 pair table)",
    ),
    (
        "OO_eta1p6_noPU",
        "OO/OODATA_noPileupFilter_lowpt05_eta1p6_cent100_merged.root",
        "OO_DATA_lowpt05_eta1p6_noPileupFilter_cent0to100",
        "OO",
        1.6,
        "noPileupFilter",
        4,
        "OO 2025 DATA (|eta_jet| < 1.6, pT_trk >= 0.5 GeV, 0-100% centrality, Without PileupFilter, sanitized lowpt05 pair table)",
    ),
    (
        "ppZB0to16_eta1p6",
        "pp/ppDATA_ZeroBiasPlusForward0to16_71pct_lowpt05_eta1p6_merged.root",
        "pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6",
        "pp",
        1.6,
        "standard",
        1,
        "ppRef 2024 ZeroBiasPlusForward0..16 DATA (71.1% = 12.1 streams, |eta_jet| < 1.6, pT_trk >= 0.5 GeV, sanitized lowpt05 pair table)",
    ),
    (
        "OO_eta2p0_withPU",
        "OO/OODATA_lowpt05_eta2p0_cent100_merged.root",
        "OO_DATA_lowpt05_eta2p0_withPileupFilter_cent0to100",
        "OO",
        2.0,
        "withPileupFilter",
        4,
        "OO 2025 DATA (|eta_jet| < 2.0, pT_trk >= 0.5 GeV, 0-100% centrality, With PileupFilter, sanitized lowpt05 pair table)",
    ),
    (
        "OO_eta2p0_noPU",
        "OO/OODATA_noPileupFilter_lowpt05_eta2p0_cent100_merged.root",
        "OO_DATA_lowpt05_eta2p0_noPileupFilter_cent0to100",
        "OO",
        2.0,
        "noPileupFilter",
        4,
        "OO 2025 DATA (|eta_jet| < 2.0, pT_trk >= 0.5 GeV, 0-100% centrality, Without PileupFilter, sanitized lowpt05 pair table)",
    ),
    (
        "ppZB0to16_eta2p0",
        "pp/ppDATA_ZeroBiasPlusForward0to16_71pct_lowpt05_eta2p0_merged.root",
        "pp_DATA_ZeroBias0to16_71pct_lowpt05_eta2p0",
        "pp",
        2.0,
        "standard",
        1,
        "ppRef 2024 ZeroBiasPlusForward0..16 DATA (71.1% = 12.1 streams, |eta_jet| < 2.0, pT_trk >= 0.5 GeV, sanitized lowpt05 pair table)",
    ),
    (
        "ppZBFwd1_eta2p0",
        "pp/ppDATA_ZeroBiasPlusForward1_lowpt05_eta2p0_merged.root",
        "pp_DATA_ZeroBiasForward1_lowpt05_eta2p0",
        "pp",
        2.0,
        "standard",
        1,
        "ppRef 2024 ZeroBiasPlusForward1 DATA (1-stream baseline, |eta_jet| < 2.0, pT_trk >= 0.5 GeV, sanitized lowpt05 pair table)",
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


def project_single_job(task: tuple) -> dict:
    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)

    key, raw_rel, out_stem, system, jet_eta, pu_mode, n_cent, desc, power = task
    raw_path = RAW_DIR / raw_rel
    if not raw_path.is_file():
        raise FileNotFoundError(f"Missing raw merged input: {raw_path}")

    out_name = f"{out_stem}_n{power}_projected.root"
    out_path = OUT_DIR / out_name
    t0 = time.monotonic()

    with tempfile.TemporaryDirectory(prefix=f"proj_{key}_n{power}_") as tmpdir:
        local_out = Path(tmpdir) / out_name
        macro = f'plotting/projectEEChistograms.C("{raw_path}","{local_out}",{BITMASK},{power})'
        proc = subprocess.run(
            ["root", "-l", "-b", "-q", macro],
            cwd=str(REPO),
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"projectEEChistograms.C failed on {out_name} (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}"
            )

        f_raw = ROOT.TFile.Open(str(raw_path), "READ")
        if not f_raw or f_raw.IsZombie():
            raise RuntimeError(f"Cannot open raw merged file: {raw_path}")
        h_cov = f_raw.Get("jetPtUnfoldingCovariance")
        if not h_cov:
            raise RuntimeError(f"Missing jetPtUnfoldingCovariance in {raw_path}")

        ev_cov = f_raw.Get("eventQA/eventCoverage")
        selected_events = int(round(ev_cov.Integral(0, ev_cov.GetNbinsX() + 1, 4, 4))) if ev_cov else 0

        f_upd = ROOT.TFile.Open(str(local_out), "UPDATE")
        if not f_upd or f_upd.IsZombie():
            raise RuntimeError(f"Cannot open projected output for UPDATE: {local_out}")

        cov_dir = f_upd.GetDirectory("jetPtUnfoldingCovariance")
        if not cov_dir:
            cov_dir = f_upd.mkdir("jetPtUnfoldingCovariance")

        cov_integrals = {}
        for c in range(n_cent):
            for t in range(5):
                for ax in range(h_cov.GetNdimensions()):
                    h_cov.GetAxis(ax).SetRange(0, 0)
                h_cov.GetAxis(2).SetRange(t + 1, t + 1)
                h_cov.GetAxis(3).SetRange(c + 1, c + 1)
                h_cov.GetAxis(4).SetRange(power, power)
                hp2 = h_cov.Projection(1, 0, "E")
                hp2.SetDirectory(0)
                cname = f"jetPtUnfoldingCovariance_C{c}T{t}"
                hp2.SetName(cname)
                cov_integrals[f"C{c}T{t}"] = float(hp2.Integral())
                cov_dir.cd()
                hp2.Write(cname, ROOT.TObject.kOverwrite)

        # Copy any omitted raw JCard keys (deduplicated at highest cycle)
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
            "Exact THnSparseD axis2 bin(t+1) without summing higher thresholds",
        ).Write("CovarianceThresholdProjection", ROOT.TObject.kOverwrite)
        ROOT.TNamed("SourceMergedDataFile", str(raw_path)).Write(
            "SourceMergedDataFile", ROOT.TObject.kOverwrite
        )
        ROOT.TNamed("ProjectedDatasetDescription", desc).Write(
            "ProjectedDatasetDescription", ROOT.TObject.kOverwrite
        )
        f_upd.Close()
        f_raw.Close()

        # Verify local ROOT integrity & expected directories before atomic upload
        f_chk = ROOT.TFile.Open(f"file://{local_out}", "READ")
        if not f_chk or f_chk.IsZombie() or f_chk.TestBit(ROOT.TFile.kRecovered):
            raise RuntimeError(f"Local projected ROOT file failed integrity check: {local_out}")
        for req_dir in ("energyEnergyCorrelator", "jetPtUnfoldingMeasured", "jetPtUnfoldingCovariance", "inclusiveJet", "JCard"):
            if not f_chk.GetDirectory(req_dir) and not f_chk.Get(req_dir):
                raise RuntimeError(f"Missing required directory/object {req_dir} in {out_name}")
        v_eta = f_chk.Get("JCard/JetEtaCut")
        actual_eta = round(float(v_eta.GetMatrixArray()[0]), 2)
        if abs(actual_eta - jet_eta) > 1e-4:
            raise RuntimeError(f"JCard/JetEtaCut mismatch in {out_name}: {actual_eta} != {jet_eta}")
        f_chk.Close()

        upload_atomic(local_out, out_path)

    # Final verification directly on EOS destination
    f_eos = ROOT.TFile.Open(f"file://{out_path}", "READ")
    if not f_eos or f_eos.IsZombie() or f_eos.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError(f"EOS projected ROOT file failed integrity check: {out_path}")
    f_eos.Close()

    dt = round(time.monotonic() - t0, 2)
    sz = out_path.stat().st_size
    sha = sha256_file(out_path)
    print(
        f"[OK {dt:5.1f}s] {out_name:70s} | {sz/1048576:6.2f} MiB | eta<{jet_eta} | sel_ev={selected_events:,}",
        flush=True,
    )
    return {
        "key": f"{key}_n{power}",
        "projected_file": out_name,
        "projected_path": str(out_path),
        "source_merged_file": f"data/{raw_rel}",
        "source_merged_path": str(raw_path),
        "system": system,
        "energy_weight_exponent_n": power,
        "jet_eta_cut": jet_eta,
        "pileup_filter": pu_mode,
        "n_centrality_bins": n_cent,
        "centrality_bins": ["0-30%", "30-50%", "50-90%", "90-100%"] if n_cent == 4 else ["inclusive"],
        "track_pt_thresholds_GeV": [0.5, 1.0, 1.5, 2.0, 3.0],
        "selected_events": selected_events,
        "projection_bitmask": BITMASK,
        "exact_single_threshold_thnsparsed_covariance": True,
        "cov_C0T1_integral": cov_integrals.get("C0T1", 0.0),
        "bytes": sz,
        "sha256": sha,
        "elapsed_seconds": dt,
        "description": desc,
    }


def main() -> int:
    t0 = time.monotonic()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    tasks = [
        (*ds, power)
        for ds in DATASETS
        for power in (1, 2)
    ]
    print(f"Projecting {len(tasks)} ROOT files in parallel into {OUT_DIR} ...", flush=True)
    with ProcessPoolExecutor(max_workers=7) as ex:
        records = list(ex.map(project_single_job, tasks))

    manifest = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": round(time.monotonic() - t0, 2),
        "projected_dir": str(OUT_DIR),
        "projection_macro": "plotting/projectEEChistograms.C",
        "projection_bitmask": BITMASK,
        "recommended_oo_over_pp_pairings": {
            "eta1p6_withPileupFilter": {
                "OO_n1": "OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n1_projected.root",
                "OO_n2": "OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n2_projected.root",
                "pp_n1": "pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n1_projected.root",
                "pp_n2": "pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n2_projected.root",
            },
            "eta1p6_noPileupFilter": {
                "OO_n1": "OO_DATA_lowpt05_eta1p6_noPileupFilter_cent0to100_n1_projected.root",
                "OO_n2": "OO_DATA_lowpt05_eta1p6_noPileupFilter_cent0to100_n2_projected.root",
                "pp_n1": "pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n1_projected.root",
                "pp_n2": "pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n2_projected.root",
            },
            "eta2p0_withPileupFilter": {
                "OO_n1": "OO_DATA_lowpt05_eta2p0_withPileupFilter_cent0to100_n1_projected.root",
                "OO_n2": "OO_DATA_lowpt05_eta2p0_withPileupFilter_cent0to100_n2_projected.root",
                "pp_n1": "pp_DATA_ZeroBias0to16_71pct_lowpt05_eta2p0_n1_projected.root",
                "pp_n2": "pp_DATA_ZeroBias0to16_71pct_lowpt05_eta2p0_n2_projected.root",
            },
            "eta2p0_noPileupFilter": {
                "OO_n1": "OO_DATA_lowpt05_eta2p0_noPileupFilter_cent0to100_n1_projected.root",
                "OO_n2": "OO_DATA_lowpt05_eta2p0_noPileupFilter_cent0to100_n2_projected.root",
                "pp_n1": "pp_DATA_ZeroBias0to16_71pct_lowpt05_eta2p0_n1_projected.root",
                "pp_n2": "pp_DATA_ZeroBias0to16_71pct_lowpt05_eta2p0_n2_projected.root",
            },
        },
        "projected_files": records,
    }
    manifest_path = OUT_DIR / "manifest_lowpt05_latest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"ALL {len(records)} PROJECTIONS VERIFIED in {manifest['elapsed_seconds']}s -> {manifest_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
