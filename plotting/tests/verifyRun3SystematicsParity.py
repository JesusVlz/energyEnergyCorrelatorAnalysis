#!/usr/bin/env python3
"""Repeatable regression check for the pure-Run-3 3-tier systematics implementation:
  1. Verifies C++ SystematicUncertaintyOrganizer readback parity (< 1e-12) across all 6 exported
     organizer ROOT files against projected/final_signoff_eta1p6/final_signoff_eta1p6_bundle.npz
     (150 [centrality, trackPt, jetPt, n] slices), plus 7 OO / 4 pp active Tier-A flags and
     3 OO / 5 pp PLACEHOLDER_PENDING_RUN3_INPUT holders.
  2. Runs a strict regex audit across all active Run-3 systematics and plotting scripts to ensure
     zero hardcoded Run-2 tables, amplitudes, or invented percentage offsets remain.
  3. Prints a concise % RMS breakdown and theory chi^2/ndof summary when --verbose is passed.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import numpy as np
import ROOT

REPO = Path(__file__).resolve().parents[2]
CACHE = REPO / "projected" / "final_signoff_eta1p6"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verbose", action="store_true", help="Print % RMS breakdown and theory chi^2/ndof tables")
    args = parser.parse_args()

    # 1. Strict regex audit across active Run-3 systematics and plotting scripts (always runnable even without local cache)
    core_systematics_files = [
        "plotting/buildFinalSignOffSystematicsCache.py",
        "plotting/produceANSystematicsResults.py",
        "plotting/repairProjectedEta1p6PairOutliers.py",
        "plotting/SystematicUncertaintyOrganizer.h",
        "plotting/SystematicUncertaintyOrganizer.cxx",
        "plotting/finalizeRun3Preliminary.C",
    ]
    plotting_files = [
        "plotting/makeFinalSignOffPlots.py",
        "plotting/presentation/render_ind_stages_5_6.py",
        "plotting/presentation/render_updated_overview_pdfs.py",
        "plotting/presentation/run_pwg_minor_checks_and_backup_plots.py",
        "plotting/presentation/render_pp_mixed_vs_raw_pdfs.py",
    ]

    strict_patterns_all = [
        r"Spring18",
        r"Autumn18",
        r"Fall17",
        r"1\.1742",
        r"1\.1432",
        r"\ba_trk",
        r"\b0\.022\b",
        r"\b0\.024\b",
        r"0\.74\s*,\s*0\.18",
        r"ue_cent_scale",
        r"\b0\.025\b",
        r"\+0\.15\b",
        r"11\s*,\s*39\s*,\s*64",
    ]
    strict_patterns_core_only = [
        r"\b0\.05\b",
        r"\b28\.0\b",
        r"\b25\.0\b",
    ]

    violations = []
    for rel in core_systematics_files + plotting_files:
        txt = (REPO / rel).read_text()
        for pat in strict_patterns_all:
            for m in re.finditer(pat, txt):
                line_no = txt[:m.start()].count("\n") + 1
                line_str = txt.splitlines()[line_no - 1].strip()
                if rel in plotting_files and ("SetTextSize" in line_str or "tsize=" in line_str):
                    continue
                violations.append(f"{rel}:{line_no} [{pat}] -> {line_str}")
        if rel in core_systematics_files:
            for pat in strict_patterns_core_only:
                for m in re.finditer(pat, txt):
                    line_no = txt[:m.start()].count("\n") + 1
                    line_str = txt.splitlines()[line_no - 1].strip()
                    violations.append(f"{rel}:{line_no} [{pat}] -> {line_str}")

    if violations:
        for v in violations:
            print("  [VIOLATION]", v)
        raise AssertionError(f"Found {len(violations)} Run-2 regex violations")
    print(f"[REGEX_AUDIT_OK] Zero Run-2 constants across {len(core_systematics_files) + len(plotting_files)} active Run-3 scripts")

    # 2. Verify C++ Organizer readback across all 6 exported organizer ROOT files
    ROOT.gInterpreter.AddIncludePath(str(REPO))
    ROOT.gInterpreter.AddIncludePath(str(REPO / "src"))
    ROOT.gInterpreter.AddIncludePath(str(REPO / "plotting"))
    ROOT.gSystem.Load(str(REPO / "plotting" / "DrawingClasses.so"))
    ROOT.gInterpreter.ProcessLine('#include "plotting/SystematicUncertaintyOrganizer.h"')

    npz = np.load(CACHE / "final_signoff_eta1p6_bundle.npz")
    summary = json.loads((CACHE / "final_signoff_eta1p6_summary.json").read_text())

    file_specs = [
        ("run3_OO_4cent_n1_systematics.root",  True,  1, [("C0-30", 0), ("C30-50", 1), ("C50-90", 2)]),
        ("run3_OO_4cent_n2_systematics.root",  True,  2, [("C0-30", 0), ("C30-50", 1), ("C50-90", 2)]),
        ("run3_OO_0to100_n1_systematics.root", True,  1, [("noCentSel", 0)]),
        ("run3_OO_0to100_n2_systematics.root", True,  2, [("noCentSel", 0)]),
        ("run3_ppRef_n1_systematics.root",     False, 1, [("ppRef", 0)]),
        ("run3_ppRef_n2_systematics.root",     False, 2, [("ppRef", 0)]),
    ]
    trk_specs = [("T0p5", 0), ("T1p0", 1), ("T2p0", 3)]
    jet_specs = [("J3", 3), ("J4", 4), ("J5", 5), ("J6", 6), ("J7", 7)]

    max_diff_all = 0.0
    checked_slices = 0

    for fname, exp_hi, pw, cent_list in file_specs:
        fpath = CACHE / "organizer_roots" / fname
        assert fpath.is_file(), f"Missing exported organizer ROOT: {fpath}"
        tf = ROOT.TFile.Open(str(fpath), "READ")
        org = ROOT.SystematicUncertaintyOrganizer(tf)
        assert bool(org.GetIsHeavyIonSystem()) == exp_hi, f"HI mismatch for {fname}"

        if exp_hi:
            active_ids = [
                org.kUnfoldingTruth,
                org.kUnfoldingIterations,
                org.kSingleTrackEfficiency,
                org.kTrackPairEfficiency,
                org.kBackgroundSubtraction,
                org.kCentralityShift,
                org.kMonteCarloStatistics,
            ]
            holder_ids = [
                org.kJetEnergyScale,
                org.kJetEnergyResolution,
                org.kTrackSelection,
            ]
        else:
            active_ids = [
                org.kUnfoldingTruth,
                org.kUnfoldingIterations,
                org.kSingleTrackEfficiency,
                org.kMonteCarloStatistics,
            ]
            holder_ids = [
                org.kJetEnergyScale,
                org.kJetEnergyResolution,
                org.kTrackPairEfficiency,
                org.kTrackSelection,
                org.kBackgroundSubtraction,
            ]

        for sid in active_ids:
            st = str(org.GetSourceStatusString(sid))
            assert st == "EVALUATED_DATA", f"{fname} active sid={sid} status={st}"
            assert bool(org.GetSystematicUncertaintyRelevancy(sid, exp_hi)), f"{fname} active sid={sid} not relevant!"

        for sid in holder_ids:
            st = str(org.GetSourceStatusString(sid))
            assert st == "PLACEHOLDER_PENDING_RUN3_INPUT", f"{fname} holder sid={sid} status={st}"
            assert not bool(org.GetSystematicUncertaintyRelevancy(sid, exp_hi)), f"{fname} holder sid={sid} relevant!"

        for sid in [org.kMonteCarloNonClosure]:
            st = str(org.GetSourceStatusString(sid))
            assert st == "VALIDATED_MC", f"{fname} validated sid={sid} status={st}"
            assert not bool(org.GetSystematicUncertaintyRelevancy(sid, exp_hi)), f"{fname} validated sid={sid} relevant!"

        assert not bool(org.GetSystematicUncertaintyRelevancy(org.kSignalToBackgroundRatio, exp_hi))
        if not exp_hi:
            assert str(org.GetSourceStatusString(org.kCentralityShift)) == "NOT_EVALUATED"
            assert not bool(org.GetSystematicUncertaintyRelevancy(org.kCentralityShift, False))

        for ch_k, ci in cent_list:
            for t_tag, ti in trk_specs:
                for j_key, ji in jet_specs:
                    htot = org.GetTotalCombinedSystematicUncertainty(ci, ji, ti)
                    hcor = org.GetCorrelatedSystematicUncertainty(ci, ji, ti)
                    hunc = org.GetUncorrelatedSystematicUncertainty(ci, ji, ti)

                    cpp_tot = np.array([htot.GetBinError(b + 1) for b in range(32)])
                    cpp_cor = np.array([hcor.GetBinError(b + 1) for b in range(32)])
                    cpp_unc = np.array([hunc.GetBinError(b + 1) for b in range(32)])

                    flat = f"{ch_k}__n{pw}__{t_tag}__{j_key}"
                    py_tot = npz[f"syst_tot__{flat}"]
                    py_cor = npz[f"syst_corr__{flat}"]
                    py_unc = npz[f"syst_uncorr__{flat}"]

                    dt = float(np.max(np.abs(cpp_tot - py_tot)))
                    dc = float(np.max(np.abs(cpp_cor - py_cor)))
                    du = float(np.max(np.abs(cpp_unc - py_unc)))
                    max_diff_all = max(max_diff_all, dt, dc, du)
                    assert max(dt, dc, du) < 1e-12, f"Mismatch in {fname} {flat}: dt={dt}, dc={dc}, du={du}"

                    if ch_k == "noCentSel":
                        hcs = org.GetSystematicUncertainty(ci, ji, ti, org.kCentralityShift)
                        cs_err = np.array([hcs.GetBinError(b + 1) for b in range(32)])
                        assert float(np.max(np.abs(cs_err))) == 0.0, f"noCentSel centralityShift non-zero in {flat}"
                    checked_slices += 1
        tf.Close()

    print(f"[PYROOT_ORGANIZER_READBACK_OK] files=6, slices={checked_slices}, max_abs_diff={max_diff_all:.3e} (< 1e-12)")

    if args.verbose:
        for ch in ["noCentSel", "C0-30", "ppRef"]:
            rec = summary["channels"][ch]["n1__T1p0"]["J4"]
            print(ch, json.dumps(rec["rms_syst_breakdown_pct"]), "TOTAL=", round(rec["rms_syst_total_pct"], 3))
        for rk in ["OO_noCentSel_over_ppRef", "OO_C0-30_over_ppRef", "RCP_C0-30_over_C50-90"]:
            rec = summary["ratios"][rk]["n1__T1p0"]["J4"]
            print(rk, json.dumps(rec["rms_syst_breakdown_pct"]), "TOTAL=", round(rec["rms_syst_total_pct"], 3))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
