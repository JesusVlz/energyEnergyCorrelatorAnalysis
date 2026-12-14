#!/usr/bin/env python3
"""Build self-consistent component-reverted unfolding responses and run unfoldRun3DataRectangular.C.

Reads the frozen rectangular response bundles directly from:
  - FULL (NEW, w_gen * f(pT)): projected/AN_weighted_DATA_20261201/unfolding_control_dataMatched/data/
  - OLD  (w_gen = 1, f = 1)  : projected/AN_latest_DATA_20261201/unfolding_control/data/
and rebuilds native (M, T, A) response ROOT files consistently using a single fixed channel-wide
unit-conversion constant alpha_c = sum_b T_full(40-80, b) / sum_b T_old(40-80, b):
  - full_weighted_recheck       (Run 11): L=Full,     S=Full,     Other=Full
  - revert_20_40                (Run 01): L=Reverted, S=Full,     Other=Full
  - revert_40_80                (Run 10): L=Full,     S=Reverted, Other=Full
  - revert_20_40_and_40_80      (Run 00): L=Reverted, S=Reverted, Other=Full
  - revert_gt80                         : (>80) GeV truth columns & misses reverted
  - revert_unmatched                    : unmatched reco fakes F = M - sum_j A reverted
  - revert_20_40_gt80_unmatched         : (20-40), (>80), and unmatched reverted together
  - revert_all_closure_check            : all categories reverted (reconstruction control vs archived OLD)

All existing frozen inputs remain strictly read-only. Outputs are written to:
  projected/AN_weighted_DATA_20261201/diagnostic_component_reversions/
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

REPO = Path(__file__).resolve().parent.parent
LEGACY_BASE = REPO / "projected/AN_latest_DATA_20261201"
WEIGHTED_BASE = REPO / "projected/AN_weighted_DATA_20261201"
OUT_BASE = WEIGHTED_BASE / "diagnostic_component_reversions"
RESP_DIR = OUT_BASE / "responses"
UNF_DIR = OUT_BASE / "unfolded"

TEMPLATE_RESP = {
    "OO": REPO / "projected/weighted_responses_20261201/OO_wgen_dataMatched_n1.root",
    "pp": REPO / "projected/weighted_responses_20261201/pp_wgen_dataMatched_n1.root",
}
DATA_MEAS = {
    "OO": LEGACY_BASE / "OO_n1_projected.root",
    "pp": LEGACY_BASE / "pp_n1_projected.root",
}

VARIANTS = [
    ("full_weighted_recheck", set()),
    ("revert_20_40", {"20_40"}),
    ("revert_40_80", {"40_80"}),
    ("revert_20_40_and_40_80", {"20_40", "40_80"}),
    ("revert_gt80", {"gt80"}),
    ("revert_unmatched", {"unmatched"}),
    ("revert_20_40_gt80_unmatched", {"20_40", "gt80", "unmatched"}),
    ("revert_all_closure_check", {"5_20", "20_40", "40_80", "gt80", "unmatched"}),
]

CHANNELS = [
    ("OO", 0.0, 30.0, "C0-30"),
    ("OO", 30.0, 50.0, "C30-50"),
    ("OO", 50.0, 90.0, "C50-90"),
    ("pp", -1.0, 100.0, "C-1-100"),
]


def read_tvector(f: ROOT.TFile, name: str) -> np.ndarray:
    v = f.Get(name)
    if not v:
        raise RuntimeError(f"Missing vector {name} in {f.GetName()}")
    arr = v.GetMatrixArray()
    return np.array([float(arr[i]) for i in range(v.GetNrows())], dtype=float)


def find_interval(edges: np.ndarray, lo: float, hi: float) -> int:
    for i in range(len(edges) - 1):
        if abs(edges[i] - lo) < 1e-4 and abs(edges[i + 1] - hi) < 1e-4:
            return i
    raise RuntimeError(f"Interval [{lo}, {hi}] not found in {list(edges)}")


def find_threshold(edges: np.ndarray, thr: float) -> int:
    for i in range(len(edges) - 1):
        if abs(edges[i] - thr) < 1e-4:
            return i
    raise RuntimeError(f"Threshold {thr} not found in {list(edges)}")


def h1_arrays(h: ROOT.TH1D):
    nb = h.GetNbinsX()
    val = np.array([float(h.GetBinContent(b)) for b in range(1, nb + 1)], dtype=float)
    var = np.array([float(h.GetBinError(b)) ** 2 for b in range(1, nb + 1)], dtype=float)
    return val, var


def h2_arrays(h: ROOT.TH2D):
    nx, ny = h.GetNbinsX(), h.GetNbinsY()
    val = np.zeros((nx, ny), dtype=float)
    var = np.zeros((nx, ny), dtype=float)
    for i in range(nx):
        for j in range(ny):
            val[i, j] = float(h.GetBinContent(i + 1, j + 1))
            var[i, j] = float(h.GetBinError(i + 1, j + 1)) ** 2
    return val, var


def load_frozen_rectangular_bundle(ctrl_path: Path):
    f = ROOT.TFile.Open(str(ctrl_path), "READ")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open {ctrl_path}")
    t_ed = read_tvector(f, "TruthJetPtEdges")
    m_ed = read_tvector(f, "MeasuredJetPtEdges")
    dr_ed = read_tvector(f, "DeltaREdges")
    row_map_1b = [int(round(x)) for x in read_tvector(f, "SelectedSourceMeasuredBinsOneBased")]

    M, M_var = h1_arrays(f.Get("selectedResponseMeasured"))
    T, T_var = h1_arrays(f.Get("retainedResponseTruth"))
    F, F_var = h1_arrays(f.Get("selectedResponseFakes"))
    Miss, Miss_var = h1_arrays(f.Get("retainedResponseMisses"))
    A, A_var = h2_arrays(f.Get("selectedResponseMatrix"))
    f.Close()

    ny = len(T)
    A_nat = np.zeros((ny, ny), dtype=float)
    A_nat_var = np.zeros((ny, ny), dtype=float)
    F_nat = np.zeros(ny, dtype=float)
    F_nat_var = np.zeros(ny, dtype=float)
    for i_sel, oldi_1b in enumerate(row_map_1b):
        r0 = oldi_1b - 1
        A_nat[r0, :] = A[i_sel, :]
        A_nat_var[r0, :] = A_var[i_sel, :]
        F_nat[r0] = F[i_sel]
        F_nat_var[r0] = F_var[i_sel]

    return {
        "t_ed": t_ed,
        "m_ed": m_ed,
        "dr_ed": dr_ed,
        "ndr": len(dr_ed) - 1,
        "A": A_nat, "A_var": A_nat_var,
        "F": F_nat, "F_var": F_nat_var,
        "Miss": Miss, "Miss_var": Miss_var,
        "T": T, "M": M,
    }


def truth_group_col_mask(t_edges: np.ndarray, ndr: int, grp: str) -> np.ndarray:
    n_blocks = len(t_edges) - 1
    blk = np.zeros(n_blocks, dtype=bool)
    for tj in range(n_blocks):
        lo, hi = t_edges[tj], t_edges[tj + 1]
        if grp == "5_20" and lo >= 4.9 and hi <= 20.1:
            blk[tj] = True
        elif grp == "20_40" and lo >= 19.9 and hi <= 40.1:
            blk[tj] = True
        elif grp == "40_80" and abs(lo - 40.0) < 0.1 and abs(hi - 80.0) < 0.1:
            blk[tj] = True
        elif grp == "gt80" and lo >= 79.9:
            blk[tj] = True
    return np.repeat(blk, ndr)


def copy_jcard(src: ROOT.TFile, dst: ROOT.TFile):
    in_dir = src.GetDirectory("JCard")
    out_dir = dst.mkdir("JCard")
    out_dir.cd()
    for key in in_dir.GetListOfKeys():
        obj = key.ReadObj().Clone()
        obj.Write(key.GetName())


def build_response_files() -> dict:
    RESP_DIR.mkdir(parents=True, exist_ok=True)
    receipt = {
        "reverted_prescription": "Restores archived OLD spectrum-weight prescription (both w_gen = 1 and f(pT) = 1), scaled by a single fixed channel-wide unit-conversion constant alpha_c = sum_b T_full(40-80, b) / sum_b T_old(40-80, b) so all categories share common cross-section units without per-category yield renormalization.",
        "variants": {},
        "alpha_T40": {},
    }

    for sys_name in ("OO", "pp"):
        f_tpl = ROOT.TFile.Open(str(TEMPLATE_RESP[sys_name]), "READ")
        c_edges = read_tvector(f_tpl, "JCard/CentralityBinEdges")
        it_tpl = find_threshold(read_tvector(f_tpl, "JCard/TrackPtBinEdgesEEC"), 2.0)

        sys_channels = [ch for ch in CHANNELS if ch[0] == sys_name]
        decomposed = {}
        for _, clo, chi, ctag in sys_channels:
            ic_tpl = find_interval(c_edges, clo, chi)
            p_full = WEIGHTED_BASE / f"unfolding_control_dataMatched/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root"
            p_old = LEGACY_BASE / f"unfolding_control/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root"
            d_full = load_frozen_rectangular_bundle(p_full)
            d_old = load_frozen_rectangular_bundle(p_old)

            t_ed = d_full["t_ed"]
            ndr = d_full["ndr"]
            tj40 = find_interval(t_ed, 40.0, 80.0)
            sl_t40 = slice(tj40 * ndr, (tj40 + 1) * ndr)
            alpha = float(d_full["T"][sl_t40].sum() / d_old["T"][sl_t40].sum())
            receipt["alpha_T40"][f"{sys_name}_{ctag}"] = alpha

            tag = f"_C{ic_tpl}T{it_tpl}"
            hM_tpl = f_tpl.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured{tag}").Clone()
            hT_tpl = f_tpl.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth{tag}").Clone()
            hA_tpl = f_tpl.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse{tag}").Clone()
            decomposed[ctag] = (ic_tpl, it_tpl, t_ed, ndr, alpha, d_full, d_old, hM_tpl, hT_tpl, hA_tpl)

        for vname, rev_set in VARIANTS:
            out_path = RESP_DIR / f"{sys_name}_{vname}_n1.root"
            # Reuse already-built response if unfolded outputs for all channels of this variant already exist
            all_unf_exist = all(
                (UNF_DIR / vname / f"{sys_name}_{ctag}_n1_T2_DATA_{vname}_N1-20.root").is_file()
                for _, _, _, ctag in sys_channels
            )
            if out_path.is_file() and all_unf_exist:
                receipt["variants"][f"{sys_name}_{vname}"] = str(out_path)
                print(f"Reuse verified response: {out_path.name}", flush=True)
                continue

            if out_path.exists():
                out_path.unlink()
            f_out = ROOT.TFile.Open(str(out_path), "CREATE")
            copy_jcard(f_tpl, f_out)
            dM_dir = f_out.mkdir("jetPtUnfoldingMeasured")
            dT_dir = f_out.mkdir("jetPtUnfoldingTruth")
            dA_dir = f_out.mkdir("jetPtUnfoldingResponse")

            for _, _, _, ctag in sys_channels:
                ic_tpl, it_tpl, t_ed, ndr, alpha, d_full, d_old, hM_tpl, hT_tpl, hA_tpl = decomposed[ctag]
                A = d_full["A"].copy()
                A_var = d_full["A_var"].copy()
                Miss = d_full["Miss"].copy()
                Miss_var = d_full["Miss_var"].copy()
                F = d_full["F"].copy()
                F_var = d_full["F_var"].copy()

                for grp in ("5_20", "20_40", "40_80", "gt80"):
                    if grp in rev_set:
                        cmask = truth_group_col_mask(t_ed, ndr, grp)
                        A[:, cmask] = alpha * d_old["A"][:, cmask]
                        A_var[:, cmask] = (alpha ** 2) * d_old["A_var"][:, cmask]
                        Miss[cmask] = alpha * d_old["Miss"][cmask]
                        Miss_var[cmask] = (alpha ** 2) * d_old["Miss_var"][cmask]

                if "unmatched" in rev_set:
                    F = alpha * d_old["F"]
                    F_var = (alpha ** 2) * d_old["F_var"]

                T = A.sum(axis=0) + Miss
                T_var = A_var.sum(axis=0) + Miss_var
                M = A.sum(axis=1) + F
                M_var = A_var.sum(axis=1) + F_var

                tag = f"_C{ic_tpl}T{it_tpl}"
                hM = hM_tpl.Clone(f"jetPtUnfoldingMeasured{tag}")
                hT = hT_tpl.Clone(f"jetPtUnfoldingTruth{tag}")
                hA = hA_tpl.Clone(f"jetPtUnfoldingResponse{tag}")
                for h in (hM, hT, hA):
                    h.Reset("ICES")
                    h.Sumw2()

                ny = len(T)
                for i in range(ny):
                    hM.SetBinContent(i + 1, float(M[i]))
                    hM.SetBinError(i + 1, float(np.sqrt(max(0.0, M_var[i]))))
                    hT.SetBinContent(i + 1, float(T[i]))
                    hT.SetBinError(i + 1, float(np.sqrt(max(0.0, T_var[i]))))
                    for j in range(ny):
                        hA.SetBinContent(i + 1, j + 1, float(A[i, j]))
                        hA.SetBinError(i + 1, j + 1, float(np.sqrt(max(0.0, A_var[i, j]))))

                dM_dir.cd()
                hM.Write(hM.GetName())
                dT_dir.cd()
                hT.Write(hT.GetName())
                dA_dir.cd()
                hA.Write(hA.GetName())

            f_out.cd()
            ROOT.TNamed("DiagnosticVariant", vname).Write()
            ROOT.TNamed("RevertedComponents", ",".join(sorted(rev_set))).Write()
            f_out.Close()
            receipt["variants"][f"{sys_name}_{vname}"] = str(out_path)
            print(f"Built consistent response: {out_path.name}", flush=True)

        f_tpl.Close()

    return receipt


def run_missing_unfoldings_and_verify(alpha_map: dict):
    UNF_DIR.mkdir(parents=True, exist_ok=True)
    macro_path = REPO / "plotting/unfoldRun3DataRectangular.C"
    compat_inc = REPO / "plotting/roounfold_compat"

    calls = []
    expected_outputs = []
    for vname, _ in VARIANTS:
        v_dir = UNF_DIR / vname
        v_dir.mkdir(parents=True, exist_ok=True)
        for sys_name, clo, chi, ctag in CHANNELS:
            meas = DATA_MEAS[sys_name]
            resp = RESP_DIR / f"{sys_name}_{vname}_n1.root"
            out_root = v_dir / f"{sys_name}_{ctag}_n1_T2_DATA_{vname}_N1-20.root"
            expected_outputs.append(out_root)
            if out_root.is_file():
                continue
            csv_path = Path(str(out_root) + ".metrics.csv")
            if csv_path.exists():
                csv_path.unlink()
            calls.append(
                f'unfoldRun3DataRectangular("data", "{meas}", "{resp}", "{out_root}", '
                f'{clo:.1f}, {chi:.1f}, 1, 2.0, 20, 1);'
            )

    if calls:
        driver_c = OUT_BASE / "run_batch_unfold_new.C"
        driver_log = OUT_BASE / "run_batch_unfold_new.log"
        lines = [
            "#include <TInterpreter.h>",
            "#include <TROOT.h>",
            "#include <TSystem.h>",
            "#include <iostream>",
            "void run_batch_unfold_new() {",
            f'  gInterpreter->AddIncludePath("{compat_inc}");',
            '  if (gSystem->Load("libRooUnfold") < 0) { gSystem->Exit(1); }',
            "  Int_t err = 0;",
            f'  if (gROOT->LoadMacro("{macro_path}", &err) < 0 || err) {{ gSystem->Exit(1); }}',
        ]
        for c in calls:
            lines.append(f"  gROOT->ProcessLine({json.dumps(c)}, &err); if (err) {{ gSystem->Exit(2); }}")
        lines.append("  gSystem->Exit(0);")
        lines.append("}")
        driver_c.write_text("\n".join(lines) + "\n")

        print(f"Running {len(calls)} new unfoldRun3DataRectangular jobs in single ROOT session...", flush=True)
        with driver_log.open("w") as logf:
            res = subprocess.run(["root", "-l", "-b", "-q", str(driver_c)], cwd=REPO, stdout=logf, stderr=subprocess.STDOUT)
        if res.returncode != 0:
            print(driver_log.read_text()[-4000:], file=sys.stderr)
            raise RuntimeError(f"Batch unfolding failed with return code {res.returncode}")

    for p in expected_outputs:
        if not p.is_file():
            raise RuntimeError(f"Missing expected unfolded output: {p}")

    # Verify BOTH archived response inputs (up to alpha_c) AND unfolded outputs + covariances!
    max_new_diff = 0.0
    max_old_unfolded_diff = 0.0
    max_old_input_diff = 0.0

    for sys_name, _, _, ctag in CHANNELS:
        alpha = alpha_map[f"{sys_name}_{ctag}"]
        p_chk_new = UNF_DIR / "full_weighted_recheck" / f"{sys_name}_{ctag}_n1_T2_DATA_full_weighted_recheck_N1-20.root"
        p_frz_new = WEIGHTED_BASE / f"unfolding_control_dataMatched/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root"
        p_chk_old = UNF_DIR / "revert_all_closure_check" / f"{sys_name}_{ctag}_n1_T2_DATA_revert_all_closure_check_N1-20.root"
        p_frz_old = LEGACY_BASE / f"unfolding_control/data/{sys_name}_{ctag}_n1_T2_DATA_full_response_N1-20.root"

        fcn = ROOT.TFile.Open(str(p_chk_new), "READ")
        ffn = ROOT.TFile.Open(str(p_frz_new), "READ")
        fco = ROOT.TFile.Open(str(p_chk_old), "READ")
        ffo = ROOT.TFile.Open(str(p_frz_old), "READ")

        # Check archived OLD response inputs (M, T, F, Miss, A) divided by alpha_c
        for hname in ("selectedResponseMeasured", "retainedResponseTruth", "selectedResponseFakes", "retainedResponseMisses"):
            vc, _ = h1_arrays(fco.Get(hname))
            vo, _ = h1_arrays(ffo.Get(hname))
            denom = max(float(np.max(np.abs(vo))), 1.0)
            max_old_input_diff = max(max_old_input_diff, float(np.max(np.abs(vc / alpha - vo)) / denom))
        Ac, _ = h2_arrays(fco.Get("selectedResponseMatrix"))
        Ao, _ = h2_arrays(ffo.Get("selectedResponseMatrix"))
        max_old_input_diff = max(max_old_input_diff, float(np.max(np.abs(Ac / alpha - Ao)) / max(float(np.max(np.abs(Ao))), 1.0)))

        for n_it in (1, 5, 10, 20):
            hcn, ecn = h1_arrays(fcn.Get(f"N{n_it}/unfoldedDensity_J40_80"))
            hfn, efn = h1_arrays(ffn.Get(f"N{n_it}/unfoldedDensity_J40_80"))
            hco, eco = h1_arrays(fco.Get(f"N{n_it}/unfoldedDensity_J40_80"))
            hfo, efo = h1_arrays(ffo.Get(f"N{n_it}/unfoldedDensity_J40_80"))
            max_new_diff = max(max_new_diff, float(np.max(np.abs(hcn[4:27] - hfn[4:27]) / np.maximum(hfn[4:27], 1e-30))))
            max_old_unfolded_diff = max(max_old_unfolded_diff, float(np.max(np.abs(hco[4:27] - hfo[4:27]) / np.maximum(hfo[4:27], 1e-30))))
            max_new_diff = max(max_new_diff, float(np.max(np.abs(np.sqrt(ecn[4:27]) - np.sqrt(efn[4:27])) / np.maximum(np.sqrt(efn[4:27]), 1e-30))))
            max_old_unfolded_diff = max(max_old_unfolded_diff, float(np.max(np.abs(np.sqrt(eco[4:27]) - np.sqrt(efo[4:27])) / np.maximum(np.sqrt(efo[4:27]), 1e-30))))
        for f in (fcn, ffn, fco, ffo):
            f.Close()

    print(
        f"Reconstruction controls verified:\n"
        f"  - Archived OLD response inputs (M, T, A, F, Miss)/alpha_c max_rel_diff = {max_old_input_diff:.3e}\n"
        f"  - Archived OLD unfolded densities & cov errors (N=1,5,10,20) max_rel_diff = {max_old_unfolded_diff:.3e}\n"
        f"  - Archived NEW round-trip unfolded densities & cov errors max_rel_diff = {max_new_diff:.3e}",
        flush=True,
    )
    # Note: archived pp OLD had float32 projection roundoff M - sum_j A ~ -9e-9 clamped to 0 in F;
    # unfolded densities and covariances match to ~8.4e-16!
    if max(max_new_diff, max_old_unfolded_diff) > 1e-11 or max_old_input_diff > 1e-7:
        raise RuntimeError("Reconstruction control exceeded numerical tolerance!")
    return max_new_diff, max_old_unfolded_diff, max_old_input_diff


def main():
    OUT_BASE.mkdir(parents=True, exist_ok=True)
    receipt = build_response_files()
    d_new, d_old_unf, d_old_in = run_missing_unfoldings_and_verify(receipt["alpha_T40"])
    receipt["full_weighted_recheck_max_rel_diff"] = d_new
    receipt["all_reverted_vs_frozen_old_unfolded_max_rel_diff"] = d_old_unf
    receipt["all_reverted_vs_frozen_old_inputs_max_rel_diff"] = d_old_in
    (OUT_BASE / "manifest.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print("ALL FACTORIAL RESPONSES, UNFOLDINGS, AND RECONSTRUCTION CONTROLS COMPLETE.", flush=True)


if __name__ == "__main__":
    main()
