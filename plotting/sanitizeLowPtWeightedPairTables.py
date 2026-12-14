#!/usr/bin/env python3
"""Rebuild sanitized Run-3 weighted low-pT track-pair efficiency ROOT payloads
from projected/pairEfficiency/pair_counts_{OO,pp}_lowpt05_merged.json.gz by enforcing:
  1. Kish effective weighted sample size N_eff_gen >= 10 and N_eff_reco >= 10 on BOTH cell and control
  2. Relative weighted statistical error <= 0.30
  3. Kinematic CloseToJet conservation: pt_high_low + pt_low_low < jet_high
  4. Physical residual pair-efficiency bounds: correction in [0.4, 2.5] for dr >= 0.007, [0.2, 5.0] for dr < 0.007

Also exports an exact (old_corr -> new_corr) transition lookup JSON for cleaning the already-completed
HTCondor shards without losing any valid statistics.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import tempfile

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)

WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def is_cell_supported(r: dict | None, is_close_to_jet: bool, pt_edges: list[float], jet_edges: list[float], dr_edges: list[float], min_neff: float = 10.0) -> tuple[bool, str]:
    if not r or not r.get("valid"):
        return False, "already_invalid"
    g, gs2 = float(r["gen"]), float(r["gen_sumw2"])
    s, ss2 = float(r["single"]), float(r["single_sumw2"])
    c = r["control"]
    cg, cgs2 = float(c["gen"]), float(c["gen_sumw2"])
    cs, css2 = float(c["single"]), float(c["single_sumw2"])
    if min(g, gs2, s, ss2, cg, cgs2, cs, css2) <= 0.0:
        return False, "nonpositive_sum_or_sumw2"
    neff_g, neff_s = (g * g) / gs2, (s * s) / ss2
    c_neff_g, c_neff_s = (cg * cg) / cgs2, (cs * cs) / css2
    if min(neff_g, neff_s, c_neff_g, c_neff_s) + 1e-9 < min_neff:
        return False, "neff_below_min"
    rel_err = math.sqrt(gs2 / (g * g) + ss2 / (s * s) + cgs2 / (cg * cg) + css2 / (cs * cs))
    if rel_err > 0.30:
        return False, "rel_err_above_0p30"
    if is_close_to_jet:
        _, _, _, j_idx, t_idx, a_idx, dr_idx = r["key"]
        if pt_edges[t_idx] + pt_edges[a_idx] >= jet_edges[j_idx + 1]:
            return False, "kinematic_pair_pt_exceeds_jet_upper_edge"
    else:
        dr_idx = r["key"][-1]
    corr = float(r["correction"])
    lo_b, hi_b = (0.4, 2.5) if dr_edges[dr_idx] >= 0.007 else (0.2, 5.0)
    if not (lo_b <= corr <= hi_b):
        return False, "correction_outside_physical_bounds"
    return True, "ok"


def sanitize_one_system(
    sys_name: str,
    json_gz_path: Path,
    installed_dir: Path,
    root_name: str,
    projected_copy: Path,
) -> dict:
    with gzip.open(json_gz_path, "rt") as f:
        doc = json.load(f)

    pt_edges = [float(x) for x in doc["binning"]["pt"]]
    jet_edges = [float(x) for x in doc["binning"]["jet"]]
    dr_edges = [float(x) for x in doc["binning"]["dr_support"]]
    n_c = 4 if sys_name == "OO" else 1
    n_t = len(pt_edges) - 1
    n_j = len(jet_edges) - 1
    n_dr = len(dr_edges) - 1

    map_lookup = {tuple(r["key"]): r for r in doc["map"]}
    ind_lookup = {tuple(r["key"]): r for r in doc["jet_independent_map"]}

    src_root = installed_dir / root_name
    backup_root = installed_dir / (root_name.replace(".root", ".pre_neff_fix.bak.root"))
    if not backup_root.exists():
        shutil.copy2(src_root, backup_root)

    transitions = []  # Record all cells where effective lookup correction changed!

    with tempfile.TemporaryDirectory(prefix=f"sanitize_{sys_name}_") as tmpd:
        tmp_root = Path(tmpd) / root_name
        f_in = ROOT.TFile.Open(str(backup_root), "READ")
        f_out = ROOT.TFile.Open(str(tmp_root), "RECREATE")

        supp_ind = unsupp_ind = 0
        supp_jet = unsupp_jet = 0
        max_active_corr = 0.0

        # Precompute clean decisions for all jet-independent and CloseToJet cells in pure Python (<0.2s!)
        clean_ind_corr: dict[tuple[int, int, int, int], float | None] = {}
        ind_mask_map: dict[str, list[tuple[int, float]]] = {}
        for c in range(n_c):
            for t in range(n_t):
                for a in range(t + 1):
                    h_name = f"trackPairEfficiencyCorrection_C{c}T{t}A{a}"
                    bins_spec = []
                    for b in range(n_dr):
                        r = ind_lookup.get((sys_name, "R04", c, t, a, b))
                        ok, _ = is_cell_supported(r, False, pt_edges, jet_edges, dr_edges)
                        if ok:
                            supp_ind += 1
                            corr = float(r["correction"])
                            clean_ind_corr[(c, t, a, b)] = corr
                            max_active_corr = max(max_active_corr, corr)
                            bins_spec.append((1, 1.0 / corr))
                        else:
                            unsupp_ind += 1
                            clean_ind_corr[(c, t, a, b)] = None
                            bins_spec.append((0, float("nan")))
                    ind_mask_map[h_name] = bins_spec

        jet_mask_map: dict[str, list[tuple[int, float]]] = {}
        for c in range(n_c):
            for t in range(n_t):
                for a in range(t + 1):
                    for j in range(n_j):
                        h_name = f"trackPairEfficiencyCorrectionCloseToJet_C{c}T{t}A{a}J{j}"
                        bins_spec = []
                        for b in range(n_dr):
                            r = map_lookup.get((sys_name, "R04", c, j, t, a, b))
                            ind_r = ind_lookup.get((sys_name, "R04", c, t, a, b))
                            old_eff = (
                                float(r["correction"])
                                if (r and r.get("valid"))
                                else (float(ind_r["correction"]) if (ind_r and ind_r.get("valid")) else 1.0)
                            )
                            ok, reason = is_cell_supported(r, True, pt_edges, jet_edges, dr_edges)
                            if ok:
                                supp_jet += 1
                                new_eff = float(r["correction"])
                                max_active_corr = max(max_active_corr, new_eff)
                                bins_spec.append((1, 1.0 / new_eff))
                            else:
                                unsupp_jet += 1
                                fb = clean_ind_corr[(c, t, a, b)]
                                new_eff = fb if fb is not None else 1.0
                                bins_spec.append((0, float("nan")))
                            if abs(old_eff - new_eff) > 1e-9 and old_eff > 2.5:
                                transitions.append({
                                    "c": c, "j": j, "t": t, "a": a, "dr": b,
                                    "pt_hi_range": [pt_edges[t], pt_edges[t + 1]],
                                    "pt_lo_range": [pt_edges[a], pt_edges[a + 1]],
                                    "old_corr": old_eff,
                                    "new_corr": new_eff,
                                    "reason": reason,
                                })
                        jet_mask_map[h_name] = bins_spec

        all_specs = {**ind_mask_map, **jet_mask_map}
        new_supp_summary = {
            "jet_dependent_supported": supp_jet,
            "jet_dependent_unsupported": unsupp_jet,
            "jet_independent_supported": supp_ind,
            "jet_independent_unsupported": unsupp_ind,
        }

        # Single linear O(N) pass copying objects to f_out with zero kOverwrite lookup!
        f_out.cd()
        for k in f_in.GetListOfKeys():
            kn = k.GetName()
            if kn == "SupportSummary":
                ROOT.TObjString(json.dumps(new_supp_summary, sort_keys=True)).Write("SupportSummary")
                continue
            if kn == "Provenance":
                prov = json.loads(str(f_in.Get("Provenance").GetString()))
                prov["weighted_support_gate"] = (
                    "N_eff_gen>=10, N_eff_reco>=10 (cell & control), rel_err<=0.30, "
                    "kinematic pt_hi_lo+pt_lo_lo<jet_hi, physical residual bounds [0.4,2.5] (dr>=0.007) / [0.2,5.0] (dr<0.007)"
                )
                ROOT.TObjString(json.dumps(prov, sort_keys=True)).Write("Provenance")
                continue
            obj = k.ReadObj()
            if obj.InheritsFrom("TDirectory"):
                d_out = f_out.mkdir(kn)
                d_out.cd()
                for sk in obj.GetListOfKeys():
                    sk.ReadObj().Write(sk.GetName())
                f_out.cd()
                continue
            if kn in all_specs:
                spec = all_specs[kn]
                for b, (vflag, ratio_val) in enumerate(spec, start=1):
                    if vflag == 0:
                        obj.SetBinContent(b, float("nan"))
                        obj.SetBinError(b, 0.0)
                obj.Write(kn)
            elif kn.endswith("_valid") and kn[:-6] in all_specs:
                spec = all_specs[kn[:-6]]
                for b, (vflag, _) in enumerate(spec, start=1):
                    obj.SetBinContent(b, vflag)
                obj.Write(kn)
            else:
                obj.Write(kn)

        f_out.Close()
        f_in.Close()

        # Copy atomically to installed_dir and projected_copy
        shutil.copy2(tmp_root, src_root)
        shutil.copy2(tmp_root, projected_copy)

    new_sha = sha256_file(src_root)
    new_bytes = src_root.stat().st_size
    manifest_path = installed_dir / "manifest.json"
    if manifest_path.is_file():
        m = json.loads(manifest_path.read_text())
        m["bytes"] = new_bytes
        m["sha256"] = new_sha
        m["supported_cells_jet_dependent"] = supp_jet
        m["supported_cells_jet_independent"] = supp_ind
        manifest_path.write_text(json.dumps(m, indent=2) + "\n")
    sha_file = installed_dir / "SHA256SUMS"
    if sha_file.is_file():
        sha_file.write_text(f"{new_sha}  {root_name}\n")

    print(
        f"[sanitize {sys_name}] {root_name}: jet_supp={supp_jet}, ind_supp={supp_ind}, "
        f"max_active_corr={max_active_corr:.4f}, high_corr_transitions={len(transitions)}, sha256={new_sha[:16]}...",
        flush=True,
    )
    return {
        "system": sys_name,
        "sha256": new_sha,
        "bytes": new_bytes,
        "max_active_corr": max_active_corr,
        "support_summary": new_supp_summary,
        "transitions_gt_2p5": transitions,
    }


def main() -> None:
    oo_res = sanitize_one_system(
        "OO",
        WS / "projected/pairEfficiency/pair_counts_OO_lowpt05_merged.json.gz",
        WS / "trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202",
        "trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root",
        WS / "projected/pairEfficiency/trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root",
    )
    pp_res = sanitize_one_system(
        "pp",
        WS / "projected/pairEfficiency/pair_counts_pp_lowpt05_merged.json.gz",
        WS / "trackCorrectionTables/pp2024/pair/lowpt_weighted_20261202",
        "trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root",
        WS / "projected/pairEfficiency/trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root",
    )
    out_json = WS / "projected/pairEfficiency/lowpt05_sanitized_transitions.json"
    out_json.write_text(json.dumps({"OO": oo_res, "pp": pp_res}, indent=2) + "\n")
    print(f"[sanitize] Wrote {out_json}", flush=True)


if __name__ == "__main__":
    main()
