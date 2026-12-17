#!/usr/bin/env python3
"""Cross-Generator (HERWIG 7 CH3 vs. PYTHIA 8 CP5) & Track-Particle Smearing Evaluator for Run-3 EECs.

Provides three quantitative evaluation workflows using uproot + NumPy (no PyROOT runtime required):
  1. Cross-generator 2D jet-pT unfolding evaluation:
     - Cross-generator MC closure: unfold HERWIG 7 reco EEC M_herwig with PYTHIA 8 response
       (Ad_pythia, T2_pythia) and compare against HERWIG 7 generator truth T2_herwig.
     - Data response-model systematic: unfold ppRef 5.36 TeV data M_data with HERWIG 7 response
       vs. PYTHIA 8 response (supporting both dataMatched and native companion priors).
  2. Close-pair efficiency fragmentation systematic:
     - Compares HERWIG 7 vs. PYTHIA 8 RecoReco / RecoGen pair ratios after AN-2023/081 Sec. 7.5.1
       wide-angle control-plateau normalization (Delta-r_geom >= 0.10), quantifying the residual
       fragmentation/hadronization shift in the active Delta-r < 0.10 tracking-pair domain.
  3. Run-3 track-particle pair smearing table audit & forward-folding shift:
     - Reads projected FilledHistograms 279 ROOT files containing
       particleDeltaRResponseMatrix/particleDeltaRResponseMatrix_C*J*T* (TH2D) and
       particlePairPtClosure/particlePairPtClosure_C*J*T* (TH1D), validates compatibility with
       SmearingProvider, reports angular resolution & momentum-weight closure metrics, and
       propagates the exact conditional angular transition matrix onto an EEC spectrum.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import uproot

from reweightRun3Gen2DPrior import (
    DELTA_R_EDGES,
    DR_GEOM_CENTERS,
    DR_WIDTHS,
    REPORT_JET_SPECS,
    WIN,
    normalize_window_density,
    unfold_rectangular_bayes,
)

PLATEAU_MIN_DR = 0.10
ACTIVE_PAIR_MAX_DR = 0.10
CORE_PAIR_MAX_DR = 0.03
CJT_SUFFIX_RE = re.compile(r"_C(\d+)J(\d+)T(\d+)$")


def evaluate_cross_generator_unfolding(
    measured_herwig: np.ndarray,
    Ad_pythia: np.ndarray,
    T2_pythia: np.ndarray,
    T2_herwig: np.ndarray,
    *,
    measured_data: np.ndarray | None = None,
    Ad_herwig: np.ndarray | None = None,
    n_iter: int = 5,
    zero_low_reco_bins: int = 2,
) -> dict[str, Any]:
    """Evaluate PYTHIA-unfolds-HERWIG cross-closure and optional Data(HERWIG vs PYTHIA) shift."""
    m_hw = np.asarray(measured_herwig, dtype=float).copy()
    ad_py = np.asarray(Ad_pythia, dtype=float).copy()
    t2_py = np.asarray(T2_pythia, dtype=float).copy()
    t2_hw = np.asarray(T2_herwig, dtype=float).copy()
    if zero_low_reco_bins > 0:
        m_hw[:zero_low_reco_bins, :] = 0.0
        ad_py[:zero_low_reco_bins, :, :] = 0.0
    t2_py = np.maximum(t2_py, np.sum(ad_py, axis=0))

    u_hw_via_py = unfold_rectangular_bayes(m_hw, ad_py, t2_py, n_iter=n_iter)

    win_centers = DR_GEOM_CENTERS[WIN]
    collinear_mask = win_centers < 0.05
    wide_mask = win_centers >= 0.15

    cross_closure_bins: dict[str, Any] = {}
    for jkey, jbins, jlabel in REPORT_JET_SPECS:
        q_unf = normalize_window_density(np.sum(u_hw_via_py[jbins, :], axis=0))
        q_tru = normalize_window_density(np.sum(t2_hw[jbins, :], axis=0))
        rel = np.where(q_tru[WIN] > 1e-15, (q_unf[WIN] - q_tru[WIN]) / np.maximum(q_tru[WIN], 1e-15), 0.0)
        cross_closure_bins[jkey] = {
            "jet_label": jlabel,
            "max_abs_nonclosure_pct": float(100.0 * np.max(np.abs(rel))),
            "rms_nonclosure_pct": float(100.0 * np.sqrt(np.mean(rel ** 2))),
            "collinear_rms_pct": float(100.0 * np.sqrt(np.mean(rel[collinear_mask] ** 2))),
            "wide_angle_rms_pct": float(100.0 * np.sqrt(np.mean(rel[wide_mask] ** 2))),
            "rel_nonclosure_window": rel.tolist(),
        }

    result: dict[str, Any] = {
        "n_iter": n_iter,
        "cross_generator_closure": cross_closure_bins,
    }

    if measured_data is not None and Ad_herwig is not None:
        m_dat = np.asarray(measured_data, dtype=float).copy()
        ad_hw = np.asarray(Ad_herwig, dtype=float).copy()
        t2_hw_eff = t2_hw.copy()
        if zero_low_reco_bins > 0:
            m_dat[:zero_low_reco_bins, :] = 0.0
            ad_hw[:zero_low_reco_bins, :, :] = 0.0
        t2_hw_eff = np.maximum(t2_hw_eff, np.sum(ad_hw, axis=0))

        u_dat_py = unfold_rectangular_bayes(m_dat, ad_py, t2_py, n_iter=n_iter)
        u_dat_hw = unfold_rectangular_bayes(m_dat, ad_hw, t2_hw_eff, n_iter=n_iter)
        data_shift_bins: dict[str, Any] = {}
        for jkey, jbins, jlabel in REPORT_JET_SPECS:
            q_py = normalize_window_density(np.sum(u_dat_py[jbins, :], axis=0))
            q_hw = normalize_window_density(np.sum(u_dat_hw[jbins, :], axis=0))
            rel_shift = np.where(q_py[WIN] > 1e-15, (q_hw[WIN] - q_py[WIN]) / np.maximum(q_py[WIN], 1e-15), 0.0)
            data_shift_bins[jkey] = {
                "jet_label": jlabel,
                "max_abs_rel_shift_pct": float(100.0 * np.max(np.abs(rel_shift))),
                "rms_rel_shift_pct": float(100.0 * np.sqrt(np.mean(rel_shift ** 2))),
                "collinear_rms_pct": float(100.0 * np.sqrt(np.mean(rel_shift[collinear_mask] ** 2))),
                "wide_angle_rms_pct": float(100.0 * np.sqrt(np.mean(rel_shift[wide_mask] ** 2))),
                "rel_shift_window": rel_shift.tolist(),
            }
        result["data_response_model_shift"] = data_shift_bins

    return result


def compute_plateau_normalized_pair_correction(
    reco_reco: np.ndarray,
    reco_gen: np.ndarray,
    *,
    plateau_min_dr: float = PLATEAU_MIN_DR,
    active_max_dr: float = ACTIVE_PAIR_MAX_DR,
    clamp_bounds: tuple[float, float] = (0.50, 2.00),
) -> np.ndarray:
    """Compute control-plateau-normalized close-pair efficiency multiplicative correction C(Delta r).

    Following AN-2023/081 Sec. 7.5.1:
      1. Form raw ratio R(Delta r) = RecoReco(Delta r) / RecoGen(Delta r).
      2. Compute plateau scale P = sum(RecoReco[Delta-r >= plateau_min_dr]) / sum(RecoGen[Delta-r >= plateau_min_dr]).
      3. Normalized pair efficiency eps_pair(Delta r) = R(Delta r) / P.
      4. Multiplicative correction applied to data/reco pairs for Delta-r < active_max_dr is
         C(Delta r) = 1 / eps_pair(Delta r) = P * RecoGen(Delta r) / RecoReco(Delta r),
         and C(Delta r) = 1.0 for Delta-r >= active_max_dr.
    """
    rr = np.asarray(reco_reco, dtype=float)
    rg = np.asarray(reco_gen, dtype=float)
    if rr.shape != (32,) or rg.shape != (32,):
        raise ValueError(f"Expected 32-bin Delta-r pair spectra, got {rr.shape} and {rg.shape}")

    plateau_mask = (DR_GEOM_CENTERS >= plateau_min_dr) & (DR_GEOM_CENTERS < 0.40)
    rr_plat = float(np.sum(rr[plateau_mask]))
    rg_plat = float(np.sum(rg[plateau_mask]))
    plateau_scale = (rr_plat / rg_plat) if (rr_plat > 0.0 and rg_plat > 0.0) else 1.0

    corr = np.ones(32, dtype=float)
    active_mask = DR_GEOM_CENTERS < active_max_dr
    lo_c, hi_c = clamp_bounds
    for b in np.where(active_mask)[0]:
        if rr[b] > 0.0 and rg[b] > 0.0:
            raw_c = plateau_scale * (rg[b] / rr[b])
            corr[b] = float(np.clip(raw_c, lo_c, hi_c))
    return corr


def evaluate_herwig7_pair_efficiency_shift(
    pythia_pairs: dict[str, tuple[np.ndarray, np.ndarray]],
    herwig_pairs: dict[str, tuple[np.ndarray, np.ndarray]],
) -> dict[str, Any]:
    """Compare plateau-normalized close-pair corrections C(Delta r) between PYTHIA 8 and HERWIG 7.

    Parameters
    ----------
    pythia_pairs, herwig_pairs : dict mapping bin key (e.g. 'C0J4T1') -> (reco_reco_32, reco_gen_32)
    """
    shared_keys = sorted(set(pythia_pairs.keys()) & set(herwig_pairs.keys()))
    if not shared_keys:
        raise ValueError("No overlapping (C, J, T) bin keys between PYTHIA 8 and HERWIG 7 pair maps")

    active_mask = (DR_GEOM_CENTERS >= DELTA_R_EDGES[4]) & (DR_GEOM_CENTERS < ACTIVE_PAIR_MAX_DR)
    core_mask = (DR_GEOM_CENTERS >= DELTA_R_EDGES[4]) & (DR_GEOM_CENTERS < CORE_PAIR_MAX_DR)

    per_bin: dict[str, Any] = {}
    for key in shared_keys:
        c_py = compute_plateau_normalized_pair_correction(*pythia_pairs[key])
        c_hw = compute_plateau_normalized_pair_correction(*herwig_pairs[key])
        rel = np.where(c_py > 1e-15, (c_hw - c_py) / c_py, 0.0)
        per_bin[key] = {
            "active_max_abs_shift_pct": float(100.0 * np.max(np.abs(rel[active_mask]))),
            "active_rms_shift_pct": float(100.0 * np.sqrt(np.mean(rel[active_mask] ** 2))),
            "core_max_abs_shift_pct": float(100.0 * np.max(np.abs(rel[core_mask]))),
            "pythia_correction": c_py.tolist(),
            "herwig_correction": c_hw.tolist(),
            "rel_shift": rel.tolist(),
        }

    return {
        "n_bins_compared": len(shared_keys),
        "plateau_min_dr": PLATEAU_MIN_DR,
        "active_pair_max_dr": ACTIVE_PAIR_MAX_DR,
        "bins": per_bin,
    }


def load_projected_pair_spectra_uproot(
    reco_reco_root: Path,
    reco_gen_root: Path,
    hist_prefix: str = "energyEnergyCorrelator/energyEnergyCorrelator_Signal",
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Load matching 32-bin TH1D RecoReco and RecoGen pair spectra across C*J*T* via uproot."""
    out: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    with uproot.open(reco_reco_root) as f_rr, uproot.open(reco_gen_root) as f_rg:
        rr_keys = {k.split(";")[0]: k for k in f_rr.keys()}
        rg_keys = {k.split(";")[0]: k for k in f_rg.keys()}
        for clean_key in sorted(set(rr_keys.keys()) & set(rg_keys.keys())):
            if not clean_key.startswith(hist_prefix):
                continue
            m = CJT_SUFFIX_RE.search(clean_key)
            if not m:
                continue
            vals_rr, _ = f_rr[rr_keys[clean_key]].to_numpy()
            vals_rg, _ = f_rg[rg_keys[clean_key]].to_numpy()
            if vals_rr.shape == (32,) and vals_rg.shape == (32,):
                tag = f"C{m.group(1)}J{m.group(2)}T{m.group(3)}"
                out[tag] = (np.asarray(vals_rr, dtype=float), np.asarray(vals_rg, dtype=float))
    if not out:
        raise ValueError(
            f"No matching 32-bin '{hist_prefix}_C*J*T*' histograms found in {reco_reco_root} and {reco_gen_root}"
        )
    return out


def evaluate_particle_smearing_tables(
    smearing_root: Path,
    *,
    reference_eec_32: np.ndarray | None = None,
) -> dict[str, Any]:
    """Audit projected FilledHistograms 279 smearing tables via uproot and compute folded EEC shift.

    Matches SmearingProvider conventions:
      - TH2D 'particleDeltaRResponseMatrix/particleDeltaRResponseMatrix_C%dJ%dT%d'
        with X = reco DeltaR, Y = gen DeltaR.
      - TH1D 'particlePairPtClosure/particlePairPtClosure_C%dJ%dT%d'
        with X = (pT1*pT2)_reco^n / (pT1*pT2)_gen^n.
    """
    if reference_eec_32 is None:
        # Smooth physical EEC template peaking near Delta-r ~ 0.035 for forward-folding sensitivity
        dr = DR_GEOM_CENTERS
        ref_density = (dr / 0.035) ** 0.8 / (1.0 + (dr / 0.035) ** 2.2)
        reference_eec_32 = ref_density * DR_WIDTHS

    ref_counts = np.asarray(reference_eec_32, dtype=float)
    if ref_counts.shape != (32,):
        raise ValueError(f"reference_eec_32 must have shape (32,), got {ref_counts.shape}")
    q_ref = normalize_window_density(ref_counts)

    angular_bins: dict[str, Any] = {}
    weight_bins: dict[str, Any] = {}

    with uproot.open(smearing_root) as f:
        clean_map = {k.split(";")[0]: k for k in f.keys()}

        for clean_key, raw_key in sorted(clean_map.items()):
            if clean_key.startswith("particleDeltaRResponseMatrix/particleDeltaRResponseMatrix_"):
                m = CJT_SUFFIX_RE.search(clean_key)
                if not m:
                    continue
                tag = f"C{m.group(1)}J{m.group(2)}T{m.group(3)}"
                mat, x_edges, y_edges = f[raw_key].to_numpy()
                mat = np.maximum(0.0, np.asarray(mat, dtype=float))
                total_entries = float(np.sum(mat))
                x_centers = 0.5 * (x_edges[:-1] + x_edges[1:])
                y_centers = 0.5 * (y_edges[:-1] + y_edges[1:])

                # Build column-stochastic P(reco x | gen y) matching SmearingProvider::GetSmearedValue
                col_sums = np.sum(mat, axis=0)
                P_xy = np.eye(mat.shape[0], mat.shape[1], dtype=float)
                for y_idx in range(mat.shape[1]):
                    if col_sums[y_idx] > 0.0:
                        P_xy[:, y_idx] = mat[:, y_idx] / col_sums[y_idx]

                # Compute conditional bias and RMS over populated generator columns in analysis window
                biases = []
                rmses = []
                diag_probs = []
                for y_idx in range(mat.shape[1]):
                    if col_sums[y_idx] <= 0.0:
                        continue
                    yc = y_centers[y_idx]
                    if not (0.008 <= yc <= 0.39):
                        continue
                    prob = P_xy[:, y_idx]
                    mean_x = float(np.sum(prob * x_centers))
                    var_x = float(np.sum(prob * ((x_centers - yc) ** 2)))
                    biases.append(mean_x - yc)
                    rmses.append(float(np.sqrt(max(var_x, 0.0))))
                    if y_idx < mat.shape[0]:
                        diag_probs.append(float(prob[y_idx]))

                entry: dict[str, Any] = {
                    "shape": list(mat.shape),
                    "total_weight": total_entries,
                    "populated": total_entries > 0.0,
                    "mean_abs_dr_bias": float(np.mean(np.abs(biases))) if biases else 0.0,
                    "mean_dr_resolution_rms": float(np.mean(rmses)) if rmses else 0.0,
                    "mean_off_diagonal_migration_pct": (
                        float(100.0 * (1.0 - np.mean(diag_probs))) if diag_probs else 0.0
                    ),
                }
                if mat.shape == (32, 32) and total_entries > 0.0:
                    smeared_counts = P_xy @ ref_counts
                    q_smear = normalize_window_density(smeared_counts)
                    rel_fold = np.where(
                        q_ref[WIN] > 1e-15, (q_smear[WIN] - q_ref[WIN]) / np.maximum(q_ref[WIN], 1e-15), 0.0
                    )
                    entry["folded_eec_max_abs_shift_pct"] = float(100.0 * np.max(np.abs(rel_fold)))
                    entry["folded_eec_rms_shift_pct"] = float(100.0 * np.sqrt(np.mean(rel_fold ** 2)))
                angular_bins[tag] = entry

            elif clean_key.startswith("particlePairPtClosure/particlePairPtClosure_"):
                m = CJT_SUFFIX_RE.search(clean_key)
                if not m:
                    continue
                tag = f"C{m.group(1)}J{m.group(2)}T{m.group(3)}"
                vals, edges = f[raw_key].to_numpy()
                vals = np.maximum(0.0, np.asarray(vals, dtype=float))
                tot = float(np.sum(vals))
                centers = 0.5 * (edges[:-1] + edges[1:])
                if tot > 0.0:
                    prob = vals / tot
                    mean_scale = float(np.sum(prob * centers))
                    rms_scale = float(np.sqrt(max(np.sum(prob * ((centers - mean_scale) ** 2)), 0.0)))
                else:
                    mean_scale = 1.0
                    rms_scale = 0.0
                weight_bins[tag] = {
                    "n_bins": int(len(vals)),
                    "total_weight": tot,
                    "populated": tot > 0.0,
                    "mean_weight_ratio": mean_scale,
                    "weight_ratio_rms": rms_scale,
                }

    if not angular_bins and not weight_bins:
        raise ValueError(
            f"No SmearingProvider histograms ('particleDeltaRResponseMatrix_C*J*T*' or "
            f"'particlePairPtClosure_C*J*T*') found in {smearing_root}"
        )

    return {
        "smearing_file": str(smearing_root),
        "n_angular_matrices": len(angular_bins),
        "n_populated_angular_matrices": sum(1 for v in angular_bins.values() if v["populated"]),
        "n_weight_closures": len(weight_bins),
        "n_populated_weight_closures": sum(1 for v in weight_bins.values() if v["populated"]),
        "angular_response": angular_bins,
        "energy_weight_closure": weight_bins,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Evaluate HERWIG 7 vs PYTHIA 8 unfolding/pair systematics and Run-3 track-particle smearing tables."
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_unf = sub.add_parser("unfolding", help="Cross-generator unfolding closure & data response-model shift")
    p_unf.add_argument("--input-npz", type=Path, required=True, help="NPZ with measured_herwig, Ad_pythia, T2_pythia, T2_herwig (+ optional measured_data, Ad_herwig)")
    p_unf.add_argument("--n-iter", type=int, default=5)
    p_unf.add_argument("--output-json", type=Path, required=True)

    p_pair = sub.add_parser("pair-efficiency", help="HERWIG 7 vs PYTHIA 8 close-pair efficiency fragmentation shift")
    p_pair.add_argument("--pythia-reco-reco", type=Path, required=True)
    p_pair.add_argument("--pythia-reco-gen", type=Path, required=True)
    p_pair.add_argument("--herwig-reco-reco", type=Path, required=True)
    p_pair.add_argument("--herwig-reco-gen", type=Path, required=True)
    p_pair.add_argument("--hist-prefix", default="energyEnergyCorrelator/energyEnergyCorrelator_Signal")
    p_pair.add_argument("--output-json", type=Path, required=True)

    p_smear = sub.add_parser("smearing", help="Audit projected FilledHistograms 279 particle smearing ROOT file")
    p_smear.add_argument("--smearing-root", type=Path, required=True)
    p_smear.add_argument("--output-json", type=Path, required=True)

    args = parser.parse_args(argv)
    if args.command == "unfolding":
        with np.load(args.input_npz) as b:
            report = evaluate_cross_generator_unfolding(
                b["measured_herwig"],
                b["Ad_pythia"],
                b["T2_pythia"],
                b["T2_herwig"],
                measured_data=b["measured_data"] if "measured_data" in b else None,
                Ad_herwig=b["Ad_herwig"] if "Ad_herwig" in b else None,
                n_iter=args.n_iter,
            )
    elif args.command == "pair-efficiency":
        py_map = load_projected_pair_spectra_uproot(args.pythia_reco_reco, args.pythia_reco_gen, args.hist_prefix)
        hw_map = load_projected_pair_spectra_uproot(args.herwig_reco_reco, args.herwig_reco_gen, args.hist_prefix)
        report = evaluate_herwig7_pair_efficiency_shift(py_map, hw_map)
    elif args.command == "smearing":
        report = evaluate_particle_smearing_tables(args.smearing_root)
    else:
        raise SystemExit(f"Unsupported subcommand {args.command!r}")

    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(report, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
