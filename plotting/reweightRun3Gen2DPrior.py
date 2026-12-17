#!/usr/bin/env python3
"""Generator-Level 2D (pT_gen, Delta-r_gen) Quenched-Prior Reweighting Utility for Run-3 OO EECs.

Evaluates the joint (pT_gen, Delta-r_gen) unfolding prior systematic (kUnfoldingTruth) on
PYTHIA 8 + HIJING OO unfolding responses using external quenched-vs-vacuum theory tables
(e.g. JEWEL 2.6.0 with/without medium recoils, Hybrid model with/without wake & elastic
Moliere scattering) or data-driven unfolded OO/pp ratios.

Methodological Contract (Generator-Level Prior Invariance):
  Reweighting MUST act strictly on generator truth coordinates (jt, b_gen):
      Ad_rw[jr, jt, b] = Ad[jr, jt, b] * W[jt, b]
      T2_rw[jt, b]     = T2[jt, b]     * W[jt, b]
  so that the conditional forward detector response kernel
      P(reco jr | gen jt, b) = Ad_rw[jr, jt, b] / T2_rw[jt, b] == Ad[jr, jt, b] / T2[jt, b]
  remains mathematically invariant to machine precision (< 1e-12), avoiding the
  reconstructed-level reweighting artifact identified in HIN-26-018 Sec. 4 / AN Sec. 9.5.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import numpy as np

DELTA_R_EDGES = np.array([
    0.0, 0.0014720269, 0.0031607401, 0.0050980365, 0.0073205081,
    0.0098701335, 0.0127950706, 0.0161505664, 0.0200000001, 0.0244160809,
    0.0294822206, 0.0352941097, 0.0419615245, 0.0496104007, 0.0583852121,
    0.0684516994, 0.0800000007, 0.0932482429, 0.1084466621, 0.1258823296,
    0.1458845741, 0.1688312029, 0.1951556372, 0.2253550991, 0.2600000030,
    0.2997447300, 0.3453399877, 0.3976469902, 0.4576537241, 0.5264936107,
    0.6054669139, 0.6960652998, 0.8000000119,
], dtype=float)
DR_WIDTHS = np.diff(DELTA_R_EDGES)
DR_GEOM_CENTERS = np.array([
    0.5 * (DELTA_R_EDGES[0] + DELTA_R_EDGES[1]) if i == 0
    else float(np.sqrt(DELTA_R_EDGES[i] * DELTA_R_EDGES[i + 1]))
    for i in range(len(DELTA_R_EDGES) - 1)
], dtype=float)

JET_EDGES = np.array([5.0, 10.0, 20.0, 30.0, 40.0, 60.0, 80.0, 100.0, 200.0, 300.0, 500.0, 5020.0], dtype=float)
WIN = slice(4, 27)  # [0.00732, 0.39765] -> canonical AN [0.008, 0.39] reporting window

REPORT_JET_SPECS: list[tuple[str, list[int], str]] = [
    ("J3", [3], "30-40 GeV"),
    ("J4", [4], "40-60 GeV"),
    ("J5", [5], "60-80 GeV"),
    ("J6", [6], "80-100 GeV"),
    ("J7", [7], "100-200 GeV"),
    ("J45", [4, 5], "40-80 GeV"),
]


def normalize_window_density(counts_1d: np.ndarray, win: slice = WIN) -> np.ndarray:
    """Convert raw Delta-r bin counts to unit-area probability density 1/(N) dEEC/d(Delta r) on win."""
    c = np.asarray(counts_1d, dtype=float)
    if c.shape != (32,):
        raise ValueError(f"Expected 32-bin Delta-r vector, got shape {c.shape}")
    total = float(np.sum(c[win]))
    if total <= 0.0:
        return np.zeros(32, dtype=float)
    out = np.zeros(32, dtype=float)
    out[win] = c[win] / (total * DR_WIDTHS[win])
    return out


def verify_forward_kernel_invariance(
    Ad_orig: np.ndarray,
    T2_orig: np.ndarray,
    Ad_rw: np.ndarray,
    T2_rw: np.ndarray,
    atol: float = 1e-12,
) -> float:
    """Verify P'(reco jr | gen jt, b) == P(reco jr | gen jt, b) and T'_rw >= sum_jr A'_rw."""
    if Ad_orig.shape != Ad_rw.shape or T2_orig.shape != T2_rw.shape:
        raise ValueError("Original and reweighted response shapes disagree")
    col_sum_rw = np.sum(Ad_rw, axis=0)
    if np.any(T2_rw + atol < col_sum_rw):
        bad = float(np.max(col_sum_rw - T2_rw))
        raise ValueError(f"Reweighted truth violates marginal miss non-negativity by {bad:.3e}")

    populated = (T2_orig > 0.0) & (T2_rw > 0.0) & (np.sum(Ad_orig, axis=0) > 0.0)
    if not np.any(populated):
        return 0.0
    p_orig = np.zeros_like(Ad_orig, dtype=float)
    p_rw = np.zeros_like(Ad_rw, dtype=float)
    p_orig[:, populated] = Ad_orig[:, populated] / T2_orig[None, populated]
    p_rw[:, populated] = Ad_rw[:, populated] / T2_rw[None, populated]
    max_diff = float(np.max(np.abs(p_rw[:, populated] - p_orig[:, populated])))
    if max_diff > atol:
        raise ValueError(
            f"Forward detector kernel P(reco | gen) was distorted by {max_diff:.3e} (> {atol:.1e}); "
            "prior reweighting must act solely on generator coordinates (jt, b_gen)."
        )
    return max_diff


def reweight_2d_response_gen_only(
    Ad: np.ndarray,
    T2: np.ndarray,
    weights_2d: np.ndarray,
    *,
    mode: str = "shape_only",
    clamp_bounds: tuple[float, float] = (0.40, 2.50),
    target_axis: str = "gen",
    zero_low_reco_bins: int = 2,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Reweight a rectangular (n_jet_reco, n_jet_true, 32) EEC response strictly at generator level.

    Parameters
    ----------
    Ad : ndarray, shape (11, 11, 32)
        Matched response counts A[jr, jt, b].
    T2 : ndarray, shape (11, 32)
        Truth marginal counts T[jt, b] (including misses: T >= sum_jr A).
    weights_2d : ndarray, shape (11, 32)
        Quenched-to-vacuum generator ratio W[jt, b_gen].
    mode : {'shape_only', 'joint_2d'}
        - 'shape_only': normalizes W[jt, :] inside each truth jet-pT bin jt so 1D truth jet-pT
          yields sum_b T2[jt, b] are preserved (isolating conditional Delta-r prior feed-in).
        - 'joint_2d': applies the full 2D (pT_gen, Delta-r_gen) weight W[jt, b] directly.
    clamp_bounds : (float, float)
        Positive [min_w, max_w] safety bounds preventing pathological division-by-zero spikes.
    target_axis : str
        Must be 'gen'. Passing 'reco' raises ValueError by contract.
    """
    if target_axis != "gen":
        raise ValueError(
            f"Reco-level prior reweighting (target_axis={target_axis!r}) is forbidden: "
            "reweighting along reco coordinates corrupts P(reco | gen) and creates artificial "
            "unfolded systematics. Supply generator-level (jt, b_gen) weights with target_axis='gen'."
        )
    Ad_arr = np.asarray(Ad, dtype=float)
    T2_arr = np.asarray(T2, dtype=float)
    W_raw = np.asarray(weights_2d, dtype=float)
    if Ad_arr.ndim != 3 or T2_arr.ndim != 2:
        raise ValueError(f"Expected Ad 3D and T2 2D, got {Ad_arr.shape} and {T2_arr.shape}")
    n_jr, n_jt, n_dr = Ad_arr.shape
    if T2_arr.shape != (n_jt, n_dr):
        raise ValueError(f"T2 shape {T2_arr.shape} incompatible with Ad shape {Ad_arr.shape}")
    if W_raw.shape != (n_jt, n_dr):
        raise ValueError(
            f"Generator weight matrix must have shape {(n_jt, n_dr)} (jt, b_gen), got {W_raw.shape}"
        )
    if not np.all(np.isfinite(W_raw)):
        raise ValueError("Non-finite values in generator weight matrix")
    lo_c, hi_c = clamp_bounds
    if not (0.0 < lo_c < hi_c):
        raise ValueError(f"Invalid clamp_bounds {clamp_bounds}")
    if mode not in ("shape_only", "joint_2d"):
        raise ValueError(f"Unsupported mode {mode!r}; expected 'shape_only' or 'joint_2d'")

    W_eff = np.clip(W_raw, lo_c, hi_c).copy()
    if mode == "shape_only":
        for jt in range(n_jt):
            t_sum = float(np.sum(T2_arr[jt, :]))
            rw_sum = float(np.sum(T2_arr[jt, :] * W_eff[jt, :]))
            if t_sum > 0.0 and rw_sum > 0.0:
                W_eff[jt, :] *= t_sum / rw_sum
            else:
                W_eff[jt, :] = 1.0

    if zero_low_reco_bins > 0:
        Ad_base = Ad_arr.copy()
        Ad_base[:zero_low_reco_bins, :, :] = 0.0
    else:
        Ad_base = Ad_arr
    Ad_rw = Ad_base * W_eff[None, :, :]

    T2_base = np.maximum(T2_arr, np.sum(Ad_base, axis=0))
    T2_rw = T2_base * W_eff
    verify_forward_kernel_invariance(Ad_base, T2_base, Ad_rw, T2_rw)
    return Ad_rw, T2_rw, W_eff


def build_theory_weight_grid_from_table(
    table: dict[str, Any],
    jet_edges: np.ndarray = JET_EDGES,
) -> np.ndarray:
    """Interpolate an external quenched-vs-vacuum theory specification (JEWEL 2.6.0 / Hybrid)
    onto the canonical (11, 32) (jt, Delta-r) grid.

    Accepted JSON/dict schemas:
      1) Direct 2D grid:
         {"weights_2d": [[...32 values...] x 11]}
      2) Per-pT-interval curves (either 'ratio' or 'quenched' + 'vacuum' on 'delta_r'):
         {
           "model": "JEWEL_2.6.0_recoils" | "Hybrid_wake",
           "pt_bins": [
             {"pt_low": 20.0, "pt_high": 40.0, "pt_scale": 1.0,
              "delta_r": [...], "ratio": [...]}   # or "quenched": [...], "vacuum": [...]
           ]
         }
         Unlisted guard pT bins inherit the nearest provided truth-pT interval.
    """
    n_jt = len(jet_edges) - 1
    n_dr = len(DELTA_R_EDGES) - 1
    if "weights_2d" in table:
        arr = np.asarray(table["weights_2d"], dtype=float)
        if arr.shape != (n_jt, n_dr):
            raise ValueError(f"weights_2d must have shape {(n_jt, n_dr)}, got {arr.shape}")
        return arr

    pt_bins = table.get("pt_bins")
    if not pt_bins:
        raise ValueError("Theory table must provide either 'weights_2d' or non-empty 'pt_bins'")

    log_target = np.log(np.maximum(DR_GEOM_CENTERS, 1e-6))
    parsed_intervals: list[tuple[float, float, np.ndarray]] = []
    for entry in pt_bins:
        pt_lo = float(entry["pt_low"])
        pt_hi = float(entry["pt_high"])
        pt_scale = float(entry.get("pt_scale", 1.0))
        dr_grid = np.asarray(entry["delta_r"], dtype=float)
        if "ratio" in entry:
            ratio_vals = np.asarray(entry["ratio"], dtype=float)
        elif "quenched" in entry and "vacuum" in entry:
            q_vals = np.asarray(entry["quenched"], dtype=float)
            v_vals = np.asarray(entry["vacuum"], dtype=float)
            ratio_vals = np.where(v_vals > 1e-15, q_vals / np.maximum(v_vals, 1e-15), 1.0)
        else:
            raise ValueError("Each pt_bins entry requires 'ratio' or ('quenched' and 'vacuum')")
        if dr_grid.shape != ratio_vals.shape or dr_grid.ndim != 1 or len(dr_grid) < 2:
            raise ValueError("delta_r and ratio arrays must be 1D with matching length >= 2")
        order = np.argsort(dr_grid)
        log_src = np.log(np.maximum(dr_grid[order], 1e-6))
        interp_r = np.interp(log_target, log_src, ratio_vals[order]) * pt_scale
        parsed_intervals.append((0.5 * (pt_lo + pt_hi), pt_hi - pt_lo, interp_r))

    src_centers = np.array([x[0] for x in parsed_intervals], dtype=float)
    out = np.ones((n_jt, n_dr), dtype=float)
    for jt in range(n_jt):
        hi_eff = min(float(jet_edges[jt + 1]), 600.0)
        c_jt = 0.5 * (float(jet_edges[jt]) + hi_eff)
        nearest_idx = int(np.argmin(np.abs(src_centers - c_jt)))
        out[jt, :] = parsed_intervals[nearest_idx][2]
    return out


def load_theory_table(path: Path) -> dict[str, Any]:
    """Load a theory 2D prior specification from JSON, NPZ, or CSV."""
    if path.suffix.lower() == ".json":
        return json.loads(path.read_text())
    if path.suffix.lower() == ".npz":
        with np.load(path) as data:
            if "weights_2d" in data:
                return {"weights_2d": data["weights_2d"]}
            raise ValueError(f"NPZ file {path} missing 'weights_2d' key")
    if path.suffix.lower() == ".csv":
        by_bin: dict[tuple[float, float], tuple[list[float], list[float], float]] = {}
        with path.open(newline="") as stream:
            for row in csv.DictReader(stream):
                key = (float(row["pt_low"]), float(row["pt_high"]))
                dr_val = float(row["delta_r"])
                if "ratio" in row and row["ratio"] != "":
                    r_val = float(row["ratio"])
                else:
                    q_val = float(row["quenched"])
                    v_val = float(row["vacuum"])
                    r_val = q_val / v_val if v_val > 1e-15 else 1.0
                pt_sc = float(row.get("pt_scale", "1.0") or 1.0)
                rec = by_bin.setdefault(key, ([], [], pt_sc))
                rec[0].append(dr_val)
                rec[1].append(r_val)
        return {
            "pt_bins": [
                {"pt_low": lo, "pt_high": hi, "pt_scale": sc, "delta_r": drs, "ratio": rs}
                for (lo, hi), (drs, rs, sc) in sorted(by_bin.items())
            ]
        }
    raise ValueError(f"Unsupported theory table format: {path}")


def make_benchmark_quenched_table(preset: str) -> dict[str, Any]:
    """Construct smooth physical benchmark (pT_gen, Delta-r_gen) modification templates
    corresponding to JEWEL 2.6.0 (with medium recoils) and Hybrid model (with wake)
    across 10-500 GeV when running standalone stress tests.
    """
    dr = DR_GEOM_CENTERS
    pt_ranges = [(10.0, 20.0), (20.0, 30.0), (30.0, 40.0), (40.0, 60.0), (60.0, 80.0), (80.0, 100.0), (100.0, 200.0), (200.0, 500.0)]
    pt_bins = []
    for lo, hi in pt_ranges:
        pt_mid = 0.5 * (lo + hi)
        damp = (50.0 / max(pt_mid, 25.0)) ** 0.45
        if preset == "jewel_recoils":
            # Moderate collinear narrowing + wide-angle recoil enhancement around Delta-r ~ 0.15-0.38
            wake = 1.0 - 0.04 * damp * np.exp(-((np.log(dr / 0.025)) ** 2) / 0.9) + 0.16 * damp * np.exp(-((np.log(dr / 0.24)) ** 2) / 0.55)
            pt_scale = (pt_mid / 60.0) ** (-0.18)
        elif preset == "hybrid_wake":
            # Mild core depletion + broad wake enhancement at large Delta-r
            wake = 1.0 - 0.03 * damp * np.exp(-((np.log(dr / 0.04)) ** 2) / 0.8) + 0.12 * damp * np.exp(-((np.log(dr / 0.28)) ** 2) / 0.60)
            pt_scale = (pt_mid / 60.0) ** (-0.12)
        else:
            raise ValueError(f"Unknown preset {preset!r}; expected 'jewel_recoils' or 'hybrid_wake'")
        pt_bins.append({
            "pt_low": lo,
            "pt_high": hi,
            "pt_scale": float(pt_scale),
            "delta_r": dr.tolist(),
            "ratio": wake.tolist(),
        })
    return {"model": preset, "pt_bins": pt_bins}


def unfold_rectangular_bayes(
    measured_2d: np.ndarray,
    Ad: np.ndarray,
    T2: np.ndarray,
    n_iter: int = 5,
) -> np.ndarray:
    """D'Agostini iterative Bayesian unfolding on the flattened (11 x 32) rectangular response
    with exact miss efficiency accounting eps[t] = sum_m A[m, t] / T[t].
    """
    m_arr = np.maximum(0.0, np.asarray(measured_2d, dtype=float))
    Ad_arr = np.maximum(0.0, np.asarray(Ad, dtype=float))
    T2_arr = np.maximum(0.0, np.asarray(T2, dtype=float))
    n_jr, n_jt, n_dr = Ad_arr.shape
    if m_arr.shape != (n_jr, n_dr) or T2_arr.shape != (n_jt, n_dr):
        raise ValueError("Incompatible shapes in unfold_rectangular_bayes")
    if n_iter < 1:
        raise ValueError("n_iter must be >= 1")

    # Note: Delta-r bin index b is diagonal in jet-pT unfolding response Ad[jr, jt, b];
    # flatten across (j * 32 + b) so full 352x352 D'Agostini matches RooUnfoldBayes identically.
    m_vec = m_arr.reshape(n_jr * n_dr)
    t_prior = np.maximum(T2_arr.reshape(n_jt * n_dr), 0.0)
    # Build (M, T) conditional transition P(m | t) = A(m, t) / T(t)
    P_mt = np.zeros((n_jr * n_dr, n_jt * n_dr), dtype=float)
    for b in range(n_dr):
        for jt in range(n_jt):
            t_idx = jt * n_dr + b
            denom = T2_arr[jt, b]
            if denom > 0.0:
                for jr in range(n_jr):
                    P_mt[jr * n_dr + b, t_idx] = Ad_arr[jr, jt, b] / denom

    eps = np.sum(P_mt, axis=0)
    u = t_prior.copy()
    for _ in range(n_iter):
        expected_m = P_mt @ u
        ratio_m = np.where(expected_m > 1e-30, m_vec / np.maximum(expected_m, 1e-30), 0.0)
        back_proj = P_mt.T @ ratio_m
        u = np.where(eps > 1e-15, u * back_proj / np.maximum(eps, 1e-15), u)
    return u.reshape(n_jt, n_dr)


def evaluate_prior_shift_summary(
    measured_oo: np.ndarray,
    Ad_nom: np.ndarray,
    T2_nom: np.ndarray,
    weights_2d: np.ndarray,
    *,
    mode: str = "shape_only",
    n_iter: int = 5,
    unfolded_pp_ref: np.ndarray | None = None,
) -> dict[str, Any]:
    """Unfold OO measured counts with nominal vs. generator-reweighted 2D prior and summarize shifts."""
    Ad_rw, T2_rw, W_eff = reweight_2d_response_gen_only(Ad_nom, T2_nom, weights_2d, mode=mode)
    kernel_diff = verify_forward_kernel_invariance(
        np.where(np.arange(Ad_nom.shape[0])[:, None, None] < 2, 0.0, Ad_nom),
        np.maximum(T2_nom, np.sum(np.where(np.arange(Ad_nom.shape[0])[:, None, None] < 2, 0.0, Ad_nom), axis=0)),
        Ad_rw,
        T2_rw,
    )
    u_nom = unfold_rectangular_bayes(measured_oo, Ad_nom, T2_nom, n_iter=n_iter)
    u_rw = unfold_rectangular_bayes(measured_oo, Ad_rw, T2_rw, n_iter=n_iter)

    bins_report: dict[str, Any] = {}
    for jkey, jbins, jlabel in REPORT_JET_SPECS:
        q_nom = normalize_window_density(np.sum(u_nom[jbins, :], axis=0))
        q_rw = normalize_window_density(np.sum(u_rw[jbins, :], axis=0))
        rel_shift = np.where(q_nom[WIN] > 1e-15, (q_rw[WIN] - q_nom[WIN]) / np.maximum(q_nom[WIN], 1e-15), 0.0)
        entry: dict[str, Any] = {
            "jet_label": jlabel,
            "max_abs_rel_shift_pct": float(100.0 * np.max(np.abs(rel_shift))),
            "rms_rel_shift_pct": float(100.0 * np.sqrt(np.mean(rel_shift ** 2))),
            "rel_shift_window": rel_shift.tolist(),
        }
        if unfolded_pp_ref is not None:
            q_pp = normalize_window_density(np.sum(unfolded_pp_ref[jbins, :], axis=0))
            r_nom = np.where(q_pp[WIN] > 1e-15, q_nom[WIN] / np.maximum(q_pp[WIN], 1e-15), 1.0)
            r_rw = np.where(q_pp[WIN] > 1e-15, q_rw[WIN] / np.maximum(q_pp[WIN], 1e-15), 1.0)
            ratio_rel = np.where(r_nom > 1e-15, (r_rw - r_nom) / np.maximum(r_nom, 1e-15), 0.0)
            entry["oo_over_pp_max_abs_rel_shift_pct"] = float(100.0 * np.max(np.abs(ratio_rel)))
        bins_report[jkey] = entry

    return {
        "mode": mode,
        "n_iter": n_iter,
        "forward_kernel_max_abs_diff": kernel_diff,
        "effective_weight_min": float(np.min(W_eff)),
        "effective_weight_max": float(np.max(W_eff)),
        "jet_bins": bins_report,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Generator-level 2D (pT_gen, Delta-r_gen) quenched-prior reweighting utility for OO EECs."
    )
    parser.add_argument("--input-npz", type=Path, required=True, help="NPZ containing measured_oo, Ad_nom, T2_nom (and optional unfolded_pp)")
    parser.add_argument("--theory-table", type=Path, help="External JEWEL/Hybrid JSON, CSV, or NPZ table")
    parser.add_argument("--preset", choices=("jewel_recoils", "hybrid_wake"), help="Use built-in JEWEL 2.6.0 or Hybrid wake template when --theory-table is omitted")
    parser.add_argument("--mode", choices=("shape_only", "joint_2d"), default="shape_only")
    parser.add_argument("--n-iter", type=int, default=5)
    parser.add_argument("--output-json", type=Path, required=True)
    args = parser.parse_args(argv)

    if args.theory_table is not None:
        table = load_theory_table(args.theory_table)
    elif args.preset is not None:
        table = make_benchmark_quenched_table(args.preset)
    else:
        raise SystemExit("Provide either --theory-table or --preset")

    weights_2d = build_theory_weight_grid_from_table(table)
    with np.load(args.input_npz) as bundle:
        measured_oo = bundle["measured_oo"]
        Ad_nom = bundle["Ad_nom"]
        T2_nom = bundle["T2_nom"]
        u_pp = bundle["unfolded_pp"] if "unfolded_pp" in bundle else None

    summary = evaluate_prior_shift_summary(
        measured_oo, Ad_nom, T2_nom, weights_2d, mode=args.mode, n_iter=args.n_iter, unfolded_pp_ref=u_pp
    )
    summary["theory_source"] = str(args.theory_table) if args.theory_table else f"preset:{args.preset}"
    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(summary, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
