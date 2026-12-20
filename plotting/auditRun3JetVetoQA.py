#!/usr/bin/env python3
"""Run-3 Whole-Event Jet Veto QA & JetVetoPtConvention Asymmetry Auditor (OO 2025 & ppRef 2024).

Audits `eecAnalysis` output ROOT files (via uproot, no PyROOT runtime required) across seven
methodology and detector-conditioning invariants motivated by the CMS Run-3 OO/ppRef Jet MiniPOG
and HIN-26-018 / EEC cross-analysis review:

  1. Event-veto bookkeeping conservation (`checked == kept + vetoed`) in `jetVetoEventCounts`
     and `run3JetQA/signalVetoEventsActivity`.
  2. Data vs. MC signal event rejection-rate symmetry (overall and per OO centrality activity bin),
     catching Data/MC calibration asymmetries such as the ~20% MC vs. ~15% Data veto mismatch
     documented in HIN-26-018 when MC jets enter the veto map under mismatched calibration.
  3. Signal (`stream=0`) vs. Mixing Donor (`stream=1`) event-veto parity when mixing is active.
  4. Hot-zone veto completeness: zero surviving eligible jets inside active `configuredJetVetoMap`
     (`map > 0`) cells in `{signal,mixing}EligibleJetEtaPhiAfterVeto`.
  5. Full detector `|eta| <= 5.0` scan retention (verifying forward `1.6 <= |eta| <= 5.0` jets
     are tested before event rejection) and `0.8 <= |eta| <= 1.3` barrel-transition strip
     occupancy diagnostics.
  6. Jet-pT survival slope flatness across `30-200 GeV` (`J3..J7`) from `run3JetQA/selectionPtCounts`
     (stage 5 `trackMax + JetID + event veto` vs. pre-veto `trackMax + JetID` stage 3, with
     automatic stage-1 fallback when `Run3JetID` is explicitly disabled in ppRef MC).
  7. Side-by-side `JetVetoPtConvention` (`stored` vs. `recomputed` vs. `raw`) delta audit when
     alternate-convention Data/MC ROOT files are supplied.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import uproot

PT_BINS_REPORT: list[tuple[str, float, float]] = [
    ("J3_30_40", 30.0, 40.0),
    ("J4_40_60", 40.0, 60.0),
    ("J5_60_80", 60.0, 80.0),
    ("J6_80_100", 80.0, 100.0),
    ("J7_100_200", 100.0, 200.0),
]

ACTIVITY_LABELS = ["pp_or_neg1", "cent_0_30", "cent_30_50", "cent_50_90", "cent_90_100"]


def _read_tnamed_or_objstring(directory: Any, key: str) -> str | None:
    """Extract string value from a ROOT TNamed (fTitle) or TObjString (fString) via uproot."""
    matches = [k for k in directory.keys(recursive=False) if k.split(";")[0] == key]
    if not matches:
        return None
    obj = directory[matches[-1]]
    if hasattr(obj, "all_members"):
        members = obj.all_members
        if "fTitle" in members and isinstance(members["fTitle"], str) and members["fTitle"]:
            return members["fTitle"]
        if "fString" in members and isinstance(members["fString"], str):
            return members["fString"]
    if hasattr(obj, "member"):
        for mname in ("fTitle", "fString"):
            try:
                val = obj.member(mname)
                if isinstance(val, str) and val:
                    return val
            except Exception:
                pass
    if isinstance(obj, str):
        return obj
    s_repr = str(obj)
    if s_repr.startswith("<TObjString ") and "'" in s_repr:
        parts = s_repr.split("'")
        if len(parts) >= 2:
            return parts[1]
    return s_repr


def _binomial_rate_and_err(k: float, n: float) -> tuple[float, float]:
    if n <= 0.0:
        return 0.0, 0.0
    p = min(max(k / n, 0.0), 1.0)
    err = math.sqrt(max(p * (1.0 - p) / n, 0.0))
    return p, err


def extract_veto_qa_from_root(root_path: Path) -> dict[str, Any]:
    """Extract all event-veto and Run3JetQA histograms/metadata from an eecAnalysis ROOT file."""
    with uproot.open(root_path) as f:
        top_keys = {k.split(";")[0]: k for k in f.keys(recursive=False)}
        veto_dir: Any = f
        veto_keys = top_keys
        if "jetVetoEventCounts" not in veto_keys and "eventQA" in top_keys:
            ev_qa = f[top_keys["eventQA"]]
            ev_qa_keys = {k.split(";")[0]: k for k in ev_qa.keys(recursive=False)}
            if "jetVetoEventCounts" in ev_qa_keys:
                veto_dir = ev_qa
                veto_keys = ev_qa_keys
        if "jetVetoEventCounts" not in veto_keys:
            raise ValueError(
                f"{root_path} does not contain 'jetVetoEventCounts' (was ApplyJetVeto 1 enabled?)"
            )

        ev_vals, _ = veto_dir[veto_keys["jetVetoEventCounts"]].to_numpy()
        ev_vals = np.asarray(ev_vals, dtype=float)
        if ev_vals.shape != (6,):
            raise ValueError(f"Expected 6 bins in jetVetoEventCounts, got {ev_vals.shape}")

        sig_before, eta_edges, phi_edges = veto_dir[veto_keys["signalEligibleJetEtaPhiBeforeVeto"]].to_numpy()
        sig_after, _, _ = veto_dir[veto_keys["signalEligibleJetEtaPhiAfterVeto"]].to_numpy()
        mix_before, _, _ = veto_dir[veto_keys["mixingEligibleJetEtaPhiBeforeVeto"]].to_numpy()
        mix_after, _, _ = veto_dir[veto_keys["mixingEligibleJetEtaPhiAfterVeto"]].to_numpy()

        metadata: dict[str, str | None] = {
            "JetVetoPtConvention": None,
            "JECState": None,
            "JetIDState": None,
            "JetIDTable": None,
            "PpL1FastJetState": None,
            "VetoState": None,
            "VetoMapKey": None,
        }
        if "JCard" in top_keys:
            jcard = f[top_keys["JCard"]]
            metadata["JetVetoPtConvention"] = _read_tnamed_or_objstring(jcard, "JetVetoPtConventionString")

        activity_counts: np.ndarray | None = None
        veto_map: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None
        sel_pt_counts: tuple[np.ndarray, np.ndarray] | None = None
        sel_pt_weighted: tuple[np.ndarray, np.ndarray] | None = None

        if "run3JetQA" in top_keys:
            qa = f[top_keys["run3JetQA"]]
            qa_keys = {k.split(";")[0]: k for k in qa.keys(recursive=False)}
            for mkey in ("JECState", "JetIDState", "JetIDTable", "PpL1FastJetState", "VetoState", "VetoMapKey"):
                metadata[mkey] = _read_tnamed_or_objstring(qa, mkey)
            if "signalVetoEventsActivity" in qa_keys:
                act_vals, _, _ = qa[qa_keys["signalVetoEventsActivity"]].to_numpy()
                activity_counts = np.asarray(act_vals, dtype=float)
            if "configuredJetVetoMap" in qa_keys:
                vm_vals, vm_x, vm_y = qa[qa_keys["configuredJetVetoMap"]].to_numpy()
                veto_map = (
                    np.asarray(vm_vals, dtype=float),
                    np.asarray(vm_x, dtype=float),
                    np.asarray(vm_y, dtype=float),
                )
            if "selectionPtCounts" in qa_keys:
                sc_vals, sc_pt, _, _ = qa[qa_keys["selectionPtCounts"]].to_numpy()
                sel_pt_counts = (np.asarray(sc_vals, dtype=float), np.asarray(sc_pt, dtype=float))
            if "selectionPtWeighted" in qa_keys:
                sw_vals, sw_pt, _, _ = qa[qa_keys["selectionPtWeighted"]].to_numpy()
                sel_pt_weighted = (np.asarray(sw_vals, dtype=float), np.asarray(sw_pt, dtype=float))

    return {
        "path": str(root_path),
        "metadata": metadata,
        "event_counts": ev_vals,
        "eta_edges": np.asarray(eta_edges, dtype=float),
        "phi_edges": np.asarray(phi_edges, dtype=float),
        "signal_before": np.asarray(sig_before, dtype=float),
        "signal_after": np.asarray(sig_after, dtype=float),
        "mixing_before": np.asarray(mix_before, dtype=float),
        "mixing_after": np.asarray(mix_after, dtype=float),
        "activity_counts": activity_counts,
        "veto_map": veto_map,
        "selection_pt_counts": sel_pt_counts,
        "selection_pt_weighted": sel_pt_weighted,
    }


def _compute_hot_zone_after_leakage(
    after_grid: np.ndarray,
    eta_edges: np.ndarray,
    phi_edges: np.ndarray,
    veto_map: tuple[np.ndarray, np.ndarray, np.ndarray],
) -> tuple[float, int]:
    """Sum occupancy in `after_grid` whose (eta, phi) bin centers fall inside nonzero veto-map cells."""
    vm_vals, vm_eta_edges, vm_phi_edges = veto_map
    eta_centers = 0.5 * (eta_edges[:-1] + eta_edges[1:])
    phi_centers = 0.5 * (phi_edges[:-1] + phi_edges[1:])
    ix = np.searchsorted(vm_eta_edges, eta_centers, side="right") - 1
    iy = np.searchsorted(vm_phi_edges, phi_centers, side="right") - 1

    leaked = 0.0
    n_hot_cells = 0
    for i, vx in enumerate(ix):
        if vx < 0 or vx >= vm_vals.shape[0]:
            continue
        for j, vy in enumerate(iy):
            if vy < 0 or vy >= vm_vals.shape[1]:
                continue
            if vm_vals[vx, vy] > 0.0:
                n_hot_cells += 1
                leaked += float(after_grid[i, j])
    return leaked, n_hot_cells


def _summarize_single_sample(
    sample: dict[str, Any],
    *,
    label: str,
    max_stream_diff_pp: float = 2.0,
    min_barrel_jets_for_forward_check: float = 50.0,
    max_pt_slope_spread_pp: float = 5.0,
) -> tuple[dict[str, Any], list[str]]:
    flags: list[str] = []
    ev = sample["event_counts"]
    sig_checked, sig_kept, sig_vetoed = float(ev[0]), float(ev[1]), float(ev[2])
    mix_checked, mix_kept, mix_vetoed = float(ev[3]), float(ev[4]), float(ev[5])

    if abs((sig_kept + sig_vetoed) - sig_checked) > 1e-6:
        flags.append(f"{label}: signal checked ({sig_checked}) != kept + vetoed ({sig_kept + sig_vetoed})")
    if abs((mix_kept + mix_vetoed) - mix_checked) > 1e-6:
        flags.append(f"{label}: mixing checked ({mix_checked}) != kept + vetoed ({mix_kept + mix_vetoed})")

    sig_rate, sig_err = _binomial_rate_and_err(sig_vetoed, sig_checked)
    mix_rate, mix_err = _binomial_rate_and_err(mix_vetoed, mix_checked)
    if mix_checked > 0.0:
        stream_diff_pp = 100.0 * abs(mix_rate - sig_rate)
        if stream_diff_pp > max_stream_diff_pp:
            flags.append(
                f"{label}: signal vs mixing rejection rate mismatch {stream_diff_pp:.2f} pp (> {max_stream_diff_pp:.2f} pp)"
            )
    else:
        stream_diff_pp = 0.0

    # Eta-region occupancy before/after veto
    eta_edges = sample["eta_edges"]
    eta_centers = 0.5 * (eta_edges[:-1] + eta_edges[1:])
    abs_eta = np.abs(eta_centers)
    sig_before_eta = np.sum(sample["signal_before"], axis=1)
    total_before = float(np.sum(sig_before_eta))
    barrel_jets = float(np.sum(sig_before_eta[abs_eta < 1.6]))
    forward_jets = float(np.sum(sig_before_eta[(abs_eta >= 1.6) & (abs_eta <= 5.0)]))
    strip_0p8_1p3_jets = float(np.sum(sig_before_eta[(abs_eta >= 0.8) & (abs_eta <= 1.3)]))
    strip_frac = (strip_0p8_1p3_jets / total_before) if total_before > 0.0 else 0.0

    if barrel_jets >= min_barrel_jets_for_forward_check and forward_jets <= 0.0:
        flags.append(
            f"{label}: zero eligible jets in forward 1.6 <= |eta| <= 5.0 despite {barrel_jets:.0f} barrel jets "
            "(check that whole-event veto scans |eta| <= 5.0 before analysis |eta| < 1.6 cut)"
        )

    # Hot-zone zero-leakage verification
    hot_zone_summary: dict[str, Any] = {"available": False}
    if sample["veto_map"] is not None:
        sig_leak, n_cells = _compute_hot_zone_after_leakage(
            sample["signal_after"], sample["eta_edges"], sample["phi_edges"], sample["veto_map"]
        )
        mix_leak, _ = _compute_hot_zone_after_leakage(
            sample["mixing_after"], sample["eta_edges"], sample["phi_edges"], sample["veto_map"]
        )
        hot_zone_summary = {
            "available": True,
            "n_mapped_hot_cells": n_cells,
            "signal_after_veto_hot_zone_jets": sig_leak,
            "mixing_after_veto_hot_zone_jets": mix_leak,
        }
        if sig_leak > 1e-9 or mix_leak > 1e-9:
            flags.append(
                f"{label}: non-zero surviving jets inside active veto zones (signal={sig_leak:.3g}, mixing={mix_leak:.3g})"
            )

    # Activity / centrality breakdown
    activity_report: dict[str, Any] = {}
    act = sample["activity_counts"]
    if act is not None and act.shape == (3, 5):
        for c_idx, c_name in enumerate(ACTIVITY_LABELS):
            c_tot, c_kept, c_rej = float(act[0, c_idx]), float(act[1, c_idx]), float(act[2, c_idx])
            if abs((c_kept + c_rej) - c_tot) > 1e-6:
                flags.append(f"{label}: activity bin {c_name} eligible != kept + rejected")
            if c_tot > 0.0:
                r_c, e_c = _binomial_rate_and_err(c_rej, c_tot)
                activity_report[c_name] = {
                    "eligible": c_tot,
                    "kept": c_kept,
                    "rejected": c_rej,
                    "rejection_rate_pct": 100.0 * r_c,
                    "rejection_err_pct": 100.0 * e_c,
                }

    # Jet-pT survival ratio across 30-200 GeV (stage 5 vs pre-veto stage 3, or stage 1 when JetID disabled)
    pt_survival: dict[str, Any] = {}
    if sample["selection_pt_counts"] is not None:
        sc_vals, sc_pt_edges = sample["selection_pt_counts"]
        jet_id_state = (sample["metadata"].get("JetIDState") or "")
        pre_veto_stage = 1 if jet_id_state.startswith("DISABLED") else 3
        post_veto_stage = 5
        pt_1d_pre = np.sum(sc_vals[:, pre_veto_stage, :], axis=1)
        pt_1d_post = np.sum(sc_vals[:, post_veto_stage, :], axis=1)
        pt_centers = 0.5 * (sc_pt_edges[:-1] + sc_pt_edges[1:])
        surv_pcts: list[float] = []
        for bname, plo, phi in PT_BINS_REPORT:
            mask = (pt_centers >= plo) & (pt_centers < phi)
            n_pre = float(np.sum(pt_1d_pre[mask]))
            n_post = float(np.sum(pt_1d_post[mask]))
            if n_pre > 0.0:
                s_rate, s_err = _binomial_rate_and_err(n_post, n_pre)
                pt_survival[bname] = {
                    "pre_veto_jets": n_pre,
                    "post_veto_jets": n_post,
                    "survival_pct": 100.0 * s_rate,
                    "survival_err_pct": 100.0 * s_err,
                }
                if n_pre >= 25.0:
                    surv_pcts.append(100.0 * s_rate)
        if len(surv_pcts) >= 2:
            spread = max(surv_pcts) - min(surv_pcts)
            if spread > max_pt_slope_spread_pp:
                flags.append(
                    f"{label}: jet-pT veto survival varies by {spread:.2f} pp across 30-200 GeV (> {max_pt_slope_spread_pp:.2f} pp)"
                )

    summary = {
        "path": sample["path"],
        "metadata": sample["metadata"],
        "signal_events": {
            "checked": sig_checked,
            "kept": sig_kept,
            "vetoed": sig_vetoed,
            "rejection_rate_pct": 100.0 * sig_rate,
            "rejection_err_pct": 100.0 * sig_err,
        },
        "mixing_events": {
            "checked": mix_checked,
            "kept": mix_kept,
            "vetoed": mix_vetoed,
            "rejection_rate_pct": 100.0 * mix_rate,
            "rejection_err_pct": 100.0 * mix_err,
            "signal_vs_mixing_diff_pp": stream_diff_pp,
        },
        "eta_coverage": {
            "total_eligible_jets_before_veto": total_before,
            "barrel_abs_eta_lt_1p6_jets": barrel_jets,
            "forward_abs_eta_1p6_to_5p0_jets": forward_jets,
            "strip_abs_eta_0p8_to_1p3_jets": strip_0p8_1p3_jets,
            "strip_abs_eta_0p8_to_1p3_fraction_pct": 100.0 * strip_frac,
        },
        "hot_zone_leakage": hot_zone_summary,
        "activity_breakdown": activity_report,
        "jet_pt_survival": pt_survival,
    }
    return summary, flags


def audit_veto_consistency(
    data_sample: dict[str, Any],
    mc_sample: dict[str, Any] | None = None,
    *,
    alt_data_sample: dict[str, Any] | None = None,
    alt_mc_sample: dict[str, Any] | None = None,
    max_asymmetry_pp: float = 3.0,
    max_stream_diff_pp: float = 2.0,
    max_strip_fraction_diff_pp: float = 4.0,
    max_pt_slope_spread_pp: float = 5.0,
) -> dict[str, Any]:
    """Run all Data, MC, Data-vs-MC asymmetry, and JetVetoPtConvention comparison checks."""
    data_sum, flags = _summarize_single_sample(
        data_sample,
        label="data",
        max_stream_diff_pp=max_stream_diff_pp,
        max_pt_slope_spread_pp=max_pt_slope_spread_pp,
    )
    report: dict[str, Any] = {
        "thresholds": {
            "max_asymmetry_pp": max_asymmetry_pp,
            "max_stream_diff_pp": max_stream_diff_pp,
            "max_strip_fraction_diff_pp": max_strip_fraction_diff_pp,
            "max_pt_slope_spread_pp": max_pt_slope_spread_pp,
        },
        "data": data_sum,
    }

    if mc_sample is not None:
        mc_sum, mc_flags = _summarize_single_sample(
            mc_sample,
            label="mc",
            max_stream_diff_pp=max_stream_diff_pp,
            max_pt_slope_spread_pp=max_pt_slope_spread_pp,
        )
        flags.extend(mc_flags)
        report["mc"] = mc_sum

        r_dat = data_sum["signal_events"]["rejection_rate_pct"]
        r_mc = mc_sum["signal_events"]["rejection_rate_pct"]
        asym_pp = r_mc - r_dat
        strip_diff_pp = (
            mc_sum["eta_coverage"]["strip_abs_eta_0p8_to_1p3_fraction_pct"]
            - data_sum["eta_coverage"]["strip_abs_eta_0p8_to_1p3_fraction_pct"]
        )

        if abs(asym_pp) > max_asymmetry_pp:
            flags.append(
                f"data_vs_mc: signal rejection rate asymmetry MC - Data = {asym_pp:+.2f} pp "
                f"(MC={r_mc:.2f}%, Data={r_dat:.2f}%, exceeds +/-{max_asymmetry_pp:.2f} pp)"
            )
        if abs(strip_diff_pp) > max_strip_fraction_diff_pp:
            flags.append(
                f"data_vs_mc: 0.8 <= |eta| <= 1.3 eligible-jet fraction differs by {strip_diff_pp:+.2f} pp "
                f"(exceeds +/-{max_strip_fraction_diff_pp:.2f} pp; inspect MC stored vs recomputed JEC at |eta|~1)"
            )

        act_asym: dict[str, float] = {}
        for cname in sorted(set(data_sum["activity_breakdown"]) & set(mc_sum["activity_breakdown"])):
            diff_c = (
                mc_sum["activity_breakdown"][cname]["rejection_rate_pct"]
                - data_sum["activity_breakdown"][cname]["rejection_rate_pct"]
            )
            act_asym[cname] = diff_c
            if abs(diff_c) > max_asymmetry_pp:
                flags.append(
                    f"data_vs_mc[{cname}]: rejection rate asymmetry MC - Data = {diff_c:+.2f} pp "
                    f"(exceeds +/-{max_asymmetry_pp:.2f} pp)"
                )

        conv_data = data_sum["metadata"].get("JetVetoPtConvention")
        conv_mc = mc_sum["metadata"].get("JetVetoPtConvention")
        if conv_data and conv_mc and conv_data != conv_mc:
            flags.append(f"data_vs_mc: mismatched JetVetoPtConvention (data={conv_data!r}, mc={conv_mc!r})")

        report["data_vs_mc"] = {
            "mc_minus_data_rejection_pp": asym_pp,
            "mc_minus_data_strip_0p8_1p3_fraction_pp": strip_diff_pp,
            "activity_mc_minus_data_rejection_pp": act_asym,
        }

    if alt_data_sample is not None or alt_mc_sample is not None:
        conv_diff: dict[str, Any] = {}
        if alt_data_sample is not None:
            alt_d_sum, _ = _summarize_single_sample(alt_data_sample, label="alt_data")
            conv_diff["data_primary_convention"] = data_sum["metadata"].get("JetVetoPtConvention")
            conv_diff["data_alt_convention"] = alt_d_sum["metadata"].get("JetVetoPtConvention")
            conv_diff["data_alt_minus_primary_rejection_pp"] = (
                alt_d_sum["signal_events"]["rejection_rate_pct"] - data_sum["signal_events"]["rejection_rate_pct"]
            )
        if alt_mc_sample is not None and mc_sample is not None:
            alt_m_sum, _ = _summarize_single_sample(alt_mc_sample, label="alt_mc")
            conv_diff["mc_primary_convention"] = report["mc"]["metadata"].get("JetVetoPtConvention")
            conv_diff["mc_alt_convention"] = alt_m_sum["metadata"].get("JetVetoPtConvention")
            conv_diff["mc_alt_minus_primary_rejection_pp"] = (
                alt_m_sum["signal_events"]["rejection_rate_pct"] - report["mc"]["signal_events"]["rejection_rate_pct"]
            )
            if alt_data_sample is not None:
                alt_d_rate = alt_d_sum["signal_events"]["rejection_rate_pct"]
                conv_diff["alt_mc_minus_alt_data_rejection_pp"] = (
                    alt_m_sum["signal_events"]["rejection_rate_pct"] - alt_d_rate
                )
        report["convention_comparison"] = conv_diff

    report["status"] = "PASS" if not flags else "FLAGGED"
    report["flags"] = flags
    return report


def render_markdown_report(report: dict[str, Any]) -> str:
    """Format a concise Markdown QA summary table from `audit_veto_consistency` output."""
    lines = [
        f"# Run-3 Whole-Event Jet Veto QA Report (`{report['status']}`)",
        "",
        "| Sample | `JetVetoPtConvention` | Signal Checked | Signal Rejected (%) | Mixing Rejected (%) | `0.8 <= |eta| <= 1.3` Share (%) | Hot-Zone Leakage |",
        "| :--- | :--- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for key, label in (("data", "Data"), ("mc", "MC")):
        if key not in report:
            continue
        s = report[key]
        conv = s["metadata"].get("JetVetoPtConvention") or "n/a"
        hz = s["hot_zone_leakage"]
        leak_str = (
            f"{hz['signal_after_veto_hot_zone_jets']:.3g}"
            if hz.get("available")
            else "n/a"
        )
        lines.append(
            f"| {label} | `{conv}` | {int(s['signal_events']['checked'])} | "
            f"{s['signal_events']['rejection_rate_pct']:.2f} +/- {s['signal_events']['rejection_err_pct']:.2f} | "
            f"{s['mixing_events']['rejection_rate_pct']:.2f} | "
            f"{s['eta_coverage']['strip_abs_eta_0p8_to_1p3_fraction_pct']:.2f} | {leak_str} |"
        )
    if "data_vs_mc" in report:
        dvm = report["data_vs_mc"]
        lines.extend([
            "",
            f"- **MC minus Data rejection asymmetry:** `{dvm['mc_minus_data_rejection_pp']:+.2f} pp`",
            f"- **MC minus Data `0.8 <= |eta| <= 1.3` strip occupancy delta:** `{dvm['mc_minus_data_strip_0p8_1p3_fraction_pp']:+.2f} pp`",
        ])
    if "convention_comparison" in report:
        cc = report["convention_comparison"]
        lines.append(f"- **`JetVetoPtConvention` comparison:** `{json.dumps(cc)}`")
    if report["flags"]:
        lines.extend(["", "## Flagged Findings"])
        for fl in report["flags"]:
            lines.append(f"- {fl}")
    else:
        lines.extend(["", "All jet-veto symmetry, forward-scan, hot-zone, and $p_{\\mathrm{T}}$-slope checks passed."])
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Audit Run-3 whole-event jet-veto symmetry, hot-zone completeness, and JetVetoPtConvention sensitivity."
    )
    parser.add_argument("--data", type=Path, required=True, help="Primary Data eecAnalysis ROOT file")
    parser.add_argument("--mc", type=Path, help="Primary MC eecAnalysis ROOT file")
    parser.add_argument("--alt-data", type=Path, help="Alternate JetVetoPtConvention (e.g. recomputed) Data ROOT file")
    parser.add_argument("--alt-mc", type=Path, help="Alternate JetVetoPtConvention (e.g. recomputed) MC ROOT file")
    parser.add_argument("--max-asymmetry-pp", type=float, default=3.0)
    parser.add_argument("--max-stream-diff-pp", type=float, default=2.0)
    parser.add_argument("--output-json", type=Path, required=True)
    parser.add_argument("--output-md", type=Path)
    parser.add_argument("--strict", action="store_true", help="Exit with code 1 if any QA check is flagged")
    args = parser.parse_args(argv)

    data_qa = extract_veto_qa_from_root(args.data)
    mc_qa = extract_veto_qa_from_root(args.mc) if args.mc else None
    alt_d_qa = extract_veto_qa_from_root(args.alt_data) if args.alt_data else None
    alt_m_qa = extract_veto_qa_from_root(args.alt_mc) if args.alt_mc else None

    report = audit_veto_consistency(
        data_qa,
        mc_qa,
        alt_data_sample=alt_d_qa,
        alt_mc_sample=alt_m_qa,
        max_asymmetry_pp=args.max_asymmetry_pp,
        max_stream_diff_pp=args.max_stream_diff_pp,
    )
    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(report, indent=2) + "\n")
    if args.output_md is not None:
        args.output_md.parent.mkdir(parents=True, exist_ok=True)
        args.output_md.write_text(render_markdown_report(report))
    if args.strict and report["status"] != "PASS":
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
