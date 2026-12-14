#!/usr/bin/env python3
"""PDF-only Run-3 reciprocal-fold closure and DATA iteration controls.

Reads completed entries from explicit run manifests, never infers completion from
a growing ROOT/CSV file. Distances/minima describe these scans; none freezes a
DATA iteration. ROOT is needed only with --include-data.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

CHANNELS = [("OO", 0., 30.), ("OO", 30., 50.), ("OO", 50., 90.),
            ("pp", -1., 100.)]
JETS = [(40., 80.), (80., 120.), (120., 160.)]
COLORS = ["#2166ac", "#b35806", "#1b7837"]
FOLDS = [("A", "B"), ("B", "A")]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def channel_label(system, low, high):
    return f"OO {low:g}–{high:g}%" if system == "OO" else "pp reference"


def channel_token(system, low, high):
    return f"{system}_C{low:g}-{high:g}"


def read_manifest(path, stage):
    with path.open() as stream:
        document = json.load(stream)
    if document.get("stage") != stage:
        raise RuntimeError(f"Wrong manifest stage: {path}")
    jobs = {}
    for job in document.get("jobs", []):
        args = job.get("arguments", [])
        if len(args) != 10:
            raise RuntimeError("Unexpected unfolding helper argument schema")
        _, measured, response, output, low, high, power, threshold, maximum, minimum = args
        if float(threshold) != 2. or int(minimum) != 1 or int(maximum) != 20:
            raise RuntimeError("This display requires the complete T>2, N1–20 scan")
        system = "OO" if job["name"].startswith("OO_") else "pp"
        key = (system, float(low), float(high), int(power))
        if stage == "closure":
            direction = next((fold for fold in FOLDS
                              if f"train{fold[0]}_validate{fold[1]}" in job["name"]), None)
            if direction is None:
                raise RuntimeError("Cannot identify training/validation fold")
            key += direction
        if key in jobs:
            raise RuntimeError(f"Duplicate channel {key}")
        ready = job.get("status") == "COMPLETE" and job.get("returncode") == 0
        jobs[key] = dict(job, ready=ready)
    return document, jobs


def closure_rows(job):
    path = Path(job["output"] + ".metrics.csv")
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    result = {}
    for row in rows:
        if float(row["jet_low"]) >= 160:
            continue
        numeric = {key: float(value) for key, value in row.items()
                   if key not in ("mode", "system")}
        iteration = int(numeric["iteration"])
        key = (iteration, numeric["jet_low"])
        if key in result or not all(math.isfinite(x) for x in numeric.values()):
            raise RuntimeError(f"Duplicate/nonfinite closure metric in {path}")
        if row["mode"] != "closure" or iteration < 1 or iteration > 20:
            raise RuntimeError(f"Unexpected closure metric in {path}")
        result[key] = numeric
    expected = {(n, low) for n in range(1, 21) for low, _ in JETS}
    if set(result) != expected:
        raise RuntimeError(f"Incomplete physical scan in completed receipt: {path}")
    return result, dict(csv=str(path.resolve()), csv_sha256=digest(path),
                        source_root=job["output"], source_root_bytes=Path(job["output"]).stat().st_size)


def frame(ax, ylabel, baseline=None):
    ax.set_xlim(1, 20)
    ax.set_xticks([1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20])
    ax.set_ylabel(ylabel)
    ax.grid(alpha=.22)
    if baseline is not None:
        ax.axhline(baseline, color=".45", linewidth=.8, zorder=0)


def closure_figure(channel, rows_by_power, path):
    system, low, high = channel
    fig, axes = plt.subplots(3, 2, figsize=(12.5, 10), sharex=True)
    for column, power in enumerate((1, 2)):
        folds = rows_by_power[power]
        axes[0, column].set_title(f"Energy weight n = {power}")
        for jet, (jl, _) in enumerate(JETS):
            for train, validate in FOLDS:
                rows = folds[(train, validate)]
                style = "-" if train == "A" else "--"
                values = [rows[(n, jl)] for n in range(1, 21)]
                for row, field, scale in [(0, "shape_L1", 1.),
                                           (1, "raw_window_yield_ratio", 1.),
                                           (2, "maximum_relative_shape_bias", 100.)]:
                    axes[row, column].plot(range(1, 21),
                        [point[field] * scale for point in values],
                        color=COLORS[jet], linestyle=style, linewidth=1.5)
        frame(axes[0, column], "Normalized shape L1 distance")
        frame(axes[1, column], "Unfolded / validation-truth yield", 1.)
        frame(axes[2, column], "Maximum relative shape bias [%]")
        axes[2, column].set_xlabel("Bayesian iterations N")
    handles = [Line2D([0], [0], color=color, label=f"Jet pT {jl:g}–{jh:g} GeV")
               for color, (jl, jh) in zip(COLORS, JETS)]
    handles += [Line2D([0], [0], color=".2", linestyle="-",
                      label="Train A → validate B"),
                Line2D([0], [0], color=".2", linestyle="--",
                      label="Train B → validate A")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, .95),
               ncol=3, frameon=False, fontsize=9)
    fig.suptitle(f"{channel_label(system, low, high)}: reciprocal-fold MC closure; track pT > 2 GeV",
                 fontsize=13, y=.995)
    fig.text(.5, .015,
             "DIAGNOSTICS: no DATA iteration frozen. Shapes/yields use native angular bins 4–27.\n"
             "Fixed training response; covariance/closure significance is not summarized by a calibrated p-value.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, .065, 1, .89))
    fig.savefig(path, format="pdf")
    plt.close(fig)


def aggregate(channel, power, folds):
    points = []
    for n in range(1, 21):
        sample = [folds[direction][(n, jl)] for direction in FOLDS for jl, _ in JETS]
        points.append(dict(iteration=n, mean_shape_L1=float(np.mean([x["shape_L1"] for x in sample])),
                           worst_shape_L1=max(x["shape_L1"] for x in sample),
                           mean_absolute_yield_bias=float(np.mean([abs(x["raw_window_yield_ratio"]-1) for x in sample])),
                           worst_absolute_yield_bias=max(abs(x["raw_window_yield_ratio"]-1) for x in sample),
                           worst_relative_shape_bias=max(x["maximum_relative_shape_bias"] for x in sample)))
    minimum = min(points, key=lambda x: x["mean_shape_L1"])
    per_jet = []
    for jl, jh in JETS:
        candidates = [dict(iteration=n, mean_fold_shape_L1=float(np.mean(
            [folds[direction][(n, jl)]["shape_L1"] for direction in FOLDS])))
            for n in range(1, 21)]
        per_jet.append(dict(jet_low=jl, jet_high=jh,
                            descriptive_minimum=min(candidates, key=lambda x: x["mean_fold_shape_L1"])))
    system, low, high = channel
    return dict(system=system, centrality_low=low, centrality_high=high,
                power=power, aggregate_over="three reporting jet intervals and both reciprocal folds, equal weights",
                descriptive_minimum=minimum, minimum_at_scan_boundary=minimum["iteration"] in (1, 20),
                per_jet_descriptive_minima=per_jet, scan=points,
                selection_status="DESCRIPTIVE_ONLY; no automatic DATA iteration choice")


def data_points(job):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    source = ROOT.TFile.Open(job["output"])
    if not source or source.IsZombie():
        raise RuntimeError("Cannot read completed DATA control")
    points = []
    for jl, jh in JETS:
        vectors = {}
        for n in range(1, 21):
            h = source.Get(f"N{n}/unfoldedDensity_J{jl:g}_{jh:g}")
            if not h or h.GetNbinsX() != 32:
                raise RuntimeError(f"Missing DATA density N{n} jet{jl:g}")
            counts = np.array([h.GetBinContent(i)*h.GetBinWidth(i) for i in range(1, 33)])
            total = float(np.sum(counts[3:27]))
            if not np.isfinite(counts).all() or total <= 0:
                raise RuntimeError("Unsupported DATA normalization")
            vectors[n] = (counts/total, total)
        reference = vectors[20][0]
        for n in range(1, 21):
            points.append(dict(iteration=n, jet_low=jl, jet_high=jh,
                               shape_L1_to_N20=float(np.sum(np.abs(vectors[n][0][3:27]-reference[3:27]))),
                               window_yield_over_N20=vectors[n][1]/vectors[20][1]))
    source.Close()
    return points


def data_figure(channel, powers, path):
    fig, axes = plt.subplots(2, 2, figsize=(12, 7), sharex=True)
    for column, power in enumerate((1, 2)):
        axes[0, column].set_title(f"Energy weight n = {power}")
        for jet, (jl, jh) in enumerate(JETS):
            sample = [x for x in powers[power] if x["jet_low"] == jl]
            axes[0, column].plot([x["iteration"] for x in sample],
                [x["shape_L1_to_N20"] for x in sample], color=COLORS[jet],
                label=f"Jet pT {jl:g}–{jh:g} GeV")
            axes[1, column].plot([x["iteration"] for x in sample],
                [x["window_yield_over_N20"] for x in sample], color=COLORS[jet])
        frame(axes[0, column], "Shape L1 distance to N = 20", 0.)
        frame(axes[1, column], "Window yield / yield at N = 20", 1.)
        axes[1, column].set_xlabel("Bayesian iterations N")
        axes[0, column].legend(frameon=False, fontsize=9)
    fig.suptitle(f"{channel_label(*channel)}: DATA iteration stability; track pT > 2 GeV", y=.995)
    fig.text(.5, .015, "N = 20 is an arbitrary comparison reference, not truth or a selected iteration.\n"
             "Same DATA reused at every N; curves are correlated diagnostics. Native angular bins 4–27.",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, .08, 1, .95))
    fig.savefig(path, format="pdf")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--projected", type=Path, default=Path("projected/DATA_decomposition_20261130"))
    parser.add_argument("--figures", type=Path, default=Path("figures/OO_pp_DATA_decomposition_20261130"))
    parser.add_argument("--allow-partial", action="store_true",
                        help="Draw only complete channel pairs; never consume unreceipted files")
    parser.add_argument("--include-data", action="store_true")
    args = parser.parse_args()
    work = args.projected / "unfolding_control"
    manifest_path = work / "closure/run_all_T2_N1-20.json"
    document, jobs = read_manifest(manifest_path, "closure")
    args.figures.mkdir(parents=True, exist_ok=True)
    summary = dict(status="DIAGNOSTIC_ONLY", iteration_selection="NOT_FROZEN",
                   source_manifest=str(manifest_path.resolve()), source_manifest_sha256=digest(manifest_path),
                   macro_sha256=document.get("macro_sha256"), metrics_scope="equal-weight mean of three reporting jets and both reciprocal folds",
                   normalization="native angular bins4–27; distances are not significance tests",
                   inputs=[], channels=[], missing_channels=[], pdfs=[], data_stability=[])
    aggregate_rows, all_closure_rows = [], []
    for channel in CHANNELS:
        system, low, high = channel
        keys = [(system, low, high, power, train, validate)
                for power in (1, 2) for train, validate in FOLDS]
        if any(key not in jobs or not jobs[key]["ready"] for key in keys):
            summary["missing_channels"].append(channel_token(*channel))
            if args.allow_partial:
                continue
            raise RuntimeError(f"Closure channel not fully receipted: {channel}")
        powers = {1: {}, 2: {}}
        for key in keys:
            _, _, _, power, train, validate = key
            rows, evidence = closure_rows(jobs[key])
            powers[power][(train, validate)] = rows
            summary["inputs"].append(dict(evidence, power=power, train=train, validate=validate))
            for values in rows.values():
                all_closure_rows.append(dict(system=system, training_fold=train, validation_fold=validate, **values))
        path = args.figures / f"unfolding_closure_scan_{channel_token(*channel)}_n1_n2.pdf"
        closure_figure(channel, powers, path)
        summary["pdfs"].append(str(path.resolve()))
        for power in (1, 2):
            result = aggregate(channel, power, powers[power])
            summary["channels"].append(result)
            for row in result["scan"]:
                aggregate_rows.append(dict(system=system, centrality_low=low, centrality_high=high, power=power, **row))
    if args.include_data:
        data_path = work / "data/run_all_T2_N1-20.json"
        data_document, data_jobs = read_manifest(data_path, "data")
        summary["data_manifest"] = str(data_path.resolve())
        summary["data_manifest_sha256"] = digest(data_path)
        for channel in CHANNELS:
            system, low, high = channel
            keys = [(system, low, high, power) for power in (1, 2)]
            if any(key not in data_jobs or not data_jobs[key]["ready"] for key in keys):
                if args.allow_partial:
                    summary.setdefault("missing_data_channels", []).append(channel_token(*channel))
                    continue
                raise RuntimeError(f"DATA channel not fully receipted: {channel}")
            points = {power: data_points(data_jobs[(system, low, high, power)]) for power in (1, 2)}
            path = args.figures / f"unfolding_DATA_iteration_stability_{channel_token(*channel)}_n1_n2.pdf"
            data_figure(channel, points, path)
            summary["pdfs"].append(str(path.resolve()))
            summary["data_stability"].append(dict(system=system, centrality_low=low, centrality_high=high,
                reference="N20 only as arbitrary comparison; not truth or selected", powers=points))
    for name, rows in [("closure_scan_aggregate.csv", aggregate_rows),
                       ("closure_scan_all_metrics.csv", all_closure_rows)]:
        if rows:
            with (work / name).open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
    output = work / "closure_scan_summary.json"
    output.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print(json.dumps(dict(summary=str(output.resolve()), pdfs=summary["pdfs"],
                          missing=summary["missing_channels"],
                          diagnostic_minima=[dict(system=x["system"], centrality=x["centrality_low"],
                              power=x["power"], **x["descriptive_minimum"]) for x in summary["channels"]]), indent=2))


if __name__ == "__main__":
    main()
