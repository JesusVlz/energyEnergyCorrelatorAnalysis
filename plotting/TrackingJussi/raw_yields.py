#!/usr/bin/env python3
"""Draw user-requested coarse tracking yields without event normalization."""

import argparse
import csv
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import sys
import tempfile
from datetime import datetime, timezone

import run as base

REPO, HERE, CLOSURE, ARCHIVE = base.REPO, base.HERE, base.CLOSURE, base.ARCHIVE
OO_BASE = REPO / "projected/OOMC/partial"
OO_RECO = OO_BASE / "OO_Nominal_RecoReco/projections/reco/n1_processed.root"
OO_GEN = OO_BASE / "OO_Nominal_RecoGen/projections/gen/n1_processed.root"
V1 = CLOSURE / "tracking_JussiStyle_v1"
FACTORS = {"trackPt": 10, "trackEta": 2, "trackPhi": 2}
NATIVE_BINS = {"trackPt": 500, "trackEta": 50, "trackPhi": 64}
OUTPUT_BINS = {"trackPt": 50, "trackEta": 25, "trackPhi": 32}
ROLES = {"gen": "generated", "reco": "reconstructed_corrected", "uncorrected": "reconstructed_uncorrected"}
require, sha256, relative = base.require, base.sha256, base.relative
write_json, read_csv, same_float = base.write_json, base.read_csv, base.same_float


def close_float(actual, expected, context):
    actual, expected = float(actual), float(expected)
    require(math.isfinite(actual) and math.isfinite(expected)
            and math.isclose(actual, expected, rel_tol=2e-12, abs_tol=1e-12),
            f"Independent transformation mismatch: {context}: {actual!r} != {expected!r}")


def protected_paths():
    """Use the bounded v1 manifest rather than discover old output files."""
    manifest_path = V1 / "qa/pdf_checks.json"
    require(manifest_path.is_file(), f"Missing protected v1 manifest: {manifest_path}")
    pdfs = json.loads(manifest_path.read_text())
    expected = {f"main/OO_C{lo}_{hi}_tracking.pdf" for lo, hi in base.CENTRALITIES}
    expected.add("main/pp_tracking.pdf")
    expected.update(f"appendix/OO_{name}_centralities.pdf" for name in base.TRACKS)
    expected.update(f"appendix/OO_{name}.pdf" for name in base.EECS)
    require(len(pdfs) == 10 and {p["path"] for p in pdfs} == expected, "Unexpected v1 PDF manifest")
    return base.source_paths() + [OO_RECO, OO_GEN, V1 / "numerical/numerical.root", manifest_path] + [V1 / p["path"] for p in pdfs]


def single_sources():
    result = {}
    for system, centralities in (("OO", base.CENTRALITIES), ("pp", ((None, None),))):
        for centrality, (lo, hi) in enumerate(centralities):
            rr, rg = (OO_RECO, OO_GEN) if system == "OO" else (base.PP_RECO, base.PP_GEN)
            for observable in base.TRACKS:
                variable = observable[5:]
                suffix = f"_C{centrality}" + ("" if variable == "Pt" else "T2")
                key = "track/track" + variable + suffix
                raw = "trackUncorrected/trackUncorrected" + variable + suffix
                dataset = f"OO_C{lo}_{hi}_{observable}" if system == "OO" else f"pp_{observable}"
                result[dataset] = {
                    "system": system, "observable": observable,
                    "centrality_percent": [lo, hi] if system == "OO" else None,
                    "factor": FACTORS[observable], "native_bins": NATIVE_BINS[observable],
                    "output_bins": OUTPUT_BINS[observable],
                    "roles": {"generated": {"path": relative(rg), "key": key},
                              "reconstructed_corrected": {"path": relative(rr), "key": key},
                              "reconstructed_uncorrected": {"path": relative(rr), "key": raw}}}
    return result


def numerical_readback(out):
    """Independently audit native inputs, grouped densities, ratios and ROOT/CSV."""
    # main's existing-output refusal precedes this first ROOT import.
    import ROOT

    ROOT.gROOT.SetBatch(True)
    hist_rows = read_csv(out / "numerical/histograms.csv")
    ratio_rows = read_csv(out / "numerical/ratios.csv")
    singles = single_sources()
    archives = {k: v for k, v in base.oo_sources().items() if "EEC_" in k}
    expected = set(singles) | set(archives)
    require(len(expected) == 21 and {r["dataset"] for r in hist_rows} == expected
            and {r["dataset"] for r in ratio_rows} == expected, "Expected exactly 21 datasets")
    saved = ROOT.TFile.Open(str(out / "numerical/numerical.root"), "READ")
    require(saved and not saved.IsZombie(), "Cannot reopen numerical ROOT output")
    inputs = {}
    comparisons = groups = ratios = 0
    edges, events, rebin_expected = {}, {}, {}

    def source_file(path):
        if path not in inputs:
            handle = ROOT.TFile.Open(str(REPO / path), "READ")
            require(handle and not handle.IsZombie(), f"Cannot read protected ROOT source: {path}")
            inputs[path] = handle
        return inputs[path]

    def histogram_equal(actual, original, context):
        nonlocal comparisons
        require(actual and original, f"Missing histogram: {context}")
        require(actual.GetNbinsX() == original.GetNbinsX(), f"Bin counts differ: {context}")
        require(actual.GetSumw2N() == original.GetSumw2N() == original.GetNbinsX() + 2,
                f"Missing native Sumw2: {context}")
        same_float(actual.GetEntries(), original.GetEntries(), context + "/entries")
        for b in range(original.GetNbinsX() + 2):
            for method in ("GetBinContent", "GetBinError"):
                same_float(getattr(actual, method)(b), getattr(original, method)(b), f"{context}/{method}/{b}")
                comparisons += 1
            same_float(actual.GetSumw2().At(b), original.GetSumw2().At(b), f"{context}/Sumw2/{b}")
            for method in ("GetBinLowEdge", "GetBinUpEdge"):
                same_float(getattr(actual.GetXaxis(), method)(b), getattr(original.GetXaxis(), method)(b), f"{context}/{method}/{b}")
            comparisons += 3

    try:
        for dataset in sorted(expected):
            folder = saved.GetDirectory(dataset)
            require(folder, f"Missing output directory: {dataset}")
            objects = {field: folder.Get(role) for field, role in ROLES.items()}
            require(objects["gen"] and objects["reco"], f"Missing spectra: {dataset}")
            n_bins = objects["gen"].GetNbinsX()
            hrows = [r for r in hist_rows if r["dataset"] == dataset]
            rrows = [r for r in ratio_rows if r["dataset"] == dataset]
            require(len(hrows) == n_bins + 2 and len(rrows) == n_bins, f"Row count differs: {dataset}")
            require([int(r["bin"]) for r in hrows] == list(range(n_bins + 2))
                    and [int(r["bin"]) for r in rrows] == list(range(1, n_bins + 1)), f"Bin ordering differs: {dataset}")
            for row in hrows:
                b = int(row["bin"])
                same_float(row["low"], objects["gen"].GetXaxis().GetBinLowEdge(b), f"{dataset}/CSV/low/{b}")
                same_float(row["high"], objects["gen"].GetXaxis().GetBinUpEdge(b), f"{dataset}/CSV/high/{b}")
                require(row["flow"] == ("underflow" if b == 0 else "overflow" if b == n_bins + 1 else "regular"),
                        f"Incorrect flow tag: {dataset}/{b}")
                for field, histogram in objects.items():
                    if not histogram:
                        require(dataset in archives and all(math.isnan(float(row[field + s])) for s in ("", "_error", "_sumw2")),
                                f"Unexpected missing histogram or value: {dataset}/{field}")
                        continue
                    require(histogram.GetNbinsX() == n_bins and histogram.GetSumw2N() == n_bins + 2,
                            f"Incompatible saved histogram: {dataset}/{field}")
                    for suffix, value in (("", histogram.GetBinContent(b)), ("_error", histogram.GetBinError(b)),
                                          ("_sumw2", histogram.GetSumw2().At(b))):
                        same_float(row[field + suffix], value, f"{dataset}/CSV/{field + suffix}/{b}")
                        require(math.isfinite(value), f"Nonfinite spectrum: {dataset}/{field}/{b}")
                        comparisons += 1
            for prefix, key, numerator in (("", "corrected_over_gen", objects["reco"]),
                                           ("uncorrected_", "uncorrected_over_gen", objects["uncorrected"])):
                if not numerator:
                    continue
                graph, mask = folder.Get(key), folder.Get(key + "_valid")
                require(graph and mask, f"Missing ratio/mask: {dataset}/{key}")
                valid_rows = [r for r in rrows if int(float(r[prefix + "valid"]))]
                require(graph.GetN() == len(valid_rows) and mask.GetNbinsX() == n_bins,
                        f"Ratio/mask size differs: {dataset}/{key}")
                for row in rrows:
                    b, valid = int(row["bin"]), int(float(row[prefix + "valid"]))
                    require(valid in (0, 1), f"Invalid validity mask: {dataset}/{key}/{b}")
                    same_float(mask.GetBinContent(b), valid, f"{dataset}/{key}/mask/{b}")
                    same_float(row["low"], objects["gen"].GetXaxis().GetBinLowEdge(b), f"{dataset}/ratioCSV/low/{b}")
                    same_float(row["high"], objects["gen"].GetXaxis().GetBinUpEdge(b), f"{dataset}/ratioCSV/high/{b}")
                    if not valid:
                        require(all(math.isnan(float(row[prefix + s])) for s in ("ratio", "ratio_error")),
                                f"Invalid ratio not NaN: {dataset}/{key}/{b}")
                    if dataset in singles:
                        d, n = objects["gen"].GetBinContent(b), numerator.GetBinContent(b)
                        require(valid == int(d > 0 and math.isfinite(d) and math.isfinite(n)),
                                f"Wrong denominator validity: {dataset}/{key}/{b}")
                        if valid:
                            y = n / d
                            e = math.hypot(numerator.GetBinError(b) / d, y * objects["gen"].GetBinError(b) / d)
                            close_float(row[prefix + "ratio"], y, f"{dataset}/{key}/ratio/{b}")
                            close_float(row[prefix + "ratio_error"], e, f"{dataset}/{key}/error/{b}")
                            ratios += 1
                for point, row in enumerate(valid_rows):
                    for actual, column in ((graph.GetPointX(point), "x"), (graph.GetPointY(point), prefix + "ratio"),
                                           (graph.GetErrorX(point), "x_error"), (graph.GetErrorY(point), prefix + "ratio_error")):
                        same_float(actual, row[column], f"{dataset}/{key}/CSV/{point}/{column}")
                        comparisons += 1
                    if dataset in singles:
                        b = int(row["bin"])
                        same_float(graph.GetPointX(point), objects["gen"].GetBinCenter(b), f"{dataset}/{key}/center/{b}")
                        same_float(graph.GetErrorX(point), objects["gen"].GetBinWidth(b) / 2, f"{dataset}/{key}/halfwidth/{b}")
            if dataset in archives:
                archive = source_file(relative(archives[dataset].with_suffix(".root")))
                for role in ("generated", "reconstructed_corrected", "corrected_over_gen_valid"):
                    histogram_equal(folder.Get(role), archive.Get(role), dataset + "/archive/" + role)
                actual, original = folder.Get("corrected_over_gen"), archive.Get("corrected_over_gen")
                require(actual.GetN() == original.GetN(), f"Archived graph size differs: {dataset}")
                for point in range(original.GetN()):
                    for method in ("GetPointX", "GetPointY", "GetErrorX", "GetErrorY"):
                        same_float(getattr(actual, method)(point), getattr(original, method)(point), f"{dataset}/archive/{method}/{point}")
                        comparisons += 1
                originals = read_csv(archives[dataset].with_suffix(".csv"))
                require(len(originals) == n_bins, f"Archived EEC CSV bin count differs: {dataset}")
                for original, hrow, rrow in zip(originals, hrows[1:-1], rrows):
                    exported = dict(hrow, **rrow)
                    for field in ("low", "high", "gen", "gen_error", "reco", "reco_error", "ratio", "ratio_error", "valid"):
                        same_float(original[field], exported[field], f"{dataset}/archiveCSV/{field}/{hrow['bin']}")
                        comparisons += 1
                continue
            spec = singles[dataset]
            require(n_bins == spec["output_bins"], f"Wrong coarse bin count: {dataset}")
            edges[dataset] = [objects["gen"].GetXaxis().GetBinLowEdge(b) for b in range(1, n_bins + 2)]
            native_folder = saved.GetDirectory("native_source/" + dataset)
            require(native_folder, f"Missing native source snapshots: {dataset}")
            for field, role in ROLES.items():
                entry = spec["roles"][role]
                native, grouped = native_folder.Get(role), objects[field]
                original = source_file(entry["path"]).Get(entry["key"])
                histogram_equal(native, original, f"{dataset}/native_source/{role}")
                require(native.GetNbinsX() == spec["native_bins"], f"Wrong native bin count: {dataset}/{role}")
                same_float(grouped.GetEntries(), native.GetEntries(), f"{dataset}/{role}/entries")
                source_integral = math.fsum(native.GetBinContent(b) * native.GetBinWidth(b) for b in range(1, native.GetNbinsX() + 1))
                grouped_integral = math.fsum(grouped.GetBinContent(b) * grouped.GetBinWidth(b) for b in range(1, n_bins + 1))
                close_float(grouped_integral, source_integral, f"{dataset}/{role}/integrated_weight")
                for b in range(1, n_bins + 1):
                    first, last = (b - 1) * spec["factor"] + 1, b * spec["factor"]
                    low, high = native.GetXaxis().GetBinLowEdge(first), native.GetXaxis().GetBinUpEdge(last)
                    same_float(grouped.GetXaxis().GetBinLowEdge(b), low, f"{dataset}/{role}/low/{b}")
                    same_float(grouped.GetXaxis().GetBinUpEdge(b), high, f"{dataset}/{role}/high/{b}")
                    width = high - low
                    value = math.fsum(native.GetBinContent(i) * native.GetBinWidth(i) for i in range(first, last + 1)) / width
                    variance = math.fsum(native.GetSumw2().At(i) * native.GetBinWidth(i) ** 2 for i in range(first, last + 1)) / width ** 2
                    close_float(grouped.GetBinContent(b), value, f"{dataset}/{role}/content/{b}")
                    close_float(grouped.GetSumw2().At(b), variance, f"{dataset}/{role}/Sumw2/{b}")
                    close_float(grouped.GetBinError(b), math.sqrt(variance), f"{dataset}/{role}/error/{b}")
                    groups += 1
                for target, source in ((0, 0), (n_bins + 1, native.GetNbinsX() + 1)):
                    for method in ("GetBinContent", "GetBinError"):
                        same_float(getattr(grouped, method)(target), getattr(native, method)(source),
                                   f"{dataset}/{role}/opaque_flow/{method}/{target}")
                    same_float(grouped.GetSumw2().At(target), native.GetSumw2().At(source), f"{dataset}/{role}/opaque_flow/Sumw2/{target}")
                rebin_expected[(dataset, role)] = {
                    "factor": spec["factor"], "input_bins": spec["native_bins"], "output_bins": n_bins,
                    "source_weighted_integral": source_integral, "grouped_weighted_integral": grouped_integral,
                    "content_scale": max(1., max(abs(grouped.GetBinContent(b)) for b in range(1, n_bins + 1))),
                    "variance_scale": max(1., max(abs(grouped.GetSumw2().At(b)) for b in range(1, n_bins + 1)))}
        with (out / "qa/rebin_checks.tsv").open(newline="") as source:
            checks = list(csv.DictReader(source, delimiter="\t"))
        require(len(checks) == 36 and {(r["dataset"], r["role"]) for r in checks} == set(rebin_expected),
                "Expected 36 unique role-specific rebin checks")
        for row in checks:
            key = row["dataset"], row["role"]
            check = rebin_expected[key]
            for field in ("factor", "input_bins", "output_bins"):
                require(int(row[field]) == check[field], f"Wrong rebin QA {field}: {key}")
            for field in ("source_weighted_integral", "grouped_weighted_integral"):
                close_float(row[field], check[field], f"{key}/QA/{field}")
            for field, scale in (("max_group_content_delta", "content_scale"), ("max_group_variance_delta", "variance_scale")):
                delta = float(row[field])
                require(math.isfinite(delta) and 0 <= delta <= 2e-12 * check[scale], f"Rebin QA tolerance exceeded: {key}/{field}")
            require(row["flow_preserved"] in ("1", "true", "True"), f"Rebin QA flow check failed: {key}")
        for path in map(relative, (OO_RECO, OO_GEN, base.PP_RECO, base.PP_GEN)):
            activity = source_file(path).Get("eventQA/selectedActivityWeighted")
            if not activity:
                events[path] = {"object": "eventQA/selectedActivityWeighted", "status": "NOT_STORED", "used_as_denominator": False,
                                "note": "This optional event-count diagnostic is not needed for raw-yield figures; archived OO exposure records are retained separately"}
                continue
            events[path] = {"object": "eventQA/selectedActivityWeighted", "used_as_denominator": False,
                            "entries": activity.GetEntries(), "bins": [{"bin": b, "label": str(activity.GetXaxis().GetBinLabel(b)),
                            "sumw": activity.GetBinContent(b), "error": activity.GetBinError(b)}
                            for b in range(1, activity.GetNbinsX() + 1)]}
        write_json(out / "provenance/coarse_bin_edges.json", {"factors": FACTORS, "native_bins": NATIVE_BINS, "output_bins": OUTPUT_BINS, "edges": edges})
        write_json(out / "provenance/selected_event_provenance.json", events)
        return {"status": "PASS", "method": "Independent PyROOT ROOT/CSV readback; native snapshots against current input keys; all 12 density groups and new ratios recomputed for audit; only nine EEC datasets compared to old OO ROOT/CSV",
                "datasets": 21, "raw_single_track_datasets": 12, "unchanged_archived_EEC_datasets": 9,
                "exact_float_comparisons": comparisons, "independent_density_group_checks": groups,
                "independent_ratio_checks": ratios, "rebin_QA_rows_checked": 36,
                "histogram_csv_rows_including_flows": len(hist_rows), "ratio_csv_rows_regular_bins": len(ratio_rows),
                "flow_policy": "Native flow contents/errors/Sumw2 retained as opaque numbers; no physical flow-width interpretation",
                "normalization": "No selected-event division; projected densities grouped through integrated weights and variances",
                "root_version": ROOT.gROOT.GetVersion()}
    finally:
        saved.Close()
        for handle in inputs.values():
            handle.Close()


def figure_manifest(figures, scratch):
    manifest = base.figure_manifest(figures, scratch)
    singles = single_sources()
    for item in manifest:
        dataset = item["dataset"]
        if dataset in singles:
            item["status"] = "USER_REQUESTED_RAW_YIELD_REBIN"
            item["single_track_transformation"] = singles[dataset]
            item["source_roots"] = sorted({r["path"] for r in singles[dataset]["roles"].values()})
            if dataset.startswith("OO_"):
                item["original_archive_role"] = "Maps original figure; its per-event histogram is replaced by source-derived raw density yields"
            else:
                item["receipt_status"] = "SOURCE_RECEIPT_MISMATCH"
        else:
            item["status"] = "RESTYLED_UNCHANGED_ARCHIVED_EEC"
    return manifest


def write_captions(out):
    shared = (
        r"The columns show inclusive track $p_{\mathrm T}$, $\eta$, and $\varphi$ yields in selected events; angular distributions use the exact stored $2<p_{\mathrm T}<3$~GeV slice (T2). "
        r"Upper panels show weighted bin-width densities without division by an event count. Native 500, 50, and 64 bins are grouped by factors 10, 2, and 2 into 50, 25, and 32 bins, respectively. Grouped densities are summed integrated source weights divided by the new width; stored Sumw2 variances are summed with squared source widths and divided by the squared new width. "
        r"Generated particles use filled squares, corrected reconstructed tracks red circles, and uncorrected reconstructed tracks blue circles. Lower panels are labelled Reco/Gen and use ratios of these grouped yields with independent-histogram Sumw2 errors and zero cross-histogram covariance. There is no event-normalizer denominator or uncertainty. Bins with nonpositive generated yield are masked. "
        r"The full track-$p_{\mathrm T}$ view is 0--50~GeV. Native flow values and errors are preserved numerically as opaque values, without a physical flow-width interpretation. Partly accepted first bins and angular boundary effects are retained. Single tracks have no restriction to an EEC reporting jet-$p_{\mathrm T}$ interval. This is a tracking comparison rather than full analysis closure."
    )
    all_text = []
    for lo, hi in base.CENTRALITIES:
        name = f"OO_C{lo}_{hi}_tracking"
        text = rf"Tracking comparison in PYTHIA+HIJING OO simulation at $\sqrt{{s_{{\mathrm{{NN}}}}}}=5.36$~TeV, {lo}--{hi}\% centrality. " + shared
        text += r" The projected RecoReco and RecoGen source exposures are retained separately; their slightly different selected weighted-event sums are recorded only as provenance."
        caption = base.caption_figure(f"main/{name}.pdf", f"fig:tracking-jussi-v2-oo-c{lo}-{hi}", text)
        (out / "captions" / f"{name}.tex").write_text(caption)
        all_text.append(caption)
    caption = base.caption_figure("main/pp_tracking.pdf", "fig:tracking-jussi-v2-pp",
        r"Tracking comparison in Pythia pp simulation at $\sqrt{s}=5.36$~TeV; no generator version is inferred. " + shared +
        r" Projected sources are already bin-width densities, so no additional width division is applied before grouping. The source selection is $p_{\mathrm T}^{\mathrm{track}}>0.5$~GeV and $|\eta^{\mathrm{track}}|<2.4$. The RecoReco payload differs from its saved projection-receipt checksum; this unresolved provenance discrepancy remains recorded.")
    (out / "captions/pp_tracking.tex").write_text(caption)
    all_text.append(caption)
    for observable, title in zip(base.TRACKS, (r"track $p_{\mathrm T}$", r"track $\eta$", r"track $\varphi$")):
        name = f"OO_{observable}_centralities"
        text = rf"Raw weighted {title} tracking-yield comparison in PYTHIA+HIJING OO simulation at $\sqrt{{s_{{\mathrm{{NN}}}}}}=5.36$~TeV. Columns show 50--90\%, 30--50\%, and 0--30\% centrality. These reuse the source-derived coarse panels from the main figures, without division by selected-event sums. "
        text += (r"Angular distributions use the exact stored $2<p_{\mathrm T}<3$~GeV slice. " if observable != "trackPt" else r"The full displayed range is 0--50~GeV. ")
        text += rf"Native bins are grouped by factor {FACTORS[observable]}; weights and Sumw2 variances are integrated before division by grouped width and its square. Lower panels show Reco/Gen with independent-histogram errors and nonpositive generated denominators masked."
        caption = base.caption_figure(f"appendix/{name}.pdf", f"fig:tracking-jussi-v2-oo-{observable.lower()}-centralities", text)
        (out / "captions" / f"{name}.tex").write_text(caption)
        all_text.append(caption)
    for observable in base.EECS:
        jet_low, jet_high = observable.split("_J")[1].split("_T")[0].split("-")
        text = rf"Same-jet, all-subevent $n=1$ EEC comparison in PYTHIA+HIJING OO simulation at $\sqrt{{s_{{\mathrm{{NN}}}}}}=5.36$~TeV for reconstructed jets with $ {jet_low}<p_{{\mathrm T}}^{{\mathrm{{jet}}}}<{jet_high}$~GeV and track threshold $p_{{\mathrm T}}>2$~GeV. Columns show 50--90\%, 30--50\%, and 0--30\% centrality. RecoReco and RecoGen both use reconstructed jets and change only the track source. Nominal single-track correction is applied; residual pair correction is OFF. Archived histograms, errors, native bins, graphs, and validity masks are copied exactly with their common raw exposure and selected reconstructed-jet population. EEC has no rebinning, area normalization, subtraction, or unfolding. The label Reco/Gen denotes the archived RecoReco/RecoGen ratio with its saved independent-histogram errors and masks. "
        captions = []
        for page, view in ((1, r"Full view on linear $\Delta r$ from 0 to 0.8, retaining the first-bin excess."), (2, r"Additional reporting view on logarithmic $\Delta r$ from 0.008 to 0.39; the preceding full view is retained.")):
            captions.append(base.caption_figure(f"appendix/OO_{observable}.pdf", f"fig:tracking-jussi-v2-oo-{observable.lower().replace('_', '-')}-{'full' if page == 1 else 'zoom'}", text + view + r" Ratio ranges include displayed errors.", page))
        caption = "\n".join(captions)
        (out / "captions" / f"OO_{observable}.tex").write_text(caption)
        all_text.append(caption)
    (out / "captions/captions.tex").write_text("% Paths are relative to the output directory.\n" + "\n".join(all_text))


def metadata(receipts, scratch):
    return {
        "created_utc": datetime.now(timezone.utc).isoformat(), "physics_validation": False,
        "revision": "Explicit user-authorized v2: coarser Jussi bins, no event normalization, Reco/Gen label and smaller legends",
        "supersedes_for_single_tracks": "Earlier per-event/native-bin instructions; v1 products and production sources remain protected",
        "root_drawing": "drawTrackingJussiRaw.C; ROOT draws panels, groups densities and constructs new single-track ratios",
        "assembly": "plain pdfTeX embeds existing vector panels, three columns per page",
        "systems": {"OO": "PYTHIA+HIJING OO 5.36 TeV", "pp": "Pythia pp 5.36 TeV; no generator version inferred"},
        "normalization": "No division by any selected-event sum; projected histograms are already bin-width densities",
        "density_grouping": "Regular groups: y=Σ(y_i*w_i)/W; Sumw2=Σ(Sumw2_i*w_i²)/W²; never average ratios",
        "factors": FACTORS, "native_bins": NATIVE_BINS, "coarse_bins": OUTPUT_BINS,
        "actual_edges": "provenance/coarse_bin_edges.json", "single_track_datasets": 12,
        "flow_handling": "Native contents/errors/Sumw2 retained exactly as opaque flows; no flow-width interpretation",
        "entries": "Grouped histograms retain source GetEntries; these are not event denominators",
        "selected_events": "provenance/selected_event_provenance.json records event sums only as provenance; OO RecoReco/RecoGen exposure differences remain in raw ratios",
        "single_track_selection": "Inclusive selected-event histograms; no EEC jet-pT restriction; angular slice exact T2=2-3 GeV",
        "single_track_ratio": "Reco/Gen from grouped corrected or uncorrected reconstructed yield over grouped generated yield; denominator must be positive",
        "uncertainty_model": "Native marginal Sumw2; independent-histogram hypot(σn/d, (n/d)*σd/d); zero cross-histogram covariance; no event-normalizer denominator",
        "EEC_handling": "Nine archived OO n=1 datasets copied exactly: native bins, errors, graphs and masks; no recalculation or grouping",
        "EEC_stage": "Same jet/all subevents; nominal single-track correction; residual pair correction OFF; common raw exposure/reconstructed jets; no area normalization, subtraction or unfolding",
        "EEC_ratio_label": "Reco/Gen means archived RecoReco/RecoGen; both use reconstructed jets",
        "EEC_views": {"page_1": "Full linear Delta r 0-0.8", "page_2": "Additional log reporting view 0.008-0.39"},
        "legend": {"text_pixels": 35, "previous_pixels": 39, "generated": "filled square21/color38", "corrected": "red circle20", "uncorrected": "blue circle20"},
        "main_columns": list(base.TRACKS), "track_pt_display_GeV": [0, 50],
        "appendix_centrality_columns_percent": [[50, 90], [30, 50], [0, 30]],
        "pp_projection_receipts": receipts,
        "pp_exposure_evidence": "Matching aggregate MergeProvenance coverage: 176 forests, 56585000 source events; no physical event-ID equality claim",
        "unresolved_provenance": [{"source": relative(base.PP_RECO), "status": "SOURCE_RECEIPT_MISMATCH",
            "current_sha256": base.PP_HASHES[base.PP_RECO],
            "receipt_sha256": "fb330033df9014f10aa6aecca77dd818b6a96766d1d8c694e40c3ff91c1620a0",
            "action": "Current chosen payload used read-only; discrepancy unresolved; source not claimed validated"}],
        "unresolved_channels": [{"channel": "pp EEC", "status": "OUTSIDE_CURRENT_REQUEST"},
                                {"channel": "OO n=2", "status": "SAVED_ARCHIVE_NOT_AVAILABLE"}],
        "scratch": str(scratch), "completion_scope": "Software/transformation/PDF checks; no physics-closure verdict"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="figures/closure/tracking_JussiStyle_v2", help="Fresh subdirectory beneath figures/closure")
    args = parser.parse_args()
    requested = REPO / args.out
    # Refuse before ROOT import/invocation or output creation.
    if os.path.lexists(requested):
        raise SystemExit("Refusing existing output directory: " + str(requested))
    out = requested.resolve()
    if out == CLOSURE.resolve() or not out.is_relative_to(CLOSURE.resolve()):
        raise SystemExit("Output must be a fresh subdirectory beneath figures/closure")
    paths = protected_paths()
    require(len(paths) == len(set(paths)), "Duplicate protected source paths")
    missing = [relative(path) for path in paths if not path.is_file()]
    require(not missing, "Missing protected sources: " + ", ".join(missing))
    before = {relative(path): sha256(path) for path in paths}
    receipts = base.check_receipts(before)
    for executable in ("root", "pdftex", "pdfinfo", "pdfimages"):
        require(shutil.which(executable), f"Missing {executable}; invoke with bash validation/run3Workflow/offline_runtime.sh python3 plotting/TrackingJussi/raw_yields.py")
    adapters = [HERE / n for n in ("raw_yields.py", "run.py", "README.md", "drawTrackingJussiRaw.C", "drawTrackingJussi.C", "TrackingJussiStyle.h")]
    require(all(path.is_file() for path in adapters), "Incomplete v2 ROOT adapter")
    out.mkdir(parents=True)
    for name in base.SUBDIRECTORIES:
        (out / name).mkdir()
    scratch = Path(tempfile.mkdtemp(prefix="tracking_jussi_raw_", dir="/tmp"))
    argv = ["bash", "validation/run3Workflow/offline_runtime.sh", "python3", "plotting/TrackingJussi/raw_yields.py", "--out", str(out)]
    commands = [{"cwd": str(REPO), "argv": argv, "actual_python_argv": sys.argv, "shell_display": shlex.join(argv)}]
    write_json(out / "provenance/source_hashes_before.json", before)
    write_json(out / "provenance/adapter_hashes.json", {relative(path): sha256(path) for path in adapters})
    write_json(out / "provenance/metadata.json", metadata(receipts, scratch))
    write_json(out / "provenance/input_object_manifest.json", single_sources())
    for lo, hi in base.CENTRALITIES:
        source = ARCHIVE / f"Nominal_C{lo}-{hi}_n1_input_checks.txt"
        shutil.copy2(source, out / "provenance" / source.name)
    for tag, source in (("pp_RecoReco_projection.json", base.PP_RECO.parent / "projection.json"),
                        ("pp_RecoGen_projection.json", base.PP_GEN.parent / "projection.json")):
        shutil.copy2(source, out / "provenance" / tag)
    checks = {"status": "IN_PROGRESS", "physics_validation": False, "scratch": str(scratch)}
    write_json(out / "qa/selection_and_checks.json", checks)
    try:
        invocation = str(HERE / "drawTrackingJussiRaw.C") + "(" + ",".join(json.dumps(str(path)) for path in
            (ARCHIVE, OO_RECO, OO_GEN, base.PP_RECO, base.PP_GEN, out, scratch)) + ")"
        base.execute(["root", "-l", "-b", "-q", invocation], REPO, out / "logs/root.log", commands)
        require("TRACKING_JUSSI_RAW_PASS" in (out / "logs/root.log").read_text(), "ROOT marker TRACKING_JUSSI_RAW_PASS missing")
        required = ("numerical/numerical.root", "numerical/histograms.csv", "numerical/ratios.csv",
                    "qa/numerical_checks.tsv", "qa/rebin_checks.tsv", "qa/display_ranges.csv", "provenance/source_objects.tsv")
        require(all((out / name).is_file() for name in required), "ROOT omitted required numerical/QA files")
        write_json(out / "qa/independent_numerical_readback.json", numerical_readback(out))
        figures = base.assemble_figures(out, scratch, commands)
        base.write_manifest(out, figure_manifest(figures, scratch))
        write_captions(out)
        write_json(out / "qa/pdf_checks.json", base.pdf_checks(out, figures, commands))
        checks.update(status="PASS", PDF_files=10, PDF_pages=13, main_PDFs=4, appendix_PDFs=6, PNG_files_created=0,
                      embedded_raster_images=0, datasets=21, raw_single_track_datasets=12, exact_archived_EEC_datasets=9,
                      OO_original_figures_mapped=18, pp_added_datasets=3, full_EEC_views_retained=True,
                      source_files_hashed=len(before), numerical_readback="PASS", density_grouping="PASS",
                      event_normalization_applied=False)
        (out / "README.txt").write_text(
            "Ten vector PDFs (13 pages): four main tracking figures, three OO observable appendices and three two-page OO EEC appendices.\n"
            "V2 implements user-authorized coarse Jussi bins, weighted density yields without event normalization, Reco/Gen labels and 35-pixel legends.\n"
            "Twelve single-track datasets come from projected native densities, grouped 10/2/2 into 50/25/32 bins. Ratios are recomputed after grouping with independent Sumw2 errors.\n"
            "Nine OO n=1 EEC datasets retain archived numerical histograms, errors, bins, graphs and masks exactly. Full EEC views precede reporting zooms.\n"
            "Native snapshots/Sumw2, coarse edges, source-object manifests, transformation audits, source hashes, captions and commands accompany the figures. Protected v1 PDFs/numerical ROOT and production sources remain unchanged.\n"
            "The pp RecoReco checksum differs from its projection receipt: SOURCE_RECEIPT_MISMATCH remains unresolved. Matching aggregate coverage does not prove physical event-ID equality.\n"
            "No MC/event processing, projection, fit, EEC rebinning, area normalization, subtraction, unfolding or Python drawing is performed. PASS covers software/transformation/PDF checks, not physics closure.\n"
            "pp EEC is outside this request; OO n=2 saved archives are unavailable. Neither is manufactured.\n"
            "Reproduction: bash validation/run3Workflow/offline_runtime.sh python3 plotting/TrackingJussi/raw_yields.py\n"
            "Definitions: plotting/TrackingJussi/README.md. Local scratch retained at: " + str(scratch) + "\n")
    except Exception as error:
        checks.update(status="FAIL", error=str(error))
        raise
    finally:
        after = {relative(path): sha256(path) for path in paths}
        write_json(out / "provenance/source_hashes_after.json", after)
        checks["protected_sources_unchanged"] = before == after
        if before != after:
            checks.update(status="FAIL", error="Protected source hashes changed during plotting")
        write_json(out / "qa/selection_and_checks.json", checks)
        write_json(out / "provenance/commands.json", commands)
        (out / "provenance/commands.txt").write_text("\n\n".join("cwd=" + item["cwd"] + "\n" + item["shell_display"] for item in commands) + "\n")
        require(before == after, "Protected source hashes changed during plotting")
    print("PASS: ten vector PDFs (13 pages), 12 coarse raw-yield datasets, nine unchanged EEC datasets; protected sources/v1 unchanged.")
    print("OUTPUT", out)
    print("SCRATCH", scratch)


if __name__ == "__main__":
    main()
