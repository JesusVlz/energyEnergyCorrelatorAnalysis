#!/usr/bin/env python3
"""Restyle saved tracking histograms with ROOT and assemble ten vector PDFs."""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone

REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
CLOSURE = REPO / "figures/closure"
ORIGINAL = CLOSURE / "tracking"
ARCHIVE = ORIGINAL / "archive"
CENTRALITIES = ((0, 30), (30, 50), (50, 90))
TRACKS = ("trackPt", "trackEta", "trackPhi")
EECS = ("EEC_J40-80_T2", "EEC_J80-120_T2", "EEC_J120-160_T2")
PP_BASE = REPO / "projected/ppMC/partial"
PP_RECO = PP_BASE / "ppRef_MC_inclusive_Nominal_RecoReco/projections/raw/n1_processed.root"
PP_GEN = PP_BASE / "ppRef_MC_inclusive_RecoGen/projections/raw/n1_processed.root"
PP_HASHES = {
    PP_RECO: "08cc813c25bf9d8efee057e8d37f5c2bc19c8fb6a80d2734a34e7abba30dd058",
    PP_GEN: "d3e5e937b48be3b01cf063c17bb02ac493aaca5b8b44e99fe775df31fb493b47",
}
SUBDIRECTORIES = ("main", "appendix", "numerical", "captions", "provenance", "logs", "qa")


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha256(path):
    result = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def relative(path):
    return str(path.relative_to(REPO))


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def read_csv(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def oo_sources():
    return {
        f"OO_C{lo}_{hi}_{observable}": ARCHIVE / f"Nominal_C{lo}-{hi}_n1_{observable}"
        for lo, hi in CENTRALITIES for observable in TRACKS + EECS
    }


def source_paths():
    paths = []
    for stem in oo_sources().values():
        paths.extend((stem.with_suffix(".root"), stem.with_suffix(".csv"), ORIGINAL / (stem.name + ".pdf")))
    paths.extend(ARCHIVE / f"Nominal_C{lo}-{hi}_n1_input_checks.txt" for lo, hi in CENTRALITIES)
    paths.extend((PP_RECO, PP_GEN, PP_RECO.parent / "projection.json", PP_GEN.parent / "projection.json"))
    paths.extend(REPO / name for name in (
        "plotting/archive/run2/trackClosurePlotter.C", "plotting/trackClosurePlotterRun3.C",
        "plotting/README_Run3Tracking.md", "plotting/JDrawer.h", "runOOTrackingPlots.sh",
        "validation/run3Workflow/offline_runtime.sh",
    ))
    return paths


def check_receipts(hashes):
    records = []
    for correlation, source in enumerate((PP_RECO, PP_GEN)):
        receipt_path = source.parent / "projection.json"
        receipt = json.loads(receipt_path.read_text())
        require(receipt.get("status") == "PASS", f"Projection receipt is not PASS: {receipt_path}")
        require(receipt.get("system") == "ppMC" and receipt.get("eec_mode") == "raw", f"Unexpected pp source stage: {receipt_path}")
        require(receipt.get("metadata", {}).get("DataType") == [12.0], "pp receipt DataType must be 12")
        require(receipt.get("metadata", {}).get("McCorrelationType") == [float(correlation)], "pp receipt correlation order must be RecoReco, RecoGen")
        matches = [p for p in receipt.get("products", []) if p.get("power") == 1 and Path(p["path"]).resolve() == source.resolve()]
        require(len(matches) == 1, f"Expected exactly one matching n=1 product: {receipt_path}")
        actual = hashes[relative(source)]
        require(actual == PP_HASHES[source], f"Chosen current pp ROOT payload changed: {source}")
        declared = matches[0].get("sha256")
        records.append({"path": relative(source), "receipt": relative(receipt_path), "power": 1, "sha256": actual, "receipt_sha256": declared, "receipt_hash_matches": actual == declared, "correlation_type": correlation, "status": "RECEIPT_MATCH" if actual == declared else "SOURCE_RECEIPT_MISMATCH", "interpretation": "Current chosen numerical payload is hashed and preserved; a receipt mismatch is an unresolved provenance issue, not repaired by the plotting adapter"})
    return records


def execute(argv, cwd, log_path, commands):
    commands.append({"cwd": str(cwd), "argv": [str(arg) for arg in argv], "shell_display": shlex.join(map(str, argv)), "log": str(log_path)})
    with log_path.open("w") as log:
        subprocess.run(list(map(str, argv)), cwd=cwd, stdout=log, stderr=subprocess.STDOUT, check=True)


def assemble(out, scratch, destination, pages, commands):
    """Embed existing ROOT PDF pages directly; no rasterization or Python drawing."""
    tag = Path(destination).stem
    lines = [r"\pdfoutput=1", r"\pdfhorigin=0pt", r"\pdfvorigin=0pt", r"\pdfminorversion=7"]
    for panels in pages:
        require(len(panels) == 3, "Every assembled page must have three columns")
        for number, panel in enumerate(panels):
            require((scratch / panel).is_file(), f"Missing ROOT panel: {panel}")
            lines.extend((rf"\pdfximage width56.6667mm page1 cropbox {{{panel}}}", rf"\setbox{number * 2}=\hbox{{\pdfrefximage\pdflastximage}}"))
        lines.extend((r"\setbox6=\hbox{\box0\box2\box4}", r"\pdfpagewidth=\wd6", r"\pdfpageheight=\ht6", r"\advance\pdfpageheight by\dp6", r"\shipout\box6"))
    lines.append(r"\end")
    tex = scratch / f"{tag}_assembly.tex"
    tex.write_text("\n".join(lines) + "\n")
    execute(["pdftex", "-interaction=nonstopmode", "-halt-on-error", tex.name], scratch, out / "logs" / f"{tag}_assembly.log", commands)
    shutil.copy2(tex.with_suffix(".pdf"), out / destination)
    shutil.copy2(tex, out / "provenance" / tex.name)
    return {"path": destination, "pages": len(pages), "columns": pages, "page_width_mm": 170.0001, "panel_width_mm": 56.6667}


def assemble_figures(out, scratch, commands):
    figures = []
    for lo, hi in CENTRALITIES:
        panels = [f"OO_C{lo}_{hi}_{observable}.pdf" for observable in TRACKS]
        figures.append(assemble(out, scratch, f"main/OO_C{lo}_{hi}_tracking.pdf", [panels], commands))
    figures.append(assemble(out, scratch, "main/pp_tracking.pdf", [[f"pp_{observable}.pdf" for observable in TRACKS]], commands))
    # Jussi's OO reference orders centralities from peripheral to central.
    for observable in TRACKS:
        panels = [f"OO_C{lo}_{hi}_{observable}.pdf" for lo, hi in reversed(CENTRALITIES)]
        figures.append(assemble(out, scratch, f"appendix/OO_{observable}_centralities.pdf", [panels], commands))
    for observable in EECS:
        full = [f"OO_C{lo}_{hi}_{observable}.pdf" for lo, hi in reversed(CENTRALITIES)]
        zoom = [panel.replace(".pdf", "_zoom.pdf") for panel in full]
        figures.append(assemble(out, scratch, f"appendix/OO_{observable}.pdf", [full, zoom], commands))
    return figures


def figure_manifest(figures, scratch):
    manifest = []
    for dataset, source in oo_sources().items():
        panel = dataset + ".pdf"
        representations = []
        for figure in figures:
            for page, columns in enumerate(figure["columns"], 1):
                for column, name in enumerate(columns, 1):
                    if name in (panel, dataset + "_zoom.pdf"):
                        representations.append({"output": figure["path"], "page": page, "column": column, "view": "reporting_zoom" if "_zoom.pdf" in name else "full", "panel": name})
        manifest.append({"dataset": dataset, "status": "RESTYLED_SAVED_NUMERICAL_SOURCE", "original_figure": relative(ORIGINAL / (source.name + ".pdf")), "source_root": relative(source.with_suffix(".root")), "source_csv": relative(source.with_suffix(".csv")), "single_refined_panel": str(scratch / panel), "panel_sha256": sha256(scratch / panel), "representations": representations, "duplicate_representation_count": len(representations) - 1})
    for observable in TRACKS:
        panel = f"pp_{observable}.pdf"
        manifest.append({"dataset": f"pp_{observable}", "status": "ADDED_NUMERICAL_SOURCE_RECEIPT_MISMATCH", "original_figure": None, "source_roots": [relative(PP_RECO), relative(PP_GEN)], "single_refined_panel": str(scratch / panel), "panel_sha256": sha256(scratch / panel), "representations": [{"output": "main/pp_tracking.pdf", "page": 1, "column": TRACKS.index(observable) + 1, "view": "full", "panel": panel}], "duplicate_representation_count": 0})
    return manifest


def write_manifest(out, manifest):
    write_json(out / "provenance/figure_manifest.json", manifest)
    with (out / "provenance/figure_manifest.csv").open("w", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=("dataset", "status", "original_figure", "single_refined_panel", "output", "page", "column", "view", "duplicate_representation_count"))
        writer.writeheader()
        for item in manifest:
            for rep in item["representations"]:
                row = {key: item[key] for key in ("dataset", "status", "original_figure", "single_refined_panel", "duplicate_representation_count")}
                row.update({key: rep[key] for key in ("output", "page", "column", "view")})
                writer.writerow(row)


def caption_figure(pdf, label, text, page=None):
    option = "width=\\textwidth" + (f",page={page}" if page else "")
    return "\n".join((r"\begin{figure}[htbp]", r"\centering", rf"\includegraphics[{option}]{{{pdf}}}", rf"\caption{{{text}}}\label{{{label}}}", r"\end{figure}", ""))


def write_captions(out):
    shared = (
        r"Generated particles, nominally corrected reconstructed tracks, and uncorrected reconstructed tracks are compared in inclusive single-track histograms of selected events, without a restriction to an EEC reporting jet-$p_{\mathrm T}$ interval. "
        r"The columns show track $p_{\mathrm T}$, $\eta$, and $\varphi$; the angular distributions use the exact stored $2<p_{\mathrm T}<3$~GeV slice. "
        r"The lower panels show reconstructed tracks divided by generated particles. Stored marginal histogram errors are retained and propagated with zero cross-histogram covariance and fixed selected-event normalizers; normalizer uncertainty is omitted. "
        r"The displayed track-$p_{\mathrm T}$ range is 0--50~GeV; all numerical bins and flow bins are retained. Partly accepted first bins and angular boundary effects remain unaltered. Unsupported ratio bins are omitted according to their masks. This is a tracking comparison rather than full analysis closure."
    )
    all_text = []
    for lo, hi in CENTRALITIES:
        name = f"OO_C{lo}_{hi}_tracking"
        text = rf"Tracking comparison in PYTHIA+HIJING OO simulation at $\sqrt{{s_{{\mathrm{{NN}}}}}}=5.36$~TeV, {lo}--{hi}\% centrality. " + shared + r" The existing per-event normalized OO histograms, native archive binning, ratios, and validity masks are preserved without another normalization."
        caption = caption_figure(f"main/{name}.pdf", f"fig:tracking-jussi-oo-c{lo}-{hi}", text)
        (out / "captions" / f"{name}.tex").write_text(caption)
        all_text.append(caption)
    pp_text = r"Tracking comparison in Pythia pp simulation at $\sqrt{s}=5.36$~TeV. " + shared + r" The saved projected RecoReco and RecoGen histograms are normalized once by their common selected weighted-event sum, $48\,240\,166.376722224$. These source histograms are already bin-width densities, so no further bin-width division is applied. All native 500 $p_{\mathrm T}$, 50 $\eta$, and 64 $\varphi$ bins, together with flow bins in the numerical export, are preserved. The saved source has $p_{\mathrm T}^{\mathrm{track}}>0.5$~GeV and $|\eta^{\mathrm{track}}|<2.4$; no generator version is inferred."
    caption = caption_figure("main/pp_tracking.pdf", "fig:tracking-jussi-pp", pp_text)
    (out / "captions/pp_tracking.tex").write_text(caption)
    all_text.append(caption)
    for observable, title in zip(TRACKS, (r"track $p_{\mathrm T}$", r"track $\eta$", r"track $\varphi$")):
        text = rf"Saved {title} tracking comparison in PYTHIA+HIJING OO simulation at $\sqrt{{s_{{\mathrm{{NN}}}}}}=5.36$~TeV. Columns show 50--90\%, 30--50\%, and 0--30\% centrality, from left to right. " + (r"Angular distributions use the exact stored $2<p_{\mathrm T}<3$~GeV slice. " if observable != "trackPt" else "") + r"These are the same numerical panels as the main tracking figures, regrouped by observable. Inclusive selected-event spectra retain the archived per-event normalization, binning, statistical errors, ratio points, and validity masks. Ratio uncertainties use the independent-histogram approximation with fixed normalizers."
        name = f"OO_{observable}_centralities"
        caption = caption_figure(f"appendix/{name}.pdf", f"fig:tracking-jussi-oo-{observable.lower()}-centralities", text)
        (out / "captions" / f"{name}.tex").write_text(caption)
        all_text.append(caption)
    for observable in EECS:
        jet_low, jet_high = observable.split("_J")[1].split("_T")[0].split("-")
        base = rf"Same-jet, all-subevent $n=1$ EEC comparison in PYTHIA+HIJING OO simulation at $\sqrt{{s_{{\mathrm{{NN}}}}}}=5.36$~TeV for reconstructed jets with ${jet_low}<p_{{\mathrm T}}^{{\mathrm{{jet}}}}<{jet_high}$~GeV and track threshold $p_{{\mathrm T}}>2$~GeV. Columns show 50--90\%, 30--50\%, and 0--30\% centrality. RecoReco and RecoGen both use reconstructed jets; the track source changes from reconstructed tracks to generated particles. The nominal single-track correction is applied and the residual pair correction is OFF. Histograms retain the common raw exposure and selected reconstructed-jet population; there is no independent area normalization, background subtraction, or unfolding. The lower panels show the archived RecoReco/RecoGen ratio with independent-histogram errors and the saved validity mask. "
        captions = []
        for page, view in ((1, r"Full view on a linear $\Delta r$ axis from 0 to 0.8, including the first bin and its large excess; the ratio range includes all displayed errors."), (2, r"Additional reporting view on a logarithmic $\Delta r$ axis from 0.008 to 0.39. The ratio range includes displayed errors. The full view on the preceding page is retained.")):
            captions.append(caption_figure(f"appendix/OO_{observable}.pdf", f"fig:tracking-jussi-oo-{observable.lower().replace('_', '-')}-{'full' if page == 1 else 'zoom'}", base + view, page=page))
        text = "\n".join(captions)
        (out / "captions" / f"OO_{observable}.tex").write_text(text)
        all_text.append(text)
    (out / "captions/captions.tex").write_text("% Paths are relative to the output directory.\n" + "\n".join(all_text))


def same_float(actual, expected, context):
    actual, expected = float(actual), float(expected)
    require(actual == expected or (math.isnan(actual) and math.isnan(expected)), f"Independent numerical readback mismatch: {context}: {actual!r} != {expected!r}")


def numerical_readback(out):
    """Read ROOT/CSV independently; no processing, fitting, or Python plotting."""
    # The existing-output refusal in main occurs before this ROOT import.
    import ROOT

    ROOT.gROOT.SetBatch(True)
    hist_rows = read_csv(out / "numerical/histograms.csv")
    ratio_rows = read_csv(out / "numerical/ratios.csv")
    expected = set(oo_sources()) | {f"pp_{observable}" for observable in TRACKS}
    require({row["dataset"] for row in hist_rows} == expected, "Expected 21 histogram datasets")
    require({row["dataset"] for row in ratio_rows} == expected, "Expected 21 ratio datasets")
    saved = ROOT.TFile.Open(str(out / "numerical/numerical.root"), "READ")
    require(saved and not saved.IsZombie(), "Cannot read the exported numerical ROOT file")
    count = 0
    source_fields = ("low", "high", "gen", "gen_error", "reco", "reco_error", "ratio", "ratio_error", "valid", "uncorrected", "uncorrected_error", "uncorrected_ratio", "uncorrected_ratio_error")
    try:
        for dataset in sorted(expected):
            folder = saved.GetDirectory(dataset)
            require(bool(folder), f"Missing ROOT numerical directory: {dataset}")
            hrows = [row for row in hist_rows if row["dataset"] == dataset]
            rrows = [row for row in ratio_rows if row["dataset"] == dataset]
            objects = {field: folder.Get(key) for field, key in (("gen", "generated"), ("reco", "reconstructed_corrected"), ("uncorrected", "reconstructed_uncorrected"))}
            require(bool(objects["gen"]) and bool(objects["reco"]), f"Missing saved spectra: {dataset}")
            n_bins = objects["gen"].GetNbinsX()
            require(len(hrows) == n_bins + 2 and len(rrows) == n_bins, f"Regular/flow bin count mismatch: {dataset}")
            require([int(row["bin"]) for row in hrows] == list(range(n_bins + 2)), f"Non-native histogram bin order: {dataset}")
            require([int(row["bin"]) for row in rrows] == list(range(1, n_bins + 1)), f"Ratio bin order mismatch: {dataset}")
            for row in hrows:
                index = int(row["bin"])
                for field, histogram in objects.items():
                    if not histogram:
                        require(math.isnan(float(row[field])), f"Unexpected uncorrected EEC value: {dataset}")
                        continue
                    require(histogram.GetNbinsX() == n_bins, f"Incompatible ROOT bin count: {dataset}")
                    same_float(row[field], histogram.GetBinContent(index), f"{dataset}/{field}/bin{index}")
                    same_float(row[field + "_error"], histogram.GetBinError(index), f"{dataset}/{field}_error/bin{index}")
                    require(math.isfinite(float(row[field])) and math.isfinite(float(row[field + "_error"])), f"Nonfinite saved spectrum: {dataset}")
                    require(histogram.GetSumw2N() > index, f"Missing native Sumw2: {dataset}/{field}")
                    same_float(row[field + "_sumw2"], histogram.GetSumw2().At(index), f"{dataset}/{field}_sumw2/bin{index}")
                    count += 3
            for prefix, key in (("", "corrected_over_gen"), ("uncorrected_", "uncorrected_over_gen")):
                graph = folder.Get(key)
                mask = folder.Get(key + "_valid")
                if prefix and "EEC_" in dataset:
                    continue
                require(bool(graph) and bool(mask), f"Missing ratio graph/mask: {dataset}/{key}")
                valid_rows = [row for row in rrows if int(float(row[prefix + "valid"]))]
                require(graph.GetN() == len(valid_rows), f"Ratio graph point count mismatch: {dataset}/{key}")
                for row in rrows:
                    same_float(mask.GetBinContent(int(row["bin"])), row[prefix + "valid"], f"{dataset}/{key}/mask")
                    if not int(float(row[prefix + "valid"])):
                        require(math.isnan(float(row[prefix + "ratio"])), f"Invalid ratio is not NaN: {dataset}")
                for index, row in enumerate(valid_rows):
                    for actual, column in ((graph.GetPointX(index), "x"), (graph.GetPointY(index), prefix + "ratio"), (graph.GetErrorX(index), "x_error"), (graph.GetErrorY(index), prefix + "ratio_error")):
                        same_float(actual, row[column], f"{dataset}/{key}/point{index}/{column}")
                        count += 1
            if dataset in oo_sources():
                original_rows = read_csv(oo_sources()[dataset].with_suffix(".csv"))
                require(len(original_rows) == n_bins, f"OO archive CSV bin count changed: {dataset}")
                for source, hrow, rrow in zip(original_rows, hrows[1:-1], rrows):
                    exported = dict(hrow, **rrow)
                    for field in source_fields:
                        if field in source:
                            same_float(source[field], exported[field], f"{dataset}/archive_csv/{field}/bin{hrow['bin']}")
                            count += 1
        for observable, bins in zip(TRACKS, (500, 50, 64)):
            require(saved.Get(f"pp_{observable}/generated").GetNbinsX() == bins, f"pp native binning changed: {observable}")
        return {"status": "PASS", "method": "Independent PyROOT readback against exported CSV plus original OO CSV; no plotting or ratio recomputation", "datasets": len(expected), "exact_float_comparisons": count, "histogram_csv_rows_including_flows": len(hist_rows), "ratio_csv_rows_regular_bins": len(ratio_rows), "root_version": ROOT.gROOT.GetVersion()}
    finally:
        saved.Close()


def pdf_checks(out, figures, commands):
    checks = []
    for figure in figures:
        path = out / figure["path"]
        argv = ["pdfinfo", str(path)]
        result = subprocess.run(argv, check=True, capture_output=True, text=True)
        commands.append({"cwd": str(REPO), "argv": argv, "shell_display": shlex.join(argv)})
        (out / "qa" / (path.stem + "_pdfinfo.txt")).write_text(result.stdout)
        pages = re.search(r"^Pages:\s+(\d+)\s*$", result.stdout, re.MULTILINE)
        require(pages and int(pages.group(1)) == figure["pages"], f"Wrong PDF page count: {path}")
        argv = ["pdfimages", "-list", str(path)]
        result = subprocess.run(argv, check=True, capture_output=True, text=True)
        commands.append({"cwd": str(REPO), "argv": argv, "shell_display": shlex.join(argv)})
        (out / "qa" / (path.stem + "_pdfimages.txt")).write_text(result.stdout)
        require(not any(re.match(r"^\s*\d+\s+\d+\s+", line) for line in result.stdout.splitlines()), f"Raster image embedded in vector figure: {path}")
        checks.append({"path": figure["path"], "pages": figure["pages"], "embedded_raster_images": 0, "sha256": sha256(path)})
    pdfs = sorted(relative(path) for path in out.rglob("*.pdf"))
    require(len(pdfs) == 10, f"Expected exactly ten PDFs, found {len(pdfs)}")
    require(not list(out.rglob("*.png")), "Unexpected PNG output")
    return checks


def metadata(receipts, scratch):
    return {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "physics_validation": False,
        "plotting_only": True,
        "root_drawing": "drawTrackingJussi.C; all PDF drawing and ratio construction are in ROOT",
        "assembly": "plain pdfTeX direct shipout, three existing vector PDF panels per page",
        "systems": {"OO": "PYTHIA+HIJING OO 5.36 TeV", "pp": "Pythia pp 5.36 TeV; generator version unspecified"},
        "display_label_correction": "OO generator display label set to PYTHIA+HIJING per owner instruction; source numerical objects unchanged",
        "pp_projection_receipts": receipts,
        "pp_common_selected_event_sumw": 48240166.376722224,
        "pp_selected_event_object": "eventQA/selectedActivityWeighted, bin 5, label pp selected",
        "pp_normalization": "Saved native bin-width densities scaled once by 1/common selected-event sumw; no second width division; no rebinning",
        "pp_native_bins": {"trackPt": 500, "trackEta": 50, "trackPhi": 64},
        "pp_source_selection": {"DataType": 12, "McCorrelationType": [0, 1], "MinTrackPt_GeV": 0.5, "track_abs_eta_max": 2.4, "reconstructed_jet_pt_GeV": [10, 5020], "jet_abs_eta_max": 1.6, "jet_R": 0.4, "MatchJets": 0},
        "pp_exposure_evidence": "Matching aggregate MergeProvenance UUIDs/counts for 176 sources and 56585000 source events; this does not establish physical event-ID agreement",
        "OO_normalization": "Archived single tracks are already normalized per selected weighted event; saved EEC uses common raw exposure; no new normalization",
        "single_track_selection": "Inclusive single tracks in selected events; no restriction to an EEC reporting jet-pT bin",
        "angular_selection": "Exact stored 2-3 GeV track-pT slice (T2), not integrated T7",
        "track_ratio": "Reco tracks / Gen particles",
        "EEC_stage": "n=1, same jet, all subevents; nominal single-track correction; residual pair correction OFF; common reco selected jets and raw exposure; no area normalization, subtraction, or unfolding",
        "EEC_ratio": "RecoReco / RecoGen; reconstructed jets in both, reconstructed tracks versus generated particles",
        "uncertainty_model": "Stored marginal histogram Sumw2 errors; independent-histogram ratio propagation; normalizers fixed; zero cross-histogram covariance; no event-level covariance inference",
        "OO_ratio_handling": "Saved ratio graphs and validity masks copied exactly without recalculation",
        "pp_ratio_handling": "New independent-histogram ratios made in ROOT from saved density histograms; no forest or MC processing",
        "EEC_views": {"page_1": "Full native bins on linear x 0-0.8; full error-aware ratio range including first-bin excess", "page_2": "Additional reporting zoom on logarithmic x 0.008-0.39; error-aware ratio range"},
        "main_columns": ["trackPt", "trackEta", "trackPhi"],
        "appendix_centrality_columns_percent": [[50, 90], [30, 50], [0, 30]],
        "unresolved_provenance": [{"source": relative(PP_RECO), "status": "SOURCE_RECEIPT_MISMATCH", "current_sha256": PP_HASHES[PP_RECO], "receipt_sha256": "fb330033df9014f10aa6aecca77dd818b6a96766d1d8c694e40c3ff91c1620a0", "action": "Use current read-only numerical payload; preserve and export its values/errors; discrepancy remains unresolved"}],
        "unresolved_channels": [{"channel": "pp EEC", "status": "OUTSIDE_CURRENT_REQUEST", "action": "No pp EEC figure manufactured"}, {"channel": "OO n=2", "status": "SAVED_ARCHIVE_NOT_AVAILABLE", "action": "No n=2 figure manufactured"}],
        "scratch": str(scratch),
        "completion_scope": "Software and plotting fidelity checks; no full tracking-closure verdict",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="figures/closure/tracking_JussiStyle_v1", help="Fresh subdirectory beneath figures/closure")
    args = parser.parse_args()
    requested = REPO / args.out
    # This guard runs before any ROOT import, invocation, or output creation.
    if os.path.lexists(requested):
        raise SystemExit("Refusing existing output directory: " + str(requested))
    out = requested.resolve()
    if out == CLOSURE.resolve() or not out.is_relative_to(CLOSURE.resolve()):
        raise SystemExit("Output must be a fresh subdirectory beneath figures/closure")
    paths = source_paths()
    missing = [relative(path) for path in paths if not path.is_file()]
    require(not missing, "Missing required read-only sources: " + ", ".join(missing))
    before = {relative(path): sha256(path) for path in paths}
    receipts = check_receipts(before)
    for executable in ("root", "pdftex", "pdfinfo", "pdfimages"):
        require(shutil.which(executable) is not None, f"Missing {executable}; invoke with bash validation/run3Workflow/offline_runtime.sh python3 plotting/TrackingJussi/run.py")
    adapters = [HERE / name for name in ("run.py", "README.md", "drawTrackingJussi.C", "TrackingJussiStyle.h")]
    require(all(path.is_file() for path in adapters), "The isolated ROOT adapter is incomplete")
    out.mkdir(parents=True)
    for name in SUBDIRECTORIES:
        (out / name).mkdir()
    scratch = Path(tempfile.mkdtemp(prefix="tracking_jussi_", dir="/tmp"))
    commands = [{"cwd": str(REPO), "argv": ["bash", "validation/run3Workflow/offline_runtime.sh", "python3", "plotting/TrackingJussi/run.py", "--out", str(out)], "actual_python_argv": sys.argv, "shell_display": shlex.join(["bash", "validation/run3Workflow/offline_runtime.sh", "python3", "plotting/TrackingJussi/run.py", "--out", str(out)])}]
    write_json(out / "provenance/source_hashes_before.json", before)
    write_json(out / "provenance/adapter_hashes.json", {relative(path): sha256(path) for path in adapters})
    write_json(out / "provenance/metadata.json", metadata(receipts, scratch))
    for lo, hi in CENTRALITIES:
        source = ARCHIVE / f"Nominal_C{lo}-{hi}_n1_input_checks.txt"
        shutil.copy2(source, out / "provenance" / source.name)
    for tag, source in (("pp_RecoReco_projection.json", PP_RECO.parent / "projection.json"), ("pp_RecoGen_projection.json", PP_GEN.parent / "projection.json")):
        shutil.copy2(source, out / "provenance" / tag)
    checks = {"status": "IN_PROGRESS", "physics_validation": False, "scratch": str(scratch)}
    write_json(out / "qa/selection_and_checks.json", checks)
    try:
        invocation = str(HERE / "drawTrackingJussi.C") + "(" + ",".join(json.dumps(str(path)) for path in (ARCHIVE, PP_RECO, PP_GEN, out, scratch)) + ")"
        execute(["root", "-l", "-b", "-q", invocation], REPO, out / "logs/root.log", commands)
        require("TRACKING_JUSSI_PASS" in (out / "logs/root.log").read_text(), "ROOT completion marker TRACKING_JUSSI_PASS missing")
        required = ("numerical/numerical.root", "numerical/histograms.csv", "numerical/ratios.csv", "qa/numerical_checks.tsv", "qa/display_ranges.csv", "provenance/source_objects.tsv")
        require(all((out / name).is_file() for name in required), "ROOT adapter omitted required numerical or QA files")
        write_json(out / "qa/independent_numerical_readback.json", numerical_readback(out))
        figures = assemble_figures(out, scratch, commands)
        manifest = figure_manifest(figures, scratch)
        write_manifest(out, manifest)
        write_captions(out)
        pdfs = pdf_checks(out, figures, commands)
        write_json(out / "qa/pdf_checks.json", pdfs)
        checks.update(status="PASS", PDF_files=10, PDF_pages=13, main_PDFs=4, appendix_PDFs=6, PNG_files_created=0, embedded_raster_images=0, datasets=21, OO_original_figures_mapped=18, pp_added_datasets=3, full_EEC_views_retained=True, numerical_readback="PASS", source_files_hashed=len(before))
        (out / "README.txt").write_text("Ten vector PDFs: four one-page main tracking figures; three one-page OO observable comparisons; three two-page OO EEC comparisons with full view followed by reporting zoom.\n\nMain columns: pT, eta, phi. Appendix centralities: 50-90%, 30-50%, 0-30%.\nThe pp RecoReco numerical source hash differs from its saved projection receipt; this unresolved provenance issue is recorded in provenance/metadata.json. The current chosen ROOT payload is hashed and preserved, without repairing its source or receipt.\n\nThe 18 original OO figure sources are mapped in provenance/figure_manifest.json. Three pp single-track datasets are added from existing projected histograms. Saved numerical ROOT/CSV, captions, source and adapter hashes, exact commands and numerical/PDF checks accompany the figures.\n\nNo projection, event processing, fit, rebinning, EEC area normalization, or Python plotting is performed. Sources remain read-only. OO archived ratios and masks are copied; pp ratios use independent saved-histogram errors with a fixed common normalizer. PASS is a software and plotting-fidelity result, not a physics-closure verdict.\n\npp EEC is outside this request; OO n=2 saved archives are unavailable. Neither is manufactured.\n\nReproduction instructions and definitions: plotting/TrackingJussi/README.md.\nLocal ROOT panels and pdfTeX scratch retained at: " + str(scratch) + "\n")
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
    print("PASS: ten vector PDFs (13 pages), 21 numerical datasets, unchanged protected sources, no PNG.")
    print("OUTPUT", out)
    print("SCRATCH", scratch)


if __name__ == "__main__":
    main()
