#!/usr/bin/env python3
"""Orchestrate ROOT plotting and numerical/source audits; no Python drawing."""
import argparse
import collections
import csv
import hashlib
import json
import math
import shlex
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
SOURCES = [
    "projected/OOMC/partial/OO_MC_split_jetResponse_matchedJets/projections/raw/response_processed.root",
    "projected/OOMC/partial/OO_MC_integrated_jetResponse_matchedJets/projections/raw/response_processed.root",
    "projected/ppMC/partial/ppRef_MC_inclusive_jetResponse_matchedJets/projections/raw/qa_processed.root",
]
MERGES = [
    "projected/OOMC/partial/OO_MC_split_jetResponse_matchedJets/merged/OO_MC_split_jetResponse_matchedJets__raw.merge.json",
    "projected/OOMC/partial/OO_MC_integrated_jetResponse_matchedJets/merged/OO_MC_integrated_jetResponse_matchedJets__raw.merge.json",
    "projected/ppMC/partial/ppRef_MC_inclusive_jetResponse_matchedJets/merged/ppRef_MC_inclusive_jetResponse_matchedJets__raw.merge.json",
]
CAMPAIGN_BASE = Path("/eos/user/j/jvelazqu/HIN/eec-outputs/OOMC")
CAMPAIGNS = ["oomc_fast_20261121", "new_mc_20261119_223925",
             "oomc_jet_response_20261120_145435", "oomc_jet_response_fast_20261121"]

def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")

def card(file, key):
    obj = file.Get("JCard/" + key)
    return [obj.GetMatrixArray()[i] for i in range(obj.GetNrows())] if obj else None

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default="figures/jetQA/L2RelativeResponse_20261127_v1")
    args = parser.parse_args()
    out = Path(args.out)
    if not out.is_absolute():
        out = REPO / out
    out = out.resolve()
    if out.exists():
        raise SystemExit("Refusing existing output directory: " + str(out))
    if not out.is_relative_to((REPO / "figures/jetQA").resolve()):
        raise SystemExit("Use a fresh subdirectory of figures/jetQA")
    import ROOT
    ROOT.gROOT.SetBatch(True)
    # Exact sources and existing original jetQA files only, without a recursive crawl.
    protected = [REPO / p for p in SOURCES + MERGES]
    protected += [REPO / p.replace(".merge.json", ".root") for p in MERGES[:2]]
    protected += [p for p in (REPO / "figures/jetQA").iterdir() if p.is_file()]
    protected += [REPO / p for p in [
        "src/EECAnalyzer.cxx", "src/Run3JetQA.h", "src/EECHistograms.cxx",
        "plotting/archive/run2/constructJetPtClosures.C", "plotting/JDrawer.h",
        "plotting/plotRun3JetQA.C", "plotting/runAllRun3JetQA.C",
    ]]
    manifests = [CAMPAIGN_BASE / c / "manifest.json" for c in CAMPAIGNS]
    protected += manifests
    before = {str(p): digest(p) for p in protected}
    out.mkdir()
    provenance = out / "provenance"
    provenance.mkdir()
    write_json(provenance / "protected_sources_before.json", before)
    audit = []
    for path in manifests:
        data = json.loads(path.read_text())
        configs = data.get("configurations", [])
        if isinstance(configs, dict):
            configs = list(configs.values())
        audit.append({"manifest": str(path), "sha256": before[str(path)],
                      "all_Run3JEC_states": sorted({str(c.get("settings", {}).get("Run3JEC")) for c in configs}),
                      "response_configurations": [
                          {"id": c["id"], "settings": {k: c.get("settings", {}).get(k) for k in
                           ["MatchJets", "Run3JEC", "JetUncertainty", "MinJetPtCut", "JetAxis", "Run3JetID"]}}
                          for c in configs if "jetResponse" in c.get("id", "")]})
    write_json(provenance / "campaign_audit.json", audit)
    source_summary = []
    for projected, receipt in zip(SOURCES, MERGES):
        data = json.loads((REPO / receipt).read_text())
        f = ROOT.TFile.Open(str(REPO / projected), "READ")
        summary = {"projected": projected, "sha256": before[str(REPO / projected)],
                   "merge_receipt": receipt, "coverage": data.get("scope"),
                   "source_events": data.get("source_events"), "input_forests": len(data.get("indices", [])),
                   "original_source_paths": [s.get("path") for s in data.get("sources", [])],
                   "card": {k: card(f, k) for k in ["DataType", "McCorrelationType", "MatchJets",
                        "MinJetPtCut", "MaxJetPtCut", "JetEtaCut", "JetAxis", "JetRadius", "JetUncertainty"]}}
        f.Close()
        source_summary.append(summary)
    write_json(provenance / "matched_sources.json", source_summary)
    original_audit = []
    for prefix in ["OO_MC_split_jetResponse_C0-30", "OO_MC_integrated_jetResponse_integrated",
                   "ppRef_MC_inclusive_jetResponse"]:
        f = ROOT.TFile.Open(str(REPO / "figures/jetQA" / (prefix + "_numerical.root")), "READ")
        original = str(f.Get("input_file").GetTitle())
        f.Close()
        raw = ROOT.TFile.Open(original, "READ")
        closure = raw.Get("jetPtClosure")
        original_audit.append({"figure_prefix": prefix, "input": original,
                               "MatchJets": card(raw, "MatchJets"),
                               "closure_entries": closure.GetEntries(),
                               "available_QA_keys": [k.GetName() for k in raw.Get("run3JetQA").GetListOfKeys()]})
        raw.Close()
    write_json(provenance / "original_jetQA_sources.json", original_audit)
    write_json(provenance / "unavailable.json", {
        "before_L2Relative": "MISSING_SAVED_MATCHED_RESPONSE",
        "reason": "Original jetQA sources have MatchJets=0 and empty jetPtClosure. Matched companions save only final corrected reco/gen; calibrationPtWeighted has no gen-pT or eta match dimension. raw.root names analyzer outputs, not the raw JEC stage.",
        "scope": "Explicit original files, their workspace projections and matched companions, and configurations of four named OO campaigns. No job-directory crawl or forest reading.",
        "pp_selection_difference": "Saved matched pp companion has calibrated reco pT >=10 GeV; original jetQA pp source has >=40 GeV. Eta distributions preserve the saved integration; no new selection is inferred.",
    })
    command = ["root", "-l", "-b", "-q", str(HERE / "plotJetL2Response.C") + "(" + json.dumps(str(out)) + ")"]
    (out / "command.txt").write_text(shlex.join(command) + "\n")
    with (out / "plotting.log").open("w") as log:
        subprocess.run(command, cwd=REPO, stdout=log, stderr=subprocess.STDOUT, check=True)
    text = (out / "plotting.log").read_text()
    if "SOURCE_INVARIANCE_PASS" not in text:
        raise RuntimeError("ROOT did not complete its source checks; inspect plotting.log")
    rows = list(csv.DictReader((out / "fits.csv").open()))
    checks = list(csv.DictReader((out / "invariance.csv").open()))
    assert len(rows) == len(checks) == 570
    assert all(r[k] == "PASS" for r in checks for k in ["clone", "after_fit", "ROOT_roundtrip"])
    # Independent readback of every source CSV content/error, including flow.
    numerical = ROOT.TFile.Open(str(out / "numerical.root"), "READ")
    cache = {}
    csv_cells = 0
    for row in csv.DictReader((out / "source_bins.csv").open()):
        group = (row["channel"], row["coordinate"], row["coordinate_bin"])
        if group not in cache:
            cache[group] = numerical.Get("/".join([group[0], "source_distributions", group[1] + "_" + group[2]]))
        h = cache[group]
        b = int(row["response_bin"])
        assert float(row["content"]) == h.GetBinContent(b)
        assert float(row["error"]) == h.GetBinError(b)
        csv_cells += 1
    assert csv_cells == 570 * 42
    graph_points = 0
    for channel in dict.fromkeys(r["channel"] for r in rows):
        for coordinate, suffix in [("gen_pt", "pt"), ("reco_WTA_eta", "eta")]:
            good = [r for r in rows if r["channel"] == channel and r["coordinate"] == coordinate and r["status"] == "VALID"]
            for quantity in ["mu", "sigma"]:
                graph = numerical.Get(channel + "/" + channel + "_" + quantity + "_" + suffix)
                assert graph.GetN() == len(good)
                for i, row in enumerate(good):
                    assert graph.GetPointY(i) == float(row[quantity])
                    assert graph.GetErrorY(i) == float(row[quantity + "_error"])
                    graph_points += 1
    numerical.Close()
    pdfs = [out / (channel + "_after_L2Relative.pdf") for channel in dict.fromkeys(r["channel"] for r in rows)]
    for pdf in pdfs:
        subprocess.run(["pdftoppm", "-cropbox", "-png", "-scale-to", "2400", "-singlefile", str(pdf), str(pdf.with_suffix(""))], check=True)
    subprocess.run(["pdfunite", *map(str, pdfs), str(out / "all_channels.pdf")], check=True)
    captions = []
    for summary in source_summary:
        summary.pop("original_source_paths", None)  # Full paths remain in saved JSON.
    for channel in dict.fromkeys(r["channel"] for r in rows):
        centrality = {"OO_C0_30": "OO 0--30\\%", "OO_C30_50": "OO 30--50\\%",
                      "OO_C50_90": "OO 50--90\\%", "OO_C90_100": "OO 90--100\\%",
                      "OO_integrated_0_100": "OO integrated 0--100\\%", "pp_inclusive": "pp inclusive"}[channel]
        minimum = 10 if channel.startswith("pp") else 40
        generator = "PYTHIA" if channel.startswith("pp") else "PYTHIA+HIJING"
        captions.append("\\caption{Matched selected jet response after L2Relative for " + centrality +
            " in " + generator + " simulation at 5.36~TeV. The panels show Gaussian-fit $\\mu$ and $\\sigma$ of " +
            "$q=p_{\\mathrm{T}}^{\\mathrm{reco}}/p_{\\mathrm{T}}^{\\mathrm{gen}}$ versus generated jet $p_{\\mathrm{T}}$ and reconstructed WTA jet $\\eta$. " +
            "$R=0.4$ PF jets satisfy $|\\eta_{\\mathrm{reco}}|<1.6$ and calibrated reconstructed $p_{\\mathrm{T}}\\geq " +
            str(minimum) + "~\\mathrm{GeV}$. The eta projection retains its stored selected-population integration, with no additional generated-pT restriction. " +
            "Matching, trackMax/raw-pT, enabled Jet-ID, and event-veto requirements are inherited from the input. The stored matching selection also requires the reco and gen jet momenta to lie within a factor of two. " +
            "Weighted-bin chi-square Gaussian fits use $0.5<q<1.5$, as in the existing closure macro. Width is $\\sigma$, not $\\sigma/\\mu$. " +
            "Error bars are marginal fit-parameter errors, not full event-covariance or systematic uncertainties; horizontal bars show the native coordinate bins. " +
            "Only successful fits with accurate covariance are drawn; all input distributions and unsuccessful-bin diagnostics are exported. " +
            "The native source population includes jets outside the generated 50--500~GeV displayed slices. " +
            "The partial matched companion sample differs from the original jetQA sample. No before-L2Relative matched response is saved.}\\label{fig:l2-response-" +
            channel.lower().replace("_", "-") + "}\n")
    (out / "captions.tex").write_text("\n".join(captions))
    after = {str(p): digest(p) for p in protected}
    assert before == after, "Protected source changed during plotting"
    write_json(provenance / "protected_sources_after.json", after)
    report = {"status": "PASS", "physics_validation": False, "figures": len(pdfs),
              "source_distributions_unchanged": len(checks), "source_CSV_cells_checked": csv_cells,
              "graph_parameters_checked": graph_points, "protected_files_unchanged": len(before),
              "fit_statuses": dict(collections.Counter(r["status"] for r in rows)),
              "by_channel": {c: dict(collections.Counter(r["status"] for r in rows if r["channel"] == c))
                             for c in dict.fromkeys(r["channel"] for r in rows)},
              "before_L2Relative": "UNAVAILABLE"}
    write_json(out / "checks.json", report)
    write_json(provenance / "adapter_hashes.json", {p.name: digest(p) for p in HERE.iterdir() if p.is_file()})
    (out / "README.txt").write_text(
        "Saved matched jet response after L2Relative\n\n"
        "Six four-panel ROOT/JDrawer figures: four OO centralities, separately integrated OO, and pp. "
        "All original figures and numerical inputs are read-only. OO labels are owner-confirmed PYTHIA+HIJING at 5.36 TeV; pp keeps PYTHIA from its corresponding input presentation.\n\n"
        "These are Gaussian-fit diagnostics using the existing constructJetPtClosures.C 0.5--1.5 convention. "
        "Fits use stored weighted-histogram errors. No resolution correction or JES/JER scale factor is derived. "
        "Nonempty sparse bins are attempted without a minimum-Neff cut; failed/ill-conditioned fits are marked in fits.csv rather than replaced by zero. "
        "All 570 source histograms, including empty slices and all response tails/flow, are retained in numerical.root and source_bins.csv.\n\n"
        "Original jetQA inputs have MatchJets=0 and empty jetPtClosure; their calibration spectra cannot determine matched response. "
        "The separately identified matched companions supply corrected response only. "
        "All supplied OO campaign configurations have Run3JEC=1. raw.root denotes analyzer output, not uncorrected jets. "
        "Before-L2Relative matched response remains unavailable; no forest rerun or inferred raw response is made. "
        "The pp matched companion has a 10 GeV reco threshold, unlike the original 40 GeV pp jetQA; this difference is explicit on the plot.\n\n"
        "Run from the checkout with a fresh output path:\n"
        "bash plotting/JetL2Response/run.sh --out figures/jetQA/<fresh_run_tag>\n\n"
        "See provenance/ for source hashes, sample coverage, campaign audit, original-figure source trace and missing inputs. "
        "checks.json verifies plotting I/O, never physics closure.\n")
    print(json.dumps(report, indent=2))

if __name__ == "__main__":
    main()

