#!/usr/bin/env python3
"""Strict 7F consumer: full corrected RecoReco MC signal versus GenGen signal.

No-argument mode audits the known inputs and writes no physics plots. Run through
validation/run3Workflow/offline_runtime.sh for ROOT. See 7F/README.md for schema.
"""
import argparse
import hashlib
import functools
import itertools
import json
import math
import pathlib
import re
import sys

import numpy as np

REPO = pathlib.Path(__file__).resolve().parents[1]
SYSTEMS = (("OO", 0, 30), ("OO", 30, 50), ("OO", 50, 90), ("pp", -1, 100))
JETS = ((40, 80), (80, 120), (120, 160))


def need(ok, why):
    if not ok:
        raise ValueError(why)


@functools.lru_cache(maxsize=512)
def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def audit(output, recovery_receipt=None, processing_evidence=None):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    source = REPO / "projected/DATA_decomposition_20261130"
    response = json.loads((source / "response_readiness.json").read_text())
    scans = json.loads((source / "unfolding_control/closure_scan_summary.json").read_text())
    paths = [pathlib.Path(x["path"]) for x in response["OO_full_MC_sources"]]
    paths += [REPO / f"projected/ppMC/exported_preliminary/{fold}/n{n}_processed.root"
              for fold in ("A", "B") for n in (1, 2)]
    paths += [REPO / f"projected/OOMC/complete/OO_MC_split_GenGen_allCones_fast/projections/raw/n{n}_processed.root" for n in (1, 2)]
    paths += [REPO / "projected/OOMC/partial/OO_Nominal_RecoReco/projections/reco/n1_processed.root",
              REPO / "projected/ppMC/partial/ppRef_MC_Nominal_RecoReco_preliminaryPairOn/projections/raw/n1_processed.root"]
    checked = []
    for path in paths:
        entry = {"path": str(path), "present": path.is_file()}
        if entry["present"]:
            f = ROOT.TFile.Open(str(path))
            need(f and not f.IsZombie(), f"Cannot read {path}")
            entry.update(bytes=path.stat().st_size, sha256=sha(path), card={})
            for name in ("DataType", "McCorrelationType", "DisableTrackPairEfficiencyCorrection", "BackgroundMethods", "MinJetPtUnfoldingReco", "MinJetPtUnfoldingTruth", "CentralityBinEdges", "WeightExponent"):
                obj = f.Get("JCard/" + name)
                entry["card"][name] = [float(obj.GetMatrixArray()[i]) for i in range(obj.GetNrows())] if obj else None
            directory = f.Get("energyEnergyCorrelator")
            entry["pairings"] = [key.GetName() for key in directory.GetListOfKeys()] if directory else []
            f.Close()
        checked.append(entry)
    status = {
        "section": "7F", "status": "NOT_EVALUATED_MISSING_FULL_CHAIN_MC_INPUTS",
        "reference": "AN2023_081_v13 Figures 211, 212 and 216; OO/pp closure is an extension",
        "scope": {"systems": [list(x) for x in SYSTEMS], "powers": [1, 2], "jet_bins": [list(x) for x in JETS], "directions": ["trainA_validateB", "trainB_validateA"], "baseline_track_threshold_GeV": 2, "additional_thresholds_to_check_GeV": [2.5, 3]},
        "products": [], "pdf_count": 0,
        "available_inclusive_unfolding_controls": len(scans["inputs"]),
        "inclusive_control_manifest": {"path": str(source / "unfolding_control/closure_scan_summary.json"), "sha256": sha(source / "unfolding_control/closure_scan_summary.json")},
        "audited_inputs": checked,
        "missing_constituents_for_each_reciprocal_direction": [
            "Independent validation A/B RecoReco inclusive EEC with nominal single-track/pair corrections and covariance under the supported guards; matched mixed/perpendicular backgrounds for OO or a separately specified pp subtraction comparison",
            "Corresponding same-validation-fold GenGen Pythia-Pythia signal for all three OO centralities and pp, with exposure/selection identity evidence",
            "Evaluated post-unfolding background factors and their MC application/closure record for the validation sample",
            "Full corrected-signal ROOT products after unfolding, background adjustment/subtraction and common-window normalization, with provenance and statistical covariance"
        ],
        "why_existing_products_do_not_satisfy_7F": [
            "Full-statistics reciprocal scans start from RecoGen generator tracks with pair correction disabled and BackgroundMethods=0. Their truth reference is inclusive, not the final extracted hard-process signal.",
            "The OO all-cone GenGen sample validates subtraction at generator level; it is unsplit and has no reconstructed-track correction/unfolding chain.",
            "The inspected OO RecoReco diagnostic has pair correction disabled, no background pairings, and 20/10 GeV guards rather than the response's 40/5 GeV guards.",
            "The inspected pp pair-on RecoReco diagnostic is unsplit and capped at160 GeV; nominal unsubtracted pp does not require background pairings."
        ],
        "producer": "plotting/produceANFullClosure.py", "renderer": "plotting/drawANFullClosure.C",
        "required_schema": "README.md#input-manifest",
        "next_command": "bash validation/run3Workflow/offline_runtime.sh python3 plotting/produceANFullClosure.py --manifest real-full-chain-inputs.json --output projected/AN_sections_20261201/7F/evaluated",
        "policy": "No placeholder physics curves, no unity factors for missing inputs, no promotion of inclusive unfolding or generator-background controls to full-analysis closure."
    }
    # An owner-supplied source review can locate raw constituents without yet
    # providing a merged, corrected signal. Keep those two readiness states apart.
    review_path = REPO / "projected/AN_sections_20261201/source_review/mc_inputs.json"
    if review_path.is_file():
        review = json.loads(review_path.read_text())
        if review.get("status") == "OO_RAW_INPUTS_AVAILABLE_PROCESSING_REQUIRED":
            status["status"] = "OO_RAW_INPUTS_AVAILABLE_PROCESSING_REQUIRED"
            status["previous_export_limitations"] = status.pop("why_existing_products_do_not_satisfy_7F")
            status["new_source_review"] = {"path": str(review_path), "sha256": sha(review_path),
                "summary": review["summary"], "campaigns": review["input_campaigns"],
                "merge_status": review["merge_status"], "pair_independence": review["pair_independence"],
                "mapping_to_7F": review["mapping_to_7F"]}
            status["raw_OO_constituents_located"] = True
            status["full_corrected_MC_signals_available"] = False
            status["pp_full_chain_inputs_located"] = False
            status["missing_constituents_for_each_reciprocal_direction"] = [
                "Merge and project the receipt-bound OO RecoReco/GenGen raw A/B samples; previous full merge exceeded its memory request and was removed",
                "Unfold with the opposite-fold response, evaluate and validate the post-unfolding background adjustment, then extract the corrected MC signal",
                "Provide the corresponding full-chain pp A/B products before forming OO/pp closure",
                "Retain A's pair-map training overlap, B's independent holdout role, donor sharing and unavailable signal-specific joint covariance in the assessment"
            ]
    pp_review_path = REPO / "projected/AN_sections_20261201/source_review/pp_mc_inputs.json"
    if pp_review_path.is_file():
        pp_review = json.loads(pp_review_path.read_text())
        status["pp_source_review"] = {"path": str(pp_review_path), "sha256": sha(pp_review_path),
            "status": pp_review["status"], "campaign": pp_review["supplied_campaign"],
            "source_files": pp_review["production"]["source_files"],
            "source_events": pp_review["production"]["source_events"],
            "findings": pp_review["native_sample_findings"]}
        status["raw_pp_controls_located"] = True
        status["pp_full_chain_inputs_located"] = False
    submission_path = recovery_receipt or REPO / "output/AN_nominal_merge_20261130_v1/submission_receipt.json"
    if submission_path.is_file():
        submission = json.loads(submission_path.read_text())
        status["OO_merge_recovery_submission"] = {"path": str(submission_path), "sha256": sha(submission_path),
            "cluster_id": submission["cluster_id"], "job_count": submission["job_count"],
            "submission_status": submission["status"],
            "scope": "Nominal raw input reduction; its current receipt status does not qualify full-analysis closure"}
    pp_plan_path = REPO / "projected/AN_sections_20261201/source_review/pp_production_plan_20261201.json"
    if pp_plan_path.is_file():
        pp_plan = json.loads(pp_plan_path.read_text())
        status["pp_nominal_production_plan"] = {"path": str(pp_plan_path), "sha256": sha(pp_plan_path),
            "status": pp_plan.get("status"), "nominal_pp_prescription": "unsubtracted",
            "qualification": "Existing response/reference subsets and a concrete reconstructed-track plan do not provide completed matched pp closure"}
    pp_qualification_path = REPO / "projected/AN_sections_20261201/source_review/pp_full_source_smoke_20261201_v2/submission_receipt.json"
    if pp_qualification_path.is_file():
        pp_job = json.loads(pp_qualification_path.read_text())
        status["pp_single_source_qualification"] = {"path": str(pp_qualification_path), "sha256": sha(pp_qualification_path),
            "cluster_id": pp_job["cluster_id"], "submission_status": pp_job["status"],
            "scope": pp_job["scope"], "full_chain_closure_qualified": False,
            "qualification": "One complete source is a resource/software control; matched multi-source pp closure remains pending"}
    if processing_evidence:
        evidence = json.loads(processing_evidence.read_text())
        need(evidence.get("schema_version") == 1 and evidence.get("final_measurement_qualified") is False,
             "Processing evidence must remain explicitly nonfinal")
        need(evidence.get("scope") == "FULL_STATISTICS_OO_PROCESSING_CONDITIONAL_BACKGROUND_ASSESSMENT",
             "Unsupported processing evidence scope")
        entries = evidence.get("reports", [])
        expected_status = {"collect": None, "project": "COMPLETE_NATIVE_MC_PROJECTION_CORRECTIONS_PENDING",
            "derive_MC_K": "CONDITIONAL_MC_DERIVED_ADJUSTMENT_FACTORS",
            "assess_data-transfer": "CONDITIONAL_MC_TEST_OF_TRANSFERRED_DATA_K",
            "assess_mc-derived": "CONDITIONAL_MC_TEST_OF_MC_DERIVED_K",
            **{"unfold_T" + t: "COMPLETE_RECEIPT_BOUND_INCLUSIVE_MC_UNFOLDING" for t in ("2", "2.5", "3")}}
        need(len(entries) == len(expected_status) and {e["role"] for e in entries} == set(expected_status),
             "Require all full-statistics source, projection, threshold and conditional-assessment reports")
        bound = []
        for entry in entries:
            path = pathlib.Path(entry["path"])
            need(path.is_file() and sha(path) == entry["sha256"], "Processing report hash differs: " + str(path))
            doc = json.loads(path.read_text())
            need(doc.get("status") == entry["status"] == expected_status[entry["role"]], "Processing report status differs: " + str(path))
            need(doc.get("scope") in ("FULL_STATISTICS_RAW_MC", "FULL_STATISTICS_INCLUSIVE_UNFOLDING_ONLY"),
                 "Partial processing report cannot establish full-statistics assessment")
            need(doc.get("full_statistics", True) is True, "Partial report cannot establish full-statistics assessment")
            bound.append(entry)
        status["conditional_OO_processing"] = {"path": str(processing_evidence), "sha256": sha(processing_evidence),
            "reports": bound, "scope": evidence["scope"], "final_measurement_qualified": False,
            "assessment": evidence.get("assessment"),
            "limitations": evidence.get("limitations", [])}
        status["status"] = "OO_CONDITIONAL_MC_ASSESSMENT_AVAILABLE_FULL_CLOSURE_PENDING"
        status["review_status_label"] = "Partial: full-statistics OO conditional MC assessment"
        status["review_note"] = "Both OO A/B directions assessed; factor support, pp matching and final signal covariance still limit full closure."
        status["missing_constituents_for_each_reciprocal_direction"] = evidence.get("remaining_for_full_7F", status["missing_constituents_for_each_reciprocal_direction"])
    covariance_path = REPO / "projected/AN_sections_20261201/source_review/covariance_threshold_review.json"
    if covariance_path.is_file():
        status["covariance_threshold_review"] = {"path": str(covariance_path), "sha256": sha(covariance_path),
            "policy": "Explicit threshold-resolved per-jet inclusive covariance in new processing; background/S0 joint covariance unavailable"}
    status["implementation_sha256"] = {name: sha(REPO / name) for name in ("plotting/produceANFullClosure.py", "plotting/drawANFullClosure.C")}
    if (output / "software_checks.json").is_file():
        status["software_validation"] = {"status": "PASS_SOFTWARE_ONLY", "path": "software_checks.json", "sha256": sha(output / "software_checks.json"), "physics_inputs_evaluated": False}
    dump(output / "status.json", status)
    print(json.dumps({"status": status["status"], "audit": str(output / "status.json"), "pdf_count": 0}))


def card(f, name):
    x = f.Get("JCard/" + name)
    need(bool(x), f"Missing JCard/{name}: {f.GetName()}")
    return [float(x.GetMatrixArray()[i]) for i in range(x.GetNrows())]


def matrix(obj, n):
    need(bool(obj), "Missing covariance object")
    if obj.InheritsFrom("TH2"):
        need(obj.GetNbinsX() == n and obj.GetNbinsY() == n, "Covariance shape mismatch")
        return np.array([[obj.GetBinContent(i + 1, j + 1) for j in range(n)] for i in range(n)])
    need(obj.GetNrows() == n and obj.GetNcols() == n, "Covariance shape mismatch")
    return np.array([[obj(i, j) for j in range(n)] for i in range(n)])


def validate_covariance(covariance, label):
    need(covariance.ndim == 2 and covariance.shape[0] == covariance.shape[1], f"{label}: nonsquare covariance")
    need(np.isfinite(covariance).all(), f"{label}: nonfinite covariance")
    scale = float(np.max(np.abs(covariance)))
    if scale == 0:
        return
    tolerance = scale * 1e-9
    need(np.max(np.abs(covariance - covariance.T)) <= tolerance, f"{label}: asymmetric covariance")
    eigenvalues = np.linalg.eigvalsh((covariance + covariance.T) * .5)
    need(eigenvalues[0] >= -tolerance, f"{label}: covariance is not positive semidefinite ({eigenvalues[0]:.6g}, scale {scale:.6g})")


def normalize_density(values, covariance, weights):
    area = float(weights @ values)
    need(area > 0, "Nonpositive signal area")
    jacobian = np.eye(len(values)) / area - np.outer(values, weights) / area**2
    cov = jacobian @ covariance @ jacobian.T
    validate_covariance(cov, "Normalized signal")
    return values / area, cov, jacobian, area


def divide_with_covariance(numerator, denominator, numerator_cov, denominator_cov, cross=None):
    validate_covariance(numerator_cov, "Ratio numerator")
    validate_covariance(denominator_cov, "Ratio denominator")
    if cross is None:
        cross = np.zeros_like(numerator_cov)
    validate_covariance(np.block([[numerator_cov, cross], [cross.T, denominator_cov]]), "Ratio input joint")
    supported = denominator > 0
    jn = np.diag(np.divide(1., denominator, out=np.zeros_like(denominator), where=supported))
    jd = np.diag(np.divide(-numerator, denominator**2, out=np.zeros_like(denominator), where=supported))
    values = np.divide(numerator, denominator, out=np.zeros_like(denominator), where=supported)
    covariance = jn @ numerator_cov @ jn.T + jd @ denominator_cov @ jd.T + jn @ cross @ jd.T + jd @ cross.T @ jn.T
    validate_covariance(covariance, "Ratio output")
    return values, covariance, jn, jd


def self_test(output):
    # Independent finite differences test the implemented normalization/ratio
    # Jacobians, including shared corrected/truth and shared pp covariance.
    rng = np.random.default_rng(73641)
    v = np.array([2., 3., 5., 4., 2.2, 2.8, 5.1, 3.9])
    weights = np.array([.01, .02, .05, .1])
    a = rng.normal(size=(8, 8))
    joint = a @ a.T * 1e-6
    validate_covariance(joint, "Test input")
    c, cc, jc, _ = normalize_density(v[:4], joint[:4, :4], weights)
    t, ct, jt, _ = normalize_density(v[4:], joint[4:, 4:], weights)
    cross = jc @ joint[:4, 4:] @ jt.T
    ratio, covariance, _, _ = divide_with_covariance(c, t, cc, ct, cross)
    def function(x):
        return (x[:4] / (weights @ x[:4])) / (x[4:] / (weights @ x[4:]))
    numerical = np.empty((4, 8))
    for j in range(8):
        step = 1e-5 * v[j]
        up, down = v.copy(), v.copy()
        up[j] += step
        down[j] -= step
        numerical[:, j] = (function(up) - function(down)) / (2 * step)
    expected = numerical @ joint @ numerical.T
    need(np.allclose(covariance, expected, rtol=3e-8, atol=np.max(np.abs(expected))*1e-10), "Finite-difference normalized ratio covariance mismatch")
    other = ratio * np.array([1.03, .97, 1.01, .99])
    other_cov = covariance * .7
    double, double_cov, ja, jp = divide_with_covariance(other, ratio, other_cov, covariance)
    need(np.allclose(double, other / ratio), "OO/pp double-closure central values differ")
    q = np.concatenate((other, ratio))
    numerical_double = np.empty((4, 8))
    for j in range(8):
        step = 1e-5 * q[j]
        up, down = q.copy(), q.copy()
        up[j] += step
        down[j] -= step
        numerical_double[:, j] = (up[:4]/up[4:] - down[:4]/down[4:])/(2*step)
    expected_double = numerical_double @ np.block([[other_cov, np.zeros((4, 4))], [np.zeros((4, 4)), covariance]]) @ numerical_double.T
    need(np.allclose(double_cov, expected_double, rtol=3e-8, atol=np.max(np.abs(expected_double))*1e-10), "Finite-difference OO/pp double-closure covariance mismatch")
    shared = jp @ covariance @ jp.T
    joint_centralities = np.block([[double_cov, shared], [shared.T, double_cov]])
    validate_covariance(joint_centralities, "Shared-pp centrality covariance")
    rejected = 0
    for bad in (np.array([[1., 2.], [2., 1.]])*1e-20, np.array([[1., .2], [.1, 1.]])*1e-20):
        try:
            validate_covariance(bad, "Deliberately invalid tiny covariance")
        except ValueError:
            rejected += 1
    need(rejected == 2, "Covariance PSD/symmetry checks are not scale aware")
    try:
        divide_with_covariance(c, t, cc, ct, np.eye(4)*100)
    except ValueError:
        rejected += 1
    need(rejected == 3, "Invalid corrected/truth joint covariance was accepted")
    report = {"status": "PASS_SOFTWARE_ONLY", "physics_inputs_evaluated": False, "checks": ["Normalization and corrected/truth covariance versus independent finite-difference Jacobian", "OO/pp double-closure central values and covariance", "Common-pp covariance yields a positive-semidefinite centrality joint matrix", "Tiny indefinite/asymmetric covariance rejected at its actual numerical scale", "Inconsistent corrected/truth joint covariance rejected"], "physics_pdf_count": 0}
    dump(output / "software_checks.json", report)
    print(json.dumps(report))


def load_hist(ROOT, spec, record, truth, window):
    path = pathlib.Path(spec["file"]).resolve()
    f = ROOT.TFile.Open(str(path))
    need(f and not f.IsZombie(), f"Cannot open {path}")
    need(round(card(f, "DataType")[0]) == (10 if record["system"] == "OO" else 12), "Full closure inputs must be same-system MC")
    need(round(card(f, "McCorrelationType")[0]) == (3 if truth else 0), "Truth must be GenGen; corrected chain must start from RecoReco, never RecoGen")
    need(round(card(f, "WeightExponent")[0]) == record["power"], "Wrong exponent")
    need(abs(card(f, "JetRadius")[0] - .4) < 1e-6, "Full closure requires R=0.4")
    need(round(card(f, "JetAxis")[0]) == 1 and round(card(f, "JetType")[0]) == 1, "Native WTA jet selections differ")
    need(round(card(f, "Run3JetID")[0]) == 1 and round(card(f, "Run3JEC")[0]) == 1, "Jet-ID/JEC selections differ")
    edges = card(f, "CentralityBinEdges")
    need(any(abs(edges[i] - record["centrality"][0]) < 1e-6 and abs(edges[i+1] - record["centrality"][1]) < 1e-6 for i in range(len(edges)-1)), "Requested centrality interval unavailable")
    edges = card(f, "JetPtBinEdgesEEC")
    need(any(abs(edges[i] - record["jet"][0]) < 1e-6 and abs(edges[i+1] - record["jet"][1]) < 1e-6 for i in range(len(edges)-1)), "Requested jet interval unavailable")
    need(any(abs(x - record["track_threshold"]) < 1e-6 for x in card(f, "TrackPtBinEdgesEEC")[:-1]), "Requested track threshold unavailable")
    if truth and record["system"] == "OO":
        need(bool(re.search(r"S0$", spec["histogram"])), "OO truth must explicitly select the Pythia-Pythia S0 histogram")
    if not truth:
        need(abs(card(f, "MinJetPtUnfoldingReco")[0] - (40 if record["system"] == "OO" else 10)) < 1e-6 and abs(card(f, "MinJetPtUnfoldingTruth")[0] - 5) < 1e-6, "Corrected MC guards differ from the supported native response")
        need(round(card(f, "DisableTrackPairEfficiencyCorrection")[0]) == 0, "Full corrected chain requires the nominal pair correction")
        order = f.Get("ProcessingOrder")
        need(order and "unfold" in order.GetTitle().lower() and "background" in order.GetTitle().lower(), "Missing full correction and subtraction processing provenance")
        for field, value in (("NormalizationLow", window[0]), ("NormalizationHigh", window[1])):
            saved = f.Get(field)
            need(saved and abs(saved.GetVal() - value) < 1e-8, "Corrected/truth normalization window differs")
    hist = f.Get(spec["histogram"])
    need(hist and hist.InheritsFrom("TH1") and not hist.InheritsFrom("TH2"), "Missing one-dimensional signal histogram")
    n = hist.GetNbinsX()
    edges = np.array([hist.GetBinLowEdge(i + 1) for i in range(n)] + [hist.GetBinLowEdge(n + 1)])
    values = np.array([hist.GetBinContent(i + 1) for i in range(n)])
    covariance = matrix(f.Get(spec["covariance"]), n)
    need(np.isfinite(values).all() and np.isfinite(covariance).all(), "Nonfinite input")
    validate_covariance(covariance, "Native input")
    # The manifest explicitly states density units; no hidden bin-width conversion.
    need(spec["units"] == "density", "Signal and covariance must be angular density and density-squared")
    first, last = hist.FindBin(window[0]), hist.FindBin(window[1])
    width = np.diff(edges)
    weights = np.array([width[i] if first <= i + 1 <= last else 0. for i in range(n)])
    normalized, normalized_cov, jacobian, area = normalize_density(values, covariance, weights)
    result = {"values": normalized, "cov": normalized_cov, "jacobian": jacobian, "edges": edges, "area": float(area), "path": str(path), "sha256": sha(path), "spec": spec, "window_bins": [first, last]}
    f.Close()
    return result


def key(r):
    return (r["system"], *r["centrality"], r["power"], r["track_threshold"], *r["jet"], r["training_fold"], r["validation_fold"])


def evaluate(manifest, output):
    import ROOT
    from array import array
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    payload = json.loads(manifest.read_text())
    need(payload["schema_version"] == 1, "Unknown manifest schema")
    window = payload["normalization_window"]
    need(0 < window[0] < window[1] <= .4, "Invalid common angular window")
    thresholds = payload["track_thresholds"]
    need(thresholds and set(thresholds).issubset({2., 2.5, 3.}), "Unsupported track thresholds")
    expected = set((system, lo, hi, n, threshold, jl, jh, train, validate) for (system, lo, hi), n, threshold, (jl, jh), (train, validate) in itertools.product(SYSTEMS, (1, 2), thresholds, JETS, (("A", "B"), ("B", "A"))))
    records = payload["records"]
    need(len({key(r) for r in records}) == len(records), "Duplicate closure channels")
    need({key(r) for r in records} == expected, "Manifest must cover all four systems, both powers, all three jets, and both reciprocal directions for each requested threshold")
    root_path = output / "full_analysis_closure.root"
    need(not root_path.exists(), "Choose a fresh output artifact")
    data = {}
    evidence = {}
    for record in records:
        need(record["iteration"] in ((4, 5, 6) if record["system"] == "OO" else (5, 6, 7, 8)), "Iteration outside the current working study ranges")
        for field in ("fold_identity_evidence", "full_chain_evidence"):
            e = record[field]
            ep = pathlib.Path(e["file"]).resolve()
            need(ep.is_file() and len(e["description"].strip()) >= 20, "Missing reviewable fold/full-chain evidence")
            evidence[str(ep)] = sha(ep)
        c = load_hist(ROOT, record["corrected"], record, False, window)
        t = load_hist(ROOT, record["truth"], record, True, window)
        need(np.array_equal(c["edges"], t["edges"]), "Corrected/truth angular edges differ")
        need(c["window_bins"] == t["window_bins"], "Corrected/truth native window differs")
        ct = np.zeros_like(c["cov"])
        cross = record.get("corrected_truth_cross_covariance")
        if cross:
            f = ROOT.TFile.Open(cross["file"])
            need(f and not f.IsZombie(), "Missing joint covariance input")
            ct = c["jacobian"] @ matrix(f.Get(cross["object"]), len(c["values"])) @ t["jacobian"].T
            f.Close()
        active = np.arange(c["window_bins"][0] - 1, c["window_bins"][1])
        need((t["values"][active] > 0).all(), "Nonpositive particle-level signal in displayed window")
        ratio, covariance, _, _ = divide_with_covariance(c["values"], t["values"], c["cov"], t["cov"], ct)
        data[key(record)] = {"record": record, "corrected": c, "truth": t, "ratio": ratio, "cov": covariance, "cross_available": bool(cross)}
    # One iteration choice per response/threshold/power, across all reporting jets.
    counts = {}
    for r in records:
        group = (r["system"], *r["centrality"], r["power"], r["track_threshold"], r["training_fold"])
        counts.setdefault(group, set()).add(r["iteration"])
    need(all(len(v) == 1 for v in counts.values()), "Different iteration counts across jet bins of the same response")
    out = ROOT.TFile(str(root_path), "CREATE")
    need(not out.IsZombie(), "Cannot create output ROOT")
    metadata = {"status": "EVALUATED_MC_CONTROL", "source_manifest": str(manifest.resolve()), "manifest_sha256": sha(manifest), "normalization_window": window, "window_convention": "FindBin(low)..FindBin(high), inclusive native angular bins", "statistical_covariance": "Saved native covariance propagated through normalization and ratios. Corrected/truth cross covariance included only when supplied; otherwise independent marginal approximation. Systems independent; pp reference shared across OO centralities.", "iteration_status": "OO working5 with4/6 studies; pp5–8 candidates, no final nominal", "records": [], "evidence_sha256": evidence}
    def write_hist(directory, name, values, covariance, edges):
        directory.cd()
        h = ROOT.TH1D(name, "", len(values), array("d", edges))
        for i, y in enumerate(values):
            h.SetBinContent(i + 1, float(y))
            h.SetBinError(i + 1, math.sqrt(max(0., covariance[i, i])))
        h.Write()
        m = ROOT.TMatrixD(len(values), len(values))
        for i in range(len(values)):
            for j in range(len(values)): m[i][j] = float(covariance[i, j])
        m.Write(name + "Covariance")
    def directory(path):
        d = out
        for part in path.split("/"):
            d = d.GetDirectory(part) or d.mkdir(part)
        return d
    for k, item in data.items():
        r = item["record"]
        group = f'{r["system"]}_C{r["centrality"][0]:g}-{r["centrality"][1]:g}_n{r["power"]}/T{r["track_threshold"]:g}/train{r["training_fold"]}_validate{r["validation_fold"]}/J{r["jet"][0]:g}_{r["jet"][1]:g}'
        d = directory(group)
        for label in ("corrected", "truth"):
            x = item[label]
            write_hist(d, label, x["values"], x["cov"], x["edges"])
        write_hist(d, "closure", item["ratio"], item["cov"], item["corrected"]["edges"])
        d.cd(); ROOT.TNamed("Record", json.dumps(r)).Write()
        metadata["records"].append({"key": list(k), "iteration": r["iteration"], "directory": group, "cross_covariance_available": item["cross_available"], "corrected": {x: item["corrected"][x] for x in ("path", "sha256", "area", "window_bins")}, "truth": {x: item["truth"][x] for x in ("path", "sha256", "area", "window_bins")}})
    for n, threshold, (train, validate), (jl, jh) in itertools.product((1, 2), thresholds, (("A", "B"), ("B", "A")), JETS):
        pp = data[("pp", -1, 100, n, threshold, jl, jh, train, validate)]
        need((pp["ratio"][slice(pp["corrected"]["window_bins"][0]-1, pp["corrected"]["window_bins"][1])] > 0).all(), "Nonpositive pp closure in common window")
        shared = []
        for system, lo, hi in SYSTEMS[:-1]:
            oo = data[(system, lo, hi, n, threshold, jl, jh, train, validate)]
            need(np.array_equal(oo["corrected"]["edges"], pp["corrected"]["edges"]), "OO/pp angular layouts differ")
            double, cov, a, b = divide_with_covariance(oo["ratio"], pp["ratio"], oo["cov"], pp["cov"])
            d = directory(f'OOpp_C{lo:g}-{hi:g}_n{n}/T{threshold:g}/train{train}_validate{validate}/J{jl:g}_{jh:g}')
            write_hist(d, "doubleClosure", double, cov, oo["corrected"]["edges"])
            shared.append((b, cov))
        # Joint covariance retains the common pp reference across centralities.
        size = len(pp["ratio"])
        joint = ROOT.TMatrixD(3*size, 3*size)
        for a in range(3):
            for b in range(3):
                block = shared[a][1] if a == b else shared[a][0] @ pp["cov"] @ shared[b][0].T
                for i in range(size):
                    for j in range(size): joint[a*size+i][b*size+j] = float(block[i, j])
        validate_covariance(np.array([[joint(i, j) for j in range(3*size)] for i in range(3*size)]), "Shared-pp joint centrality covariance")
        d = directory(f'OOpp_shared_n{n}/T{threshold:g}/train{train}_validate{validate}/J{jl:g}_{jh:g}')
        d.cd(); joint.Write("centralityJointCovariance")
    out.cd(); ROOT.TParameter("double")("NormalizationLow", window[0]).Write(); ROOT.TParameter("double")("NormalizationHigh", window[1]).Write(); ROOT.TNamed("Metadata", json.dumps(metadata)).Write(); ROOT.TNamed("TrackThresholds", ",".join(f"{x:g}" for x in thresholds)).Write()
    out.Close()
    metadata["root"] = str(root_path)
    metadata["root_sha256"] = sha(root_path)
    dump(output / "status.json", metadata)
    print(json.dumps({"status": metadata["status"], "root": str(root_path), "records": len(records)}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="Run software-only covariance checks, never physics plots")
    parser.add_argument("--manifest", type=pathlib.Path, help="Real full-chain MC manifest; absent means audit only")
    parser.add_argument("--output", type=pathlib.Path, default=REPO / "projected/AN_sections_20261201/7F")
    parser.add_argument("--recovery-receipt", type=pathlib.Path, help="Explicit current merge-recovery receipt for the readiness audit")
    parser.add_argument("--processing-evidence", type=pathlib.Path, help="Hash-bound completed OO processing/conditional-assessment reports; never qualifies final closure")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.self_test: self_test(args.output)
    elif args.manifest: evaluate(args.manifest, args.output)
    else: audit(args.output,args.recovery_receipt,args.processing_evidence)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError) as error:
        print(f"FULL_CLOSURE_REJECTED: {error}", file=sys.stderr)
        sys.exit(2)
