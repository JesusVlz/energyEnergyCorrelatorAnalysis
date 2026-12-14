#!/usr/bin/env python3
"""Render stored ROOT response graphs as blue curves; never repeat fits."""
import argparse
import csv
import hashlib
import json
import shlex
import shutil
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent

def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()

def dump(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", default="figures/jetQA/L2RelativeResponse_20261127_v1/numerical.root")
    parser.add_argument("--out", default="figures/jetQA/L2RelativeResponse_blueRows_v1")
    args = parser.parse_args()
    source = (REPO / args.source).resolve()
    out = (REPO / args.out).resolve()
    if out.exists():
        raise SystemExit("Refusing existing output directory: " + str(out))
    if not source.is_file():
        raise SystemExit("Saved fit-graph source is missing: " + str(source))
    if not out.is_relative_to((REPO / "figures/jetQA").resolve()):
        raise SystemExit("Use a fresh figures/jetQA subdirectory")
    # Preserve the entire prior run's direct files, plus its original adapters.
    protected = [p for p in source.parent.iterdir() if p.is_file()]
    protected += [HERE / p for p in ["plotJetL2Response.C", "run.py", "run.sh"]]
    before = {str(p): sha(p) for p in protected}
    out.mkdir()
    provenance = out / "provenance"
    provenance.mkdir()
    dump(provenance / "source_hashes_before.json", before)
    source_mask = source.parent / "fits.csv"
    if source_mask.is_file():
        shutil.copy2(source_mask, out / "source_fit_status.csv")
    command = ["root", "-l", "-b", "-q",
               str(HERE / "drawBlueResponseRows.C") + "(" + json.dumps(str(source)) + "," + json.dumps(str(out)) + ")"]
    (out / "command.txt").write_text(shlex.join(command) + "\n")
    with (out / "plotting.log").open("w") as log:
        subprocess.run(command, cwd=REPO, stdout=log, stderr=subprocess.STDOUT, check=True)
    if "NO_REFITS GRAPH_INVARIANCE_PASS 24" not in (out / "plotting.log").read_text():
        raise RuntimeError("ROOT graph export did not complete; inspect plotting.log")
    import ROOT
    ROOT.gROOT.SetBatch(True)
    old = ROOT.TFile.Open(str(source), "READ")
    new = ROOT.TFile.Open(str(out / "numerical.root"), "READ")
    rows = list(csv.DictReader((out / "graph_points.csv").open()))
    objects = {}
    for row in rows:
        key = row["source_object"]
        if key not in objects:
            a = old.Get(key)
            name = key.split("/")[-1]
            b = new.Get("source_graphs/" + name)
            c = new.Get("blue_graphs/" + name)
            assert a and b and c
            assert a.GetN() == b.GetN() == c.GetN()
            objects[key] = (a, b, c)
        a, b, c = objects[key]
        i = int(row["point"])
        for column, method in [
            ("x", "GetPointX"), ("y", "GetPointY"), ("x_error_low", "GetErrorXlow"),
            ("x_error_high", "GetErrorXhigh"), ("y_error_low", "GetErrorYlow"), ("y_error_high", "GetErrorYhigh")]:
            expected = float(row[column])
            assert all(getattr(g, method)(i) == expected for g in [a, b, c]), (key, i, column)
    assert len(objects) == 24 and len(rows) == 924
    old.Close()
    new.Close()
    specs = []
    for coordinate, axis in [("genPt", "generated jet transverse momentum"), ("recoEta", "reconstructed WTA jet pseudorapidity")]:
        specs.extend([
            ("OO_JES_mean_vs_" + coordinate + "_blue", "OO", "mu", axis),
            ("OO_JER_sigma_vs_" + coordinate + "_blue", "OO", "sigma", axis),
            ("pp_JES_JER_vs_" + coordinate + "_blue", "pp", "both", axis),
            ("OO_integrated_JES_JER_vs_" + coordinate + "_blue", "OO integrated", "both", axis),
        ])
    for stem, _, _, _ in specs:
        subprocess.run(["pdftoppm", "-cropbox", "-png", "-scale-to", "3200", "-singlefile",
                        str(out / (stem + ".pdf")), str(out / stem)], check=True)
    subprocess.run(["pdfunite", *[str(out / (s[0] + ".pdf")) for s in specs],
                    str(out / "all_blue_layouts.pdf")], check=True)
    captions = []
    with (out / "figure_map.tsv").open("w") as mapping:
        mapping.write("figure\tsystem\tquantity\tcoordinate\toriginal_fit_source\tstage\n")
        for stem, system, quantity, axis in specs:
            mapping.write("\t".join([stem + ".pdf", system, quantity, axis, str(source), "after_L2Relative"]) + "\n")
            if system == "OO":
                sample = "OO centrality intervals 90--100\\%, 50--90\\%, 30--50\\%, and 0--30\\%, from left to right"
            elif system == "OO integrated":
                sample = "the separately produced integrated OO 0--100\\% sample"
            else:
                sample = "the inclusive pp sample"
            observable = {
                "mu": "Gaussian response mean $\\mu$",
                "sigma": "Gaussian response width $\\sigma$",
                "both": "Gaussian response mean $\\mu$ (left) and width $\\sigma$ (right)"
            }[quantity]
            generator = "PYTHIA" if system == "pp" else "PYTHIA+HIJING"
            threshold = 10 if system == "pp" else 40
            captions.append(
                "\\begin{figure}[htbp]\n\\centering\n\\includegraphics[width=\\textwidth]{"
                + stem + ".pdf}\n\\caption{" + observable + " of "
                "$q=p_{\\mathrm{T}}^{\\mathrm{reco}}/p_{\\mathrm{T}}^{\\mathrm{gen}}$ versus " + axis
                + " after L2Relative, for " + sample + " in " + generator + " simulation at 5.36~TeV. "
                "The selected matched $R=0.4$ PF jets use the WTA axis, "
                "$|\\eta_{\\mathrm{reco}}|<1.6$, and calibrated reconstructed "
                "$p_{\\mathrm{T}}\\geq " + str(threshold) + "~\\mathrm{GeV}$. "
                "The source quality, matching, trackMax/raw-pT, enabled Jet-ID, event-veto and factor-two reco/gen momentum requirements are retained. "
                "The momentum slices use the native 50--500~GeV generator-pT bins; eta slices retain the stored selected-population integration without an added generator-pT restriction. "
                "All points and errors reuse the saved Gaussian fits over $0.5<q<1.5$; no new fits are performed. "
                "Vertical bars are marginal fit-parameter uncertainties, and horizontal bars show the native coordinate bins. "
                "The width is $\\sigma$, not $\\sigma/\\mu$. Straight blue segments join adjacent valid bins only. "
                "Within each OO row, common axes include all values and error extents, including the sparse 90--100\\% control. "
                "These are partial matched companion samples, with separate provenance from the original jetQA samples; the pp threshold differs from the original 40~GeV pp jetQA. "
                "No before-L2Relative matched response is available.}\\label{fig:" + stem.lower().replace("_", "-")
                + "}\n\\end{figure}\n")
    (out / "captions.tex").write_text("\n".join(captions))
    (out / "README.txt").write_text(
        "Blue ROOT/JDrawer response layouts from existing fits\n\n"
        "Eight sheets: OO four-centrality mean and width rows versus gen pT and reco WTA eta, "
        "pp mean/width pairs for both coordinates, and separately integrated OO pairs. "
        "The actual OO centralities are 90-100,50-90,30-50,0-30% in peripheral-to-central order. "
        "No centrality remapping is made to imitate the supplied reference image.\n\n"
        "Blue #0072B2 straight line segments connect adjacent valid bins. Stored values, bin extents, "
        "point order, fit-validity support and uncertainties are unchanged. Within each OO row, "
        "all panels share the same full axes including every error extent. Mean is Gaussian mu and width is sigma, not sigma/mu. "
        "All selections, input coverage and absent raw-stage information are inherited from the source run.\n\n"
        "Reproduce from the checkout with a fresh directory:\n"
        "bash validation/run3Workflow/offline_runtime.sh python3 plotting/JetL2Response/blue_rows.py "
        "--out figures/jetQA/<fresh_run_tag>\n\n"
        "No fits, response construction, forest processing, corrections, unfolding or jobs were run. "
        "graph_points.csv and numerical.root retain 24 graphs/924 points with symmetric or asymmetric errors intact. "
        "Source histograms and fit diagnostics remain in the original read-only run. "
        "source_fit_status.csv copies its full validity/status table. "
        "PDFs are drawn in ROOT; PNGs are vector-PDF rasterizations. Invariance checks are plotting I/O checks, not physics validation.\n")
    after = {str(p): sha(p) for p in protected}
    assert before == after, "A protected source changed"
    dump(provenance / "source_hashes_after.json", after)
    dump(provenance / "adapter_hashes.json", {p.name: sha(p) for p in [HERE / "drawBlueResponseRows.C", HERE / "blue_rows.py"]})
    report = {"status": "PASS", "new_fits": 0, "physics_validation": False, "figures": len(specs),
              "source_graphs": len(objects), "points_with_unchanged_values_and_errors": len(rows),
              "protected_files_unchanged": len(before), "curve_color": "#0072B2", "stage": "after_L2Relative",
              "OO_centrality_order": ["90-100", "50-90", "30-50", "0-30"],
              "before_L2Relative": "UNAVAILABLE"}
    dump(out / "checks.json", report)
    print(json.dumps(report, indent=2))

if __name__ == "__main__":
    main()

