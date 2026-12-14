#!/usr/bin/env python3
"""Jussi's pp matched-response presentation, two panels in one PDF, no PNG."""
import argparse,csv,hashlib,json,re,shlex,shutil,subprocess,tempfile
from pathlib import Path
REPO=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
FITS=REPO/"figures/jetQA/L2RelativeResponse_20261127_v1/numerical.root"
RAW=REPO/"projected/ppMC/partial/ppRef_MC_inclusive_jetResponse_matchedJets/merged/ppRef_MC_inclusive_jetResponse_matchedJets__raw.root"
PROJECTED=REPO/"projected/ppMC/partial/ppRef_MC_inclusive_jetResponse_matchedJets/projections/raw/qa_processed.root"
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):h.update(block)
    return h.hexdigest()
def dump(path,data):path.write_text(json.dumps(data,indent=2)+"\n")
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",default="figures/jetQA/pp_JussiStyle_response_v1")
    args=parser.parse_args();out=(REPO/args.out).resolve()
    if out.exists():raise SystemExit("Refusing existing output directory: "+str(out))
    if not out.is_relative_to((REPO/"figures/jetQA").resolve()):raise SystemExit("Use a fresh jetQA subdirectory")
    merge=RAW.with_suffix(".merge.json")
    projection=PROJECTED.parent/"projection.json"
    old_sources=FITS.parent/"provenance/matched_sources.json"
    protected=[FITS,RAW,PROJECTED,merge,projection,old_sources,HERE.parent/"archive/run2/constructJetPtClosures.C",HERE.parent/"JDrawer.h"]
    hashes={str(p):sha(p) for p in protected}
    receipt=json.loads(merge.read_text())
    assert receipt["artifact"]["sha256"]==hashes[str(RAW)]
    projected_receipt=json.loads(projection.read_text())
    assert projected_receipt["input_sha256"]==hashes[str(RAW)]
    assert any(p["sha256"]==hashes[str(PROJECTED)] for p in projected_receipt["products"])
    assert any(s["sha256"]==hashes[str(PROJECTED)] and s["projected"]==str(PROJECTED.relative_to(REPO))
               for s in json.loads(old_sources.read_text()))
    import ROOT
    ROOT.gROOT.SetBatch(True)
    f=ROOT.TFile.Open(str(RAW),"READ")
    def scalar(key):
        o=f.Get("JCard/"+key);assert o and o.GetNrows()==1
        return float(o.GetMatrixArray()[0])
    card={k:scalar(k) for k in ["DataType","McCorrelationType","MatchJets","MinJetPtCut","JetEtaCut","JetRadius","JetAxis","JetUncertainty","Run3JEC"]}
    assert card["DataType"]==12 and card["McCorrelationType"]==0 and card["MatchJets"]==1
    assert card["JetUncertainty"]==0 and card["Run3JEC"]==1
    assert abs(card["JetRadius"]-.4)<1e-6 and abs(card["JetEtaCut"]-1.6)<1e-6 and card["JetAxis"]==1
    jec=f.Get("run3JetQA/JECState");jec_state=jec.GetTitle() if jec else None
    f.Close()
    out.mkdir();dump(out/"source_hashes_before.json",hashes)
    work=Path(tempfile.mkdtemp(prefix="pp_jussi_pdf_"))
    command=["root","-l","-b","-q",str(HERE/"drawJussiPPResponse.C")+"("+",".join(json.dumps(str(p)) for p in [FITS,RAW,PROJECTED,out,work])+")"]
    (out/"command.txt").write_text(shlex.join(command)+"\n")
    with (out/"plotting.log").open("w") as log:
        subprocess.run(command,cwd=REPO,stdout=log,stderr=subprocess.STDOUT,check=True)
    assert "JUSSI_PP_PDF_ONLY_PASS" in (out/"plotting.log").read_text()
    # Compose vector pages directly, preserving both original panel geometries.
    tex=r"""\pdfoutput=1
\pdfhorigin=0pt
\pdfvorigin=0pt
\pdfximage width170mm page1 cropbox {mu.pdf}
\setbox0=\hbox{\pdfrefximage\pdflastximage}
\pdfximage width170mm page1 cropbox {sigma.pdf}
\setbox2=\hbox{\pdfrefximage\pdflastximage}
\setbox4=\hbox{\box0\box2}
\pdfpagewidth=\wd4
\pdfpageheight=\ht4
\advance\pdfpageheight by\dp4
\shipout\box4
\end
"""
    (work/"pp_response.tex").write_text(tex)
    with (out/"assembly.log").open("w") as log:
        subprocess.run(["pdftex","-interaction=nonstopmode","-halt-on-error","pp_response.tex"],
                       cwd=work,stdout=log,stderr=subprocess.STDOUT,check=True)
    final_info=subprocess.run(["pdfinfo",str(work/"pp_response.pdf")],text=True,capture_output=True,check=True).stdout
    assert re.search(r"Pages:\s+1\b",final_info),final_info
    final=out/"pp_JES_JER_JussiStyle.pdf";shutil.copy2(work/"pp_response.pdf",final)
    shutil.copy2(work/"pp_response.tex",out/"assembly.tex")
    rows=list(csv.DictReader((out/"fit_points.csv").open()))
    assert len(rows)==90 and sum(int(r["displayed"]) for r in rows)==76
    old=ROOT.TFile.Open(str(FITS),"READ");new=ROOT.TFile.Open(str(out/"numerical.root"),"READ")
    for row in rows:
        quantity=row["quantity"];i=int(row["bin"])-1
        g=old.Get("pp_inclusive/pp_inclusive_"+quantity+"_pt");h=new.Get(quantity+"_native_fit_summary")
        assert float(row["value"])==g.GetPointY(i)==h.GetBinContent(i+1)
        assert float(row["error"])==g.GetErrorY(i)==h.GetBinError(i+1)
        assert int(row["displayed"])==int(i>=7)
    old.Close();new.Close()
    after={str(p):sha(p) for p in protected};assert after==hashes
    dump(out/"source_hashes_after.json",after)
    dump(out/"selection_and_checks.json",{
        "status":"PASS","physics_validation":False,"new_fits":0,"PDF_pages":1,"PNG_files_created":0,
        "source_card":card,"JEC_state":jec_state,"requested_reco_pt_cut_GeV":40,
        "native_generator_axis_GeV":[50,500],"native_generator_bins":45,"native_generator_bin_width_GeV":10,
        "Jussi_minGenPt_index":7,"displayed_generator_range_GeV":[120,500],"displayed_fit_points_per_panel":38,
        "reco_below50_for_displayed_gen":{"sumw":0,"sumw2":0,"native_Sumw2":True},
        "cut_interpretation":"Source base reco cut is10 GeV. All weighted entries used in displayed gen120--500 bins have reco>=50 GeV; imposing reco>=40 GeV does not change any displayed fit input. No such statement is made for lower gen or inclusive eta.",
        "traceability":"Raw merge hash matches projection receipt; projected hash matches saved-fit provenance; all38 saved source distributions match projected contents/errors including flows.",
        "fit_values_and_errors_unchanged":90,"protected_files_unchanged":len(hashes),
        "style":{"reference":"constructJetPtClosures.C::drawClosureHistogram","color":"black","marker":"ROOT default1","mean_range":[.9,1.1],"sigma_range":[0,.34],"legend":[.51,.65,.93,.92],"legend_font":62,"legend_text_size":.04,"JDrawer":"unmodified defaults","extra_plot_text":"Pythia pp 5.36 TeV"},
        "scratch":str(work)})
    (out/"caption.tex").write_text(r"\caption{Gaussian mean $\mu$ (left) and width $\sigma$ (right) of the matched corrected reco-to-generator jet transverse-momentum ratio in Pythia pp simulation at 5.36~TeV after L2Relative. The Jussi presentation retains its native 10~GeV generator bins, 50--500~GeV axis and displayed fit range $120\leq p_{\mathrm{T}}^{\mathrm{gen}}<500$~GeV. Matched $R=0.4$ PF jets use the WTA axis and $|\eta_{\mathrm{reco}}|<1.6$. The requested reconstructed-jet cut $p_{\mathrm{T}}^{\mathrm{reco}}\geq40$~GeV is satisfied by every source entry in the displayed range: the saved matched sparse has exactly zero content and Sumw2 below 50~GeV reco there. Its base production threshold is 10~GeV; the range-specific cut equivalence is audited rather than changing that provenance. The saved weighted-bin Gaussian fits over $0.5< p_{\mathrm{T}}^{\mathrm{reco}}/p_{\mathrm{T}}^{\mathrm{gen}}<1.5$ and their marginal parameter errors are unchanged. The width is $\sigma$, not $\sigma/\mu$. No new fits, processing of forests, corrections, responses or unfolding were run.}\label{fig:pp-jes-jer-jussi-style}"+"\n")
    (out/"README.txt").write_text(
        "Jussi-style pp matched jet response, PDF only\n\n"
        "Reference macro: plotting/constructJetPtClosures.C, drawClosureHistogram(). "
        "Its black All jets curve, default markers/fonts,10GeV bins, axes, legend and unity line are retained. "
        "The only added plot label is Pythia pp 5.36 TeV. Mean and width appear side by side in pp_JES_JER_JussiStyle.pdf; no PNG is made.\n\n"
        "Jussi's minGenPt=7 selects native bins8--45: gen120--500GeV, while retaining the50--500frame. "
        "The native summary exports keep all45 measured bins; only the38Jussi bins are drawn, without zero placeholders below120. "
        "The40GeV reco cut is distinct from this gen-range restriction. The base source uses10GeV reco selection, "
        "but all weighted entries in the displayed gen bins have reco>=50GeV, as verified with stored Sumw2. "
        "Thus reco>=40 is redundant for every displayed point. This equivalence is not extended to lower-gen-pT or eta-integrated figures.\n\n"
        "Inputs are read-only and graph values/errors are reused unchanged. Both axes use the genuine matched reco/gen ratio; these are not divisions of unrelated spectra. "
        "All38 source distributions were compared against their exact projected-source revision. See selection_and_checks.json and source hashes.\n\n"
        "Reproduce from the checkout with a fresh output directory:\n"
        "bash validation/run3Workflow/offline_runtime.sh python3 plotting/JetL2Response/jussi_pp.py --out figures/jetQA/<fresh_run_tag>\n")
    dump(out/"adapter_hashes.json",{p.name:sha(p) for p in [HERE/"drawJussiPPResponse.C",HERE/"jussi_pp.py"]})
    assert not list(out.glob("*.png")) and len(list(out.glob("*.pdf")))==1
    print("PASS: one Jussi-style PDF,76 displayed matched-response points,40GeV reco cut verified,no refits,no PNG.")
    print("SCRATCH",work)
if __name__=="__main__":main()

