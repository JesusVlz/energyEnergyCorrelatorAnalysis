#!/usr/bin/env python3
"""Three OO Jussi-style response pairs in one PDF, gen-axis40--500, no PNG."""
import argparse,csv,hashlib,json,re,shlex,shutil,subprocess,tempfile
from pathlib import Path
REPO=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
FITS=REPO/"figures/jetQA/L2RelativeResponse_20261127_v1/numerical.root"
BASE=REPO/"projected/OOMC/partial/OO_MC_split_jetResponse_matchedJets"
RAW=BASE/"merged/OO_MC_split_jetResponse_matchedJets__raw.root"
PROJECTED=BASE/"projections/raw/response_processed.root"
CHANNELS=[("OO_C0_30",0,30),("OO_C30_50",30,50),("OO_C50_90",50,90)]
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):h.update(block)
    return h.hexdigest()
def dump(path,data):path.write_text(json.dumps(data,indent=2)+"\n")
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",default="figures/jetQA/OO_JussiStyle_response_v1")
    args=parser.parse_args();out=(REPO/args.out).resolve()
    if out.exists():raise SystemExit("Refusing existing output directory: "+str(out))
    if not out.is_relative_to((REPO/"figures/jetQA").resolve()):raise SystemExit("Use a fresh jetQA subdirectory")
    merge=RAW.with_suffix(".merge.json")
    provenance=FITS.parent/"provenance/matched_sources.json"
    protected=[FITS,RAW,PROJECTED,merge,provenance,HERE.parent/"archive/run2/constructJetPtClosures.C",HERE.parent/"JDrawer.h",
               HERE/"drawJussiPPResponse.C",HERE/"jussi_pp.py",
               REPO/"figures/jetQA/pp_JussiStyle_response_v1/pp_JES_JER_JussiStyle.pdf"]
    hashes={str(p):sha(p) for p in protected}
    receipt=json.loads(merge.read_text());assert receipt["artifact"]["sha256"]==hashes[str(RAW)]
    source=next(s for s in json.loads(provenance.read_text()) if s["projected"]==str(PROJECTED.relative_to(REPO)))
    assert source["sha256"]==hashes[str(PROJECTED)]
    import ROOT
    ROOT.gROOT.SetBatch(True)
    def read_card(path):
        f=ROOT.TFile.Open(str(path),"READ");assert f and not f.IsZombie()
        data={}
        for key in ["DataType","McCorrelationType","MatchJets","MinJetPtCut","MaxJetPtCut","JetEtaCut","JetRadius","JetAxis","JetUncertainty","CentralityBinEdges","Run3JEC"]:
            o=f.Get("JCard/"+key)
            if o:data[key]=[float(o.GetMatrixArray()[i]) for i in range(o.GetNrows())]
        state=f.Get("run3JetQA/JECState")
        if state:data["JECState"]=str(state.GetTitle())
        f.Close();return data
    raw_card=read_card(RAW);projected_card=read_card(PROJECTED)
    for card in [raw_card,projected_card]:
        assert card["DataType"]==[10.] and card["McCorrelationType"]==[0.] and card["MatchJets"]==[1.]
        assert card["MinJetPtCut"]==[40.] and card["JetUncertainty"]==[0.]
        assert card["JetAxis"]==[1.] and abs(card["JetRadius"][0]-.4)<1e-6 and abs(card["JetEtaCut"][0]-1.6)<1e-6
        assert card["CentralityBinEdges"]==[-1.,0.,30.,50.,90.,100.]
    assert raw_card["Run3JEC"]==[1.] and "OO L2Relative" in raw_card["JECState"]
    out.mkdir();dump(out/"source_hashes_before.json",hashes)
    work=Path(tempfile.mkdtemp(prefix="oo_jussi_pdf_"))
    command=["root","-l","-b","-q",str(HERE/"drawJussiOOResponse.C")+"("+",".join(json.dumps(str(p)) for p in [FITS,PROJECTED,out,work])+")"]
    (out/"command.txt").write_text(shlex.join(command)+"\n")
    with (out/"plotting.log").open("w") as log:
        subprocess.run(command,cwd=REPO,stdout=log,stderr=subprocess.STDOUT,check=True)
    assert "JUSSI_OO_PDF_ONLY_PASS" in (out/"plotting.log").read_text()
    tex="\\pdfoutput=1\n\\pdfhorigin=0pt\n\\pdfvorigin=0pt\n"
    for channel,low,high in CHANNELS:
        tex+=r"\pdfximage width170mm page1 cropbox {"+channel+r"_mu.pdf}"+"\n"
        tex+=r"\setbox0=\hbox{\pdfrefximage\pdflastximage}"+"\n"
        tex+=r"\pdfximage width170mm page1 cropbox {"+channel+r"_sigma.pdf}"+"\n"
        tex+=r"""
\setbox2=\hbox{\pdfrefximage\pdflastximage}
\setbox4=\hbox{\box0\box2}
\pdfpagewidth=\wd4
\pdfpageheight=\ht4
\advance\pdfpageheight by\dp4
\shipout\box4
"""
    tex+="\\end\n";(work/"OO_response.tex").write_text(tex)
    assembly=["pdftex","-interaction=nonstopmode","-halt-on-error","OO_response.tex"]
    with (out/"assembly.log").open("w") as log:
        subprocess.run(assembly,cwd=work,stdout=log,stderr=subprocess.STDOUT,check=True)
    with (out/"command.txt").open("a") as f:f.write("assembly cwd="+str(work)+"\n"+shlex.join(assembly)+"\n")
    final_info=subprocess.run(["pdfinfo",str(work/"OO_response.pdf")],text=True,capture_output=True,check=True).stdout
    assert re.search(r"Pages:\s+3\b",final_info),final_info
    shutil.copy2(work/"OO_response.pdf",out/"OO_JES_JER_JussiStyle.pdf")
    shutil.copy2(work/"OO_response.tex",out/"assembly.tex")
    rows=list(csv.DictReader((out/"fit_points.csv").open()));assert len(rows)==270
    old=ROOT.TFile.Open(str(FITS),"READ");new=ROOT.TFile.Open(str(out/"numerical.root"),"READ")
    for row in rows:
        c,q,i=row["channel"],row["quantity"],int(row["bin"])-1
        graph=old.Get(c+"/"+c+"_"+q+"_pt");h=new.Get(c+"/"+q+"_native_fit_summary")
        assert float(row["value"])==graph.GetPointY(i)==h.GetBinContent(i+1)
        assert float(row["error"])==graph.GetErrorY(i)==h.GetBinError(i+1)
        assert int(row["displayed"])==1
    old.Close();new.Close()
    after={str(p):sha(p) for p in protected};assert after==hashes
    dump(out/"source_hashes_after.json",after)
    report={"status":"PASS","physics_validation":False,"PDF_pages":3,"PNG_files_created":0,"new_fits":0,
            "centralities_percent":[[lo,hi] for _,lo,hi in CHANNELS],"reco_pt_cut_GeV":40,
            "displayed_gen_axis_GeV":[40,500],"native_gen_bin_edges_range_GeV":[50,500],
            "native_bin_width_GeV":10,"displayed_native_bins_per_panel":45,
            "missing_gen_interval_GeV":[40,50],"missing_interval_treatment":"Blank, no invented points or extrapolation",
            "fixed_axis_clipping":False,"fit_points_and_errors_unchanged":270,"source_distributions_compared":135,
            "protected_files_unchanged":len(hashes),"raw_card":raw_card,"projected_card":projected_card,
            "source_coverage":{"status":source["coverage"],"forests":source["input_forests"],"events":source["source_events"]},
            "display_label":"PYTHIA+HIJING OO 5.36 TeV","display_label_authority":"Owner-confirmed; original keys/metadata remain read-only",
            "style":{"reference":"constructJetPtClosures.C::drawClosureHistogram","color":"black","marker":1,
                     "mean_range":[.9,1.1],"sigma_range":[0,.34],"legend":[.51,.65,.93,.92],"legend_font":62,
                     "legend_text_size":.04,"JDrawer":"unmodified defaults","user_override":"Gen axis40--500 and all saved native bins"},
            "scratch":str(work)}
    dump(out/"selection_and_checks.json",report)
    with (out/"figure_map.tsv").open("w") as mapping:
        mapping.write("PDF_page\tchannel\tcentrality_percent\tleft\tright\tsource\n")
        for page,(channel,low,high) in enumerate(CHANNELS,1):
            mapping.write(f"{page}\t{channel}\t{low}-{high}\tGaussian_mu\tGaussian_sigma\t{FITS}\n")
    captions=[]
    for page,(channel,low,high) in enumerate(CHANNELS,1):
        captions.append("\\begin{figure}[htbp]\n\\centering\n\\includegraphics[page="+str(page)+",width=\\textwidth]{OO_JES_JER_JussiStyle.pdf}\n"+
            "\\caption{Gaussian response mean $\\mu$ (left) and width $\\sigma$ (right) of the matched corrected reconstructed-to-generated jet transverse-momentum ratio after L2Relative, for OO centrality "+
            str(low)+"--"+str(high)+"\\% in PYTHIA+HIJING simulation at $\\sqrt{s_{\\mathrm{NN}}}=5.36$~TeV. "+
            "Selected $R=0.4$ PF jets use the WTA axis, $|\\eta_{\\mathrm{reco}}|<1.6$, and calibrated reconstructed $p_{\\mathrm{T}}\\geq40$~GeV. "+
            "The displayed generator-pT axis spans 40--500~GeV. All 45 saved native 10~GeV bins from 50 to 500~GeV are shown; no native 40--50~GeV response slice is saved, so this interval remains blank. "+
            "The source quality, jet-ID, event-veto, and matching selections are retained. The saved Gaussian fits over $0.5<p_{\\mathrm{T}}^{\\mathrm{reco}}/p_{\\mathrm{T}}^{\\mathrm{gen}}<1.5$ and marginal fit-parameter errors are reused unchanged; no new fits or processing of forests were performed. "+
            "Width denotes $\\sigma$, not $\\sigma/\\mu$. This uses the saved partial matched companion sample and does not establish physics closure.}\\label{fig:oo-jussi-"+str(low)+"-"+str(high)+"}\n\\end{figure}\n")
    (out/"captions.tex").write_text("\n".join(captions))
    (out/"README.txt").write_text(
        "OO Jussi-style matched response, PDF only\n\n"
        "OO_JES_JER_JussiStyle.pdf has three pages: 0-30%, 30-50%, 50-90%; each page pairs Gaussian mean (left) and width (right). "
        "The matched reco/gen response source applies the 40 GeV reconstructed selection. "
        "The black All jets style, default markers, native 10 GeV bins, legend and mean 0.9--1.1 / sigma 0--0.34 axes follow constructJetPtClosures.C and the pp adapter. "
        "Owner-confirmed label: PYTHIA+HIJING OO 5.36 TeV, with original source keys and metadata preserved.\n\n"
        "User-requested Gen-pT axis: 40--500 GeV, with all 45 available native bins from 50 to 500 GeV shown. "
        "There is no saved native 40--50 GeV ratio slice; that interval is blank, never zero-filled, extrapolated or fabricated. "
        "The old 120 GeV display restriction is removed. Data and all error extents fit within the original Jussi y limits.\n\n"
        "No refitting, corrections, forest processing, response production, unfolding or jobs. "
        "135 saved source distributions match the chosen projected ROOT file, including flow contents/errors. "
        "270 fit points and errors are unchanged. Source hashes, selections, coverage and page mapping are recorded. "
        "Only one PDF is delivered; no PNG is produced. Numerical ROOT/CSV exports and captions accompany it. "
        "These checks establish plotting fidelity, not physics validation.\n\n"
        "Reproduce with a fresh output directory:\n"
        "bash validation/run3Workflow/offline_runtime.sh python3 plotting/JetL2Response/jussi_oo.py --out figures/jetQA/<fresh_run_tag>\n")
    dump(out/"adapter_hashes.json",{p.name:sha(p) for p in [HERE/"drawJussiOOResponse.C",HERE/"jussi_oo.py",HERE/"drawJussiPPResponse.C"]})
    assert len(list(out.glob("*.pdf")))==1 and not list(out.glob("*.png"))
    print("PASS: one 3-page PDF; OO 0-30, 30-50, 50-90%; axis 40--500 GeV; 270 unchanged fit points; no refits/no PNG.")
    print("SCRATCH",work)
if __name__=="__main__":main()

