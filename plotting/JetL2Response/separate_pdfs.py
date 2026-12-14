#!/usr/bin/env python3
"""Four separate vector PDFs: pp and three OO centralities, no PNG or refits."""
import argparse,csv,hashlib,json,re,shlex,shutil,subprocess,tempfile
from pathlib import Path
REPO=Path(__file__).resolve().parents[2]
HERE=Path(__file__).resolve().parent
PP=REPO/"figures/jetQA/pp_JussiStyle_response_v1"
OO=REPO/"figures/jetQA/OO_JussiStyle_response_v1"
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):h.update(block)
    return h.hexdigest()
def dump(path,obj):path.write_text(json.dumps(obj,indent=2)+"\n")
def run(cmd,**kw):return subprocess.run(cmd,check=True,**kw)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",default="figures/jetQA/JussiStyle_separate_v1")
    args=parser.parse_args();out=(REPO/args.out).resolve()
    if out.exists():raise SystemExit("Refusing existing output directory: "+str(out))
    if not out.is_relative_to((REPO/"figures/jetQA").resolve()):raise SystemExit("Use a fresh jetQA subdirectory")
    pp_checks=json.loads((PP/"selection_and_checks.json").read_text())
    oo_checks=json.loads((OO/"selection_and_checks.json").read_text())
    assert pp_checks["status"]==oo_checks["status"]=="PASS"
    assert pp_checks["displayed_generator_range_GeV"]==[120,500]
    assert pp_checks["reco_below50_for_displayed_gen"]=={"sumw":0,"sumw2":0,"native_Sumw2":True}
    assert oo_checks["displayed_gen_axis_GeV"]==[40,500]
    protected=[PP/"pp_JES_JER_JussiStyle.pdf",PP/"numerical.root",PP/"selection_and_checks.json",PP/"fit_points.csv",
               OO/"OO_JES_JER_JussiStyle.pdf",OO/"numerical.root",OO/"selection_and_checks.json",OO/"fit_points.csv",OO/"captions.tex",
               HERE/"drawJussiPPResponse.C",HERE/"drawJussiOOResponse.C",HERE.parent/"JDrawer.h",HERE.parent/"archive/run2/constructJetPtClosures.C"]
    before={str(p):sha(p) for p in protected}
    out.mkdir();work=Path(tempfile.mkdtemp(prefix="jussi_separate_"))
    dump(out/"source_hashes_before.json",before)
    for name,source in [("pp_selection",PP/"selection_and_checks.json"),("OO_selection",OO/"selection_and_checks.json")]:
        shutil.copy2(source,out/(name+".json"))
    commands=["driver from repository root: bash validation/run3Workflow/offline_runtime.sh python3 plotting/JetL2Response/separate_pdfs.py"]
    root=["root","-l","-b","-q",str(HERE/"drawJussiPPFrame40.C")+"("+",".join(json.dumps(str(p)) for p in [PP/"numerical.root",out,work])+")"]
    commands.append(shlex.join(root))
    with (out/"plotting.log").open("w") as log:run(root,cwd=REPO,stdout=log,stderr=subprocess.STDOUT)
    assert "PP_FRAME40_PASS" in (out/"plotting.log").read_text()
    tex=r"""\pdfoutput=1
\pdfhorigin=0pt
\pdfvorigin=0pt
\pdfximage width170mm page1 cropbox {pp_mu.pdf}
\setbox0=\hbox{\pdfrefximage\pdflastximage}
\pdfximage width170mm page1 cropbox {pp_sigma.pdf}
\setbox2=\hbox{\pdfrefximage\pdflastximage}
\setbox4=\hbox{\box0\box2}
\pdfpagewidth=\wd4
\pdfpageheight=\ht4
\advance\pdfpageheight by\dp4
\shipout\box4
\end
"""
    (work/"pp_pair.tex").write_text(tex)
    assembly=["pdftex","-interaction=nonstopmode","-halt-on-error","pp_pair.tex"]
    commands.append("assembly cwd="+str(work)+"\n"+shlex.join(assembly))
    with (out/"assembly.log").open("w") as log:run(assembly,cwd=work,stdout=log,stderr=subprocess.STDOUT)
    shutil.copy2(work/"pp_pair.pdf",out/"pp_JES_JER.pdf")
    shutil.copy2(work/"pp_pair.tex",out/"pp_assembly.tex")
    mapping=[{"PDF":"pp_JES_JER.pdf","system":"pp","centrality":None,"source":str(PP/"pp_JES_JER_JussiStyle.pdf"),"source_page":1,"change":"Only frame lower edge 50 -> 40 GeV; saved plotted points120--500 unchanged"}]
    for page,(lo,hi) in enumerate([(0,30),(30,50),(50,90)],1):
        name=f"OO_C{lo}_{hi}_JES_JER.pdf"
        split=["pdfseparate","-f",str(page),"-l",str(page),str(OO/"OO_JES_JER_JussiStyle.pdf"),str(work/"OO_page_%d.pdf")]
        commands.append(shlex.join(split));run(split)
        shutil.copy2(work/f"OO_page_{page}.pdf",out/name)
        original=run(["pdftotext","-f",str(page),"-l",str(page),"-layout",str(OO/"OO_JES_JER_JussiStyle.pdf"),"-"],capture_output=True,text=True).stdout
        extracted=run(["pdftotext","-layout",str(out/name),"-"],capture_output=True,text=True).stdout
        assert original==extracted
        mapping.append({"PDF":name,"system":"OO","centrality":[lo,hi],"source":str(OO/"OO_JES_JER_JussiStyle.pdf"),"source_page":page,"change":"Vector page extracted without redraw; text identical"})
    for item in mapping:
        info=run(["pdfinfo",str(out/item["PDF"])],capture_output=True,text=True).stdout
        assert re.search(r"Pages:\s+1\b",info),info
    # All native fit values remain available; displayed support is recorded separately.
    new_pp=list(csv.DictReader((out/"pp_fit_points.csv").open()))
    old_pp=list(csv.DictReader((PP/"fit_points.csv").open()))
    assert len(new_pp)==len(old_pp)==90
    for a,b in zip(new_pp,old_pp):
        for key in b:assert a[key]==b[key],(key,a,b)
    assert sum(int(row["displayed"]) for row in new_pp)==76
    shutil.copy2(OO/"fit_points.csv",out/"OO_fit_points.csv")
    shutil.copy2(OO/"numerical.root",out/"numerical_OO.root")
    assert sha(out/"numerical_OO.root")==before[str(OO/"numerical.root")]
    oo_captions=(OO/"captions.tex").read_text()
    for page,(lo,hi) in enumerate([(0,30),(30,50),(50,90)],1):
        oo_captions=oo_captions.replace(f"page={page},width=\\textwidth]{{OO_JES_JER_JussiStyle.pdf}}",f"width=\\textwidth]{{OO_C{lo}_{hi}_JES_JER.pdf}}")
    pp_caption=r"""\begin{figure}[htbp]
\centering
\includegraphics[width=\textwidth]{pp_JES_JER.pdf}
\caption{Saved Gaussian mean (left) and width (right) of matched corrected reconstructed-to-generated jet $p_{\mathrm{T}}$ after L2Relative, in Pythia pp simulation at $\sqrt{s}=5.36$~TeV, for $R=0.4$ PF jets with WTA axis and $|\eta_{\mathrm{reco}}|<1.6$. The axis is 40--500~GeV; the plotted points retain the existing 120--500~GeV support. The source base reconstructed threshold is 10~GeV, but its saved audit establishes zero content and native sum of squared weights below reconstructed 50~GeV within the plotted generator bins, so imposing reconstructed $p_{\mathrm{T}}\geq40$~GeV leaves these inputs unchanged. This is not asserted below generator 120~GeV; that region is blank. Native 10~GeV bins and existing fit errors are retained. The width is $\sigma$, not $\sigma/\mu$; no refit is performed.}\label{fig:pp-jussi-separate}
\end{figure}
"""
    (out/"captions.tex").write_text(pp_caption+"\n"+oo_captions)
    after={str(p):sha(p) for p in protected};assert before==after
    dump(out/"source_hashes_after.json",after);dump(out/"figure_map.json",mapping)
    dump(out/"selection_and_checks.json",{"status":"PASS","physics_validation":False,"PDF_files":4,"pages_per_PDF":1,"PNG_files_created":0,"new_fits":0,"displayed_axis_GeV":[40,500],"pp_displayed_points_GeV":[120,500],"OO_displayed_points_GeV":[50,500],"pp_points_errors_and_display_flags_unchanged":90,"OO_points_errors_unchanged":270,"OO_vector_pages_extracted_without_redraw":3,"protected_files_unchanged":len(before),"scratch":str(work)})
    dump(out/"adapter_hashes.json",{p.name:sha(p) for p in [HERE/"separate_pdfs.py",HERE/"drawJussiPPFrame40.C"]})
    (out/"command.txt").write_text("\n".join(commands)+"\n")
    (out/"README.txt").write_text("Four separate single-page JES/JER PDFs, each with mean left and width right.\n\npp_JES_JER.pdf: Pythia pp 5.36 TeV.\nOO_C0_30_JES_JER.pdf, OO_C30_50_JES_JER.pdf, OO_C50_90_JES_JER.pdf: PYTHIA+HIJING OO 5.36 TeV.\n\nAll frames span generator pT 40--500 GeV. OO pages are extracted unchanged from the previous three-page PDF; native points span 50--500 GeV. PP keeps its existing points from 120--500 GeV; only the frame lower edge changes from 50 to 40 GeV. The lower intervals remain blank; no new points or fits. The prior pp audit supports the requested reconstructed 40 GeV cut only in its displayed 120--500 GeV generator range.\n\nJussi colors, markers, native 10 GeV bins, y axes, legends and saved errors are retained. Source files are read-only and hash-unchanged. Numerical ROOT/CSV exports, selections, captions and source-page mapping accompany the figures. These are plotting-fidelity checks, not physics validation. No PNG. Existing output directories are refused.\n\nReproduce from the repository root with a fresh output directory:\nbash validation/run3Workflow/offline_runtime.sh python3 plotting/JetL2Response/separate_pdfs.py --out figures/jetQA/<fresh_run_tag>\n")
    assert len(list(out.glob("*.pdf")))==4 and not list(out.glob("*.png"))
    print("PASS: four separate single-page PDFs; no refits, unchanged values/errors, no PNG.")
    print("SCRATCH",work)
if __name__=="__main__":main()
