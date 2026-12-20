#!/usr/bin/env python3
"""Refresh figures/presentation_update/ multi-panel slide overview .pdf files
so that presentation_update/ ALSO strictly obeys all 6 new user guidelines:
  1. Integrated 0-100% is in SEPARATE overview PDFs using the same nominal withPileupFilter OO selection;
     centrality evolution overview PDFs (0-30%, 30-50%, 50-90%) EXCLUDE 0-100%.
  2. Stage 3 MC closure overview PDFs are per centrality class (0-30%, 30-50%, 50-90%, NOT integrated),
     with ONLY True bkg / Mixed cone / Perp cone (lower Est./True) and True signal / Extracted signal
     (lower Extr./True), and NO 'HiForest MixingLookupTable' label.
  3. Stage 4 Unfolding overview PDFs are per centrality class, with NO reco jets curve and tightly zoomed
     Ratio to truth axes so iteration differences are clearly visible.
  4. 'pp' everywhere (zero 'ppRef' in any plot label, header, or filename).
  5. CMS Internal thin non-bold style (LineWidth=1, font=42, horizontal bin bars, gray 'Syst. uncert.' swatch).
"""
from __future__ import annotations

from array import array
import json
import math
import os
from pathlib import Path
import sys

import numpy as np
import ROOT

PRES_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(PRES_DIR))
import cms_internal_style as cis  # noqa: E402
import render_ind_stages_3_4 as s34  # noqa: E402
import render_ind_stages_5_6 as s56  # noqa: E402

REPO = cis.resolve_repo_root()
PR7_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws")
UPD_DIR = REPO / "figures" / "presentation_update"
CACHE_DIR = REPO / "projected" / "final_signoff_eta1p6"
SCRATCH = CACHE_DIR
SIG_DIR = REPO / "projected" / "MC_responses_signal"
SIG_NC_DIR = REPO / "projected" / "MC_responses_signal_noCentSel"


def thin_style(obj, color: int, marker: int, msize: float = 0.78, lstyle: int = 1) -> None:
    obj.SetLineColor(color)
    obj.SetLineWidth(1)
    obj.SetLineStyle(lstyle)
    obj.SetMarkerColor(color)
    obj.SetMarkerStyle(marker)
    obj.SetMarkerSize(msize)


def make_cell_split(parent: ROOT.TVirtualPad, tag: str, logx: bool = True, logy_top: bool = True,
                    split: float = 0.33, left: float = 0.16, right: float = 0.04, top: float = 0.11, bottom: float = 0.29):
    parent.cd()
    pup = ROOT.TPad(f"u_{tag}", "", 0.0, split, 1.0, 1.0)
    pup.SetFillColor(0); pup.SetLeftMargin(left); pup.SetRightMargin(right)
    pup.SetTopMargin(top); pup.SetBottomMargin(0.002); pup.SetTicks(1, 1)
    pup.SetLogx(logx); pup.SetLogy(logy_top); pup.Draw()

    parent.cd()
    pdn = ROOT.TPad(f"d_{tag}", "", 0.0, 0.0, 1.0, split)
    pdn.SetFillColor(0); pdn.SetLeftMargin(left); pdn.SetRightMargin(right)
    pdn.SetTopMargin(0.002); pdn.SetBottomMargin(bottom); pdn.SetTicks(1, 1)
    pdn.SetLogx(logx); pdn.SetLogy(False); pdn.Draw()
    return pup, pdn


def render_stage1_2_overviews() -> int:
    count = 0
    # 01 & 02: Event weights (OO hiBin + vz; pp vz)
    fw = ROOT.TFile.Open("/eos/user/j/jvelazqu/HIN/eec-archive/figures/2026-11/OO_pp_MC_eventWeights_20261119/run3_mc_weights.root", "READ")
    c01 = ROOT.TCanvas("c_ov01", "", 1280, 660)
    c01.SetFillColor(0); c01.Divide(2, 1, 0.004, 0.004)
    keep = []
    for ip, (dp, rp, xt, (xlo, xhi), (ylo, yhi)) in enumerate([
        ("OO/centrality", "OO_hiBin_stored", "hiBin",      (0.0, 180.0),  (4e-4, 2e-1)),
        ("OO/vz",         "OO_vz_stored",    "v_{z} (cm)", (-15.0, 15.0), (2e-4, 1.5e-1)),
    ], 1):
        d = fw.GetDirectory(dp)
        hd = d.Get("data_normalized").Clone(f"ov01d_{ip}"); hd.SetDirectory(0)
        hb = d.Get("mc_before_normalized").Clone(f"ov01b_{ip}"); hb.SetDirectory(0)
        ha = d.Get("mc_stored_normalized").Clone(f"ov01a_{ip}"); ha.SetDirectory(0)
        if dp == "OO/centrality":
            def to_hibin(src: ROOT.TH1, nm: str) -> ROOT.TH1D:
                nb_h = src.GetNbinsX()
                out_h = ROOT.TH1D(nm, "", nb_h, 0.0, 180.0)
                out_h.SetDirectory(0)
                for b_i in range(1, nb_h + 1):
                    out_h.SetBinContent(b_i, src.GetBinContent(b_i))
                    out_h.SetBinError(b_i, src.GetBinError(b_i))
                return out_h
            hd = to_hibin(hd, f"ov01d_hb_{ip}")
            hb = to_hibin(hb, f"ov01b_hb_{ip}")
            ha = to_hibin(ha, f"ov01a_hb_{ip}")
        rb = d.Get(f"{rp}_ratio_before").Clone(f"ov01rb_{ip}")
        ra = d.Get(f"{rp}_ratio_after").Clone(f"ov01ra_{ip}")
        for h, c, m in [(hd, ROOT.kRed + 1, 20), (hb, ROOT.kAzure + 2, 24), (ha, ROOT.kGreen + 2, 22),
                        (rb, ROOT.kAzure + 2, 24), (ra, ROOT.kGreen + 2, 22)]:
            thin_style(h, c, m, 0.72)
        pup, pdn = make_cell_split(c01.cd(ip), f"ov01_{ip}", logx=False, logy_top=True)
        pup.cd()
        fu = ROOT.TH1D(f"fu01_{ip}", "", 100, xlo, xhi); cis.style_frame(fu, "", "Normalized distribution", is_split_top=True)
        fu.SetMinimum(ylo); fu.SetMaximum(yhi); fu.Draw("AXIS")
        hd.Draw("P E1 SAME"); hb.Draw("P E1 SAME"); ha.Draw("P E1 SAME")
        leg_coords = (0.26, 0.65, 0.91, 0.86) if dp == "OO/centrality" else (0.26, 0.08, 0.90, 0.30)
        leg = cis.make_legend(*leg_coords, tsize=0.042)
        leg.AddEntry(hd, "OO Data", "pl"); leg.AddEntry(hb, "PYTHIA+HIJING (before reweight)", "pl"); leg.AddEntry(ha, "PYTHIA+HIJING (after reweight)", "pl")
        leg.Draw()
        cis.draw_cms_header(pup, "OO (5.36 TeV)", is_split_top=True); pup.RedrawAxis()
        pdn.cd()
        fd = ROOT.TH1D(f"fd01_{ip}", "", 100, xlo, xhi); cis.style_frame(fd, xt, "MC / Data", is_split_bot=True)
        fd.SetMinimum(0.05); fd.SetMaximum(1.75); fd.Draw("AXIS")
        keep.extend(cis.draw_unity_and_grid(xlo, xhi, 0.05, 1.75))
        rb.Draw("P SAME"); ra.Draw("P SAME"); pdn.RedrawAxis()
        keep.extend([pup, pdn, fu, fd, hd, hb, ha, rb, ra, leg])
    cis.save_pdf(c01, UPD_DIR, "01_S1_MCWeights_OO_hiBin_and_vz.pdf"); count += 1
    fw.Close()

    # Copy single-panel pp vz & 0-100% jet-pT & L2Relative directly from individual PDFs where 1-panel == overview
    import shutil
    ind_dir = REPO / "figures" / "presentation_individual"
    shutil.copy2(ind_dir / "S1_03_MCWeights_pp_vz.pdf", UPD_DIR / "02_S1_MCWeights_pp_vz.pdf"); count += 1
    shutil.copy2(ind_dir / "S1_04_MCWeights_JetPt_OO_0to100.pdf", UPD_DIR / "03b_S1_MCWeights_JetPt_OO_0to100_Separate.pdf"); count += 1

    # 03a: Jet-pT Reweighting Centrality Evolution (0-30%, 30-50%, 50-90%) & pp (NO 0-100%!)
    edges = array("d", [20.0, 30.0, 40.0, 60.0, 80.0, 100.0, 140.0, 200.0, 300.0, 500.0])
    nb = len(edges) - 1
    def load_jpt(fp: Path, ctag: str, nm: str):
        f = ROOT.TFile.Open(str(fp), "READ")
        hr = f.Get(f"inclusiveJet/inclusiveJetPt_{ctag}").Rebin(nb, nm, edges); hr.SetDirectory(0); f.Close()
        hr.Scale(1.0, "width")
        ig = hr.Integral(hr.FindBin(30.1), hr.FindBin(299.9), "width")
        if ig > 0: hr.Scale(1.0 / ig)
        return hr

    c03 = ROOT.TCanvas("c_ov03a", "", 2100, 620); c03.SetFillColor(0); c03.Divide(4, 1, 0.003, 0.004); keep03 = []
    for ip, (stx, slx, pd, cd, pu, cu, pw, cw, mc_nm) in enumerate([
        ("OO (5.36 TeV)", "Cent: 0-30%",  REPO/"projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n1_projected.root", "C0", SIG_DIR/"OO_lowpt_wgen_pythiaPrior_n1.root", "C0", SIG_DIR/"OO_lowpt_wgen_dataMatched_n1.root", "C0", "PYTHIA+HIJING"),
        ("OO (5.36 TeV)", "Cent: 30-50%", REPO/"projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n1_projected.root", "C1", SIG_DIR/"OO_lowpt_wgen_pythiaPrior_n1.root", "C1", SIG_DIR/"OO_lowpt_wgen_dataMatched_n1.root", "C1", "PYTHIA+HIJING"),
        ("OO (5.36 TeV)", "Cent: 50-90%", REPO/"projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n1_projected.root", "C2", SIG_DIR/"OO_lowpt_wgen_pythiaPrior_n1.root", "C2", SIG_DIR/"OO_lowpt_wgen_dataMatched_n1.root", "C2", "PYTHIA+HIJING"),
        ("pp (5.36 TeV)", "Inclusive",    REPO/"projected/DATA/pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n1_projected.root", "C0", SIG_DIR/"pp_lowpt_wgen_pythiaPrior_n1.root", "C0", SIG_DIR/"pp_lowpt_wgen_dataMatched_n1.root", "C0", "PYTHIA8"),
    ], 1):
        hd = load_jpt(pd, cd, f"ov3d_{ip}"); hu = load_jpt(pu, cu, f"ov3u_{ip}"); hw = load_jpt(pw, cw, f"ov3w_{ip}")
        ru = hu.Clone(f"ov3ru_{ip}"); ru.Divide(hd); rw = hw.Clone(f"ov3rw_{ip}"); rw.Divide(hd)
        for h, c, m in [(hd, ROOT.kRed+1, 20), (hu, ROOT.kAzure+2, 24), (hw, ROOT.kGreen+2, 22), (ru, ROOT.kAzure+2, 24), (rw, ROOT.kGreen+2, 22)]:
            thin_style(h, c, m, 0.80)
        pup, pdn = make_cell_split(c03.cd(ip), f"ov03_{ip}", logx=False, logy_top=True)
        pup.cd()
        fu = ROOT.TH1D(f"fu03_{ip}", "", nb, edges); cis.style_frame(fu, "", "Normalized dN_{jet}/dp_{T,jet} (GeV^{-1})" if ip==1 else "", is_split_top=True)
        fu.SetMinimum(1e-8); fu.SetMaximum(0.8); fu.Draw("AXIS")
        hd.Draw("P E1 SAME"); hu.Draw("P E1 SAME"); hw.Draw("P E1 SAME")
        keep03.append(cis.draw_label(0.35, 0.81, f"{slx}, |#eta_{{jet}}| < 1.6", size=0.045))
        leg = cis.make_legend(0.34, 0.56, 0.93, 0.78, tsize=0.042)
        leg.AddEntry(hd, "Data", "pl"); leg.AddEntry(hu, f"{mc_nm} (before w_{{gen}})", "pl"); leg.AddEntry(hw, f"{mc_nm} (after w_{{gen}})", "pl")
        leg.Draw(); cis.draw_cms_header(pup, stx, is_split_top=True); pup.RedrawAxis()
        pdn.cd()
        fd = ROOT.TH1D(f"fd03_{ip}", "", nb, edges); cis.style_frame(fd, "p_{T,jet} (GeV)", "MC / Data" if ip==1 else "", is_split_bot=True)
        fd.SetMinimum(0.52); fd.SetMaximum(1.48); fd.Draw("AXIS")
        keep03.extend(cis.draw_unity_and_grid(20.0, 500.0, 0.52, 1.48))
        ru.Draw("P E1 SAME"); rw.Draw("P E1 SAME"); pdn.RedrawAxis()
        keep03.extend([pup, pdn, fu, fd, hd, hu, hw, ru, rw, leg])
    cis.save_pdf(c03, UPD_DIR, "03a_S1_MCWeights_JetPt_CentralityEvolution_and_pp.pdf"); count += 1

    # 04 & 05: Detector corrections (JES/JER per centrality + pp; separate L2Rel & 0-100%, 20..500 GeV)
    f_oo = ROOT.TFile.Open(str(SCRATCH / "jetQA_20to500_numerical_OO.root"), "READ")
    f_pp = ROOT.TFile.Open(str(SCRATCH / "jetQA_20to500_numerical_pp.root"), "READ")

    def draw_x20_ov_tick(pad: ROOT.TVirtualPad, frame: ROOT.TH1) -> ROOT.TLatex:
        pad.cd()
        lat = ROOT.TLatex()
        lat.SetNDC()
        lat.SetTextFont(42)
        lat.SetTextSize(frame.GetXaxis().GetLabelSize())
        lat.SetTextAlign(23)
        y_ndc = pad.GetBottomMargin() - frame.GetXaxis().GetLabelOffset() - 0.008
        lat.DrawLatex(pad.GetLeftMargin(), y_ndc, "20")
        return lat

    c04 = ROOT.TCanvas("c_ov04", "", 2100, 960); c04.SetFillColor(0); c04.Divide(4, 2, 0.004, 0.005); keep04 = []
    for ip, (d, stx, slx, col, mk) in enumerate([
        (f_oo.GetDirectory("OO_C0_30"),      "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-30%",  ROOT.kRed + 1,    20),
        (f_oo.GetDirectory("OO_C30_50"),     "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 30-50%", ROOT.kOrange + 7, 21),
        (f_oo.GetDirectory("OO_C50_90"),     "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 50-90%", ROOT.kGreen + 2,  22),
        (f_pp.GetDirectory("pp_inclusive"),  "pp Simulation (5.36 TeV)", "PYTHIA8, Inclusive",          ROOT.kAzure + 2,  20),
    ], 1):
        hmu = d.Get("mu_native_fit_summary").Clone(f"ov4m_{ip}"); hmu.SetDirectory(0); thin_style(hmu, col, mk, 0.70)
        hsg = d.Get("sigma_native_fit_summary").Clone(f"ov4s_{ip}"); hsg.SetDirectory(0); thin_style(hsg, col, mk, 0.70)
        for row_i, (hh, yt, (ylo, yhi), du) in enumerate([(hmu, "#mu(p_{T,jet}^{reco} / p_{T,jet}^{gen})", (0.90, 1.10), True),
                                                          (hsg, "#sigma(p_{T,jet}^{reco} / p_{T,jet}^{gen})", (0.0, 0.32), False)]):
            pad = c04.cd(row_i * 4 + ip)
            pad.SetFillColor(0); pad.SetLeftMargin(0.17); pad.SetRightMargin(0.04); pad.SetTopMargin(0.10); pad.SetBottomMargin(0.15); pad.SetTicks(1, 1)
            fr = ROOT.TH1D(f"fr04_{row_i}_{ip}", "", 100, 20.0, 500.0); cis.style_frame(fr, "p_{T,jet}^{gen} (GeV)", yt if ip==1 else "")
            fr.SetMinimum(ylo); fr.SetMaximum(yhi); fr.Draw("AXIS")
            keep04.extend(cis.draw_unity_and_grid(20.0, 500.0, ylo, yhi, draw_unity=du))
            hh.Draw("P E1 SAME")
            keep04.append(cis.draw_label(0.21, 0.83, slx, size=0.042))
            keep04.append(cis.draw_label(0.21, 0.76, "anti-k_{T} R = 0.4 PF jets, |#eta_{jet}| < 1.6", size=0.036))
            keep04.append(draw_x20_ov_tick(pad, fr))
            cis.draw_cms_header(pad, stx); pad.RedrawAxis()
            keep04.extend([fr, hh])
    cis.save_pdf(c04, UPD_DIR, "04_S1_DetectorCorr_JES_JER_PerCentrality_and_pp.pdf"); count += 1

    # 05a & 05b: Separate L2Rel JEC factor & 2-panel OO 0-100% (JES mu + JER sigma, 20..500 GeV)
    shutil.copy2(ind_dir / "S1_09_DetectorCorr_OO_L2Relative_JEC_Factor.pdf", UPD_DIR / "05a_S1_DetectorCorr_OO_L2Relative_JEC_Factor.pdf"); count += 1
    d100 = f_oo.GetDirectory("OO_integrated_0_100")
    hmu100 = d100.Get("mu_native_fit_summary").Clone("ov5b_mu"); hmu100.SetDirectory(0); thin_style(hmu100, ROOT.kRed + 1, 20, 0.72)
    hsg100 = d100.Get("sigma_native_fit_summary").Clone("ov5b_sg"); hsg100.SetDirectory(0); thin_style(hsg100, ROOT.kRed + 1, 20, 0.72)
    c05b = ROOT.TCanvas("c_ov05b", "", 1320, 620); c05b.SetFillColor(0); c05b.Divide(2, 1, 0.006, 0.006); keep05b = [hmu100, hsg100]
    for ip, (hh, yt, (ylo, yhi), du) in enumerate([
        (hmu100, "#mu(p_{T,jet}^{reco} / p_{T,jet}^{gen})", (0.90, 1.10), True),
        (hsg100, "#sigma(p_{T,jet}^{reco} / p_{T,jet}^{gen})", (0.0, 0.32), False),
    ], 1):
        pad = c05b.cd(ip)
        pad.SetFillColor(0); pad.SetLeftMargin(0.16); pad.SetRightMargin(0.05); pad.SetTopMargin(0.09); pad.SetBottomMargin(0.14); pad.SetTicks(1, 1)
        fr = ROOT.TH1D(f"fr05b_{ip}", "", 100, 20.0, 500.0); cis.style_frame(fr, "p_{T,jet}^{gen} (GeV)", yt)
        fr.SetMinimum(ylo); fr.SetMaximum(yhi); fr.Draw("AXIS")
        keep05b.extend(cis.draw_unity_and_grid(20.0, 500.0, ylo, yhi, draw_unity=du))
        hh.Draw("P E1 SAME")
        keep05b.append(cis.draw_label(0.22, 0.84, "PYTHIA+HIJING, Cent: 0-100%", size=0.037))
        keep05b.append(cis.draw_label(0.22, 0.78, "anti-k_{T} R = 0.4 PF jets, |#eta_{jet}| < 1.6", size=0.036))
        keep05b.append(draw_x20_ov_tick(pad, fr))
        cis.draw_cms_header(pad, "OO Simulation (5.36 TeV)", x0=0.16); pad.RedrawAxis()
        keep05b.append(fr)
    cis.save_pdf(c05b, UPD_DIR, "05b_S1_DetectorCorr_JES_OO_0to100_Separate.pdf"); count += 1
    f_oo.Close(); f_pp.Close()
    if "--only-s1c" in sys.argv:
        return count

    # Stage 2 overviews: Single-track closure (4 PDFs: 0-30%, 30-50%, 50-90%, pp), Pair eff (centrality evolution vs separate 0-100%), Before/After EEC per centrality
    ft = ROOT.TFile.Open(str(REPO / "figures/closure/tracking_JussiStyle_v2/numerical/numerical.root"), "READ")
    for idx_s2, (spref, stx, slx, ctag) in enumerate([
        ("OO_C0_30",  "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-30%",  "OO_Cent0to30"),
        ("OO_C30_50", "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 30-50%", "OO_Cent30to50"),
        ("OO_C50_90", "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 50-90%", "OO_Cent50to90"),
        ("pp",        "pp Simulation (5.36 TeV)", "PYTHIA8, Inclusive",          "pp"),
    ], 6):
        ct = ROOT.TCanvas(f"c_ovs2_{idx_s2}", "", 1800, 620); ct.SetFillColor(0); ct.Divide(3, 1, 0.004, 0.004); keept = []
        for ip, (vk, xt, yt, (xlo, xhi), ly, kt) in enumerate([
            ("trackPt",  "p_{T}^{trk} (GeV)", "dN / dp_{T}^{trk} (GeV^{-1})", (0.0, 50.0), True,  "inclusive tracks"),
            ("trackEta", "#eta_{trk}",        "dN / d#eta_{trk}",             (-2.5, 2.5), False, "2 < p_{T}^{trk} < 3 GeV"),
            ("trackPhi", "#phi_{trk}",        "dN / d#phi_{trk}",             (-3.2, 3.2), False, "2 < p_{T}^{trk} < 3 GeV"),
        ], 1):
            d = ft.GetDirectory(f"{spref}_{vk}")
            hg = d.Get("generated").Clone(f"ovtg_{idx_s2}_{ip}"); hg.SetDirectory(0)
            hc = d.Get("reconstructed_corrected").Clone(f"ovtc_{idx_s2}_{ip}"); hc.SetDirectory(0)
            hu = d.Get("reconstructed_uncorrected").Clone(f"ovtu_{idx_s2}_{ip}"); hu.SetDirectory(0)
            rc = d.Get("corrected_over_gen").Clone(f"ovtrc_{idx_s2}_{ip}")
            ru = d.Get("uncorrected_over_gen").Clone(f"ovtru_{idx_s2}_{ip}")
            for h, c, m in [(hg, ROOT.kGray+2, 21), (hc, ROOT.kRed+1, 20), (hu, ROOT.kAzure+2, 24), (rc, ROOT.kRed+1, 20), (ru, ROOT.kAzure+2, 24)]:
                thin_style(h, c, m, 0.72)
            pup, pdn = make_cell_split(ct.cd(ip), f"ovt_{idx_s2}_{ip}", logx=False, logy_top=ly)
            pup.cd()
            fu = ROOT.TH1D(f"fut_{idx_s2}_{ip}", "", 100, xlo, xhi); cis.style_frame(fu, "", yt, is_split_top=True)
            fu.SetMinimum(max(hg.GetMinimum(0)*0.4, 1.0) if ly else 0.0); fu.SetMaximum(hg.GetMaximum()*(15.0 if ly else 1.65)); fu.Draw("AXIS")
            hg.Draw("P E1 SAME"); hu.Draw("P E1 SAME"); hc.Draw("P E1 SAME")
            keept.append(cis.draw_label(0.19, 0.81, slx, size=0.042)); keept.append(cis.draw_label(0.19, 0.74, kt, size=0.040))
            leg = cis.make_legend(0.55, 0.62, 0.93, 0.85, tsize=0.040)
            leg.AddEntry(hg, "Gen. particles", "pl"); leg.AddEntry(hc, "Corr. tracks", "pl"); leg.AddEntry(hu, "Reco. tracks", "pl"); leg.Draw()
            cis.draw_cms_header(pup, stx, is_split_top=True); pup.RedrawAxis()
            pdn.cd()
            fd = ROOT.TH1D(f"fdt_{idx_s2}_{ip}", "", 100, xlo, xhi); cis.style_frame(fd, xt, "Reco / Gen", is_split_bot=True)
            fd.SetMinimum(0.45); fd.SetMaximum(1.36); fd.Draw("AXIS")
            keept.extend(cis.draw_unity_and_grid(xlo, xhi, 0.45, 1.36))
            ru.Draw("P SAME"); rc.Draw("P SAME"); pdn.RedrawAxis()
            keept.extend([pup, pdn, fu, fd, hg, hc, hu, rc, ru, leg])
        cis.save_pdf(ct, UPD_DIR, f"{idx_s2:02d}_S2_Tracking_SingleTrackClosure_{ctag}.pdf"); count += 1
    ft.Close()

    shutil.copy2(ind_dir / "S2_18_PairCorr_2TrackEff_HighPt_CentralityEvolution.pdf", UPD_DIR / "10a_S2_PairCorr_2TrackEff_HighPt_CentralityEvolution.pdf"); count += 1
    shutil.copy2(ind_dir / "S2_24_PairCorr_2TrackEff_LowPt_CentralityEvolution.pdf",  UPD_DIR / "10b_S2_PairCorr_2TrackEff_LowPt_CentralityEvolution.pdf"); count += 1
    shutil.copy2(ind_dir / "S2_17_PairCorr_2TrackEff_HighPt_OO_0to100_Separate.pdf",  UPD_DIR / "10c_S2_PairCorr_2TrackEff_HighPt_OO_0to100_Separate.pdf"); count += 1
    shutil.copy2(ind_dir / "S2_23_PairCorr_2TrackEff_LowPt_OO_0to100_Separate.pdf",   UPD_DIR / "10d_S2_PairCorr_2TrackEff_LowPt_OO_0to100_Separate.pdf"); count += 1

    # 11a..11d: Before/After Pair-Efficiency EEC Closure per centrality class (0-30%, 30-50%, 50-90%) & pp
    base_ba = REPO / "figures/closure/tracking_pair_before_after_20261128_v1"
    f_ba_oo = ROOT.TFile.Open(str(base_ba / "OO_curves.root"), "READ")
    f_ba_pp = ROOT.TFile.Open(str(base_ba / "pp_preliminary/pp_curves.root"), "READ")
    for sfx, fp, dtmpl, stx, slx in [
        ("11a_S2_PairCorr_BeforeAfterEEC_OO_Cent0to30.pdf",  f_ba_oo, "OO_R04_{jb}_1_C0_30",     "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-30%"),
        ("11b_S2_PairCorr_BeforeAfterEEC_OO_Cent30to50.pdf", f_ba_oo, "OO_R04_{jb}_1_C30_50",    "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 30-50%"),
        ("11c_S2_PairCorr_BeforeAfterEEC_OO_Cent50to90.pdf", f_ba_oo, "OO_R04_{jb}_1_C50_90",    "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 50-90%"),
        ("11d_S2_PairCorr_BeforeAfterEEC_pp.pdf",            f_ba_pp, "pp_R04_{jb}_1_inclusive", "pp Simulation (5.36 TeV)", "PYTHIA8, Inclusive"),
    ]:
        cba = ROOT.TCanvas(f"c_{sfx}", "", 1800, 620); cba.SetFillColor(0); cba.Divide(3, 1, 0.004, 0.004); keepb = []
        for ip, (jb, jlbl) in enumerate([(4, "40 < p_{T,jet} < 80 GeV"), (5, "80 < p_{T,jet} < 120 GeV"), (6, "120 < p_{T,jet} < 160 GeV")], 1):
            d = fp.GetDirectory(dtmpl.format(jb=jb))
            hG = d.Get("gen").Clone(f"g_{sfx}_{ip}"); hG.SetDirectory(0)
            hS = d.Get("single").Clone(f"s_{sfx}_{ip}"); hS.SetDirectory(0)
            hP = d.Get("pair").Clone(f"p_{sfx}_{ip}"); hP.SetDirectory(0)
            rS = d.Get("single_over_gen").Clone(f"rs_{sfx}_{ip}")
            rP = d.Get("pair_over_gen").Clone(f"rp_{sfx}_{ip}")
            b1 = hG.GetXaxis().FindBin(0.0081); b2 = hG.GetXaxis().FindBin(0.3899); gn = hG.Integral(b1, b2, "width")
            if gn > 0:
                for h in (hG, hS, hP): h.Scale(1.0 / gn)
            for h, c, m in [(hG, ROOT.kBlack, 21), (hS, ROOT.kRed+1, 24), (hP, ROOT.kAzure+2, 20), (rS, ROOT.kRed+1, 24), (rP, ROOT.kAzure+2, 20)]:
                thin_style(h, c, m, 0.78)
            pup, pdn = make_cell_split(cba.cd(ip), f"ba_{sfx}_{ip}", logx=True, logy_top=True)
            pup.cd()
            fu = ROOT.TH1D(f"fuba_{sfx}_{ip}", "", 100, 0.008, 0.39); cis.style_frame(fu, "", "EEC" if ip==1 else "", is_split_top=True)
            fu.SetMinimum(0.08); fu.SetMaximum(hG.GetMaximum()*3.5); fu.Draw("AXIS")
            hG.Draw("P E1 SAME"); hS.Draw("P E1 SAME"); hP.Draw("P E1 SAME")
            keepb.append(cis.draw_label(0.19, 0.36, slx, size=0.041)); keepb.append(cis.draw_label(0.19, 0.29, f"{jlbl}, p_{{T}}^{{ch}} > 2.0 GeV", size=0.040))
            leg = cis.make_legend(0.19, 0.06, 0.82, 0.26, tsize=0.040)
            leg.AddEntry(hG, "Generated particles", "pl"); leg.AddEntry(hS, "Tracks: single-track corr.", "pl"); leg.AddEntry(hP, "Tracks: single + pair corr.", "pl"); leg.Draw()
            cis.draw_cms_header(pup, stx, is_split_top=True); pup.RedrawAxis()
            pdn.cd()
            fd = ROOT.TH1D(f"fdba_{sfx}_{ip}", "", 100, 0.008, 0.39); cis.style_frame(fd, "#Deltar", "Reco / Gen" if ip==1 else "", is_split_bot=True)
            fd.SetMinimum(0.81); fd.SetMaximum(1.14); fd.Draw("AXIS")
            keepb.extend(cis.draw_unity_and_grid(0.008, 0.39, 0.81, 1.14))
            rS.Draw("P SAME"); rP.Draw("P SAME"); pdn.RedrawAxis()
            keepb.extend([pup, pdn, fu, fd, hG, hS, hP, rS, rP, leg])
        cis.save_pdf(cba, UPD_DIR, sfx); count += 1
    f_ba_oo.Close(); f_ba_pp.Close()
    return count


def render_stage3_4_overviews() -> int:
    count = 0
    # Stage 3: Per-Centrality MC Background Closure (12a..12c) & Signal Closure (13a..13c) across all 5 analysis jet bins!
    f_mc = ROOT.TFile.Open(str(REPO / "projected/OOMC_lowpt_GenGen_allCones_weighted/n1_processed.root"), "READ")
    jbins = [(3, "30 < p_{T,jet} < 40 GeV"), (4, "40 < p_{T,jet} < 60 GeV"), (5, "60 < p_{T,jet} < 80 GeV"),
             (6, "80 < p_{T,jet} < 100 GeV"), (7, "100 < p_{T,jet} < 200 GeV")]
    for ci, ctag, clbl, sfx_b, sfx_s in [
        (0, "Cent0to30",  "Cent: 0-30%",  "12a_S3_BkgClosure_MC_OO_Cent0to30_AllJetBins.pdf",  "13a_S3_SignalClosure_MC_OO_Cent0to30_AllJetBins.pdf"),
        (1, "Cent30to50", "Cent: 30-50%", "12b_S3_BkgClosure_MC_OO_Cent30to50_AllJetBins.pdf", "13b_S3_SignalClosure_MC_OO_Cent30to50_AllJetBins.pdf"),
        (2, "Cent50to90", "Cent: 50-90%", "12c_S3_BkgClosure_MC_OO_Cent50to90_AllJetBins.pdf", "13c_S3_SignalClosure_MC_OO_Cent50to90_AllJetBins.pdf"),
    ]:
        cb = ROOT.TCanvas(f"cb_{ctag}", "", 2250, 620); cb.SetFillColor(0); cb.Divide(5, 1, 0.002, 0.004); kb = []
        cs = ROOT.TCanvas(f"cs_{ctag}", "", 2250, 620); cs.SetFillColor(0); cs.Divide(5, 1, 0.002, 0.004); ks = []
        for ip, (ji, jlbl) in enumerate(jbins, 1):
            def gh(pair: str, sub: int | None = None):
                ss = f"S{sub}" if sub is not None else ""
                h = f_mc.Get(f"energyEnergyCorrelator/{pair}/energyEnergyCorrelator{pair}_C{ci}T1J{ji}{ss}").Clone(f"ov3_{ctag}_{ji}_{pair}_{ss}")
                h.SetDirectory(0); return h
            hT = gh("SignalConePair"); hST = gh("SignalConePair", 0); hBT = gh("SignalConePair", 1); hBT.Add(gh("SignalConePair", 3))
            hBM = gh("SignalMixedConePair"); hBM.Scale(0.5); hBM.Add(gh("SignalSecondMixedConePair"), 0.5); hBM.Add(gh("MixedConePair"), 0.5); hBM.Add(gh("SecondMixedConePair"), 0.5); hBM.Add(gh("MixedMixedConePair"), -1.0)
            hBP = gh("SignalPerpendicularConePair"); hBP.Scale(0.5); hBP.Add(gh("SignalSecondPerpendicularConePair"), 0.5); hBP.Add(gh("PerpendicularConePair"), 0.5); hBP.Add(gh("SecondPerpendicularConePair"), 0.5); hBP.Add(gh("PerpendicularPerpendicularConePair"), -1.0)
            hSM = hT.Clone(f"ovsm_{ctag}_{ji}"); hSM.Add(hBM, -1.0)
            hSP = hT.Clone(f"ovsp_{ctag}_{ji}"); hSP.Add(hBP, -1.0)
            b1 = hT.GetXaxis().FindBin(0.0081); b2 = hT.GetXaxis().FindBin(0.3899)
            aT = hT.Integral(b1, b2, "width")
            for h in (hBT, hBM, hBP):
                if aT > 0: h.Scale(1.0 / aT)
            for h in (hST, hSM, hSP):
                ig = h.Integral(b1, b2, "width")
                if ig > 0: h.Scale(1.0 / ig)

            # Bkg closure panel
            rm = hBM.Clone(f"ovrm_{ctag}_{ji}"); rm.Divide(hBT); rp = hBP.Clone(f"ovrp_{ctag}_{ji}"); rp.Divide(hBT)
            gbt = s34.hist_to_win_graph(hBT, ROOT.kBlack, 21, 0.72); gbm = s34.hist_to_win_graph(hBM, ROOT.kRed+1, 20, 0.74); gbp = s34.hist_to_win_graph(hBP, ROOT.kAzure+2, 24, 0.74)
            grm = s34.hist_to_win_graph(rm, ROOT.kRed+1, 20, 0.74); grp = s34.hist_to_win_graph(rp, ROOT.kAzure+2, 24, 0.74)
            pup, pdn = make_cell_split(cb.cd(ip), f"ov3b_{ctag}_{ip}")
            pup.cd()
            vals = [h.GetBinContent(b) for h in (hBT, hBM, hBP) for b in range(b1, b2+1) if h.GetBinContent(b)>0]
            fu = ROOT.TH1D(f"fu3b_{ctag}_{ip}", "", 100, 0.008, 0.39); cis.style_frame(fu, "", "EEC background" if ip==1 else "", is_split_top=True)
            fu.SetMinimum(max(min(vals)*0.45, 1e-7)); fu.SetMaximum(max(vals)*20.0); fu.Draw("AXIS")
            gbt.Draw("P E1 SAME"); gbp.Draw("P E1 SAME"); gbm.Draw("P E1 SAME")
            kb.append(cis.draw_label(0.19, 0.82, jlbl, size=0.048))
            kb.append(cis.draw_label(0.19, 0.74, f"PYTHIA+HIJING, {clbl}", size=0.042))
            if ip == 1:
                leg = cis.make_legend(0.19, 0.48, 0.88, 0.71, tsize=0.043)
                leg.AddEntry(gbt, "True background", "pl"); leg.AddEntry(gbm, "Mixed cone", "pl"); leg.AddEntry(gbp, "Perpendicular cone", "pl"); leg.Draw(); kb.append(leg)
                cis.draw_cms_header(pup, "OO Sim. (5.36 TeV)", is_split_top=True)
            pup.RedrawAxis()
            pdn.cd()
            fd = ROOT.TH1D(f"fd3b_{ctag}_{ip}", "", 100, 0.008, 0.39); cis.style_frame(fd, "#Deltar", "Est. / True" if ip==1 else "", is_split_bot=True)
            fd.SetMinimum(0.72); fd.SetMaximum(2.28); fd.Draw("AXIS")
            kb.extend(cis.draw_unity_and_grid(0.008, 0.39, 0.72, 2.28))
            grp.Draw("P E1 SAME"); grm.Draw("P E1 SAME"); pdn.RedrawAxis()
            kb.extend([pup, pdn, fu, fd, gbt, gbm, gbp, grm, grp])

            # Signal closure panel
            rsm = hSM.Clone(f"ovrsm_{ctag}_{ji}"); rsm.Divide(hST); rsp = hSP.Clone(f"ovrsp_{ctag}_{ji}"); rsp.Divide(hST)
            gst = s34.hist_to_win_graph(hST, ROOT.kBlack, 21, 0.72); gsm = s34.hist_to_win_graph(hSM, ROOT.kRed+1, 20, 0.74); gsp = s34.hist_to_win_graph(hSP, ROOT.kAzure+2, 24, 0.74)
            grsm = s34.hist_to_win_graph(rsm, ROOT.kRed+1, 20, 0.74); grsp = s34.hist_to_win_graph(rsp, ROOT.kAzure+2, 24, 0.74)
            pup2, pdn2 = make_cell_split(cs.cd(ip), f"ov3s_{ctag}_{ip}")
            pup2.cd()
            fu2 = ROOT.TH1D(f"fu3s_{ctag}_{ip}", "", 100, 0.008, 0.39); cis.style_frame(fu2, "", "EEC" if ip==1 else "", is_split_top=True)
            fu2.SetMinimum(0.045); fu2.SetMaximum(hST.GetMaximum()*3.8); fu2.Draw("AXIS")
            gst.Draw("P E1 SAME"); gsp.Draw("P E1 SAME"); gsm.Draw("P E1 SAME")
            ks.append(cis.draw_label(0.19, 0.82, jlbl, size=0.048))
            ks.append(cis.draw_label(0.19, 0.74, f"PYTHIA+HIJING, {clbl}", size=0.042))
            if ip == 1:
                leg2 = cis.make_legend(0.19, 0.07, 0.92, 0.32, tsize=0.042)
                leg2.AddEntry(gst, "True signal", "pl"); leg2.AddEntry(gsm, "Extracted (mixed cone)", "pl"); leg2.AddEntry(gsp, "Extracted (perp. cone)", "pl"); leg2.Draw(); ks.append(leg2)
                cis.draw_cms_header(pup2, "OO Sim. (5.36 TeV)", is_split_top=True)
            pup2.RedrawAxis()
            pdn2.cd()
            rlo, rhi = s34.compute_tight_zoom([rsm, rsp], b1, b2, min_half=0.018, max_half=0.088)
            fd2 = ROOT.TH1D(f"fd3s_{ctag}_{ip}", "", 100, 0.008, 0.39); cis.style_frame(fd2, "#Deltar", "Extr. / True" if ip==1 else "", is_split_bot=True)
            fd2.SetMinimum(rlo); fd2.SetMaximum(rhi); fd2.Draw("AXIS")
            ks.extend(cis.draw_unity_and_grid(0.008, 0.39, rlo, rhi))
            grsp.Draw("P E1 SAME"); grsm.Draw("P E1 SAME"); pdn2.RedrawAxis()
            ks.extend([pup2, pdn2, fu2, fd2, gst, gsm, gsp, grsm, grsp])
        cis.save_pdf(cb, UPD_DIR, sfx_b); count += 1
        cis.save_pdf(cs, UPD_DIR, sfx_s); count += 1
    f_mc.Close()

    import shutil
    ind_dir = REPO / "figures" / "presentation_individual"
    shutil.copy2(ind_dir / "S3_54_DataBkg_SBRatio_vs_JetPt_CentralityEvolution.pdf", UPD_DIR / "14a_S3_DataBkg_SBRatio_CentralityEvolution.pdf"); count += 1
    shutil.copy2(ind_dir / "S3_55_DataBkg_SBRatio_vs_JetPt_OO_0to100_Separate.pdf", UPD_DIR / "14b_S3_DataBkg_SBRatio_OO_0to100_Separate.pdf"); count += 1

    # Stage 4: D'Agostini Iteration Convergence across all 5 jet-pT bins per centrality class (NO Reco Curve, Tight Ratio!)
    ROOT.gSystem.Load("libRooUnfold")
    iters = [1, 2, 4, 5, 6, 8]
    cols_it = [ROOT.kViolet + 1, ROOT.kAzure + 2, ROOT.kGreen + 2, ROOT.kRed + 1, ROOT.kOrange + 7, ROOT.kGray + 2]
    mks_it = [25, 24, 22, 20, 21, 26]
    for sfx_u, stx, slx, fp_dm, fp_py, c_code in [
        ("15a_S4_Unfolding_DAgostini_Iterations_OO_Cent0to30.pdf",      "OO Sim. (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-30%",  SIG_DIR/"OO_lowpt_wgen_dataMatched_n1.root", SIG_DIR/"OO_lowpt_wgen_pythiaPrior_n1.root", "C0"),
        ("15b_S4_Unfolding_DAgostini_Iterations_OO_Cent30to50.pdf",     "OO Sim. (5.36 TeV)", "PYTHIA+HIJING, Cent: 30-50%", SIG_DIR/"OO_lowpt_wgen_dataMatched_n1.root", SIG_DIR/"OO_lowpt_wgen_pythiaPrior_n1.root", "C1"),
        ("15c_S4_Unfolding_DAgostini_Iterations_OO_Cent50to90.pdf",     "OO Sim. (5.36 TeV)", "PYTHIA+HIJING, Cent: 50-90%", SIG_DIR/"OO_lowpt_wgen_dataMatched_n1.root", SIG_DIR/"OO_lowpt_wgen_pythiaPrior_n1.root", "C2"),
        ("15d_S4_Unfolding_DAgostini_Iterations_OO_0to100_Separate.pdf","OO Sim. (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-100%", SIG_NC_DIR/"OO_lowpt_wgen_dataMatched_n1.root", SIG_NC_DIR/"OO_lowpt_wgen_pythiaPrior_n1.root", "C0"),
        ("15e_S4_Unfolding_DAgostini_Iterations_pp.pdf",                "pp Sim. (5.36 TeV)", "PYTHIA8, Inclusive",          SIG_DIR/"pp_lowpt_wgen_dataMatched_n1.root", SIG_DIR/"pp_lowpt_wgen_pythiaPrior_n1.root", "C0"),
    ]:
        htag = f"{c_code}T1"
        fdm = ROOT.TFile.Open(str(fp_dm), "READ"); fpy = ROOT.TFile.Open(str(fp_py), "READ")
        hmdm = fdm.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{htag}").Clone(f"mdm_{sfx_u}"); hmdm.SetDirectory(0)
        htdm = fdm.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{htag}").Clone(f"tdm_{sfx_u}"); htdm.SetDirectory(0)
        hmpy = fpy.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{htag}").Clone(f"mpy_{sfx_u}"); hmpy.SetDirectory(0)
        htpy = fpy.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{htag}").Clone(f"tpy_{sfx_u}"); htpy.SetDirectory(0)
        hrpy = fpy.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{htag}").Clone(f"rpy_{sfx_u}"); hrpy.SetDirectory(0)
        fdm.Close(); fpy.Close()
        for h in (hmdm, htdm, hmpy, htpy): s34.clean_1d(h)
        s34.clean_2d(hrpy)
        roo = ROOT.RooUnfoldResponse(hmpy, htpy, hrpy)
        hunfs = []
        for it in iters:
            ub = ROOT.RooUnfoldBayes(roo, hmdm, it); ub.HandleFakes(True)
            hunfs.append(ub.Hunfold(ROOT.RooUnfolding.kNoError).Clone(f"hu_{sfx_u}_{it}"))

        cu = ROOT.TCanvas(f"cu_{sfx_u}", "", 2250, 620); cu.SetFillColor(0); cu.Divide(5, 1, 0.002, 0.004); ku = []
        for ip, (jb, jlbl) in enumerate(jbins, 1):
            sT = s34.extract_dr_slice_hist(htdm, jb, f"st_{sfx_u}_{ip}")
            sUs = [s34.extract_dr_slice_hist(hu, jb, f"su_{sfx_u}_{ip}_{it}") for it, hu in zip(iters, hunfs)]
            b1 = sT.GetXaxis().FindBin(0.0081); b2 = sT.GetXaxis().FindBin(0.3899)
            pup, pdn = make_cell_split(cu.cd(ip), f"ov4_{sfx_u}_{ip}")
            pup.cd()
            fu = ROOT.TH1D(f"fu4_{sfx_u}_{ip}", "", 100, 0.008, 0.39); cis.style_frame(fu, "", "EEC" if ip==1 else "", is_split_top=True)
            fu.SetMinimum(0.035); fu.SetMaximum(sT.GetMaximum()*4.2); fu.Draw("AXIS")
            gT = s34.hist_to_win_graph(sT, ROOT.kBlack, 21, 0.70, zero_yerr=True); gT.Draw("P E1 SAME")
            leg = cis.make_legend(0.19, 0.05, 0.88, 0.44, tsize=0.040) if ip == 1 else None
            if leg: leg.AddEntry(gT, "Gen. level reference", "pl")
            rhs, rgs = [], []
            for it, su, col, mk in zip(iters, sUs, cols_it, mks_it):
                gu = s34.hist_to_win_graph(su, col, mk, 0.72, zero_yerr=True); gu.Draw("P E1 SAME"); ku.append(gu)
                if leg: leg.AddEntry(gu, f"D'Agostini ({it} iter{' nom.' if it==5 else ''})", "pl")
                ru = su.Clone(f"ru_{sfx_u}_{ip}_{it}"); ru.Divide(sT); rhs.append(ru)
                rgs.append(s34.hist_to_win_graph(ru, col, mk, 0.72, zero_yerr=True))
            ku.append(cis.draw_label(0.19, 0.82, jlbl, size=0.048))
            ku.append(cis.draw_label(0.19, 0.74, slx, size=0.041))
            if leg:
                leg.Draw(); ku.append(leg)
                cis.draw_cms_header(pup, stx, is_split_top=True)
            pup.RedrawAxis()
            pdn.cd()
            rlo, rhi = s34.compute_tight_zoom(rhs, b1, b2, min_half=0.0035, max_half=0.045)
            fd = ROOT.TH1D(f"fd4_{sfx_u}_{ip}", "", 100, 0.008, 0.39); cis.style_frame(fd, "#Deltar", "Ratio to truth" if ip==1 else "", is_split_bot=True)
            fd.SetMinimum(rlo); fd.SetMaximum(rhi); fd.Draw("AXIS")
            ku.extend(cis.draw_unity_and_grid(0.008, 0.39, rlo, rhi))
            for rg in rgs: rg.Draw("P E1 SAME")
            pdn.RedrawAxis()
            ku.extend([pup, pdn, fu, fd, gT] + rgs)
        cis.save_pdf(cu, UPD_DIR, sfx_u); count += 1
    return count


def render_stage5_6_overviews(base_npz) -> int:
    count = 0
    edges_all = array("d", cis.DELTA_R_EDGES)
    nb_all = len(edges_all) - 1

    def render_5col_unc_overview(rows, sys_hdr: str, out_name: str, pending_note: str, header_sources=None):
        nonlocal count
        nr = len(rows)
        hdr_srcs = s56.TIER_A_OO_CENT_SOURCES if header_sources is None else header_sources
        c = ROOT.TCanvas(f"covu_{out_name}", "", 2250, 420 * nr + 135); c.SetFillColor(0)
        keep = []
        top_b = 0.845 if nr == 2 else (0.865 if nr == 3 else 0.875)
        lat = ROOT.TLatex(); lat.SetNDC(); lat.SetTextFont(42); lat.SetTextSize(0.024 if nr <= 2 else 0.0195)
        lat.DrawLatex(0.02, 0.968, f"#scale[1.15]{{#font[62]{{CMS}}}}  #font[52]{{Internal}}  {sys_hdr}")
        lat_p = ROOT.TLatex(); lat_p.SetNDC(); lat_p.SetTextFont(42); lat_p.SetTextSize(0.017 if nr <= 3 else 0.0152)
        lat_p.DrawLatex(0.02, top_b + 0.006, f"#color[922]{{{pending_note}}}")
        leg = cis.make_legend(0.02, top_b + 0.028, 0.98, 0.955, tsize=0.0175 if nr <= 3 else 0.0155, ncols=5)
        ptot = ROOT.TGraph(); ptot.SetLineColor(ROOT.kBlack); ptot.SetLineWidth(1)
        psta = ROOT.TGraph(); psta.SetLineColor(ROOT.kBlack); psta.SetLineWidth(1); psta.SetLineStyle(2)
        leg.AddEntry(ptot, "Total syst. (evaluated Run-3)", "l"); leg.AddEntry(psta, "Block stat. (B = 50)", "l")
        keep.extend([lat, lat_p, ptot, psta])
        for _, slbl, scol, sls in hdr_srcs:
            pr = ROOT.TGraph(); pr.SetLineColor(scol); pr.SetLineStyle(sls); pr.SetLineWidth(1)
            leg.AddEntry(pr, slbl, "l"); keep.append(pr)
        leg.Draw(); keep.append(leg)
        rh = top_b / nr
        for ri, (bnd, knd, knm, ttg, rlbl, yfl) in enumerate(rows):
            y2 = top_b - ri * rh
            y1 = 0.0 if ri == nr - 1 else max(0.0, top_b - (ri + 1) * rh)
            is_b = (ri == nr - 1)
            if knm == "ppRef":
                active_list = s56.TIER_A_PP_SOURCES
            elif knm in ("noCentSel", "OO_noCentSel_over_ppRef"):
                active_list = s56.TIER_A_OO_0TO100_SOURCES
            else:
                active_list = s56.TIER_A_OO_CENT_SOURCES
            for ci, (jk, _, jlbl) in enumerate(s56.JET_BINS_5):
                c.cd()
                pad = ROOT.TPad(f"pu_{out_name}_{ri}_{ci}", "", ci * 0.20, y1, (ci + 1) * 0.20, y2)
                pad.SetFillColor(0); pad.SetLeftMargin(0.18 if ci == 0 else 0.14); pad.SetRightMargin(0.03)
                pad.SetTopMargin(0.06); pad.SetBottomMargin(0.18 if is_b else 0.10); pad.SetLogx(True); pad.SetTicks(1, 1); pad.Draw(); pad.cd()
                base = f"{knm}__n1__{ttg}__{jk}"; pp = "r_" if knd == "r" else ""
                nom = np.maximum(bnd[f"{knd}__{base}"], 1e-30)
                rt = bnd[f"{pp}syst_tot__{base}"] / nom; rs = bnd[f"{pp}stat_blk__{base}"] / nom
                ym = max(yfl, min(0.25, float(np.max(np.maximum(rt[cis.WIN], rs[cis.WIN]))) * 1.42))
                fr = ROOT.TH1D(f"fru_{out_name}_{ri}_{ci}", "", nb_all, edges_all)
                cis.style_frame(fr, "#Deltar" if is_b else "", "Relative uncertainty" if ci == 0 else "")
                if not is_b: fr.GetXaxis().SetLabelSize(0.0)
                fr.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fr.SetMinimum(0.0); fr.SetMaximum(ym); fr.Draw("AXIS")
                def sh(vals, nm, col, ls, fa=0.0):
                    h = ROOT.TH1D(nm, "", nb_all, edges_all)
                    for b in range(1, nb_all+1): h.SetBinContent(b, float(vals[b-1])); h.SetBinError(b, 0.0)
                    h.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); h.SetLineColor(col); h.SetLineStyle(ls); h.SetLineWidth(1)
                    if fa > 0: h.SetFillColorAlpha(col, fa); h.SetLineWidth(0)
                    return h
                htf = sh(rt, f"htf_{out_name}_{ri}_{ci}", ROOT.kGray+2, 1, 0.18); htf.Draw("HIST SAME"); keep.append(htf)
                for sk, _, scol, sls in active_list:
                    hs = sh(bnd[f"{pp}syst_{sk}__{base}"]/nom, f"hs_{sk}_{out_name}_{ri}_{ci}", scol, sls); hs.Draw("HIST SAME"); keep.append(hs)
                ht = sh(rt, f"ht_{out_name}_{ri}_{ci}", ROOT.kBlack, 1); hst = sh(rs, f"hst_{out_name}_{ri}_{ci}", ROOT.kBlack, 2)
                ht.Draw("HIST SAME"); hst.Draw("HIST SAME")
                keep.append(cis.draw_label(0.20 if ci==0 else 0.16, 0.85, jlbl, size=0.052))
                keep.append(cis.draw_label(0.20 if ci==0 else 0.16, 0.77, rlbl, size=0.046))
                pad.RedrawAxis(); keep.extend([pad, fr, ht, hst])
        cis.save_pdf(c, UPD_DIR, out_name); count += 1

    render_5col_unc_overview([
        (base_npz, "q", "C0-30",  "T1p0", "OO 0-30% (n = 1, p_{T}^{ch} > 1.0 GeV)",  0.042),
        (base_npz, "q", "C30-50", "T1p0", "OO 30-50% (n = 1, p_{T}^{ch} > 1.0 GeV)", 0.038),
        (base_npz, "q", "C50-90", "T1p0", "OO 50-90% (n = 1, p_{T}^{ch} > 1.0 GeV)", 0.036),
        (base_npz, "q", "ppRef",  "T1p0", "pp (n = 1, p_{T}^{ch} > 1.0 GeV)",        0.034),
    ], "OO & pp (5.36 TeV), |#eta_{jet}| < 1.6", "16a_S5_Uncertainties_RelBreakdown_OO_Centralities_and_pp.pdf",
    "Pending Run-3 POG / pass (excluded from band) - OO: JES, JER, track sel.  |  pp: + pair eff., bkg. sub.",
    header_sources=s56.TIER_A_OO_CENT_SOURCES)

    render_5col_unc_overview([
        (base_npz, "q", "noCentSel",               "T1p0", "OO 0-100% (n = 1, >1.0 GeV)",      0.038),
        (base_npz, "r", "OO_noCentSel_over_ppRef", "T0p5", "OO 0-100% / pp (n = 1, >0.5 GeV)", 0.045),
        (base_npz, "r", "OO_noCentSel_over_ppRef", "T1p0", "OO 0-100% / pp (n = 1, >1.0 GeV)", 0.042),
        (base_npz, "r", "OO_noCentSel_over_ppRef", "T2p0", "OO 0-100% / pp (n = 1, >2.0 GeV)", 0.042),
    ], "OO 0-100% & pp (5.36 TeV), |#eta_{jet}| < 1.6", "16b_S5_Uncertainties_RelBreakdown_OO_0to100_Separate.pdf",
    "Centrality shift = 0 identically on OO 0-100%  |  Pending Run-3 POG / pass - OO: JES, JER, track sel. (in pp: + pair eff., bkg. sub.)",
    header_sources=s56.TIER_A_OO_0TO100_SOURCES)

    render_5col_unc_overview([
        (base_npz, "r", "RCP_C0-30_over_C50-90", "T0p5", "R_{CP} 0-30% / 50-90% (n = 1, >0.5 GeV)", 0.045),
        (base_npz, "r", "RCP_C0-30_over_C50-90", "T1p0", "R_{CP} 0-30% / 50-90% (n = 1, >1.0 GeV)", 0.042),
        (base_npz, "r", "RCP_C0-30_over_C50-90", "T2p0", "R_{CP} 0-30% / 50-90% (n = 1, >2.0 GeV)", 0.042),
    ], "OO R_{CP}^{EEC} (0-30% / 50-90%, 5.36 TeV), |#eta_{jet}| < 1.6", "16c_S5_Uncertainties_RelBreakdown_RCP_SameDatasetCancellation.pdf",
    "Pending Run-3 POG / pass (excluded from band): JES, JER, track selection",
    header_sources=s56.TIER_A_OO_CENT_SOURCES)

    # Stage 6 Multi-Row x 5-Jet-Bin Results Overviews (thin LineWidth=1 CMS Internal style!)
    def render_5col_results_overview(rows, ytitle: str, logy: bool, sys_hdr: str, leg_defs, out_name: str, draw_u: bool = False):
        nonlocal count
        nr = len(rows)
        c = ROOT.TCanvas(f"covr_{out_name}", "", 2250, 340 * nr + 110); c.SetFillColor(0)
        keep = []
        top_b = 0.88 if nr == 2 else 0.90
        lat = ROOT.TLatex(); lat.SetNDC(); lat.SetTextFont(42); lat.SetTextSize(0.024 if nr == 2 else 0.021)
        lat.DrawLatex(0.02, 0.962, f"#scale[1.15]{{#font[62]{{CMS}}}}  #font[52]{{Internal}}  {sys_hdr}")
        leg = cis.make_legend(0.03, top_b + 0.006, 0.94, 0.948, tsize=0.021 if nr == 2 else 0.0185, ncols=len(leg_defs) + 1)
        for llbl, lcol, lmk in leg_defs:
            pr = ROOT.TGraph(); thin_style(pr, lcol, lmk, 0.95)
            leg.AddEntry(pr, llbl, "pl"); keep.append(pr)
        sw = cis.make_syst_swatch(); leg.AddEntry(sw, "Syst. uncert.", "f")
        leg.Draw(); keep.extend([lat, leg, sw])

        rh = top_b / nr
        for ri, (rlbl, (ylo, yhi), c_specs) in enumerate(rows):
            y2 = top_b - ri * rh
            y1 = 0.0 if ri == nr - 1 else max(0.0, top_b - (ri + 1) * rh)
            is_b = (ri == nr - 1)
            for ci, (jk, _, jlbl) in enumerate(s56.JET_BINS_5):
                c.cd()
                pad = ROOT.TPad(f"pr_{out_name}_{ri}_{ci}", "", ci * 0.20, y1, (ci + 1) * 0.20, y2)
                pad.SetFillColor(0); pad.SetLeftMargin(0.18 if ci == 0 else 0.14); pad.SetRightMargin(0.03)
                pad.SetTopMargin(0.06); pad.SetBottomMargin(0.18 if is_b else 0.09); pad.SetLogx(True); pad.SetLogy(logy); pad.SetTicks(1, 1); pad.Draw(); pad.cd()
                fr = ROOT.TH1D(f"frr_{out_name}_{ri}_{ci}", "", nb_all, edges_all)
                cis.style_frame(fr, "#Deltar" if is_b else "", ytitle if ci == 0 else "")
                if not is_b: fr.GetXaxis().SetLabelSize(0.0)
                fr.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fr.SetMinimum(ylo); fr.SetMaximum(yhi); fr.Draw("AXIS")
                keep.extend(cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, ylo, yhi, draw_unity=draw_u))
                built = []
                for bnd, knd, btmpl, col, mk in c_specs:
                    gs, gp = s56.build_bundle_curve(bnd, knd, btmpl.format(jk=jk), col, marker=mk, msize=0.75, draw_syst=True)
                    built.append((gs, gp)); keep.extend([gs, gp])
                for gs, _ in built: gs.Draw("2 SAME")
                for _, gp in built: gp.Draw("P E1 SAME")
                keep.append(cis.draw_label(0.20 if ci==0 else 0.16, 0.86, jlbl, size=0.052))
                keep.append(cis.draw_label(0.20 if ci==0 else 0.16, 0.78 if not logy else (0.23 if is_b else 0.16), rlbl, size=0.046))
                pad.RedrawAxis(); keep.extend([pad, fr])
        cis.save_pdf(c, UPD_DIR, out_name); count += 1

    # 17a: Spectra Centrality Evolution (STRICTLY pp, 50-90%, 30-50%, 0-30% — NO 0-100%!)
    sp_cent = lambda pw, tt: [
        (base_npz, "q", f"ppRef__{pw}__{tt}__{{jk}}",  ROOT.kBlack,      24),
        (base_npz, "q", f"C50-90__{pw}__{tt}__{{jk}}", ROOT.kGreen + 2,  22),
        (base_npz, "q", f"C30-50__{pw}__{tt}__{{jk}}", ROOT.kOrange + 7, 21),
        (base_npz, "q", f"C0-30__{pw}__{tt}__{{jk}}",  ROOT.kRed + 1,    20),
    ]
    render_5col_results_overview([
        ("n = 1, p_{T}^{ch} > 1.0 GeV", (0.14, 32.0), sp_cent("n1", "T1p0")),
        ("n = 1, p_{T}^{ch} > 2.0 GeV", (0.14, 35.0), sp_cent("n1", "T2p0")),
        ("n = 2, p_{T}^{ch} > 1.0 GeV", (0.03, 90.0), sp_cent("n2", "T1p0")),
    ], "EEC", True, "OO & pp (5.36 TeV), anti-k_{T} R = 0.4 PF jets, |#eta_{jet}| < 1.6",
    [("pp", ROOT.kBlack, 24), ("OO 50-90%", ROOT.kGreen+2, 22), ("OO 30-50%", ROOT.kOrange+7, 21), ("OO 0-30%", ROOT.kRed+1, 20)],
    "17a_S6_Results_Spectra_CentralityEvolution_AllJetBins.pdf")

    # 17b: Separate OO 0-100% vs pp Spectra
    sp_0100 = lambda pw, tt: [
        (base_npz, "q", f"ppRef__{pw}__{tt}__{{jk}}",     ROOT.kBlack,   24),
        (base_npz, "q", f"noCentSel__{pw}__{tt}__{{jk}}", ROOT.kRed + 1, 20),
    ]
    render_5col_results_overview([
        ("n = 1, p_{T}^{ch} > 1.0 GeV", (0.14, 32.0), sp_0100("n1", "T1p0")),
        ("n = 1, p_{T}^{ch} > 2.0 GeV", (0.14, 35.0), sp_0100("n1", "T2p0")),
        ("n = 2, p_{T}^{ch} > 1.0 GeV", (0.03, 90.0), sp_0100("n2", "T1p0")),
    ], "EEC", True, "OO 0-100% & pp (5.36 TeV), |#eta_{jet}| < 1.6",
    [("pp", ROOT.kBlack, 24), ("OO 0-100%", ROOT.kRed+1, 20)],
    "17b_S6_Results_Spectra_OO_0to100_vs_pp_Separate.pdf")

    # 18a: OO / pp Ratio Centrality Evolution (STRICTLY 0-30%, 30-50%, 50-90% — NO 0-100%!)
    rat_cent = lambda tt: [
        (base_npz, "r", f"OO_C0-30_over_ppRef__n1__{tt}__{{jk}}",  ROOT.kRed + 1,    20),
        (base_npz, "r", f"OO_C30-50_over_ppRef__n1__{tt}__{{jk}}", ROOT.kOrange + 7, 21),
        (base_npz, "r", f"OO_C50-90_over_ppRef__n1__{tt}__{{jk}}", ROOT.kGreen + 2,  22),
    ]
    render_5col_results_overview([
        ("n = 1, p_{T}^{ch} > 0.5 GeV", (0.82, 1.38), rat_cent("T0p5")),
        ("n = 1, p_{T}^{ch} > 1.0 GeV", (0.82, 1.38), rat_cent("T1p0")),
        ("n = 1, p_{T}^{ch} > 2.0 GeV", (0.82, 1.38), rat_cent("T2p0")),
    ], "OO / pp", False, "OO / pp Centrality Evolution (5.36 TeV), |#eta_{jet}| < 1.6",
    [("OO 0-30% / pp", ROOT.kRed+1, 20), ("OO 30-50% / pp", ROOT.kOrange+7, 21), ("OO 50-90% / pp", ROOT.kGreen+2, 22)],
    "18a_S6_Results_Ratio_OOoverPp_CentralityEvolution_AllJetBins.pdf", draw_u=True)

    # 18b: Separate OO 0-100% / pp Ratios across track cuts & n=1 vs n=2
    render_5col_results_overview([
        ("Track-p_{T} evolution (n = 1)", (0.82, 1.38), [
            (base_npz, "r", "OO_noCentSel_over_ppRef__n1__T0p5__{jk}", ROOT.kRed + 1,    20),
            (base_npz, "r", "OO_noCentSel_over_ppRef__n1__T1p0__{jk}", ROOT.kOrange + 7, 21),
            (base_npz, "r", "OO_noCentSel_over_ppRef__n1__T2p0__{jk}", ROOT.kGreen + 2,  22),
        ]),
        ("Energy weight n = 1 vs. n = 2", (0.72, 1.50), [
            (base_npz, "r", "OO_noCentSel_over_ppRef__n1__T1p0__{jk}", ROOT.kOrange + 7, 21),
            (base_npz, "r", "OO_noCentSel_over_ppRef__n2__T1p0__{jk}", ROOT.kAzure + 2,  24),
            (base_npz, "r", "OO_noCentSel_over_ppRef__n2__T2p0__{jk}", ROOT.kViolet + 1, 25),
        ]),
    ], "OO / pp", False, "OO 0-100% / pp (5.36 TeV), |#eta_{jet}| < 1.6",
    [("n=1, >0.5 GeV", ROOT.kRed+1, 20), ("n=1, >1.0 GeV", ROOT.kOrange+7, 21), ("n=1, >2.0 GeV", ROOT.kGreen+2, 22),
     ("n=2, >1.0 GeV", ROOT.kAzure+2, 24), ("n=2, >2.0 GeV", ROOT.kViolet+1, 25)],
    "18b_S6_Results_Ratio_OO0to100_over_pp_Separate_AllJetBins.pdf", draw_u=True)

    # 19: Separate Dedicated R_CP^EEC Overview
    render_5col_results_overview([
        ("n = 1, p_{T}^{ch} > 0.5 GeV", (0.82, 1.38), [
            (base_npz, "r", "RCP_C0-30_over_C50-90__n1__T0p5__{jk}",  ROOT.kRed + 1,   20),
            (base_npz, "r", "RCP_C30-50_over_C50-90__n1__T0p5__{jk}", ROOT.kAzure + 2, 24),
        ]),
        ("0-30% / 50-90% (n = 1): >1.0 & >2.0 GeV", (0.82, 1.38), [
            (base_npz, "r", "RCP_C0-30_over_C50-90__n1__T1p0__{jk}", ROOT.kOrange + 7, 21),
            (base_npz, "r", "RCP_C0-30_over_C50-90__n1__T2p0__{jk}", ROOT.kGreen + 2,  22),
        ]),
        ("0-30% / 50-90% (n = 2): >1.0 & >2.0 GeV", (0.72, 1.50), [
            (base_npz, "r", "RCP_C0-30_over_C50-90__n2__T1p0__{jk}", ROOT.kRed + 1,    20),
            (base_npz, "r", "RCP_C0-30_over_C50-90__n2__T2p0__{jk}", ROOT.kViolet + 1, 25),
        ]),
    ], "R_{CP}^{EEC}", False, "Separate OO R_{CP}^{EEC} (5.36 TeV), |#eta_{jet}| < 1.6",
    [("0-30%/50-90% (>0.5 / n=2 >1)", ROOT.kRed+1, 20), ("30-50%/50-90% (>0.5)", ROOT.kAzure+2, 24),
     ("0-30%/50-90% (n=1, >1.0)", ROOT.kOrange+7, 21), ("0-30%/50-90% (n=1, >2.0)", ROOT.kGreen+2, 22),
     ("0-30%/50-90% (n=2, >2.0)", ROOT.kViolet+1, 25)],
    "19_S6_Results_Separate_RCP_AllJetBins.pdf", draw_u=True)

    count += copy_only_s6_standalones()
    return count


def copy_only_s6_standalones() -> int:
    ind_dir = REPO / "figures" / "presentation_individual"
    count = 0
    for src, dst in [
        ("S6_001_Results_JetPtScaling_OO_0to100_n1_T1p0.pdf", "20a_S6_Results_JetPtScaling_OO_0to100_Separate.pdf"),
        ("S6_002_Results_JetPtScaling_pp_n1_T1p0.pdf",        "20b_S6_Results_JetPtScaling_pp.pdf"),
        ("S6_124_Results_Theory_MITHybrid_J40to80_OO0to100_over_pp_T0p5.pdf", "21a_S6_Results_Theory_MITHybrid_OO0to100_Separate_T0p5.pdf"),
        ("S6_125_Results_Theory_MITHybrid_J40to80_OO0to100_over_pp_T2p0.pdf", "21b_S6_Results_Theory_MITHybrid_OO0to100_Separate_T2p0.pdf"),
        ("S6_126_Results_Theory_MITHybrid_J40to80_OOCent0to30_over_pp_T0p5.pdf",  "22a_S6_Results_Theory_MITHybrid_OOCent0to30_T0p5.pdf"),
        ("S6_127_Results_Theory_MITHybrid_J40to80_OOCent0to30_over_pp_T2p0.pdf",  "22b_S6_Results_Theory_MITHybrid_OOCent0to30_T2p0.pdf"),
        ("S6_128_Results_Theory_MITHybrid_J40to80_RCP_0to30_over_50to90_T0p5.pdf","23a_S6_Results_Theory_MITHybrid_RCP_T0p5.pdf"),
        ("S6_129_Results_Theory_MITHybrid_J40to80_RCP_0to30_over_50to90_T2p0.pdf","23b_S6_Results_Theory_MITHybrid_RCP_T2p0.pdf"),
        ("S6_130_Results_SystemSize_AAoverPp_DataOnly_J100to200_OO0to100_Separate_T1p0.pdf", "24a_S6_Results_SystemSize_AAoverPp_DataOnly_OO0to100_Separate_T1p0.pdf"),
        ("S6_131_Results_SystemSize_AAoverPp_DataOnly_J100to200_OO0to100_Separate_T2p0.pdf", "24b_S6_Results_SystemSize_AAoverPp_DataOnly_OO0to100_Separate_T2p0.pdf"),
        ("S6_132_Results_SystemSize_AAoverPp_DataOnly_J100to200_CentralityEvolution_T1p0.pdf", "24c_S6_Results_SystemSize_AAoverPp_DataOnly_CentralityEvolution_T1p0.pdf"),
        ("S6_133_Results_SystemSize_AAoverPp_DataOnly_J100to200_CentralityEvolution_T2p0.pdf", "24d_S6_Results_SystemSize_AAoverPp_DataOnly_CentralityEvolution_T2p0.pdf"),
        ("S6_134_Results_Theory_SCETG_RCP_J100to200_T1p0.pdf",                                 "24e_S6_Results_Theory_SCETG_RCP_J100to200_T1p0.pdf"),
    ]:
        data = (ind_dir / src).read_bytes()
        dst_p = UPD_DIR / dst
        try:
            if dst_p.is_file() and dst_p.stat().st_size == len(data) and dst_p.read_bytes() == data:
                count += 1
                continue
        except OSError:
            pass
        try:
            dst_p.write_bytes(data)
        except OSError:
            tmp_p = UPD_DIR / f".sys.tmp_{os.getpid()}_{dst}"
            tmp_p.write_bytes(data)
            os.replace(tmp_p, dst_p)
        count += 1
    return count


def main() -> None:
    only_s56 = "--only-s56" in sys.argv
    only_copy_s6 = "--only-copy-s6" in sys.argv
    only_s1c = "--only-s1c" in sys.argv
    cis.init_cms_internal_style()
    UPD_DIR.mkdir(parents=True, exist_ok=True)
    if only_copy_s6:
        nc = copy_only_s6_standalones()
        print(f"[Copied S6 standalone overview PDFs] count={nc}", flush=True)
        return
    if only_s1c:
        for pat in ("04_S1_*.pdf", "05a_S1_*.pdf", "05b_S1_*.pdf"):
            for old_f in UPD_DIR.glob(pat):
                if old_f.is_file() and not old_f.name.startswith(".sys."):
                    old_f.unlink()
        n1c = render_stage1_2_overviews()
        print(f"[Updated Stage 1 overview PDFs complete] S1={n1c}", flush=True)
        return
    elif only_s56:
        for pat in ("16*_S5_*.pdf", "17*_S6_*.pdf", "18*_S6_*.pdf", "19*_S6_*.pdf",
                    "20*_S6_*.pdf", "21*_S6_*.pdf", "22*_S6_*.pdf", "23*_S6_*.pdf", "24*_S6_*.pdf"):
            for old_f in UPD_DIR.glob(pat):
                if old_f.is_file() and not old_f.name.startswith(".sys."):
                    old_f.unlink()
    else:
        for old_f in UPD_DIR.iterdir():
            if old_f.is_file() and not old_f.name.startswith(".sys."):
                old_f.unlink()

    base_npz = np.load(CACHE_DIR / "final_signoff_eta1p6_bundle.npz")

    if only_s56:
        n56 = render_stage5_6_overviews(base_npz)
        print(f"[Updated Stage 5-6 overview PDFs complete] S5-6={n56}", flush=True)
    else:
        n12 = render_stage1_2_overviews()
        n34 = render_stage3_4_overviews()
        n56 = render_stage5_6_overviews(base_npz)
        print(f"[Updated presentation_update overview PDFs complete] total={n12+n34+n56} (S1-2={n12}, S3-4={n34}, S5-6={n56})", flush=True)


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
