#!/usr/bin/env python3
"""Render ALL individual Stage 1 (MC weights & detector corrections) and Stage 2
(tracking & pair corrections) figures as standalone single-plot .pdf files
in figures/presentation_individual/ following all 6 new guidelines:
  - CMS Internal thin non-bold style (LineWidth=1, font=42, horizontal bin bars)
  - 'pp' everywhere (never 'ppRef')
  - 0-100% separate (using noPileupFilter for jet-pT data spectrum); centrality evolution excludes 0-100%
  - Each plot in its own individual .pdf file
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
SCRATCH = Path(__file__).resolve().parents[2] / "projected" / "final_signoff_eta1p6"
sys.path.insert(0, str(PRES_DIR))
import cms_internal_style as cis  # noqa: E402

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
IND_DIR = REPO / "figures" / "presentation_individual"
CACHE_DIR = REPO / "projected" / "final_signoff_eta1p6"


def thin_style(obj, color: int, marker: int, msize: float = 0.80, lstyle: int = 1) -> None:
    obj.SetLineColor(color)
    obj.SetLineWidth(1)
    obj.SetLineStyle(lstyle)
    obj.SetMarkerColor(color)
    obj.SetMarkerStyle(marker)
    obj.SetMarkerSize(msize)


# ==============================================================================
# STAGE 1A: MC Event Weights (OO hiBin, OO vz, pp vz) — 3 Individual PDFs
# ==============================================================================
def render_s1_event_weights() -> int:
    fw = ROOT.TFile.Open("/eos/user/j/jvelazqu/HIN/eec-archive/figures/2026-11/OO_pp_MC_eventWeights_20261119/run3_mc_weights.root", "READ")
    specs = [
        ("OO/centrality", "OO_hiBin_stored", "hiBin", (0.0, 180.0), (4e-4, 2e-1), "OO (5.36 TeV)", "OO Data", "PYTHIA+HIJING (before reweight)", "PYTHIA+HIJING (after reweight)", "S1_01_MCWeights_OO_hiBin.pdf"),
        ("OO/vz",         "OO_vz_stored",    "v_{z} (cm)", (-15.0, 15.0), (2e-4, 1.5e-1), "OO (5.36 TeV)", "OO Data", "PYTHIA+HIJING (before reweight)", "PYTHIA+HIJING (after reweight)", "S1_02_MCWeights_OO_vz.pdf"),
        ("pp/vz",         "pp_vz_stored",    "v_{z} (cm)", (-15.0, 15.0), (5e-4, 1.5e-1), "pp (5.36 TeV)", "pp Data", "PYTHIA8 (before reweight)", "PYTHIA8 (after reweight)", "S1_03_MCWeights_pp_vz.pdf"),
    ]
    count = 0
    for dpath, rprefix, xtitle, (xlo, xhi), (ylo, yhi), sys_txt, l_dat, l_bef, l_aft, out_name in specs:
        d = fw.GetDirectory(dpath)
        h_dat = d.Get("data_normalized").Clone(f"hd_{out_name}"); h_dat.SetDirectory(0)
        h_bef = d.Get("mc_before_normalized").Clone(f"hb_{out_name}"); h_bef.SetDirectory(0)
        h_aft = d.Get("mc_stored_normalized").Clone(f"ha_{out_name}"); h_aft.SetDirectory(0)
        if dpath == "OO/centrality":
            # Stored TH1Ds have fXbins on [0, 90] (centrality %); rebuild uniform TH1D on hiBin [0, 180]
            def to_hibin(src: ROOT.TH1, nm: str) -> ROOT.TH1D:
                nb_h = src.GetNbinsX()
                out_h = ROOT.TH1D(nm, "", nb_h, 0.0, 180.0)
                out_h.SetDirectory(0)
                for b_i in range(1, nb_h + 1):
                    out_h.SetBinContent(b_i, src.GetBinContent(b_i))
                    out_h.SetBinError(b_i, src.GetBinError(b_i))
                return out_h
            h_dat = to_hibin(h_dat, f"hd_hb_{out_name}")
            h_bef = to_hibin(h_bef, f"hb_hb_{out_name}")
            h_aft = to_hibin(h_aft, f"ha_hb_{out_name}")
        r_bef = d.Get(f"{rprefix}_ratio_before").Clone(f"rb_{out_name}")
        r_aft = d.Get(f"{rprefix}_ratio_after").Clone(f"ra_{out_name}")

        thin_style(h_dat, ROOT.kRed + 1, 20, 0.72)
        thin_style(h_bef, ROOT.kAzure + 2, 24, 0.72)
        thin_style(h_aft, ROOT.kGreen + 2, 22, 0.78)
        thin_style(r_bef, ROOT.kAzure + 2, 24, 0.72)
        thin_style(r_aft, ROOT.kGreen + 2, 22, 0.78)

        c, pup, pdn = cis.make_split_canvas(f"c_{out_name}", logx=False, logy_top=True)
        pup.cd()
        fru = ROOT.TH1D(f"fru_{out_name}", "", 100, xlo, xhi)
        cis.style_frame(fru, "", "Normalized distribution", is_split_top=True)
        fru.SetMinimum(ylo); fru.SetMaximum(yhi); fru.Draw("AXIS")
        h_dat.Draw("P E1 SAME")
        h_bef.Draw("P E1 SAME")
        h_aft.Draw("P E1 SAME")

        leg_coords = (0.28, 0.65, 0.90, 0.86) if dpath == "OO/centrality" else (0.27, 0.08, 0.89, 0.30)
        leg = cis.make_legend(*leg_coords, tsize=0.042)
        leg.AddEntry(h_dat, l_dat, "pl")
        leg.AddEntry(h_bef, l_bef, "pl")
        leg.AddEntry(h_aft, l_aft, "pl")
        leg.Draw()
        cis.draw_cms_header(pup, sys_txt, is_split_top=True)
        pup.RedrawAxis()

        pdn.cd()
        frd = ROOT.TH1D(f"frd_{out_name}", "", 100, xlo, xhi)
        cis.style_frame(frd, xtitle, "MC / Data", is_split_bot=True)
        frd.SetMinimum(0.05); frd.SetMaximum(1.75); frd.Draw("AXIS")
        lines = cis.draw_unity_and_grid(xlo, xhi, 0.05, 1.75)
        r_bef.Draw("P SAME")
        r_aft.Draw("P SAME")
        pdn.RedrawAxis()

        cis.save_pdf(c, IND_DIR, out_name)
        count += 1
    fw.Close()
    return count


# ==============================================================================
# STAGE 1B: MC Jet-pT Spectrum Reweighting (w_gen) — 5 Individual PDFs
# (OO 0-100% NoPileupFilter separate; OO 0-30%, 30-50%, 50-90%; pp)
# ==============================================================================
def render_s1_jetpt_weights() -> int:
    edges = array("d", [20.0, 30.0, 40.0, 60.0, 80.0, 100.0, 140.0, 200.0, 300.0, 500.0])
    nb = len(edges) - 1

    specs = [
        ("oo0100", "OO (5.36 TeV)", "Cent: 0-100% (no pileup filter), |#eta_{jet}| < 1.6",
         REPO / "projected/DATA/OO_DATA_lowpt05_eta1p6_noPileupFilter_noCentSel_n1_projected.root", "C0",
         REPO / "projected/MC_responses_signal_noCentSel/OO_lowpt_wgen_pythiaPrior_n1.root", "C0",
         REPO / "projected/MC_responses_signal_noCentSel/OO_lowpt_wgen_dataMatched_n1.root", "C0",
         "OO Data", "PYTHIA+HIJING (before w_{gen})", "PYTHIA+HIJING (after w_{gen})",
         "S1_04_MCWeights_JetPt_OO_0to100_noPileupFilter.pdf"),
        ("oo030", "OO (5.36 TeV)", "Cent: 0-30%, |#eta_{jet}| < 1.6",
         REPO / "projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n1_projected.root", "C0",
         REPO / "projected/MC_responses_signal/OO_lowpt_wgen_pythiaPrior_n1.root", "C0",
         REPO / "projected/MC_responses_signal/OO_lowpt_wgen_dataMatched_n1.root", "C0",
         "OO Data (0-30%)", "PYTHIA+HIJING (before w_{gen})", "PYTHIA+HIJING (after w_{gen})",
         "S1_05_MCWeights_JetPt_OO_Cent0to30.pdf"),
        ("oo3050", "OO (5.36 TeV)", "Cent: 30-50%, |#eta_{jet}| < 1.6",
         REPO / "projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n1_projected.root", "C1",
         REPO / "projected/MC_responses_signal/OO_lowpt_wgen_pythiaPrior_n1.root", "C1",
         REPO / "projected/MC_responses_signal/OO_lowpt_wgen_dataMatched_n1.root", "C1",
         "OO Data (30-50%)", "PYTHIA+HIJING (before w_{gen})", "PYTHIA+HIJING (after w_{gen})",
         "S1_06_MCWeights_JetPt_OO_Cent30to50.pdf"),
        ("oo5090", "OO (5.36 TeV)", "Cent: 50-90%, |#eta_{jet}| < 1.6",
         REPO / "projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n1_projected.root", "C2",
         REPO / "projected/MC_responses_signal/OO_lowpt_wgen_pythiaPrior_n1.root", "C2",
         REPO / "projected/MC_responses_signal/OO_lowpt_wgen_dataMatched_n1.root", "C2",
         "OO Data (50-90%)", "PYTHIA+HIJING (before w_{gen})", "PYTHIA+HIJING (after w_{gen})",
         "S1_07_MCWeights_JetPt_OO_Cent50to90.pdf"),
        ("pp", "pp (5.36 TeV)", "Inclusive, |#eta_{jet}| < 1.6",
         REPO / "projected/DATA/pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n1_projected.root", "C0",
         REPO / "projected/MC_responses_signal/pp_lowpt_wgen_pythiaPrior_n1.root", "C0",
         REPO / "projected/MC_responses_signal/pp_lowpt_wgen_dataMatched_n1.root", "C0",
         "pp Data", "PYTHIA8 (before w_{gen})", "PYTHIA8 (after w_{gen})",
         "S1_08_MCWeights_JetPt_pp.pdf"),
    ]

    def load_jpt(fp: Path, ctag: str, nm: str) -> ROOT.TH1D:
        f = ROOT.TFile.Open(str(fp), "READ")
        src = f.Get(f"inclusiveJet/inclusiveJetPt_{ctag}")
        hr = src.Rebin(nb, nm, edges)
        hr.SetDirectory(0)
        f.Close()
        hr.Scale(1.0, "width")
        ig = hr.Integral(hr.FindBin(30.1), hr.FindBin(299.9), "width")
        if ig > 0:
            hr.Scale(1.0 / ig)
        return hr

    count = 0
    for tag, sys_txt, sel_txt, pd, cd, pu, cu, pw, cw, ld, lu, lw, out_name in specs:
        hd = load_jpt(pd, cd, f"hd_{tag}")
        hu = load_jpt(pu, cu, f"hu_{tag}")
        hw = load_jpt(pw, cw, f"hw_{tag}")
        thin_style(hd, ROOT.kRed + 1, 20, 0.85)
        thin_style(hu, ROOT.kAzure + 2, 24, 0.85)
        thin_style(hw, ROOT.kGreen + 2, 22, 0.90)

        ru = hu.Clone(f"ru_{tag}"); ru.Divide(hd)
        rw = hw.Clone(f"rw_{tag}"); rw.Divide(hd)
        thin_style(ru, ROOT.kAzure + 2, 24, 0.85)
        thin_style(rw, ROOT.kGreen + 2, 22, 0.90)

        c, pup, pdn = cis.make_split_canvas(f"c_{tag}", logx=False, logy_top=True)
        pup.cd()
        fru = ROOT.TH1D(f"fru_{tag}", "", nb, edges)
        cis.style_frame(fru, "", "Normalized dN_{jet} / dp_{T,jet} (GeV^{-1})", is_split_top=True)
        fru.SetMinimum(max(min(hd.GetMinimum(0), hw.GetMinimum(0)) * 0.35, 1e-8))
        fru.SetMaximum(max(hd.GetMaximum(), hu.GetMaximum()) * 6.0)
        fru.Draw("AXIS")
        hd.Draw("P E1 SAME"); hu.Draw("P E1 SAME"); hw.Draw("P E1 SAME")

        t1 = cis.draw_label(0.36, 0.81, sel_txt, size=0.043)
        leg = cis.make_legend(0.35, 0.56, 0.92, 0.78, tsize=0.043)
        leg.AddEntry(hd, ld, "pl")
        leg.AddEntry(hu, lu, "pl")
        leg.AddEntry(hw, lw, "pl")
        leg.Draw()
        cis.draw_cms_header(pup, sys_txt, is_split_top=True)
        pup.RedrawAxis()

        pdn.cd()
        frd = ROOT.TH1D(f"frd_{tag}", "", nb, edges)
        cis.style_frame(frd, "p_{T,jet} (GeV)", "MC / Data", is_split_bot=True)
        frd.SetMinimum(0.52); frd.SetMaximum(1.48); frd.Draw("AXIS")
        lines = cis.draw_unity_and_grid(xlo if 'xlo' in locals() else 20.0, xhi if 'xhi' in locals() else 500.0, 0.52, 1.48)
        ru.Draw("P E1 SAME"); rw.Draw("P E1 SAME")
        pdn.RedrawAxis()

        cis.save_pdf(c, IND_DIR, out_name)
        count += 1
    return count


# ==============================================================================
# STAGE 1C: Detector Corrections (L2Relative JEC, JES mu, JER sigma) — Individual PDFs
# ==============================================================================
def render_s1_detector_corrections() -> int:
    npz = np.load(CACHE_DIR / "final_signoff_eta1p6_bundle.npz")
    summary = json.loads((CACHE_DIR / "final_signoff_eta1p6_summary.json").read_text())
    count = 0

    # 1) Sole OO JEC Factor L2Relative_AK4PF_OO_V1.txt
    pt_raw = npz["oo_l2rel_pt_raw_grid"]
    cm = npz["oo_l2rel_c_mean"]
    cs = npz["oo_l2rel_c_eta_std"]
    m = (pt_raw >= 20.0) & (pt_raw <= 400.0)
    pts, cm, cs = pt_raw[m], cm[m], cs[m]

    c = cis.make_single_canvas("c_l2rel", logx=True, logy=False)
    fr = ROOT.TH1D("fr_l2", "", 100, 20.0, 400.0)
    cis.style_frame(fr, "p_{T,jet}^{raw} (GeV)", "JEC factor C_{L2Rel}(p_{T,jet}^{raw})")
    fr.SetMinimum(0.96); fr.SetMaximum(1.20)
    fr.GetXaxis().SetMoreLogLabels(True); fr.GetXaxis().SetNoExponent(True)
    fr.Draw("AXIS")
    gb = ROOT.TGraphErrors(len(pts))
    gl = ROOT.TGraph(len(pts))
    for i, (x, y, ey) in enumerate(zip(pts, cm, cs)):
        gb.SetPoint(i, float(x), float(y)); gb.SetPointError(i, 0.0, float(ey))
        gl.SetPoint(i, float(x), float(y))
    gb.SetFillColorAlpha(ROOT.kAzure + 1, 0.30); gb.SetLineWidth(0)
    gl.SetLineColor(ROOT.kAzure + 2); gl.SetLineWidth(1)
    lines = cis.draw_unity_and_grid(20.0, 400.0, 0.96, 1.20, step=0.05)
    gb.Draw("3 SAME"); gl.Draw("L SAME")
    t1 = cis.draw_label(0.28, 0.83, "anti-k_{T} R = 0.4 PF jets, |#eta_{jet}| < 1.6", size=0.036)
    leg = cis.make_legend(0.27, 0.66, 0.91, 0.80, tsize=0.036)
    leg.AddEntry(gl, "L2Relative_AK4PF_OO_V1.txt (mean)", "l")
    leg.AddEntry(gb, "|#eta_{jet}| < 1.6 #eta-spread (#pm 1#sigma_{#eta})", "f")
    leg.Draw()
    cis.draw_cms_header(c, "OO (5.36 TeV)")
    c.RedrawAxis()
    cis.save_pdf(c, IND_DIR, "S1_09_DetectorCorr_OO_L2Relative_JEC_Factor.pdf")
    count += 1

    # 2) Individual JES (mu) and JER (sigma) plots per centrality class + 0-100% + pp (20..500 GeV)
    f_oo = ROOT.TFile.Open(str(SCRATCH / "jetQA_20to500_numerical_OO.root"), "READ")
    f_pp = ROOT.TFile.Open(str(SCRATCH / "jetQA_20to500_numerical_pp.root"), "READ")

    def draw_x20_tick(pad: ROOT.TVirtualPad, frame: ROOT.TH1) -> ROOT.TLatex:
        pad.cd()
        lat = ROOT.TLatex()
        lat.SetNDC()
        lat.SetTextFont(42)
        lat.SetTextSize(frame.GetXaxis().GetLabelSize())
        lat.SetTextAlign(23)
        y_ndc = pad.GetBottomMargin() - frame.GetXaxis().GetLabelOffset() - 0.008
        lat.DrawLatex(pad.GetLeftMargin(), y_ndc, "20")
        return lat

    qa_specs = [
        (f_oo.GetDirectory("OO_integrated_0_100"), "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-100%", ROOT.kRed + 1,    20, "OO_0to100",     10, 19),
        (f_oo.GetDirectory("OO_C0_30"),            "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-30%",  ROOT.kRed + 1,    20, "OO_Cent0to30",  11, 15),
        (f_oo.GetDirectory("OO_C30_50"),           "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 30-50%", ROOT.kOrange + 7, 21, "OO_Cent30to50", 12, 16),
        (f_oo.GetDirectory("OO_C50_90"),           "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 50-90%", ROOT.kGreen + 2,  22, "OO_Cent50to90", 13, 17),
        (f_pp.GetDirectory("pp_inclusive"),        "pp Simulation (5.36 TeV)", "PYTHIA8, Inclusive",          ROOT.kAzure + 2,  20, "pp",            14, 18),
    ]
    for d, sys_txt, sel_txt, col, mk, ctag, idx_mu, idx_sig in qa_specs:
        h_mu = d.Get("mu_native_fit_summary").Clone(f"hmu_{ctag}"); h_mu.SetDirectory(0)
        h_sg = d.Get("sigma_native_fit_summary").Clone(f"hsg_{ctag}"); h_sg.SetDirectory(0)
        thin_style(h_mu, col, mk, 0.72)
        thin_style(h_sg, col, mk, 0.72)

        # JES
        cm_c = cis.make_single_canvas(f"c_mu_{ctag}", logx=False, logy=False)
        frm = ROOT.TH1D(f"frm_{ctag}", "", 100, 20.0, 500.0)
        cis.style_frame(frm, "p_{T,jet}^{gen} (GeV)", "#mu(p_{T,jet}^{reco} / p_{T,jet}^{gen})")
        frm.SetMinimum(0.90); frm.SetMaximum(1.10); frm.Draw("AXIS")
        lm = cis.draw_unity_and_grid(20.0, 500.0, 0.90, 1.10, step=0.05)
        h_mu.Draw("P E1 SAME")
        t1 = cis.draw_label(0.22, 0.84, sel_txt, size=0.037)
        t2 = cis.draw_label(0.22, 0.78, "anti-k_{T} R = 0.4 PF jets, |#eta_{jet}| < 1.6", size=0.036)
        tx1 = draw_x20_tick(cm_c, frm)
        cis.draw_cms_header(cm_c, sys_txt)
        cm_c.RedrawAxis()
        cis.save_pdf(cm_c, IND_DIR, f"S1_{idx_mu:02d}_DetectorCorr_JES_{ctag}.pdf")
        count += 1

        # JER
        cs_c = cis.make_single_canvas(f"c_sg_{ctag}", logx=False, logy=False)
        frs = ROOT.TH1D(f"frs_{ctag}", "", 100, 20.0, 500.0)
        cis.style_frame(frs, "p_{T,jet}^{gen} (GeV)", "#sigma(p_{T,jet}^{reco} / p_{T,jet}^{gen})")
        frs.SetMinimum(0.0); frs.SetMaximum(0.32); frs.Draw("AXIS")
        ls_g = cis.draw_unity_and_grid(20.0, 500.0, 0.0, 0.32, step=0.05, draw_unity=False)
        h_sg.Draw("P E1 SAME")
        t3 = cis.draw_label(0.22, 0.84, sel_txt, size=0.037)
        t4 = cis.draw_label(0.22, 0.78, "anti-k_{T} R = 0.4 PF jets, |#eta_{jet}| < 1.6", size=0.036)
        tx2 = draw_x20_tick(cs_c, frs)
        cis.draw_cms_header(cs_c, sys_txt)
        cs_c.RedrawAxis()
        cis.save_pdf(cs_c, IND_DIR, f"S1_{idx_sig:02d}_DetectorCorr_JER_{ctag}.pdf")
        count += 1

    f_oo.Close(); f_pp.Close()
    return count


# ==============================================================================
# STAGE 2A: Single-Track Efficiency Closure (pT, eta, phi) — 12 Individual PDFs
# ==============================================================================
def render_s2_single_track_closure() -> int:
    ft = ROOT.TFile.Open(str(REPO / "figures/closure/tracking_JussiStyle_v2/numerical/numerical.root"), "READ")
    sys_defs = [
        ("OO_C0_30",  "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-30%",  "OO_Cent0to30"),
        ("OO_C30_50", "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 30-50%", "OO_Cent30to50"),
        ("OO_C50_90", "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 50-90%", "OO_Cent50to90"),
        ("pp",        "pp Simulation (5.36 TeV)", "PYTHIA8, Inclusive",          "pp"),
    ]
    var_defs = [
        ("trackPt",  "p_{T}^{trk} (GeV)", "dN / dp_{T}^{trk} (GeV^{-1})", (0.0, 50.0), True,  "inclusive tracks"),
        ("trackEta", "#eta_{trk}",        "dN / d#eta_{trk}",             (-2.5, 2.5), False, "2 < p_{T}^{trk} < 3 GeV"),
        ("trackPhi", "#phi_{trk}",        "dN / d#phi_{trk}",             (-3.2, 3.2), False, "2 < p_{T}^{trk} < 3 GeV"),
    ]
    idx = 1
    count = 0
    for spref, sys_txt, sel_txt, ctag in sys_defs:
        for vkey, xtit, ytit, (xlo, xhi), logy, kintxt in var_defs:
            d = ft.GetDirectory(f"{spref}_{vkey}")
            hg = d.Get("generated").Clone(f"hg_{spref}_{vkey}"); hg.SetDirectory(0)
            hc = d.Get("reconstructed_corrected").Clone(f"hc_{spref}_{vkey}"); hc.SetDirectory(0)
            hu = d.Get("reconstructed_uncorrected").Clone(f"hu_{spref}_{vkey}"); hu.SetDirectory(0)
            rc = d.Get("corrected_over_gen").Clone(f"rc_{spref}_{vkey}")
            ru = d.Get("uncorrected_over_gen").Clone(f"ru_{spref}_{vkey}")

            thin_style(hg, ROOT.kGray + 2, 21, 0.72)
            thin_style(hc, ROOT.kRed + 1, 20, 0.75)
            thin_style(hu, ROOT.kAzure + 2, 24, 0.75)
            thin_style(rc, ROOT.kRed + 1, 20, 0.75)
            thin_style(ru, ROOT.kAzure + 2, 24, 0.75)

            c, pup, pdn = cis.make_split_canvas(f"c_trk_{idx}", logx=False, logy_top=logy)
            pup.cd()
            fru = ROOT.TH1D(f"fru_trk_{idx}", "", 100, xlo, xhi)
            cis.style_frame(fru, "", ytit, is_split_top=True)
            if logy:
                fru.SetMinimum(max(hg.GetMinimum(0) * 0.4, 1.0))
                fru.SetMaximum(hg.GetMaximum() * 15.0)
            else:
                fru.SetMinimum(0.0)
                fru.SetMaximum(max(hg.GetMaximum(), hc.GetMaximum()) * 1.65)
            fru.Draw("AXIS")
            hg.Draw("P E1 SAME"); hu.Draw("P E1 SAME"); hc.Draw("P E1 SAME")

            t1 = cis.draw_label(0.20, 0.81, sel_txt, size=0.042)
            t2 = cis.draw_label(0.20, 0.74, kintxt, size=0.040)
            leg = cis.make_legend(0.56, 0.62, 0.92, 0.85, tsize=0.041)
            leg.AddEntry(hg, "Gen. particles", "pl")
            leg.AddEntry(hc, "Corr. tracks", "pl")
            leg.AddEntry(hu, "Reco. tracks", "pl")
            leg.Draw()
            cis.draw_cms_header(pup, sys_txt, is_split_top=True)
            pup.RedrawAxis()

            pdn.cd()
            frd = ROOT.TH1D(f"frd_trk_{idx}", "", 100, xlo, xhi)
            cis.style_frame(frd, xtit, "Reco / Gen", is_split_bot=True)
            frd.SetMinimum(0.45); frd.SetMaximum(1.35); frd.Draw("AXIS")
            lines = cis.draw_unity_and_grid(xlo, xhi, 0.45, 1.35, step=0.2)
            ru.Draw("P SAME"); rc.Draw("P SAME")
            pdn.RedrawAxis()

            cis.save_pdf(c, IND_DIR, f"S2_{idx:02d}_Tracking_SingleTrack_{vkey}_{ctag}.pdf")
            idx += 1
            count += 1
    ft.Close()
    return count


# ==============================================================================
# STAGE 2B: 2-Track Pair Efficiency Curves & Before/After EEC Closure — Individual PDFs
# (0-100% separate; Centrality overlay excludes 0-100% per Guideline #1!)
# ==============================================================================
def render_s2_pair_efficiency_and_closure() -> int:
    f_oo = ROOT.TFile.Open(str(REPO / "figures/pairEfficiency/lowpt_weighted/tables/trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root"), "READ")
    f_pp = ROOT.TFile.Open(str(REPO / "figures/pairEfficiency/lowpt_weighted/tables/trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root"), "READ")

    idx = 13
    count = 0

    for slice_tag, ptt_lbl, pta_lbl, sname in [
        ("T6A4", "6.0 < p_{T,t} < 8.0 GeV", "3.0 < p_{T,a} < 4.0 GeV", "HighPt"),
        ("T3A0", "2.0 < p_{T,t} < 3.0 GeV", "0.5 < p_{T,a} < 1.0 GeV", "LowPt"),
    ]:
        # Individual per-class plots + separate 0-100%
        c_defs = [
            (f_pp, f"trackPairEfficiencyCorrection_C0{slice_tag}",          "pp Simulation (5.36 TeV)", "PYTHIA8, Inclusive",          ROOT.kBlack,      20, "pp"),
            (f_oo, f"trackPairEfficiencyCorrection_C0{slice_tag}",          "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-30%",  ROOT.kRed + 1,    20, "OO_Cent0to30"),
            (f_oo, f"trackPairEfficiencyCorrection_C1{slice_tag}",          "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 30-50%", ROOT.kOrange + 7, 21, "OO_Cent30to50"),
            (f_oo, f"trackPairEfficiencyCorrection_C2{slice_tag}",          "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 50-90%", ROOT.kGreen + 2,  22, "OO_Cent50to90"),
            (f_oo, f"trackPairEfficiencyCorrection_CIntegrated{slice_tag}", "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-100%", ROOT.kAzure + 2,  20, "OO_0to100_Separate"),
        ]
        built_graphs = []
        for fp, hnm, sys_txt, sel_txt, col, mk, ctag in c_defs:
            h = fp.Get(hnm)
            m = fp.Get(hnm + "_valid")
            g = ROOT.TGraphAsymmErrors()
            for b in range(1, h.GetNbinsX() + 1):
                v = h.GetBinContent(b)
                if m.GetBinContent(b) > 0 and math.isfinite(v) and v > 0 and h.GetBinCenter(b) >= 0.004:
                    xlo = h.GetBinLowEdge(b)
                    xhi = xlo + h.GetBinWidth(b)
                    xc = math.sqrt(xlo * xhi)
                    ip = g.GetN()
                    g.SetPoint(ip, xc, v)
                    g.SetPointError(ip, xc - xlo, xhi - xc, 0.0, 0.0)
            thin_style(g, col, mk, 0.82)
            built_graphs.append((ctag, sel_txt, g))

            c = cis.make_single_canvas(f"c_pair_{idx}", logx=True, logy=False)
            fr = ROOT.TH1D(f"fr_pair_{idx}", "", 100, 0.004, 0.8)
            cis.style_frame(fr, "#DeltaR", "Reco pair yield / Gen pair yield")
            fr.SetMinimum(0.45); fr.SetMaximum(1.40); fr.Draw("AXIS")
            lines = cis.draw_unity_and_grid(0.004, 0.8, 0.45, 1.40, step=0.2)
            g.Draw("P E1 SAME")
            t1 = cis.draw_label(0.20, 0.83, sel_txt, size=0.036)
            t2 = cis.draw_label(0.20, 0.77, f"{ptt_lbl}, {pta_lbl}", size=0.035)
            leg = cis.make_legend(0.20, 0.67, 0.62, 0.74, tsize=0.036)
            leg.AddEntry(g, "Pair efficiency ratio", "pl")
            leg.Draw()
            cis.draw_cms_header(c, sys_txt)
            c.RedrawAxis()
            cis.save_pdf(c, IND_DIR, f"S2_{idx:02d}_PairCorr_2TrackEff_{sname}_{ctag}.pdf")
            idx += 1
            count += 1

        # Centrality Evolution Overlay (EXCLUDES 0-100% per Guideline #1!)
        c_ov = cis.make_single_canvas(f"c_pairov_{idx}", logx=True, logy=False)
        frov = ROOT.TH1D(f"frov_{idx}", "", 100, 0.004, 0.8)
        cis.style_frame(frov, "#DeltaR", "Reco pair yield / Gen pair yield")
        frov.SetMinimum(0.45); frov.SetMaximum(1.40); frov.Draw("AXIS")
        lines = cis.draw_unity_and_grid(0.004, 0.8, 0.45, 1.40, step=0.2)
        leg_ov = cis.make_legend(0.50, 0.19, 0.91, 0.44, tsize=0.036)
        ov_lbls = {"pp": "pp (PYTHIA8)", "OO_Cent0to30": "OO 0-30%", "OO_Cent30to50": "OO 30-50%", "OO_Cent50to90": "OO 50-90%"}
        for ctag, _, g in built_graphs[:4]:  # Only pp, 0-30%, 30-50%, 50-90% — NO 0-100%!
            g.Draw("P E1 SAME")
            leg_ov.AddEntry(g, ov_lbls[ctag], "pl")
        leg_ov.Draw()
        t1 = cis.draw_label(0.20, 0.83, ptt_lbl, size=0.036)
        t2 = cis.draw_label(0.20, 0.77, pta_lbl, size=0.036)
        cis.draw_cms_header(c_ov, "OO & pp Simulation (5.36 TeV)")
        c_ov.RedrawAxis()
        cis.save_pdf(c_ov, IND_DIR, f"S2_{idx:02d}_PairCorr_2TrackEff_{sname}_CentralityEvolution.pdf")
        idx += 1
        count += 1

    f_oo.Close(); f_pp.Close()

    # Before/After Pair-Efficiency EEC Closure — Individual single-panel PDFs per centrality & jet-pT bin!
    base_ba = REPO / "figures/closure/tracking_pair_before_after_20261128_v1"
    f_ba_oo = ROOT.TFile.Open(str(base_ba / "OO_curves.root"), "READ")
    f_ba_pp = ROOT.TFile.Open(str(base_ba / "pp_preliminary/pp_curves.root"), "READ")

    ba_sys = [
        (f_ba_oo, "OO_R04_{jb}_1_C0_30",     "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-30%",  "OO_Cent0to30"),
        (f_ba_oo, "OO_R04_{jb}_1_C30_50",    "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 30-50%", "OO_Cent30to50"),
        (f_ba_oo, "OO_R04_{jb}_1_C50_90",    "OO Simulation (5.36 TeV)", "PYTHIA+HIJING, Cent: 50-90%", "OO_Cent50to90"),
        (f_ba_pp, "pp_R04_{jb}_1_inclusive", "pp Simulation (5.36 TeV)", "PYTHIA8, Inclusive",          "pp"),
    ]
    ba_jets = [
        (4, "40 < p_{T,jet} < 80 GeV",   "J40to80"),
        (5, "80 < p_{T,jet} < 120 GeV",  "J80to120"),
        (6, "120 < p_{T,jet} < 160 GeV", "J120to160"),
    ]
    for fp, dtmpl, sys_txt, sel_txt, ctag in ba_sys:
        for jb, jlbl, jtag in ba_jets:
            d = fp.GetDirectory(dtmpl.format(jb=jb))
            hG = d.Get("gen").Clone(f"hG_{idx}"); hG.SetDirectory(0)
            hS = d.Get("single").Clone(f"hS_{idx}"); hS.SetDirectory(0)
            hP = d.Get("pair").Clone(f"hP_{idx}"); hP.SetDirectory(0)
            rS = d.Get("single_over_gen").Clone(f"rS_{idx}")
            rP = d.Get("pair_over_gen").Clone(f"rP_{idx}")

            b1 = hG.GetXaxis().FindBin(0.008 + 1e-5)
            b2 = hG.GetXaxis().FindBin(0.39 - 1e-5)
            gn = hG.Integral(b1, b2, "width")
            if gn > 0:
                for h in (hG, hS, hP): h.Scale(1.0 / gn)

            thin_style(hG, ROOT.kBlack, 21, 0.78)
            thin_style(hS, ROOT.kRed + 1, 24, 0.82)
            thin_style(hP, ROOT.kAzure + 2, 20, 0.82)
            thin_style(rS, ROOT.kRed + 1, 24, 0.82)
            thin_style(rP, ROOT.kAzure + 2, 20, 0.82)

            c, pup, pdn = cis.make_split_canvas(f"c_ba_{idx}", logx=True, logy_top=True)
            pup.cd()
            fru = ROOT.TH1D(f"fru_ba_{idx}", "", 100, 0.008, 0.39)
            cis.style_frame(fru, "", "EEC", is_split_top=True)
            fru.SetMinimum(0.08); fru.SetMaximum(hG.GetMaximum() * 3.5); fru.Draw("AXIS")
            hG.GetXaxis().SetRangeUser(0.008, 0.39); hS.GetXaxis().SetRangeUser(0.008, 0.39); hP.GetXaxis().SetRangeUser(0.008, 0.39)
            hG.Draw("P E1 SAME"); hS.Draw("P E1 SAME"); hP.Draw("P E1 SAME")

            t1 = cis.draw_label(0.20, 0.36, sel_txt, size=0.041)
            t2 = cis.draw_label(0.20, 0.29, f"{jlbl}, p_{{T}}^{{ch}} > 2.0 GeV, n = 1", size=0.040)
            leg = cis.make_legend(0.20, 0.06, 0.78, 0.26, tsize=0.040)
            leg.AddEntry(hG, "Generated particles", "pl")
            leg.AddEntry(hS, "Tracks: single-track corr.", "pl")
            leg.AddEntry(hP, "Tracks: single + pair corr.", "pl")
            leg.Draw()
            cis.draw_cms_header(pup, sys_txt, is_split_top=True)
            pup.RedrawAxis()

            pdn.cd()
            frd = ROOT.TH1D(f"frd_ba_{idx}", "", 100, 0.008, 0.39)
            cis.style_frame(frd, "#Deltar", "Reco / Gen", is_split_bot=True)
            frd.SetMinimum(0.80); frd.SetMaximum(1.15); frd.Draw("AXIS")
            lines = cis.draw_unity_and_grid(0.008, 0.39, 0.80, 1.15, step=0.1)
            rS.Draw("P SAME"); rP.Draw("P SAME")
            pdn.RedrawAxis()

            cis.save_pdf(c, IND_DIR, f"S2_{idx:02d}_PairCorr_BeforeAfterEEC_{ctag}_{jtag}.pdf")
            idx += 1
            count += 1

    f_ba_oo.Close(); f_ba_pp.Close()
    return count


def main() -> None:
    cis.init_cms_internal_style()
    IND_DIR.mkdir(parents=True, exist_ok=True)
    for p in list(IND_DIR.glob("S1_*.pdf")) + list(IND_DIR.glob("S2_*.pdf")):
        p.unlink()
    n1 = render_s1_event_weights()
    n2 = render_s1_jetpt_weights()
    n3 = render_s1_detector_corrections()
    n4 = render_s2_single_track_closure()
    n5 = render_s2_pair_efficiency_and_closure()
    print(f"[Stages 1-2 individual PDFs complete] total={n1+n2+n3+n4+n5} (S1={n1+n2+n3}, S2={n4+n5})", flush=True)


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
