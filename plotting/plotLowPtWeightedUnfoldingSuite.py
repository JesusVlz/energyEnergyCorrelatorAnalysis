#!/usr/bin/env python3
"""Generate the complete low-pT weighted MC unfolding diagnostic plot suite (PNG ONLY)
under figures/unfolding/lowpt_weighted/, mirroring every figure family in figures/unfolding/:

  - Figure65_68_jetPtUnfolding_{pp_pythia8,OO_cent_50_90,OO_cent_30_50,OO_cent_0_30}.png
      1D jet pT unfolding across [20, 500] GeV with exact new edges [20,30,40,60,80,100,200,300,500]
  - Figure72_2Dresponse_{combined,pp_pythia8,OO_50_90,OO_30_50,OO_0_30}.png  (T3: pT_trk > 2.0 GeV)
    + Figure72_2Dresponse_combined_pTtrk0p5.png                               (T0: pT_trk > 0.5 GeV)
  - Figure73_matrixInversion_{combined,pp_pythia8,OO_50_90,OO_30_50,OO_0_30}.png  (100-200 GeV, T3)
    + Figure73_matrixInversion_combined_40to60_pTtrk0p5.png                        (40-60 GeV, T0)
  - Figure74_EEC_iterations_pp_pythia8.png, Figure75_EEC_iterations_OO_50_90.png,
    Figure76_EEC_iterations_OO_30_50.png,  Figure77_EEC_iterations_OO_0_30.png
      All 6 new analysis jet bins [20-30, 30-40, 40-60, 60-80, 80-100, 100-200] GeV,
      at BOTH T3 (pT_trk > 2.0 GeV) and T0 (pT_trk > 0.5 GeV, *_pTtrk0p5.png)
  - Figure79_splitClosure_chi2_{pp_pythia8,OO_50_90,OO_30_50,OO_0_30}.png
      Independent Half A vs Half B split-sample closure & chi2 vs iteration across all 6 jet bins,
      at BOTH T3 (pT_trk > 2.0 GeV) and T0 (pT_trk > 0.5 GeV, *_pTtrk0p5.png)
"""
from __future__ import annotations

from array import array
import json
import math
import os
from pathlib import Path
import shutil
import sys

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetEndErrorSize(0)
ROOT.gSystem.Load("libRooUnfold")

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
OUT_DIR = REPO / "figures" / "unfolding" / "lowpt_weighted"
ARTIFACT_DIR = Path("/afs/cern.ch/user/j/jvelazqu/.gemini/antigravity/brain/302b69d3-f1c3-4496-9226-02c0d3f785db")

OO_PROJ_DIR = REPO / "projected" / "MC_responses"
PP_PROJ_DIR = REPO / "projected" / "MC_responses"

OO_FULL = OO_PROJ_DIR / "OO_lowpt_wgen_dataMatched_n1.root"
PP_FULL = PP_PROJ_DIR / "pp_lowpt_wgen_dataMatched_n1.root"
OO_HALFA = OO_PROJ_DIR / "OO_lowpt_wgen_dataMatched_halfA_n1.root"
OO_HALFB = OO_PROJ_DIR / "OO_lowpt_wgen_dataMatched_halfB_n1.root"
PP_HALFA = PP_PROJ_DIR / "pp_lowpt_wgen_dataMatched_halfA_n1.root"
PP_HALFB = PP_PROJ_DIR / "pp_lowpt_wgen_dataMatched_halfB_n1.root"

# Exact 32 Delta-r bin edges used by EECHistograms / TrackPairEfficiencyCorrector
DELTA_R_EDGES = [
    0.0, 0.0014720269, 0.0031607401, 0.0050980365, 0.0073205081,
    0.0098701335, 0.0127950706, 0.0161505664, 0.0200000001, 0.0244160809,
    0.0294822206, 0.0352941097, 0.0419615245, 0.0496104007, 0.0583852121,
    0.0684516994, 0.0800000007, 0.0932482429, 0.1084466621, 0.1258823296,
    0.1458845741, 0.1688312029, 0.1951556372, 0.2253550991, 0.2600000030,
    0.2997447300, 0.3453399877, 0.3976469902, 0.4576537241, 0.5264936107,
    0.6054669139, 0.6960652998, 0.8000000119,
]
N_DR = 32

# Unified new JetPtBinEdgesEEC: 5 10 20 30 40 60 80 100 200 300 500 5020
# jbin: 2=[20,30), 3=[30,40), 4=[40,60), 5=[60,80), 6=[80,100), 7=[100,200), 8=[200,300), 9=[300,500)
ANALYSIS_JBINS = [2, 3, 4, 5, 6, 7]
ANALYSIS_JLABELS = [
    "20 < jet p_{T} < 30 GeV",
    "30 < jet p_{T} < 40 GeV",
    "40 < jet p_{T} < 60 GeV",
    "60 < jet p_{T} < 80 GeV",
    "80 < jet p_{T} < 100 GeV",
    "100 < jet p_{T} < 200 GeV",
]

SYSTEMS = [
    {"id": "pp_pythia8", "fig_iter": "Figure74", "title": "Pythia8 (ppRef 5.36 TeV)", "short": "Pythia8", "file": PP_FULL, "fileA": PP_HALFA, "fileB": PP_HALFB, "cent_tag": "C0", "out1d": "pp_pythia8"},
    {"id": "OO_50_90",   "fig_iter": "Figure75", "title": "OO Pythia+Hijing: 50-90%",  "short": "Pythia+Hijing OO: 50-90%", "file": OO_FULL, "fileA": OO_HALFA, "fileB": OO_HALFB, "cent_tag": "C3", "out1d": "OO_cent_50_90"},
    {"id": "OO_30_50",   "fig_iter": "Figure76", "title": "OO Pythia+Hijing: 30-50%",  "short": "Pythia+Hijing OO: 30-50%", "file": OO_FULL, "fileA": OO_HALFA, "fileB": OO_HALFB, "cent_tag": "C2", "out1d": "OO_cent_30_50"},
    {"id": "OO_0_30",    "fig_iter": "Figure77", "title": "OO Pythia+Hijing: 0-30%",   "short": "Pythia+Hijing OO: 0-30%",  "file": OO_FULL, "fileA": OO_HALFA, "fileB": OO_HALFB, "cent_tag": "C1", "out1d": "OO_cent_0_30"},
]


def clean_1d(h: ROOT.TH1) -> None:
    nx = h.GetNbinsX()
    h.SetBinContent(0, 0.0); h.SetBinError(0, 0.0)
    h.SetBinContent(nx + 1, 0.0); h.SetBinError(nx + 1, 0.0)


def clean_2d(h: ROOT.TH2) -> None:
    nx, ny = h.GetNbinsX(), h.GetNbinsY()
    for ix in range(nx + 2):
        h.SetBinContent(ix, 0, 0.0); h.SetBinError(ix, 0, 0.0)
        h.SetBinContent(ix, ny + 1, 0.0); h.SetBinError(ix, ny + 1, 0.0)
    for iy in range(ny + 2):
        h.SetBinContent(0, iy, 0.0); h.SetBinError(0, iy, 0.0)
        h.SetBinContent(nx + 1, iy, 0.0); h.SetBinError(nx + 1, iy, 0.0)


def forward_fold(unfolded_h: ROOT.TH1, resp: ROOT.TH2) -> ROOT.TH1:
    n_reco, n_gen = resp.GetNbinsX(), resp.GetNbinsY()
    folded = unfolded_h.Clone(f"{unfolded_h.GetName()}_Folded")
    folded.Reset()
    for ig in range(1, n_gen + 1):
        rsum = sum(resp.GetBinContent(ir, ig) for ir in range(1, n_reco + 1))
        if rsum <= 0:
            continue
        tc = unfolded_h.GetBinContent(ig)
        te = unfolded_h.GetBinError(ig)
        for ir in range(1, n_reco + 1):
            mc = resp.GetBinContent(ir, ig)
            me = resp.GetBinError(ir, ig)
            if mc <= 0:
                continue
            frac = mc / rsum
            upd = frac * tc
            rel_m = me / mc if mc > 0 else 0.0
            rel_t = te / tc if tc > 0 else 0.0
            eupd = math.hypot(rel_m, rel_t) * upd
            folded.SetBinContent(ir, folded.GetBinContent(ir) + upd)
            folded.SetBinError(ir, math.hypot(folded.GetBinError(ir), eupd))
    return folded


def slice_1d_response_20_500(h_orig: ROOT.TH2, name: str) -> ROOT.TH2D:
    edges = [20.0, 30.0, 40.0, 60.0, 80.0, 100.0, 200.0, 300.0, 500.0]
    arr = array("d", edges)
    nb = len(edges) - 1
    h_new = ROOT.TH2D(name, "", nb, arr, nb, arr)
    h_new.Sumw2()
    for ix in range(1, nb + 1):
        ox = h_orig.GetXaxis().FindBin(0.5 * (edges[ix - 1] + edges[ix]))
        for iy in range(1, nb + 1):
            oy = h_orig.GetYaxis().FindBin(0.5 * (edges[iy - 1] + edges[iy]))
            h_new.SetBinContent(ix, iy, h_orig.GetBinContent(ox, oy))
            h_new.SetBinError(ix, iy, h_orig.GetBinError(ox, oy))
    return h_new


def extract_dr_slice_hist(h_flat: ROOT.TH1, jbin: int, name: str, norm_min: float = 0.005, norm_max: float = 0.40) -> ROOT.TH1D:
    arr = array("d", DELTA_R_EDGES)
    h = ROOT.TH1D(name, "", N_DR, arr)
    h.Sumw2()
    norm_int = 0.0
    for i in range(1, N_DR + 1):
        idx = jbin * N_DR + i
        val = h_flat.GetBinContent(idx)
        c = 0.5 * (DELTA_R_EDGES[i] + DELTA_R_EDGES[i - 1])
        if norm_min <= c <= norm_max:
            norm_int += val
    if norm_int <= 0:
        norm_int = 1.0
    for i in range(1, N_DR + 1):
        idx = jbin * N_DR + i
        w = DELTA_R_EDGES[i] - DELTA_R_EDGES[i - 1]
        val = h_flat.GetBinContent(idx)
        err = h_flat.GetBinError(idx)
        h.SetBinContent(i, (val / w) / norm_int if w > 0 else 0.0)
        h.SetBinError(i, (err / w) / norm_int if w > 0 else 0.0)
    return h


def produce_fig65_68() -> list[str]:
    saved = []
    for cfg in SYSTEMS:
        f = ROOT.TFile.Open(str(cfg["file"]), "READ")
        h_orig = f.Get(f"oneDimensionalJetPtUnfoldingResponse/oneDimensionalJetPtUnfoldingResponse_{cfg['cent_tag']}")
        if not h_orig:
            raise RuntimeError(f"Missing 1D response for {cfg['id']} in {cfg['file']}")
        resp = slice_1d_response_20_500(h_orig, f"resp1d_{cfg['id']}")
        clean_2d(resp)
        h_reco = resp.ProjectionX(f"h_reco_{cfg['id']}")
        h_truth = resp.ProjectionY(f"h_truth_{cfg['id']}")
        roo_resp = ROOT.RooUnfoldResponse(h_reco, h_truth, resp)

        iters = [2, 4, 6, 8, 10]
        colors = [ROOT.kBlue, ROOT.kGreen + 2, ROOT.kMagenta, ROOT.kCyan + 2, ROOT.kOrange + 1]
        lstyles = [1, 2, 7, 9, 5]
        unf_list, fold_list = [], []
        for it in iters:
            ub = ROOT.RooUnfoldBayes(roo_resp, h_reco, it)
            uh = ub.Hunfold().Clone(f"u1d_{cfg['id']}_{it}")
            fh = forward_fold(uh, resp)
            unf_list.append(uh)
            fold_list.append(fh)

        def norm_h(h):
            h.Scale(1.0, "width")
            integ = h.Integral(h.FindBin(20.1), h.FindBin(499.9), "width")
            if integ > 0:
                h.Scale(1.0 / integ)

        norm_h(h_reco); norm_h(h_truth)
        for u in unf_list: norm_h(u)
        for fl in fold_list: norm_h(fl)

        r_reco_t = h_reco.Clone(f"r_rt_{cfg['id']}"); r_reco_t.Divide(h_truth)
        u_rats = [u.Clone(f"ru_{cfg['id']}_{i}") for i, u in enumerate(unf_list)]
        for r in u_rats: r.Divide(h_truth)
        f_rats = [fl.Clone(f"rf_{cfg['id']}_{i}") for i, fl in enumerate(fold_list)]
        for r in f_rats: r.Divide(h_reco)

        c = ROOT.TCanvas(f"c_1d_{cfg['id']}", cfg["title"], 1900, 650)
        c.Divide(3, 1, 0.005, 0.005)
        keep = [resp, h_reco, h_truth, r_reco_t] + unf_list + fold_list + u_rats + f_rats

        # Panel 1: 2D response matrix
        c.cd(1)
        ROOT.gPad.SetLeftMargin(0.14); ROOT.gPad.SetRightMargin(0.14)
        ROOT.gPad.SetTopMargin(0.08); ROOT.gPad.SetBottomMargin(0.13)
        ROOT.gPad.SetLogz(True)
        resp.GetXaxis().SetTitle("Reconstructed jet p_{T} [GeV]")
        resp.GetYaxis().SetTitle("Generator jet p_{T} [GeV]")
        resp.GetXaxis().SetTitleSize(0.045); resp.GetYaxis().SetTitleSize(0.045)
        resp.GetXaxis().SetLabelSize(0.04); resp.GetYaxis().SetLabelSize(0.04)
        resp.GetXaxis().SetTitleOffset(1.15); resp.GetYaxis().SetTitleOffset(1.30)
        resp.Draw("COLZ")
        lat = ROOT.TLatex(); lat.SetNDC(); lat.SetTextFont(62); lat.SetTextSize(0.042)
        lat.DrawLatex(0.16, 0.935, f"1D Jet p_{{T}} Response: {cfg['title']}")
        keep.append(lat)

        line1 = ROOT.TLine(20.0, 1.0, 500.0, 1.0); line1.SetLineStyle(2); line1.SetLineWidth(2)
        keep.append(line1)

        # Panel 2: Unfolded vs Truth
        c.cd(2)
        p2t = ROOT.TPad("p2t", "", 0.0, 0.32, 1.0, 1.0)
        p2b = ROOT.TPad("p2b", "", 0.0, 0.0, 1.0, 0.32)
        p2t.SetTopMargin(0.06); p2t.SetBottomMargin(0.02); p2t.SetLeftMargin(0.15); p2t.SetRightMargin(0.04); p2t.SetLogy(True)
        p2b.SetTopMargin(0.02); p2b.SetBottomMargin(0.28); p2b.SetLeftMargin(0.15); p2b.SetRightMargin(0.04)
        p2t.Draw(); p2b.Draw(); keep.extend([p2t, p2b])
        p2t.cd()
        h_truth.SetLineColor(ROOT.kBlack); h_truth.SetLineWidth(2)
        h_reco.SetLineColor(ROOT.kRed); h_reco.SetLineWidth(2)
        h_truth.GetYaxis().SetTitle("(1/N) dN/dp_{T} [GeV^{-1}]")
        h_truth.GetYaxis().SetTitleSize(0.055); h_truth.GetYaxis().SetLabelSize(0.045)
        h_truth.GetXaxis().SetLabelSize(0)
        h_truth.SetMinimum(max(h_truth.GetMinimum(0) * 0.2, 1e-10))
        h_truth.SetMaximum(h_truth.GetMaximum() * 4.0)
        h_truth.Draw("HIST")
        h_reco.Draw("SAME HIST")
        for u, col, ls in zip(unf_list, colors, lstyles):
            u.SetLineColor(col); u.SetLineStyle(ls); u.SetLineWidth(2); u.Draw("SAME HIST")
        leg2 = ROOT.TLegend(0.42, 0.45, 0.93, 0.90); leg2.SetBorderSize(0); leg2.SetFillStyle(0); leg2.SetTextSize(0.040)
        leg2.AddEntry(ROOT.nullptr, cfg["title"], "")
        leg2.AddEntry(h_truth, "Truth distribution", "l")
        leg2.AddEntry(h_reco, "Measured distribution", "l")
        for it, u in zip(iters, unf_list): leg2.AddEntry(u, f"Unfolded ({it} iter)", "l")
        leg2.Draw(); keep.append(leg2)

        p2b.cd()
        rf2 = ROOT.TH1F(f"rf2_{cfg['id']}", "", 100, 20.0, 500.0)
        rf2.SetMinimum(0.95); rf2.SetMaximum(1.05)
        rf2.GetXaxis().SetTitle("Jet p_{T} [GeV]"); rf2.GetYaxis().SetTitle("Ratio to truth")
        rf2.GetXaxis().SetTitleSize(0.12); rf2.GetYaxis().SetTitleSize(0.11)
        rf2.GetXaxis().SetLabelSize(0.10); rf2.GetYaxis().SetLabelSize(0.09)
        rf2.GetXaxis().SetTitleOffset(1.1); rf2.GetYaxis().SetTitleOffset(0.55)
        rf2.GetYaxis().SetNdivisions(505); rf2.Draw("AXIS"); keep.append(rf2)
        r_reco_t.SetLineColor(ROOT.kRed); r_reco_t.SetLineWidth(2); r_reco_t.Draw("SAME HIST")
        for r, col, ls in zip(u_rats, colors, lstyles):
            r.SetLineColor(col); r.SetLineStyle(ls); r.SetLineWidth(2); r.Draw("SAME HIST")
        line1.Draw()

        # Panel 3: Forward-folded vs Measured
        c.cd(3)
        p3t = ROOT.TPad("p3t", "", 0.0, 0.32, 1.0, 1.0)
        p3b = ROOT.TPad("p3b", "", 0.0, 0.0, 1.0, 0.32)
        p3t.SetTopMargin(0.06); p3t.SetBottomMargin(0.02); p3t.SetLeftMargin(0.15); p3t.SetRightMargin(0.04); p3t.SetLogy(True)
        p3b.SetTopMargin(0.02); p3b.SetBottomMargin(0.28); p3b.SetLeftMargin(0.15); p3b.SetRightMargin(0.04)
        p3t.Draw(); p3b.Draw(); keep.extend([p3t, p3b])
        p3t.cd()
        h_reco_c = h_reco.Clone(f"hr3_{cfg['id']}"); keep.append(h_reco_c)
        h_reco_c.SetLineColor(ROOT.kBlack); h_reco_c.SetLineWidth(2)
        h_reco_c.GetYaxis().SetTitle("(1/N) dN/dp_{T} [GeV^{-1}]")
        h_reco_c.GetYaxis().SetTitleSize(0.055); h_reco_c.GetYaxis().SetLabelSize(0.045)
        h_reco_c.GetXaxis().SetLabelSize(0)
        h_reco_c.SetMinimum(max(h_reco_c.GetMinimum(0) * 0.2, 1e-10))
        h_reco_c.SetMaximum(h_reco_c.GetMaximum() * 4.0)
        h_reco_c.Draw("HIST")
        for fl, col, ls in zip(fold_list, colors, lstyles):
            fl.SetLineColor(col); fl.SetLineStyle(ls); fl.SetLineWidth(2); fl.Draw("SAME HIST")
        leg3 = ROOT.TLegend(0.42, 0.45, 0.93, 0.90); leg3.SetBorderSize(0); leg3.SetFillStyle(0); leg3.SetTextSize(0.040)
        leg3.AddEntry(ROOT.nullptr, cfg["title"], "")
        leg3.AddEntry(h_reco_c, "Measured distribution", "l")
        for it, fl in zip(iters, fold_list): leg3.AddEntry(fl, f"Forward folded ({it} iter)", "l")
        leg3.Draw(); keep.append(leg3)

        p3b.cd()
        rf3 = ROOT.TH1F(f"rf3_{cfg['id']}", "", 100, 20.0, 500.0)
        rf3.SetMinimum(0.95); rf3.SetMaximum(1.05)
        rf3.GetXaxis().SetTitle("Jet p_{T} [GeV]"); rf3.GetYaxis().SetTitle("Ratio to measured")
        rf3.GetXaxis().SetTitleSize(0.12); rf3.GetYaxis().SetTitleSize(0.11)
        rf3.GetXaxis().SetLabelSize(0.10); rf3.GetYaxis().SetLabelSize(0.09)
        rf3.GetXaxis().SetTitleOffset(1.1); rf3.GetYaxis().SetTitleOffset(0.55)
        rf3.GetYaxis().SetNdivisions(505); rf3.Draw("AXIS"); keep.append(rf3)
        for r, col, ls in zip(f_rats, colors, lstyles):
            r.SetLineColor(col); r.SetLineStyle(ls); r.SetLineWidth(2); r.Draw("SAME HIST")
        line1.Draw()

        out_png = OUT_DIR / f"Figure65_68_jetPtUnfolding_{cfg['out1d']}.png"
        c.SaveAs(str(out_png))
        saved.append(str(out_png))
        f.Close()
    return saved


def produce_fig72(trk_idx: int, trk_label: str, suffix: str = "", draw_indiv: bool = True) -> list[str]:
    saved = []
    hists = []
    files = []
    for cfg in SYSTEMS:
        f = ROOT.TFile.Open(str(cfg["file"]), "READ")
        files.append(f)
        tag = f"{cfg['cent_tag']}T{trk_idx}"
        h = f.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{tag}")
        if not h:
            raise RuntimeError(f"Missing 2D response {tag} in {cfg['file']}")
        hc = h.Clone(f"h72_{cfg['id']}_{tag}")
        hc.SetDirectory(0)
        hists.append((cfg, hc))
        if draw_indiv:
            c = ROOT.TCanvas(f"c72_{cfg['id']}{suffix}", cfg["short"], 850, 750)
            ROOT.gPad.SetLeftMargin(0.14); ROOT.gPad.SetRightMargin(0.18)
            ROOT.gPad.SetTopMargin(0.08); ROOT.gPad.SetBottomMargin(0.13); ROOT.gPad.SetLogz(True)
            hc.SetTitle("")
            hc.GetXaxis().SetTitle("Reco (#Delta r #otimes jet p_{T})")
            hc.GetYaxis().SetTitle("Gen (#Delta r #otimes jet p_{T})")
            hc.GetXaxis().SetTitleSize(0.045); hc.GetYaxis().SetTitleSize(0.045)
            hc.GetXaxis().SetLabelSize(0.04); hc.GetYaxis().SetLabelSize(0.04)
            hc.GetXaxis().SetTitleOffset(1.15); hc.GetYaxis().SetTitleOffset(1.30)
            hc.GetZaxis().SetLabelSize(0.035)
            zmax = max(hc.GetMaximum(), 10.0)
            hc.SetMinimum(max(zmax * 1e-6, 1e-6)); hc.SetMaximum(zmax * 2.0)
            hc.Draw("COLZ")
            t = ROOT.TLatex(); t.SetNDC(); t.SetTextFont(62); t.SetTextSize(0.036)
            t.DrawLatex(0.15, 0.935, f"Response: {cfg['short']}, {trk_label}")
            out_p = OUT_DIR / f"Figure72_2Dresponse_{cfg['id']}{suffix}.png"
            c.SaveAs(str(out_p))
            saved.append(str(out_p))

    c_all = ROOT.TCanvas(f"c72_all{suffix}", "Figure 72 All Responses", 1200, 1100)
    c_all.Divide(2, 2, 0.01, 0.01)
    t = ROOT.TLatex(); t.SetNDC(); t.SetTextFont(62); t.SetTextSize(0.044)
    keep = [t]
    for ip, (cfg, hc) in enumerate(hists, 1):
        c_all.cd(ip)
        ROOT.gPad.SetLeftMargin(0.14); ROOT.gPad.SetRightMargin(0.17)
        ROOT.gPad.SetTopMargin(0.10); ROOT.gPad.SetBottomMargin(0.13); ROOT.gPad.SetLogz(True)
        h2 = hc.Clone(f"h72c_{ip}{suffix}"); keep.append(h2)
        h2.SetTitle("")
        h2.GetXaxis().SetTitle("Reco (#Delta r #otimes jet p_{T})")
        h2.GetYaxis().SetTitle("Gen (#Delta r #otimes jet p_{T})")
        h2.GetXaxis().SetTitleSize(0.045); h2.GetYaxis().SetTitleSize(0.045)
        h2.GetXaxis().SetLabelSize(0.04); h2.GetYaxis().SetLabelSize(0.04)
        h2.GetXaxis().SetTitleOffset(1.15); h2.GetYaxis().SetTitleOffset(1.30)
        h2.GetZaxis().SetLabelSize(0.035)
        zmax = max(h2.GetMaximum(), 10.0)
        h2.SetMinimum(max(zmax * 1e-6, 1e-6)); h2.SetMaximum(zmax * 2.0)
        h2.Draw("COLZ")
        t.DrawLatex(0.14, 0.92, f"{cfg['short']}, {trk_label}")
    out_comb = OUT_DIR / f"Figure72_2Dresponse_combined{suffix}.png"
    c_all.SaveAs(str(out_comb))
    saved.append(str(out_comb))
    for f in files: f.Close()
    return saved


def produce_fig73(jbin: int, jlabel: str, trk_idx: int, trk_label: str, suffix: str = "", draw_indiv: bool = True) -> list[str]:
    saved = []
    results = []
    for cfg in SYSTEMS:
        f = ROOT.TFile.Open(str(cfg["file"]), "READ")
        tag = f"{cfg['cent_tag']}T{trk_idx}"
        h_meas = f.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{tag}")
        h_truth = f.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{tag}")
        h_resp = f.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{tag}")
        clean_1d(h_meas); clean_1d(h_truth); clean_2d(h_resp)
        roo_resp = ROOT.RooUnfoldResponse(h_meas, h_truth, h_resp)
        inv = ROOT.RooUnfoldInvert(roo_resp, h_meas)
        h_unf = inv.Hunfold(ROOT.RooUnfolding.kErrors)
        hT = extract_dr_slice_hist(h_truth, jbin, f"t73_{cfg['id']}{suffix}")
        hM = extract_dr_slice_hist(h_meas, jbin, f"m73_{cfg['id']}{suffix}")
        hU = extract_dr_slice_hist(h_unf, jbin, f"u73_{cfg['id']}{suffix}")
        rM = hM.Clone(f"rm73_{cfg['id']}{suffix}"); rM.Divide(hT)
        rU = hU.Clone(f"ru73_{cfg['id']}{suffix}"); rU.Divide(hT)
        results.append((cfg, hT, hM, hU, rM, rU))
        f.Close()

    def draw_panel(pad_parent, cfg, hT, hM, hU, rM, rU, pid):
        pT = ROOT.TPad(f"p73T_{pid}", "", 0.0, 0.34, 1.0, 1.0)
        pB = ROOT.TPad(f"p73B_{pid}", "", 0.0, 0.0, 1.0, 0.34)
        pT.SetTopMargin(0.06); pT.SetBottomMargin(0.02); pT.SetLeftMargin(0.16); pT.SetRightMargin(0.04)
        pT.SetLogx(True); pT.SetLogy(True); pT.SetTickx(1); pT.SetTicky(1)
        pB.SetTopMargin(0.02); pB.SetBottomMargin(0.28); pB.SetLeftMargin(0.16); pB.SetRightMargin(0.04)
        pB.SetLogx(True); pB.SetTickx(1); pB.SetTicky(1)
        pad_parent.cd(); pT.Draw(); pB.Draw()

        pT.cd()
        ymax = max(hT.GetMaximum(), hM.GetMaximum()) * 3.0
        ymin = max(hT.GetMinimum(0) * 0.3, 1e-2)
        frT = pT.DrawFrame(0.005, ymin, 0.40, ymax)
        frT.GetYaxis().SetTitle("EEC (norm. 0.005 < #Delta r < 0.40)")
        frT.GetYaxis().SetTitleSize(0.055); frT.GetYaxis().SetLabelSize(0.048); frT.GetXaxis().SetLabelSize(0)
        hT.SetLineColor(ROOT.kBlack); hT.SetLineWidth(2); hT.SetMarkerStyle(20); hT.SetMarkerSize(0.6); hT.Draw("E1 SAME")
        hM.SetLineColor(ROOT.kRed); hM.SetLineWidth(2); hM.SetMarkerColor(ROOT.kRed); hM.SetMarkerStyle(24); hM.SetMarkerSize(0.6); hM.Draw("E1 SAME")
        hU.SetLineColor(ROOT.kBlue); hU.SetLineWidth(2); hU.SetMarkerColor(ROOT.kBlue); hU.SetMarkerStyle(21); hU.SetMarkerSize(0.6); hU.Draw("E1 SAME")
        leg = ROOT.TLegend(0.20, 0.06, 0.88, 0.48); leg.SetBorderSize(0); leg.SetFillStyle(0); leg.SetTextFont(42); leg.SetTextSize(0.044)
        leg.AddEntry(ROOT.nullptr, f"#bf{{{cfg['short']}}}", "")
        leg.AddEntry(ROOT.nullptr, f"{jlabel}, {trk_label}", "")
        leg.AddEntry(hT, "Truth", "lp")
        leg.AddEntry(hM, "Measured (reco jet + gen tracks)", "lp")
        leg.AddEntry(hU, "Matrix inversion unfolded", "lp")
        leg.Draw()

        pB.cd()
        frB = pB.DrawFrame(0.005, 0.90, 0.40, 1.10)
        frB.GetXaxis().SetTitle("#Delta r"); frB.GetYaxis().SetTitle("Ratio to truth")
        frB.GetXaxis().SetTitleSize(0.11); frB.GetXaxis().SetLabelSize(0.095)
        frB.GetYaxis().SetTitleSize(0.105); frB.GetYaxis().SetLabelSize(0.09); frB.GetYaxis().SetTitleOffset(0.72)
        frB.GetYaxis().SetNdivisions(505)
        ln = ROOT.TLine(0.005, 1.0, 0.40, 1.0); ln.SetLineStyle(2); ln.SetLineWidth(2); ln.Draw()
        rM.SetLineColor(ROOT.kRed); rM.SetMarkerColor(ROOT.kRed); rM.SetMarkerStyle(24); rM.SetMarkerSize(0.6); rM.Draw("E1 SAME")
        rU.SetLineColor(ROOT.kBlue); rU.SetMarkerColor(ROOT.kBlue); rU.SetMarkerStyle(21); rU.SetMarkerSize(0.6); rU.Draw("E1 SAME")
        return [pT, pB, frT, frB, leg, ln]

    if draw_indiv:
        for cfg, hT, hM, hU, rM, rU in results:
            c = ROOT.TCanvas(f"c73_{cfg['id']}{suffix}", cfg["short"], 750, 700)
            keep = draw_panel(c, cfg, hT, hM, hU, rM, rU, f"i_{cfg['id']}{suffix}")
            out_p = OUT_DIR / f"Figure73_matrixInversion_{cfg['id']}{suffix}.png"
            c.SaveAs(str(out_p))
            saved.append(str(out_p))

    c_comb = ROOT.TCanvas(f"c73_comb{suffix}", "Figure 73 Matrix Inversion", 1450, 1150)
    c_comb.Divide(2, 2, 0.006, 0.006)
    keep_all = []
    for idx, (cfg, hT, hM, hU, rM, rU) in enumerate(results, 1):
        keep_all.extend(draw_panel(c_comb.cd(idx), cfg, hT, hM, hU, rM, rU, f"c_{idx}{suffix}"))
    out_comb = OUT_DIR / f"Figure73_matrixInversion_combined{suffix}.png"
    c_comb.SaveAs(str(out_comb))
    saved.append(str(out_comb))
    return saved


def produce_fig74_77(trk_idx: int, trk_label: str, suffix: str = "") -> list[str]:
    saved = []
    iter_colors = [ROOT.kBlue, ROOT.kGreen + 2, ROOT.kMagenta + 1, ROOT.kCyan + 2, ROOT.kOrange + 1]
    iter_lstyles = [1, 2, 7, 9, 5]
    n_iter = 5

    for cfg in SYSTEMS:
        f = ROOT.TFile.Open(str(cfg["file"]), "READ")
        tag = f"{cfg['cent_tag']}T{trk_idx}"
        h_meas = f.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{tag}")
        h_truth = f.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{tag}")
        h_resp = f.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{tag}")
        clean_1d(h_meas); clean_1d(h_truth); clean_2d(h_resp)
        roo_resp = ROOT.RooUnfoldResponse(h_meas, h_truth, h_resp)

        h_unfs = []
        for k in range(1, n_iter + 1):
            b = ROOT.RooUnfoldBayes(roo_resp, h_meas, k)
            b.HandleFakes(True)
            h_unfs.append(b.Hunfold(ROOT.RooUnfolding.kErrors).Clone(f"u74_{cfg['id']}_{k}{suffix}"))

        # 3 columns x 2 rows = all 6 analysis jet bins (20-30 through 100-200 GeV)
        c = ROOT.TCanvas(f"c74_{cfg['id']}{suffix}", cfg["short"], 1850, 1220)
        c.Divide(3, 2, 0.004, 0.006)
        keep = []

        for ip, (jbin, jlabel) in enumerate(zip(ANALYSIS_JBINS, ANALYSIS_JLABELS), 1):
            pad = c.cd(ip)
            pT = ROOT.TPad(f"p74T_{cfg['id']}_{ip}{suffix}", "", 0.0, 0.35, 1.0, 1.0)
            pB = ROOT.TPad(f"p74B_{cfg['id']}_{ip}{suffix}", "", 0.0, 0.0, 1.0, 0.35)
            pT.SetTopMargin(0.06); pT.SetBottomMargin(0.02); pT.SetLeftMargin(0.16); pT.SetRightMargin(0.03)
            pT.SetLogx(True); pT.SetLogy(True); pT.SetTickx(1); pT.SetTicky(1)
            pB.SetTopMargin(0.02); pB.SetBottomMargin(0.28); pB.SetLeftMargin(0.16); pB.SetRightMargin(0.03)
            pB.SetLogx(True); pB.SetTickx(1); pB.SetTicky(1)
            pT.Draw(); pB.Draw(); keep.extend([pT, pB])

            hT = extract_dr_slice_hist(h_truth, jbin, f"hT74_{cfg['id']}_{ip}{suffix}")
            hM = extract_dr_slice_hist(h_meas, jbin, f"hM74_{cfg['id']}_{ip}{suffix}")
            hUs = [extract_dr_slice_hist(hu, jbin, f"hU74_{cfg['id']}_{ip}_{k}{suffix}") for k, hu in enumerate(h_unfs)]
            keep.extend([hT, hM] + hUs)

            pT.cd()
            ymax = max(hT.GetMaximum(), 1e-2) * 3.0
            ymin = max(hT.GetMinimum(0) * 0.35, 1e-2)
            frT = pT.DrawFrame(0.0055, ymin, 0.40, ymax)
            frT.GetYaxis().SetTitle("EEC" if ip in (1, 4) else "")
            frT.GetYaxis().CenterTitle(True); frT.GetYaxis().SetTitleSize(0.072); frT.GetYaxis().SetLabelSize(0.058)
            frT.GetXaxis().SetLabelSize(0); keep.append(frT)

            hT.SetLineColor(ROOT.kBlack); hT.SetLineWidth(2); hT.Draw("E1 SAME")
            hM.SetLineColor(ROOT.kRed); hM.SetLineWidth(2); hM.Draw("E1 SAME")
            for k, hu in enumerate(hUs):
                hu.SetLineColor(iter_colors[k]); hu.SetLineStyle(iter_lstyles[k]); hu.SetLineWidth(2); hu.Draw("E1 SAME")

            leg = ROOT.TLegend(0.20, 0.05, 0.90, 0.56); leg.SetBorderSize(0); leg.SetFillStyle(0)
            leg.SetTextFont(42); leg.SetTextSize(0.044)
            leg.AddEntry(ROOT.nullptr, f"#bf{{{cfg['short']}}}", "")
            leg.AddEntry(ROOT.nullptr, f"{jlabel}, {trk_label}", "")
            leg.AddEntry(hT, "Truth", "l")
            leg.AddEntry(hM, "Measured (reco jet + gen tracks)", "l")
            for k, hu in enumerate(hUs):
                leg.AddEntry(hu, f"Unfolded ({k + 1} iter)", "l")
            leg.Draw(); keep.append(leg)

            pB.cd()
            frB = pB.DrawFrame(0.0055, 0.92, 0.40, 1.08)
            frB.GetXaxis().SetTitle("#Delta r"); frB.GetXaxis().CenterTitle(True)
            frB.GetYaxis().SetTitle("Ratio to truth" if ip in (1, 4) else ""); frB.GetYaxis().CenterTitle(True)
            frB.GetXaxis().SetTitleSize(0.115); frB.GetXaxis().SetLabelSize(0.098)
            frB.GetYaxis().SetTitleSize(0.11); frB.GetYaxis().SetLabelSize(0.092); frB.GetYaxis().SetTitleOffset(0.68)
            frB.GetYaxis().SetNdivisions(505); keep.append(frB)
            ln = ROOT.TLine(0.0055, 1.0, 0.40, 1.0); ln.SetLineStyle(2); ln.SetLineWidth(2); ln.Draw(); keep.append(ln)

            def corr_ratio(h_num, h_den, rname, rho=0.98):
                hr = h_num.Clone(rname)
                cf = math.sqrt(2.0 * (1.0 - rho))
                for b in range(1, hr.GetNbinsX() + 1):
                    u, eu, t = h_num.GetBinContent(b), h_num.GetBinError(b), h_den.GetBinContent(b)
                    if t > 0:
                        hr.SetBinContent(b, u / t); hr.SetBinError(b, cf * eu / t)
                    else:
                        hr.SetBinContent(b, 0.0); hr.SetBinError(b, 0.0)
                return hr

            hRM = corr_ratio(hM, hT, f"rM74_{cfg['id']}_{ip}{suffix}")
            hRM.SetLineColor(ROOT.kRed); hRM.SetLineWidth(2); hRM.Draw("E1 SAME"); keep.append(hRM)
            for k, hu in enumerate(hUs):
                hRU = corr_ratio(hu, hT, f"rU74_{cfg['id']}_{ip}_{k}{suffix}")
                hRU.SetLineColor(iter_colors[k]); hRU.SetLineStyle(iter_lstyles[k]); hRU.SetLineWidth(2); hRU.Draw("E1 SAME"); keep.append(hRU)

        out_p = OUT_DIR / f"{cfg['fig_iter']}_EEC_iterations_{cfg['id']}{suffix}.png"
        c.SaveAs(str(out_p))
        saved.append(str(out_p))
        f.Close()
    return saved


def produce_fig79(trk_idx: int, trk_label: str, suffix: str = "") -> tuple[list[str], dict]:
    saved = []
    chi2_summary = {}
    ROOT.gStyle.SetPalette(ROOT.kRainBow)
    n_iter = 8
    dr_min, dr_max = 0.005, 0.40

    for cfg in SYSTEMS:
        fA = ROOT.TFile.Open(str(cfg["fileA"]), "READ")
        fB = ROOT.TFile.Open(str(cfg["fileB"]), "READ")
        tag = f"{cfg['cent_tag']}T{trk_idx}"
        hMeasA = fA.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{tag}")
        hTruthA = fA.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{tag}")
        hRespA = fA.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{tag}")
        hMeasB = fB.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{tag}")
        hTruthB = fB.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{tag}")
        hRespB = fB.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{tag}")
        clean_1d(hMeasA); clean_1d(hTruthA); clean_2d(hRespA)
        clean_1d(hMeasB); clean_1d(hTruthB); clean_2d(hRespB)

        rooA = ROOT.RooUnfoldResponse(hMeasA, hTruthA, hRespA)
        rooB = ROOT.RooUnfoldResponse(hMeasB, hTruthB, hRespB)

        unf1, unf2 = [], []
        for k in range(1, n_iter + 1):
            b1 = ROOT.RooUnfoldBayes(rooA, hMeasB, k)
            b1.HandleFakes(True)
            unf1.append(b1.Hunfold(ROOT.RooUnfolding.kErrors).Clone(f"s1_{cfg['id']}_{k}{suffix}"))
            b2 = ROOT.RooUnfoldBayes(rooB, hMeasA, k)
            b2.HandleFakes(True)
            unf2.append(b2.Hunfold(ROOT.RooUnfolding.kErrors).Clone(f"s2_{cfg['id']}_{k}{suffix}"))

        # 3 columns x 6 rows (all 6 new analysis jet bins!)
        c = ROOT.TCanvas(f"c79_{cfg['id']}{suffix}", cfg["short"], 1800, 2400)
        c.Divide(3, 6, 0.003, 0.003)
        keep = []
        chi2_summary[cfg["id"]] = {}

        mstyles = [20, 24, 21, 25, 22, 26, 23, 32]
        lstyles = [1, 2, 7, 9, 5]
        ncols = ROOT.gStyle.GetNumberOfColors()

        for row_i, (jbin, jlabel) in enumerate(zip(ANALYSIS_JBINS, ANALYSIS_JLABELS)):
            hTB = extract_dr_slice_hist(hTruthB, jbin, f"tb79_{cfg['id']}_{row_i}{suffix}")
            hTA = extract_dr_slice_hist(hTruthA, jbin, f"ta79_{cfg['id']}_{row_i}{suffix}")
            keep.extend([hTB, hTA])

            g1s, g2s = [], []
            c1s, c2s, cavgs, ndfs = [], [], [], []
            for k in range(n_iter):
                hU1 = extract_dr_slice_hist(unf1[k], jbin, f"u1_79_{cfg['id']}_{row_i}_{k}{suffix}")
                hU2 = extract_dr_slice_hist(unf2[k], jbin, f"u2_79_{cfg['id']}_{row_i}_{k}{suffix}")
                vx1, vex1, vy1, vey1 = [], [], [], []
                vx2, vex2, vy2, vey2 = [], [], [], []
                chi1 = chi2 = 0.0
                n1 = n2 = 0
                for b in range(1, N_DR + 1):
                    xc = hTB.GetBinCenter(b)
                    xw = 0.5 * hTB.GetBinWidth(b)
                    if not (dr_min <= xc <= dr_max):
                        continue
                    t1, et1, u1, eu1 = hTB.GetBinContent(b), hTB.GetBinError(b), hU1.GetBinContent(b), hU1.GetBinError(b)
                    if t1 > 0 and u1 > 0:
                        r = u1 / t1
                        er = r * math.hypot(eu1 / u1, et1 / t1)
                        vx1.append(xc); vex1.append(xw); vy1.append(r); vey1.append(er)
                        if er > 0:
                            chi1 += ((r - 1.0) / er) ** 2; n1 += 1
                    t2, et2, u2, eu2 = hTA.GetBinContent(b), hTA.GetBinError(b), hU2.GetBinContent(b), hU2.GetBinError(b)
                    if t2 > 0 and u2 > 0:
                        r = u2 / t2
                        er = r * math.hypot(eu2 / u2, et2 / t2)
                        vx2.append(xc); vex2.append(xw); vy2.append(r); vey2.append(er)
                        if er > 0:
                            chi2 += ((r - 1.0) / er) ** 2; n2 += 1

                g1 = ROOT.TGraphErrors(len(vx1), array("d", vx1), array("d", vy1), array("d", vex1), array("d", vey1)) if vx1 else ROOT.TGraphErrors()
                g2 = ROOT.TGraphErrors(len(vx2), array("d", vx2), array("d", vy2), array("d", vex2), array("d", vey2)) if vx2 else ROOT.TGraphErrors()
                col = ROOT.gStyle.GetColorPalette((k * (ncols - 1)) // max(1, n_iter - 1))
                for g in (g1, g2):
                    g.SetLineColor(col); g.SetLineStyle(lstyles[k % 5])
                    g.SetMarkerColor(col); g.SetMarkerStyle(mstyles[k % 8]); g.SetMarkerSize(0.55)
                g1s.append(g1); g2s.append(g2)
                c1s.append(chi1 / max(1, n1)); c2s.append(chi2 / max(1, n2))
                cavgs.append(0.5 * (c1s[-1] + c2s[-1])); ndfs.append(max(n1, n2))
            keep.extend(g1s + g2s)
            chi2_summary[cfg["id"]][jlabel] = {
                "ndf": ndfs[0] if ndfs else 0,
                "chi2_ndf_avg_by_iter": [round(x, 3) for x in cavgs],
            }

            ln = ROOT.TLine(dr_min, 1.0, dr_max, 1.0); ln.SetLineStyle(2); ln.SetLineWidth(2); keep.append(ln)
            for col_i, (split_name, glist) in enumerate((("Split 1", g1s), ("Split 2", g2s)), 1):
                pad = c.cd(row_i * 3 + col_i)
                pad.SetLeftMargin(0.15); pad.SetRightMargin(0.03); pad.SetTopMargin(0.08); pad.SetBottomMargin(0.14)
                pad.SetLogx(True); pad.SetGridy(True)
                fr = pad.DrawFrame(dr_min, 0.80, dr_max, 1.20)
                fr.GetXaxis().SetTitle("#Delta r"); fr.GetYaxis().SetTitle("Ratio to truth")
                fr.GetXaxis().SetTitleSize(0.055); fr.GetXaxis().SetLabelSize(0.045)
                fr.GetYaxis().SetTitleSize(0.055); fr.GetYaxis().SetLabelSize(0.045)
                ln.Draw()
                leg = ROOT.TLegend(0.18, 0.16, 0.95, 0.36)
                leg.SetNColumns(4); leg.SetBorderSize(0); leg.SetFillStyle(0); leg.SetTextFont(42); leg.SetTextSize(0.034)
                for k, g in enumerate(glist):
                    g.Draw("P SAME"); leg.AddEntry(g, f"{k + 1} iter", "lp")
                leg.Draw()
                lat = ROOT.TLatex(); lat.SetNDC(); lat.SetTextFont(42); lat.SetTextSize(0.046)
                lat.DrawLatex(0.18, 0.86, f"#bf{{{split_name} {cfg['short']}}}")
                lat.DrawLatex(0.18, 0.79, f"{jlabel}, {trk_label}")
                keep.extend([fr, leg, lat])

            # Col 3: chi2/ndf vs iterations
            pad3 = c.cd(row_i * 3 + 3)
            pad3.SetLeftMargin(0.15); pad3.SetRightMargin(0.05); pad3.SetTopMargin(0.08); pad3.SetBottomMargin(0.14)
            pad3.SetGridy(True)
            ymax_c = max(max(c1s + c2s + [2.0]) * 1.30, 3.0)
            fr3 = pad3.DrawFrame(0.5, 0.0, n_iter + 0.5, ymax_c)
            fr3.GetXaxis().SetTitle("Number of iterations"); fr3.GetYaxis().SetTitle("#chi^{2} / ndf")
            fr3.GetXaxis().SetTitleSize(0.055); fr3.GetXaxis().SetLabelSize(0.045)
            fr3.GetYaxis().SetTitleSize(0.055); fr3.GetYaxis().SetLabelSize(0.045)
            iv = array("d", [float(k + 1) for k in range(n_iter)])
            gC1 = ROOT.TGraph(n_iter, iv, array("d", c1s))
            gC2 = ROOT.TGraph(n_iter, iv, array("d", c2s))
            gCA = ROOT.TGraph(n_iter, iv, array("d", cavgs))
            gC1.SetMarkerStyle(22); gC1.SetMarkerColor(ROOT.kRed); gC1.SetMarkerSize(1.1); gC1.Draw("P SAME")
            gC2.SetMarkerStyle(20); gC2.SetMarkerColor(ROOT.kBlue); gC2.SetMarkerSize(1.0); gC2.Draw("P SAME")
            gCA.SetMarkerStyle(21); gCA.SetMarkerColor(ROOT.kBlack); gCA.SetMarkerSize(1.1); gCA.Draw("P SAME")
            lchi = ROOT.TLine(0.5, 1.0, n_iter + 0.5, 1.0); lchi.SetLineStyle(2); lchi.Draw()
            leg3 = ROOT.TLegend(0.45, 0.58, 0.92, 0.89); leg3.SetBorderSize(0); leg3.SetFillStyle(0); leg3.SetTextFont(42); leg3.SetTextSize(0.040)
            leg3.AddEntry(ROOT.nullptr, f"#bf{{{cfg['short']}}}", "")
            leg3.AddEntry(ROOT.nullptr, jlabel, "")
            leg3.AddEntry(gC1, "Split 1 (B w/ A)", "p")
            leg3.AddEntry(gC2, "Split 2 (A w/ B)", "p")
            leg3.AddEntry(gCA, "Split average", "p")
            leg3.Draw()
            keep.extend([fr3, gC1, gC2, gCA, lchi, leg3])

        out_p = OUT_DIR / f"Figure79_splitClosure_chi2_{cfg['id']}{suffix}.png"
        c.SaveAs(str(out_p))
        saved.append(str(out_p))
        fA.Close(); fB.Close()
    return saved, chi2_summary


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    all_saved = []
    print("[unfolding plots] Generating Figure 65-68 (1D jet pT unfolding 20-500 GeV)...", flush=True)
    all_saved.extend(produce_fig65_68())

    print("[unfolding plots] Generating Figure 72 (2D responses, T3 > 2.0 GeV and T0 > 0.5 GeV)...", flush=True)
    all_saved.extend(produce_fig72(3, "p_{T,trk} > 2.0 GeV", suffix="", draw_indiv=True))
    all_saved.extend(produce_fig72(0, "p_{T,trk} > 0.5 GeV", suffix="_pTtrk0p5", draw_indiv=False))

    print("[unfolding plots] Generating Figure 73 (Matrix inversion, 100-200 GeV T3 & 40-60 GeV T0)...", flush=True)
    all_saved.extend(produce_fig73(7, "100 < jet p_{T} < 200 GeV", 3, "p_{T,trk} > 2.0 GeV", suffix="", draw_indiv=True))
    all_saved.extend(produce_fig73(4, "40 < jet p_{T} < 60 GeV", 0, "p_{T,trk} > 0.5 GeV", suffix="_40to60_pTtrk0p5", draw_indiv=False))

    print("[unfolding plots] Generating Figures 74-77 (EEC iterations, T3 > 2.0 GeV and T0 > 0.5 GeV)...", flush=True)
    all_saved.extend(produce_fig74_77(3, "p_{T,trk} > 2.0 GeV", suffix=""))
    all_saved.extend(produce_fig74_77(0, "p_{T,trk} > 0.5 GeV", suffix="_pTtrk0p5"))

    print("[unfolding plots] Generating Figure 79 (Split closure & chi2/ndf, T3 > 2.0 GeV and T0 > 0.5 GeV)...", flush=True)
    s79_t3, chi2_t3 = produce_fig79(3, "p_{T,trk} > 2.0 GeV", suffix="")
    s79_t0, chi2_t0 = produce_fig79(0, "p_{T,trk} > 0.5 GeV", suffix="_pTtrk0p5")
    all_saved.extend(s79_t3); all_saved.extend(s79_t0)

    # Copy key summary PNGs to artifact directory
    for name in (
        "Figure65_68_jetPtUnfolding_OO_cent_0_30.png",
        "Figure65_68_jetPtUnfolding_pp_pythia8.png",
        "Figure72_2Dresponse_combined.png",
        "Figure73_matrixInversion_combined.png",
        "Figure74_EEC_iterations_pp_pythia8.png",
        "Figure77_EEC_iterations_OO_0_30.png",
        "Figure79_splitClosure_chi2_OO_0_30.png",
        "Figure79_splitClosure_chi2_pp_pythia8.png",
    ):
        src = OUT_DIR / name
        if src.is_file():
            shutil.copy2(src, ARTIFACT_DIR / f"lowpt_weighted_{name}")

    summary = {"handle_fakes": True, "n_pngs": len(all_saved), "pngs": all_saved, "split_chi2_T3_gt2GeV": chi2_t3, "split_chi2_T0_gt0p5GeV": chi2_t0}
    (OUT_DIR / "unfolding_suite_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({"n_pngs": len(all_saved), "out_dir": str(OUT_DIR)}, indent=2))


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
