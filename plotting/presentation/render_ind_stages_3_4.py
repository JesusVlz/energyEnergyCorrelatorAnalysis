#!/usr/bin/env python3
"""Render ALL individual Stage 3 (Background estimation & MC closure) and Stage 4
(Unfolding & validation) figures as standalone single-plot .pdf files in
figures/presentation_individual/ strictly obeying all 6 new guidelines:
  - Guideline #1: 0-100% separate (using noPileupFilter in data); centrality evolution excludes 0-100%.
  - Guideline #2: MC background closure includes ONLY True background, Mixed cone, and Perp. cone
    (NO subcomponents) with lower pad Estimated / True; MC signal closure includes ONLY True signal
    and Extracted signal (NO raw S+B curve) with lower pad Extracted / True; NO 'HiForest MixingLookupTable'
    label anywhere; ALL MC closure plots produced per centrality class (0-30%, 30-50%, 50-90%), NOT integrated.
  - Guideline #3: Unfolding plots do NOT include reco jets, enabling a tightly zoomed Ratio to truth axis
    so iteration differences are crystal clear; ALL unfolding plots produced per centrality class
    (0-30%, 30-50%, 50-90%, separate 0-100%, and pp).
  - Guideline #4: 'pp' everywhere (never 'ppRef').
  - Guideline #5: CMS Internal thin non-bold style (LineWidth=1, font=42, horizontal bin bars).
  - Guideline #6: Individual single-plot .pdf files in figures/presentation_individual/.
"""
from __future__ import annotations

from array import array
import math
import os
from pathlib import Path
import sys

import ROOT

PRES_DIR = Path(__file__).resolve().parent
SCRATCH = Path(__file__).resolve().parents[2] / "projected" / "final_signoff_eta1p6"
sys.path.insert(0, str(PRES_DIR))
import cms_internal_style as cis  # noqa: E402

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
IND_DIR = REPO / "figures" / "presentation_individual"
SIG_DIR = REPO / "projected" / "MC_responses_signal"
SIG_NC_DIR = REPO / "projected" / "MC_responses_signal_noCentSel"


def thin_style(obj, color: int, marker: int, msize: float = 0.80, lstyle: int = 1) -> None:
    obj.SetLineColor(color)
    obj.SetLineWidth(1)
    obj.SetLineStyle(lstyle)
    obj.SetMarkerColor(color)
    obj.SetMarkerStyle(marker)
    obj.SetMarkerSize(msize)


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
            if mc <= 0:
                continue
            frac = mc / rsum
            folded.SetBinContent(ir, folded.GetBinContent(ir) + frac * tc)
            folded.SetBinError(ir, math.hypot(folded.GetBinError(ir), frac * te))
    return folded


def extract_dr_slice_hist(h_flat: ROOT.TH1, jbin: int, name: str) -> ROOT.TH1D:
    arr = array("d", cis.DELTA_R_EDGES)
    h = ROOT.TH1D(name, "", cis.N_DR, arr)
    h.Sumw2()
    for i in range(1, cis.N_DR + 1):
        idx = jbin * cis.N_DR + i
        w = cis.DELTA_R_EDGES[i] - cis.DELTA_R_EDGES[i - 1]
        h.SetBinContent(i, h_flat.GetBinContent(idx) / w if w > 0 else 0.0)
        h.SetBinError(i, h_flat.GetBinError(idx) / w if w > 0 else 0.0)
    b1 = h.GetXaxis().FindBin(cis.DR_MIN + 1e-4)
    b2 = h.GetXaxis().FindBin(cis.DR_MAX - 1e-4)
    integ = h.Integral(b1, b2, "width")
    if integ > 0:
        h.Scale(1.0 / integ)
    return h


def hist_to_win_graph(h: ROOT.TH1, color: int, marker: int, msize: float = 0.80, lstyle: int = 1, zero_yerr: bool = False) -> ROOT.TGraphAsymmErrors:
    b1 = h.GetXaxis().FindBin(cis.DR_MIN + 1e-4)
    b2 = h.GetXaxis().FindBin(cis.DR_MAX - 1e-4)
    g = ROOT.TGraphAsymmErrors()
    for b in range(b1, b2 + 1):
        xlo = h.GetXaxis().GetBinLowEdge(b)
        xhi = h.GetXaxis().GetBinUpEdge(b)
        xc = math.sqrt(xlo * xhi)
        yv = h.GetBinContent(b)
        ye = 0.0 if zero_yerr else h.GetBinError(b)
        if math.isfinite(yv):
            ip = g.GetN()
            g.SetPoint(ip, xc, yv)
            g.SetPointError(ip, xc - xlo, xhi - xc, ye, ye)
    thin_style(g, color, marker, msize, lstyle)
    return g


def compute_tight_zoom(ratio_hists: list[ROOT.TH1], b1: int, b2: int, min_half: float = 0.0046, max_half: float = 0.092) -> tuple[float, float]:
    devs = []
    for rh in ratio_hists:
        for b in range(b1, b2 + 1):
            v = rh.GetBinContent(b)
            if math.isfinite(v) and v > 0:
                devs.append(abs(v - 1.0))
    peak = max(devs) if devs else 0.01
    target = min(max_half, max(min_half, peak * 1.24))
    for h_opt in (0.0056, 0.0115, 0.0235, 0.035, 0.056, 0.088, 0.115, 0.145):
        if h_opt >= target:
            return 1.0 - h_opt, 1.0 + h_opt
    return 1.0 - max_half, 1.0 + max_half


# ==============================================================================
# STAGE 3: Background Estimation & Per-Centrality MC Closure (Guideline #2)
# ==============================================================================
def render_stage_3() -> int:
    f_mc = ROOT.TFile.Open(str(REPO / "projected/OOMC_lowpt_GenGen_allCones_weighted/n1_processed.root"), "READ")

    cent_classes = [
        (0, "Cent0to30",  "Cent: 0-30%"),
        (1, "Cent30to50", "Cent: 30-50%"),
        (2, "Cent50to90", "Cent: 50-90%"),
    ]
    trk_cuts = [
        (0, "T0p5", "p_{T}^{ch} > 0.5 GeV"),
        (1, "T1p0", "p_{T}^{ch} > 1.0 GeV"),
        (3, "T2p0", "p_{T}^{ch} > 2.0 GeV"),
    ]
    jet_slices_all = [
        ([4, 5], "J40to80",   "40 < p_{T,jet} < 80 GeV"),
        ([3],    "J30to40",   "30 < p_{T,jet} < 40 GeV"),
        ([4],    "J40to60",   "40 < p_{T,jet} < 60 GeV"),
        ([5],    "J60to80",   "60 < p_{T,jet} < 80 GeV"),
        ([6],    "J80to100",  "80 < p_{T,jet} < 100 GeV"),
        ([7],    "J100to200", "100 < p_{T,jet} < 200 GeV"),
    ]

    def load_oomc_cones(ci: int, ti: int, j_list: list[int], uid: str):
        def sum_j(pair: str, sub: int | None = None) -> ROOT.TH1D:
            s_sfx = f"S{sub}" if sub is not None else ""
            acc = None
            for ji in j_list:
                h = f_mc.Get(f"energyEnergyCorrelator/{pair}/energyEnergyCorrelator{pair}_C{ci}T{ti}J{ji}{s_sfx}")
                if not h:
                    raise RuntimeError(f"Missing OOMC hist {pair} C{ci}T{ti}J{ji}{s_sfx}")
                if acc is None:
                    acc = h.Clone(f"mc_{uid}_{pair}_{s_sfx}")
                    acc.SetDirectory(0)
                else:
                    acc.Add(h)
            return acc

        h_tot = sum_j("SignalConePair", None)
        h_sig_true = sum_j("SignalConePair", 0)
        h_bkg_true = sum_j("SignalConePair", 1)
        h_bkg_true.Add(sum_j("SignalConePair", 3))

        h_bmix = sum_j("SignalMixedConePair"); h_bmix.Scale(0.5)
        h_bmix.Add(sum_j("SignalSecondMixedConePair"), 0.5)
        h_bmix.Add(sum_j("MixedConePair"), 0.5)
        h_bmix.Add(sum_j("SecondMixedConePair"), 0.5)
        h_bmix.Add(sum_j("MixedMixedConePair"), -1.0)

        h_bperp = sum_j("SignalPerpendicularConePair"); h_bperp.Scale(0.5)
        h_bperp.Add(sum_j("SignalSecondPerpendicularConePair"), 0.5)
        h_bperp.Add(sum_j("PerpendicularConePair"), 0.5)
        h_bperp.Add(sum_j("SecondPerpendicularConePair"), 0.5)
        h_bperp.Add(sum_j("PerpendicularPerpendicularConePair"), -1.0)

        h_smix = h_tot.Clone(f"smix_{uid}"); h_smix.Add(h_bmix, -1.0)
        h_sperp = h_tot.Clone(f"sperp_{uid}"); h_sperp.Add(h_bperp, -1.0)
        return h_tot, h_sig_true, h_bkg_true, h_bmix, h_bperp, h_smix, h_sperp

    idx = 1
    count = 0

    # Build list of (ci, ctag, clbl, ti, ttag, tlbl, jlist, jtag, jlbl) combinations:
    # 1) 40-80 GeV across all 3 track cuts (0.5, 1.0, 2.0 GeV) for each of the 3 centralities
    # 2) All 5 individual analysis jet bins at nominal pT^ch > 1.0 GeV for each of the 3 centralities
    combos = []
    for ci, ctag, clbl in cent_classes:
        for ti, ttag, tlbl in trk_cuts:
            combos.append((ci, ctag, clbl, ti, ttag, tlbl, [4, 5], "J40to80", "40 < p_{T,jet} < 80 GeV"))
        for jlist, jtag, jlbl in jet_slices_all[1:]:
            combos.append((ci, ctag, clbl, 1, "T1p0", "p_{T}^{ch} > 1.0 GeV", jlist, jtag, jlbl))

    # --- 3A: MC Background Closure (True background vs Mixed cone vs Perp cone, Estimated / True) ---
    for ci, ctag, clbl, ti, ttag, tlbl, jlist, jtag, jlbl in combos:
        uid = f"bkg_{idx}"
        h_tot, _, h_bt, h_bm, h_bp, _, _ = load_oomc_cones(ci, ti, jlist, uid)
        b1 = h_tot.GetXaxis().FindBin(cis.DR_MIN + 1e-4)
        b2 = h_tot.GetXaxis().FindBin(cis.DR_MAX - 1e-4)
        area = h_tot.Integral(b1, b2, "width")
        if area > 0:
            for h in (h_bt, h_bm, h_bp):
                h.Scale(1.0 / area)

        r_m = h_bm.Clone(f"rm_{uid}"); r_m.Divide(h_bt)
        r_p = h_bp.Clone(f"rp_{uid}"); r_p.Divide(h_bt)

        g_bt = hist_to_win_graph(h_bt, ROOT.kBlack,     21, 0.78)
        g_bm = hist_to_win_graph(h_bm, ROOT.kRed + 1,   20, 0.80)
        g_bp = hist_to_win_graph(h_bp, ROOT.kAzure + 2, 24, 0.82)
        gr_m = hist_to_win_graph(r_m,  ROOT.kRed + 1,   20, 0.80)
        gr_p = hist_to_win_graph(r_p,  ROOT.kAzure + 2, 24, 0.82)

        vals = [h.GetBinContent(b) for h in (h_bt, h_bm, h_bp) for b in range(b1, b2 + 1) if h.GetBinContent(b) > 0]
        ymin = max(min(vals) * 0.45, 1e-7) if vals else 1e-5
        ymax = (max(vals) * 18.0) if vals else 1.0

        c, pup, pdn = cis.make_split_canvas(f"c_s3b_{idx}", logx=True, logy_top=True)
        pup.cd()
        fru = ROOT.TH1D(f"fru_s3b_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
        cis.style_frame(fru, "", "EEC background", is_split_top=True)
        fru.SetMinimum(ymin); fru.SetMaximum(ymax); fru.Draw("AXIS")
        g_bt.Draw("P E1 SAME"); g_bp.Draw("P E1 SAME"); g_bm.Draw("P E1 SAME")

        t1 = cis.draw_label(0.19, 0.82, f"PYTHIA+HIJING, {clbl}, |#eta_{{jet}}| < 1.6", size=0.041)
        t2 = cis.draw_label(0.19, 0.75, f"{jlbl}, {tlbl}, n = 1", size=0.040)
        leg = cis.make_legend(0.19, 0.51, 0.78, 0.72, tsize=0.041)
        leg.AddEntry(g_bt, "True background", "pl")
        leg.AddEntry(g_bm, "Mixed cone", "pl")
        leg.AddEntry(g_bp, "Perpendicular cone", "pl")
        leg.Draw()
        cis.draw_cms_header(pup, "OO Simulation (5.36 TeV)", is_split_top=True)
        pup.RedrawAxis()

        pdn.cd()
        rvals = [rh.GetBinContent(b) for rh in (r_m, r_p) for b in range(b1, b2 + 1) if 0 < rh.GetBinContent(b) < 5.0]
        rlo = min(0.72, (min(rvals) * 0.90) if rvals else 0.72)
        rhi = max(1.48, min(2.35, (max(rvals) * 1.12) if rvals else 1.48))
        frd = ROOT.TH1D(f"frd_s3b_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
        cis.style_frame(frd, "#Deltar", "Est. / True", is_split_bot=True)
        frd.SetMinimum(rlo); frd.SetMaximum(rhi); frd.Draw("AXIS")
        ul = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)
        gr_p.Draw("P E1 SAME"); gr_m.Draw("P E1 SAME")
        pdn.RedrawAxis()

        cis.save_pdf(c, IND_DIR, f"S3_{idx:02d}_BkgClosure_MC_OO_{ctag}_{jtag}_{ttag}.pdf")
        idx += 1; count += 1

    # --- 3B: MC Signal Closure (ONLY True signal & Extracted signals, Extracted / True) ---
    for ci, ctag, clbl, ti, ttag, tlbl, jlist, jtag, jlbl in combos:
        uid = f"sig_{idx}"
        _, h_st, _, _, _, h_sm, h_sp = load_oomc_cones(ci, ti, jlist, uid)
        b1 = h_st.GetXaxis().FindBin(cis.DR_MIN + 1e-4)
        b2 = h_st.GetXaxis().FindBin(cis.DR_MAX - 1e-4)
        for h in (h_st, h_sm, h_sp):
            ig = h.Integral(b1, b2, "width")
            if ig > 0:
                h.Scale(1.0 / ig)

        r_sm = h_sm.Clone(f"rsm_{uid}"); r_sm.Divide(h_st)
        r_sp = h_sp.Clone(f"rsp_{uid}"); r_sp.Divide(h_st)

        g_st = hist_to_win_graph(h_st, ROOT.kBlack,     21, 0.78)
        g_sm = hist_to_win_graph(h_sm, ROOT.kRed + 1,   20, 0.80)
        g_sp = hist_to_win_graph(h_sp, ROOT.kAzure + 2, 24, 0.82)
        gr_sm = hist_to_win_graph(r_sm, ROOT.kRed + 1,   20, 0.80)
        gr_sp = hist_to_win_graph(r_sp, ROOT.kAzure + 2, 24, 0.82)

        c, pup, pdn = cis.make_split_canvas(f"c_s3s_{idx}", logx=True, logy_top=True)
        pup.cd()
        fru = ROOT.TH1D(f"fru_s3s_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
        cis.style_frame(fru, "", "EEC", is_split_top=True)
        fru.SetMinimum(0.045); fru.SetMaximum(h_st.GetMaximum() * 3.8); fru.Draw("AXIS")
        g_st.Draw("P E1 SAME"); g_sp.Draw("P E1 SAME"); g_sm.Draw("P E1 SAME")

        t1 = cis.draw_label(0.19, 0.38, f"PYTHIA+HIJING, {clbl}, |#eta_{{jet}}| < 1.6", size=0.041)
        t2 = cis.draw_label(0.19, 0.31, f"{jlbl}, {tlbl}, n = 1", size=0.040)
        leg = cis.make_legend(0.19, 0.07, 0.83, 0.28, tsize=0.040)
        leg.AddEntry(g_st, "True signal", "pl")
        leg.AddEntry(g_sm, "Extracted signal (mixed cone)", "pl")
        leg.AddEntry(g_sp, "Extracted signal (perp. cone)", "pl")
        leg.Draw()
        cis.draw_cms_header(pup, "OO Simulation (5.36 TeV)", is_split_top=True)
        pup.RedrawAxis()

        pdn.cd()
        rlo, rhi = compute_tight_zoom([r_sm, r_sp], b1, b2, min_half=0.018, max_half=0.088)
        frd = ROOT.TH1D(f"frd_s3s_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
        cis.style_frame(frd, "#Deltar", "Extr. / True", is_split_bot=True)
        frd.SetMinimum(rlo); frd.SetMaximum(rhi); frd.Draw("AXIS")
        ul = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)
        gr_sp.Draw("P E1 SAME"); gr_sm.Draw("P E1 SAME")
        pdn.RedrawAxis()

        cis.save_pdf(c, IND_DIR, f"S3_{idx:02d}_SignalClosure_MC_OO_{ctag}_{jtag}_{ttag}.pdf")
        idx += 1; count += 1

    f_mc.Close()

    # --- 3C: Run-3 Data Raw vs Mixed-Cone Subtracted EEC & (S+B)/B ---
    f_oo_cent = ROOT.TFile.Open(str(REPO / "projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n1_projected.root"), "READ")
    f_oo_nopu = ROOT.TFile.Open(str(REPO / "projected/DATA/OO_DATA_lowpt05_eta1p6_noPileupFilter_noCentSel_n1_projected.root"), "READ")
    f_pp = ROOT.TFile.Open(str(REPO / "projected/DATA/pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n1_projected.root"), "READ")

    def extract_data_raw_bkg_sig(fp: ROOT.TFile, c_idx: int, t_idx: int, j_indices: list[int], tag: str):
        def sum_j(pair: str) -> ROOT.TH1D:
            acc = None
            for ji in j_indices:
                h = fp.Get(f"energyEnergyCorrelator/{pair}/energyEnergyCorrelator{pair}_C{c_idx}T{t_idx}J{ji}")
                if acc is None:
                    acc = h.Clone(f"d_{tag}_{pair}"); acc.SetDirectory(0)
                else:
                    acc.Add(h)
            return acc
        hT = sum_j("SignalConePair")
        hB = sum_j("SignalMixedConePair"); hB.Scale(0.5)
        hB.Add(sum_j("SignalSecondMixedConePair"), 0.5)
        hB.Add(sum_j("MixedConePair"), 0.5)
        hB.Add(sum_j("SecondMixedConePair"), 0.5)
        hB.Add(sum_j("MixedMixedConePair"), -1.0)
        hS = hT.Clone(f"dS_{tag}"); hS.Add(hB, -1.0)
        return hT, hB, hS

    data_specs = [
        (f_oo_cent, 0, "OO (5.36 TeV)", "Cent: 0-30%, |#eta_{jet}| < 1.6",                   "OO_Cent0to30"),
        (f_oo_cent, 1, "OO (5.36 TeV)", "Cent: 30-50%, |#eta_{jet}| < 1.6",                  "OO_Cent30to50"),
        (f_oo_cent, 2, "OO (5.36 TeV)", "Cent: 50-90%, |#eta_{jet}| < 1.6",                  "OO_Cent50to90"),
        (f_oo_nopu, 0, "OO (5.36 TeV)", "Cent: 0-100% (no pileup filter), |#eta_{jet}| < 1.6", "OO_0to100_noPileupFilter"),
        (f_pp,      0, "pp (5.36 TeV)", "Inclusive, |#eta_{jet}| < 1.6",                     "pp"),
    ]
    for fp, ci, sys_txt, sel_txt, ctag in data_specs:
        hT, hB, hS = extract_data_raw_bkg_sig(fp, ci, 1, [4, 5], f"dat_{idx}")
        b1 = hT.GetXaxis().FindBin(cis.DR_MIN + 1e-4)
        b2 = hT.GetXaxis().FindBin(cis.DR_MAX - 1e-4)
        tot = hT.Integral(b1, b2, "width")
        for h in (hT, hB, hS):
            if tot > 0:
                h.Scale(1.0 / tot)
        rS = hS.Clone(f"rS_{idx}"); rS.Divide(hT)
        rB = hB.Clone(f"rB_{idx}"); rB.Divide(hT)

        gT = hist_to_win_graph(hT, ROOT.kBlack,     21, 0.78)
        gS = hist_to_win_graph(hS, ROOT.kAzure + 2, 20, 0.80)
        gB = hist_to_win_graph(hB, ROOT.kRed + 1,   24, 0.82)
        grS = hist_to_win_graph(rS, ROOT.kAzure + 2, 20, 0.80)
        grB = hist_to_win_graph(rB, ROOT.kRed + 1,   24, 0.82)

        c, pup, pdn = cis.make_split_canvas(f"c_s3d_{idx}", logx=True, logy_top=True)
        pup.cd()
        fru = ROOT.TH1D(f"fru_s3d_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
        cis.style_frame(fru, "", "EEC (raw-area norm.)", is_split_top=True)
        fru.SetMinimum(8e-5); fru.SetMaximum(32.0); fru.Draw("AXIS")
        gT.Draw("P E1 SAME"); gS.Draw("P E1 SAME"); gB.Draw("P E1 SAME")

        t1 = cis.draw_label(0.19, 0.38, sel_txt, size=0.040)
        t2 = cis.draw_label(0.19, 0.31, "40 < p_{T,jet} < 80 GeV, p_{T}^{ch} > 1.0 GeV, n = 1", size=0.039)
        leg = cis.make_legend(0.19, 0.07, 0.85, 0.28, tsize=0.039)
        leg.AddEntry(gT, "Raw signal cone", "pl")
        leg.AddEntry(gS, "Mixed-cone subtracted", "pl")
        leg.AddEntry(gB, "Mixed-cone background", "pl")
        leg.Draw()
        cis.draw_cms_header(pup, sys_txt, is_split_top=True)
        pup.RedrawAxis()

        pdn.cd()
        frd = ROOT.TH1D(f"frd_s3d_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
        cis.style_frame(frd, "#Deltar", "Fraction", is_split_bot=True)
        frd.SetMinimum(-0.06); frd.SetMaximum(1.16); frd.Draw("AXIS")
        ul = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, -0.06, 1.16)
        grS.Draw("P E1 SAME"); grB.Draw("P E1 SAME")
        pdn.RedrawAxis()

        cis.save_pdf(c, IND_DIR, f"S3_{idx:02d}_DataBkg_RawVsSubtracted_{ctag}_J40to80_T1p0.pdf")
        idx += 1; count += 1

    # (Signal + BG) / BG vs pT,jet:
    # 1) Centrality evolution (0-30%, 30-50%, 50-90%, pp — EXCLUDES 0-100% per Guideline #1!)
    # 2) Separate 0-100% (noPileupFilter) vs pp!
    j_edges = [30.0, 40.0, 60.0, 80.0, 100.0, 200.0]
    j_bins = [3, 4, 5, 6, 7]

    def build_sb_graph(fp, ci, ti, col, mk, ls=1):
        g = ROOT.TGraphAsymmErrors()
        for k, ji in enumerate(j_bins):
            hT, hB, _ = extract_data_raw_bkg_sig(fp, ci, ti, [ji], f"sb_{ci}_{ti}_{ji}_{idx}")
            b1 = hT.GetXaxis().FindBin(cis.DR_MIN + 1e-4)
            b2 = hT.GetXaxis().FindBin(cis.DR_MAX - 1e-4)
            it = hT.Integral(b1, b2, "width")
            ib = hB.Integral(b1, b2, "width")
            if ib > 0 and it > 0:
                xlo, xhi = j_edges[k], j_edges[k + 1]
                xc = 0.5 * (xlo + xhi)
                ip = g.GetN()
                g.SetPoint(ip, xc, it / ib)
                g.SetPointError(ip, xc - xlo, xhi - xc, 0.0, 0.0)
        thin_style(g, col, mk, 0.84, ls)
        return g

    for out_sfx, sys_hdr, curve_defs in [
        ("CentralityEvolution", "OO & pp (5.36 TeV)", [
            (f_pp,      0, 1, "pp (p_{T}^{ch} > 1.0 GeV)",       ROOT.kBlack,      20, 1),
            (f_oo_cent, 2, 1, "OO 50-90% (p_{T}^{ch} > 1.0 GeV)", ROOT.kGreen + 2,  22, 1),
            (f_oo_cent, 1, 1, "OO 30-50% (p_{T}^{ch} > 1.0 GeV)", ROOT.kOrange + 7, 21, 1),
            (f_oo_cent, 0, 1, "OO 0-30% (p_{T}^{ch} > 1.0 GeV)",  ROOT.kRed + 1,    20, 1),
            (f_oo_cent, 0, 0, "OO 0-30% (p_{T}^{ch} > 0.5 GeV)",  ROOT.kRed + 1,    24, 2),
        ]),
        ("OO_0to100_noPileupFilter_Separate", "OO & pp (5.36 TeV)", [
            (f_pp,      0, 1, "pp (p_{T}^{ch} > 1.0 GeV)",                       ROOT.kBlack,     20, 1),
            (f_oo_nopu, 0, 1, "OO 0-100% no PU filter (p_{T}^{ch} > 1.0 GeV)",   ROOT.kAzure + 2, 21, 1),
            (f_oo_nopu, 0, 0, "OO 0-100% no PU filter (p_{T}^{ch} > 0.5 GeV)",   ROOT.kRed + 1,   24, 1),
        ]),
    ]:
        csb = cis.make_single_canvas(f"c_sb_{idx}", logx=False, logy=True)
        frsb = ROOT.TH1D(f"fr_sb_{idx}", "", 100, 25.0, 205.0)
        cis.style_frame(frsb, "p_{T,jet} (GeV)", "(Signal + BG) / BG")
        frsb.SetMinimum(3.0); frsb.SetMaximum(12000.0); frsb.Draw("AXIS")
        leg = cis.make_legend(0.20, 0.58, 0.90, 0.82, tsize=0.035)
        keep_g = []
        for fp, ci, ti, lbl, col, mk, ls in curve_defs:
            g = build_sb_graph(fp, ci, ti, col, mk, ls)
            g.Draw("P E1 SAME")
            leg.AddEntry(g, lbl, "pl")
            keep_g.append(g)
        t1 = cis.draw_label(0.20, 0.84, "anti-k_{T} R = 0.4 PF jets, |#eta_{jet}| < 1.6, n = 1", size=0.036)
        leg.Draw()
        cis.draw_cms_header(csb, sys_hdr)
        csb.RedrawAxis()
        cis.save_pdf(csb, IND_DIR, f"S3_{idx:02d}_DataBkg_SBRatio_vs_JetPt_{out_sfx}.pdf")
        idx += 1; count += 1

    f_oo_cent.Close(); f_oo_nopu.Close(); f_pp.Close()
    return count


# ==============================================================================
# STAGE 4: Unfolding & Validation Per Centrality Class, NO Reco Curve, Tight Ratio Zoom (Guideline #3)
# ==============================================================================
def render_stage_4() -> int:
    ROOT.gSystem.Load("libRooUnfold")

    unf_classes = [
        ("OO_Cent0to30",       "OO Simulation (5.36 TeV)", "OO (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-30%",  "Cent: 0-30%",
         SIG_DIR / "OO_lowpt_wgen_dataMatched_n1.root", SIG_DIR / "OO_lowpt_wgen_pythiaPrior_n1.root",
         SIG_DIR / "OO_lowpt_wgen_dataMatched_halfA_n1.root", SIG_DIR / "OO_lowpt_wgen_dataMatched_halfB_n1.root",
         REPO / "projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n1_projected.root", "C0", 0),
        ("OO_Cent30to50",      "OO Simulation (5.36 TeV)", "OO (5.36 TeV)", "PYTHIA+HIJING, Cent: 30-50%", "Cent: 30-50%",
         SIG_DIR / "OO_lowpt_wgen_dataMatched_n1.root", SIG_DIR / "OO_lowpt_wgen_pythiaPrior_n1.root",
         SIG_DIR / "OO_lowpt_wgen_dataMatched_halfA_n1.root", SIG_DIR / "OO_lowpt_wgen_dataMatched_halfB_n1.root",
         REPO / "projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n1_projected.root", "C1", 1),
        ("OO_Cent50to90",      "OO Simulation (5.36 TeV)", "OO (5.36 TeV)", "PYTHIA+HIJING, Cent: 50-90%", "Cent: 50-90%",
         SIG_DIR / "OO_lowpt_wgen_dataMatched_n1.root", SIG_DIR / "OO_lowpt_wgen_pythiaPrior_n1.root",
         SIG_DIR / "OO_lowpt_wgen_dataMatched_halfA_n1.root", SIG_DIR / "OO_lowpt_wgen_dataMatched_halfB_n1.root",
         REPO / "projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n1_projected.root", "C2", 2),
        ("OO_0to100_Separate", "OO Simulation (5.36 TeV)", "OO (5.36 TeV)", "PYTHIA+HIJING, Cent: 0-100%", "Cent: 0-100% (no pileup filter)",
         SIG_NC_DIR / "OO_lowpt_wgen_dataMatched_n1.root", SIG_NC_DIR / "OO_lowpt_wgen_pythiaPrior_n1.root",
         SIG_NC_DIR / "OO_lowpt_wgen_dataMatched_halfA_n1.root", SIG_NC_DIR / "OO_lowpt_wgen_dataMatched_halfB_n1.root",
         REPO / "projected/DATA/OO_DATA_lowpt05_eta1p6_noPileupFilter_noCentSel_n1_projected.root", "C0", 0),
        ("pp",                 "pp Simulation (5.36 TeV)", "pp (5.36 TeV)", "PYTHIA8, Inclusive",          "Inclusive",
         SIG_DIR / "pp_lowpt_wgen_dataMatched_n1.root", SIG_DIR / "pp_lowpt_wgen_pythiaPrior_n1.root",
         SIG_DIR / "pp_lowpt_wgen_dataMatched_halfA_n1.root", SIG_DIR / "pp_lowpt_wgen_dataMatched_halfB_n1.root",
         REPO / "projected/DATA/pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n1_projected.root", "C0", 0),
    ]

    idx = 1
    count = 0

    # --- 4A: 1D Jet-pT Response, Unfolding (Pythia-prior -> Data-matched MC, NO Reco Curve, Tight Ratio!), & Refolding ---
    edges_1d = [20.0, 30.0, 40.0, 60.0, 80.0, 100.0, 200.0, 300.0, 500.0]
    arr_1d = array("d", edges_1d)
    nb_1d = len(edges_1d) - 1
    iters_1d = [1, 2, 3, 4, 5, 6, 8, 12, 16, 20]
    cols_it = [
        ROOT.kViolet + 1, ROOT.kAzure + 2, ROOT.kCyan + 2, ROOT.kGreen + 2, ROOT.kRed + 1,
        ROOT.kOrange + 7, ROOT.kSpring - 6, ROOT.kMagenta + 1, ROOT.kBlue + 2, ROOT.kGray + 2,
    ]
    mks_it = [25, 24, 26, 22, 20, 21, 23, 27, 28, 30]
    lss_it = [2, 1, 1, 1, 1, 1, 1, 1, 7, 3]

    def load_1d_resp(fpath: Path, c_code: str, nm: str) -> ROOT.TH2D:
        f = ROOT.TFile.Open(str(fpath), "READ")
        h_orig = f.Get(f"oneDimensionalJetPtUnfoldingResponse/oneDimensionalJetPtUnfoldingResponse_{c_code}")
        resp = ROOT.TH2D(nm, "", nb_1d, arr_1d, nb_1d, arr_1d)
        for ix in range(1, nb_1d + 1):
            ox = h_orig.GetXaxis().FindBin(0.5 * (edges_1d[ix - 1] + edges_1d[ix]))
            for iy in range(1, nb_1d + 1):
                oy = h_orig.GetYaxis().FindBin(0.5 * (edges_1d[iy - 1] + edges_1d[iy]))
                resp.SetBinContent(ix, iy, h_orig.GetBinContent(ox, oy))
                resp.SetBinError(ix, iy, h_orig.GetBinError(ox, oy))
        f.Close()
        clean_2d(resp)
        return resp

    for ctag, sys_txt, _, sel_txt, _, fp_dm, fp_py, _, _, _, c_code, _ in unf_classes:
        resp_dm = load_1d_resp(fp_dm, c_code, f"r1d_dm_{ctag}")
        resp_py = load_1d_resp(fp_py, c_code, f"r1d_py_{ctag}")
        h_reco = resp_dm.ProjectionX(f"hrec1d_{ctag}")
        h_truth = resp_dm.ProjectionY(f"htru1d_{ctag}")
        roo_py = ROOT.RooUnfoldResponse(resp_py.ProjectionX(f"hrecpy_{ctag}"), resp_py.ProjectionY(f"htrupy_{ctag}"), resp_py)

        unfs, folds = [], []
        for it in iters_1d:
            ub = ROOT.RooUnfoldBayes(roo_py, h_reco, it)
            uh = ub.Hunfold().Clone(f"u1d_{ctag}_{it}")
            fh = forward_fold(uh, resp_py)
            unfs.append(uh); folds.append(fh)

        def norm1d(h):
            h.Scale(1.0, "width")
            ig = h.Integral(h.FindBin(30.1), h.FindBin(299.9), "width")
            if ig > 0:
                h.Scale(1.0 / ig)

        norm1d(h_reco); norm1d(h_truth)
        for u in unfs: norm1d(u)
        for fl in folds: norm1d(fl)

        # (1) 1D Response Matrix
        c1 = cis.make_single_canvas(f"c_s4_1dr_{idx}", logx=False, logy=False, logz=True, right=0.16)
        cis.style_frame(resp_dm, "p_{T,jet}^{reco} (GeV)", "p_{T,jet}^{gen} (GeV)")
        resp_dm.GetZaxis().SetLabelFont(42); resp_dm.GetZaxis().SetLabelSize(0.036)
        resp_dm.Draw("COLZ")
        t1 = cis.draw_label(0.18, 0.84, sel_txt, size=0.036)
        cis.draw_cms_header(c1, sys_txt, x_right=0.84)
        c1.RedrawAxis()
        cis.save_pdf(c1, IND_DIR, f"S4_{idx:02d}_Unfolding_1DJetPt_Response_{ctag}.pdf")
        idx += 1; count += 1

        # (2) 1D Unfolded vs Generator Truth — NO Reco Jets Curve! Tight Ratio Zoom showing real iteration differences!
        c2, pup2, pdn2 = cis.make_split_canvas(f"c_s4_1du_{idx}", logx=False, logy_top=True)
        pup2.cd()
        fru2 = ROOT.TH1D(f"fru2_{idx}", "", nb_1d, arr_1d)
        cis.style_frame(fru2, "", "(1/N) dN_{jet} / dp_{T,jet} (GeV^{-1})", is_split_top=True)
        fru2.SetMinimum(max(h_truth.GetMinimum(0) * 0.3, 1e-10))
        fru2.SetMaximum(h_truth.GetMaximum() * 5.0)
        fru2.Draw("AXIS")

        h_truth.SetLineColor(ROOT.kBlack); h_truth.SetLineWidth(1); h_truth.Draw("HIST SAME")
        leg2 = cis.make_legend(0.30, 0.50, 0.94, 0.87, tsize=0.032, ncols=2)
        leg2.AddEntry(h_truth, "Gen. level jets", "l")
        r_unfs = []
        for it, u, col, mk, ls in zip(iters_1d, unfs, cols_it, mks_it, lss_it):
            for b in range(1, u.GetNbinsX() + 1): u.SetBinError(b, 0.0)
            thin_style(u, col, mk, 0.76, ls)
            u.Draw("P E1 SAME")
            leg2.AddEntry(u, f"{it} iter{' (nom.)' if it == 5 else ''}", "pl")
            ru = u.Clone(f"ru1d_{idx}_{it}"); ru.Divide(h_truth)
            for b in range(1, ru.GetNbinsX() + 1): ru.SetBinError(b, 0.0)
            thin_style(ru, col, mk, 0.76, ls)
            r_unfs.append(ru)
        t_sel2 = cis.draw_label(0.19, 0.12, sel_txt, size=0.040)
        leg2.Draw()
        cis.draw_cms_header(pup2, sys_txt, is_split_top=True)
        pup2.RedrawAxis()

        pdn2.cd()
        b1_1d = h_truth.FindBin(30.1); b2_1d = h_truth.FindBin(199.9)
        rlo, rhi = compute_tight_zoom(r_unfs, b1_1d, b2_1d, min_half=0.0055, max_half=0.055)
        frd2 = ROOT.TH1D(f"frd2_{idx}", "", nb_1d, arr_1d)
        cis.style_frame(frd2, "p_{T,jet} (GeV)", "Unf. / Truth", is_split_bot=True)
        frd2.SetMinimum(rlo); frd2.SetMaximum(rhi); frd2.Draw("AXIS")
        ul2 = cis.draw_unity_and_grid(20.0, 500.0, rlo, rhi)
        for ru in r_unfs:
            ru.Draw("P E1 SAME")
        pdn2.RedrawAxis()
        cis.save_pdf(c2, IND_DIR, f"S4_{idx:02d}_Unfolding_1DJetPt_Iterations_{ctag}.pdf")
        idx += 1; count += 1

        # (3) 1D Refolding vs Measured
        c3, pup3, pdn3 = cis.make_split_canvas(f"c_s4_1df_{idx}", logx=False, logy_top=True)
        pup3.cd()
        fru3 = ROOT.TH1D(f"fru3_{idx}", "", nb_1d, arr_1d)
        cis.style_frame(fru3, "", "(1/N) dN_{jet} / dp_{T,jet} (GeV^{-1})", is_split_top=True)
        fru3.SetMinimum(max(h_reco.GetMinimum(0) * 0.3, 1e-10))
        fru3.SetMaximum(h_reco.GetMaximum() * 5.0)
        fru3.Draw("AXIS")
        h_reco.SetLineColor(ROOT.kBlack); h_reco.SetLineWidth(1); h_reco.Draw("HIST SAME")
        leg3 = cis.make_legend(0.30, 0.50, 0.94, 0.87, tsize=0.032, ncols=2)
        leg3.AddEntry(h_reco, "Measured jets", "l")
        r_folds = []
        for it, fl, col, mk, ls in zip(iters_1d, folds, cols_it, mks_it, lss_it):
            for b in range(1, fl.GetNbinsX() + 1): fl.SetBinError(b, 0.0)
            thin_style(fl, col, mk, 0.76, ls)
            fl.Draw("P E1 SAME")
            leg3.AddEntry(fl, f"Folded ({it} iter)", "pl")
            rf = fl.Clone(f"rf1d_{idx}_{it}"); rf.Divide(h_reco)
            for b in range(1, rf.GetNbinsX() + 1): rf.SetBinError(b, 0.0)
            thin_style(rf, col, mk, 0.76, ls)
            r_folds.append(rf)
        t_sel3 = cis.draw_label(0.19, 0.12, sel_txt, size=0.040)
        leg3.Draw()
        cis.draw_cms_header(pup3, sys_txt, is_split_top=True)
        pup3.RedrawAxis()

        pdn3.cd()
        rlo3, rhi3 = compute_tight_zoom(r_folds, b1_1d, b2_1d, min_half=0.0055, max_half=0.045)
        frd3 = ROOT.TH1D(f"frd3_{idx}", "", nb_1d, arr_1d)
        cis.style_frame(frd3, "p_{T,jet} (GeV)", "Fold / Meas.", is_split_bot=True)
        frd3.SetMinimum(rlo3); frd3.SetMaximum(rhi3); frd3.Draw("AXIS")
        ul3 = cis.draw_unity_and_grid(20.0, 500.0, rlo3, rhi3)
        for rf in r_folds:
            rf.Draw("P E1 SAME")
        pdn3.RedrawAxis()
        cis.save_pdf(c3, IND_DIR, f"S4_{idx:02d}_Unfolding_1DJetPt_Refolding_{ctag}.pdf")
        idx += 1; count += 1

    # --- 4B: 2D (Delta r x pT,jet) Pure-Signal Response Matrices Per Centrality Class ---
    for ctag, sys_txt, _, sel_txt, _, fp_dm, _, _, _, _, c_code, _ in unf_classes:
        for ti, ttag, tlbl in [(0, "T0p5", "p_{T}^{ch} > 0.5 GeV"), (1, "T1p0", "p_{T}^{ch} > 1.0 GeV")]:
            f = ROOT.TFile.Open(str(fp_dm), "READ")
            h2 = f.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{c_code}T{ti}").Clone(f"h2d_{idx}")
            h2.SetDirectory(0)
            f.Close()
            clean_2d(h2)
            c2d = cis.make_single_canvas(f"c_s4_2dr_{idx}", logx=False, logy=False, logz=True, right=0.16)
            cis.style_frame(h2, "Reco (#Deltar #otimes p_{T,jet} bin)", "Gen (#Deltar #otimes p_{T,jet} bin)")
            h2.GetZaxis().SetLabelFont(42); h2.GetZaxis().SetLabelSize(0.036)
            zmax = max(h2.GetMaximum(), 1.0)
            h2.SetMinimum(max(zmax * 1e-6, 1e-9)); h2.SetMaximum(zmax * 2.0)
            h2.Draw("COLZ")
            t1 = cis.draw_label(0.18, 0.84, f"{sel_txt}, {tlbl}", size=0.035)
            cis.draw_cms_header(c2d, sys_txt, x_right=0.84)
            c2d.RedrawAxis()
            cis.save_pdf(c2d, IND_DIR, f"S4_{idx:02d}_Unfolding_2DResponseMatrix_{ctag}_{ttag}.pdf")
            idx += 1; count += 1

    # --- 4C & 4D: 2D EEC D'Agostini Iteration Convergence & Matrix Inversion Per Centrality Class ---
    # Uses pythiaPrior response on dataMatched pseudo-data (NO Reco Curve, Tight Ratio!) so real iteration convergence is visible!
    jbins_5 = [
        (3, "J30to40",   "30 < p_{T,jet} < 40 GeV"),
        (4, "J40to60",   "40 < p_{T,jet} < 60 GeV"),
        (5, "J60to80",   "60 < p_{T,jet} < 80 GeV"),
        (6, "J80to100",  "80 < p_{T,jet} < 100 GeV"),
        (7, "J100to200", "100 < p_{T,jet} < 200 GeV"),
    ]
    for ctag, sys_txt, sys_dat_txt, sel_txt, sel_dat_txt, fp_dm, fp_py, _, _, fp_dat, c_code, c_dat_idx in unf_classes:
        htag = f"{c_code}T1"
        f_dm = ROOT.TFile.Open(str(fp_dm), "READ")
        hm_dm = f_dm.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{htag}").Clone(f"hmdm_{ctag}"); hm_dm.SetDirectory(0)
        ht_dm = f_dm.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{htag}").Clone(f"htdm_{ctag}"); ht_dm.SetDirectory(0)
        hr_dm = f_dm.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{htag}").Clone(f"hrdm_{ctag}"); hr_dm.SetDirectory(0)
        f_dm.Close()

        f_py = ROOT.TFile.Open(str(fp_py), "READ")
        hm_py = f_py.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{htag}").Clone(f"hmpy_{ctag}"); hm_py.SetDirectory(0)
        ht_py = f_py.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{htag}").Clone(f"htpy_{ctag}"); ht_py.SetDirectory(0)
        hr_py = f_py.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{htag}").Clone(f"hrpy_{ctag}"); hr_py.SetDirectory(0)
        f_py.Close()

        for h in (hm_dm, ht_dm, hm_py, ht_py): clean_1d(h)
        for h in (hr_dm, hr_py): clean_2d(h)

        roo_py = ROOT.RooUnfoldResponse(hm_py, ht_py, hr_py)
        roo_dm = ROOT.RooUnfoldResponse(hm_dm, ht_dm, hr_dm)

        h_unfs = []
        for it in iters_1d:
            ub = ROOT.RooUnfoldBayes(roo_py, hm_dm, it)
            ub.HandleFakes(True)
            h_unfs.append(ub.Hunfold(ROOT.RooUnfolding.kNoError).Clone(f"hu4c_{ctag}_{it}"))

        inv_alg = ROOT.RooUnfoldInvert(roo_py, hm_dm)
        h_inv_flat = inv_alg.Hunfold(ROOT.RooUnfolding.kNoError).Clone(f"hinv4d_{ctag}")
        h_bay5_flat = h_unfs[iters_1d.index(5)]

        for jb, jtag, jlbl in jbins_5:
            sT = extract_dr_slice_hist(ht_dm, jb, f"sT4c_{idx}")
            sUs = [extract_dr_slice_hist(hu, jb, f"sU4c_{idx}_{it}") for it, hu in zip(iters_1d, h_unfs)]
            b1 = sT.GetXaxis().FindBin(cis.DR_MIN + 1e-4)
            b2 = sT.GetXaxis().FindBin(cis.DR_MAX - 1e-4)

            c, pup, pdn = cis.make_split_canvas(f"c_s4it_{idx}", logx=True, logy_top=True)
            pup.cd()
            fru = ROOT.TH1D(f"fru_s4it_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
            cis.style_frame(fru, "", "EEC", is_split_top=True)
            fru.SetMinimum(0.035); fru.SetMaximum(sT.GetMaximum() * 4.2); fru.Draw("AXIS")

            gT = hist_to_win_graph(sT, ROOT.kBlack, 21, 0.72, zero_yerr=True)
            gT.Draw("P E1 SAME")

            leg = cis.make_legend(0.18, 0.04, 0.92, 0.39, tsize=0.032, ncols=2)
            leg.AddEntry(gT, "Gen. level ref.", "pl")
            r_hists, r_graphs, u_graphs = [], [], []
            for it, su, col, mk, ls in zip(iters_1d, sUs, cols_it, mks_it, lss_it):
                gu = hist_to_win_graph(su, col, mk, 0.74, lstyle=ls, zero_yerr=True)
                gu.Draw("P E1 SAME")
                u_graphs.append(gu)
                leg.AddEntry(gu, f"D'Agostini ({it} iter{' nom.' if it == 5 else ''})", "pl")
                ru = su.Clone(f"ru4c_{idx}_{it}"); ru.Divide(sT)
                r_hists.append(ru)
                r_graphs.append(hist_to_win_graph(ru, col, mk, 0.74, lstyle=ls, zero_yerr=True))

            t1 = cis.draw_label(0.19, 0.83, f"{sel_txt}, |#eta_{{jet}}| < 1.6", size=0.040)
            t2 = cis.draw_label(0.19, 0.76, f"{jlbl}, p_{{T}}^{{ch}} > 1.0 GeV, n = 1", size=0.039)
            leg.Draw()
            cis.draw_cms_header(pup, sys_txt, is_split_top=True)
            pup.RedrawAxis()

            pdn.cd()
            rlo, rhi = compute_tight_zoom(r_hists, b1, b2, min_half=0.0035, max_half=0.045)
            frd = ROOT.TH1D(f"frd_s4it_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
            cis.style_frame(frd, "#Deltar", "Ratio to truth", is_split_bot=True)
            frd.SetMinimum(rlo); frd.SetMaximum(rhi); frd.Draw("AXIS")
            ul = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)
            for rg in r_graphs:
                rg.Draw("P E1 SAME")
            pdn.RedrawAxis()

            cis.save_pdf(c, IND_DIR, f"S4_{idx:02d}_Unfolding_DAgostini_Iterations_{ctag}_{jtag}_T1p0.pdf")
            idx += 1; count += 1

        # --- 4D: Matrix Inversion vs D'Agostini (5 iter) Per Centrality Class (NO Reco Curve, Tight Ratio!) ---
        for jb, jtag, jlbl in [(4, "J40to60", "40 < p_{T,jet} < 60 GeV"), (7, "J100to200", "100 < p_{T,jet} < 200 GeV")]:
            sT = extract_dr_slice_hist(ht_dm, jb, f"sT4d_{idx}")
            sI = extract_dr_slice_hist(h_inv_flat, jb, f"sI4d_{idx}")
            sB = extract_dr_slice_hist(h_bay5_flat, jb, f"sB4d_{idx}")
            b1 = sT.GetXaxis().FindBin(cis.DR_MIN + 1e-4)
            b2 = sT.GetXaxis().FindBin(cis.DR_MAX - 1e-4)

            rI = sI.Clone(f"rI4d_{idx}"); rI.Divide(sT)
            rB = sB.Clone(f"rB4d_{idx}"); rB.Divide(sT)

            gT = hist_to_win_graph(sT, ROOT.kBlack,     21, 0.78, zero_yerr=True)
            gI = hist_to_win_graph(sI, ROOT.kAzure + 2, 24, 0.82, zero_yerr=True)
            gB = hist_to_win_graph(sB, ROOT.kRed + 1,   20, 0.80, zero_yerr=True)
            grI = hist_to_win_graph(rI, ROOT.kAzure + 2, 24, 0.82, zero_yerr=True)
            grB = hist_to_win_graph(rB, ROOT.kRed + 1,   20, 0.80, zero_yerr=True)

            cm, pupm, pdnm = cis.make_split_canvas(f"c_s4mi_{idx}", logx=True, logy_top=True)
            pupm.cd()
            frum = ROOT.TH1D(f"frum_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
            cis.style_frame(frum, "", "EEC", is_split_top=True)
            frum.SetMinimum(0.035); frum.SetMaximum(sT.GetMaximum() * 3.8); frum.Draw("AXIS")
            gT.Draw("P E1 SAME"); gI.Draw("P E1 SAME"); gB.Draw("P E1 SAME")

            t1 = cis.draw_label(0.19, 0.38, f"{sel_txt}, |#eta_{{jet}}| < 1.6", size=0.040)
            t2 = cis.draw_label(0.19, 0.31, f"{jlbl}, p_{{T}}^{{ch}} > 1.0 GeV, n = 1", size=0.039)
            legm = cis.make_legend(0.19, 0.07, 0.82, 0.28, tsize=0.040)
            legm.AddEntry(gT, "Generator level reference", "pl")
            legm.AddEntry(gI, "Matrix inversion", "pl")
            legm.AddEntry(gB, "D'Agostini (5 iter)", "pl")
            legm.Draw()
            cis.draw_cms_header(pupm, sys_txt, is_split_top=True)
            pupm.RedrawAxis()

            pdnm.cd()
            rlo, rhi = compute_tight_zoom([rI, rB], b1, b2, min_half=0.0035, max_half=0.045)
            frdm = ROOT.TH1D(f"frdm_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
            cis.style_frame(frdm, "#Deltar", "Ratio to truth", is_split_bot=True)
            frdm.SetMinimum(rlo); frdm.SetMaximum(rhi); frdm.Draw("AXIS")
            ulm = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)
            grI.Draw("P E1 SAME"); grB.Draw("P E1 SAME")
            pdnm.RedrawAxis()

            cis.save_pdf(cm, IND_DIR, f"S4_{idx:02d}_Unfolding_MatrixInversion_vs_DAgostini_{ctag}_{jtag}.pdf")
            idx += 1; count += 1

        # --- 4F: Run-3 DATA Unfolding Iteration Convergence (1, 2, 4, 5, 6, 8 iter vs 5 iter, NO Reco Curve, Tight Ratio!) ---
        fd = ROOT.TFile.Open(str(fp_dat), "READ")
        h_dat_flat = hm_dm.Clone(f"hdatflat_{ctag}"); h_dat_flat.Reset("ICES")
        n_j_tot = hm_dm.GetNbinsX() // cis.N_DR
        for j_i in range(2, min(n_j_tot, 10)):
            def gp(pair: str):
                return fd.Get(f"energyEnergyCorrelator/{pair}/energyEnergyCorrelator{pair}_C{c_dat_idx}T1J{j_i}")
            h_raw = gp("SignalConePair")
            if not h_raw:
                continue
            h_bkg = gp("SignalMixedConePair").Clone(f"tmpb_{ctag}_{j_i}"); h_bkg.Scale(0.5)
            h_bkg.Add(gp("SignalSecondMixedConePair"), 0.5)
            h_bkg.Add(gp("MixedConePair"), 0.5)
            h_bkg.Add(gp("SecondMixedConePair"), 0.5)
            h_bkg.Add(gp("MixedMixedConePair"), -1.0)
            for b_dr in range(1, cis.N_DR + 1):
                w = cis.DELTA_R_EDGES[b_dr] - cis.DELTA_R_EDGES[b_dr - 1]
                val = max(0.0, (h_raw.GetBinContent(b_dr) - h_bkg.GetBinContent(b_dr)) * w)
                h_dat_flat.SetBinContent(j_i * cis.N_DR + b_dr, val)
        fd.Close()
        clean_1d(h_dat_flat)

        h_dat_unfs = []
        for it in iters_1d:
            ubd = ROOT.RooUnfoldBayes(roo_dm, h_dat_flat, it)
            ubd.HandleFakes(True)
            h_dat_unfs.append(ubd.Hunfold(ROOT.RooUnfolding.kNoError).Clone(f"hudat_{ctag}_{it}"))
        h_dat_nom5 = h_dat_unfs[iters_1d.index(5)]

        for jb, jtag, jlbl in jbins_5:
            sNom = extract_dr_slice_hist(h_dat_nom5, jb, f"sNom_{idx}")
            sDUs = [extract_dr_slice_hist(hu, jb, f"sDU_{idx}_{it}") for it, hu in zip(iters_1d, h_dat_unfs)]
            b1 = sNom.GetXaxis().FindBin(cis.DR_MIN + 1e-4)
            b2 = sNom.GetXaxis().FindBin(cis.DR_MAX - 1e-4)

            cd, pupd, pdnd = cis.make_split_canvas(f"c_s4dit_{idx}", logx=True, logy_top=True)
            pupd.cd()
            frud = ROOT.TH1D(f"frud_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
            cis.style_frame(frud, "", "EEC", is_split_top=True)
            frud.SetMinimum(0.035); frud.SetMaximum(sNom.GetMaximum() * 4.2); frud.Draw("AXIS")

            legd = cis.make_legend(0.18, 0.04, 0.92, 0.37, tsize=0.032, ncols=2)
            r_dhists, r_dgraphs, u_dgraphs = [], [], []
            for it, su, col, mk, ls in zip(iters_1d, sDUs, cols_it, mks_it, lss_it):
                gu = hist_to_win_graph(su, col, mk, 0.74, lstyle=ls, zero_yerr=True)
                gu.Draw("P E1 SAME")
                u_dgraphs.append(gu)
                legd.AddEntry(gu, f"D'Agostini ({it} iter{' nom.' if it == 5 else ''})", "pl")
                ru = su.Clone(f"rudat_{idx}_{it}"); ru.Divide(sNom)
                r_dhists.append(ru)
                r_dgraphs.append(hist_to_win_graph(ru, col, mk, 0.74, lstyle=ls, zero_yerr=True))

            t1 = cis.draw_label(0.19, 0.83, f"{sel_dat_txt}, |#eta_{{jet}}| < 1.6", size=0.040)
            t2 = cis.draw_label(0.19, 0.76, f"{jlbl}, p_{{T}}^{{ch}} > 1.0 GeV, n = 1", size=0.039)
            legd.Draw()
            cis.draw_cms_header(pupd, sys_dat_txt, is_split_top=True)
            pupd.RedrawAxis()

            pdnd.cd()
            rlo, rhi = compute_tight_zoom(r_dhists, b1, b2, min_half=0.0035, max_half=0.045)
            frdd = ROOT.TH1D(f"frdd_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
            cis.style_frame(frdd, "#Deltar", "Iter / 5 iter", is_split_bot=True)
            frdd.SetMinimum(rlo); frdd.SetMaximum(rhi); frdd.Draw("AXIS")
            uld = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)
            for rg in r_dgraphs:
                rg.Draw("P E1 SAME")
            pdnd.RedrawAxis()

            cis.save_pdf(cd, IND_DIR, f"S4_{idx:03d}_Unfolding_Data_Iterations_{ctag}_{jtag}_T1p0.pdf")
            idx += 1; count += 1

    # --- 4E: Independent Half-A / Half-B Split-Sample Closure & Chi2/ndf Per Centrality Class (1..20 iterations!) ---
    n_iter_max = 20
    show_iters = [1, 2, 3, 4, 5, 6, 8, 12, 16, 20]
    show_cols = cols_it
    show_mks = mks_it

    chi2_cache_path = SCRATCH / "stage4_split_chi2_20iter.json"
    import json as _json
    chi2_cache = _json.loads(chi2_cache_path.read_text()) if chi2_cache_path.is_file() else {}

    for ctag, sys_txt, _, sel_txt, _, _, _, pA, pB, _, c_code, _ in unf_classes:
        htag = f"{c_code}T1"
        fA = ROOT.TFile.Open(str(pA), "READ"); fB = ROOT.TFile.Open(str(pB), "READ")
        mA = fA.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{htag}").Clone(f"mA_{ctag}"); mA.SetDirectory(0)
        tA = fA.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{htag}").Clone(f"tA_{ctag}"); tA.SetDirectory(0)
        rA = fA.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{htag}").Clone(f"rA_{ctag}"); rA.SetDirectory(0)
        mB = fB.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{htag}").Clone(f"mB_{ctag}"); mB.SetDirectory(0)
        tB = fB.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{htag}").Clone(f"tB_{ctag}"); tB.SetDirectory(0)
        rB = fB.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{htag}").Clone(f"rB_{ctag}"); rB.SetDirectory(0)
        fA.Close(); fB.Close()
        for h in (mA, tA, mB, tB): clean_1d(h)
        for h in (rA, rB): clean_2d(h)

        rooA = ROOT.RooUnfoldResponse(mA, tA, rA)
        rooB = ROOT.RooUnfoldResponse(mB, tB, rB)
        need_all_20 = ctag not in chi2_cache
        unf_B_with_A, unf_A_with_B = {}, {}
        eval_iters = list(range(1, n_iter_max + 1)) if need_all_20 else show_iters
        for k in eval_iters:
            b1 = ROOT.RooUnfoldBayes(rooA, mB, k); b1.HandleFakes(True)
            unf_B_with_A[k] = b1.Hunfold(ROOT.RooUnfolding.kErrors).Clone(f"uba_{ctag}_{k}")
            b2 = ROOT.RooUnfoldBayes(rooB, mA, k); b2.HandleFakes(True)
            unf_A_with_B[k] = b2.Hunfold(ROOT.RooUnfolding.kErrors).Clone(f"uab_{ctag}_{k}")

        for jb, jtag, jlbl in [(4, "J40to60", "40 < p_{T,jet} < 60 GeV"), (7, "J100to200", "100 < p_{T,jet} < 200 GeV")]:
            sTB = extract_dr_slice_hist(tB, jb, f"stb_{idx}")
            sTA = extract_dr_slice_hist(tA, jb, f"sta_{idx}")
            cs = cis.make_single_canvas(f"c_s4sp_{idx}", logx=True, logy=False)

            graphs_sp = []
            devs = []
            for it, col, mk in zip(show_iters, show_cols, show_mks):
                u1 = extract_dr_slice_hist(unf_B_with_A[it], jb, f"u1_{idx}_{it}")
                u2 = extract_dr_slice_hist(unf_A_with_B[it], jb, f"u2_{idx}_{it}")
                g = ROOT.TGraphAsymmErrors()
                for b in range(5, 28):
                    xlo = sTB.GetXaxis().GetBinLowEdge(b)
                    xhi = sTB.GetXaxis().GetBinUpEdge(b)
                    xc = math.sqrt(xlo * xhi)
                    t1v, et1, v1, ev1 = sTB.GetBinContent(b), sTB.GetBinError(b), u1.GetBinContent(b), u1.GetBinError(b)
                    t2v, et2, v2, ev2 = sTA.GetBinContent(b), sTA.GetBinError(b), u2.GetBinContent(b), u2.GetBinError(b)
                    if t1v > 0 and t2v > 0 and v1 > 0 and v2 > 0:
                        r1 = v1 / t1v; er1 = r1 * math.hypot(ev1 / v1, et1 / t1v)
                        r2 = v2 / t2v; er2 = r2 * math.hypot(ev2 / v2, et2 / t2v)
                        ym = 0.5 * (r1 + r2)
                        em = 0.5 * math.hypot(er1, er2)
                        ip = g.GetN()
                        g.SetPoint(ip, xc, ym)
                        g.SetPointError(ip, xc - xlo, xhi - xc, em, em)
                        devs.append(abs(ym - 1.0) + em)
                thin_style(g, col, mk, 0.80)
                graphs_sp.append((it, g))

            half = min(0.14, max(0.028, (max(devs) * 1.35) if devs else 0.05))
            frs = ROOT.TH1D(f"frs_{idx}", "", 100, cis.DR_MIN, cis.DR_MAX)
            cis.style_frame(frs, "#Deltar", "Independent split unfolded / truth")
            frs.SetMinimum(1.0 - half); frs.SetMaximum(1.0 + half); frs.Draw("AXIS")
            uls = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 1.0 - half, 1.0 + half)
            legs = cis.make_legend(0.18, 0.16, 0.92, 0.40, tsize=0.031, ncols=2)
            for it, g in graphs_sp:
                g.Draw("P E1 SAME")
                legs.AddEntry(g, f"{it} iter{' (nom.)' if it == 5 else ''}", "pl")
            legs.Draw()
            t1 = cis.draw_label(0.19, 0.84, f"{sel_txt}, |#eta_{{jet}}| < 1.6", size=0.036)
            t2 = cis.draw_label(0.19, 0.78, f"{jlbl}, p_{{T}}^{{ch}} > 1.0 GeV, n = 1", size=0.035)
            cis.draw_cms_header(cs, sys_txt)
            cs.RedrawAxis()
            cis.save_pdf(cs, IND_DIR, f"S4_{idx:02d}_Unfolding_SplitSample_Closure_{ctag}_{jtag}.pdf")
            idx += 1; count += 1

        # Split-sample chi2/ndf vs iterations (1..20) across all 5 jet-pT bins
        cc2 = cis.make_single_canvas(f"c_s4c2_{idx}", logx=False, logy=False)
        frc2 = ROOT.TH1D(f"frc2_{idx}", "", 20, 0.5, 20.5)
        cis.style_frame(frc2, "Number of D'Agostini iterations", "Split-sample #chi^{2} / ndf")
        frc2.SetMinimum(0.0); frc2.SetMaximum(4.8); frc2.Draw("AXIS")
        ulc2 = cis.draw_unity_and_grid(0.5, 20.5, 0.0, 4.8)
        nom_ln = ROOT.TLine(5.0, 0.0, 5.0, 3.1)
        nom_ln.SetLineStyle(3); nom_ln.SetLineColor(ROOT.kRed + 1); nom_ln.SetLineWidth(1); nom_ln.Draw()

        j_c2_specs = [
            (3, "30 < p_{T,jet} < 40 GeV",   ROOT.kAzure + 2,  20),
            (4, "40 < p_{T,jet} < 60 GeV",   ROOT.kGreen + 2,  21),
            (5, "60 < p_{T,jet} < 80 GeV",   ROOT.kOrange + 7, 22),
            (6, "80 < p_{T,jet} < 100 GeV",  ROOT.kViolet + 1, 24),
            (7, "100 < p_{T,jet} < 200 GeV", ROOT.kRed + 1,    25),
        ]
        if need_all_20:
            chi2_cache[ctag] = {}
        legc2 = cis.make_legend(0.18, 0.61, 0.94, 0.78, tsize=0.031, ncols=2)
        keep_c2 = []
        for jb, jlbl, col, mk in j_c2_specs:
            gc = ROOT.TGraph()
            if need_all_20:
                sTB = extract_dr_slice_hist(tB, jb, f"c2tb_{idx}_{jb}")
                sTA = extract_dr_slice_hist(tA, jb, f"c2ta_{idx}_{jb}")
                vals_20 = []
                for k in range(1, n_iter_max + 1):
                    u1 = extract_dr_slice_hist(unf_B_with_A[k], jb, f"c2u1_{idx}_{jb}_{k}")
                    u2 = extract_dr_slice_hist(unf_A_with_B[k], jb, f"c2u2_{idx}_{jb}_{k}")
                    c2_sum, ndf = 0.0, 0
                    for b in range(5, 28):
                        for sT_h, sU_h in ((sTB, u1), (sTA, u2)):
                            tv, et, uv, eu = sT_h.GetBinContent(b), sT_h.GetBinError(b), sU_h.GetBinContent(b), sU_h.GetBinError(b)
                            if tv > 0 and uv > 0:
                                r = uv / tv
                                er = r * math.hypot(eu / uv, et / tv)
                                if er > 0:
                                    c2_sum += ((r - 1.0) / er) ** 2
                                    ndf += 1
                    vals_20.append(c2_sum / max(1, ndf))
                chi2_cache[ctag][str(jb)] = vals_20
            for k_idx, yv in enumerate(chi2_cache[ctag][str(jb)]):
                gc.SetPoint(k_idx, float(k_idx + 1), float(yv))
            thin_style(gc, col, mk, 0.80)
            gc.Draw("LP SAME")
            legc2.AddEntry(gc, jlbl, "pl")
            keep_c2.append(gc)
        legc2.AddEntry(nom_ln, "Nominal N_{iter} = 5", "l")
        legc2.Draw()
        t1 = cis.draw_label(0.19, 0.85, f"{sel_txt}, |#eta_{{jet}}| < 1.6", size=0.035)
        t2 = cis.draw_label(0.19, 0.80, "p_{T}^{ch} > 1.0 GeV, n = 1", size=0.034)
        cis.draw_cms_header(cc2, sys_txt)
        cc2.RedrawAxis()
        cis.save_pdf(cc2, IND_DIR, f"S4_{idx:02d}_Unfolding_SplitSample_Chi2vsIter_{ctag}.pdf")
        idx += 1; count += 1

    chi2_cache_path.write_text(_json.dumps(chi2_cache, indent=2) + "\n")

    return count


def main() -> None:
    cis.init_cms_internal_style()
    IND_DIR.mkdir(parents=True, exist_ok=True)
    only_s4 = "--only-stage4" in sys.argv
    if only_s4:
        for p in list(IND_DIR.glob("S4_*.pdf")):
            p.unlink()
        n3 = 0
    else:
        for p in list(IND_DIR.glob("S3_*.pdf")) + list(IND_DIR.glob("S4_*.pdf")):
            p.unlink()
        n3 = render_stage_3()
    n4 = render_stage_4()
    print(f"[Stages 3-4 individual PDFs complete] total={n3+n4} (S3={n3}, S4={n4})", flush=True)


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
