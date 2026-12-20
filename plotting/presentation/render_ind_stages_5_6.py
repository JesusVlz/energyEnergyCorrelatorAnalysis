#!/usr/bin/env python3
"""Render ALL individual Stage 5 (Uncertainties) and Stage 6 (Results & Theory)
figures as standalone single-plot .pdf files in figures/presentation_individual/
strictly obeying all 6 new guidelines and media_1797102964100_304246aa.png:
  - Guideline #1: Integrated 0-100% is rendered in SEPARATE plots using the same
    nominal withPileupFilter selection (final_signoff_eta1p6_bundle.npz); centrality
    evolution plots (0-30%, 30-50%, 50-90%) STRICTLY EXCLUDE 0-100%.
  - Guideline #4: 'pp' everywhere (never 'ppRef').
  - Guideline #5: CMS Internal thin non-bold style (LineWidth=1, font=42, horizontal bin-width bars,
    soft translucent systematic boxes with LineWidth=0, gray 'Syst. uncert.' legend swatch).
  - Guideline #6: 1 plot = 1 individual .pdf file in figures/presentation_individual/.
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

REPO = cis.resolve_repo_root()
PR7_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws")
IND_DIR = REPO / "figures" / "presentation_individual"
CACHE_DIR = REPO / "projected" / "final_signoff_eta1p6"
SCRATCH = CACHE_DIR

JET_BINS_5 = [
    ("J3",  "J30to40",   "30 < p_{T,jet} < 40 GeV"),
    ("J4",  "J40to60",   "40 < p_{T,jet} < 60 GeV"),
    ("J5",  "J60to80",   "60 < p_{T,jet} < 80 GeV"),
    ("J6",  "J80to100",  "80 < p_{T,jet} < 100 GeV"),
    ("J7",  "J100to200", "100 < p_{T,jet} < 200 GeV"),
]
JET_BINS_6 = JET_BINS_5 + [("J45", "J40to80", "40 < p_{T,jet} < 80 GeV")]

# Active pure Run-3 Tier-A PRE-mode systematic sources in thin non-bold LineWidth=1 style.
# Only 3 pending Tier-B holders remain in OO (JES, JER, track selection); single-track efficiency is explicitly included.
TIER_A_OO_CENT_SOURCES = [
    ("unfoldingTruth",        "Unfolding prior shape",   ROOT.kGreen + 2,   1),
    ("backgroundSubtraction", "Background subtraction",  ROOT.kViolet - 6,  1),
    ("trackPairEfficiency",   "Track-pair efficiency",   ROOT.kCyan + 2,    2),
    ("monteCarloStatistics",  "MC unfolding statistics", ROOT.kAzure - 7,   9),
    ("unfoldingIterations",   "Unfolding iterations",    ROOT.kOrange + 7,  7),
    ("centralityShift",       "Centrality shift",        ROOT.kRed + 1,     3),
    ("trackEfficiency",       "Single-track efficiency", ROOT.kMagenta + 2, 5),
]
TIER_A_OO_0TO100_SOURCES = [
    ("unfoldingTruth",        "Unfolding prior shape",   ROOT.kGreen + 2,   1),
    ("backgroundSubtraction", "Background subtraction",  ROOT.kViolet - 6,  1),
    ("trackPairEfficiency",   "Track-pair efficiency",   ROOT.kCyan + 2,    2),
    ("monteCarloStatistics",  "MC unfolding statistics", ROOT.kAzure - 7,   9),
    ("unfoldingIterations",   "Unfolding iterations",    ROOT.kOrange + 7,  7),
    ("trackEfficiency",       "Single-track efficiency", ROOT.kMagenta + 2, 5),
]
TIER_A_PP_SOURCES = [
    ("unfoldingTruth",        "Unfolding prior shape",   ROOT.kGreen + 2,   1),
    ("monteCarloStatistics",  "MC unfolding statistics", ROOT.kAzure - 7,   9),
    ("unfoldingIterations",   "Unfolding iterations",    ROOT.kOrange + 7,  7),
    ("trackEfficiency",       "Single-track efficiency", ROOT.kMagenta + 2, 5),
]
TIER_A_OO_SOURCES = TIER_A_OO_CENT_SOURCES
AN_SYST_SOURCES = TIER_A_OO_CENT_SOURCES


def thin_style(obj, color: int, marker: int, msize: float = 0.80, lstyle: int = 1) -> None:
    obj.SetLineColor(color)
    obj.SetLineWidth(1)
    obj.SetLineStyle(lstyle)
    obj.SetMarkerColor(color)
    obj.SetMarkerStyle(marker)
    obj.SetMarkerSize(msize)


def get_curve_arrays(bundle, kind: str, base_key: str):
    p_pref = "r_" if kind == "r" else ""
    y = bundle[f"{kind}__{base_key}"][cis.WIN]
    st = bundle[f"{p_pref}stat_blk__{base_key}"][cis.WIN]
    sy = bundle[f"{p_pref}syst_tot__{base_key}"][cis.WIN]
    return y, st, sy


def build_bundle_curve(bundle, kind: str, base_key: str, color: int, marker: int = 20,
                       msize: float = 0.82, draw_syst: bool = True):
    edges_w = cis.DELTA_R_EDGES[cis.WIN.start : cis.WIN.stop + 1]
    y, st, sy = get_curve_arrays(bundle, kind, base_key)
    return cis.build_cms_histogram_curve(edges_w, y, st, sy, color, marker=marker, msize=msize, draw_syst=draw_syst)


# ==============================================================================
# STAGE 5: Uncertainties (1 plot = 1 individual PDF, thin LineWidth=1 CMS Internal)
# ==============================================================================
def render_stage_5(base_npz) -> int:
    ROOT.gStyle.SetPalette(ROOT.kLightTemperature)
    edges_w = array("d", cis.DELTA_R_EDGES[cis.WIN.start : cis.WIN.stop + 1])
    nb_w = len(edges_w) - 1
    edges_all = array("d", cis.DELTA_R_EDGES)
    nb_all = len(edges_all) - 1

    idx = 1
    count = 0

    # --- 5A: B=50 Block-Resampled Statistical Covariance Diagnostics ---
    for mkey, sys_txt, sel_txt, ctag in [
        ("corr_q_jk__C0-30__n1__T1p0__J3",      "OO (5.36 TeV)", "Cent: 0-30%, 30 < p_{T,jet} < 40 GeV, p_{T}^{ch} > 1.0 GeV",  "OO_Cent0to30"),
        ("corr_q_jk__noCentSel__n1__T1p0__J45", "OO (5.36 TeV)", "Cent: 0-100%, 40 < p_{T,jet} < 80 GeV, p_{T}^{ch} > 1.0 GeV", "OO_0to100_Separate"),
        ("corr_q_jk__ppRef__n1__T1p0__J3",      "pp (5.36 TeV)", "Inclusive, 30 < p_{T,jet} < 40 GeV, p_{T}^{ch} > 1.0 GeV",    "pp"),
    ]:
        if mkey not in base_npz:
            continue
        c = cis.make_single_canvas(f"c_s5corr_{idx}", logx=True, logy=True, right=0.17)
        mat = base_npz[mkey]
        h2 = ROOT.TH2D(f"h2_s5c_{idx}", "", nb_w, edges_w, nb_w, edges_w)
        for ix in range(nb_w):
            for iy in range(nb_w):
                h2.SetBinContent(ix + 1, iy + 1, float(mat[iy, ix]))
        cis.style_frame(h2, "#Deltar_{j}", "#Deltar_{i}")
        h2.GetZaxis().SetTitle("Corr_{JK}(q_{i}, q_{j})")
        h2.GetZaxis().SetTitleFont(42); h2.GetZaxis().SetLabelFont(42)
        h2.GetZaxis().SetTitleSize(0.042); h2.GetZaxis().SetLabelSize(0.036); h2.GetZaxis().SetTitleOffset(1.22)
        h2.SetMinimum(-0.65); h2.SetMaximum(1.0)
        h2.Draw("COLZ")
        t1 = cis.draw_label(0.18, 0.85, sel_txt, size=0.031)
        cis.draw_cms_header(c, sys_txt, x_right=0.83)
        c.RedrawAxis()
        cis.save_pdf(c, IND_DIR, f"S5_{idx:02d}_Uncertainties_BlockCorrMatrix_B50_{ctag}.pdf")
        idx += 1; count += 1

    # Signal-background correlation rho_RB: Centrality evolution (NO 0-100%) & Separate 0-100%
    for sfx, curve_list in [
        ("CentralityEvolution", [
            ("C0-30__n1__T1p0__J3",  "OO 0-30% (30 < p_{T,jet} < 40 GeV)",  ROOT.kRed + 1,    20),
            ("C30-50__n1__T1p0__J3", "OO 30-50% (30 < p_{T,jet} < 40 GeV)", ROOT.kOrange + 7, 21),
            ("C50-90__n1__T1p0__J3", "OO 50-90% (30 < p_{T,jet} < 40 GeV)", ROOT.kGreen + 2,  22),
            ("ppRef__n1__T1p0__J3",  "pp (30 < p_{T,jet} < 40 GeV)",        ROOT.kBlack,      24),
        ]),
        ("OO_0to100_Separate", [
            ("noCentSel__n1__T1p0__J3",  "OO 0-100% (30 < p_{T,jet} < 40 GeV)", ROOT.kAzure + 2, 20),
            ("noCentSel__n1__T1p0__J45", "OO 0-100% (40 < p_{T,jet} < 80 GeV)", ROOT.kRed + 1,   21),
            ("ppRef__n1__T1p0__J3",      "pp (30 < p_{T,jet} < 40 GeV)",        ROOT.kBlack,     24),
        ]),
    ]:
        cr = cis.make_single_canvas(f"c_s5rho_{idx}", logx=True, logy=False)
        frr = ROOT.TH1D(f"fr_s5rho_{idx}", "", nb_w, edges_w)
        cis.style_frame(frr, "#Deltar", "Empirical #hat{#rho}_{RB}(#Deltar)")
        frr.SetMinimum(-0.35); frr.SetMaximum(1.38); frr.Draw("AXIS")
        zln = ROOT.TLine(cis.DR_MIN, 0.0, cis.DR_MAX, 0.0)
        zln.SetLineStyle(2); zln.SetLineColor(ROOT.kGray + 2); zln.SetLineWidth(1); zln.Draw()
        legr = cis.make_legend(0.19, 0.60, 0.90, 0.82, tsize=0.035)
        keep_r = []
        for k_tag, lbl, col, mk in curve_list:
            if f"rho_RB__{k_tag}" not in base_npz:
                continue
            rv = base_npz[f"rho_RB__{k_tag}"][cis.WIN]
            g = ROOT.TGraphAsymmErrors(nb_w)
            for i in range(nb_w):
                xlo, xhi = float(edges_w[i]), float(edges_w[i + 1])
                xc = math.sqrt(xlo * xhi)
                g.SetPoint(i, xc, float(rv[i]))
                g.SetPointError(i, xc - xlo, xhi - xc, 0.0, 0.0)
            thin_style(g, col, mk, 0.80)
            g.Draw("P E1 SAME")
            legr.AddEntry(g, lbl, "pl")
            keep_r.append(g)
        t1 = cis.draw_label(0.19, 0.84, "B = 50 block jackknife, p_{T}^{ch} > 1.0 GeV, n = 1", size=0.036)
        legr.Draw()
        cis.draw_cms_header(cr, "OO & pp (5.36 TeV)")
        cr.RedrawAxis()
        cis.save_pdf(cr, IND_DIR, f"S5_{idx:02d}_Uncertainties_SignalBkgCorrelation_rhoRB_{sfx}.pdf")
        idx += 1; count += 1

    # Block vs THnSparse statistical inflation ratio across jet bins
    j_cols = [ROOT.kAzure + 2, ROOT.kGreen + 2, ROOT.kOrange + 7, ROOT.kViolet + 1, ROOT.kRed + 1]
    j_mks = [20, 21, 22, 24, 25]
    for bundle, ch_k, sys_txt, sel_txt, ctag in [
        (base_npz, "noCentSel", "OO (5.36 TeV)", "Cent: 0-100%, p_{T}^{ch} > 0.5 GeV", "OO_0to100"),
        (base_npz, "C0-30",     "OO (5.36 TeV)", "Cent: 0-30%, p_{T}^{ch} > 0.5 GeV",  "OO_Cent0to30"),
        (base_npz, "ppRef",     "pp (5.36 TeV)", "Inclusive, p_{T}^{ch} > 0.5 GeV",    "pp"),
    ]:
        ci_c = cis.make_single_canvas(f"c_s5inf_{idx}", logx=True, logy=False)
        fri = ROOT.TH1D(f"fr_s5inf_{idx}", "", nb_w, edges_w)
        cis.style_frame(fri, "#Deltar", "#sigma_{block,JK}(q) / #sigma_{THnSparse}(q)")
        fri.SetMinimum(0.70); fri.SetMaximum(1.78); fri.Draw("AXIS")
        ul = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.70, 1.78)
        legi = cis.make_legend(0.19, 0.55, 0.90, 0.81, tsize=0.034)
        keep_i = []
        for (jk, _, jlbl), col, mk in zip(JET_BINS_5, j_cols, j_mks):
            sb = bundle[f"stat_blk__{ch_k}__n1__T0p5__{jk}"][cis.WIN]
            st = bundle[f"stat_thn__{ch_k}__n1__T0p5__{jk}"][cis.WIN]
            rat = sb / np.maximum(st, 1e-30)
            g = ROOT.TGraphAsymmErrors(nb_w)
            for i in range(nb_w):
                xlo, xhi = float(edges_w[i]), float(edges_w[i + 1])
                xc = math.sqrt(xlo * xhi)
                g.SetPoint(i, xc, float(rat[i]))
                g.SetPointError(i, xc - xlo, xhi - xc, 0.0, 0.0)
            thin_style(g, col, mk, 0.80)
            g.Draw("P E1 SAME")
            legi.AddEntry(g, jlbl, "pl")
            keep_i.append(g)
        t1 = cis.draw_label(0.19, 0.84, sel_txt, size=0.036)
        legi.Draw()
        cis.draw_cms_header(ci_c, sys_txt)
        ci_c.RedrawAxis()
        cis.save_pdf(ci_c, IND_DIR, f"S5_{idx:02d}_Uncertainties_StatBlockOverTHnSparse_{ctag}.pdf")
        idx += 1; count += 1

    # --- 5B: Individual Pure Run-3 Tier-A Relative Uncertainty Breakdown PDFs (MIT R_g Holder Convention) ---
    def render_single_uncertainty_pdf(bundle, kind: str, key_name: str, t_tag: str, t_lbl: str,
                                      jk: str, jtag: str, jlbl: str, sys_txt: str, sel_txt: str,
                                      out_tag: str, ymax_floor: float = 0.036):
        nonlocal idx, count
        base = f"{key_name}__n1__{t_tag}__{jk}"
        p_pref = "r_" if kind == "r" else ""
        nom = np.maximum(bundle[f"{kind}__{base}"], 1e-30)
        rel_tot = bundle[f"{p_pref}syst_tot__{base}"] / nom
        rel_sta = bundle[f"{p_pref}stat_blk__{base}"] / nom

        peak = float(np.max(np.maximum(rel_tot[cis.WIN], rel_sta[cis.WIN])))
        ymax = max(ymax_floor, min(0.28, peak * 1.95))

        cu = cis.make_single_canvas(f"c_s5u_{idx}", logx=True, logy=False)
        fru = ROOT.TH1D(f"fr_s5u_{idx}", "", nb_all, edges_all)
        cis.style_frame(fru, "#Deltar", "Relative uncertainty")
        fru.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
        fru.SetMinimum(0.0); fru.SetMaximum(ymax); fru.Draw("AXIS")

        def step_h(vals, nm, col, ls, fill_a=0.0):
            h = ROOT.TH1D(nm, "", nb_all, edges_all)
            for b in range(1, nb_all + 1):
                h.SetBinContent(b, float(vals[b - 1])); h.SetBinError(b, 0.0)
            h.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            h.SetLineColor(col); h.SetLineStyle(ls); h.SetLineWidth(1)
            if fill_a > 0:
                h.SetFillColorAlpha(col, fill_a)
            return h

        h_tf = step_h(rel_tot, f"htf_{idx}", ROOT.kGray + 2, 1, fill_a=0.18)
        h_tf.SetLineWidth(0); h_tf.Draw("HIST SAME")

        leg = cis.make_legend(0.18, 0.515, 0.94, 0.745, tsize=0.025, ncols=2)
        h_tot = step_h(rel_tot, f"ht_{idx}", ROOT.kBlack, 1)
        h_sta = step_h(rel_sta, f"hst_{idx}", ROOT.kBlack, 2)
        leg.AddEntry(h_tot, "Total syst. (evaluated Run-3)", "l")
        leg.AddEntry(h_sta, "Block stat. (B = 50)", "l")

        if key_name == "ppRef":
            active_sources = TIER_A_PP_SOURCES
            pending_txt = "Pending in pp (excluded): JES, JER, trk. sel., pair eff., bkg. sub."
        elif key_name in ("noCentSel", "OO_noCentSel_over_ppRef"):
            active_sources = TIER_A_OO_0TO100_SOURCES
            pending_txt = "Cent. shift = 0 identically  |  Pending: JES, JER, trk. sel."
        else:
            active_sources = TIER_A_OO_CENT_SOURCES
            pending_txt = "Pending Run-3 POG / pass (excluded): JES, JER, trk. sel."

        keep_h = [h_tf, h_tot, h_sta]
        for sk, slbl, scol, sls in active_sources:
            rel_s = bundle[f"{p_pref}syst_{sk}__{base}"] / nom
            hs = step_h(rel_s, f"hs_{sk}_{idx}", scol, sls)
            hs.Draw("HIST SAME")
            leg.AddEntry(hs, slbl, "l")
            keep_h.append(hs)

        h_tot.Draw("HIST SAME")
        h_sta.Draw("HIST SAME")
        t1 = cis.draw_label(0.19, 0.85, f"{sel_txt}, |#eta_{{jet}}| < 1.6", size=0.033)
        t2 = cis.draw_label(0.19, 0.80, f"{jlbl}, {t_lbl}, n = 1", size=0.032)
        t3 = cis.draw_label(0.19, 0.755, f"#color[922]{{{pending_txt}}}", size=0.0255)
        keep_h.extend([t1, t2, t3])
        leg.Draw()
        cis.draw_cms_header(cu, sys_txt)
        cu.RedrawAxis()
        cis.save_pdf(cu, IND_DIR, f"S5_{idx:02d}_Uncertainties_RelBreakdown_{out_tag}_{jtag}_{t_tag}.pdf")
        idx += 1; count += 1

    unc_groups = [
        (base_npz, "q", "noCentSel",               "T1p0", "p_{T}^{ch} > 1.0 GeV", "OO (5.36 TeV)",      "OO Cent: 0-100%",            "OO_0to100",                 0.038),
        (base_npz, "q", "C0-30",                   "T1p0", "p_{T}^{ch} > 1.0 GeV", "OO (5.36 TeV)",      "OO Cent: 0-30%",             "OO_Cent0to30",              0.042),
        (base_npz, "q", "C30-50",                  "T1p0", "p_{T}^{ch} > 1.0 GeV", "OO (5.36 TeV)",      "OO Cent: 30-50%",            "OO_Cent30to50",             0.038),
        (base_npz, "q", "C50-90",                  "T1p0", "p_{T}^{ch} > 1.0 GeV", "OO (5.36 TeV)",      "OO Cent: 50-90%",            "OO_Cent50to90",             0.036),
        (base_npz, "q", "ppRef",                   "T1p0", "p_{T}^{ch} > 1.0 GeV", "pp (5.36 TeV)",      "pp Inclusive",               "pp",                        0.034),
        (base_npz, "r", "OO_noCentSel_over_ppRef", "T0p5", "p_{T}^{ch} > 0.5 GeV", "OO & pp (5.36 TeV)", "OO 0-100% / pp",             "Ratio_OO0to100_over_pp",    0.045),
        (base_npz, "r", "OO_noCentSel_over_ppRef", "T1p0", "p_{T}^{ch} > 1.0 GeV", "OO & pp (5.36 TeV)", "OO 0-100% / pp",             "Ratio_OO0to100_over_pp",    0.042),
        (base_npz, "r", "OO_noCentSel_over_ppRef", "T2p0", "p_{T}^{ch} > 2.0 GeV", "OO & pp (5.36 TeV)", "OO 0-100% / pp",             "Ratio_OO0to100_over_pp",    0.042),
        (base_npz, "r", "OO_C0-30_over_ppRef",     "T1p0", "p_{T}^{ch} > 1.0 GeV", "OO & pp (5.36 TeV)", "OO 0-30% / pp",              "Ratio_OOCent0to30_over_pp", 0.045),
        (base_npz, "r", "RCP_C0-30_over_C50-90",   "T0p5", "p_{T}^{ch} > 0.5 GeV", "OO (5.36 TeV)",      "OO R_{CP} (0-30% / 50-90%)", "RCP_0to30_over_50to90",     0.045),
        (base_npz, "r", "RCP_C0-30_over_C50-90",   "T1p0", "p_{T}^{ch} > 1.0 GeV", "OO (5.36 TeV)",      "OO R_{CP} (0-30% / 50-90%)", "RCP_0to30_over_50to90",     0.042),
        (base_npz, "r", "RCP_C0-30_over_C50-90",   "T2p0", "p_{T}^{ch} > 2.0 GeV", "OO (5.36 TeV)",      "OO R_{CP} (0-30% / 50-90%)", "RCP_0to30_over_50to90",     0.042),
    ]
    for bnd, knd, knm, ttg, tlb, stx, slx, otg, yfl in unc_groups:
        for jk, jtag, jlbl in JET_BINS_5:
            render_single_uncertainty_pdf(bnd, knd, knm, ttg, tlb, jk, jtag, jlbl, stx, slx, otg, yfl)

    return count


# ==============================================================================
# STAGE 6: Results & Theory Comparisons (Exact media_1797102964100_304246aa.png Style!)
# ==============================================================================
def render_stage_6(base_npz, summary: dict) -> int:
    edges_all = array("d", cis.DELTA_R_EDGES)
    nb_all = len(edges_all) - 1
    edges_w = cis.DELTA_R_EDGES[cis.WIN.start : cis.WIN.stop + 1]
    centers_w = np.sqrt(np.array(edges_w[:-1]) * np.array(edges_w[1:]))

    idx = 1
    count = 0

    def draw_multi_curve_plot(sys_txt: str, ytitle: str, yrange: tuple[float, float], logy: bool,
                              sel_lines: list[str], curves: list[tuple], leg_box: tuple[float, float, float, float],
                              out_name: str, draw_unity: bool = False):
        nonlocal idx, count
        c = cis.make_single_canvas(f"c_s6_{idx}", logx=True, logy=logy)
        fr = ROOT.TH1D(f"fr_s6_{idx}", "", nb_all, edges_all)
        cis.style_frame(fr, "#Deltar", ytitle)
        fr.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
        fr.SetMinimum(yrange[0]); fr.SetMaximum(yrange[1]); fr.Draw("AXIS")
        ul = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, yrange[0], yrange[1], draw_unity=draw_unity)

        built = []
        any_syst = False
        for bnd, knd, bkey, lbl, col, mk, ds in curves:
            gs, gp = build_bundle_curve(bnd, knd, bkey, col, marker=mk, msize=0.82, draw_syst=ds)
            built.append((gs, gp, lbl))
            if gs is not None:
                any_syst = True

        for gs, _, _ in built:
            if gs is not None:
                gs.Draw("2 SAME")
        for _, gp, _ in built:
            gp.Draw("P E1 SAME")

        leg = cis.make_legend(*leg_box, tsize=0.035)
        for _, gp, lbl in built:
            leg.AddEntry(gp, lbl, "pl")
        sw = None
        if any_syst:
            sw = cis.make_syst_swatch()
            leg.AddEntry(sw, "Syst. uncert.", "f")
        leg.Draw()

        y_lbl = 0.85
        keep_t = []
        for sl in sel_lines:
            keep_t.append(cis.draw_label(0.19, y_lbl, sl, size=0.035))
            y_lbl -= 0.055
        cis.draw_cms_header(c, sys_txt)
        c.RedrawAxis()
        cis.save_pdf(c, IND_DIR, out_name)
        idx += 1; count += 1

    # --- 6A: Separate Integrated OO 0-100% & pp Suite (Guideline #1!) ---
    # 1) Jet-pT scaling across all 5 jet bins (exact media_1797102964100_304246aa.png color progression!)
    j_scale_colors = [ROOT.kRed + 1, ROOT.kOrange + 7, ROOT.kGreen + 2, ROOT.kAzure + 2, ROOT.kViolet + 1]
    j_scale_mks = [20, 21, 22, 24, 25]
    for bnd, ch_k, sys_txt, sel_hdr, ftag in [
        (base_npz, "noCentSel", "OO (5.36 TeV)", "Cent: 0-100%, |#eta_{jet}| < 1.6", "OO_0to100"),
        (base_npz, "ppRef",     "pp (5.36 TeV)", "Inclusive, |#eta_{jet}| < 1.6",    "pp"),
    ]:
        draw_multi_curve_plot(
            sys_txt, "EEC", (0.032, 75.0), True,
            [sel_hdr, "anti-k_{T} R = 0.4 PF jets, p_{T}^{ch} > 1.0 GeV, n = 1"],
            [(bnd, "q", f"{ch_k}__n1__T1p0__{jk}", jlbl, col, mk, True)
             for (jk, _, jlbl), col, mk in zip(JET_BINS_5, j_scale_colors, j_scale_mks)],
            (0.19, 0.16, 0.75, 0.44),
            f"S6_{idx:03d}_Results_JetPtScaling_{ftag}_n1_T1p0.pdf",
        )

    # 2) Separate OO 0-100% vs pp Unfolded EEC Spectra
    for pw, ttg, tlb, yrg in [
        ("n1", "T1p0", "p_{T}^{ch} > 1.0 GeV, n = 1", (0.18, 32.0)),
        ("n1", "T2p0", "p_{T}^{ch} > 2.0 GeV, n = 1", (0.18, 35.0)),
        ("n2", "T1p0", "p_{T}^{ch} > 1.0 GeV, n = 2", (0.03, 95.0)),
    ]:
        j_iter = JET_BINS_6 if pw == "n1" else JET_BINS_5
        for jk, jtag, jlbl in j_iter:
            draw_multi_curve_plot(
                "OO & pp (5.36 TeV)", "EEC", yrg, True,
                [f"{jlbl}, |#eta_{{jet}}| < 1.6", tlb],
                [
                    (base_npz, "q", f"ppRef__{pw}__{ttg}__{jk}",     "pp",       ROOT.kBlack,   24, True),
                    (base_npz, "q", f"noCentSel__{pw}__{ttg}__{jk}", "OO 0-100%", ROOT.kRed + 1, 20, True),
                ],
                (0.19, 0.18, 0.78, 0.36),
                f"S6_{idx:03d}_Results_Spectrum_OO0to100_vs_pp_{jtag}_{pw}_{ttg}.pdf",
            )

    # 3) Separate OO 0-100% / pp Ratios (Individual per track cut + Track-pT evolution + n=1 vs n=2)
    for ttg, tlb, col in [
        ("T0p5", "p_{T}^{ch} > 0.5 GeV", ROOT.kRed + 1),
        ("T1p0", "p_{T}^{ch} > 1.0 GeV", ROOT.kOrange + 7),
        ("T2p0", "p_{T}^{ch} > 2.0 GeV", ROOT.kAzure + 2),
    ]:
        for jk, jtag, jlbl in JET_BINS_6:
            draw_multi_curve_plot(
                "OO & pp (5.36 TeV)", "OO / pp", (0.82, 1.40), False,
                [f"{jlbl}, |#eta_{{jet}}| < 1.6", f"Cent: 0-100%, {tlb}, n = 1"],
                [(base_npz, "r", f"OO_noCentSel_over_ppRef__n1__{ttg}__{jk}", "OO 0-100% / pp", col, 20, True)],
                (0.34, 0.62, 0.92, 0.75),
                f"S6_{idx:03d}_Results_Ratio_OO0to100_over_pp_{jtag}_n1_{ttg}.pdf",
                draw_unity=True,
            )

    for jk, jtag, jlbl in JET_BINS_6:
        draw_multi_curve_plot(
            "OO & pp (5.36 TeV)", "OO / pp", (0.82, 1.44), False,
            [f"{jlbl}, |#eta_{{jet}}| < 1.6", "OO 0-100% / pp, n = 1"],
            [
                (base_npz, "r", f"OO_noCentSel_over_ppRef__n1__T0p5__{jk}", "p_{T}^{ch} > 0.5 GeV", ROOT.kRed + 1,    20, True),
                (base_npz, "r", f"OO_noCentSel_over_ppRef__n1__T1p0__{jk}", "p_{T}^{ch} > 1.0 GeV", ROOT.kOrange + 7, 21, True),
                (base_npz, "r", f"OO_noCentSel_over_ppRef__n1__T2p0__{jk}", "p_{T}^{ch} > 2.0 GeV", ROOT.kGreen + 2,  22, True),
            ],
            (0.36, 0.56, 0.91, 0.76),
            f"S6_{idx:03d}_Results_Ratio_OO0to100_over_pp_TrackPtEvolution_{jtag}_n1.pdf",
            draw_unity=True,
        )

    for jk, jtag, jlbl in JET_BINS_5:
        draw_multi_curve_plot(
            "OO & pp (5.36 TeV)", "OO / pp", (0.72, 1.56), False,
            [f"{jlbl}, |#eta_{{jet}}| < 1.6", "OO 0-100% / pp"],
            [
                (base_npz, "r", f"OO_noCentSel_over_ppRef__n1__T1p0__{jk}", "n = 1, p_{T}^{ch} > 1.0 GeV", ROOT.kRed + 1,   20, True),
                (base_npz, "r", f"OO_noCentSel_over_ppRef__n2__T1p0__{jk}", "n = 2, p_{T}^{ch} > 1.0 GeV", ROOT.kAzure + 2, 21, True),
                (base_npz, "r", f"OO_noCentSel_over_ppRef__n2__T2p0__{jk}", "n = 2, p_{T}^{ch} > 2.0 GeV", ROOT.kGreen + 2, 24, True),
            ],
            (0.36, 0.56, 0.92, 0.76),
            f"S6_{idx:03d}_Results_Ratio_OO0to100_over_pp_EnergyWeight_n1vsn2_{jtag}.pdf",
            draw_unity=True,
        )

    # --- 6B: Centrality Evolution Suite (STRICTLY 0-30%, 30-50%, 50-90%, pp — EXCLUDES 0-100% per Guideline #1!) ---
    for pw, ttg, tlb, yrg_sp, yrg_rat in [
        ("n1", "T0p5", "p_{T}^{ch} > 0.5 GeV, n = 1", (0.06, 36.0), (0.82, 1.44)),
        ("n1", "T1p0", "p_{T}^{ch} > 1.0 GeV, n = 1", (0.08, 36.0), (0.82, 1.44)),
        ("n1", "T2p0", "p_{T}^{ch} > 2.0 GeV, n = 1", (0.08, 38.0), (0.82, 1.44)),
        ("n2", "T1p0", "p_{T}^{ch} > 1.0 GeV, n = 2", (0.02, 95.0), (0.72, 1.56)),
    ]:
        j_iter = JET_BINS_6 if pw == "n1" else JET_BINS_5
        for jk, jtag, jlbl in j_iter:
            # (1) Unfolded EEC Spectrum Centrality Evolution (NO 0-100%!)
            draw_multi_curve_plot(
                "OO & pp (5.36 TeV)", "EEC", yrg_sp, True,
                [f"{jlbl}, |#eta_{{jet}}| < 1.6", tlb],
                [
                    (base_npz, "q", f"ppRef__{pw}__{ttg}__{jk}",  "pp",        ROOT.kBlack,      24, True),
                    (base_npz, "q", f"C50-90__{pw}__{ttg}__{jk}", "OO 50-90%", ROOT.kGreen + 2,  22, True),
                    (base_npz, "q", f"C30-50__{pw}__{ttg}__{jk}", "OO 30-50%", ROOT.kOrange + 7, 21, True),
                    (base_npz, "q", f"C0-30__{pw}__{ttg}__{jk}",  "OO 0-30%",  ROOT.kRed + 1,    20, True),
                ],
                (0.19, 0.16, 0.68, 0.42),
                f"S6_{idx:03d}_Results_Spectrum_CentralityEvolution_{jtag}_{pw}_{ttg}.pdf",
            )

            # (2) OO / pp Ratio Centrality Evolution (ONLY 0-30%, 30-50%, 50-90% — NO 0-100%!)
            draw_multi_curve_plot(
                "OO & pp (5.36 TeV)", "OO / pp", yrg_rat, False,
                [f"{jlbl}, |#eta_{{jet}}| < 1.6", tlb],
                [
                    (base_npz, "r", f"OO_C0-30_over_ppRef__{pw}__{ttg}__{jk}",  "OO 0-30% / pp",  ROOT.kRed + 1,    20, True),
                    (base_npz, "r", f"OO_C30-50_over_ppRef__{pw}__{ttg}__{jk}", "OO 30-50% / pp", ROOT.kOrange + 7, 21, True),
                    (base_npz, "r", f"OO_C50-90_over_ppRef__{pw}__{ttg}__{jk}", "OO 50-90% / pp", ROOT.kGreen + 2,  22, True),
                ],
                (0.36, 0.56, 0.90, 0.76),
                f"S6_{idx:03d}_Results_Ratio_OOoverPp_CentralityEvolution_{jtag}_{pw}_{ttg}.pdf",
                draw_unity=True,
            )

    # --- 6C: Separate Dedicated R_CP^EEC Suite ---
    for ttg, tlb in [
        ("T0p5", "p_{T}^{ch} > 0.5 GeV, n = 1"),
        ("T1p0", "p_{T}^{ch} > 1.0 GeV, n = 1"),
        ("T2p0", "p_{T}^{ch} > 2.0 GeV, n = 1"),
    ]:
        for jk, jtag, jlbl in JET_BINS_6:
            draw_multi_curve_plot(
                "OO (5.36 TeV)", "R_{CP}^{EEC}", (0.82, 1.44), False,
                [f"{jlbl}, |#eta_{{jet}}| < 1.6", tlb],
                [
                    (base_npz, "r", f"RCP_C0-30_over_C50-90__n1__{ttg}__{jk}",  "0-30% / 50-90%",  ROOT.kRed + 1,   20, True),
                    (base_npz, "r", f"RCP_C30-50_over_C50-90__n1__{ttg}__{jk}", "30-50% / 50-90%", ROOT.kAzure + 2, 24, True),
                ],
                (0.36, 0.58, 0.90, 0.76),
                f"S6_{idx:03d}_Results_RCP_{jtag}_n1_{ttg}.pdf",
                draw_unity=True,
            )

    for jk, jtag, jlbl in JET_BINS_6:
        draw_multi_curve_plot(
            "OO (5.36 TeV)", "R_{CP}^{EEC}", (0.82, 1.44), False,
            [f"{jlbl}, |#eta_{{jet}}| < 1.6", "R_{CP} (0-30% / 50-90%), n = 1"],
            [
                (base_npz, "r", f"RCP_C0-30_over_C50-90__n1__T0p5__{jk}", "p_{T}^{ch} > 0.5 GeV", ROOT.kRed + 1,    20, True),
                (base_npz, "r", f"RCP_C0-30_over_C50-90__n1__T1p0__{jk}", "p_{T}^{ch} > 1.0 GeV", ROOT.kOrange + 7, 21, True),
                (base_npz, "r", f"RCP_C0-30_over_C50-90__n1__T2p0__{jk}", "p_{T}^{ch} > 2.0 GeV", ROOT.kGreen + 2,  22, True),
            ],
            (0.36, 0.56, 0.91, 0.76),
            f"S6_{idx:03d}_Results_RCP_TrackPtEvolution_{jtag}_n1.pdf",
            draw_unity=True,
        )

    for jk, jtag, jlbl in JET_BINS_5:
        draw_multi_curve_plot(
            "OO (5.36 TeV)", "R_{CP}^{EEC}", (0.72, 1.56), False,
            [f"{jlbl}, |#eta_{{jet}}| < 1.6", "R_{CP} (0-30% / 50-90%)"],
            [
                (base_npz, "r", f"RCP_C0-30_over_C50-90__n1__T1p0__{jk}", "n = 1, p_{T}^{ch} > 1.0 GeV", ROOT.kRed + 1,   20, True),
                (base_npz, "r", f"RCP_C0-30_over_C50-90__n2__T1p0__{jk}", "n = 2, p_{T}^{ch} > 1.0 GeV", ROOT.kAzure + 2, 21, True),
                (base_npz, "r", f"RCP_C0-30_over_C50-90__n2__T2p0__{jk}", "n = 2, p_{T}^{ch} > 2.0 GeV", ROOT.kGreen + 2, 24, True),
            ],
            (0.36, 0.56, 0.92, 0.76),
            f"S6_{idx:03d}_Results_RCP_EnergyWeight_n1vsn2_{jtag}.pdf",
            draw_unity=True,
        )

    # --- 6D: Selection-Matched Theory Comparison Individual Plots ---
    theory = json.loads(((REPO / "plotting/literatureTheoryPredictions.json")).read_text())
    hy05 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_0p5"]
    hy20 = theory["Hybrid_Model_OO_5p36TeV_R04_40_80GeV"]["trk_gt_2p0"]
    chi2_base = summary["theory_chi2_comparisons"]

    def build_theory_band(rl_arr, ylo_arr, ymid_arr, yhi_arr, data_y, col_fill, col_line, lstyle):
        rl = np.asarray(rl_arr, dtype=float)
        ylo = np.asarray(ylo_arr, dtype=float)
        ymid = np.asarray(ymid_arr, dtype=float)
        yhi = np.asarray(yhi_arr, dtype=float)
        m = (rl >= cis.DR_MIN * 0.85) & (rl <= cis.DR_MAX * 1.10)
        rl_m, ylo_m, ymid_m, yhi_m = rl[m], ylo[m], ymid[m], yhi[m]

        gb = ROOT.TGraphAsymmErrors(len(rl_m))
        gl = ROOT.TGraph(len(rl_m))
        for i in range(len(rl_m)):
            gb.SetPoint(i, float(rl_m[i]), float(ymid_m[i]))
            gb.SetPointError(i, 0.0, 0.0, max(0.0, float(ymid_m[i] - ylo_m[i])), max(0.0, float(yhi_m[i] - ymid_m[i])))
            gl.SetPoint(i, float(rl_m[i]), float(ymid_m[i]))
        gb.SetFillColorAlpha(col_fill, 0.22); gb.SetLineWidth(0)
        gl.SetLineColor(col_line); gl.SetLineStyle(lstyle); gl.SetLineWidth(1)

        log_rl = np.log(rl)
        in_s = (centers_w >= rl.min() * 0.98) & (centers_w <= rl.max() * 1.02)
        idx_s = np.where(in_s)[0]
        rb = ROOT.TGraphAsymmErrors(len(idx_s))
        rlg = ROOT.TGraph(len(idx_s))
        for k, bi in enumerate(idx_s):
            xc = float(centers_w[bi])
            dy = max(float(data_y[bi]), 1e-30)
            tm = float(np.interp(math.log(xc), log_rl, ymid)) / dy
            tl = float(np.interp(math.log(xc), log_rl, ylo)) / dy
            th = float(np.interp(math.log(xc), log_rl, yhi)) / dy
            rb.SetPoint(k, xc, tm)
            rb.SetPointError(k, 0.0, 0.0, max(0.0, tm - tl), max(0.0, th - tm))
            rlg.SetPoint(k, xc, tm)
        rb.SetFillColorAlpha(col_fill, 0.22); rb.SetLineWidth(0)
        rlg.SetLineColor(col_line); rlg.SetLineStyle(lstyle); rlg.SetLineWidth(1)
        return gb, gl, rb, rlg

    def draw_ratio_pad_data_unc(data_y, data_st, data_sy):
        arr_w = array("d", edges_w)
        nb = len(data_y)
        hs = ROOT.TH1D(f"hds_{ROOT.gRandom.Integer(1000000)}", "", nb, arr_w)
        hu = ROOT.TH1D(f"hdu_{ROOT.gRandom.Integer(1000000)}", "", nb, arr_w)
        hd = ROOT.TH1D(f"hdd_{ROOT.gRandom.Integer(1000000)}", "", nb, arr_w)
        for i in range(nb):
            dy = max(float(data_y[i]), 1e-30)
            hs.SetBinContent(i + 1, 1.0); hs.SetBinError(i + 1, float(data_sy[i]) / dy)
            rst = float(data_st[i]) / dy
            hu.SetBinContent(i + 1, 1.0 + rst); hu.SetBinError(i + 1, 0.0)
            hd.SetBinContent(i + 1, 1.0 - rst); hd.SetBinError(i + 1, 0.0)
        hs.SetFillColorAlpha(ROOT.kGray + 2, 0.30); hs.SetLineWidth(0); hs.SetMarkerSize(0)
        for h in (hu, hd):
            h.SetLineColor(ROOT.kBlack); h.SetLineStyle(2); h.SetLineWidth(1)
        hs.Draw("E2 SAME"); hu.Draw("HIST SAME"); hd.Draw("HIST SAME")
        return hs, hu, hd

    hy_models = [
        ("no_moliere_no_wake",     "Hybrid E-loss only",     ROOT.kGray + 2,   ROOT.kGray + 3,   3),
        ("with_moliere_no_wake",   "Hybrid Moliere only",    ROOT.kOrange + 1, ROOT.kOrange + 7, 2),
        ("no_moliere_with_wake",   "Hybrid Wake only",       ROOT.kAzure + 1,  ROOT.kAzure + 2,  7),
        ("with_moliere_with_wake", "Hybrid Wake + Moliere",  ROOT.kGreen + 1,  ROOT.kGreen + 3,  1),
    ]

    mit_specs = [
        (base_npz, "OO_noCentSel_over_ppRef", "T0p5", hy05, lambda hk: chi2_base["MIT_Hybrid_40_80GeV__T0p5"]["OO_noCentSel_over_ppRef"][hk]["chi2_over_ndof_full_cov"],
         "OO & pp (5.36 TeV)", "OO / pp", "OO 0-100% / pp",                 "p_{T}^{ch} > 0.5 GeV", "OO0to100_over_pp_T0p5"),
        (base_npz, "OO_noCentSel_over_ppRef", "T2p0", hy20, lambda hk: chi2_base["MIT_Hybrid_40_80GeV__T2p0"]["OO_noCentSel_over_ppRef"][hk]["chi2_over_ndof_full_cov"],
         "OO & pp (5.36 TeV)", "OO / pp", "OO 0-100% / pp",                 "p_{T}^{ch} > 2.0 GeV", "OO0to100_over_pp_T2p0"),
        (base_npz, "OO_C0-30_over_ppRef",     "T0p5", hy05, lambda hk: chi2_base["MIT_Hybrid_40_80GeV__T0p5"]["OO_C0-30_over_ppRef"][hk]["chi2_over_ndof_full_cov"],
         "OO & pp (5.36 TeV)", "OO / pp", "OO 0-30% / pp",                  "p_{T}^{ch} > 0.5 GeV", "OOCent0to30_over_pp_T0p5"),
        (base_npz, "OO_C0-30_over_ppRef",     "T2p0", hy20, lambda hk: chi2_base["MIT_Hybrid_40_80GeV__T2p0"]["OO_C0-30_over_ppRef"][hk]["chi2_over_ndof_full_cov"],
         "OO & pp (5.36 TeV)", "OO / pp", "OO 0-30% / pp",                  "p_{T}^{ch} > 2.0 GeV", "OOCent0to30_over_pp_T2p0"),
        (base_npz, "RCP_C0-30_over_C50-90",   "T0p5", hy05, lambda hk: chi2_base["MIT_Hybrid_40_80GeV__T0p5"]["RCP_C0-30_over_C50-90"][hk]["chi2_over_ndof_full_cov"],
         "OO (5.36 TeV)",      "R_{CP}^{EEC}", "OO R_{CP} (0-30% / 50-90%)", "p_{T}^{ch} > 0.5 GeV", "RCP_0to30_over_50to90_T0p5"),
        (base_npz, "RCP_C0-30_over_C50-90",   "T2p0", hy20, lambda hk: chi2_base["MIT_Hybrid_40_80GeV__T2p0"]["RCP_C0-30_over_C50-90"][hk]["chi2_over_ndof_full_cov"],
         "OO (5.36 TeV)",      "R_{CP}^{EEC}", "OO R_{CP} (0-30% / 50-90%)", "p_{T}^{ch} > 2.0 GeV", "RCP_0to30_over_50to90_T2p0"),
    ]

    for bnd, r_key, ttg, hy_d, c2_fn, sys_txt, ytit, dlbl, tlbl, ftag in mit_specs:
        bkey = f"{r_key}__n1__{ttg}__J45"
        dy, dst, dsy = get_curve_arrays(bnd, "r", bkey)
        gs_d, gp_d = build_bundle_curve(bnd, "r", bkey, ROOT.kBlack, marker=20, msize=0.82, draw_syst=True)

        c, pup, pdn = cis.make_split_canvas(f"c_s6th_{idx}", logx=True, logy_top=False)
        pup.cd()
        fru = ROOT.TH1D(f"fru_s6th_{idx}", "", nb_all, edges_all)
        cis.style_frame(fru, "", ytit, is_split_top=True)
        fru.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
        fru.SetMinimum(0.86); fru.SetMaximum(1.48); fru.Draw("AXIS")
        ulu = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.86, 1.48)

        leg = cis.make_legend(0.30, 0.48, 0.94, 0.80, tsize=0.035)
        leg.AddEntry(gp_d, dlbl, "pl")
        sw = cis.make_syst_swatch()
        leg.AddEntry(sw, "Data syst. uncert.", "f")

        low_r, keep_th = [], []
        for hk, hlbl, cfill, cline, ls in hy_models:
            cv = hy_d[hk]
            c2v = c2_fn(hk)
            gb, gl, rb, rlg = build_theory_band(cv["rl"], cv["ylo"], cv["ymid"], cv["yhi"], dy, cfill, cline, ls)
            gb.Draw("3 SAME"); gl.Draw("L SAME")
            leg.AddEntry(gl, f"{hlbl} (#chi^{{2}}/#nu = {c2v:.2f})", "l")
            low_r.append((rb, rlg))
            keep_th.extend([gb, gl, rb, rlg])

        gs_d.Draw("2 SAME"); gp_d.Draw("P E1 SAME")
        t1 = cis.draw_label(0.19, 0.83, f"40 < p_{{T,jet}} < 80 GeV, |#eta_{{jet}}| < 1.6, {tlbl}, n = 1", size=0.038)
        leg.Draw()
        cis.draw_cms_header(pup, sys_txt, is_split_top=True)
        pup.RedrawAxis()

        pdn.cd()
        frd = ROOT.TH1D(f"frd_s6th_{idx}", "", nb_all, edges_all)
        cis.style_frame(frd, "#Deltar", "Theory / Data", is_split_bot=True)
        frd.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
        frd.SetMinimum(0.83); frd.SetMaximum(1.17); frd.Draw("AXIS")
        uld = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.83, 1.17)
        hs, hu, hd = draw_ratio_pad_data_unc(dy, dst, dsy)
        for rb, rlg in low_r:
            rb.Draw("3 SAME"); rlg.Draw("L SAME")
        pdn.RedrawAxis()

        cis.save_pdf(c, IND_DIR, f"S6_{idx:03d}_Results_Theory_MITHybrid_J40to80_{ftag}.pdf")
        idx += 1; count += 1

    n_aapp = render_aapp_system_size(base_npz, idx)
    idx += n_aapp; count += n_aapp

    # Separate R_CP (0-30% / 50-90%, 100-200 GeV, >1.0 GeV) vs LANL SCET_G R_CP
    sc100 = theory["SCETG_OO_5p36TeV_R04"]["centralities"]["R_CP_0_30_over_70_80"]["pt100GeV"]
    sc200 = theory["SCETG_OO_5p36TeV_R04"]["centralities"]["R_CP_0_30_over_70_80"]["pt200GeV"]
    c2_sc = chi2_base["LANL_SCETG_100_200GeV"]["RCP_0to30_over_50to90_T1p0_vs_SCETG_RCP_100GeV"]["chi2_over_ndof_full_cov"]
    bkey_rcp = "RCP_C0-30_over_C50-90__n1__T1p0__J7"
    dy_r, dst_r, dsy_r = get_curve_arrays(base_npz, "r", bkey_rcp)
    gs_r, gp_r = build_bundle_curve(base_npz, "r", bkey_rcp, ROOT.kBlack, marker=20, msize=0.82, draw_syst=True)
    gb_s1, gl_s1, rb_s1, rl_s1 = build_theory_band(sc100["rl"], sc100["ylo"], sc100["ymid"], sc100["yhi"], dy_r, ROOT.kGreen + 1, ROOT.kGreen + 3, 1)
    gb_s2, gl_s2, rb_s2, rl_s2 = build_theory_band(sc200["rl"], sc200["ylo"], sc200["ymid"], sc200["yhi"], dy_r, ROOT.kAzure + 1, ROOT.kAzure + 2, 2)

    crcp, pupr, pdnr = cis.make_split_canvas(f"c_s6rcpth_{idx}", logx=True, logy_top=False)
    pupr.cd()
    frur = ROOT.TH1D(f"frur_{idx}", "", nb_all, edges_all)
    cis.style_frame(frur, "", "R_{CP}^{EEC}", is_split_top=True)
    frur.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
    frur.SetMinimum(0.80); frur.SetMaximum(1.42); frur.Draw("AXIS")
    ulur = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.80, 1.42)
    gb_s1.Draw("3 SAME"); gl_s1.Draw("L SAME")
    gb_s2.Draw("3 SAME"); gl_s2.Draw("L SAME")
    gs_r.Draw("2 SAME"); gp_r.Draw("P E1 SAME")

    legr = cis.make_legend(0.18, 0.50, 0.93, 0.78, tsize=0.036)
    legr.AddEntry(gp_r, "OO R_{CP} (0-30% / 50-90%)", "pl")
    sw_r = cis.make_syst_swatch()
    legr.AddEntry(sw_r, "Data syst. uncert.", "f")
    legr.AddEntry(gl_s1, f"SCET_{{G}} R_{{CP}} 100 GeV (#chi^{{2}}/#nu = {c2_sc:.2f})", "l")
    legr.AddEntry(gl_s2, "SCET_{G} R_{CP} 200 GeV (0-30% / 70-80%)", "l")
    legr.Draw()
    t1 = cis.draw_label(0.19, 0.83, "100 < p_{T,jet} < 200 GeV, |#eta_{jet}| < 1.6, p_{T}^{ch} > 1.0 GeV, n = 1", size=0.038)
    cis.draw_cms_header(pupr, "OO (5.36 TeV)", is_split_top=True)
    pupr.RedrawAxis()

    pdnr.cd()
    frdr = ROOT.TH1D(f"frdr_{idx}", "", nb_all, edges_all)
    cis.style_frame(frdr, "#Deltar", "Theory / Data", is_split_bot=True)
    frdr.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
    frdr.SetMinimum(0.83); frdr.SetMaximum(1.17); frdr.Draw("AXIS")
    uldr = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.83, 1.17)
    hs_r, hu_r, hd_r = draw_ratio_pad_data_unc(dy_r, dst_r, dsy_r)
    rb_s1.Draw("3 SAME"); rl_s1.Draw("L SAME")
    rb_s2.Draw("3 SAME"); rl_s2.Draw("L SAME")
    pdnr.RedrawAxis()

    cis.save_pdf(crcp, IND_DIR, f"S6_{idx:03d}_Results_Theory_SCETG_RCP_J100to200_T1p0.pdf")
    idx += 1; count += 1

    return count


def render_aapp_system_size(base_npz, start_idx: int = 130) -> int:
    """High-pT 100-200 GeV System-Size AA / pp DATA-ONLY Comparisons (OO / pp vs CMS PbPb / pp):
    NO theory curves, NO 0-10% PbPb, distinct color per curve, and strict 0-100% separation!
    """
    edges_all, nb_all = array("d", cis.DELTA_R_EDGES), cis.N_DR
    edges_w = np.array(cis.DELTA_R_EDGES[4:28], dtype=float)
    theory = json.loads(((REPO / "plotting/literatureTheoryPredictions.json")).read_text())

    c_red    = ROOT.TColor.GetColor("#d62728")
    c_orange = ROOT.TColor.GetColor("#ff7f00")
    c_green  = ROOT.TColor.GetColor("#2ca02c")
    c_purple = ROOT.TColor.GetColor("#7b3294")
    c_blue   = ROOT.TColor.GetColor("#0072b2")
    c_black  = ROOT.TColor.GetColor("#222222")

    idx = start_idx
    count = 0
    for mode_tag, pb_specs, data_curves_fn, leg_box in [
        (
            "OO0to100_Separate",
            [
                ("10_30", "PbPb 10-30% / pp (120-140 GeV; PLB 866)", c_purple, 25, 0.82),
                ("30_50", "PbPb 30-50% / pp (120-140 GeV; PLB 866)", c_blue,   27, 0.98),
                ("50_90", "PbPb 50-90% / pp (120-140 GeV; PLB 866)", c_green,  26, 0.86),
            ],
            lambda tt: [
                (base_npz, f"OO_noCentSel_over_ppRef__n1__{tt}__J7", "OO 0-100% / pp (100-200 GeV)", c_red, 20),
            ],
            (0.26, 0.59, 0.83, 0.81),
        ),
        (
            "CentralityEvolution",
            [
                ("10_30", "PbPb 10-30% / pp (120-140 GeV; PLB 866)", c_purple, 25, 0.82),
                ("30_50", "PbPb 30-50% / pp (120-140 GeV; PLB 866)", c_blue,   27, 0.98),
                ("50_90", "PbPb 50-90% / pp (120-140 GeV; PLB 866)", c_black,  28, 0.88),
            ],
            lambda tt: [
                (base_npz, f"OO_C0-30_over_ppRef__n1__{tt}__J7",  "OO 0-30% / pp (100-200 GeV)",  c_red,    20),
                (base_npz, f"OO_C30-50_over_ppRef__n1__{tt}__J7", "OO 30-50% / pp (100-200 GeV)", c_orange, 21),
                (base_npz, f"OO_C50-90_over_ppRef__n1__{tt}__J7", "OO 50-90% / pp (100-200 GeV)", c_green,  22),
            ],
            (0.29, 0.56, 0.84, 0.81),
        ),
    ]:
        for ttg, trk_key, tlbl in [("T1p0", "trk_gt_1p0", "p_{T}^{ch} > 1.0 GeV"), ("T2p0", "trk_gt_2p0", "p_{T}^{ch} > 2.0 GeV")]:
            cs = cis.make_single_canvas(f"c_s6ss_{idx}", logx=True, logy=False)
            frs = ROOT.TH1D(f"frs_s6ss_{idx}", "", nb_all, edges_all)
            cis.style_frame(frs, "#Deltar", "AA / pp")
            frs.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            ymax_ss = 1.66 if mode_tag == "OO0to100_Separate" else 1.74
            frs.SetMinimum(0.80); frs.SetMaximum(ymax_ss); frs.Draw("AXIS")
            uls = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.80, ymax_ss, draw_unity=True)

            legs = cis.make_legend(*leg_box, tsize=0.0250)
            legs.SetMargin(0.15)
            keep_ss = []

            d_objs = []
            for bnd, bkey, dlbl, col, mk in data_curves_fn(ttg):
                gs, gp = build_bundle_curve(bnd, "r", bkey, col, marker=mk, msize=0.82, draw_syst=True)
                d_objs.append((gs, gp, dlbl))
                keep_ss.extend([gs, gp])
            for gs, _, _ in d_objs:
                gs.Draw("2 SAME")

            # Published CMS Run-2 PbPb / pp data points (5.02 TeV, PLB 866) with horizontal bin-width bars
            pb_objs = []
            for pb_c, pb_lbl, pb_col, pb_mk, pb_ms in pb_specs:
                pbd = theory["CMS_HIN_23_004_PbPb_5p02TeV_120_140GeV"][trk_key][pb_c]
                gpb = ROOT.TGraphAsymmErrors(len(pbd["rl"]))
                for ib in range(len(pbd["rl"])):
                    xlo, xhi = float(edges_w[ib]), float(edges_w[ib + 1])
                    xc = float(pbd["rl"][ib])
                    gpb.SetPoint(ib, xc, float(pbd["y"][ib]))
                    gpb.SetPointError(ib, max(0.0, xc - xlo), max(0.0, xhi - xc), 0.0, 0.0)
                thin_style(gpb, pb_col, pb_mk, pb_ms)
                gpb.Draw("P E1 SAME")
                pb_objs.append((gpb, pb_lbl))
                keep_ss.append(gpb)

            for _, gp, dlbl in d_objs:
                gp.Draw("P E1 SAME")
                legs.AddEntry(gp, dlbl, "pl")
            sw = cis.make_syst_swatch()
            legs.AddEntry(sw, "OO / pp syst. uncert.", "f")
            for gpb, pb_lbl in pb_objs:
                legs.AddEntry(gpb, pb_lbl, "pl")

            legs.Draw()
            t1 = cis.draw_label(0.19, 0.84, f"OO: 100 < p_{{T,jet}} < 200 GeV, |#eta_{{jet}}| < 1.6, {tlbl}, n = 1", size=0.032)
            cis.draw_cms_header(cs, "OO (5.36 TeV), PbPb (5.02 TeV)")
            cs.RedrawAxis()
            cis.save_pdf(cs, IND_DIR, f"S6_{idx:03d}_Results_SystemSize_AAoverPp_DataOnly_J100to200_{mode_tag}_{ttg}.pdf")
            idx += 1; count += 1
    return count


def main() -> None:
    only_aapp = "--only-aapp" in sys.argv
    cis.init_cms_internal_style()
    IND_DIR.mkdir(parents=True, exist_ok=True)
    base_npz = np.load(CACHE_DIR / "final_signoff_eta1p6_bundle.npz")
    if only_aapp:
        for old_ss in IND_DIR.glob("S6_13[0-3]_Results_SystemSize_*.pdf"):
            old_ss.unlink()
        na = render_aapp_system_size(base_npz, 130)
        print(f"[AA/pp individual PDFs complete] count={na}", flush=True)
        return
    preserved = ("S5_69_", "S5_70_", "S6_281_", "_PileupFilterEffect_", "_Backup_")
    for p in list(IND_DIR.glob("S5_*.pdf")) + list(IND_DIR.glob("S6_*.pdf")):
        if not any(tok in p.name for tok in preserved):
            p.unlink()
    summary = json.loads((CACHE_DIR / "final_signoff_eta1p6_summary.json").read_text())

    n5 = render_stage_5(base_npz)
    n6 = render_stage_6(base_npz, summary)
    print(f"[Stages 5-6 individual PDFs complete] total={n5+n6} (S5={n5}, S6={n6})", flush=True)


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
