import os
import math
import ROOT
from ppRef_plot_normalization import DR_LOW, DR_HIGH, same_jet_total, total_area, save_plot

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptTitle(0)
ROOT.gStyle.SetPadTickX(1)
ROOT.gStyle.SetPadTickY(1)
ROOT.gStyle.SetTextFont(42)

f_mix = ROOT.TFile.Open("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/ppRef_HardProbes0_projected.root", "READ")
f_perp = ROOT.TFile.Open("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/ppRef_HardProbes0_projected_perp.root", "READ")
out_dir = os.environ.get("PPREF_PLOT_OUTPUT_DIR", "/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/plots_ppRef_HardProbes0")
os.makedirs(out_dir, exist_ok=True)

# Track pT > 2 GeV -> T3
t_idx = 3

jc = f_mix.Get("JCard")
v_jpt = jc.Get("JetPtBinEdgesEEC")
jpt_edges = [v_jpt(i) for i in range(v_jpt.GetLwb(), v_jpt.GetUpb()+1)]
target_ranges = [(40, 80), (80, 120), (120, 160), (160, 200)]
j_bins = []
for lo, hi in target_ranges:
    for idx in range(len(jpt_edges)-1):
        if abs(jpt_edges[idx]-lo) < 1 and abs(jpt_edges[idx+1]-hi) < 1:
            j_bins.append((idx, lo, hi))
            break

def setup_jussi_split_canvas(cname):
    c = ROOT.TCanvas(cname, cname, 760, 820)
    p_top = ROOT.TPad(f"{cname}_top", "", 0.0, 0.34, 1.0, 1.0)
    p_bot = ROOT.TPad(f"{cname}_bot", "", 0.0, 0.0, 1.0, 0.34)
    p_top.SetTopMargin(0.08)
    p_top.SetBottomMargin(0.02)
    p_top.SetLeftMargin(0.16)
    p_top.SetRightMargin(0.05)
    p_top.SetLogx()
    p_top.SetLogy()

    p_bot.SetTopMargin(0.025)
    p_bot.SetBottomMargin(0.28)
    p_bot.SetLeftMargin(0.16)
    p_bot.SetRightMargin(0.05)
    p_bot.SetLogx()

    p_top.Draw()
    p_bot.Draw()
    return c, p_top, p_bot

def draw_cms_jussi(pad, right_text="pp #sqrt{s} = 5.36 TeV"):
    pad.cd()
    l1 = ROOT.TLatex()
    l1.SetNDC()
    l1.SetTextFont(62)
    l1.SetTextSize(0.055)
    l1.DrawLatex(0.16, 0.935, "CMS")
    l2 = ROOT.TLatex()
    l2.SetNDC()
    l2.SetTextFont(52)
    l2.SetTextSize(0.044)
    l2.DrawLatex(0.265, 0.935, "Preliminary")
    l3 = ROOT.TLatex()
    l3.SetNDC()
    l3.SetTextFont(42)
    l3.SetTextSize(0.042)
    l3.SetTextAlign(31)
    l3.DrawLatex(0.95, 0.935, right_text)
    return [l1, l2, l3]

def style_hist(h, color, marker, size=1.05, lwidth=2):
    h.SetLineColor(color)
    h.SetMarkerColor(color)
    h.SetMarkerStyle(marker)
    h.SetMarkerSize(size)
    h.SetLineWidth(lwidth)

def correlated_sub_ratio(h_sub, h_bkg, h_unsub, name):
    """For R = S / U where U = S + B, sigma_R = sqrt((1-R)^2 * sigma_S^2 + R^2 * sigma_B^2) / U."""
    hr = h_sub.Clone(name)
    for b in range(1, hr.GetNbinsX()+1):
        u = h_unsub.GetBinContent(b)
        s = h_sub.GetBinContent(b)
        es = h_sub.GetBinError(b)
        eb = h_bkg.GetBinError(b)
        if u > 0:
            r = s / u
            er = math.sqrt(((1.0 - r) * es)**2 + (r * eb)**2) / u
            hr.SetBinContent(b, r)
            hr.SetBinError(b, er)
        else:
            hr.SetBinContent(b, 0.0)
            hr.SetBinError(b, 0.0)
    return hr

def correlated_sys_ratio(h_var, h_nom, name):
    """For fully correlated systematic variation over same sample: sigma_R ~ |sigma_var - sigma_nom| / nom."""
    hr = h_var.Clone(name)
    for b in range(1, hr.GetNbinsX()+1):
        nom = h_nom.GetBinContent(b)
        var = h_var.GetBinContent(b)
        if nom > 0:
            hr.SetBinContent(b, var / nom)
            hr.SetBinError(b, abs(h_var.GetBinError(b) - h_nom.GetBinError(b)) / nom)
        else:
            hr.SetBinContent(b, 0.0)
            hr.SetBinError(b, 0.0)
    return hr

def find_j(d, t_idx, jidx):
    for k in d.GetListOfKeys():
        if f"C0T{t_idx}J{jidx}" in k.GetName():
            return d.Get(k.GetName())
    return None

for jidx, lo, hi in j_bins:
    h_sig_mix = f_mix.Get(f"energyEnergyCorrelatorProcessed/energyEnergyCorrelatorSignal_C0T{t_idx}J{jidx}").Clone(f"sig_mix_{jidx}")
    h_bkg_mix = f_mix.Get(f"energyEnergyCorrelatorProcessed/energyEnergyCorrelatorBackground_C0T{t_idx}J{jidx}").Clone(f"bkg_mix_{jidx}")
    h_sig_perp = f_perp.Get(f"energyEnergyCorrelatorProcessed/energyEnergyCorrelatorSignal_C0T{t_idx}J{jidx}").Clone(f"sig_perp_{jidx}")
    h_bkg_perp = f_perp.Get(f"energyEnergyCorrelatorProcessed/energyEnergyCorrelatorBackground_C0T{t_idx}J{jidx}").Clone(f"bkg_perp_{jidx}")

    h_unsub = same_jet_total(f_mix, jidx, f"unsub_{jidx}")
    norm = total_area(h_unsub)
    # All inputs are already densities. Preserve one common nominal-total scale.
    for h in [h_unsub, h_sig_mix, h_bkg_mix, h_sig_perp, h_bkg_perp]:
        h.Scale(1.0 / norm)

    # =====================================================
    # Plot 01: Unsubtracted vs Mixed-Subtracted vs Perp-Subtracted
    # =====================================================
    c1, p1_top, p1_bot = setup_jussi_split_canvas(f"c1_{lo}_{hi}")
    p1_top.cd()
    style_hist(h_unsub, ROOT.kBlack, 20, 1.05)
    style_hist(h_sig_mix, ROOT.kBlue+1, 21, 1.0)
    style_hist(h_sig_perp, ROOT.kRed+1, 24, 1.05)

    h_unsub.GetXaxis().SetRangeUser(DR_LOW, DR_HIGH)
    h_unsub.GetXaxis().SetLabelSize(0)
    h_unsub.GetYaxis().SetTitle("EEC / total area")
    h_unsub.GetYaxis().SetTitleSize(0.055)
    h_unsub.GetYaxis().SetLabelSize(0.048)
    h_unsub.GetYaxis().SetTitleOffset(1.30)
    ymax1 = max(h_unsub.GetMaximum(), 1e-2) * 4.0
    h_unsub.SetMaximum(ymax1)
    h_unsub.SetMinimum(max(ymax1 * 1e-4, 1e-3))
    h_unsub.Draw("PE")
    h_sig_mix.Draw("PE SAME")
    h_sig_perp.Draw("PE SAME")

    leg1 = ROOT.TLegend(0.20, 0.14, 0.56, 0.36)
    leg1.SetBorderSize(0)
    leg1.SetFillStyle(0)
    leg1.SetTextSize(0.042)
    leg1.AddEntry(h_unsub, "Unsubtracted (Signal + Bkg)", "lp")
    leg1.AddEntry(h_sig_mix, "Subtracted (Mixed cone)", "lp")
    leg1.AddEntry(h_sig_perp, "Subtracted (Perp cone)", "lp")
    leg1.Draw()

    info1 = ROOT.TLatex()
    info1.SetNDC()
    info1.SetTextFont(42)
    info1.SetTextSize(0.043)
    info1.DrawLatex(0.20, 0.42, f"{lo} < p_{{T}}^{{jet}} < {hi} GeV, |#eta^{{jet}}| < 1.6")
    info1.DrawLatex(0.20, 0.37, "p_{T}^{trk} > 2 GeV, n = 1")
    hdr1 = draw_cms_jussi(p1_top)

    p1_bot.cd()
    r_mix = correlated_sub_ratio(h_sig_mix, h_bkg_mix, h_unsub, f"rmix_{jidx}")
    r_perp = correlated_sub_ratio(h_sig_perp, h_bkg_perp, h_unsub, f"rperp_{jidx}")
    style_hist(r_mix, ROOT.kBlue+1, 21, 0.95)
    style_hist(r_perp, ROOT.kRed+1, 24, 1.0)

    r_mix.GetXaxis().SetRangeUser(DR_LOW, DR_HIGH)
    r_mix.GetXaxis().SetTitle("#DeltaR")
    r_mix.GetXaxis().SetTitleSize(0.115)
    r_mix.GetXaxis().SetLabelSize(0.10)
    r_mix.GetXaxis().SetTitleOffset(1.05)
    r_mix.GetYaxis().SetTitle("Sub. / Unsub.")
    r_mix.GetYaxis().SetTitleSize(0.105)
    r_mix.GetYaxis().SetLabelSize(0.095)
    r_mix.GetYaxis().SetTitleOffset(0.68)
    r_mix.GetYaxis().SetNdivisions(505)
    r_mix.SetMinimum(0.5)
    r_mix.SetMaximum(1.12)
    r_mix.Draw("PE")
    r_perp.Draw("PE SAME")

    line1 = ROOT.TLine(DR_LOW, 1.0, DR_HIGH, 1.0)
    line1.SetLineStyle(2)
    line1.SetLineColor(ROOT.kGray+2)
    line1.Draw()

    tag1 = f"01_eec_signal_and_background_jpt{lo}_{hi}"
    save_plot(c1, out_dir, tag1)

    # =====================================================
    # Plot 02: Background Estimations Only (Mixed vs Perp) + Perp / Mixed
    # =====================================================
    c2, p2_top, p2_bot = setup_jussi_split_canvas(f"c2_{lo}_{hi}")
    p2_top.cd()
    style_hist(h_bkg_mix, ROOT.kBlue+1, 21, 1.0)
    style_hist(h_bkg_perp, ROOT.kRed+1, 20, 1.05)

    h_bkg_perp.GetXaxis().SetRangeUser(DR_LOW, DR_HIGH)
    h_bkg_perp.GetXaxis().SetLabelSize(0)
    h_bkg_perp.GetYaxis().SetTitle("EEC / total area")
    h_bkg_perp.GetYaxis().SetTitleSize(0.055)
    h_bkg_perp.GetYaxis().SetLabelSize(0.048)
    h_bkg_perp.GetYaxis().SetTitleOffset(1.30)
    ymax2 = max(h_bkg_perp.GetMaximum(), h_bkg_mix.GetMaximum(), 1e-4) * 8.0
    h_bkg_perp.SetMaximum(ymax2)
    h_bkg_perp.SetMinimum(max(ymax2 * 1e-5, 1e-5))
    h_bkg_perp.Draw("PE")
    h_bkg_mix.Draw("PE SAME")

    leg2 = ROOT.TLegend(0.20, 0.16, 0.58, 0.32)
    leg2.SetBorderSize(0)
    leg2.SetFillStyle(0)
    leg2.SetTextSize(0.042)
    leg2.AddEntry(h_bkg_perp, "Perpendicular cone bkg", "lp")
    leg2.AddEntry(h_bkg_mix, "Mixed cone bkg", "lp")
    leg2.Draw()

    info2 = ROOT.TLatex()
    info2.SetNDC()
    info2.SetTextFont(42)
    info2.SetTextSize(0.043)
    info2.DrawLatex(0.20, 0.40, f"{lo} < p_{{T}}^{{jet}} < {hi} GeV, |#eta^{{jet}}| < 1.6")
    info2.DrawLatex(0.20, 0.35, "p_{T}^{trk} > 2 GeV, n = 1")
    hdr2 = draw_cms_jussi(p2_top)

    p2_bot.cd()
    r_pm = h_bkg_perp.Clone(f"rpm_{jidx}")
    r_pm.Divide(h_bkg_mix)
    style_hist(r_pm, ROOT.kBlack, 20, 0.95)
    r_pm.GetXaxis().SetRangeUser(DR_LOW, DR_HIGH)
    r_pm.GetXaxis().SetTitle("#DeltaR")
    r_pm.GetXaxis().SetTitleSize(0.115)
    r_pm.GetXaxis().SetLabelSize(0.10)
    r_pm.GetXaxis().SetTitleOffset(1.05)
    r_pm.GetYaxis().SetTitle("Perp / Mixed")
    r_pm.GetYaxis().SetTitleSize(0.105)
    r_pm.GetYaxis().SetLabelSize(0.095)
    r_pm.GetYaxis().SetTitleOffset(0.68)
    r_pm.GetYaxis().SetNdivisions(505)
    positive_pm = [r_pm.GetBinContent(i) for i in range(r_pm.GetXaxis().GetFirst(), r_pm.GetXaxis().GetLast()+1) if r_pm.GetBinContent(i) > 0]
    if positive_pm and max(positive_pm) > 25.0:
        p2_bot.SetLogy()
        r_pm.SetMinimum(min(0.5, min(positive_pm) * 0.5))
    else:
        r_pm.SetMinimum(0.0)
    upper_pm = [r_pm.GetBinContent(i) + r_pm.GetBinError(i) for i in range(r_pm.GetXaxis().GetFirst(), r_pm.GetXaxis().GetLast()+1) if r_pm.GetBinContent(i) > 0]
    r_pm.SetMaximum(max(max(upper_pm, default=0.0) * 1.25, 3.0))
    r_pm.Draw("PE")

    line2 = ROOT.TLine(DR_LOW, 1.0, DR_HIGH, 1.0)
    line2.SetLineStyle(2)
    line2.SetLineColor(ROOT.kGray+2)
    line2.Draw()

    tag2 = f"02_eec_background_pairings_jpt{lo}_{hi}"
    save_plot(c2, out_dir, tag2)

    # =====================================================
    # Plot 03: Raw EEC & Systematic Variations + Variation / Raw Ratio
    # =====================================================
    h_raw_nom = find_j(f_mix.Get("energyEnergyCorrelator/SignalConePair"), t_idx, jidx).Clone(f"raw_nom_{jidx}")
    h_ep = find_j(f_mix.Get("energyEnergyCorrelatorEfficiencyVariationPlus/SignalConePair"), t_idx, jidx).Clone(f"raw_ep_{jidx}")
    h_em = find_j(f_mix.Get("energyEnergyCorrelatorEfficiencyVariationMinus/SignalConePair"), t_idx, jidx).Clone(f"raw_em_{jidx}")
    h_pp = find_j(f_mix.Get("energyEnergyCorrelatorPairEfficiencyVariationPlus/SignalConePair"), t_idx, jidx).Clone(f"raw_pp_{jidx}")
    h_pm = find_j(f_mix.Get("energyEnergyCorrelatorPairEfficiencyVariationMinus/SignalConePair"), t_idx, jidx).Clone(f"raw_pm_{jidx}")

    for h in [h_raw_nom, h_ep, h_em, h_pp, h_pm]:
        h.Scale(1.0 / norm)

    c3, p3_top, p3_bot = setup_jussi_split_canvas(f"c3_{lo}_{hi}")
    p3_top.cd()
    style_hist(h_raw_nom, ROOT.kBlack, 20, 1.05)
    style_hist(h_ep, ROOT.kRed+1, 21, 0.95)
    style_hist(h_em, ROOT.kBlue+1, 24, 1.0)
    style_hist(h_pp, ROOT.kGreen+2, 22, 1.0)
    style_hist(h_pm, ROOT.kMagenta+1, 25, 0.95)

    h_raw_nom.GetXaxis().SetRangeUser(DR_LOW, DR_HIGH)
    h_raw_nom.GetXaxis().SetLabelSize(0)
    h_raw_nom.GetYaxis().SetTitle("EEC / total area")
    h_raw_nom.GetYaxis().SetTitleSize(0.055)
    h_raw_nom.GetYaxis().SetLabelSize(0.048)
    h_raw_nom.GetYaxis().SetTitleOffset(1.30)
    ymax3 = max(h_raw_nom.GetMaximum(), 1e-2) * 4.0
    h_raw_nom.SetMaximum(ymax3)
    h_raw_nom.SetMinimum(max(ymax3 * 1e-4, 1e-3))
    h_raw_nom.Draw("PE")
    for h in [h_ep, h_em, h_pp, h_pm]:
        h.Draw("PE SAME")

    leg3 = ROOT.TLegend(0.20, 0.12, 0.60, 0.36)
    leg3.SetBorderSize(0)
    leg3.SetFillStyle(0)
    leg3.SetTextSize(0.040)
    leg3.AddEntry(h_raw_nom, "Raw EEC (Nominal)", "lp")
    leg3.AddEntry(h_ep, "Track Eff +", "lp")
    leg3.AddEntry(h_em, "Track Eff -", "lp")
    leg3.AddEntry(h_pp, "Pair Eff +", "lp")
    leg3.AddEntry(h_pm, "Pair Eff -", "lp")
    leg3.Draw()

    info3 = ROOT.TLatex()
    info3.SetNDC()
    info3.SetTextFont(42)
    info3.SetTextSize(0.043)
    info3.DrawLatex(0.20, 0.42, f"{lo} < p_{{T}}^{{jet}} < {hi} GeV, |#eta^{{jet}}| < 1.6")
    info3.DrawLatex(0.20, 0.37, "p_{T}^{trk} > 2 GeV, n = 1")
    hdr3 = draw_cms_jussi(p3_top)

    p3_bot.cd()
    r_ep = correlated_sys_ratio(h_ep, h_raw_nom, f"rep_{jidx}")
    r_em = correlated_sys_ratio(h_em, h_raw_nom, f"rem_{jidx}")
    r_pp = correlated_sys_ratio(h_pp, h_raw_nom, f"rpp_{jidx}")
    r_pm = correlated_sys_ratio(h_pm, h_raw_nom, f"rpm3_{jidx}")
    style_hist(r_ep, ROOT.kRed+1, 21, 0.95)
    style_hist(r_em, ROOT.kBlue+1, 24, 1.0)
    style_hist(r_pp, ROOT.kGreen+2, 22, 1.0)
    style_hist(r_pm, ROOT.kMagenta+1, 25, 0.95)

    r_ep.GetXaxis().SetRangeUser(DR_LOW, DR_HIGH)
    r_ep.GetXaxis().SetTitle("#DeltaR")
    r_ep.GetXaxis().SetTitleSize(0.115)
    r_ep.GetXaxis().SetLabelSize(0.10)
    r_ep.GetXaxis().SetTitleOffset(1.05)
    r_ep.GetYaxis().SetTitle("Var. / Nom.")
    r_ep.GetYaxis().SetTitleSize(0.105)
    r_ep.GetYaxis().SetLabelSize(0.095)
    r_ep.GetYaxis().SetTitleOffset(0.68)
    r_ep.GetYaxis().SetNdivisions(505)
    r_ep.SetMinimum(0.95)
    r_ep.SetMaximum(1.05)
    r_ep.Draw("PE")
    for hr in [r_em, r_pp, r_pm]:
        hr.Draw("PE SAME")

    line3 = ROOT.TLine(DR_LOW, 1.0, DR_HIGH, 1.0)
    line3.SetLineStyle(2)
    line3.SetLineColor(ROOT.kGray+2)
    line3.Draw()

    tag3 = f"03_eec_systematics_and_variance_jpt{lo}_{hi}"
    save_plot(c3, out_dir, tag3)

print("Generated 01, 02, 03 plots successfully.")
os._exit(0)
