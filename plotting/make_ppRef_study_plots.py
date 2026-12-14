import os
import math
import ROOT
from ppRef_plot_normalization import DR_LOW, DR_HIGH, same_jet_total, total_area, save_plot

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptTitle(0)
ROOT.gStyle.SetPadTickX(1)
ROOT.gStyle.SetPadTickY(1)

in_path = "/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/ppRef_HardProbes0_projected.root"
out_dir = os.environ.get("PPREF_PLOT_OUTPUT_DIR", "/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/plots_ppRef_HardProbes0")
os.makedirs(out_dir, exist_ok=True)

f = ROOT.TFile.Open(in_path, "READ")

def save_canvas(c, name):
    save_plot(c, out_dir, name)

def add_cms_header(pad, subtitle="ppRef 5.36 TeV (HardProbes0, 302 files)"):
    pad.cd()
    lat = ROOT.TLatex()
    lat.SetNDC()
    lat.SetTextFont(62)
    lat.SetTextSize(0.045)
    lat.DrawLatex(0.14, 0.93, "CMS")
    lat.SetTextFont(52)
    lat.SetTextSize(0.036)
    lat.DrawLatex(0.22, 0.93, "Preliminary")
    lat.SetTextFont(42)
    lat.SetTextSize(0.034)
    lat.SetTextAlign(31)
    lat.DrawLatex(0.95, 0.93, subtitle)
    return lat

# ---------------------------------------------------------
# 1. EEC Signal vs Mixed Background & S/B across jet pT bins
# ---------------------------------------------------------
# Find JetPtBinEdgesEEC indices from JCard
jc = f.Get("JCard")
v_jpt = jc.Get("JetPtBinEdgesEEC")
jpt_edges = [v_jpt(i) for i in range(v_jpt.GetLwb(), v_jpt.GetUpb()+1)]
# Pick 4 representative bins if available (e.g. 40-80, 80-120, 120-160, 160-200)
target_ranges = [(40, 80), (80, 120), (120, 160), (160, 200)]
j_indices = []
for lo, hi in target_ranges:
    for idx in range(len(jpt_edges)-1):
        if abs(jpt_edges[idx]-lo) < 1 and abs(jpt_edges[idx+1]-hi) < 1:
            j_indices.append((idx, f"{lo} < p_{{T}}^{{jet}} < {hi} GeV"))
            break
if not j_indices:
    j_indices = [(i, f"Jet bin {i}") for i in range(min(4, len(jpt_edges)-1))]

c1 = ROOT.TCanvas("c1", "EEC Signal vs Background", 1400, 900)
c1.Divide(2, 2)
keep1 = []
for pad_i, (jidx, label) in enumerate(j_indices[:4], start=1):
    pad = c1.cd(pad_i)
    p_top = ROOT.TPad(f"pt_{pad_i}", "", 0.0, 0.32, 1.0, 1.0)
    p_bot = ROOT.TPad(f"pb_{pad_i}", "", 0.0, 0.0, 1.0, 0.32)
    p_top.SetBottomMargin(0.02)
    p_top.SetTopMargin(0.10)
    p_top.SetLeftMargin(0.14)
    p_top.SetLogx()
    p_top.SetLogy()
    p_bot.SetTopMargin(0.03)
    p_bot.SetBottomMargin(0.28)
    p_bot.SetLeftMargin(0.14)
    p_bot.SetLogx()
    p_bot.SetLogy()
    p_top.Draw()
    p_bot.Draw()

    h_raw = same_jet_total(f, jidx, f"total_overview_{jidx}")
    h_bkg = f.Get(f"energyEnergyCorrelatorProcessed/energyEnergyCorrelatorBackground_C0T3J{jidx}").Clone(f"bkg_overview_{jidx}")
    h_sig = f.Get(f"energyEnergyCorrelatorProcessed/energyEnergyCorrelatorSignal_C0T3J{jidx}").Clone(f"sig_overview_{jidx}")
    area = total_area(h_raw)
    for histogram in [h_raw, h_bkg, h_sig]:
        histogram.Scale(1.0 / area)

    p_top.cd()
    h_raw.SetLineColor(ROOT.kBlack)
    h_raw.SetMarkerColor(ROOT.kBlack)
    h_raw.SetMarkerStyle(20)
    h_raw.SetMarkerSize(0.7)
    h_raw.GetXaxis().SetRangeUser(DR_LOW, DR_HIGH)
    h_raw.GetXaxis().SetLabelSize(0)
    h_raw.GetYaxis().SetTitle("EEC / total area")
    h_raw.GetYaxis().SetTitleSize(0.05)
    h_raw.GetYaxis().SetTitleOffset(1.2)
    ymax = max(h_raw.GetMaximum(), 1e-3) * 5.0
    h_raw.SetMaximum(ymax)
    h_raw.SetMinimum(max(ymax * 1e-5, 1e-6))
    h_raw.Draw("PE")

    h_sig.SetLineColor(ROOT.kBlue+1)
    h_sig.SetMarkerColor(ROOT.kBlue+1)
    h_sig.SetMarkerStyle(21)
    h_sig.SetMarkerSize(0.7)
    h_sig.Draw("PE SAME")

    h_bkg.SetLineColor(ROOT.kRed+1)
    h_bkg.SetMarkerColor(ROOT.kRed+1)
    h_bkg.SetMarkerStyle(24)
    h_bkg.SetMarkerSize(0.7)
    h_bkg.Draw("PE SAME")

    leg = ROOT.TLegend(0.18, 0.35, 0.52, 0.55)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextSize(0.04)
    leg.AddEntry(h_raw, "Raw EEC (Signal+Bkg)", "lp")
    leg.AddEntry(h_sig, "Subtracted Signal", "lp")
    leg.AddEntry(h_bkg, "Mixed-Cone Bkg", "lp")
    leg.Draw()

    lat = add_cms_header(p_top, label)
    lat2 = ROOT.TLatex()
    lat2.SetNDC()
    lat2.SetTextFont(42)
    lat2.SetTextSize(0.038)
    lat2.DrawLatex(0.18, 0.60, "p_{T}^{trk} > 2 GeV, n = 1")

    p_bot.cd()
    h_sb = h_sig.Clone(f"h_sb_{jidx}")
    h_sb.Divide(h_bkg)
    h_sb.SetLineColor(ROOT.kBlue+1)
    h_sb.SetMarkerColor(ROOT.kBlue+1)
    h_sb.SetMarkerStyle(20)
    h_sb.SetMarkerSize(0.6)
    h_sb.GetXaxis().SetRangeUser(DR_LOW, DR_HIGH)
    h_sb.GetXaxis().SetTitle("#DeltaR")
    h_sb.GetXaxis().SetTitleSize(0.11)
    h_sb.GetXaxis().SetLabelSize(0.10)
    h_sb.GetYaxis().SetTitle("Signal / Bkg")
    h_sb.GetYaxis().SetTitleSize(0.095)
    h_sb.GetYaxis().SetTitleOffset(0.55)
    h_sb.GetYaxis().SetLabelSize(0.09)
    positive_sb = [h_sb.GetBinContent(i) for i in range(h_sb.GetXaxis().GetFirst(), h_sb.GetXaxis().GetLast()+1) if h_sb.GetBinContent(i) > 0]
    h_sb.SetMinimum(min(positive_sb) * 0.5 if positive_sb else 0.1)
    h_sb.SetMaximum(max(h_sb.GetMaximum() * 1.5, 5.0))
    h_sb.Draw("PE")

    keep1.extend([p_top, p_bot, leg, lat, lat2, h_raw, h_bkg, h_sig, h_sb])

save_canvas(c1, "01_eec_signal_and_background")

# ---------------------------------------------------------
# 2. Background Pairing Decomposition (from energyEnergyCorrelator dir)
# ---------------------------------------------------------
c2 = ROOT.TCanvas("c2", "Background Pairings", 1100, 700)
c2.SetLogx()
c2.SetLogy()
c2.SetLeftMargin(0.13)
c2.SetRightMargin(0.32)
c2.SetBottomMargin(0.12)

pairing_specs = [
    ("SignalConePair", ROOT.kBlack, 20, "Signal-Signal (Jet cone)"),
    ("SignalMixedConePair", ROOT.kBlue+1, 21, "Signal-Mixed cone"),
    ("MixedConePair", ROOT.kRed+1, 24, "Mixed-Mixed cone"),
    ("SignalPerpendicularConePair", ROOT.kGreen+2, 22, "Signal-Perp cone"),
    ("PerpendicularConePair", ROOT.kMagenta+1, 25, "Perp-Perp cone"),
]
leg2 = ROOT.TLegend(0.70, 0.38, 0.99, 0.68)
leg2.SetBorderSize(0)
leg2.SetFillStyle(0)
leg2.SetTextSize(0.032)

first = True
keep2 = [leg2]
# Use 80-120 GeV bin if present, else first
j_pick = j_indices[1][0] if len(j_indices) > 1 else j_indices[0][0]
j_lbl = j_indices[1][1] if len(j_indices) > 1 else j_indices[0][1]

pairing_total = same_jet_total(f, j_pick, "pairing_total")
pairing_area = total_area(pairing_total)

for pname, col, msty, plbl in pairing_specs:
    d_pair = f.Get(f"energyEnergyCorrelator/{pname}")
    if not d_pair:
        continue
    # Find histogram matching C0T3J{j_pick}
    h = None
    for k in d_pair.GetListOfKeys():
        if f"C0T3J{j_pick}" in k.GetName():
            h = d_pair.Get(k.GetName()).Clone(f"pairing_{pname}_{j_pick}")
            break
    if not h:
        continue
    h.Scale(1.0 / pairing_area)
    h.SetLineColor(col)
    h.SetMarkerColor(col)
    h.SetMarkerStyle(msty)
    h.SetMarkerSize(0.8)
    h.GetXaxis().SetRangeUser(DR_LOW, DR_HIGH)
    if first:
        h.GetXaxis().SetTitle("#DeltaR")
        h.GetYaxis().SetTitle("EEC / total area")
        h.SetMinimum(max(h.GetMaximum()*1e-7, 1e-8))
        h.Draw("PE")
        first = False
    else:
        h.Draw("PE SAME")
    leg2.AddEntry(h, plbl, "lp")
    keep2.append(h)

leg2.Draw()
lat_c2 = add_cms_header(c2, f"{j_lbl}, p_{{T}}^{{trk}} > 2 GeV")
save_canvas(c2, "02_eec_background_pairings")

# ---------------------------------------------------------
# 3. EEC Systematics & Statistical Variance Study
# ---------------------------------------------------------
c3 = ROOT.TCanvas("c3", "Systematics and Variance", 1200, 550)
c3.Divide(2, 1)

p3a = c3.cd(1)
p3a.SetLogx()
p3a.SetLeftMargin(0.14)
p3a.SetBottomMargin(0.12)
s_nom = f.Get("energyEnergyCorrelator/SignalConePair")
s_ep = f.Get("energyEnergyCorrelatorEfficiencyVariationPlus/SignalConePair")
s_em = f.Get("energyEnergyCorrelatorEfficiencyVariationMinus/SignalConePair")
s_pp = f.Get("energyEnergyCorrelatorPairEfficiencyVariationPlus/SignalConePair")
s_pm = f.Get("energyEnergyCorrelatorPairEfficiencyVariationMinus/SignalConePair")

def find_j(d, jidx):
    for k in d.GetListOfKeys():
        if f"C0T3J{jidx}" in k.GetName():
            return d.Get(k.GetName())
    return None

h_nom = find_j(s_nom, j_pick)
ratios = []
for lbl, d_sys, col, sty in [
    ("Track Eff + / Nom", s_ep, ROOT.kRed+1, 20),
    ("Track Eff - / Nom", s_em, ROOT.kBlue+1, 24),
    ("Pair Eff + / Nom", s_pp, ROOT.kGreen+2, 21),
    ("Pair Eff - / Nom", s_pm, ROOT.kMagenta+1, 25),
]:
    hs = find_j(d_sys, j_pick)
    hr = hs.Clone(f"r_{lbl}")
    hr.Divide(h_nom)
    hr.SetLineColor(col)
    hr.SetMarkerColor(col)
    hr.SetMarkerStyle(sty)
    hr.SetMarkerSize(0.75)
    ratios.append((lbl, hr))

leg3a = ROOT.TLegend(0.18, 0.65, 0.62, 0.87)
leg3a.SetBorderSize(0)
leg3a.SetFillStyle(0)
leg3a.SetTextSize(0.034)
for idx, (lbl, hr) in enumerate(ratios):
    hr.GetXaxis().SetRangeUser(DR_LOW, DR_HIGH)
    hr.GetXaxis().SetTitle("#DeltaR")
    hr.GetYaxis().SetTitle("Systematic / Nominal")
    hr.SetMinimum(0.95)
    hr.SetMaximum(1.05)
    hr.Draw("P" if idx == 0 else "P SAME")
    leg3a.AddEntry(hr, lbl, "p")
leg3a.Draw()
lat3a = add_cms_header(p3a, f"Systematics ({j_lbl})")

p3b = c3.cd(2)
p3b.SetLogx()
p3b.SetLogy()
p3b.SetLeftMargin(0.14)
p3b.SetBottomMargin(0.12)
leg3b = ROOT.TLegend(0.18, 0.65, 0.62, 0.87)
leg3b.SetBorderSize(0)
leg3b.SetFillStyle(0)
leg3b.SetTextSize(0.032)
cols_j = [ROOT.kBlack, ROOT.kBlue+1, ROOT.kRed+1, ROOT.kGreen+2]
keep3 = [leg3a, leg3b, lat3a]
for idx, (jidx, jlbl) in enumerate(j_indices[:4]):
    hj = f.Get(f"energyEnergyCorrelatorProcessed/energyEnergyCorrelatorSignal_C0T3J{jidx}")
    hrel = hj.Clone(f"relerr_{jidx}")
    for b in range(1, hrel.GetNbinsX()+1):
        val = abs(hj.GetBinContent(b))
        err = hj.GetBinError(b)
        hrel.SetBinContent(b, (100.0*err/val) if val > 0 else 0.0)
        hrel.SetBinError(b, 0.0)
    hrel.SetLineColor(cols_j[idx])
    hrel.SetMarkerColor(cols_j[idx])
    hrel.SetMarkerStyle(20+idx)
    hrel.SetMarkerSize(0.75)
    hrel.GetXaxis().SetRangeUser(DR_LOW, DR_HIGH)
    hrel.GetXaxis().SetTitle("#DeltaR")
    hrel.GetYaxis().SetTitle("Stat. Rel. Uncertainty (%)")
    hrel.SetMinimum(0.1)
    hrel.SetMaximum(200.0)
    hrel.Draw("LP" if idx == 0 else "LP SAME")
    leg3b.AddEntry(hrel, jlbl, "lp")
    keep3.append(hrel)
leg3b.Draw()
lat3b = add_cms_header(p3b, "EEC Statistical Variance")
save_canvas(c3, "03_eec_systematics_and_variance")

# ---------------------------------------------------------
# 4. Unfolding Covariance & Inclusive Jet pT Spectrum
# ---------------------------------------------------------
c4 = ROOT.TCanvas("c4", "Unfolding Covariance and Jet pT", 1200, 550)
c4.Divide(2, 1)

p4a = c4.cd(1)
p4a.SetRightMargin(0.15)
p4a.SetLeftMargin(0.12)
p4a.SetBottomMargin(0.12)
p4a.SetLogz()
h_cov = f.Get("jetPtUnfoldingCovariance/jetPtUnfoldingCovariance_C0T1")
if h_cov:
    h_cov.GetXaxis().SetTitle("Unfolded Bin Index (i)")
    h_cov.GetYaxis().SetTitle("Unfolded Bin Index (j)")
    h_cov.Draw("COLZ")
lat4a = add_cms_header(p4a, "Unfolding Covariance (T1)")

p4b = c4.cd(2)
p4b.SetLogy()
p4b.SetLeftMargin(0.14)
p4b.SetBottomMargin(0.12)
h_jpt = f.Get("inclusiveJet/inclusiveJetPt_C0")
if h_jpt:
    h_jpt.SetLineColor(ROOT.kBlue+1)
    h_jpt.SetMarkerColor(ROOT.kBlue+1)
    h_jpt.SetMarkerStyle(20)
    h_jpt.SetMarkerSize(0.7)
    h_jpt.GetXaxis().SetRangeUser(10, 400)
    h_jpt.GetXaxis().SetTitle("p_{T}^{jet} (GeV)")
    h_jpt.GetYaxis().SetTitle("Jet Counts")
    h_jpt.Draw("PE")
lat4b = add_cms_header(p4b, "Inclusive Jet p_{T}")
save_canvas(c4, "04_unfolding_covariance_and_jetpt")

# ---------------------------------------------------------
# 5. Data QA & Physics Summary (4-panel)
# ---------------------------------------------------------
c5 = ROOT.TCanvas("c5", "Data QA Summary", 1300, 950)
c5.Divide(2, 2)

# Panel 1: Vertex Z
p5_1 = c5.cd(1)
p5_1.SetLeftMargin(0.14)
h_vz = f.Get("vertexZ")
h_vz.SetLineColor(ROOT.kBlack)
h_vz.SetFillColorAlpha(ROOT.kAzure+1, 0.35)
h_vz.GetXaxis().SetTitle("v_{z} (cm)")
h_vz.GetYaxis().SetTitle("Selected Events")
h_vz.Draw("HIST")
lat5_1 = add_cms_header(p5_1, "Primary Vertex z")

# Panel 2: Jet Eta-Phi
p5_2 = c5.cd(2)
p5_2.SetRightMargin(0.15)
p5_2.SetLeftMargin(0.12)
h_ep = f.Get("inclusiveJet/inclusiveJetEtaPhi_C0")
h_ep.GetXaxis().SetTitle("#phi^{jet}")
h_ep.GetYaxis().SetTitle("#eta^{jet}")
h_ep.Draw("COLZ")
lat5_2 = add_cms_header(p5_2, "Jet #eta-#phi (Veto Applied)")

# Panel 3: Track pT Corrected vs Uncorrected
p5_3 = c5.cd(3)
p5_3.SetLogy()
p5_3.SetLeftMargin(0.14)
h_tc = f.Get("track/trackPt_C0")
h_tu = f.Get("trackUncorrected/trackUncorrectedPt_C0")
h_tc.SetLineColor(ROOT.kRed+1)
h_tc.SetMarkerColor(ROOT.kRed+1)
h_tc.SetMarkerStyle(20)
h_tc.SetMarkerSize(0.6)
h_tu.SetLineColor(ROOT.kBlack)
h_tu.SetMarkerColor(ROOT.kBlack)
h_tu.SetMarkerStyle(24)
h_tu.SetMarkerSize(0.6)
h_tc.GetXaxis().SetRangeUser(0.5, 100)
h_tc.GetXaxis().SetTitle("p_{T}^{trk} (GeV)")
h_tc.GetYaxis().SetTitle("Track Counts")
h_tc.Draw("PE")
h_tu.Draw("PE SAME")
leg5_3 = ROOT.TLegend(0.45, 0.70, 0.88, 0.87)
leg5_3.SetBorderSize(0)
leg5_3.SetFillStyle(0)
leg5_3.SetTextSize(0.036)
leg5_3.AddEntry(h_tc, "Efficiency Corrected", "lp")
leg5_3.AddEntry(h_tu, "Uncorrected", "lp")
leg5_3.Draw()
lat5_3 = add_cms_header(p5_3, "Tracking Efficiency Effect")

# Panel 4: EEC Signal overlay across Jet pT
p5_4 = c5.cd(4)
p5_4.SetLogx()
p5_4.SetLogy()
p5_4.SetLeftMargin(0.14)
leg5_4 = ROOT.TLegend(0.17, 0.14, 0.56, 0.38)
leg5_4.SetBorderSize(0)
leg5_4.SetFillStyle(0)
leg5_4.SetTextSize(0.033)
keep5 = []
for idx, (jidx, jlbl) in enumerate(j_indices[:4]):
    hs = f.Get(f"energyEnergyCorrelatorProcessed/energyEnergyCorrelatorSignal_C0T3J{jidx}").Clone(f"sig_ov_{jidx}")
    overlay_total = same_jet_total(f, jidx, f"overlay_total_{jidx}")
    hs.Scale(1.0 / total_area(overlay_total))
    hs.SetLineColor(cols_j[idx])
    hs.SetMarkerColor(cols_j[idx])
    hs.SetMarkerStyle(20+idx)
    hs.SetMarkerSize(0.7)
    hs.GetXaxis().SetRangeUser(DR_LOW, DR_HIGH)
    hs.GetXaxis().SetTitle("#DeltaR")
    hs.GetYaxis().SetTitle("EEC / total area")
    hs.SetMinimum(1e-2)
    hs.SetMaximum(50.0)
    hs.Draw("PE" if idx == 0 else "PE SAME")
    leg5_4.AddEntry(hs, jlbl, "lp")
    keep5.append(hs)
leg5_4.Draw()
lat5_4 = add_cms_header(p5_4, "Subtracted EEC, p_{T}^{trk} > 2 GeV")

save_canvas(c5, "05_data_qa_summary")
f.Close()
print("All 5 plot sets generated successfully in", out_dir)
