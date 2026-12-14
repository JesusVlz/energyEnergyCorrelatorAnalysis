#!/usr/bin/env python3
"""
Produce 1D Jet pT Unfolding Study plots matching Analysis Note Figures 65 and 68.
- Left: 2D Response matrix (Gen jet pT vs Reco jet pT)
- Middle: Unfolded dN/dpT (D'Agostini iterations 2, 4, 6, 8, 10) vs Truth, with Ratio to Truth
- Right: Forward folded dN/dpT vs Measured, with Ratio to Measured
"""
import os, sys
from array import array
from pathlib import Path
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
ROOT.gStyle.SetOptStat(0)
ROOT.gSystem.Load("libRooUnfold")

def remove_out_of_range_2d(h):
    nx = h.GetNbinsX()
    ny = h.GetNbinsY()
    for ix in range(nx + 2):
        h.SetBinContent(ix, 0, 0.0)
        h.SetBinError(ix, 0, 0.0)
        h.SetBinContent(ix, ny + 1, 0.0)
        h.SetBinError(ix, ny + 1, 0.0)
    for iy in range(ny + 2):
        h.SetBinContent(0, iy, 0.0)
        h.SetBinError(0, iy, 0.0)
        h.SetBinContent(nx + 1, iy, 0.0)
        h.SetBinError(nx + 1, iy, 0.0)

def forward_fold(unfolded_h, response_matrix):
    n_gen = response_matrix.GetNbinsY()
    n_reco = response_matrix.GetNbinsX()
    folded = unfolded_h.Clone(f"{unfolded_h.GetName()}_Folded")
    folded.Reset()
    for i_gen in range(1, n_gen + 1):
        reco_sum = sum(response_matrix.GetBinContent(i_reco, i_gen) for i_reco in range(1, n_reco + 1))
        if reco_sum == 0:
            continue
        truth_content = unfolded_h.GetBinContent(i_gen)
        truth_err = unfolded_h.GetBinError(i_gen)
        for i_reco in range(1, n_reco + 1):
            mat_content = response_matrix.GetBinContent(i_reco, i_gen)
            mat_err = response_matrix.GetBinError(i_reco, i_gen)
            if mat_content == 0:
                continue
            reco_frac = mat_content / reco_sum
            rel_mat_err = mat_err / mat_content if mat_content > 0 else 0
            rel_truth_err = truth_err / truth_content if truth_content > 0 else 0
            val_update = reco_frac * truth_content
            err_update = (rel_mat_err**2 + rel_truth_err**2)**0.5 * val_update
            folded.SetBinContent(i_reco, folded.GetBinContent(i_reco) + val_update)
            cur_err = folded.GetBinError(i_reco)
            folded.SetBinError(i_reco, (cur_err**2 + err_update**2)**0.5)
    return folded

def slice_response_40_500(h_orig):
    edges = [40.0, 80.0, 120.0, 160.0, 200.0, 300.0, 500.0]
    arr = array("d", edges)
    nb = len(edges) - 1
    h_new = ROOT.TH2D("resp_2d_clone", "", nb, arr, nb, arr)
    h_new.Sumw2()
    for ix in range(1, nb + 1):
        ox = h_orig.GetXaxis().FindBin(0.5 * (edges[ix - 1] + edges[ix]))
        for iy in range(1, nb + 1):
            oy = h_orig.GetYaxis().FindBin(0.5 * (edges[iy - 1] + edges[iy]))
            h_new.SetBinContent(ix, iy, h_orig.GetBinContent(ox, oy))
            h_new.SetBinError(ix, iy, h_orig.GetBinError(ox, oy))
    return h_new

def run_1d_unfolding_study(file_path, dir_name, hist_name, sample_title, out_prefix, ratio_min=0.95, ratio_max=1.05):
    f = ROOT.TFile.Open(file_path)
    if not f or f.IsZombie():
        print(f"Error opening {file_path}")
        return
    d = f.Get(dir_name)
    if not d:
        print(f"Directory {dir_name} not found in {file_path}")
        return
    resp_2d_orig = d.Get(hist_name)
    if not resp_2d_orig:
        print(f"Histogram {hist_name} not found in {dir_name}")
        return

    resp_2d = slice_response_40_500(resp_2d_orig)
    remove_out_of_range_2d(resp_2d)

    h_reco = resp_2d.ProjectionX("h_reco")
    h_truth = resp_2d.ProjectionY("h_truth")

    # Set up RooUnfoldResponse
    roo_response = ROOT.RooUnfoldResponse(h_reco, h_truth, resp_2d)

    iterations = [2, 4, 6, 8, 10]
    colors = [ROOT.kBlue, ROOT.kGreen+2, ROOT.kMagenta, ROOT.kCyan+2, ROOT.kOrange+1]
    line_styles = [1, 2, 7, 9, 5]

    unfolded_hists = []
    folded_hists = []

    for it in iterations:
        unfold_bayes = ROOT.RooUnfoldBayes(roo_response, h_reco, it)
        u_h = unfold_bayes.Hunfold().Clone(f"unfolded_iter_{it}")
        f_h = forward_fold(u_h, resp_2d)
        unfolded_hists.append(u_h)
        folded_hists.append(f_h)

    # Normalization to bin width and area in 40-500 GeV
    norm_low, norm_high = 40.1, 499.9
    def norm_hist(h):
        h.Scale(1.0, "width")
        b1 = h.FindBin(norm_low)
        b2 = h.FindBin(norm_high)
        integral = h.Integral(b1, b2, "width")
        if integral > 0:
            h.Scale(1.0 / integral)

    norm_hist(h_reco)
    norm_hist(h_truth)
    for u in unfolded_hists:
        norm_hist(u)
    for fl in folded_hists:
        norm_hist(fl)

    # Ratios
    r_reco_to_truth = h_reco.Clone("r_reco_to_truth")
    r_reco_to_truth.Divide(h_truth)

    u_ratios = []
    for u in unfolded_hists:
        r = u.Clone(f"r_{u.GetName()}_to_truth")
        r.Divide(h_truth)
        u_ratios.append(r)

    f_ratios = []
    for fl in folded_hists:
        r = fl.Clone(f"r_{fl.GetName()}_to_reco")
        r.Divide(h_reco)
        f_ratios.append(r)

    # Create 3-panel canvas
    c = ROOT.TCanvas(f"c_1d_{out_prefix}", f"1D Unfolding {sample_title}", 1900, 650)
    c.Divide(3, 1, 0.005, 0.005)

    # ---------------- PANEL 1: Response Matrix ----------------
    c.cd(1)
    ROOT.gPad.SetLeftMargin(0.14)
    ROOT.gPad.SetRightMargin(0.14)
    ROOT.gPad.SetTopMargin(0.08)
    ROOT.gPad.SetBottomMargin(0.13)
    ROOT.gPad.SetLogz(True)

    resp_plot = resp_2d.Clone("resp_plot")
    resp_plot.GetXaxis().SetRangeUser(40, 500)
    resp_plot.GetYaxis().SetRangeUser(40, 500)
    resp_plot.GetXaxis().SetTitle("Reco jet p_{T} [GeV]")
    resp_plot.GetYaxis().SetTitle("Gen jet p_{T} [GeV]")
    resp_plot.GetXaxis().SetTitleSize(0.045)
    resp_plot.GetYaxis().SetTitleSize(0.045)
    resp_plot.GetXaxis().SetTitleOffset(1.2)
    resp_plot.GetYaxis().SetTitleOffset(1.3)
    resp_plot.SetTitle("")
    resp_plot.Draw("colz")

    t1 = ROOT.TLatex()
    t1.SetNDC(True)
    t1.SetTextFont(62)
    t1.SetTextSize(0.05)
    t1.DrawLatex(0.18, 0.85, sample_title)

    # ---------------- PANEL 2: Unfolded vs Truth ----------------
    c.cd(2)
    p2_top = ROOT.TPad("p2_top", "", 0, 0.30, 1, 1.0)
    p2_bottom = ROOT.TPad("p2_bottom", "", 0, 0.0, 1, 0.30)
    p2_top.SetLeftMargin(0.15)
    p2_top.SetRightMargin(0.04)
    p2_top.SetTopMargin(0.08)
    p2_top.SetBottomMargin(0.02)
    p2_top.SetLogy(True)
    p2_bottom.SetLeftMargin(0.15)
    p2_bottom.SetRightMargin(0.04)
    p2_bottom.SetTopMargin(0.02)
    p2_bottom.SetBottomMargin(0.32)

    p2_top.Draw()
    p2_bottom.Draw()

    p2_top.cd()
    frame2 = ROOT.TH1F("frame2", "", 100, 40, 500)
    frame2.SetMinimum(1e-5)
    frame2.SetMaximum(5e-1)
    frame2.GetYaxis().SetTitle("dN/dp_{T}")
    frame2.GetYaxis().SetTitleSize(0.065)
    frame2.GetYaxis().SetTitleOffset(0.95)
    frame2.GetXaxis().SetLabelSize(0)
    frame2.Draw("AXIS")

    h_truth.SetLineColor(ROOT.kBlack)
    h_truth.SetLineWidth(2)
    h_truth.Draw("SAME HIST")

    h_reco.SetLineColor(ROOT.kRed)
    h_reco.SetLineWidth(2)
    h_reco.Draw("SAME HIST")

    for u, col, ls in zip(unfolded_hists, colors, line_styles):
        u.SetLineColor(col)
        u.SetLineStyle(ls)
        u.SetLineWidth(2)
        u.Draw("SAME HIST")

    leg2 = ROOT.TLegend(0.30, 0.40, 0.92, 0.90)
    leg2.SetFillStyle(0)
    leg2.SetBorderSize(0)
    leg2.SetTextFont(42)
    leg2.SetTextSize(0.040)
    leg2.AddEntry(ROOT.nullptr, sample_title, "")
    leg2.AddEntry(h_truth, "Generator level jets", "l")
    leg2.AddEntry(h_reco, "Reconstructed jets", "l")
    for it, u in zip(iterations, unfolded_hists):
        leg2.AddEntry(u, f"Unfolded result (D'Agostini, {it} iter)", "l")
    leg2.Draw()

    p2_bottom.cd()
    rframe2 = ROOT.TH1F("rframe2", "", 100, 40, 500)
    rframe2.SetMinimum(ratio_min)
    rframe2.SetMaximum(ratio_max)
    rframe2.GetXaxis().SetTitle("Jet p_{T} [GeV]")
    rframe2.GetYaxis().SetTitle("Ratio to truth")
    rframe2.GetXaxis().SetTitleSize(0.12)
    rframe2.GetYaxis().SetTitleSize(0.11)
    rframe2.GetXaxis().SetLabelSize(0.10)
    rframe2.GetYaxis().SetLabelSize(0.09)
    rframe2.GetXaxis().SetTitleOffset(1.1)
    rframe2.GetYaxis().SetTitleOffset(0.55)
    rframe2.GetYaxis().SetNdivisions(505)
    rframe2.Draw("AXIS")

    r_reco_to_truth.SetLineColor(ROOT.kRed)
    r_reco_to_truth.SetLineWidth(2)
    r_reco_to_truth.Draw("SAME HIST")

    for r, col, ls in zip(u_ratios, colors, line_styles):
        r.SetLineColor(col)
        r.SetLineStyle(ls)
        r.SetLineWidth(2)
        r.Draw("SAME HIST")

    line1 = ROOT.TLine(40, 1.0, 500, 1.0)
    line1.SetLineStyle(2)
    line1.Draw()

    # ---------------- PANEL 3: Forward Folded vs Measured ----------------
    c.cd(3)
    p3_top = ROOT.TPad("p3_top", "", 0, 0.30, 1, 1.0)
    p3_bottom = ROOT.TPad("p3_bottom", "", 0, 0.0, 1, 0.30)
    p3_top.SetLeftMargin(0.15)
    p3_top.SetRightMargin(0.04)
    p3_top.SetTopMargin(0.08)
    p3_top.SetBottomMargin(0.02)
    p3_top.SetLogy(True)
    p3_bottom.SetLeftMargin(0.15)
    p3_bottom.SetRightMargin(0.04)
    p3_bottom.SetTopMargin(0.02)
    p3_bottom.SetBottomMargin(0.32)

    p3_top.Draw()
    p3_bottom.Draw()

    p3_top.cd()
    frame3 = ROOT.TH1F("frame3", "", 100, 40, 500)
    frame3.SetMinimum(1e-5)
    frame3.SetMaximum(5e-1)
    frame3.GetYaxis().SetTitle("dN/dp_{T}")
    frame3.GetYaxis().SetTitleSize(0.065)
    frame3.GetYaxis().SetTitleOffset(0.95)
    frame3.GetXaxis().SetLabelSize(0)
    frame3.Draw("AXIS")

    h_reco.SetLineColor(ROOT.kBlack)
    h_reco.SetLineWidth(2)
    h_reco.Draw("SAME HIST")

    for fl, col, ls in zip(folded_hists, colors, line_styles):
        fl.SetLineColor(col)
        fl.SetLineStyle(ls)
        fl.SetLineWidth(2)
        fl.Draw("SAME HIST")

    leg3 = ROOT.TLegend(0.30, 0.45, 0.92, 0.90)
    leg3.SetFillStyle(0)
    leg3.SetBorderSize(0)
    leg3.SetTextFont(42)
    leg3.SetTextSize(0.040)
    leg3.AddEntry(ROOT.nullptr, sample_title, "")
    leg3.AddEntry(h_reco, "Measured distribution", "l")
    for it, fl in zip(iterations, folded_hists):
        leg3.AddEntry(fl, f"Forward folded ({it} iter)", "l")
    leg3.Draw()

    p3_bottom.cd()
    rframe3 = ROOT.TH1F("rframe3", "", 100, 40, 500)
    rframe3.SetMinimum(ratio_min)
    rframe3.SetMaximum(ratio_max)
    rframe3.GetXaxis().SetTitle("Jet p_{T} [GeV]")
    rframe3.GetYaxis().SetTitle("Ratio to measured")
    rframe3.GetXaxis().SetTitleSize(0.12)
    rframe3.GetYaxis().SetTitleSize(0.11)
    rframe3.GetXaxis().SetLabelSize(0.10)
    rframe3.GetYaxis().SetLabelSize(0.09)
    rframe3.GetXaxis().SetTitleOffset(1.1)
    rframe3.GetYaxis().SetTitleOffset(0.55)
    rframe3.GetYaxis().SetNdivisions(505)
    rframe3.Draw("AXIS")

    for r, col, ls in zip(f_ratios, colors, line_styles):
        r.SetLineColor(col)
        r.SetLineStyle(ls)
        r.SetLineWidth(2)
        r.Draw("SAME HIST")

    line1.Draw()

    # Save output
    out_pdf = f"figures/unfolding/Figure65_68_jetPtUnfolding_{out_prefix}.pdf"
    out_png = f"figures/unfolding/Figure65_68_jetPtUnfolding_{out_prefix}.png"
    c.SaveAs(out_pdf)
    c.SaveAs(out_png)
    print(f"Saved: {out_pdf} and {out_png}")


def main():
    os.makedirs("figures/unfolding", exist_ok=True)
    # 1. Figure 65: pp Pythia8
    pp_file = "projected/ppMC/partial/ppRef_MC_inclusive_truthGuard5/projections/A/n1_processed.root"
    print("Generating Figure 65 (pp Pythia8)...")
    run_1d_unfolding_study(pp_file, "oneDimensionalJetPtUnfoldingResponse", "oneDimensionalJetPtUnfoldingResponse_C0", "Pythia8 (ppRef 5.36 TeV)", "pp_pythia8", ratio_min=0.97, ratio_max=1.03)

    # 2. Figure 68: OO Centralities (Pythia+Hijing)
    oo_split_file = "projected/OOMC/full_truthGuard5_20261128/complete/OO_MC_split_truthGuard5/projections/A/n1_processed.root"
    centralities = [
        ("oneDimensionalJetPtUnfoldingResponse_C3", "OO Pythia+Hijing: 50-90%", "OO_cent_50_90", 0.97, 1.03),
        ("oneDimensionalJetPtUnfoldingResponse_C2", "OO Pythia+Hijing: 30-50%", "OO_cent_30_50", 0.97, 1.03),
        ("oneDimensionalJetPtUnfoldingResponse_C1", "OO Pythia+Hijing: 0-30%",  "OO_cent_0_30",  0.97, 1.03),
    ]
    for hname, title, prefix, rmin, rmax in centralities:
        print(f"Generating Figure 68 ({title})...")
        run_1d_unfolding_study(oo_split_file, "oneDimensionalJetPtUnfoldingResponse", hname, title, prefix, ratio_min=rmin, ratio_max=rmax)

if __name__ == "__main__":
    main()
