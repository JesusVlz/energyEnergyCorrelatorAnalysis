#!/usr/bin/env python3
"""
Produce Figure 73: Matrix inversion unfolding vs truth.
Compares Generator level reference, Reconstructed, and Matrix Inversion unfolded result
for PYTHIA8 (ppRef) and OO MC in centrality bins: 50-90%, 30-50%, 0-30%, and integrated.
"""

import os
import sys
import numpy as np
import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)
ROOT.gSystem.Load("libRooUnfold")

def clean_histogram(h):
    if not h: return
    nx = h.GetNbinsX()
    h.SetBinContent(0, 0); h.SetBinError(0, 0)
    h.SetBinContent(nx + 1, 0); h.SetBinError(nx + 1, 0)

def clean_matrix(h):
    if not h: return
    nx, ny = h.GetNbinsX(), h.GetNbinsY()
    for ix in range(nx + 2):
        h.SetBinContent(ix, 0, 0); h.SetBinError(ix, 0, 0)
        h.SetBinContent(ix, ny + 1, 0); h.SetBinError(ix, ny + 1, 0)
    for iy in range(ny + 2):
        h.SetBinContent(0, iy, 0); h.SetBinError(0, iy, 0)
        h.SetBinContent(nx + 1, iy, 0); h.SetBinError(nx + 1, iy, 0)

def extract_jet_slice(h_flat, jbin, n_dr=32, norm_range=(4, 27)):
    """
    Extracts a 1D DeltaR histogram from flattened (DeltaR x jet pT) histogram.
    Returns bin centers, widths, contents, errors, normalized shape and errors.
    """
    widths = []
    centers = []
    raw_vals = []
    raw_errs = []
    
    for i in range(1, n_dr + 1):
        idx = jbin * n_dr + i
        w = h_flat.GetBinWidth(idx)
        c = h_flat.GetBinCenter(idx)
        val = h_flat.GetBinContent(idx)
        err = h_flat.GetBinError(idx)
        widths.append(w)
        centers.append(c)
        raw_vals.append(val)
        raw_errs.append(err)
        
    widths = np.array(widths, dtype=float)
    centers = np.array(centers, dtype=float)
    raw_vals = np.array(raw_vals, dtype=float)
    raw_errs = np.array(raw_errs, dtype=float)
    
    # Density dSigma / dDeltaR = raw / width
    density = np.divide(raw_vals, widths, out=np.zeros_like(raw_vals), where=widths > 0)
    density_err = np.divide(raw_errs, widths, out=np.zeros_like(raw_errs), where=widths > 0)
    
    # Normalize shape in norm_range
    i_lo, i_hi = norm_range
    norm_integral = np.sum(density[i_lo:i_hi] * widths[i_lo:i_hi])
    if norm_integral > 0:
        shape = density / norm_integral
        shape_err = density_err / norm_integral
    else:
        shape = density
        shape_err = density_err
        
    return {
        "centers": centers,
        "widths": widths,
        "density": density,
        "density_err": density_err,
        "shape": shape,
        "shape_err": shape_err
    }

def run():
    out_dir = "figures/unfolding"
    os.makedirs(out_dir, exist_ok=True)
    
    systems = [
        {
            "id": "pp_pythia8",
            "title": "Pythia8",
            "file": "projected/ppMC/partial/ppRef_MC_inclusive_truthGuard5/projections/A/n1_processed.root",
            "tag": "C0T3",
            "jbin": 6, # 120-160 GeV
            "jet_label": "120 < jet p_{T} < 160 GeV"
        },
        {
            "id": "OO_50_90",
            "title": "OO MC: 50-90%",
            "file": "projected/OOMC/partial/OO_MC_split_truthGuard5/projections/A/n1_processed.root",
            "tag": "C3T3",
            "jbin": 5, # 120-160 GeV
            "jet_label": "120 < jet p_{T} < 160 GeV"
        },
        {
            "id": "OO_30_50",
            "title": "OO MC: 30-50%",
            "file": "projected/OOMC/partial/OO_MC_split_truthGuard5/projections/A/n1_processed.root",
            "tag": "C2T3",
            "jbin": 5, # 120-160 GeV
            "jet_label": "120 < jet p_{T} < 160 GeV"
        },
        {
            "id": "OO_0_30",
            "title": "OO MC: 0-30%",
            "file": "projected/OOMC/partial/OO_MC_split_truthGuard5/projections/A/n1_processed.root",
            "tag": "C1T3",
            "jbin": 5, # 120-160 GeV
            "jet_label": "120 < jet p_{T} < 160 GeV"
        },
        {
            "id": "OO_integrated",
            "title": "OO MC: Integrated (0-100%)",
            "file": "projected/OOMC/complete/OO_MC_integrated_truthGuard5/projections/A/n1_processed.root",
            "tag": "C0T3",
            "jbin": 5, # 120-160 GeV
            "jet_label": "120 < jet p_{T} < 160 GeV"
        }
    ]
    
    results = {}
    
    for sys_info in systems:
        print(f"Processing Matrix Inversion for {sys_info['title']}...")
        f = ROOT.TFile.Open(sys_info["file"])
        meas = f.Get(f"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_{sys_info['tag']}")
        truth = f.Get(f"jetPtUnfoldingTruth/jetPtUnfoldingTruth_{sys_info['tag']}")
        resp = f.Get(f"jetPtUnfoldingResponse/jetPtUnfoldingResponse_{sys_info['tag']}")
        
        clean_histogram(meas)
        clean_histogram(truth)
        clean_matrix(resp)
        
        roo_resp = ROOT.RooUnfoldResponse(meas, truth, resp)
        inverter = ROOT.RooUnfoldInvert(roo_resp, meas)
        h_unfolded = inverter.Hunfold(ROOT.RooUnfolding.kErrors)
        
        jbin = sys_info["jbin"]
        meas_slice = extract_jet_slice(meas, jbin)
        truth_slice = extract_jet_slice(truth, jbin)
        unf_slice = extract_jet_slice(h_unfolded, jbin)
        
        results[sys_info["id"]] = {
            "info": sys_info,
            "meas": meas_slice,
            "truth": truth_slice,
            "unf": unf_slice
        }
        f.Close()
        
    # Now draw individual panels and combined panel
    # Individual plots
    for s_id, data in results.items():
        info = data["info"]
        meas = data["meas"]
        truth = data["truth"]
        unf = data["unf"]
        
        c = ROOT.TCanvas(f"c_inv_{s_id}", "", 800, 800)
        pad_top = ROOT.TPad("pad_top", "top", 0.0, 0.32, 1.0, 1.0)
        pad_bot = ROOT.TPad("pad_bot", "bot", 0.0, 0.0, 1.0, 0.32)
        pad_top.SetTopMargin(0.08)
        pad_top.SetBottomMargin(0.03)
        pad_top.SetLeftMargin(0.14)
        pad_top.SetRightMargin(0.05)
        pad_top.SetLogx(True)
        pad_top.SetLogy(True)
        
        pad_bot.SetTopMargin(0.03)
        pad_bot.SetBottomMargin(0.30)
        pad_bot.SetLeftMargin(0.14)
        pad_bot.SetRightMargin(0.05)
        pad_bot.SetLogx(True)
        pad_bot.SetGridy(True)
        
        pad_top.Draw()
        pad_bot.Draw()
        
        # TOP PAD
        pad_top.cd()
        dr_min, dr_max = 0.005, 0.45
        
        # Create graphs for top pad
        # Valid range: bins 4 to 27
        valid = (truth["centers"] >= dr_min) & (truth["centers"] <= dr_max) & (truth["shape"] > 0)
        x = truth["centers"][valid]
        ex = truth["widths"][valid] * 0.5
        
        g_truth = ROOT.TGraphErrors(len(x))
        g_meas = ROOT.TGraphErrors(len(x))
        g_unf = ROOT.TGraphErrors(len(x))
        
        for p, idx in enumerate(np.where(valid)[0]):
            g_truth.SetPoint(p, x[p], truth["shape"][idx])
            g_truth.SetPointError(p, ex[p], truth["shape_err"][idx])
            
            g_meas.SetPoint(p, x[p], meas["shape"][idx])
            g_meas.SetPointError(p, ex[p], meas["shape_err"][idx])
            
            g_unf.SetPoint(p, x[p], unf["shape"][idx])
            g_unf.SetPointError(p, ex[p], unf["shape_err"][idx])
            
        frame_top = pad_top.DrawFrame(dr_min, 1e-3, dr_max, 50.0)
        frame_top.GetYaxis().SetTitle("EEC (normalized shape)")
        frame_top.GetYaxis().SetTitleSize(0.055)
        frame_top.GetYaxis().SetLabelSize(0.045)
        frame_top.GetXaxis().SetLabelOffset(999) # hide x labels on top
        
        g_truth.SetLineColor(ROOT.kBlack)
        g_truth.SetLineWidth(2)
        g_truth.Draw("L SAME")
        
        g_meas.SetLineColor(ROOT.kRed)
        g_meas.SetMarkerColor(ROOT.kRed)
        g_meas.SetMarkerStyle(24)
        g_meas.SetMarkerSize(0.9)
        g_meas.SetLineWidth(1)
        g_meas.Draw("P SAME")
        
        g_unf.SetLineColor(ROOT.kBlue)
        g_unf.SetMarkerColor(ROOT.kBlue)
        g_unf.SetMarkerStyle(20)
        g_unf.SetMarkerSize(1.0)
        g_unf.SetLineWidth(2)
        g_unf.Draw("P SAME")
        
        # Legend
        leg = ROOT.TLegend(0.18, 0.15, 0.65, 0.40)
        leg.SetBorderSize(0)
        leg.SetFillStyle(0)
        leg.SetTextFont(42)
        leg.SetTextSize(0.038)
        leg.AddEntry(g_truth, "Generator level reference", "l")
        leg.AddEntry(g_meas, "Reconstructed jets + gen particles", "p")
        leg.AddEntry(g_unf, "Unfolded result (matrix inversion)", "p")
        leg.Draw()
        
        # Labels
        lat = ROOT.TLatex()
        lat.SetNDC()
        lat.SetTextFont(42)
        lat.SetTextSize(0.042)
        lat.DrawLatex(0.18, 0.85, f"#bf{{{info['title']}}}")
        lat.DrawLatex(0.18, 0.79, f"{info['jet_label']}")
        lat.DrawLatex(0.18, 0.73, "2.0 < track p_{T} < 300 GeV")
        
        lat_cms = ROOT.TLatex()
        lat_cms.SetNDC()
        lat_cms.SetTextFont(62)
        lat_cms.SetTextSize(0.048)
        lat_cms.DrawLatex(0.14, 0.93, "CMS #scale[0.8]{#it{Simulation Preliminary}}")
        lat_cms.SetTextFont(42)
        lat_cms.SetTextSize(0.042)
        lat_cms.DrawLatex(0.68, 0.93, "#sqrt{s_{NN}} = 5.36 TeV")
        
        # BOTTOM PAD (RATIO)
        pad_bot.cd()
        frame_bot = pad_bot.DrawFrame(dr_min, 0.75, dr_max, 1.25)
        frame_bot.GetXaxis().SetTitle("#Delta r")
        frame_bot.GetYaxis().SetTitle("Ratio to truth")
        frame_bot.GetXaxis().SetTitleSize(0.11)
        frame_bot.GetXaxis().SetLabelSize(0.09)
        frame_bot.GetYaxis().SetTitleSize(0.10)
        frame_bot.GetYaxis().SetLabelSize(0.08)
        frame_bot.GetYaxis().SetTitleOffset(0.65)
        frame_bot.GetXaxis().SetTitleOffset(1.1)
        
        g_r_meas = ROOT.TGraphErrors(len(x))
        g_r_unf = ROOT.TGraphErrors(len(x))
        
        for p, idx in enumerate(np.where(valid)[0]):
            t_val = truth["shape"][idx]
            if t_val > 0:
                # Ratio meas / truth
                r_m = meas["shape"][idx] / t_val
                r_m_e = meas["shape_err"][idx] / t_val
                g_r_meas.SetPoint(p, x[p], r_m)
                g_r_meas.SetPointError(p, ex[p], r_m_e)
                
                # Ratio unf / truth
                r_u = unf["shape"][idx] / t_val
                r_u_e = unf["shape_err"][idx] / t_val
                g_r_unf.SetPoint(p, x[p], r_u)
                g_r_unf.SetPointError(p, ex[p], r_u_e)
                
        line1 = ROOT.TLine(dr_min, 1.0, dr_max, 1.0)
        line1.SetLineStyle(2)
        line1.SetLineWidth(2)
        line1.Draw()
        
        line_up = ROOT.TLine(dr_min, 1.1, dr_max, 1.1)
        line_up.SetLineStyle(3)
        line_up.Draw()
        
        line_dn = ROOT.TLine(dr_min, 0.9, dr_max, 0.9)
        line_dn.SetLineStyle(3)
        line_dn.Draw()
        
        g_r_meas.SetLineColor(ROOT.kRed)
        g_r_meas.SetMarkerColor(ROOT.kRed)
        g_r_meas.SetMarkerStyle(24)
        g_r_meas.SetMarkerSize(0.9)
        g_r_meas.Draw("P SAME")
        
        g_r_unf.SetLineColor(ROOT.kBlue)
        g_r_unf.SetMarkerColor(ROOT.kBlue)
        g_r_unf.SetMarkerStyle(20)
        g_r_unf.SetMarkerSize(1.0)
        g_r_unf.Draw("P SAME")
        
        pdf_path = f"{out_dir}/Figure73_matrixInversion_{s_id}.pdf"
        png_path = f"{out_dir}/Figure73_matrixInversion_{s_id}.png"
        c.Print(pdf_path)
        c.Print(png_path)
        print(f"Saved: {pdf_path} and .png")

    # COMBINED 5-PANEL CANVAS (Figure 73)
    c_comb = ROOT.TCanvas("c_inv_comb", "", 1800, 1100)
    c_comb.Divide(3, 2, 0.005, 0.005)
    
    # Mapping to pads: 1: pp, 2: OO 50-90%, 3: OO 30-50%, 4: OO 0-30%, 5: OO integrated
    panel_order = ["pp_pythia8", "OO_50_90", "OO_30_50", "OO_0_30", "OO_integrated"]
    
    pads_storage = []
    graphs_storage = []
    
    for ipad, s_id in enumerate(panel_order):
        pad_parent = c_comb.cd(ipad + 1)
        pad_parent.SetFillStyle(0)
        data = results[s_id]
        info = data["info"]
        meas = data["meas"]
        truth = data["truth"]
        unf = data["unf"]
        
        # Subdivide pad into top (68%) and bottom (32%)
        pad_t = ROOT.TPad(f"pad_t_{ipad}", "", 0.0, 0.30, 1.0, 1.0)
        pad_b = ROOT.TPad(f"pad_b_{ipad}", "", 0.0, 0.0, 1.0, 0.30)
        pad_t.SetTopMargin(0.10)
        pad_t.SetBottomMargin(0.02)
        pad_t.SetLeftMargin(0.16)
        pad_t.SetRightMargin(0.04)
        pad_t.SetLogx(True)
        pad_t.SetLogy(True)
        
        pad_b.SetTopMargin(0.02)
        pad_b.SetBottomMargin(0.32)
        pad_b.SetLeftMargin(0.16)
        pad_b.SetRightMargin(0.04)
        pad_b.SetLogx(True)
        pad_b.SetGridy(True)
        
        pad_t.Draw()
        pad_b.Draw()
        pads_storage.extend([pad_t, pad_b])
        
        # TOP PAD
        pad_t.cd()
        valid = (truth["centers"] >= 0.005) & (truth["centers"] <= 0.45) & (truth["shape"] > 0)
        x = truth["centers"][valid]
        ex = truth["widths"][valid] * 0.5
        
        gt = ROOT.TGraphErrors(len(x))
        gm = ROOT.TGraphErrors(len(x))
        gu = ROOT.TGraphErrors(len(x))
        
        for p, idx in enumerate(np.where(valid)[0]):
            gt.SetPoint(p, x[p], truth["shape"][idx])
            gt.SetPointError(p, ex[p], truth["shape_err"][idx])
            gm.SetPoint(p, x[p], meas["shape"][idx])
            gm.SetPointError(p, ex[p], meas["shape_err"][idx])
            gu.SetPoint(p, x[p], unf["shape"][idx])
            gu.SetPointError(p, ex[p], unf["shape_err"][idx])
            
        fr_t = pad_t.DrawFrame(0.005, 1e-3, 0.45, 50.0)
        fr_t.GetYaxis().SetTitle("EEC")
        fr_t.GetYaxis().SetTitleSize(0.065)
        fr_t.GetYaxis().SetLabelSize(0.055)
        fr_t.GetYaxis().SetTitleOffset(1.1)
        fr_t.GetXaxis().SetLabelOffset(999)
        
        gt.SetLineColor(ROOT.kBlack)
        gt.SetLineWidth(2)
        gt.Draw("L SAME")
        
        gm.SetLineColor(ROOT.kRed)
        gm.SetMarkerColor(ROOT.kRed)
        gm.SetMarkerStyle(24)
        gm.SetMarkerSize(0.8)
        gm.Draw("P SAME")
        
        gu.SetLineColor(ROOT.kBlue)
        gu.SetMarkerColor(ROOT.kBlue)
        gu.SetMarkerStyle(20)
        gu.SetMarkerSize(0.9)
        gu.Draw("P SAME")
        
        graphs_storage.extend([gt, gm, gu])
        
        # Legend (only in pad 0 or each pad)
        if ipad == 0:
            leg_c = ROOT.TLegend(0.20, 0.12, 0.85, 0.38)
            leg_c.SetBorderSize(0)
            leg_c.SetFillStyle(0)
            leg_c.SetTextFont(42)
            leg_c.SetTextSize(0.045)
            leg_c.AddEntry(gt, "Generator level reference", "l")
            leg_c.AddEntry(gm, "Reconstructed jets + gen particles", "p")
            leg_c.AddEntry(gu, "Unfolded result (matrix inversion)", "p")
            leg_c.Draw()
            graphs_storage.append(leg_c)
            
        lat_p = ROOT.TLatex()
        lat_p.SetNDC()
        lat_p.SetTextFont(42)
        lat_p.SetTextSize(0.052)
        lat_p.DrawLatex(0.20, 0.84, f"#bf{{{info['title']}}}")
        lat_p.DrawLatex(0.20, 0.77, f"{info['jet_label']}")
        lat_p.DrawLatex(0.20, 0.70, "2.0 < track p_{T} < 300 GeV")
        
        # BOTTOM PAD (RATIO)
        pad_b.cd()
        fr_b = pad_b.DrawFrame(0.005, 0.75, 0.45, 1.25)
        fr_b.GetXaxis().SetTitle("#Delta r")
        fr_b.GetYaxis().SetTitle("Ratio to truth")
        fr_b.GetXaxis().SetTitleSize(0.12)
        fr_b.GetXaxis().SetLabelSize(0.10)
        fr_b.GetYaxis().SetTitleSize(0.11)
        fr_b.GetYaxis().SetLabelSize(0.09)
        fr_b.GetYaxis().SetTitleOffset(0.65)
        fr_b.GetXaxis().SetTitleOffset(1.1)
        
        grm = ROOT.TGraphErrors(len(x))
        gru = ROOT.TGraphErrors(len(x))
        for p, idx in enumerate(np.where(valid)[0]):
            t_val = truth["shape"][idx]
            if t_val > 0:
                grm.SetPoint(p, x[p], meas["shape"][idx] / t_val)
                grm.SetPointError(p, ex[p], meas["shape_err"][idx] / t_val)
                gru.SetPoint(p, x[p], unf["shape"][idx] / t_val)
                gru.SetPointError(p, ex[p], unf["shape_err"][idx] / t_val)
                
        l1 = ROOT.TLine(0.005, 1.0, 0.45, 1.0)
        l1.SetLineStyle(2)
        l1.SetLineWidth(2)
        l1.Draw()
        
        l_up = ROOT.TLine(0.005, 1.1, 0.45, 1.1)
        l_up.SetLineStyle(3)
        l_up.Draw()
        
        l_dn = ROOT.TLine(0.005, 0.9, 0.45, 0.9)
        l_dn.SetLineStyle(3)
        l_dn.Draw()
        
        grm.SetLineColor(ROOT.kRed)
        grm.SetMarkerColor(ROOT.kRed)
        grm.SetMarkerStyle(24)
        grm.SetMarkerSize(0.8)
        grm.Draw("P SAME")
        
        gru.SetLineColor(ROOT.kBlue)
        gru.SetMarkerColor(ROOT.kBlue)
        gru.SetMarkerStyle(20)
        gru.SetMarkerSize(0.9)
        gru.Draw("P SAME")
        
        graphs_storage.extend([grm, gru, l1, l_up, l_dn])
        
    comb_pdf = f"{out_dir}/Figure73_matrixInversion_combined.pdf"
    comb_png = f"{out_dir}/Figure73_matrixInversion_combined.png"
    c_comb.Print(comb_pdf)
    c_comb.Print(comb_png)
    print(f"Saved combined Figure 73: {comb_pdf} and .png")

if __name__ == "__main__":
    run()
