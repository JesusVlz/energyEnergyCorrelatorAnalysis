#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <cmath>

struct PanelData {
  std::string id;
  std::string title;
  std::string shortLabel;
  TGraphErrors* graph;
};

void styleAxis(TH1D* h) {
  h->SetStats(false);
  h->SetTitle("");
  h->GetXaxis()->SetTitle("#DeltaR");
  h->GetYaxis()->SetTitle("Reco yield / Gen yield");
  h->GetXaxis()->CenterTitle(true);
  h->GetYaxis()->CenterTitle(true);
  h->GetXaxis()->SetTitleFont(42);
  h->GetYaxis()->SetTitleFont(42);
  h->GetXaxis()->SetLabelFont(42);
  h->GetYaxis()->SetLabelFont(42);
  h->GetXaxis()->SetTitleSize(0.052);
  h->GetYaxis()->SetTitleSize(0.052);
  h->GetXaxis()->SetLabelSize(0.044);
  h->GetYaxis()->SetLabelSize(0.044);
  h->GetXaxis()->SetTitleOffset(1.10);
  h->GetYaxis()->SetTitleOffset(1.25);
  h->GetXaxis()->SetRangeUser(0.004, 0.8);
  h->SetMinimum(0.4);
  h->SetMaximum(1.6);
}

void produceFigure54PairEfficiency() {
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gStyle->SetPaperSize(20, 20);

  gSystem->mkdir("figures/pairEfficiency", true);
  gSystem->mkdir("figures/pairEfficiency/panels", true);

  const std::string csvPath = "figures/pairEfficiency/tables/trackPairEfficiency_example_pt6to8_pt3to4.csv";
  std::ifstream infile(csvPath);
  if (!infile.is_open()) {
    std::cerr << "Could not open " << csvPath << std::endl;
    return;
  }

  std::string headerLine;
  if (!std::getline(infile, headerLine)) return;

  // Header: dr_bin,delta_r_low,delta_r_high,delta_r_center,delta_r_width,pp_ratio,pp_supported,OO_C50_90_ratio,OO_C50_90_supported,OO_C30_50_ratio,OO_C30_50_supported,OO_C0_30_ratio,OO_C0_30_supported,OO_C90_100_ratio,OO_C90_100_supported,OO_C0_100_ratio,OO_C0_100_supported
  std::vector<PanelData> panels = {
    {"pp",        "pp",                 "pp",                    new TGraphErrors()},
    {"OO_C50_90", "Centrality: 50-90%", "OO Cent: 50#minus90%",  new TGraphErrors()},
    {"OO_C30_50", "Centrality: 30-50%", "OO Cent: 30#minus50%",  new TGraphErrors()},
    {"OO_C0_30",  "Centrality: 0-30%",  "OO Cent: 0#minus30%",   new TGraphErrors()},
    {"OO_C90_100","Centrality: 90-100%","OO Cent: 90#minus100%", new TGraphErrors()},
    {"OO_C0_100", "Centrality: 0-100%", "OO Cent: 0#minus100%",  new TGraphErrors()}
  };

  for (auto& p : panels) {
    p.graph->SetName(Form("g_%s", p.id.c_str()));
    p.graph->SetLineColor(kBlue);
    p.graph->SetMarkerColor(kBlue);
    p.graph->SetMarkerStyle(20);
    p.graph->SetMarkerSize(0.85);
    p.graph->SetLineWidth(1);
  }

  std::string line;
  while (std::getline(infile, line)) {
    if (line.empty()) continue;
    std::stringstream ss(line);
    std::string token;
    std::vector<std::string> tokens;
    while (std::getline(ss, token, ',')) {
      tokens.push_back(token);
    }
    if (tokens.size() < 17) continue;

    double drCenter = std::stod(tokens[3]);
    double drWidth  = std::stod(tokens[4]);
    double dx = drWidth / 2.0;

    // Col indices for (ratio, supported):
    // pp: 5, 6
    // OO_C50_90: 7, 8
    // OO_C30_50: 9, 10
    // OO_C0_30: 11, 12
    // OO_C90_100: 13, 14
    // OO_C0_100: 15, 16
    int colIndices[6][2] = {
      {5, 6}, {7, 8}, {9, 10}, {11, 12}, {13, 14}, {15, 16}
    };

    for (int i = 0; i < 6; ++i) {
      std::string valStr = tokens[colIndices[i][0]];
      int supp = (tokens[colIndices[i][1]].empty()) ? 0 : std::stoi(tokens[colIndices[i][1]]);
      if (supp > 0 && !valStr.empty()) {
        double val = std::stod(valStr);
        if (std::isfinite(val) && val > 0 && drCenter > 0.001) {
          int ptIdx = panels[i].graph->GetN();
          panels[i].graph->SetPoint(ptIdx, drCenter, val);
          panels[i].graph->SetPointError(ptIdx, dx, 0.0);
        }
      }
    }
  }

  TLine unity(0.004, 1.0, 0.8, 1.0);
  unity.SetLineStyle(2);
  unity.SetLineColor(kBlack);
  unity.SetLineWidth(1);

  // 1. Produce Individual Panels
  for (size_t i = 0; i < panels.size(); ++i) {
    const auto& p = panels[i];
    TCanvas c(Form("c_indiv_%zu", i), p.title.c_str(), 700, 650);
    c.SetLeftMargin(0.15);
    c.SetRightMargin(0.05);
    c.SetTopMargin(0.06);
    c.SetBottomMargin(0.13);
    c.SetLogx(true);
    c.SetTicks(1, 1);

    TH1D frame(Form("frame_%zu", i), "", 100, 0.004, 0.8);
    styleAxis(&frame);
    frame.DrawCopy("AXIS");
    unity.DrawClone("SAME");
    p.graph->Draw("P SAME");

    TLatex tex;
    tex.SetNDC();
    tex.SetTextFont(62);
    tex.SetTextSize(0.038);
    const char* sysLabel = (p.id == "pp") ? "Pythia pp 5.36 TeV" : "Pythia+Hijing OO 5.36 TeV";
    tex.DrawLatex(0.20, 0.88, sysLabel);
    tex.SetTextSize(0.036);
    if (p.id != "pp") tex.DrawLatex(0.20, 0.82, p.title.c_str());
    const double ptY1 = (p.id != "pp") ? 0.76 : 0.82;
    const double ptY2 = (p.id != "pp") ? 0.70 : 0.76;
    tex.SetTextSize(0.034);
    tex.DrawLatex(0.20, ptY1, "6.0 < p_{T,t} < 8.0 GeV");
    tex.DrawLatex(0.20, ptY2, "3.0 < p_{T,a} < 4.0 GeV");

    TLegend leg(0.19, ptY2 - 0.08, 0.45, ptY2 - 0.02);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextFont(62);
    leg.SetTextSize(0.034);
    leg.AddEntry(p.graph, "Yield ratio", "lp");
    leg.DrawClone();

    std::string outBase = "figures/pairEfficiency/panels/Figure54_panel_" + p.id;
    c.SaveAs((outBase + ".pdf").c_str());
    c.SaveAs((outBase + ".png").c_str());
  }

  // 2. Combined 6-Panel Canvas matching AN Figure 54 layout (2 rows x 3 columns)
  TCanvas cCombo("cCombo", "Figure 54: Track Pair Efficiency Corrections (pp & OO 0-100%)", 1300, 800);
  cCombo.Draw();

  double padCoords[6][4] = {
    {0.02, 0.50, 0.34, 0.96}, // Top-left: pp
    {0.35, 0.50, 0.67, 0.96}, // Top-center: OO 50-90%
    {0.68, 0.50, 1.00, 0.96}, // Top-right: OO 30-50%
    {0.02, 0.04, 0.34, 0.50}, // Bottom-left: OO 0-30%
    {0.35, 0.04, 0.67, 0.50}, // Bottom-center: OO 90-100%
    {0.68, 0.04, 1.00, 0.50}  // Bottom-right: OO 0-100% (Integrated)
  };

  for (size_t i = 0; i < 6; ++i) {
    cCombo.cd();
    TPad* pad = new TPad(Form("pad_%zu", i), "", padCoords[i][0], padCoords[i][1], padCoords[i][2], padCoords[i][3]);
    pad->SetLeftMargin(0.17);
    pad->SetRightMargin(0.05);
    pad->SetTopMargin(0.07);
    pad->SetBottomMargin(0.15);
    pad->SetLogx(true);
    pad->SetTicks(1, 1);
    pad->Draw();
    pad->cd();

    TH1D frame(Form("frame_combo_%zu", i), "", 100, 0.004, 0.8);
    styleAxis(&frame);
    frame.GetXaxis()->SetTitleSize(0.055);
    frame.GetYaxis()->SetTitleSize(0.055);
    frame.GetXaxis()->SetLabelSize(0.048);
    frame.GetYaxis()->SetLabelSize(0.048);
    frame.GetXaxis()->SetTitleOffset(1.05);
    frame.GetYaxis()->SetTitleOffset(1.20);
    frame.DrawCopy("AXIS");
    unity.DrawClone("SAME");

    panels[i].graph->Draw("P SAME");

    TLatex tex;
    tex.SetNDC();
    tex.SetTextFont(62);
    tex.SetTextSize(0.044);
    const char* sysLabel = (panels[i].id == "pp") ? "Pythia pp 5.36 TeV" : "Pythia+Hijing OO 5.36 TeV";
    tex.DrawLatex(0.21, 0.87, sysLabel);
    if (panels[i].id != "pp") tex.DrawLatex(0.21, 0.80, panels[i].title.c_str());
    const double ptY1 = (panels[i].id != "pp") ? 0.73 : 0.80;
    const double ptY2 = (panels[i].id != "pp") ? 0.66 : 0.73;
    tex.SetTextSize(0.040);
    tex.DrawLatex(0.21, ptY1, "6.0 < p_{T,t} < 8.0 GeV");
    tex.DrawLatex(0.21, ptY2, "3.0 < p_{T,a} < 4.0 GeV");

    TLegend leg(0.20, ptY2 - 0.09, 0.55, ptY2 - 0.02);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.SetTextFont(62);
    leg.SetTextSize(0.040);
    leg.AddEntry(panels[i].graph, "Yield ratio", "lp");
    leg.DrawClone();
  }

  cCombo.cd();
  TLatex header;
  header.SetNDC();
  header.SetTextFont(62);
  header.SetTextSize(0.026);
  header.DrawLatex(0.05, 0.975, "Pythia pp 5.36 TeV / Pythia+Hijing OO 5.36 TeV");
  header.DrawLatex(0.55, 0.975, "Nominal track-pair efficiency correction");

  std::string comboBase = "figures/pairEfficiency/Figure54_trackPairEfficiency_Run3";
  cCombo.SaveAs((comboBase + ".pdf").c_str());
  cCombo.SaveAs((comboBase + ".png").c_str());

  // 3. Overlay Comparison Canvas: All 6 curves on one pad
  TCanvas cOverlay("cOverlay", "Track Pair Efficiency Overlay", 850, 750);
  cOverlay.SetLeftMargin(0.14);
  cOverlay.SetRightMargin(0.05);
  cOverlay.SetTopMargin(0.07);
  cOverlay.SetBottomMargin(0.12);
  cOverlay.SetLogx(true);
  cOverlay.SetTicks(1, 1);

  TH1D frameOverlay("frameOverlay", "", 100, 0.004, 0.8);
  styleAxis(&frameOverlay);
  frameOverlay.GetXaxis()->SetTitle("#DeltaR");
  frameOverlay.GetYaxis()->SetTitle("Reco yield / Gen yield");
  frameOverlay.DrawCopy("AXIS");
  unity.DrawClone("SAME");

  int overlayColors[] = {kBlack, kBlue+1, kRed+1, kGreen+2, kMagenta+2, kAzure+7};
  int overlayMarkers[] = {20, 21, 22, 33, 34, 29};

  TLegend legOverlay(0.48, 0.58, 0.92, 0.91);
  legOverlay.SetBorderSize(0);
  legOverlay.SetFillStyle(0);
  legOverlay.SetTextFont(42);
  legOverlay.SetTextSize(0.030);
  legOverlay.AddEntry((TObject*)nullptr, "6.0 < p_{T,t} < 8.0 GeV", "");
  legOverlay.AddEntry((TObject*)nullptr, "3.0 < p_{T,a} < 4.0 GeV", "");

  for (size_t i = 0; i < panels.size(); ++i) {
    auto* g = (TGraphErrors*)panels[i].graph->Clone(Form("g_overlay_%zu", i));
    g->SetLineColor(overlayColors[i]);
    g->SetMarkerColor(overlayColors[i]);
    g->SetMarkerStyle(overlayMarkers[i]);
    g->SetMarkerSize(0.95);
    g->Draw("P SAME");
    legOverlay.AddEntry(g, panels[i].shortLabel.c_str(), "lp");
  }
  legOverlay.DrawClone();

  TLatex texO;
  texO.SetNDC();
  texO.SetTextFont(62);
  texO.SetTextSize(0.033);
  texO.DrawLatex(0.14, 0.945, "Pythia pp 5.36 TeV & Pythia+Hijing OO 5.36 TeV");

  std::string overlayBase = "figures/pairEfficiency/Figure54_trackPairEfficiency_Overlay_Run3";
  cOverlay.SaveAs((overlayBase + ".pdf").c_str());
  cOverlay.SaveAs((overlayBase + ".png").c_str());

  std::cout << ">>> Successfully generated Figure 54 (6 panels) and panel plots in figures/pairEfficiency/" << std::endl;
}
