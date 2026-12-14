#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TObjString.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>
#include <iostream>
#include <vector>

void plotOOBackgroundSummaryGrid(
    int weightExponent = 1,
    TString archiveDir = "figures/closure/archive",
    TString outDir = "figures/closure") {

  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gSystem->mkdir(outDir, true);

  const std::vector<TString> centTags = {"C0-30", "C30-50", "C50-90"};
  const std::vector<TString> centLabels = {"0-30%", "30-50%", "50-90%"};
  const std::vector<TString> jetTags = {"J40-80", "J80-120", "J120-160"};
  const std::vector<TString> jetLabels = {"40 < jet p_{T} < 80 GeV", "80 < jet p_{T} < 120 GeV", "120 < jet p_{T} < 160 GeV"};

  TCanvas* canvas = new TCanvas(Form("c_bg_summary_n%d", weightExponent), "", 1800, 1750);
  canvas->Divide(3, 3, 0.004, 0.004);

  const double drMin = 0.008;
  const double drMax = 0.39;
  const Color_t colors[3] = {kBlack, kRed, kBlue};
  const Style_t markers[3] = {kFullCircle, kOpenSquare, kOpenCross};

  for (size_t ic = 0; ic < centTags.size(); ++ic) {
    for (size_t ij = 0; ij < jetTags.size(); ++ij) {
      const int cellIdx = static_cast<int>(ic) * 3 + static_cast<int>(ij) + 1;
      TPad* cell = (TPad*)canvas->cd(cellIdx);
      cell->Clear();

      TPad* padUp = new TPad(Form("up_%zu_%zu", ic, ij), "", 0.0, 0.34, 1.0, 1.0);
      padUp->SetLogx();
      padUp->SetLogy();
      padUp->SetLeftMargin(0.16);
      padUp->SetRightMargin(0.04);
      padUp->SetTopMargin(0.06);
      padUp->SetBottomMargin(0.02);
      padUp->Draw();

      TPad* padDn = new TPad(Form("dn_%zu_%zu", ic, ij), "", 0.0, 0.0, 1.0, 0.34);
      padDn->SetLogx();
      padDn->SetLeftMargin(0.16);
      padDn->SetRightMargin(0.04);
      padDn->SetTopMargin(0.02);
      padDn->SetBottomMargin(0.28);
      padDn->Draw();

      const TString inPath = Form("%s/%s_%s_T2.0_n%d_background_legacyC1_unitArea_uncorrelated.root",
                                  archiveDir.Data(), centTags[ic].Data(), jetTags[ij].Data(), weightExponent);
      TFile* f = TFile::Open(inPath, "READ");
      if (!f || f->IsZombie()) {
        std::cerr << "Missing: " << inPath << std::endl;
        continue;
      }

      TH1D* h[3] = {
        (TH1D*)f->Get("curve0"),
        (TH1D*)f->Get("curve1"),
        (TH1D*)f->Get("curve2")
      };
      TH1D* r[3] = {
        (TH1D*)f->Get("ratio0"),
        (TH1D*)f->Get("ratio1"),
        (TH1D*)f->Get("ratio2")
      };
      if (!h[0] || !h[1] || !h[2] || !r[1] || !r[2]) {
        std::cerr << "Missing histograms in: " << inPath << std::endl;
        f->Close();
        continue;
      }

      padUp->cd();
      double yMax = std::max({h[0]->GetMaximum(), h[1]->GetMaximum(), h[2]->GetMaximum()}) * 4.0;
      double yMin = 5e-2;
      for (int k = 0; k < 3; ++k) {
        h[k] = (TH1D*)h[k]->Clone(Form("h_%zu_%zu_%d", ic, ij, k));
        h[k]->SetDirectory(0);
        h[k]->SetMarkerStyle(markers[k]);
        h[k]->SetMarkerColor(colors[k]);
        h[k]->SetLineColor(colors[k]);
        h[k]->SetMarkerSize(0.85);
      }
      h[0]->SetTitle("");
      h[0]->GetXaxis()->SetRangeUser(drMin, drMax);
      h[0]->GetXaxis()->SetLabelSize(0);
      h[0]->GetYaxis()->SetRangeUser(yMin, yMax);
      h[0]->GetYaxis()->SetTitle("EEC");
      h[0]->GetYaxis()->CenterTitle(true);
      h[0]->GetYaxis()->SetTitleFont(42);
      h[0]->GetYaxis()->SetLabelFont(42);
      h[0]->GetYaxis()->SetTitleSize(0.065);
      h[0]->GetYaxis()->SetLabelSize(0.052);
      h[0]->GetYaxis()->SetTitleOffset(1.1);
      h[0]->Draw("P E1");
      h[1]->Draw("P E1 SAME");
      h[2]->Draw("P E1 SAME");

      TLegend* leg = new TLegend(0.19, 0.44, 0.72, 0.89);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->SetTextFont(62);
      leg->SetTextSize(0.044);
      leg->AddEntry((TObject*)0, Form("Pythia+Hijing OO 5.36 TeV, n=%d", weightExponent), "");
      leg->AddEntry((TObject*)0, Form("Cent: %s, p_{T}^{ch} > 2.0 GeV", centLabels[ic].Data()), "");
      leg->AddEntry((TObject*)0, jetLabels[ij].Data(), "");
      leg->AddEntry(h[0], "True background", "p");
      leg->AddEntry(h[1], "Mixed cone estimate", "p");
      leg->AddEntry(h[2], "Perpendicular cone estimate", "p");
      leg->Draw();

      padDn->cd();
      for (int k = 1; k < 3; ++k) {
        r[k] = (TH1D*)r[k]->Clone(Form("r_%zu_%zu_%d", ic, ij, k));
        r[k]->SetDirectory(0);
        r[k]->SetMarkerStyle(markers[k]);
        r[k]->SetMarkerColor(colors[k]);
        r[k]->SetLineColor(colors[k]);
        r[k]->SetMarkerSize(0.85);
      }
      r[1]->SetTitle("");
      r[1]->GetXaxis()->SetRangeUser(drMin, drMax);
      r[1]->GetYaxis()->SetRangeUser(0.75, 1.25);
      r[1]->GetXaxis()->SetTitle("#Deltar");
      r[1]->GetYaxis()->SetTitle("estimated / true");
      r[1]->GetXaxis()->CenterTitle(true);
      r[1]->GetYaxis()->CenterTitle(true);
      r[1]->GetXaxis()->SetTitleFont(42);
      r[1]->GetXaxis()->SetLabelFont(42);
      r[1]->GetYaxis()->SetTitleFont(42);
      r[1]->GetYaxis()->SetLabelFont(42);
      r[1]->GetXaxis()->SetTitleSize(0.12);
      r[1]->GetYaxis()->SetTitleSize(0.10);
      r[1]->GetXaxis()->SetLabelSize(0.10);
      r[1]->GetYaxis()->SetLabelSize(0.09);
      r[1]->GetXaxis()->SetTitleOffset(1.05);
      r[1]->GetYaxis()->SetTitleOffset(0.65);
      r[1]->GetYaxis()->SetNdivisions(505);
      r[1]->Draw("P E1");
      r[2]->Draw("P E1 SAME");

      TLine* line1 = new TLine(drMin, 1.0, drMax, 1.0);
      line1->SetLineStyle(2);
      line1->SetLineColor(kBlack);
      line1->Draw();

      f->Close();
    }
  }

  const TString outBase = Form("%s/OO_background_closure_summary_T2.0_n%d", outDir.Data(), weightExponent);
  canvas->SaveAs(outBase + ".pdf");
  canvas->SaveAs(outBase + ".png");
  std::cout << "Saved: " << outBase << ".pdf and .png" << std::endl;
  delete canvas;
}
