#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>
#include <algorithm>
#include <iostream>
#include <vector>

void drawThreeJetPanels(
    TFile* f,
    const std::vector<TString>& dirNames,
    const TString& sysTitle,
    const TString& centLabel,
    const TString& outBase) {

  TCanvas* canvas = new TCanvas(Form("c_%s", outBase.Data()), "", 1800, 720);
  canvas->Divide(3, 1, 0.004, 0.004);

  const double drMin = 0.008;
  const double drMax = 0.39;

  for (size_t ij = 0; ij < 3; ++ij) {
    const std::vector<TString> jetLabels = {
      "40 < jet p_{T} < 80 GeV",
      "80 < jet p_{T} < 120 GeV",
      "120 < jet p_{T} < 160 GeV"
    };

    TPad* cell = (TPad*)canvas->cd(static_cast<int>(ij) + 1);
    cell->Clear();

    TPad* padUp = new TPad(Form("up_%zu", ij), "", 0.0, 0.35, 1.0, 1.0);
    padUp->SetLogx();
    padUp->SetLogy();
    padUp->SetLeftMargin(0.17);
    padUp->SetRightMargin(0.04);
    padUp->SetTopMargin(0.06);
    padUp->SetBottomMargin(0.02);
    padUp->SetTicks(1, 1);
    padUp->Draw();

    TPad* padDn = new TPad(Form("dn_%zu", ij), "", 0.0, 0.0, 1.0, 0.35);
    padDn->SetLogx();
    padDn->SetLeftMargin(0.17);
    padDn->SetRightMargin(0.04);
    padDn->SetTopMargin(0.02);
    padDn->SetBottomMargin(0.24);
    padDn->SetTicks(1, 1);
    padDn->Draw();

    TDirectory* d = f->GetDirectory(dirNames[ij]);
    if (!d) {
      std::cerr << "Missing directory: " << dirNames[ij] << std::endl;
      continue;
    }

    TH1D* hGen  = dynamic_cast<TH1D*>(d->Get("gen"));
    TH1D* hSing = dynamic_cast<TH1D*>(d->Get("single"));
    TH1D* hPair = dynamic_cast<TH1D*>(d->Get("pair"));
    TGraphErrors* rSing = dynamic_cast<TGraphErrors*>(d->Get("single_over_gen"));
    TGraphErrors* rPair = dynamic_cast<TGraphErrors*>(d->Get("pair_over_gen"));
    if (!hGen || !hSing || !hPair || !rSing || !rPair) {
      std::cerr << "Missing histograms/graphs in: " << dirNames[ij] << std::endl;
      continue;
    }

    hGen  = (TH1D*)hGen->Clone(Form("gen_%s_%zu", outBase.Data(), ij));
    hSing = (TH1D*)hSing->Clone(Form("sing_%s_%zu", outBase.Data(), ij));
    hPair = (TH1D*)hPair->Clone(Form("pair_%s_%zu", outBase.Data(), ij));
    rSing = (TGraphErrors*)rSing->Clone(Form("rsing_%s_%zu", outBase.Data(), ij));
    rPair = (TGraphErrors*)rPair->Clone(Form("rpair_%s_%zu", outBase.Data(), ij));
    for (TH1D* h : {hGen, hSing, hPair}) h->SetDirectory(0);

    // Distinct colors & markers for each histogram
    hGen->SetMarkerStyle(kFullSquare);
    hGen->SetMarkerColor(kBlack);
    hGen->SetLineColor(kBlack);
    hGen->SetMarkerSize(0.85);

    hSing->SetMarkerStyle(kFullCircle);
    hSing->SetMarkerColor(kRed + 1);
    hSing->SetLineColor(kRed + 1);
    hSing->SetMarkerSize(0.85);

    hPair->SetMarkerStyle(kFullTriangleUp);
    hPair->SetMarkerColor(kBlue + 1);
    hPair->SetLineColor(kBlue + 1);
    hPair->SetMarkerSize(0.95);

    rSing->SetMarkerStyle(kFullCircle);
    rSing->SetMarkerColor(kRed + 1);
    rSing->SetLineColor(kRed + 1);
    rSing->SetMarkerSize(0.85);

    rPair->SetMarkerStyle(kFullTriangleUp);
    rPair->SetMarkerColor(kBlue + 1);
    rPair->SetLineColor(kBlue + 1);
    rPair->SetMarkerSize(0.95);

    padUp->cd();
    const int bLo = hGen->GetXaxis()->FindBin(drMin + 1e-6);
    const int bHi = hGen->GetXaxis()->FindBin(drMax - 1e-6);
    const double genNorm = hGen->Integral(bLo, bHi, "width");
    if (genNorm > 0) {
      hGen->Scale(1.0 / genNorm);
      hSing->Scale(1.0 / genNorm);
      hPair->Scale(1.0 / genNorm);
    }
    double yMax = std::max({hGen->GetMaximum(), hSing->GetMaximum(), hPair->GetMaximum()}) * 2.5;
    double yMin = std::min({hGen->GetBinContent(bLo), hGen->GetBinContent(bHi)}) * 0.45;
    if (yMin <= 0) yMin = 1e-3;

    hGen->SetTitle("");
    hGen->GetXaxis()->SetRangeUser(drMin, drMax);
    hGen->GetXaxis()->SetLabelSize(0);
    hGen->GetYaxis()->SetRangeUser(yMin, yMax);
    hGen->GetYaxis()->SetTitle("EEC");
    hGen->GetYaxis()->CenterTitle(true);
    hGen->GetYaxis()->SetTitleFont(42);
    hGen->GetYaxis()->SetLabelFont(42);
    hGen->GetYaxis()->SetTitleSize(0.068);
    hGen->GetYaxis()->SetLabelSize(0.055);
    hGen->GetYaxis()->SetTitleOffset(1.15);
    hGen->Draw("P E1");
    hSing->Draw("P E1 SAME");
    hPair->Draw("P E1 SAME");

    TLegend* leg = new TLegend(0.20, 0.14, 0.72, 0.52);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(62);
    leg->SetTextSize(0.042);
    leg->AddEntry((TObject*)0, sysTitle.Data(), "");
    if (!centLabel.IsNull()) leg->AddEntry((TObject*)0, centLabel.Data(), "");
    leg->AddEntry((TObject*)0, "2.0 < track p_{T}", "");
    leg->AddEntry((TObject*)0, jetLabels[ij].Data(), "");
    leg->AddEntry(hGen,  "Generated particles", "p");
    leg->AddEntry(hSing, "Tracks: nominal single", "p");
    leg->AddEntry(hPair, "Tracks: nominal single + pair", "p");
    leg->Draw();

    padDn->cd();
    TH1D* rFrame = (TH1D*)hGen->Clone(Form("rframe_%s_%zu", outBase.Data(), ij));
    rFrame->Reset();
    rFrame->SetDirectory(0);
    rFrame->SetTitle("");
    rFrame->GetXaxis()->SetRangeUser(drMin, drMax);
    rFrame->GetYaxis()->SetRangeUser(0.6, 1.3);
    rFrame->GetXaxis()->SetTitle("#Deltar");
    rFrame->GetYaxis()->SetTitle("Reco / Gen");
    rFrame->GetXaxis()->CenterTitle(true);
    rFrame->GetYaxis()->CenterTitle(true);
    rFrame->GetXaxis()->SetTitleFont(42);
    rFrame->GetXaxis()->SetLabelFont(42);
    rFrame->GetYaxis()->SetTitleFont(42);
    rFrame->GetYaxis()->SetLabelFont(42);
    rFrame->GetXaxis()->SetTitleSize(0.11);
    rFrame->GetYaxis()->SetTitleSize(0.10);
    rFrame->GetXaxis()->SetLabelSize(0.095);
    rFrame->GetYaxis()->SetLabelSize(0.09);
    rFrame->GetXaxis()->SetTitleOffset(1.0);
    rFrame->GetYaxis()->SetTitleOffset(0.75);
    rFrame->GetYaxis()->SetNdivisions(505);
    rFrame->Draw("AXIS");
    rSing->Draw("P SAME");
    rPair->Draw("P SAME");
  }

  canvas->SaveAs(outBase + ".pdf");
  std::cout << "Saved: " << outBase << ".pdf" << std::endl;
  delete canvas;
}

void trackClosurePlotterRun3JussiStyle(
    int weightExponent = 1,
    TString baseDir = "figures/closure/tracking_pair_before_after_20261128_v1") {

  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);

  TFile* fOO = TFile::Open(Form("%s/OO_curves.root", baseDir.Data()), "READ");
  TFile* fPP = TFile::Open(Form("%s/pp_preliminary/pp_curves.root", baseDir.Data()), "READ");
  if (!fOO || fOO->IsZombie() || !fPP || fPP->IsZombie()) {
    std::cerr << "Error opening OO_curves.root or pp_curves.root!" << std::endl;
    return;
  }

  const std::vector<TString> ooCents = {"C0_30", "C30_50", "C50_90"};
  const std::vector<TString> ooLabels = {"Cent: 0-30%", "Cent: 30-50%", "Cent: 50-90%"};

  for (size_t ic = 0; ic < ooCents.size(); ++ic) {
    std::vector<TString> dirs = {
      Form("OO_R04_4_%d_%s", weightExponent, ooCents[ic].Data()),
      Form("OO_R04_5_%d_%s", weightExponent, ooCents[ic].Data()),
      Form("OO_R04_6_%d_%s", weightExponent, ooCents[ic].Data())
    };
    drawThreeJetPanels(fOO, dirs,
                       Form("Pythia+Hijing OO 5.36 TeV, n=%d", weightExponent),
                       ooLabels[ic],
                       Form("%s/JussiStyle_OO_%s_n%d", baseDir.Data(), ooCents[ic].Data(), weightExponent));
  }

  std::vector<TString> ppDirs = {
    Form("pp_R04_4_%d_inclusive", weightExponent),
    Form("pp_R04_5_%d_inclusive", weightExponent),
    Form("pp_R04_6_%d_inclusive", weightExponent)
  };
  drawThreeJetPanels(fPP, ppDirs,
                     Form("Pythia pp 5.36 TeV, n=%d", weightExponent),
                     "",
                     Form("%s/JussiStyle_pp_n%d", baseDir.Data(), weightExponent));

  fOO->Close();
  fPP->Close();
}
