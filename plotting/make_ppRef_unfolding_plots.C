#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TParameter.h>
#include <stdexcept>
#include <RooUnfoldResponse.h>
#include <RooUnfoldBayes.h>
#include <iostream>
#include <vector>
#include <cmath>

void make_ppRef_unfolding_plots() {
  const char* requestedOutput = gSystem->Getenv("PPREF_PLOT_OUTPUT_DIR");
  const TString outputDir = requestedOutput ? requestedOutput : "plots_ppRef_HardProbes0";
  gSystem->mkdir(outputDir, true);
  const char* numericDir = gSystem->Getenv("PPREF_PLOT_NUMERIC_DIR");
  if (numericDir) gSystem->mkdir(numericDir, true);
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
  gStyle->SetTextFont(42);

  TFile* fData = TFile::Open("ppRef_HardProbes0_projected.root", "READ");
  TFile* fResp = TFile::Open("ppRef_MC_response_projected.root", "READ");

  TH1D* hMCMeas = (TH1D*)fResp->Get("jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_C0T3");
  TH1D* hMCTruth = (TH1D*)fResp->Get("jetPtUnfoldingTruth/jetPtUnfoldingTruth_C0T3");
  TH2D* hMCResp = (TH2D*)fResp->Get("jetPtUnfoldingResponse/jetPtUnfoldingResponse_C0T3");

  // 224 bins = 32 DeltaR bins x 7 jet pT bins (40-80, 80-120, 120-160, 160-200, 200-300, 300-500, 500-5020)
  // In DATA, those 7 jet pT bins correspond to J4..J10.
  const int nDeltaR = 32;
  const int nJetPt = 7;
  TH1D* hDataMeas224 = (TH1D*)hMCMeas->Clone("hDataMeas224");
  hDataMeas224->Reset();

  TH1D* hDataTemplate = (TH1D*)fData->Get("energyEnergyCorrelatorProcessed/energyEnergyCorrelatorSignal_C0T3J4");
  for (int j = 0; j < nJetPt; ++j) {
    TH1D* hJ = (TH1D*)fData->Get(Form("energyEnergyCorrelatorProcessed/energyEnergyCorrelatorSignal_C0T3J%d", j + 4));
    for (int d = 1; d <= nDeltaR; ++d) {
      int flatBin = j * nDeltaR + d;
      hDataMeas224->SetBinContent(flatBin, hJ->GetBinContent(d));
      hDataMeas224->SetBinError(flatBin, hJ->GetBinError(d));
    }
  }

  RooUnfoldResponse response(hMCMeas, hMCTruth, hMCResp);
  RooUnfoldBayes bayes(&response, hDataMeas224, 4);
  TH1D* hUnfolded224 = (TH1D*)bayes.Hunfold(RooUnfolding::kErrors);

  const char* jLabels[4] = {"40 < p_{T}^{jet} < 80 GeV", "80 < p_{T}^{jet} < 120 GeV",
                            "120 < p_{T}^{jet} < 160 GeV", "160 < p_{T}^{jet} < 200 GeV"};
  const char* jTags[4] = {"40_80", "80_120", "120_160", "160_200"};

  for (int j = 0; j < 4; ++j) {
    TH1D* hNoUnf = (TH1D*)hDataTemplate->Clone(Form("hNoUnf_%d", j));
    TH1D* hUnf = (TH1D*)hDataTemplate->Clone(Form("hUnf_%d", j));
    hNoUnf->Reset();
    hUnf->Reset();
    for (int d = 1; d <= nDeltaR; ++d) {
      int flatBin = j * nDeltaR + d;
      hNoUnf->SetBinContent(d, hDataMeas224->GetBinContent(flatBin));
      hNoUnf->SetBinError(d, hDataMeas224->GetBinError(flatBin));
      hUnf->SetBinContent(d, hUnfolded224->GetBinContent(flatBin));
      hUnf->SetBinError(d, hUnfolded224->GetBinError(flatBin));
    }

    TH1D* hTotal = (TH1D*)fData->Get(Form("energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C0T3J%d", j + 4));
    if (!hTotal) throw std::runtime_error("Missing same-jet total for normalization");
    int bmin = hTotal->GetXaxis()->FindBin(0.0081);
    int bmax = hTotal->GetXaxis()->FindBin(0.3899);
    double normTotal = hTotal->Integral(bmin, bmax, "width");
    if (!std::isfinite(normTotal) || normTotal <= 0)
      throw std::runtime_error("Invalid same-jet total area");
    // Match the reference: one common nominal-total area, densities already stored.
    hNoUnf->Scale(1.0 / normTotal);
    hUnf->Scale(1.0 / normTotal);

    TCanvas* c = new TCanvas(Form("c_unf_%d", j), "", 760, 820);
    TPad* p_top = new TPad(Form("pt_%d", j), "", 0.0, 0.34, 1.0, 1.0);
    TPad* p_bot = new TPad(Form("pb_%d", j), "", 0.0, 0.0, 1.0, 0.34);
    p_top->SetTopMargin(0.08); p_top->SetBottomMargin(0.02);
    p_top->SetLeftMargin(0.16); p_top->SetRightMargin(0.05);
    p_top->SetLogx(); p_top->SetLogy();
    p_bot->SetTopMargin(0.025); p_bot->SetBottomMargin(0.28);
    p_bot->SetLeftMargin(0.16); p_bot->SetRightMargin(0.05);
    p_bot->SetLogx();
    p_top->Draw(); p_bot->Draw();

    p_top->cd();
    hNoUnf->SetLineColor(kBlack); hNoUnf->SetMarkerColor(kBlack);
    hNoUnf->SetMarkerStyle(20); hNoUnf->SetMarkerSize(1.05); hNoUnf->SetLineWidth(2);
    hUnf->SetLineColor(kBlue+1); hUnf->SetMarkerColor(kBlue+1);
    hUnf->SetMarkerStyle(21); hUnf->SetMarkerSize(1.0); hUnf->SetLineWidth(2);

    hNoUnf->GetXaxis()->SetRangeUser(0.008, 0.39);
    hNoUnf->GetXaxis()->SetLabelSize(0);
    hNoUnf->GetYaxis()->SetTitle("EEC / total area");
    hNoUnf->GetYaxis()->SetTitleSize(0.055);
    hNoUnf->GetYaxis()->SetLabelSize(0.048);
    hNoUnf->GetYaxis()->SetTitleOffset(1.30);
    double ymax = std::max(hNoUnf->GetMaximum(), hUnf->GetMaximum()) * 4.0;
    hNoUnf->SetMaximum(ymax);
    hNoUnf->SetMinimum(std::max(ymax * 1e-4, 1e-3));
    hNoUnf->Draw("PE");
    hUnf->Draw("PE SAME");

    TLegend* leg = new TLegend(0.20, 0.14, 0.62, 0.32);
    leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.042);
    leg->AddEntry(hNoUnf, "Not Unfolded (Mixed Sub.)", "lp");
    leg->AddEntry(hUnf, "Unfolded (Bayes, 4 iter.)", "lp");
    leg->Draw();

    TLatex info; info.SetNDC(); info.SetTextFont(42); info.SetTextSize(0.043);
    info.DrawLatex(0.20, 0.40, Form("%s, |#eta^{jet}| < 1.6", jLabels[j]));
    info.DrawLatex(0.20, 0.35, "p_{T}^{trk} > 2 GeV, n = 1");

    TLatex l1; l1.SetNDC(); l1.SetTextFont(62); l1.SetTextSize(0.055); l1.DrawLatex(0.16, 0.935, "CMS");
    TLatex l2; l2.SetNDC(); l2.SetTextFont(52); l2.SetTextSize(0.044); l2.DrawLatex(0.265, 0.935, "Preliminary");
    TLatex l3; l3.SetNDC(); l3.SetTextFont(42); l3.SetTextSize(0.042); l3.SetTextAlign(31); l3.DrawLatex(0.95, 0.935, "pp #sqrt{s} = 5.36 TeV");

    p_bot->cd();
    TH1D* hRat = (TH1D*)hUnf->Clone(Form("hRat_%d", j));
    for (int d = 1; d <= nDeltaR; ++d) {
      double u = hUnf->GetBinContent(d);
      double m = hNoUnf->GetBinContent(d);
      double eu = hUnf->GetBinError(d);
      double em = hNoUnf->GetBinError(d);
      if (m > 0) {
        hRat->SetBinContent(d, u / m);
        hRat->SetBinError(d, std::abs(eu - em) / m);
      } else {
        hRat->SetBinContent(d, 0);
        hRat->SetBinError(d, 0);
      }
    }
    hRat->SetLineColor(kBlue+1); hRat->SetMarkerColor(kBlue+1);
    hRat->SetMarkerStyle(21); hRat->SetMarkerSize(0.95); hRat->SetLineWidth(2);
    hRat->GetXaxis()->SetRangeUser(0.008, 0.39);
    hRat->GetXaxis()->SetTitle("#DeltaR");
    hRat->GetXaxis()->SetTitleSize(0.115);
    hRat->GetXaxis()->SetLabelSize(0.10);
    hRat->GetXaxis()->SetTitleOffset(1.05);
    hRat->GetYaxis()->SetTitle("Unf. / No Unf.");
    hRat->GetYaxis()->SetTitleSize(0.105);
    hRat->GetYaxis()->SetLabelSize(0.095);
    hRat->GetYaxis()->SetTitleOffset(0.68);
    hRat->GetYaxis()->SetNdivisions(505);
    double ratioLow = 1.0, ratioHigh = 1.0;
    for (int d = bmin; d <= bmax; ++d) {
      if (hNoUnf->GetBinContent(d) <= 0) continue;
      ratioLow = std::min(ratioLow, hRat->GetBinContent(d) - hRat->GetBinError(d));
      ratioHigh = std::max(ratioHigh, hRat->GetBinContent(d) + hRat->GetBinError(d));
    }
    double ratioPadding = std::max(0.1, 0.15 * (ratioHigh - ratioLow));
    hRat->SetMinimum(std::max(0.0, ratioLow - ratioPadding));
    hRat->SetMaximum(ratioHigh + ratioPadding);
    hRat->Draw("PE");

    TLine* line = new TLine(0.008, 1.0, 0.39, 1.0);
    line->SetLineStyle(2); line->SetLineColor(kGray+2);
    line->Draw();

    c->SaveAs(Form("%s/04_eec_unfolded_vs_measured_jpt%s.pdf", outputDir.Data(), jTags[j]));
    c->SaveAs(Form("%s/04_eec_unfolded_vs_measured_jpt%s.png", outputDir.Data(), jTags[j]));
    if (numericDir) {
      TFile numeric(Form("%s/04_eec_unfolded_vs_measured_jpt%s.root", numericDir, jTags[j]), "RECREATE");
      c->Write("canvas");
      hTotal->Write("unscaled_same_jet_total");
      hNoUnf->Write("measured");
      hUnf->Write("unfolded");
      hRat->Write("ratio");
      TParameter<double>("normalization_total_area", normTotal).Write();
      numeric.Close();
    }
  }
  std::cout << "Unfolded plots generated successfully." << std::endl;
}
