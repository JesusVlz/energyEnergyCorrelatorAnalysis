#include <TFile.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLatex.h>
#include <TStyle.h>
#include <iostream>

void drawSingleResponseMatrix(TH2D* hRaw, const char* title, const char* outPrefix) {
  TCanvas* c = new TCanvas(Form("c_%s", outPrefix), title, 850, 750);
  gPad->SetLeftMargin(0.14);
  gPad->SetRightMargin(0.18);
  gPad->SetTopMargin(0.08);
  gPad->SetBottomMargin(0.13);
  gPad->SetLogz(true);

  TH2D* h = (TH2D*)hRaw->Clone(Form("h_%s", outPrefix));
  h->SetTitle("");
  h->GetXaxis()->SetTitle("Reco (#Delta r #otimes jet p_{T})");
  h->GetYaxis()->SetTitle("Gen (#Delta r #otimes jet p_{T})");
  h->GetXaxis()->SetTitleSize(0.045);
  h->GetYaxis()->SetTitleSize(0.045);
  h->GetXaxis()->SetLabelSize(0.04);
  h->GetYaxis()->SetLabelSize(0.04);
  h->GetXaxis()->SetTitleOffset(1.15);
  h->GetYaxis()->SetTitleOffset(1.30);
  h->GetZaxis()->SetLabelSize(0.035);
  h->SetMinimum(1.0);
  h->SetMaximum(1e6);
  h->Draw("colz");

  TLatex t;
  t.SetNDC(true);
  t.SetTextFont(62);
  t.SetTextSize(0.036);
  t.DrawLatex(0.16, 0.93, title);

  c->SaveAs(Form("figures/unfolding/Figure72_2Dresponse_%s.pdf", outPrefix));
  c->SaveAs(Form("figures/unfolding/Figure72_2Dresponse_%s.png", outPrefix));
  std::cout << "Saved: figures/unfolding/Figure72_2Dresponse_" << outPrefix << ".pdf and .png" << std::endl;
}

void produceFigure72ResponseMatrix() {
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);

  // Files
  const char* ppFile = "projected/ppMC/partial/ppRef_MC_inclusive_truthGuard5/projections/A/n1_processed.root";
  const char* ooSplitFile = "projected/OOMC/partial/OO_MC_split_truthGuard5/projections/all/n1_processed.root";
  const char* ooIntFile = "projected/OOMC/complete/OO_MC_integrated_truthGuard5/projections/all/n1_processed.root";

  TFile* fPP = TFile::Open(ppFile);
  TFile* fOOSplit = TFile::Open(ooSplitFile);
  TFile* fOOInt = TFile::Open(ooIntFile);

  if (!fPP || !fOOSplit || !fOOInt) {
    std::cout << "Error opening input files for Figure 72" << std::endl;
    return;
  }

  TH2D* hPP = (TH2D*)fPP->Get("jetPtUnfoldingResponse/jetPtUnfoldingResponse_C0T3");
  TH2D* hOO_50_90 = (TH2D*)fOOSplit->Get("jetPtUnfoldingResponse/jetPtUnfoldingResponse_C3T3");
  TH2D* hOO_30_50 = (TH2D*)fOOSplit->Get("jetPtUnfoldingResponse/jetPtUnfoldingResponse_C2T3");
  TH2D* hOO_0_30 = (TH2D*)fOOSplit->Get("jetPtUnfoldingResponse/jetPtUnfoldingResponse_C1T3");
  TH2D* hOO_int = (TH2D*)fOOInt->Get("jetPtUnfoldingResponse/jetPtUnfoldingResponse_C0T3");

  // Draw individual plots
  drawSingleResponseMatrix(hPP, "Response for Pythia8, 2.0 < track p_{T}", "pp_pythia8");
  drawSingleResponseMatrix(hOO_50_90, "Response for OO Pythia+Hydjet: 50-90%, 2.0 < track p_{T}", "OO_50_90");
  drawSingleResponseMatrix(hOO_30_50, "Response for OO Pythia+Hydjet: 30-50%, 2.0 < track p_{T}", "OO_30_50");
  drawSingleResponseMatrix(hOO_0_30, "Response for OO Pythia+Hydjet: 0-30%, 2.0 < track p_{T}", "OO_0_30");
  drawSingleResponseMatrix(hOO_int, "Response for OO Integrated (0-100%), 2.0 < track p_{T}", "OO_integrated");

  // Combined 5-panel layout matching Figure 72 (3 top, 2 bottom)
  TCanvas* cAll = new TCanvas("cFigure72_all", "Figure 72 All Responses", 1800, 1100);
  cAll->Divide(3, 2, 0.01, 0.01);

  struct PanelInfo {
    TH2D* hist;
    const char* title;
    int pad;
  };
  PanelInfo panels[] = {
    {hPP, "Response for Pythia8, 2.0 < track p_{T}", 1},
    {hOO_50_90, "Response for OO: 50-90%, 2.0 < track p_{T}", 2},
    {hOO_30_50, "Response for OO: 30-50%, 2.0 < track p_{T}", 3},
    {hOO_0_30, "Response for OO: 0-30%, 2.0 < track p_{T}", 4},
    {hOO_int, "Response for OO: Integrated (0-100%), 2.0 < track p_{T}", 5}
  };

  TLatex t;
  t.SetNDC(true);
  t.SetTextFont(62);
  t.SetTextSize(0.045);

  for (const auto& p : panels) {
    cAll->cd(p.pad);
    gPad->SetLeftMargin(0.14);
    gPad->SetRightMargin(0.17);
    gPad->SetTopMargin(0.10);
    gPad->SetBottomMargin(0.13);
    gPad->SetLogz(true);

    TH2D* h = (TH2D*)p.hist->Clone(Form("h_comb_%d", p.pad));
    h->SetTitle("");
    h->GetXaxis()->SetTitle("Reco (#Delta r #otimes jet p_{T})");
    h->GetYaxis()->SetTitle("Gen (#Delta r #otimes jet p_{T})");
    h->GetXaxis()->SetTitleSize(0.045);
    h->GetYaxis()->SetTitleSize(0.045);
    h->GetXaxis()->SetLabelSize(0.04);
    h->GetYaxis()->SetLabelSize(0.04);
    h->GetXaxis()->SetTitleOffset(1.15);
    h->GetYaxis()->SetTitleOffset(1.30);
    h->GetZaxis()->SetLabelSize(0.035);
    h->SetMinimum(1.0);
    h->SetMaximum(1e6);
    h->Draw("colz");
    t.DrawLatex(0.16, 0.92, p.title);
  }

  cAll->SaveAs("figures/unfolding/Figure72_2Dresponse_combined.pdf");
  cAll->SaveAs("figures/unfolding/Figure72_2Dresponse_combined.png");
  std::cout << "Saved: figures/unfolding/Figure72_2Dresponse_combined.pdf and .png" << std::endl;
}
