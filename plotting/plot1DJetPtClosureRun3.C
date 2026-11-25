#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TMath.h>
#include <iostream>
#include <vector>

#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"

R__LOAD_LIBRARY(libRooUnfold)

void removeOutOfRange2D(TH2D* h) {
  int nx = h->GetNbinsX();
  int ny = h->GetNbinsY();
  for (int ix = 0; ix <= nx + 1; ix++) {
    h->SetBinContent(ix, 0, 0);
    h->SetBinError(ix, 0, 0);
    h->SetBinContent(ix, ny + 1, 0);
    h->SetBinError(ix, ny + 1, 0);
  }
  for (int iy = 0; iy <= ny + 1; iy++) {
    h->SetBinContent(0, iy, 0);
    h->SetBinError(0, iy, 0);
    h->SetBinContent(nx + 1, iy, 0);
    h->SetBinError(nx + 1, iy, 0);
  }
}

TH1D* forwardFold(TH1D* unfoldedHistogram, TH2D* responseMatrix) {
  if (!unfoldedHistogram || !responseMatrix) return nullptr;
  int nBinsGen = responseMatrix->GetNbinsY();
  int nBinsReco = responseMatrix->GetNbinsX();
  TH1D* folded = (TH1D*)unfoldedHistogram->Clone(Form("%s_Folded", unfoldedHistogram->GetName()));
  folded->Reset();

  for (int iGen = 1; iGen <= nBinsGen; iGen++) {
    double recoSum = 0;
    for (int iReco = 1; iReco <= nBinsReco; iReco++) {
      recoSum += responseMatrix->GetBinContent(iReco, iGen);
    }
    if (recoSum == 0) continue;
    double truthContent = unfoldedHistogram->GetBinContent(iGen);
    double truthError = unfoldedHistogram->GetBinError(iGen);

    for (int iReco = 1; iReco <= nBinsReco; iReco++) {
      double matContent = responseMatrix->GetBinContent(iReco, iGen);
      double matError = responseMatrix->GetBinError(iReco, iGen);
      if (matContent == 0) continue;
      double recoFrac = matContent / recoSum;
      double relMatErr = (matContent > 0) ? (matError / matContent) : 0;
      double relTruthErr = (truthContent > 0) ? (truthError / truthContent) : 0;
      double valUpdate = recoFrac * truthContent;
      double errUpdate = TMath::Sqrt(relMatErr * relMatErr + relTruthErr * relTruthErr) * valUpdate;
      folded->SetBinContent(iReco, folded->GetBinContent(iReco) + valUpdate);
      double curErr = folded->GetBinError(iReco);
      folded->SetBinError(iReco, TMath::Sqrt(curErr * curErr + errUpdate * errUpdate));
    }
  }
  return folded;
}

void normHist(TH1D* h, double low = 120.1, double high = 499.9) {
  h->Scale(1.0, "width");
  int b1 = h->FindBin(low);
  int b2 = h->FindBin(high);
  double integral = h->Integral(b1, b2, "width");
  if (integral > 0) h->Scale(1.0 / integral);
}

void plotSingleStudy(const char* filePath, const char* dirName, const char* histName,
                     const char* sampleTitle, const char* outPrefix,
                     double rmin = 0.95, double rmax = 1.05) {
  TFile* f = TFile::Open(filePath);
  if (!f || f->IsZombie()) {
    std::cout << "Error opening " << filePath << std::endl;
    return;
  }
  TDirectory* d = (TDirectory*)f->Get(dirName);
  if (!d) {
    std::cout << "Directory " << dirName << " not found" << std::endl;
    return;
  }
  TH2D* respOrig = (TH2D*)d->Get(histName);
  if (!respOrig) {
    std::cout << "Hist " << histName << " not found" << std::endl;
    return;
  }
  TH2D* resp2D = (TH2D*)respOrig->Clone(Form("resp_%s", outPrefix));
  removeOutOfRange2D(resp2D);

  TH1D* hReco = resp2D->ProjectionX(Form("hReco_%s", outPrefix));
  TH1D* hTruth = resp2D->ProjectionY(Form("hTruth_%s", outPrefix));

  RooUnfoldResponse rooResp(hReco, hTruth, resp2D);

  int iters[] = {2, 4, 6, 8, 10};
  int nIter = 5;
  int colors[] = {kBlue, kGreen+2, kMagenta, kCyan+2, kOrange+1};

  std::vector<TH1D*> unfolded;
  std::vector<TH1D*> folded;

  for (int i = 0; i < nIter; i++) {
    RooUnfoldBayes bayes(&rooResp, hReco, iters[i]);
    TH1D* u = (TH1D*)bayes.Hunfold()->Clone(Form("unfolded_%s_iter%d", outPrefix, iters[i]));
    TH1D* fl = forwardFold(u, resp2D);
    unfolded.push_back(u);
    folded.push_back(fl);
  }

  // Normalization
  normHist(hReco);
  normHist(hTruth);
  for (int i = 0; i < nIter; i++) {
    normHist(unfolded[i]);
    normHist(folded[i]);
  }

  // Ratios
  TH1D* rRecoToTruth = (TH1D*)hReco->Clone(Form("rRecoTruth_%s", outPrefix));
  rRecoToTruth->Divide(hTruth);

  std::vector<TH1D*> uRatios;
  for (int i = 0; i < nIter; i++) {
    TH1D* r = (TH1D*)unfolded[i]->Clone(Form("rUTruth_%s_iter%d", outPrefix, iters[i]));
    r->Divide(hTruth);
    uRatios.push_back(r);
  }

  std::vector<TH1D*> fRatios;
  for (int i = 0; i < nIter; i++) {
    TH1D* r = (TH1D*)folded[i]->Clone(Form("rFReco_%s_iter%d", outPrefix, iters[i]));
    r->Divide(hReco);
    fRatios.push_back(r);
  }

  // Canvas
  TCanvas* c = new TCanvas(Form("c_%s", outPrefix), sampleTitle, 1900, 650);
  c->Divide(3, 1, 0.005, 0.005);

  // Panel 1: Response Matrix
  c->cd(1);
  gPad->SetLeftMargin(0.14);
  gPad->SetRightMargin(0.14);
  gPad->SetTopMargin(0.08);
  gPad->SetBottomMargin(0.13);
  gPad->SetLogz(true);

  TH2D* respPlot = (TH2D*)resp2D->Clone(Form("respPlot_%s", outPrefix));
  respPlot->GetXaxis()->SetRangeUser(50, 500);
  respPlot->GetYaxis()->SetRangeUser(50, 500);
  respPlot->GetXaxis()->SetTitle("Reco jet p_{T} [GeV]");
  respPlot->GetYaxis()->SetTitle("Gen jet p_{T} [GeV]");
  respPlot->GetXaxis()->SetTitleSize(0.045);
  respPlot->GetYaxis()->SetTitleSize(0.045);
  respPlot->GetXaxis()->SetTitleOffset(1.2);
  respPlot->GetYaxis()->SetTitleOffset(1.3);
  respPlot->SetTitle("");
  respPlot->Draw("colz");

  TLatex t1;
  t1.SetNDC(true);
  t1.SetTextFont(62);
  t1.SetTextSize(0.05);
  t1.DrawLatex(0.18, 0.85, sampleTitle);

  // Panel 2: Unfolded vs Truth
  c->cd(2);
  TPad* p2Top = new TPad(Form("p2Top_%s", outPrefix), "", 0, 0.30, 1, 1.0);
  TPad* p2Bot = new TPad(Form("p2Bot_%s", outPrefix), "", 0, 0.0, 1, 0.30);
  p2Top->SetLeftMargin(0.15); p2Top->SetRightMargin(0.04); p2Top->SetTopMargin(0.08); p2Top->SetBottomMargin(0.02); p2Top->SetLogy(true);
  p2Bot->SetLeftMargin(0.15); p2Bot->SetRightMargin(0.04); p2Bot->SetTopMargin(0.02); p2Bot->SetBottomMargin(0.32);
  p2Top->Draw(); p2Bot->Draw();

  p2Top->cd();
  TH1F* frame2 = new TH1F(Form("f2_%s", outPrefix), "", 100, 50, 500);
  frame2->SetMinimum(1e-5); frame2->SetMaximum(5e-1);
  frame2->GetYaxis()->SetTitle("dN/dp_{T}");
  frame2->GetYaxis()->SetTitleSize(0.065);
  frame2->GetYaxis()->SetTitleOffset(0.95);
  frame2->GetXaxis()->SetLabelSize(0);
  frame2->Draw("AXIS");

  hTruth->SetLineColor(kBlack); hTruth->SetLineWidth(2); hTruth->Draw("SAME HIST");
  hReco->SetLineColor(kRed); hReco->SetLineWidth(2); hReco->Draw("SAME HIST");
  for (int i = 0; i < nIter; i++) {
    unfolded[i]->SetLineColor(colors[i]);
    unfolded[i]->SetLineWidth(2);
    unfolded[i]->Draw("SAME HIST");
  }

  TLegend* leg2 = new TLegend(0.30, 0.40, 0.92, 0.90);
  leg2->SetFillStyle(0); leg2->SetBorderSize(0); leg2->SetTextFont(42); leg2->SetTextSize(0.040);
  leg2->SetHeader(sampleTitle);
  leg2->AddEntry(hTruth, "Generator level jets", "l");
  leg2->AddEntry(hReco, "Reconstructed jets", "l");
  for (int i = 0; i < nIter; i++) {
    leg2->AddEntry(unfolded[i], Form("Unfolded result (D'Agostini, %d iter)", iters[i]), "l");
  }
  leg2->Draw();

  p2Bot->cd();
  TH1F* rframe2 = new TH1F(Form("rf2_%s", outPrefix), "", 100, 50, 500);
  rframe2->SetMinimum(rmin); rframe2->SetMaximum(rmax);
  rframe2->GetXaxis()->SetTitle("Jet p_{T} [GeV]");
  rframe2->GetYaxis()->SetTitle("Ratio to truth");
  rframe2->GetXaxis()->SetTitleSize(0.12); rframe2->GetYaxis()->SetTitleSize(0.11);
  rframe2->GetXaxis()->SetLabelSize(0.10); rframe2->GetYaxis()->SetLabelSize(0.09);
  rframe2->GetXaxis()->SetTitleOffset(1.1); rframe2->GetYaxis()->SetTitleOffset(0.55);
  rframe2->GetYaxis()->SetNdivisions(505);
  rframe2->Draw("AXIS");

  rRecoToTruth->SetLineColor(kRed); rRecoToTruth->SetLineWidth(2); rRecoToTruth->Draw("SAME HIST");
  for (int i = 0; i < nIter; i++) {
    uRatios[i]->SetLineColor(colors[i]);
    uRatios[i]->SetLineWidth(2);
    uRatios[i]->Draw("SAME HIST");
  }
  TLine* line1 = new TLine(50, 1.0, 500, 1.0);
  line1->SetLineStyle(2);
  line1->Draw();

  // Panel 3: Forward Folded vs Measured
  c->cd(3);
  TPad* p3Top = new TPad(Form("p3Top_%s", outPrefix), "", 0, 0.30, 1, 1.0);
  TPad* p3Bot = new TPad(Form("p3Bot_%s", outPrefix), "", 0, 0.0, 1, 0.30);
  p3Top->SetLeftMargin(0.15); p3Top->SetRightMargin(0.04); p3Top->SetTopMargin(0.08); p3Top->SetBottomMargin(0.02); p3Top->SetLogy(true);
  p3Bot->SetLeftMargin(0.15); p3Bot->SetRightMargin(0.04); p3Bot->SetTopMargin(0.02); p3Bot->SetBottomMargin(0.32);
  p3Top->Draw(); p3Bot->Draw();

  p3Top->cd();
  TH1F* frame3 = new TH1F(Form("f3_%s", outPrefix), "", 100, 50, 500);
  frame3->SetMinimum(1e-5); frame3->SetMaximum(5e-1);
  frame3->GetYaxis()->SetTitle("dN/dp_{T}");
  frame3->GetYaxis()->SetTitleSize(0.065);
  frame3->GetYaxis()->SetTitleOffset(0.95);
  frame3->GetXaxis()->SetLabelSize(0);
  frame3->Draw("AXIS");

  hReco->SetLineColor(kBlack); hReco->SetLineWidth(2); hReco->Draw("SAME HIST");
  for (int i = 0; i < nIter; i++) {
    folded[i]->SetLineColor(colors[i]);
    folded[i]->SetLineWidth(2);
    folded[i]->Draw("SAME HIST");
  }

  TLegend* leg3 = new TLegend(0.30, 0.45, 0.92, 0.90);
  leg3->SetFillStyle(0); leg3->SetBorderSize(0); leg3->SetTextFont(42); leg3->SetTextSize(0.040);
  leg3->SetHeader(sampleTitle);
  leg3->AddEntry(hReco, "Measured distribution", "l");
  for (int i = 0; i < nIter; i++) {
    leg3->AddEntry(folded[i], Form("Forward folded (%d iter)", iters[i]), "l");
  }
  leg3->Draw();

  p3Bot->cd();
  TH1F* rframe3 = new TH1F(Form("rf3_%s", outPrefix), "", 100, 50, 500);
  rframe3->SetMinimum(rmin); rframe3->SetMaximum(rmax);
  rframe3->GetXaxis()->SetTitle("Jet p_{T} [GeV]");
  rframe3->GetYaxis()->SetTitle("Ratio to measured");
  rframe3->GetXaxis()->SetTitleSize(0.12); rframe3->GetYaxis()->SetTitleSize(0.11);
  rframe3->GetXaxis()->SetLabelSize(0.10); rframe3->GetYaxis()->SetLabelSize(0.09);
  rframe3->GetXaxis()->SetTitleOffset(1.1); rframe3->GetYaxis()->SetTitleOffset(0.55);
  rframe3->GetYaxis()->SetNdivisions(505);
  rframe3->Draw("AXIS");

  for (int i = 0; i < nIter; i++) {
    fRatios[i]->SetLineColor(colors[i]);
    fRatios[i]->SetLineWidth(2);
    fRatios[i]->Draw("SAME HIST");
  }
  line1->Draw();

  c->SaveAs(Form("figures/unfolding/Figure65_68_jetPtUnfolding_%s.pdf", outPrefix));
  c->SaveAs(Form("figures/unfolding/Figure65_68_jetPtUnfolding_%s.png", outPrefix));
  std::cout << "Saved: figures/unfolding/Figure65_68_jetPtUnfolding_" << outPrefix << ".pdf and .png" << std::endl;
}

void plot1DJetPtClosureRun3() {
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);

  // 1. Figure 65: pp Pythia8
  std::cout << "Generating Figure 65 (pp Pythia8)..." << std::endl;
  plotSingleStudy("projected/ppMC/partial/ppRef_MC_inclusive_jetResponse_matchedJets/projections/raw/qa_processed.root",
                  "jetPtResponseMatrix", "jetPtResponseMatrix_C0", "Pythia8 (ppRef 5.36 TeV)", "pp_pythia8", 0.96, 1.04);

  // 2. Figure 68: OO Integrated
  std::cout << "Generating Figure 68 (OO Integrated)..." << std::endl;
  plotSingleStudy("projected/OOMC/partial/OO_MC_integrated_jetResponse_matchedJets/projections/raw/response_processed.root",
                  "jetPtResponseMatrix", "jetPtResponseMatrix_C0", "OO Integrated (0-100%)", "OO_integrated", 0.85, 1.20);

  // 3. Figure 68: OO Centralities
  std::cout << "Generating Figure 68 (OO Centralities)..." << std::endl;
  const char* ooSplit = "projected/OOMC/partial/OO_MC_split_jetResponse_matchedJets/projections/raw/response_processed.root";
  plotSingleStudy(ooSplit, "jetPtResponseMatrix", "jetPtResponseMatrix_C3", "OO Pythia+Hydjet: 50-90%", "OO_cent_50_90", 0.85, 1.20);
  plotSingleStudy(ooSplit, "jetPtResponseMatrix", "jetPtResponseMatrix_C2", "OO Pythia+Hydjet: 30-50%", "OO_cent_30_50", 0.70, 1.40);
  plotSingleStudy(ooSplit, "jetPtResponseMatrix", "jetPtResponseMatrix_C1", "OO Pythia+Hydjet: 0-30%",  "OO_cent_0_30",  0.50, 1.60);
}
