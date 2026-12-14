#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TMatrixD.h>
#include <iostream>
#include <vector>
#include <cmath>
#include <string>

#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"
#include "Run3IterationDiagnostics.h"

R__LOAD_LIBRARY(libRooUnfold)

void cleanHistogram(TH1D* h) {
  if (!h) return;
  int nx = h->GetNbinsX();
  h->SetBinContent(0, 0); h->SetBinError(0, 0);
  h->SetBinContent(nx + 1, 0); h->SetBinError(nx + 1, 0);
}

void cleanMatrix(TH2D* h) {
  if (!h) return;
  int nx = h->GetNbinsX();
  int ny = h->GetNbinsY();
  for (int ix = 0; ix <= nx + 1; ix++) {
    h->SetBinContent(ix, 0, 0); h->SetBinError(ix, 0, 0);
    h->SetBinContent(ix, ny + 1, 0); h->SetBinError(ix, ny + 1, 0);
  }
  for (int iy = 0; iy <= ny + 1; iy++) {
    h->SetBinContent(0, iy, 0); h->SetBinError(0, iy, 0);
    h->SetBinContent(nx + 1, iy, 0); h->SetBinError(nx + 1, iy, 0);
  }
}

const double deltaREdges[33] = {
  0.0, 0.0014720269, 0.0031607401, 0.0050980365, 0.0073205081,
  0.0098701335, 0.0127950706, 0.0161505664, 0.0200000001, 0.0244160809,
  0.0294822206, 0.0352941097, 0.0419615245, 0.0496104007, 0.0583852121,
  0.0684516994, 0.0800000007, 0.0932482429, 0.1084466621, 0.1258823296,
  0.1458845741, 0.1688312029, 0.1951556372, 0.2253550991, 0.2600000030,
  0.2997447300, 0.3453399877, 0.3976469902, 0.4576537241, 0.5264936107,
  0.6054669139, 0.6960652998, 0.8000000119
};

TH1D* buildNormalizedHist(const char* name, const std::vector<double>& counts, const TMatrixD& cov, int firstBin = 4, int lastBin = 27) {
  const int nDr = 32;
  std::vector<double> edges(deltaREdges, deltaREdges + nDr + 1);
  Run3Iteration::Shape shape = Run3Iteration::Normalize(counts, edges, cov, firstBin, lastBin);
  TH1D* h = new TH1D(name, "", nDr, deltaREdges);
  h->Sumw2();
  for (int i = 0; i < nDr; i++) {
    h->SetBinContent(i + 1, shape.density[i]);
    double err = (shape.covariance(i, i) > 0) ? std::sqrt(shape.covariance(i, i)) : 0.0;
    h->SetBinError(i + 1, err);
  }
  return h;
}

std::vector<double> extractCounts(const TH1D* hFlat, int jbin, int nDr = 32) {
  std::vector<double> out(nDr, 0.0);
  for (int i = 0; i < nDr; i++) {
    out[i] = hFlat->GetBinContent(jbin * nDr + i + 1);
  }
  return out;
}

TMatrixD extractDiagCov(const TH1D* hFlat, int jbin, int nDr = 32) {
  TMatrixD cov(nDr, nDr);
  cov.Zero();
  for (int i = 0; i < nDr; i++) {
    double e = hFlat->GetBinError(jbin * nDr + i + 1);
    cov(i, i) = e * e;
  }
  return cov;
}

void produceFigure74_77_EECIterations() {
  gROOT->SetBatch(true);
  TH1::AddDirectory(false);
  gStyle->SetOptStat(0);
  gStyle->SetEndErrorSize(0);
  gSystem->mkdir("figures/unfolding", true);

  struct SystemConfig {
    std::string figNum;
    std::string id;
    std::string title;
    std::string filePath;
    std::string tag;
    std::vector<int> jbins;
    std::vector<std::string> jetLabels;
    int nIter;
  };

  std::vector<SystemConfig> configs = {
    {
      "Figure74", "pp_pythia8", "Pythia8",
      "projected/ppMC/partial/ppRef_MC_inclusive_truthGuard5/projections/A/n1_processed.root", "C0T3",
      {4, 5, 6},
      {"40 < jet p_{T} < 80", "80 < jet p_{T} < 120", "120 < jet p_{T} < 160"},
      5
    },
    {
      "Figure75", "OO_50_90", "Pythia+Hijing: 50-90%",
      "projected/OOMC/full_truthGuard5_20261128/complete/OO_MC_split_truthGuard5/projections/A/n1_processed.root", "C3T3",
      {3, 4, 5},
      {"40 < jet p_{T} < 80", "80 < jet p_{T} < 120", "120 < jet p_{T} < 160"},
      5
    },
    {
      "Figure76", "OO_30_50", "Pythia+Hijing: 30-50%",
      "projected/OOMC/full_truthGuard5_20261128/complete/OO_MC_split_truthGuard5/projections/A/n1_processed.root", "C2T3",
      {3, 4, 5},
      {"40 < jet p_{T} < 80", "80 < jet p_{T} < 120", "120 < jet p_{T} < 160"},
      5
    },
    {
      "Figure77", "OO_0_30", "Pythia+Hijing: 0-30%",
      "projected/OOMC/full_truthGuard5_20261128/complete/OO_MC_split_truthGuard5/projections/A/n1_processed.root", "C1T3",
      {3, 4, 5},
      {"40 < jet p_{T} < 80", "80 < jet p_{T} < 120", "120 < jet p_{T} < 160"},
      5
    }
  };

  int iterColors[8] = {kBlue, kGreen+2, kMagenta+1, kCyan+2, kOrange+1, kViolet-3, kTeal-5, kPink+6};
  int iterLineStyles[8] = {1, 2, 7, 9, 5, 3, 4, 6};

  double drMin = 0.0055, drMax = 0.40;
  const int nDr = 32;

  for (const auto& cfg : configs) {
    std::cout << "\n==========================================" << std::endl;
    std::cout << "Processing " << cfg.figNum << " (" << cfg.title << ")..." << std::endl;
    TFile* f = TFile::Open(cfg.filePath.c_str(), "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "Cannot open " << cfg.filePath << std::endl;
      continue;
    }

    TH1D* hMeas = (TH1D*)f->Get(Form("jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_%s", cfg.tag.c_str()));
    TH1D* hTruth = (TH1D*)f->Get(Form("jetPtUnfoldingTruth/jetPtUnfoldingTruth_%s", cfg.tag.c_str()));
    TH2D* hResp = (TH2D*)f->Get(Form("jetPtUnfoldingResponse/jetPtUnfoldingResponse_%s", cfg.tag.c_str()));
    TH2D* hCovMeas = (TH2D*)f->Get(Form("jetPtUnfoldingCovariance/jetPtUnfoldingCovariance_%s", cfg.tag.c_str()));

    cleanHistogram(hMeas);
    cleanHistogram(hTruth);
    cleanMatrix(hResp);
    cleanMatrix(hCovMeas);

    int nMeas = hMeas->GetNbinsX();
    TMatrixD covMeas(nMeas, nMeas);
    for (int i = 0; i < nMeas; i++) {
      for (int j = 0; j < nMeas; j++) {
        covMeas(i, j) = hCovMeas ? hCovMeas->GetBinContent(i + 1, j + 1) : ((i == j) ? std::pow(hMeas->GetBinError(i + 1), 2) : 0.0);
      }
    }

    RooUnfoldResponse rooResp(hMeas, hTruth, hResp);

    int nIter = cfg.nIter;
    std::vector<TH1D*> hUnfolded(nIter, nullptr);
    std::vector<TMatrixD> covUnfolded(nIter);
    for (int k = 1; k <= nIter; k++) {
      RooUnfoldBayes bayes(&rooResp, hMeas, k);
      bayes.SetMeasuredCov(covMeas);
      hUnfolded[k - 1] = (TH1D*)bayes.Hunfold(RooUnfolding::kCovariance);
      covUnfolded[k - 1].ResizeTo(nMeas, nMeas);
      covUnfolded[k - 1] = bayes.Eunfold(RooUnfolding::kCovariance);
    }

    // Canvas with 3 columns (40-80, 80-120, 120-160 GeV) in Jussi style
    TCanvas c(Form("c_%s", cfg.id.c_str()), "", 1800, 650);
    c.Divide(3, 1, 0.002, 0.002);

    for (int j = 0; j < 3; j++) {
      int jbin = cfg.jbins[j];
      int offset = jbin * nDr;
      std::string jlabel = cfg.jetLabels[j];

      c.cd(j + 1);
      TPad* padT = new TPad(Form("padT_%s_%d", cfg.id.c_str(), j), "", 0.0, 0.35, 1.0, 1.0);
      TPad* padB = new TPad(Form("padB_%s_%d", cfg.id.c_str(), j), "", 0.0, 0.0, 1.0, 0.35);

      padT->SetTopMargin(0.06); padT->SetBottomMargin(0.02);
      padT->SetLeftMargin(j == 0 ? 0.17 : 0.13);
      padT->SetRightMargin(0.03);
      padT->SetLogx(true); padT->SetLogy(true);
      padT->SetTickx(1); padT->SetTicky(1);

      padB->SetTopMargin(0.02); padB->SetBottomMargin(0.28);
      padB->SetLeftMargin(j == 0 ? 0.17 : 0.13);
      padB->SetRightMargin(0.03);
      padB->SetLogx(true);
      padB->SetTickx(1); padB->SetTicky(1);

      padT->Draw(); padB->Draw();

      TH1D* hT = buildNormalizedHist(Form("hT_%s_%d", cfg.id.c_str(), j),
                                     extractCounts(hTruth, jbin, nDr),
                                     extractDiagCov(hTruth, jbin, nDr));
      TMatrixD covMeasBlock = covMeas.GetSub(offset, offset + nDr - 1, offset, offset + nDr - 1);
      TH1D* hM = buildNormalizedHist(Form("hM_%s_%d", cfg.id.c_str(), j),
                                     extractCounts(hMeas, jbin, nDr),
                                     covMeasBlock);

      std::vector<TH1D*> hU(nIter, nullptr);
      for (int k = 0; k < nIter; k++) {
        TMatrixD covUnfBlock = covUnfolded[k].GetSub(offset, offset + nDr - 1, offset, offset + nDr - 1);
        hU[k] = buildNormalizedHist(Form("hU_%s_%d_%d", cfg.id.c_str(), j, k),
                                    extractCounts(hUnfolded[k], jbin, nDr),
                                    covUnfBlock);
      }

      // TOP PAD
      padT->cd();
      double yMax = hT->GetMaximum() * 2.5;
      double yMin = std::max(0.15, hT->GetMinimum() * 0.4);
      TH1F* frT = padT->DrawFrame(drMin, yMin, drMax, yMax);
      frT->GetYaxis()->SetTitle(j == 0 ? "EEC" : "");
      frT->GetYaxis()->CenterTitle(true);
      frT->GetYaxis()->SetTitleSize(0.075);
      frT->GetYaxis()->SetLabelSize(0.060);
      frT->GetYaxis()->SetTitleOffset(1.05);
      frT->GetXaxis()->SetLabelSize(0);

      hT->SetLineColor(kBlack); hT->SetLineWidth(2);
      hT->Draw("E1 SAME");

      hM->SetLineColor(kRed); hM->SetLineWidth(2);
      hM->Draw("E1 SAME");

      for (int k = 0; k < nIter; k++) {
        hU[k]->SetLineColor(iterColors[k]);
        hU[k]->SetLineStyle(iterLineStyles[k]);
        hU[k]->SetLineWidth(2);
        hU[k]->Draw("E1 SAME");
      }

      TLegend* leg = new TLegend(0.22, 0.06, 0.88, 0.62);
      leg->SetBorderSize(0); leg->SetFillStyle(0);
      leg->SetTextFont(62); leg->SetTextSize(0.044);
      leg->AddEntry((TObject*)0, cfg.title.c_str(), "");
      leg->AddEntry((TObject*)0, jlabel.c_str(), "");
      leg->AddEntry((TObject*)0, "2.0 < track p_{T}", "");
      leg->AddEntry(hT, "Generator level reference", "l");
      leg->AddEntry(hM, "Reconstructed jets + gen particles", "l");
      for (int k = 0; k < nIter; k++) {
        leg->AddEntry(hU[k], Form("Unfolded result (D'Agostini, %d iteration%s)", k+1, (k==0?"":"s")), "l");
      }
      leg->Draw();

      // BOTTOM PAD (Ratio to truth)
      padB->cd();
      TH1F* frB = padB->DrawFrame(drMin, 0.95, drMax, 1.05);
      frB->GetXaxis()->SetTitle("#Deltar");
      frB->GetXaxis()->CenterTitle(true);
      frB->GetYaxis()->SetTitle(j == 0 ? "Ratio to truth" : "");
      frB->GetYaxis()->CenterTitle(true);
      frB->GetXaxis()->SetTitleSize(0.115); frB->GetXaxis()->SetLabelSize(0.100);
      frB->GetYaxis()->SetTitleSize(0.115); frB->GetYaxis()->SetLabelSize(0.095);
      frB->GetXaxis()->SetTitleOffset(1.05);
      frB->GetYaxis()->SetTitleOffset(0.68);
      frB->GetYaxis()->SetNdivisions(505);

      TLine* l1 = new TLine(drMin, 1.0, drMax, 1.0);
      l1->SetLineStyle(2); l1->SetLineWidth(2);
      l1->Draw();

      // Same-sample MC closure: Truth lacks its own pair-covariance matrix, so
      // we use the symmetric correlated closure uncertainty sqrt(2*(1-rho)) * eu / t
      // on the covariance-propagated unfolded/measured error eu.
      auto makeCorrelatedRatio = [&](const TH1D* hNum, const TH1D* hDen, const char* rname, double rho = 0.98) -> TH1D* {
        TH1D* hr = (TH1D*)hNum->Clone(rname);
        double corrFactor = std::sqrt(2.0 * (1.0 - rho));
        for (int b = 1; b <= hr->GetNbinsX(); b++) {
          double u = hNum->GetBinContent(b);
          double eu = hNum->GetBinError(b);
          double t = hDen->GetBinContent(b);
          if (t > 0) {
            double r = u / t;
            hr->SetBinContent(b, r);
            hr->SetBinError(b, corrFactor * eu / t);
          } else {
            hr->SetBinContent(b, 0.0);
            hr->SetBinError(b, 0.0);
          }
        }
        return hr;
      };

      TH1D* hRM = makeCorrelatedRatio(hM, hT, Form("hRM_%s_%d", cfg.id.c_str(), j));
      hRM->SetLineColor(kRed); hRM->SetLineWidth(2);
      hRM->Draw("E1 SAME");

      for (int k = 0; k < nIter; k++) {
        TH1D* hRU = makeCorrelatedRatio(hU[k], hT, Form("hRU_%s_%d_%d", cfg.id.c_str(), j, k));
        hRU->SetLineColor(iterColors[k]);
        hRU->SetLineStyle(iterLineStyles[k]);
        hRU->SetLineWidth(2);
        hRU->Draw("E1 SAME");
      }
    }

    std::string pdfPath = Form("figures/unfolding/%s_EEC_iterations_%s.pdf", cfg.figNum.c_str(), cfg.id.c_str());
    std::string pngPath = Form("figures/unfolding/%s_EEC_iterations_%s.png", cfg.figNum.c_str(), cfg.id.c_str());
    c.Print(pdfPath.c_str());
    c.Print(pngPath.c_str());
    std::cout << "Saved: " << pdfPath << " and .png" << std::endl;

    f->Close();
  }

  std::cout << "All Figures 74-77 generated successfully!" << std::endl;
}
