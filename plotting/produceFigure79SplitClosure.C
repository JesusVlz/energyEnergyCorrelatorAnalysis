#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TSystem.h>
#include <iostream>
#include <vector>
#include <cmath>
#include <string>

#include "RooUnfoldResponse.h"
#include "RooUnfoldBayes.h"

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

struct SliceData {
  std::vector<double> x;
  std::vector<double> ex;
  std::vector<double> y;
  std::vector<double> ey;
};

SliceData extractSlice(TH1D* hFlat, int jbin, int nDr = 32, double normMin = 0.005, double normMax = 0.40) {
  SliceData out;
  if (!hFlat) return out;
  
  std::vector<double> rawY(nDr, 0.0);
  std::vector<double> rawEy(nDr, 0.0);
  std::vector<double> widths(nDr, 0.0);
  std::vector<double> centers(nDr, 0.0);
  
  double normIntegral = 0.0;
  for (int i = 1; i <= nDr; i++) {
    int idx = jbin * nDr + i;
    double w = deltaREdges[i] - deltaREdges[i - 1];
    double c = 0.5 * (deltaREdges[i] + deltaREdges[i - 1]);
    double val = hFlat->GetBinContent(idx);
    double err = hFlat->GetBinError(idx);
    
    widths[i - 1] = w;
    centers[i - 1] = c;
    rawY[i - 1] = (w > 0) ? (val / w) : 0.0;
    rawEy[i - 1] = (w > 0) ? (err / w) : 0.0;
    
    if (c >= normMin && c <= normMax) {
      normIntegral += val;
    }
  }
  
  if (normIntegral <= 0) normIntegral = 1.0;
  
  for (int i = 0; i < nDr; i++) {
    out.x.push_back(centers[i]);
    out.ex.push_back(widths[i] * 0.5);
    out.y.push_back(rawY[i] / normIntegral);
    out.ey.push_back(rawEy[i] / normIntegral);
  }
  return out;
}

void produceFigure79SplitClosure() {
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gStyle->SetPalette(kRainBow);
  gSystem->mkdir("figures/unfolding", true);

  struct SystemConfig {
    std::string id;
    std::string title;
    std::string fileA;
    std::string fileB;
    std::string tag;
    std::vector<int> jbins;
    std::vector<std::string> jetLabels;
    int nIter;
  };

  std::vector<SystemConfig> configs = {
    {
      "pp_pythia8", "Pythia8",
      "projected/ppMC/partial/ppRef_MC_inclusive_truthGuard5/projections/A/n1_processed.root",
      "projected/ppMC/partial/ppRef_MC_inclusive_truthGuard5/projections/B/n1_processed.root",
      "C0T3",
      {4, 5, 6, 7},
      {"40 < jet p_{T} < 80 GeV", "80 < jet p_{T} < 120 GeV", "120 < jet p_{T} < 160 GeV", "160 < jet p_{T} < 200 GeV"},
      16
    },
    {
      "OO_50_90", "Pythia+Hijing OO: 50-90%",
      "projected/OOMC/full_truthGuard5_20261128/complete/OO_MC_split_truthGuard5/projections/A/n1_processed.root",
      "projected/OOMC/full_truthGuard5_20261128/complete/OO_MC_split_truthGuard5/projections/B/n1_processed.root",
      "C3T3",
      {3, 4, 5, 6},
      {"40 < jet p_{T} < 80 GeV", "80 < jet p_{T} < 120 GeV", "120 < jet p_{T} < 160 GeV", "160 < jet p_{T} < 200 GeV"},
      8
    },
    {
      "OO_30_50", "Pythia+Hijing OO: 30-50%",
      "projected/OOMC/full_truthGuard5_20261128/complete/OO_MC_split_truthGuard5/projections/A/n1_processed.root",
      "projected/OOMC/full_truthGuard5_20261128/complete/OO_MC_split_truthGuard5/projections/B/n1_processed.root",
      "C2T3",
      {3, 4, 5, 6},
      {"40 < jet p_{T} < 80 GeV", "80 < jet p_{T} < 120 GeV", "120 < jet p_{T} < 160 GeV", "160 < jet p_{T} < 200 GeV"},
      8
    },
    {
      "OO_0_30", "Pythia+Hijing OO: 0-30%",
      "projected/OOMC/full_truthGuard5_20261128/complete/OO_MC_split_truthGuard5/projections/A/n1_processed.root",
      "projected/OOMC/full_truthGuard5_20261128/complete/OO_MC_split_truthGuard5/projections/B/n1_processed.root",
      "C1T3",
      {3, 4, 5, 6},
      {"40 < jet p_{T} < 80 GeV", "80 < jet p_{T} < 120 GeV", "120 < jet p_{T} < 160 GeV", "160 < jet p_{T} < 200 GeV"},
      8
    }
  };
  double drMin = 0.005, drMax = 0.45;

  for (const auto& cfg : configs) {
    std::cout << "\n==========================================" << std::endl;
    std::cout << "Generating Figure 79 Split Closure for " << cfg.title << "..." << std::endl;

    TFile* fA = TFile::Open(cfg.fileA.c_str(), "READ");
    TFile* fB = TFile::Open(cfg.fileB.c_str(), "READ");
    if (!fA || fA->IsZombie() || !fB || fB->IsZombie()) {
      std::cerr << "Failed to open fold files for " << cfg.id << std::endl;
      continue;
    }

    TH1D* hMeasA = (TH1D*)fA->Get(Form("jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_%s", cfg.tag.c_str()));
    TH1D* hTruthA = (TH1D*)fA->Get(Form("jetPtUnfoldingTruth/jetPtUnfoldingTruth_%s", cfg.tag.c_str()));
    TH2D* hRespA = (TH2D*)fA->Get(Form("jetPtUnfoldingResponse/jetPtUnfoldingResponse_%s", cfg.tag.c_str()));

    TH1D* hMeasB = (TH1D*)fB->Get(Form("jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_%s", cfg.tag.c_str()));
    TH1D* hTruthB = (TH1D*)fB->Get(Form("jetPtUnfoldingTruth/jetPtUnfoldingTruth_%s", cfg.tag.c_str()));
    TH2D* hRespB = (TH2D*)fB->Get(Form("jetPtUnfoldingResponse/jetPtUnfoldingResponse_%s", cfg.tag.c_str()));

    cleanHistogram(hMeasA); cleanHistogram(hTruthA); cleanMatrix(hRespA);
    cleanHistogram(hMeasB); cleanHistogram(hTruthB); cleanMatrix(hRespB);

    RooUnfoldResponse rooRespA(hMeasA, hTruthA, hRespA);
    RooUnfoldResponse rooRespB(hMeasB, hTruthB, hRespB);

    // Split 1: Unfold Fold B with Response A (Truth reference is Truth B)
    // Split 2: Unfold Fold A with Response B (Truth reference is Truth A)
    int nIter = cfg.nIter;
    std::vector<TH1D*> hUnfSplit1(nIter, nullptr);
    std::vector<TH1D*> hUnfSplit2(nIter, nullptr);

    std::cout << "Running RooUnfoldBayes for " << nIter << " iterations on Split 1 and Split 2..." << std::endl;
    for (int k = 1; k <= nIter; k++) {
      RooUnfoldBayes bayes1(&rooRespA, hMeasB, k);
      hUnfSplit1[k - 1] = (TH1D*)bayes1.Hunfold(RooUnfolding::kErrors);

      RooUnfoldBayes bayes2(&rooRespB, hMeasA, k);
      hUnfSplit2[k - 1] = (TH1D*)bayes2.Hunfold(RooUnfolding::kErrors);
    }

    // Canvas: 3 columns x 4 rows
    TCanvas c(Form("c_fig79_%s", cfg.id.c_str()), "", 1800, 1800);
    c.Divide(3, 4, 0.003, 0.003);

    for (int j = 0; j < 4; j++) {
      int jbin = cfg.jbins[j];
      std::string jlabel = cfg.jetLabels[j];

      SliceData truthSliceB = extractSlice(hTruthB, jbin);
      SliceData truthSliceA = extractSlice(hTruthA, jbin);

      // Prepare graphs for Split 1 and Split 2
      std::vector<TGraphErrors*> grSplit1(nIter, nullptr);
      std::vector<TGraphErrors*> grSplit2(nIter, nullptr);

      std::vector<double> chi2_split1(nIter, 0.0);
      std::vector<double> chi2_split2(nIter, 0.0);
      std::vector<double> chi2_avg(nIter, 0.0);
      std::vector<double> iterVec(nIter, 0.0);

      for (int k = 0; k < nIter; k++) {
        iterVec[k] = k + 1;
        SliceData unfSlice1 = extractSlice(hUnfSplit1[k], jbin);
        SliceData unfSlice2 = extractSlice(hUnfSplit2[k], jbin);

        std::vector<double> vx1, vex1, vy1, vey1;
        std::vector<double> vx2, vex2, vy2, vey2;

        double sumChi1 = 0.0, sumChi2 = 0.0;
        int nValid1 = 0, nValid2 = 0;

        for (size_t i = 0; i < truthSliceB.x.size(); i++) {
          if (truthSliceB.x[i] >= drMin && truthSliceB.x[i] <= drMax) {
            double t1 = truthSliceB.y[i];
            if (t1 > 0 && unfSlice1.y[i] > 0) {
              double r = unfSlice1.y[i] / t1;
              double er = unfSlice1.ey[i] / t1;
              vx1.push_back(truthSliceB.x[i]);
              vex1.push_back(truthSliceB.ex[i]);
              vy1.push_back(r);
              vey1.push_back(er);
              if (er > 0) {
                sumChi1 += std::pow((r - 1.0) / er, 2);
                nValid1++;
              }
            }
          }

          if (truthSliceA.x[i] >= drMin && truthSliceA.x[i] <= drMax) {
            double t2 = truthSliceA.y[i];
            if (t2 > 0 && unfSlice2.y[i] > 0) {
              double r = unfSlice2.y[i] / t2;
              double er = unfSlice2.ey[i] / t2;
              vx2.push_back(truthSliceA.x[i]);
              vex2.push_back(truthSliceA.ex[i]);
              vy2.push_back(r);
              vey2.push_back(er);
              if (er > 0) {
                sumChi2 += std::pow((r - 1.0) / er, 2);
                nValid2++;
              }
            }
          }
        }

        grSplit1[k] = new TGraphErrors(vx1.size(), vx1.data(), vy1.data(), vex1.data(), vey1.data());
        grSplit2[k] = new TGraphErrors(vx2.size(), vx2.data(), vy2.data(), vex2.data(), vey2.data());

        int color = gStyle->GetColorPalette((k * (gStyle->GetNumberOfColors() - 1)) / std::max(1, nIter - 1));
        int markerStyles[8] = {20, 24, 21, 25, 22, 26, 23, 32};
        int lineStyles[5] = {1, 2, 7, 9, 5};
        int mStyle = markerStyles[k % 8];
        int lStyle = lineStyles[k % 5];

        grSplit1[k]->SetLineColor(color);
        grSplit1[k]->SetLineStyle(lStyle);
        grSplit1[k]->SetMarkerColor(color);
        grSplit1[k]->SetMarkerStyle(mStyle);
        grSplit1[k]->SetMarkerSize(0.55);

        grSplit2[k]->SetLineColor(color);
        grSplit2[k]->SetLineStyle(lStyle);
        grSplit2[k]->SetMarkerColor(color);
        grSplit2[k]->SetMarkerStyle(mStyle);
        grSplit2[k]->SetMarkerSize(0.55);

        chi2_split1[k] = sumChi1;
        chi2_split2[k] = sumChi2;
        chi2_avg[k] = 0.5 * (sumChi1 + sumChi2);
      }

      // ----------------------------------------------------
      // PAD 1: SPLIT 1 (col 1 of row j)
      // ----------------------------------------------------
      int padIdx1 = j * 3 + 1;
      TVirtualPad* pad1 = c.cd(padIdx1);
      pad1->SetLeftMargin(0.15); pad1->SetRightMargin(0.03);
      pad1->SetTopMargin(0.08); pad1->SetBottomMargin(0.14);
      pad1->SetLogx(true); pad1->SetGridy(true);

      TH1F* fr1 = pad1->DrawFrame(drMin, 0.80, drMax, 1.20);
      fr1->GetXaxis()->SetTitle("#Delta r");
      fr1->GetYaxis()->SetTitle("Ratio to truth");
      fr1->GetXaxis()->SetTitleSize(0.055); fr1->GetXaxis()->SetLabelSize(0.045);
      fr1->GetYaxis()->SetTitleSize(0.055); fr1->GetYaxis()->SetLabelSize(0.045);

      TLine* l1 = new TLine(drMin, 1.0, drMax, 1.0); l1->SetLineStyle(2); l1->SetLineWidth(2); l1->Draw();

      TLegend* leg1 = new TLegend(0.18, 0.16, 0.95, 0.36);
      leg1->SetNColumns(4); leg1->SetBorderSize(0); leg1->SetFillStyle(0);
      leg1->SetTextFont(42); leg1->SetTextSize(0.032);

      for (int k = 0; k < nIter; k++) {
        grSplit1[k]->Draw("P SAME");
        leg1->AddEntry(grSplit1[k], Form("%d iter", k + 1), "l");
      }
      leg1->Draw();

      TLatex lat1; lat1.SetNDC(); lat1.SetTextFont(42); lat1.SetTextSize(0.045);
      lat1.DrawLatex(0.18, 0.86, Form("#bf{Split 1 %s}", cfg.title.c_str()));
      lat1.DrawLatex(0.18, 0.80, jlabel.c_str());
      lat1.DrawLatex(0.18, 0.74, "2.0 < track p_{T} < 300 GeV");

      // ----------------------------------------------------
      // PAD 2: SPLIT 2 (col 2 of row j)
      // ----------------------------------------------------
      int padIdx2 = j * 3 + 2;
      TVirtualPad* pad2 = c.cd(padIdx2);
      pad2->SetLeftMargin(0.15); pad2->SetRightMargin(0.03);
      pad2->SetTopMargin(0.08); pad2->SetBottomMargin(0.14);
      pad2->SetLogx(true); pad2->SetGridy(true);

      TH1F* fr2 = pad2->DrawFrame(drMin, 0.80, drMax, 1.20);
      fr2->GetXaxis()->SetTitle("#Delta r");
      fr2->GetYaxis()->SetTitle("Ratio to truth");
      fr2->GetXaxis()->SetTitleSize(0.055); fr2->GetXaxis()->SetLabelSize(0.045);
      fr2->GetYaxis()->SetTitleSize(0.055); fr2->GetYaxis()->SetLabelSize(0.045);

      l1->Draw();

      TLegend* leg2 = new TLegend(0.18, 0.16, 0.95, 0.36);
      leg2->SetNColumns(4); leg2->SetBorderSize(0); leg2->SetFillStyle(0);
      leg2->SetTextFont(42); leg2->SetTextSize(0.032);

      for (int k = 0; k < nIter; k++) {
        grSplit2[k]->Draw("P SAME");
        leg2->AddEntry(grSplit2[k], Form("%d iter", k + 1), "l");
      }
      leg2->Draw();

      TLatex lat2; lat2.SetNDC(); lat2.SetTextFont(42); lat2.SetTextSize(0.045);
      lat2.DrawLatex(0.18, 0.86, Form("#bf{Split 2 %s}", cfg.title.c_str()));
      lat2.DrawLatex(0.18, 0.80, jlabel.c_str());
      lat2.DrawLatex(0.18, 0.74, "2.0 < track p_{T} < 300 GeV");

      // ----------------------------------------------------
      // PAD 3: CHI2 vs ITERATIONS (col 3 of row j)
      // ----------------------------------------------------
      int padIdx3 = j * 3 + 3;
      TVirtualPad* pad3 = c.cd(padIdx3);
      pad3->SetLeftMargin(0.15); pad3->SetRightMargin(0.05);
      pad3->SetTopMargin(0.08); pad3->SetBottomMargin(0.14);
      pad3->SetGridy(true);

      double maxChi = 10.0;
      for (int k = 0; k < nIter; k++) {
        if (chi2_split1[k] > maxChi) maxChi = chi2_split1[k];
        if (chi2_split2[k] > maxChi) maxChi = chi2_split2[k];
      }
      maxChi *= 1.25;

      TH1F* fr3 = pad3->DrawFrame(0.5, 0.0, nIter + 0.5, maxChi);
      fr3->GetXaxis()->SetTitle("Number of iterations");
      fr3->GetYaxis()->SetTitle("#chi^{2}");
      fr3->GetXaxis()->SetTitleSize(0.055); fr3->GetXaxis()->SetLabelSize(0.045);
      fr3->GetYaxis()->SetTitleSize(0.055); fr3->GetYaxis()->SetLabelSize(0.045);

      TGraph* gChi1 = new TGraph(nIter, iterVec.data(), chi2_split1.data());
      TGraph* gChi2 = new TGraph(nIter, iterVec.data(), chi2_split2.data());
      TGraph* gChiAvg = new TGraph(nIter, iterVec.data(), chi2_avg.data());

      gChi1->SetMarkerStyle(22); gChi1->SetMarkerColor(kRed); gChi1->SetMarkerSize(1.1);
      gChi2->SetMarkerStyle(20); gChi2->SetMarkerColor(kBlue); gChi2->SetMarkerSize(1.0);
      gChiAvg->SetMarkerStyle(21); gChiAvg->SetMarkerColor(kBlack); gChiAvg->SetMarkerSize(1.1);

      gChi1->Draw("P SAME");
      gChi2->Draw("P SAME");
      gChiAvg->Draw("P SAME");

      TLegend* legChi = new TLegend(0.20, 0.60, 0.60, 0.88);
      legChi->SetBorderSize(0); legChi->SetFillStyle(0);
      legChi->SetTextFont(42); legChi->SetTextSize(0.042);
      legChi->SetHeader(Form("#bf{%s}", cfg.title.c_str()));
      legChi->AddEntry((TObject*)0, jlabel.c_str(), "");
      legChi->AddEntry((TObject*)0, "2.0 < track p_{T} < 300 GeV", "");
      legChi->AddEntry(gChi1, "Split 1", "p");
      legChi->AddEntry(gChi2, "Split 2", "p");
      legChi->AddEntry(gChiAvg, "Split average", "p");
      legChi->Draw();
    }

    std::string pdfPath = Form("figures/unfolding/Figure79_splitClosure_chi2_%s.pdf", cfg.id.c_str());
    std::string pngPath = Form("figures/unfolding/Figure79_splitClosure_chi2_%s.png", cfg.id.c_str());
    c.Print(pdfPath.c_str());
    c.Print(pngPath.c_str());
    std::cout << "Saved: " << pdfPath << " and .png" << std::endl;

    fA->Close();
    fB->Close();
  }

  std::cout << "All Figure 79 style split closures generated successfully!" << std::endl;
}
