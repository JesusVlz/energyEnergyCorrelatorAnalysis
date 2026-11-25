#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TLine.h>
#include <TStyle.h>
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

void produceFigure74_77_EECIterations() {
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gSystem->mkdir("figures/unfolding", true);

  struct SystemConfig {
    std::string figNum;
    std::string id;
    std::string title;
    std::string filePath;
    std::string tag;
    std::vector<int> jbins;
    std::vector<std::string> jetLabels;
  };

  std::vector<SystemConfig> configs = {
    {
      "Figure74", "pp_pythia8", "Pythia8",
      "projected/ppMC/partial/ppRef_MC_inclusive_truthGuard5/projections/A/n1_processed.root", "C0T3",
      {4, 5, 6, 7},
      {"40 < jet p_{T} < 80 GeV", "80 < jet p_{T} < 120 GeV", "120 < jet p_{T} < 160 GeV", "160 < jet p_{T} < 200 GeV"}
    },
    {
      "Figure75", "OO_50_90", "OO MC: 50-90%",
      "projected/OOMC/partial/OO_MC_split_truthGuard5/projections/A/n1_processed.root", "C3T3",
      {3, 4, 5, 6},
      {"40 < jet p_{T} < 80 GeV", "80 < jet p_{T} < 120 GeV", "120 < jet p_{T} < 160 GeV", "160 < jet p_{T} < 200 GeV"}
    },
    {
      "Figure76", "OO_30_50", "OO MC: 30-50%",
      "projected/OOMC/partial/OO_MC_split_truthGuard5/projections/A/n1_processed.root", "C2T3",
      {3, 4, 5, 6},
      {"40 < jet p_{T} < 80 GeV", "80 < jet p_{T} < 120 GeV", "120 < jet p_{T} < 160 GeV", "160 < jet p_{T} < 200 GeV"}
    },
    {
      "Figure77", "OO_0_30", "OO MC: 0-30%",
      "projected/OOMC/partial/OO_MC_split_truthGuard5/projections/A/n1_processed.root", "C1T3",
      {3, 4, 5, 6},
      {"40 < jet p_{T} < 80 GeV", "80 < jet p_{T} < 120 GeV", "120 < jet p_{T} < 160 GeV", "160 < jet p_{T} < 200 GeV"}
    },
    {
      "Figure78", "OO_integrated", "OO MC: Integrated (0-100%)",
      "projected/OOMC/complete/OO_MC_integrated_truthGuard5/projections/A/n1_processed.root", "C0T3",
      {3, 4, 5, 6},
      {"40 < jet p_{T} < 80 GeV", "80 < jet p_{T} < 120 GeV", "120 < jet p_{T} < 160 GeV", "160 < jet p_{T} < 200 GeV"}
    }
  };

  const int nIter = 5;
  int iterColors[nIter] = {kBlue, kGreen+2, kMagenta+1, kCyan+2, kOrange+1};
  int iterMarkers[nIter] = {20, 21, 22, 23, 33};

  double drMin = 0.005, drMax = 0.45;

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

    cleanHistogram(hMeas);
    cleanHistogram(hTruth);
    cleanMatrix(hResp);

    RooUnfoldResponse rooResp(hMeas, hTruth, hResp);

    // Run Bayes unfolding for iterations 1..5
    std::vector<TH1D*> hUnfolded(nIter, nullptr);
    for (int k = 1; k <= nIter; k++) {
      RooUnfoldBayes bayes(&rooResp, hMeas, k);
      hUnfolded[k - 1] = (TH1D*)bayes.Hunfold(RooUnfolding::kErrors);
    }

    // Canvas with 4 columns (1 row of 4 pads)
    TCanvas c(Form("c_%s", cfg.id.c_str()), "", 2200, 600);
    c.Divide(4, 1, 0.003, 0.003);

    for (int j = 0; j < 4; j++) {
      int jbin = cfg.jbins[j];
      std::string jlabel = cfg.jetLabels[j];

      TVirtualPad* parent = c.cd(j + 1);
      TPad* padT = new TPad(Form("padT_%s_%d", cfg.id.c_str(), j), "", 0.0, 0.32, 1.0, 1.0);
      TPad* padB = new TPad(Form("padB_%s_%d", cfg.id.c_str(), j), "", 0.0, 0.0, 1.0, 0.32);

      padT->SetTopMargin(0.10); padT->SetBottomMargin(0.02);
      padT->SetLeftMargin(j == 0 ? 0.16 : 0.12);
      padT->SetRightMargin(0.04);
      padT->SetLogx(true); padT->SetLogy(true);

      padB->SetTopMargin(0.02); padB->SetBottomMargin(0.32);
      padB->SetLeftMargin(j == 0 ? 0.16 : 0.12);
      padB->SetRightMargin(0.04);
      padB->SetLogx(true); padB->SetGridy(true);

      padT->Draw(); padB->Draw();

      // Extract slices
      SliceData truthSlice = extractSlice(hTruth, jbin);
      SliceData measSlice = extractSlice(hMeas, jbin);
      std::vector<SliceData> unfSlices;
      for (int k = 0; k < nIter; k++) {
        unfSlices.push_back(extractSlice(hUnfolded[k], jbin));
      }

      // Filter valid points
      std::vector<double> vx, vex, vyt, vyet, vym, vyem;
      std::vector<std::vector<double>> vyu(nIter), vyeu(nIter);
      for (size_t i = 0; i < truthSlice.x.size(); i++) {
        if (truthSlice.x[i] >= drMin && truthSlice.x[i] <= drMax && truthSlice.y[i] > 0) {
          vx.push_back(truthSlice.x[i]);
          vex.push_back(truthSlice.ex[i]);
          vyt.push_back(truthSlice.y[i]);
          vyet.push_back(truthSlice.ey[i]);
          vym.push_back(measSlice.y[i]);
          vyem.push_back(measSlice.ey[i]);
          for (int k = 0; k < nIter; k++) {
            vyu[k].push_back(unfSlices[k].y[i]);
            vyeu[k].push_back(unfSlices[k].ey[i]);
          }
        }
      }
      int np = vx.size();

      // TOP PAD
      padT->cd();
      TH1F* frT = padT->DrawFrame(drMin, 1e-3, drMax, 50.0);
      frT->GetYaxis()->SetTitle(j == 0 ? "EEC" : "");
      frT->GetYaxis()->SetTitleSize(0.065);
      frT->GetYaxis()->SetLabelSize(0.055);
      frT->GetYaxis()->SetTitleOffset(1.1);
      frT->GetXaxis()->SetLabelOffset(999);

      TGraphErrors* gt = new TGraphErrors(np, vx.data(), vyt.data(), vex.data(), vyet.data());
      TGraphErrors* gm = new TGraphErrors(np, vx.data(), vym.data(), vex.data(), vyem.data());
      gt->SetLineColor(kBlack); gt->SetLineWidth(2); gt->Draw("L SAME");
      gm->SetLineColor(kRed); gm->SetMarkerColor(kRed); gm->SetMarkerStyle(24); gm->SetMarkerSize(0.8); gm->Draw("P SAME");

      std::vector<TGraphErrors*> gu(nIter);
      for (int k = 0; k < nIter; k++) {
        gu[k] = new TGraphErrors(np, vx.data(), vyu[k].data(), vex.data(), vyeu[k].data());
        gu[k]->SetLineColor(iterColors[k]);
        gu[k]->SetMarkerColor(iterColors[k]);
        gu[k]->SetMarkerStyle(iterMarkers[k]);
        gu[k]->SetMarkerSize(0.8);
        gu[k]->Draw("P SAME");
      }

      // Legend in panel 0 (or each panel)
      TLegend* leg = new TLegend(j == 0 ? 0.20 : 0.15, 0.10, 0.90, 0.42);
      leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(0.040);
      leg->AddEntry(gt, "Generator level reference", "l");
      leg->AddEntry(gm, "Reconstructed jets + gen particles", "p");
      for (int k = 0; k < nIter; k++) {
        leg->AddEntry(gu[k], Form("Unfolded result (D'Agostini, %d iteration%s)", k+1, (k==0?"":"s")), "p");
      }
      leg->Draw();

      TLatex lat; lat.SetNDC(); lat.SetTextFont(42); lat.SetTextSize(0.048);
      lat.DrawLatex(j == 0 ? 0.20 : 0.16, 0.84, Form("#bf{%s}", cfg.title.c_str()));
      lat.DrawLatex(j == 0 ? 0.20 : 0.16, 0.77, jlabel.c_str());
      lat.DrawLatex(j == 0 ? 0.20 : 0.16, 0.70, "2.0 < track p_{T} < 300 GeV");

      if (j == 0) {
        TLatex latCms; latCms.SetNDC(); latCms.SetTextFont(62); latCms.SetTextSize(0.052);
        latCms.DrawLatex(0.16, 0.93, "CMS #scale[0.8]{#it{Simulation Preliminary}}");
      } else if (j == 3) {
        TLatex latCms; latCms.SetNDC(); latCms.SetTextFont(42); latCms.SetTextSize(0.048);
        latCms.DrawLatex(0.55, 0.93, "#sqrt{s_{NN}} = 5.36 TeV");
      }

      // BOTTOM PAD (RATIO TO TRUTH)
      padB->cd();
      TH1F* frB = padB->DrawFrame(drMin, 0.75, drMax, 1.25);
      frB->GetXaxis()->SetTitle("#Delta r");
      frB->GetYaxis()->SetTitle(j == 0 ? "Ratio to truth" : "");
      frB->GetXaxis()->SetTitleSize(0.12); frB->GetXaxis()->SetLabelSize(0.10);
      frB->GetYaxis()->SetTitleSize(0.11); frB->GetYaxis()->SetLabelSize(0.09);
      frB->GetYaxis()->SetTitleOffset(0.65); frB->GetXaxis()->SetTitleOffset(1.1);

      TLine* l1 = new TLine(drMin, 1.0, drMax, 1.0); l1->SetLineStyle(2); l1->SetLineWidth(2); l1->Draw();
      TLine* lup = new TLine(drMin, 1.1, drMax, 1.1); lup->SetLineStyle(3); lup->Draw();
      TLine* ldn = new TLine(drMin, 0.9, drMax, 0.9); ldn->SetLineStyle(3); ldn->Draw();

      std::vector<double> vyrm, vyrem;
      for (int i = 0; i < np; i++) {
        double t = vyt[i];
        vyrm.push_back((t > 0) ? (vym[i] / t) : 0.0);
        vyrem.push_back((t > 0) ? (vyem[i] / t) : 0.0);
      }
      TGraphErrors* grm = new TGraphErrors(np, vx.data(), vyrm.data(), vex.data(), vyrem.data());
      grm->SetLineColor(kRed); grm->SetMarkerColor(kRed); grm->SetMarkerStyle(24); grm->SetMarkerSize(0.8);
      grm->Draw("P SAME");

      for (int k = 0; k < nIter; k++) {
        std::vector<double> vyru, vyreu;
        for (int i = 0; i < np; i++) {
          double t = vyt[i];
          vyru.push_back((t > 0) ? (vyu[k][i] / t) : 0.0);
          vyreu.push_back((t > 0) ? (vyeu[k][i] / t) : 0.0);
        }
        TGraphErrors* gru = new TGraphErrors(np, vx.data(), vyru.data(), vex.data(), vyreu.data());
        gru->SetLineColor(iterColors[k]);
        gru->SetMarkerColor(iterColors[k]);
        gru->SetMarkerStyle(iterMarkers[k]);
        gru->SetMarkerSize(0.8);
        gru->Draw("P SAME");
      }
    }

    std::string pdfPath = Form("figures/unfolding/%s_EEC_iterations_%s.pdf", cfg.figNum.c_str(), cfg.id.c_str());
    std::string pngPath = Form("figures/unfolding/%s_EEC_iterations_%s.png", cfg.figNum.c_str(), cfg.id.c_str());
    c.Print(pdfPath.c_str());
    c.Print(pngPath.c_str());
    std::cout << "Saved: " << pdfPath << " and .png" << std::endl;

    f->Close();
  }

  std::cout << "All Figures 74-78 generated successfully!" << std::endl;
}
