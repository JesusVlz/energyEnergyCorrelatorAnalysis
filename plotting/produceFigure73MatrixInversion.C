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
#include "RooUnfoldInvert.h"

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
      normIntegral += val; // sum of integrals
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

void produceFigure73MatrixInversion() {
  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gSystem->mkdir("figures/unfolding", true);

  struct SystemConfig {
    std::string id;
    std::string title;
    std::string filePath;
    std::string tag;
    int jbin;
    std::string jetLabel;
  };

  std::vector<SystemConfig> configs = {
    {"pp_pythia8", "Pythia8", "projected/ppMC/partial/ppRef_MC_inclusive_truthGuard5/projections/A/n1_processed.root", "C0T3", 6, "120 < jet p_{T} < 160 GeV"},
    {"OO_50_90", "OO MC: 50-90%", "projected/OOMC/partial/OO_MC_split_truthGuard5/projections/A/n1_processed.root", "C3T3", 5, "120 < jet p_{T} < 160 GeV"},
    {"OO_30_50", "OO MC: 30-50%", "projected/OOMC/partial/OO_MC_split_truthGuard5/projections/A/n1_processed.root", "C2T3", 5, "120 < jet p_{T} < 160 GeV"},
    {"OO_0_30", "OO MC: 0-30%", "projected/OOMC/partial/OO_MC_split_truthGuard5/projections/A/n1_processed.root", "C1T3", 5, "120 < jet p_{T} < 160 GeV"},
    {"OO_integrated", "OO MC: Integrated", "projected/OOMC/complete/OO_MC_integrated_truthGuard5/projections/A/n1_processed.root", "C0T3", 5, "120 < jet p_{T} < 160 GeV"}
  };

  std::vector<SliceData> truthSlices;
  std::vector<SliceData> measSlices;
  std::vector<SliceData> unfSlices;

  for (const auto& cfg : configs) {
    std::cout << "Unfolding matrix inversion for " << cfg.title << "..." << std::endl;
    TFile* f = TFile::Open(cfg.filePath.c_str(), "READ");
    if (!f || f->IsZombie()) {
      std::cerr << "Failed to open " << cfg.filePath << std::endl;
      return;
    }

    TH1D* hMeas = (TH1D*)f->Get(Form("jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_%s", cfg.tag.c_str()));
    TH1D* hTruth = (TH1D*)f->Get(Form("jetPtUnfoldingTruth/jetPtUnfoldingTruth_%s", cfg.tag.c_str()));
    TH2D* hResp = (TH2D*)f->Get(Form("jetPtUnfoldingResponse/jetPtUnfoldingResponse_%s", cfg.tag.c_str()));

    cleanHistogram(hMeas);
    cleanHistogram(hTruth);
    cleanMatrix(hResp);

    RooUnfoldResponse rooResp(hMeas, hTruth, hResp);
    RooUnfoldInvert inverter(&rooResp, hMeas);
    TH1D* hUnfolded = (TH1D*)inverter.Hunfold(RooUnfolding::kErrors);

    truthSlices.push_back(extractSlice(hTruth, cfg.jbin));
    measSlices.push_back(extractSlice(hMeas, cfg.jbin));
    unfSlices.push_back(extractSlice(hUnfolded, cfg.jbin));

    f->Close();
  }

  // Draw 5 individual plots
  double drMin = 0.005, drMax = 0.45;
  for (size_t s = 0; s < configs.size(); s++) {
    const auto& cfg = configs[s];
    const auto& truth = truthSlices[s];
    const auto& meas = measSlices[s];
    const auto& unf = unfSlices[s];

    TCanvas c(Form("c_inv_%s", cfg.id.c_str()), "", 800, 800);
    TPad padTop("padTop", "", 0.0, 0.32, 1.0, 1.0);
    TPad padBot("padBot", "", 0.0, 0.0, 1.0, 0.32);
    padTop.SetTopMargin(0.08); padTop.SetBottomMargin(0.02); padTop.SetLeftMargin(0.14); padTop.SetRightMargin(0.05);
    padTop.SetLogx(true); padTop.SetLogy(true);
    padBot.SetTopMargin(0.02); padBot.SetBottomMargin(0.30); padBot.SetLeftMargin(0.14); padBot.SetRightMargin(0.05);
    padBot.SetLogx(true); padBot.SetGridy(true);

    padTop.Draw(); padBot.Draw();

    // TOP PAD
    padTop.cd();
    TH1F* frameTop = padTop.DrawFrame(drMin, 1e-3, drMax, 50.0);
    frameTop->GetYaxis()->SetTitle("EEC (normalized shape)");
    frameTop->GetYaxis()->SetTitleSize(0.055);
    frameTop->GetYaxis()->SetLabelSize(0.045);
    frameTop->GetXaxis()->SetLabelOffset(999);

    std::vector<double> vx, vex, vyt, vyet, vym, vyem, vyu, vyeu;
    for (size_t i = 0; i < truth.x.size(); i++) {
      if (truth.x[i] >= drMin && truth.x[i] <= drMax && truth.y[i] > 0) {
        vx.push_back(truth.x[i]);
        vex.push_back(truth.ex[i]);
        vyt.push_back(truth.y[i]);
        vyet.push_back(truth.ey[i]);
        vym.push_back(meas.y[i]);
        vyem.push_back(meas.ey[i]);
        vyu.push_back(unf.y[i]);
        vyeu.push_back(unf.ey[i]);
      }
    }
    int np = vx.size();
    TGraphErrors gt(np, vx.data(), vyt.data(), vex.data(), vyet.data());
    TGraphErrors gm(np, vx.data(), vym.data(), vex.data(), vyem.data());
    TGraphErrors gu(np, vx.data(), vyu.data(), vex.data(), vyeu.data());

    gt.SetLineColor(kBlack); gt.SetLineWidth(2); gt.Draw("L SAME");
    gm.SetLineColor(kRed); gm.SetMarkerColor(kRed); gm.SetMarkerStyle(24); gm.SetMarkerSize(0.9); gm.Draw("P SAME");
    gu.SetLineColor(kBlue); gu.SetMarkerColor(kBlue); gu.SetMarkerStyle(20); gu.SetMarkerSize(1.0); gu.SetLineWidth(2); gu.Draw("P SAME");

    TLegend leg(0.18, 0.15, 0.65, 0.40);
    leg.SetBorderSize(0); leg.SetFillStyle(0); leg.SetTextFont(42); leg.SetTextSize(0.038);
    leg.AddEntry(&gt, "Generator level reference", "l");
    leg.AddEntry(&gm, "Reconstructed jets + gen particles", "p");
    leg.AddEntry(&gu, "Unfolded result (matrix inversion)", "p");
    leg.Draw();

    TLatex lat; lat.SetNDC(); lat.SetTextFont(42); lat.SetTextSize(0.042);
    lat.DrawLatex(0.18, 0.85, Form("#bf{%s}", cfg.title.c_str()));
    lat.DrawLatex(0.18, 0.79, cfg.jetLabel.c_str());
    lat.DrawLatex(0.18, 0.73, "2.0 < track p_{T} < 300 GeV");

    TLatex latCms; latCms.SetNDC(); latCms.SetTextFont(62); latCms.SetTextSize(0.048);
    latCms.DrawLatex(0.14, 0.93, "CMS #scale[0.8]{#it{Simulation Preliminary}}");
    latCms.SetTextFont(42); latCms.SetTextSize(0.042);
    latCms.DrawLatex(0.68, 0.93, "#sqrt{s_{NN}} = 5.36 TeV");

    // BOTTOM PAD
    padBot.cd();
    TH1F* frameBot = padBot.DrawFrame(drMin, 0.75, drMax, 1.25);
    frameBot->GetXaxis()->SetTitle("#Delta r");
    frameBot->GetYaxis()->SetTitle("Ratio to truth");
    frameBot->GetXaxis()->SetTitleSize(0.11); frameBot->GetXaxis()->SetLabelSize(0.09);
    frameBot->GetYaxis()->SetTitleSize(0.10); frameBot->GetYaxis()->SetLabelSize(0.08);
    frameBot->GetYaxis()->SetTitleOffset(0.65); frameBot->GetXaxis()->SetTitleOffset(1.1);

    std::vector<double> vyrm, vyrem, vyru, vyreu;
    for (int i = 0; i < np; i++) {
      double t = vyt[i];
      vyrm.push_back((t > 0) ? (vym[i] / t) : 0.0);
      vyrem.push_back((t > 0) ? (vyem[i] / t) : 0.0);
      vyru.push_back((t > 0) ? (vyu[i] / t) : 0.0);
      vyreu.push_back((t > 0) ? (vyeu[i] / t) : 0.0);
    }
    TGraphErrors grm(np, vx.data(), vyrm.data(), vex.data(), vyrem.data());
    TGraphErrors gru(np, vx.data(), vyru.data(), vex.data(), vyreu.data());

    TLine l1(drMin, 1.0, drMax, 1.0); l1.SetLineStyle(2); l1.SetLineWidth(2); l1.Draw();
    TLine lup(drMin, 1.1, drMax, 1.1); lup.SetLineStyle(3); lup.Draw();
    TLine ldn(drMin, 0.9, drMax, 0.9); ldn.SetLineStyle(3); ldn.Draw();

    grm.SetLineColor(kRed); grm.SetMarkerColor(kRed); grm.SetMarkerStyle(24); grm.SetMarkerSize(0.9); grm.Draw("P SAME");
    gru.SetLineColor(kBlue); gru.SetMarkerColor(kBlue); gru.SetMarkerStyle(20); gru.SetMarkerSize(1.0); gru.Draw("P SAME");

    c.Print(Form("figures/unfolding/Figure73_matrixInversion_%s.pdf", cfg.id.c_str()));
    c.Print(Form("figures/unfolding/Figure73_matrixInversion_%s.png", cfg.id.c_str()));
  }

  // Draw Combined 5-panel canvas
  TCanvas cComb("c_inv_comb", "", 1800, 1100);
  cComb.Divide(3, 2, 0.005, 0.005);

  for (size_t s = 0; s < configs.size(); s++) {
    const auto& cfg = configs[s];
    const auto& truth = truthSlices[s];
    const auto& meas = measSlices[s];
    const auto& unf = unfSlices[s];

    TVirtualPad* parent = cComb.cd(s + 1);
    TPad* padT = new TPad(Form("padT_%zu", s), "", 0.0, 0.30, 1.0, 1.0);
    TPad* padB = new TPad(Form("padB_%zu", s), "", 0.0, 0.0, 1.0, 0.30);
    padT->SetTopMargin(0.10); padT->SetBottomMargin(0.02); padT->SetLeftMargin(0.16); padT->SetRightMargin(0.04);
    padT->SetLogx(true); padT->SetLogy(true);
    padB->SetTopMargin(0.02); padB->SetBottomMargin(0.32); padB->SetLeftMargin(0.16); padB->SetRightMargin(0.04);
    padB->SetLogx(true); padB->SetGridy(true);
    padT->Draw(); padB->Draw();

    padT->cd();
    TH1F* frT = padT->DrawFrame(drMin, 1e-3, drMax, 50.0);
    frT->GetYaxis()->SetTitle("EEC");
    frT->GetYaxis()->SetTitleSize(0.065); frT->GetYaxis()->SetLabelSize(0.055);
    frT->GetYaxis()->SetTitleOffset(1.1); frT->GetXaxis()->SetLabelOffset(999);

    std::vector<double> vx, vex, vyt, vyet, vym, vyem, vyu, vyeu;
    for (size_t i = 0; i < truth.x.size(); i++) {
      if (truth.x[i] >= drMin && truth.x[i] <= drMax && truth.y[i] > 0) {
        vx.push_back(truth.x[i]); vex.push_back(truth.ex[i]);
        vyt.push_back(truth.y[i]); vyet.push_back(truth.ey[i]);
        vym.push_back(meas.y[i]); vyem.push_back(meas.ey[i]);
        vyu.push_back(unf.y[i]); vyeu.push_back(unf.ey[i]);
      }
    }
    int np = vx.size();
    TGraphErrors* gt = new TGraphErrors(np, vx.data(), vyt.data(), vex.data(), vyet.data());
    TGraphErrors* gm = new TGraphErrors(np, vx.data(), vym.data(), vex.data(), vyem.data());
    TGraphErrors* gu = new TGraphErrors(np, vx.data(), vyu.data(), vex.data(), vyeu.data());

    gt->SetLineColor(kBlack); gt->SetLineWidth(2); gt->Draw("L SAME");
    gm->SetLineColor(kRed); gm->SetMarkerColor(kRed); gm->SetMarkerStyle(24); gm->SetMarkerSize(0.8); gm->Draw("P SAME");
    gu->SetLineColor(kBlue); gu->SetMarkerColor(kBlue); gu->SetMarkerStyle(20); gu->SetMarkerSize(0.9); gu->Draw("P SAME");

    if (s == 0) {
      TLegend* leg = new TLegend(0.20, 0.12, 0.85, 0.38);
      leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextFont(42); leg->SetTextSize(0.045);
      leg->AddEntry(gt, "Generator level reference", "l");
      leg->AddEntry(gm, "Reconstructed jets + gen particles", "p");
      leg->AddEntry(gu, "Unfolded result (matrix inversion)", "p");
      leg->Draw();
    }

    TLatex lat; lat.SetNDC(); lat.SetTextFont(42); lat.SetTextSize(0.052);
    lat.DrawLatex(0.20, 0.84, Form("#bf{%s}", cfg.title.c_str()));
    lat.DrawLatex(0.20, 0.77, cfg.jetLabel.c_str());
    lat.DrawLatex(0.20, 0.70, "2.0 < track p_{T} < 300 GeV");

    padB->cd();
    TH1F* frB = padB->DrawFrame(drMin, 0.75, drMax, 1.25);
    frB->GetXaxis()->SetTitle("#Delta r"); frB->GetYaxis()->SetTitle("Ratio to truth");
    frB->GetXaxis()->SetTitleSize(0.12); frB->GetXaxis()->SetLabelSize(0.10);
    frB->GetYaxis()->SetTitleSize(0.11); frB->GetYaxis()->SetLabelSize(0.09);
    frB->GetYaxis()->SetTitleOffset(0.65); frB->GetXaxis()->SetTitleOffset(1.1);

    std::vector<double> vyrm, vyrem, vyru, vyreu;
    for (int i = 0; i < np; i++) {
      double t = vyt[i];
      vyrm.push_back((t > 0) ? (vym[i] / t) : 0.0);
      vyrem.push_back((t > 0) ? (vyem[i] / t) : 0.0);
      vyru.push_back((t > 0) ? (vyu[i] / t) : 0.0);
      vyreu.push_back((t > 0) ? (vyeu[i] / t) : 0.0);
    }
    TGraphErrors* grm = new TGraphErrors(np, vx.data(), vyrm.data(), vex.data(), vyrem.data());
    TGraphErrors* gru = new TGraphErrors(np, vx.data(), vyru.data(), vex.data(), vyreu.data());

    TLine* l1 = new TLine(drMin, 1.0, drMax, 1.0); l1->SetLineStyle(2); l1->SetLineWidth(2); l1->Draw();
    TLine* lup = new TLine(drMin, 1.1, drMax, 1.1); lup->SetLineStyle(3); lup->Draw();
    TLine* ldn = new TLine(drMin, 0.9, drMax, 0.9); ldn->SetLineStyle(3); ldn->Draw();

    grm->SetLineColor(kRed); grm->SetMarkerColor(kRed); grm->SetMarkerStyle(24); grm->SetMarkerSize(0.8); grm->Draw("P SAME");
    gru->SetLineColor(kBlue); gru->SetMarkerColor(kBlue); gru->SetMarkerStyle(20); gru->SetMarkerSize(0.9); gru->Draw("P SAME");
  }

  cComb.Print("figures/unfolding/Figure73_matrixInversion_combined.pdf");
  cComb.Print("figures/unfolding/Figure73_matrixInversion_combined.png");
  std::cout << "Figure 73 successfully generated!" << std::endl;
}
