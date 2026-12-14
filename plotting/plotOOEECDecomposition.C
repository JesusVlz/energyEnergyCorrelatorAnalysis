#include "EECHistogramManager.h" R__LOAD_LIBRARY(plotting/DrawingClasses.so)
#include "EECCard.h"
#include "JDrawer.h"
#include "../src/EECHistograms.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TStyle.h>
#include <TSystem.h>
#include <iostream>
#include <vector>

void plotOOEECDecomposition(
    TString fileN1 = "projected/OOMC/complete/OO_MC_split_GenGen_allCones_fast/projections/raw/n1_processed.root",
    TString fileN2 = "projected/OOMC/complete/OO_MC_split_GenGen_allCones_fast/projections/raw/n2_processed.root",
    TString outDir = "figures/closure") {

  gROOT->SetBatch(true);
  gStyle->SetOptStat(0);
  gSystem->mkdir(outDir, true);

  TFile* f1 = TFile::Open(fileN1, "READ");
  TFile* f2 = TFile::Open(fileN2, "READ");
  if (!f1 || f1->IsZombie() || !f2 || f2->IsZombie()) {
    std::cerr << "Error opening input files!" << std::endl;
    return;
  }

  EECCard* card1 = new EECCard(f1);
  EECCard* card2 = new EECCard(f2);

  const std::vector<std::pair<double, double>> centBins = {{0.0, 30.0}, {30.0, 50.0}, {50.0, 90.0}};
  const std::vector<TString> centTags = {"C0-30", "C30-50", "C50-90"};
  const std::vector<std::pair<double, double>> trkCuts = {{2.0, 2.5}, {3.0, 3.5}};
  const double jetMin = 40.0, jetMax = 80.0;
  const double drMin = 0.004, drMax = 0.4;

  TFile* files[2] = {f1, f2};
  EECCard* cards[2] = {card1, card2};

  for (size_t ic = 0; ic < centBins.size(); ++ic) {
    const double cLo = centBins[ic].first;
    const double cHi = centBins[ic].second;

    TCanvas* canvas = new TCanvas(Form("c_%s", centTags[ic].Data()), "", 1050, 900);
    canvas->Divide(2, 2, 0.001, 0.001);

    for (size_t it = 0; it < trkCuts.size(); ++it) {
      const double trkPt = trkCuts[it].first;
      const double trkPtHi = trkCuts[it].second;

      for (int ip = 0; ip < 2; ++ip) {
        const int padIdx = static_cast<int>(it) * 2 + ip + 1;
        canvas->cd(padIdx);
        gPad->SetLogx();
        gPad->SetLogy();
        gPad->SetLeftMargin(0.16);
        gPad->SetRightMargin(0.05);
        gPad->SetTopMargin(0.05);
        gPad->SetBottomMargin(0.14);

        EECCard* c = cards[ip];
        const int iC = c->FindBinIndexCentrality(cLo, cHi);
        const int iJ = c->FindBinIndexJetPtEEC(jetMin, jetMax);
        const int iT = c->FindBinIndexTrackPtEEC(trkPt, trkPtHi);
        if (iC < 0 || iJ < 0 || iT < 0) {
          std::cerr << "Missing bin for C=" << cLo << "-" << cHi << " T=" << trkPt << std::endl;
          continue;
        }

        const char* dir = "energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair";
        TH1D* hAll = (TH1D*)files[ip]->Get(Form("%s_C%dT%dJ%d", dir, iC, iT, iJ));
        TH1D* hPP  = (TH1D*)files[ip]->Get(Form("%s_C%dT%dJ%dS0", dir, iC, iT, iJ));
        TH1D* hPH1 = (TH1D*)files[ip]->Get(Form("%s_C%dT%dJ%dS1", dir, iC, iT, iJ));
        TH1D* hPH2 = (TH1D*)files[ip]->Get(Form("%s_C%dT%dJ%dS2", dir, iC, iT, iJ));
        TH1D* hHH  = (TH1D*)files[ip]->Get(Form("%s_C%dT%dJ%dS3", dir, iC, iT, iJ));

        if (!hAll || !hPP || !hPH1 || !hPH2 || !hHH) {
          std::cerr << "Missing subevent histogram for C" << iC << "T" << iT << "J" << iJ << std::endl;
          continue;
        }

        TH1D* cAll = (TH1D*)hAll->Clone(Form("all_%s_%zu_%d", centTags[ic].Data(), it, ip));
        TH1D* cPP  = (TH1D*)hPP->Clone(Form("pp_%s_%zu_%d", centTags[ic].Data(), it, ip));
        TH1D* cPH  = (TH1D*)hPH1->Clone(Form("ph_%s_%zu_%d", centTags[ic].Data(), it, ip));
        cPH->Add(hPH2);
        TH1D* cHH  = (TH1D*)hHH->Clone(Form("hh_%s_%zu_%d", centTags[ic].Data(), it, ip));

        // Normalize by bin width and total integral in [drMin, drMax]
        const int bLo = cAll->GetXaxis()->FindBin(drMin + 1e-6);
        const int bHi = cAll->GetXaxis()->FindBin(drMax - 1e-6);
        const double totalInt = cAll->Integral(bLo, bHi);
        for (TH1D* h : {cAll, cPP, cPH, cHH}) {
          h->Scale(1.0 / (totalInt > 0 ? totalInt : 1.0), "width");
        }

        double yMax = cAll->GetMaximum() * 4.5;
        double yMin = std::max(1e-5, cHH->GetMinimum(1e-6) * 0.3);

        cAll->SetTitle("");
        cAll->GetXaxis()->SetRangeUser(drMin, drMax);
        cAll->GetYaxis()->SetRangeUser(yMin, yMax);
        cAll->GetXaxis()->SetTitle("#Deltar");
        cAll->GetYaxis()->SetTitle("EEC");
        cAll->GetXaxis()->CenterTitle(true);
        cAll->GetYaxis()->CenterTitle(true);
        cAll->GetXaxis()->SetTitleSize(0.055);
        cAll->GetYaxis()->SetTitleSize(0.055);
        cAll->GetXaxis()->SetLabelSize(0.045);
        cAll->GetYaxis()->SetLabelSize(0.045);
        cAll->GetXaxis()->SetTitleOffset(1.1);
        cAll->GetYaxis()->SetTitleOffset(1.3);

        cAll->SetMarkerStyle(kFullSquare);
        cAll->SetMarkerColor(kBlack);
        cAll->SetLineColor(kBlack);
        cAll->SetMarkerSize(0.8);

        cPP->SetMarkerStyle(kFullCircle);
        cPP->SetMarkerColor(kBlue);
        cPP->SetLineColor(kBlue);
        cPP->SetMarkerSize(0.8);

        cPH->SetMarkerStyle(kFullDiamond);
        cPH->SetMarkerColor(kRed);
        cPH->SetLineColor(kRed);
        cPH->SetMarkerSize(0.9);

        cHH->SetMarkerStyle(kFullCross);
        cHH->SetMarkerColor(kGreen + 2);
        cHH->SetLineColor(kGreen + 2);
        cHH->SetMarkerSize(0.9);

        cAll->Draw("P E1");
        cPP->Draw("P E1 SAME");
        cPH->Draw("P E1 SAME");
        cHH->Draw("P E1 SAME");

        TLegend* leg = new TLegend(0.19, 0.50, 0.68, 0.82);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextFont(62);
        leg->SetTextSize(0.036);
        leg->SetHeader(Form("#splitline{Pythia+Hijing OO 5.36 TeV%s}{#splitline{Cent: %.0f-%.0f%%, %.1f < track p_{T}}{%.0f < jet p_{T} < %.0f GeV}}",
                            ip == 1 ? ", n=2" : ", n=1", cLo, cHi, trkPt, jetMin, jetMax));
        leg->AddEntry(cAll, "All combinations", "p");
        leg->AddEntry(cPP,  "Pythia-Pythia", "p");
        leg->AddEntry(cPH,  "Pythia-Hijing", "p");
        leg->AddEntry(cHH,  "Hijing-Hijing", "p");
        leg->Draw();
      }
    }

    const TString outBase = Form("%s/OO_EEC_decomposition_%s_J40-80", outDir.Data(), centTags[ic].Data());
    canvas->SaveAs(outBase + ".pdf");
    canvas->SaveAs(outBase + ".png");
    std::cout << "Saved: " << outBase << ".pdf and .png" << std::endl;
    delete canvas;
  }

  f1->Close();
  f2->Close();
}
