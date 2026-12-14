// Fast standalone matched-jet L2Relative response (20 <= pT,gen <= 500 GeV)
// Links directly against repository HighForestReader, JetCorrector, Run3JetSelection.

#include "src/HighForestReader.h"
#include "src/JetCorrector.h"
#include "src/Run3JetSelection.h"

#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TNamed.h>
#include <TROOT.h>

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr int kNerveBins = 48; // 20..500 GeV in 10 GeV steps
constexpr double kGenPtMin = 20.0;
constexpr double kGenPtStep = 10.0;

std::vector<std::string> ReadFileList(const std::string& listPath, int startIdx, int endIdx) {
  std::ifstream in(listPath);
  if (!in) throw std::runtime_error("Cannot open file list: " + listPath);
  std::vector<std::string> all;
  std::string line;
  while (std::getline(in, line)) {
    const auto a = line.find_first_not_of(" \t\r\n");
    if (a == std::string::npos || line[a] == '#') continue;
    const auto b = line.find_last_not_of(" \t\r\n");
    all.push_back(line.substr(a, b - a + 1));
  }
  if (startIdx < 0) startIdx = 0;
  if (endIdx < 0 || endIdx > static_cast<int>(all.size())) endIdx = static_cast<int>(all.size());
  std::vector<std::string> sub;
  for (int i = startIdx; i < endIdx; ++i) sub.push_back(all[i]);
  return sub;
}

int RunScan(int argc, char** argv) {
  // Usage: prog --scan <OO|pp> <fileList> <startIdx> <endIdx> <minRecoPt> <run3JetID:0|1> <outRoot>
  if (argc < 9) throw std::invalid_argument("Usage: --scan <OO|pp> <fileList> <startIdx> <endIdx> <minRecoPt> <run3JetID> <outRoot>");
  const std::string sys = argv[2];
  const bool isOO = (sys == "OO");
  if (!isOO && sys != "pp") throw std::invalid_argument("System must be OO or pp");
  const std::string listPath = argv[3];
  const int startIdx = std::atoi(argv[4]);
  const int endIdx = std::atoi(argv[5]);
  const double minRecoPt = std::atof(argv[6]);
  const bool useJetID = (std::atoi(argv[7]) != 0);
  const std::string outRoot = argv[8];

  gROOT->SetBatch(true);
  TH1::AddDirectory(false);

  const auto files = ReadFileList(listPath, startIdx, endIdx);
  if (files.empty()) throw std::runtime_error("Empty file slice in RunScan");

  // Exact EECAnalyzer weight polynomials
  TF1 fVzOO("fvzOO", "pol6", -15.0, 15.0);
  fVzOO.SetParameters(
      0.838856911780552, -0.00776989024519781, 0.0058636391429985266,
      -5.766156566253836e-05, 1.8438424060809344e-05,
      -1.8301250990940377e-08, -1.75751097521435e-08);

  TF1 fCentCentral("fCentralWeight", "pol6", 0.0, 30.0);
  fCentCentral.SetParameters(
      0.21673748247199076, 0.42798452395858855, -0.08577950095294451,
      0.00876238763403549, -0.0004640687718153862,
      1.2091163533760215e-05, -1.2250901514355144e-07);

  TF1 fCentPeriph("fPeripheralWeight", "pol6", 30.0, 90.0);
  fCentPeriph.SetParameters(
      24.64385154550333, -3.0807890354515104, 0.1643162333925263,
      -0.004560385561319567, 6.926614096592005e-05,
      -5.486498310258901e-07, 1.7859004865978195e-09);

  TF1 fVzPp("fvzPpRef5p36TeV", "pol6", -15.0, 15.0);
  fVzPp.SetParameters(
      0.901743, -0.0100148, 0.00349298, -5.14891e-05,
      6.59866e-06, 7.97589e-08, -5.10072e-08);

  // JEC and JetVetoMap
  std::vector<std::string> jecFiles;
  if (isOO) {
    jecFiles.push_back("jetEnergyCorrections/L2Relative_AK4PF_OO_V1.txt");
  } else {
    jecFiles.push_back("jetEnergyCorrections/pp2024/Prompt24HIpp_V2_MC_L2Relative_AK4PF.txt");
  }
  JetCorrector corrector(jecFiles);

  const std::string vetoPath = isOO
      ? "jetVetoMaps/OO2025/Summer24Prompt25_RunCDEFG.root"
      : "jetVetoMaps/pp2024/Summer24Prompt24_RunBCDEFGHI.root";
  EECJetSelection::JetVetoMap vetoMap(vetoPath, "jetvetomap_all");
  const auto idPresc = isOO
      ? EECJetSelection::JetIDPrescription::MiniPOGOO
      : EECJetSelection::JetIDPrescription::MiniPOGpp;

  const float minTrkMaxFrac = 0.01f;
  const float maxTrkMaxFrac = 0.98f;
  const double jetEtaCut = static_cast<double>(1.6f);
  const double maxRecoPt = 5020.0;

  // Channels
  std::vector<std::string> chanNames;
  if (isOO) {
    chanNames = {"OO_integrated_0_100", "OO_C0_30", "OO_C30_50", "OO_C50_90", "OO_C90_100"};
  } else {
    chanNames = {"pp_inclusive"};
  }
  const size_t nChan = chanNames.size();

  // [channel][genPtBin]: 40 bins on [0.025, 2.025] matching EECHistograms::fhJetPtClosure
  std::vector<std::vector<std::unique_ptr<TH1D>>> hists(nChan);
  // Also fine 80-bin histograms on [0.025, 2.025] for diagnostic verification at 20-50 GeV
  std::vector<std::vector<std::unique_ptr<TH1D>>> histsFine(nChan);
  for (size_t c = 0; c < nChan; ++c) {
    hists[c].resize(kNerveBins);
    histsFine[c].resize(kNerveBins);
    for (int b = 0; b < kNerveBins; ++b) {
      const std::string hname = chanNames[c] + "_pt_" + std::to_string(b);
      hists[c][b] = std::make_unique<TH1D>(hname.c_str(), "", 40, 0.025, 2.025);
      hists[c][b]->Sumw2();
      const std::string hfine = chanNames[c] + "_ptfine_" + std::to_string(b);
      histsFine[c][b] = std::make_unique<TH1D>(hfine.c_str(), "", 80, 0.025, 2.025);
      histsFine[c][b]->Sumw2();
    }
  }

  TH1D hEventCounts("eventCounts", "", 3, 0.5, 3.5);
  const int dataType = isOO ? ForestReader::kOOMC : ForestReader::kPpRef5p36TeVMC;
  HighForestReader reader(dataType, 0, 1, 1, 1, false);
  reader.EnableGeneratorParticleReading(false);
  reader.EnableRun3JetSelection(true);

  for (const auto& fpath : files) {
    std::unique_ptr<TFile> inFile(TFile::Open(fpath.c_str(), "READ"));
    if (!inFile || !inFile->IsOpen() || inFile->IsZombie()) {
      throw std::runtime_error("Cannot open HiForest: " + fpath);
    }
    reader.ReadForestFromFile(inFile.get());
    const int nEv = reader.GetNEvents();
    for (int iEv = 0; iEv < nEv; ++iEv) {
      reader.GetEvent(iEv);
      hEventCounts.Fill(1.0);

      const double ptHat = reader.GetPtHat();
      if (ptHat < -15.0 || ptHat >= 5020.0) continue;
      const double cent = reader.GetCentrality();
      if (isOO && (cent < -1.0 || cent >= 100.0)) continue;

      const double vz = reader.GetVz();
      const int hiBin = reader.GetHiBin();
      const double genW = reader.GetEventWeight();
      const double vzW = isOO ? fVzOO.Eval(vz) : fVzPp.Eval(vz);
      double centW = 1.0;
      if (isOO && hiBin >= 0 && hiBin < 180) {
        centW = (hiBin < 60) ? fCentCentral.Eval(hiBin / 2.0) : fCentPeriph.Eval(hiBin / 2.0);
      }
      const double totalW = vzW * centW * genW;

      // Standard event quality cuts
      if (reader.GetPrimaryVertexFilterBit() == 0) continue;
      if (reader.GetHfCoincidenceFilterBit() == 0) continue;
      if (reader.GetClusterCompatibilityFilterBit() == 0) continue;
      if (reader.GetHBHENoiseFilterBit() == 0) continue;
      if (reader.GetBeamScrapingFilterBit() == 0) continue;
      if (reader.GetPileupFilterBit() == 0) continue;
      if (std::abs(vz) > 15.0) continue;

      // Whole-event Run-3 jet veto (stored pT convention)
      bool rejectEvent = false;
      const int nJets = reader.GetNJets();
      for (int j = 0; j < nJets; ++j) {
        const auto jetIn = reader.GetJetSelectionInputs(j);
        if (!EECJetSelection::IsEligibleVetoJet(jetIn, jetIn.storedPt, idPresc, useJetID)) continue;
        if (vetoMap.IsVetoed(jetIn.eta, jetIn.phi)) {
          rejectEvent = true;
          break;
        }
      }
      if (rejectEvent) continue;
      hEventCounts.Fill(2.0);

      int splitIdx = -1;
      if (isOO) {
        if (cent >= 0.0 && cent < 30.0) splitIdx = 1;
        else if (cent >= 30.0 && cent < 50.0) splitIdx = 2;
        else if (cent >= 50.0 && cent < 90.0) splitIdx = 3;
        else if (cent >= 90.0 && cent < 100.0) splitIdx = 4;
      }

      for (int j = 0; j < nJets; ++j) {
        const double rawPt = reader.GetJetRawPt(j);
        const double wtaEta = reader.GetJetEta(j);
        if (std::abs(wtaEta) >= jetEtaCut) continue;
        if (useJetID && !EECJetSelection::PassJetID(reader.GetJetSelectionInputs(j), idPresc)) continue;
        if (!EECJetSelection::PassTrackMaxFraction(reader.GetJetMaxTrackPt(j), rawPt, minTrkMaxFrac, maxTrkMaxFrac)) continue;
        if (!reader.HasMatchingJet(j)) continue;
        if (!std::isfinite(rawPt) || rawPt <= 0.0) continue;

        const auto det = reader.GetJetSelectionInputs(j);
        corrector.SetJetPT(rawPt);
        corrector.SetJetEta(det.eta);
        corrector.SetJetPhi(det.phi);
        const double recoPt = corrector.GetCorrectedPT();
        if (!std::isfinite(recoPt) || recoPt <= 0.0) continue;
        if (recoPt < minRecoPt || recoPt > maxRecoPt) continue;

        const double genPt = reader.GetMatchedPt(j);
        if (recoPt * 0.5 > genPt || genPt * 0.5 > recoPt) continue;
        if (genPt < kGenPtMin || genPt >= kGenPtMin + kNerveBins * kGenPtStep) continue;

        const int ptBin = static_cast<int>((genPt - kGenPtMin) / kGenPtStep);
        if (ptBin < 0 || ptBin >= kNerveBins) continue;
        const double ratio = recoPt / genPt;

        hists[0][ptBin]->Fill(ratio, totalW);
        histsFine[0][ptBin]->Fill(ratio, totalW);
        if (isOO && splitIdx >= 1) {
          hists[splitIdx][ptBin]->Fill(ratio, totalW);
          histsFine[splitIdx][ptBin]->Fill(ratio, totalW);
        }
      }
    }
    reader.BurnForest();
    inFile->Close();
  }

  std::unique_ptr<TFile> out(TFile::Open(outRoot.c_str(), "RECREATE"));
  if (!out || out->IsZombie()) throw std::runtime_error("Cannot create output ROOT: " + outRoot);
  hEventCounts.Write();
  for (size_t c = 0; c < nChan; ++c) {
    for (int b = 0; b < kNerveBins; ++b) {
      hists[c][b]->Write();
      histsFine[c][b]->Write();
    }
  }
  out->Write();
  out->Close();
  std::cout << "SCAN_DONE " << sys << " files=" << files.size()
            << " readEvents=" << static_cast<long long>(hEventCounts.GetBinContent(1))
            << " keptEvents=" << static_cast<long long>(hEventCounts.GetBinContent(2)) << std::endl;
  return 0;
}

} // namespace

int main(int argc, char** argv) {
  try {
    if (argc >= 2 && std::string(argv[1]) == "--scan") {
      return RunScan(argc, argv);
    }
    throw std::invalid_argument("Unknown mode; expected --scan");
  } catch (const std::exception& e) {
    std::cerr << "ERROR: " << e.what() << std::endl;
    return 1;
  }
}
