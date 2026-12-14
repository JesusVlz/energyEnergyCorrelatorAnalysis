#include "src/ConfigurationCard.h"
#include "src/EECAnalyzer.h"
#include "src/EECHistograms.h"
#include "src/MixingLookupTable.h"
#include "plotting/EECCard.h"
#include "plotting/EECUnfoldConfiguration.h"
#include "plotting/EECHistogramManager.h"
#include "plotting/SystematicUncertaintyOrganizer.h"

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMatrixD.h>
#include <TROOT.h>
#include <TRandom3.h>
#include <TTree.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void Require(bool cond, const std::string& msg) {
  if (!cond) throw std::runtime_error("FAIL: " + msg);
}

void WriteSyntheticOOForest(const std::string& path, UInt_t run, UInt_t lumi, ULong64_t startEvt, int nEvents, int mbBit) {
  TFile file(path.c_str(), "RECREATE");
  file.mkdir("hiEvtAnalyzer")->cd();
  TTree hiTree("HiTree", "HiTree");
  Float_t vz = 0.2f, hiHF = 50.0f, hfPlus = 25.0f, hfMinus = 25.0f, pthat = 50.0f, weight = 1.0f;
  Int_t hiBin = 20;
  UInt_t r = run, l = lumi;
  ULong64_t evt = startEvt;
  hiTree.Branch("vz", &vz, "vz/F");
  hiTree.Branch("hiBin", &hiBin, "hiBin/I");
  hiTree.Branch("hiHF", &hiHF, "hiHF/F");
  hiTree.Branch("hiHFPlus_pf", &hfPlus, "hiHFPlus_pf/F");
  hiTree.Branch("hiHFMinus_pf", &hfMinus, "hiHFMinus_pf/F");
  hiTree.Branch("run", &r, "run/i");
  hiTree.Branch("lumi", &l, "lumi/i");
  hiTree.Branch("evt", &evt, "evt/l");
  hiTree.Branch("pthat", &pthat, "pthat/F");
  hiTree.Branch("weight", &weight, "weight/F");

  file.cd();
  file.mkdir("hltanalysis")->cd();
  TTree hltTree("HltTree", "HLT");
  Int_t mbTrig = mbBit;
  hltTree.Branch("HLT_MinimumBiasHF_OR_BptxAND_v1", &mbTrig, "HLT_MinimumBiasHF_OR_BptxAND_v1/I");

  file.cd();
  file.mkdir("skimanalysis")->cd();
  TTree skimTree("HltTree", "Skim");
  Int_t pv = 1, hfCoinc = 1, pileup = 1, cluster = 1, hbhe = 1, beam = 1;
  skimTree.Branch("pprimaryVertexFilter", &pv, "pprimaryVertexFilter/I");
  skimTree.Branch("pOOprimaryVertexFilter", &pv, "pOOprimaryVertexFilter/I");
  skimTree.Branch("OOpfCoincFilterPF2Th4", &hfCoinc, "OOpfCoincFilterPF2Th4/I");
  skimTree.Branch("OOphfCoincFilterPF2Th4", &hfCoinc, "OOphfCoincFilterPF2Th4/I");
  skimTree.Branch("pclusterCompatibilityFilter", &cluster, "pclusterCompatibilityFilter/I");
  skimTree.Branch("HBHENoiseFilterResultRun2Loose", &hbhe, "HBHENoiseFilterResultRun2Loose/I");
  skimTree.Branch("pPAprimaryVertexFilter", &pv, "pPAprimaryVertexFilter/I");
  skimTree.Branch("pBeamScrapingFilter", &beam, "pBeamScrapingFilter/I");
  skimTree.Branch("pVertexFilterCutGplus", &pileup, "pVertexFilterCutGplus/I");
  skimTree.Branch("pileupVertexFilter", &pileup, "pileupVertexFilter/I");

  file.cd();
  file.mkdir("akCs4PFJetAnalyzer")->cd();
  TTree jetTree("t", "Jets");
  Int_t nref = 1;
  Float_t jtpt[4] = {95.0f, 0, 0, 0}, rawpt[4] = {90.0f, 0, 0, 0};
  Float_t jteta[4] = {0.1f, 0, 0, 0}, jtphi[4] = {0.5f, 0, 0, 0};
  Float_t wtaeta[4] = {0.1f, 0, 0, 0}, wtaphi[4] = {0.5f, 0, 0, 0};
  Float_t trackMax[4] = {20.0f, 0, 0, 0};
  Float_t chf[4] = {0.5f}, nhf[4] = {0.1f}, cef[4] = {0.1f}, nef[4] = {0.1f}, muf[4] = {0.0f};
  Int_t chm[4] = {5}, nhm[4] = {2}, cem[4] = {1}, nem[4] = {1}, mum[4] = {0};
  jetTree.Branch("nref", &nref, "nref/I");
  jetTree.Branch("jtpt", jtpt, "jtpt[nref]/F");
  jetTree.Branch("rawpt", rawpt, "rawpt[nref]/F");
  jetTree.Branch("jteta", jteta, "jteta[nref]/F");
  jetTree.Branch("jtphi", jtphi, "jtphi[nref]/F");
  jetTree.Branch("WTAeta", wtaeta, "WTAeta[nref]/F");
  jetTree.Branch("WTAphi", wtaphi, "WTAphi[nref]/F");
  jetTree.Branch("trackMax", trackMax, "trackMax[nref]/F");
  jetTree.Branch("jtPfCHF", chf, "jtPfCHF[nref]/F");
  jetTree.Branch("jtPfNHF", nhf, "jtPfNHF[nref]/F");
  jetTree.Branch("jtPfCEF", cef, "jtPfCEF[nref]/F");
  jetTree.Branch("jtPfNEF", nef, "jtPfNEF[nref]/F");
  jetTree.Branch("jtPfMUF", muf, "jtPfMUF[nref]/F");
  jetTree.Branch("jtPfCHM", chm, "jtPfCHM[nref]/I");
  jetTree.Branch("jtPfNHM", nhm, "jtPfNHM[nref]/I");
  jetTree.Branch("jtPfCEM", cem, "jtPfCEM[nref]/I");
  jetTree.Branch("jtPfNEM", nem, "jtPfNEM[nref]/I");
  jetTree.Branch("jtPfMUM", mum, "jtPfMUM[nref]/I");

  file.cd();
  file.mkdir("ppTrack")->cd();
  TTree trkTree("trackTree", "Tracks");
  Int_t nTrk = 3;
  Float_t trkPt[8] = {5.0f, 4.0f, 3.0f};
  Float_t trkEta[8] = {0.12f, 0.14f, 0.15f};
  Float_t trkPhi[8] = {0.52f, 0.56f, 1.90f};
  Float_t trkPtErr[8] = {0.02f, 0.02f, 0.02f};
  Float_t trkDz[8] = {0.0f, 0.0f, 0.0f}, trkDzErr[8] = {0.05f, 0.05f, 0.05f};
  Float_t trkDxy[8] = {0.0f, 0.0f, 0.0f}, trkDxyErr[8] = {0.05f, 0.05f, 0.05f};
  Bool_t highPurity[8] = {true, true, true};
  UChar_t trkNHit[8] = {14, 14, 14};
  UChar_t trkNPix[8] = {3, 3, 3};
  Float_t trkChi2[8] = {1.0f, 1.0f, 1.0f};
  UChar_t trkNdof[8] = {10, 10, 10};
  UChar_t trkNLayer[8] = {8, 8, 8};
  Float_t pfEcal[8] = {0.0f, 0.0f, 0.0f}, pfHcal[8] = {0.0f, 0.0f, 0.0f};
  Int_t trkCharge[8] = {1, -1, 1};
  trkTree.Branch("nTrk", &nTrk, "nTrk/I");
  trkTree.Branch("trkCharge", trkCharge, "trkCharge[nTrk]/I");
  trkTree.Branch("trkPt", trkPt, "trkPt[nTrk]/F");
  trkTree.Branch("trkEta", trkEta, "trkEta[nTrk]/F");
  trkTree.Branch("trkPhi", trkPhi, "trkPhi[nTrk]/F");
  trkTree.Branch("trkPtError", trkPtErr, "trkPtError[nTrk]/F");
  trkTree.Branch("trkDz1", trkDz, "trkDz1[nTrk]/F");
  trkTree.Branch("trkDzError1", trkDzErr, "trkDzError1[nTrk]/F");
  trkTree.Branch("trkDxy1", trkDxy, "trkDxy1[nTrk]/F");
  trkTree.Branch("trkDxyError1", trkDxyErr, "trkDxyError1[nTrk]/F");
  trkTree.Branch("highPurity", highPurity, "highPurity[nTrk]/O");
  trkTree.Branch("trkNHit", trkNHit, "trkNHit[nTrk]/b");
  trkTree.Branch("trkNPixelHit", trkNPix, "trkNPixelHit[nTrk]/b");
  trkTree.Branch("trkChi2", trkChi2, "trkChi2[nTrk]/F");
  trkTree.Branch("trkNdof", trkNdof, "trkNdof[nTrk]/b");
  trkTree.Branch("trkNLayer", trkNLayer, "trkNLayer[nTrk]/b");
  trkTree.Branch("pfEcal", pfEcal, "pfEcal[nTrk]/F");
  trkTree.Branch("pfHcal", pfHcal, "pfHcal[nTrk]/F");

  for (int i = 0; i < nEvents; ++i) {
    evt = startEvt + static_cast<ULong64_t>(i);
    vz = -1.0f + 0.5f * (i % 5);
    hiTree.Fill();
    hltTree.Fill();
    skimTree.Fill();
    jetTree.Fill();
    trkTree.Fill();
  }
  file.Write();
  file.Close();
}

} // namespace

int main() {
  TH1::AddDirectory(kFALSE);
  const auto tmpDir = std::filesystem::temp_directory_path() / "eec_preliminary_readiness_test";
  std::filesystem::create_directories(tmpDir);

  // 1. Test JER rejection and missing JES rejection on Run-3
  {
    auto writeModifiedCard = [&](const std::string& srcPath, const std::string& dstPath, const std::string& key, const std::string& val) {
      std::ifstream in(srcPath);
      std::ofstream out(dstPath);
      std::string line;
      while (std::getline(in, line)) {
        if (line.rfind(key + " ", 0) == 0) out << key << " " << val << "\n";
        else out << line << "\n";
      }
    };
    const std::string jerPath = (tmpDir / "card_jer3.input").string();
    writeModifiedCard("cards/R4/preliminary/OO_MC_R04_response_nominal.input", jerPath, "JetUncertainty", "3");
    ConfigurationCard cardJer(jerPath.c_str());
    bool threw = false;
    try {
      EECAnalyzer a({}, &cardJer, 1, 1, 0);
    } catch (const std::invalid_argument& e) {
      threw = std::string(e.what()).find("DEFERRED_BY_OWNER") != std::string::npos;
    }
    Require(threw, "JetUncertainty 3 on Run-3 must throw DEFERRED_BY_OWNER");

    const std::string jesPath = (tmpDir / "card_jes1.input").string();
    writeModifiedCard("cards/R4/preliminary/OO_MC_R04_response_nominal.input", jesPath, "JetUncertainty", "1");
    ConfigurationCard cardJesMissing(jesPath.c_str());
    threw = false;
    try {
      EECAnalyzer a({}, &cardJesMissing, 1, 1, 0);
    } catch (const std::invalid_argument& e) {
      threw = std::string(e.what()).find("NOT_EVALUATED") != std::string::npos;
    }
    Require(threw, "JetUncertainty 1 without Run3JetUncertaintyFile must throw NOT_EVALUATED");
  }

  // 2. Test pp donor-trigger eligibility, stale DonorPolicy rejection, physical deduplication, and bounded widening
  {
    MixingDonorRecord rec;
    rec.passEventCuts = true;
    rec.passMBTrigger = false;
    Require(!rec.IsEligible(9, false), "OO donor must fail without MB trigger");
    Require(!rec.IsEligible(11, false), "ppRef donor must fail without ZeroBias trigger");
    rec.passMBTrigger = true;
    Require(rec.IsEligible(11, false), "ppRef donor passes with ZeroBias trigger");

    MixingLookupTable table;
    MixingLookupConfig cfg;
    cfg.dataType = 11;
    cfg.vzCut = 15.0;
    cfg.triggerSelection = 1; // signal HardProbes
    cfg.donorTriggerSelection = 8; // donor ZeroBias
    cfg.donorPolicy = "v2_oo_mb_pp_zb";

    const std::string f1 = (tmpDir / "donor1.root").string();
    const std::string f2 = (tmpDir / "donor2.root").string();
    WriteSyntheticOOForest(f1, 1, 10, 1001, 4, 1);
    WriteSyntheticOOForest(f2, 1, 10, 1001, 4, 1); // duplicate physical events!
    table.SetFileMetadata({f1, f2}, {4, 4});

    for (int i = 0; i < 4; ++i) {
      MixingDonorRecord r1;
      r1.fileIndex = 0; r1.localEntry = i; r1.hasPhysicalId = true;
      r1.run = 1; r1.lumi = 10; r1.eventNumber = 1001 + i;
      r1.vz = -1.0 + 0.5 * i; r1.storedHiBin = 1;
      r1.passEventCuts = true; r1.passMBTrigger = true;
      table.AddRecord(r1);
      MixingDonorRecord r2 = r1;
      r2.fileIndex = 1;
      table.AddRecord(r2);
    }

    const std::string lookupPath = (tmpDir / "pp_test.lookup.tsv").string();
    table.WriteToFile(lookupPath, cfg);

    // Verify stale DonorPolicy rejection
    MixingLookupTable reloaded;
    std::string reject;
    MixingLookupConfig wrongDonorTrig = cfg;
    wrongDonorTrig.donorTriggerSelection = 1;
    Require(!reloaded.TryLoadFromFile(lookupPath, wrongDonorTrig, {f1, f2}, reject),
            "Incompatible DonorTriggerSelection must be rejected");
    Require(reloaded.TryLoadFromFile(lookupPath, cfg, {f1, f2}, reject),
            "Valid DonorPolicy lookup table must load: " + reject);

    reloaded.BuildIndex(MixingLookupTable::kMatchHiBin, false, 11, false, {0, 1}, {}, {}, {}, {});
    Require(reloaded.GetDuplicatePhysicalSkipped() == 4, "Expected 4 duplicate physical donor events skipped");
    Require(reloaded.GetEligibleActiveCount() == 4, "Expected 4 unique eligible donor events");

    TRandom3 rng(42);
    std::vector<Int_t> matched;
    Bool_t matchFailed = false;
    reloaded.FindMatchedDonors(matched, 2, 10.0, 1.0, 0.0, 9999, 0, 0, &rng, true, 1, 10, 0, &matchFailed);
    Require(matchFailed && matched.empty(), "Bounded widening step 0 must report matchFailed for vz=10.0");
    Require(reloaded.GetMatchedFailed() == 1, "Expected 1 failed match recorded");
  }

  // 3. Test covariance invariance under auxiliary-cone enablement (BackgroundMethods 0 vs 6)
  {
    const std::string sigFile = (tmpDir / "signal_cov.root").string();
    const std::string donorFile = (tmpDir / "donor_cov.root").string();
    const std::string donorList = (tmpDir / "donor_list.txt").string();
    WriteSyntheticOOForest(sigFile, 2, 1, 500, 3, 1);
    WriteSyntheticOOForest(donorFile, 2, 2, 600, 6, 1);
    {
      std::ofstream out(donorList);
      out << donorFile << "\n";
    }

    auto runCase = [&](int bgMethod) {
      const std::string tmpCardPath = (tmpDir / ("card_bg_" + std::to_string(bgMethod) + ".input")).string();
      {
        std::ifstream in("cards/R4/preliminary/OO_Data_R04_preliminary.input");
        std::ofstream out(tmpCardPath);
        std::string line;
        while (std::getline(in, line)) {
          if (line.rfind("MixingFileList ", 0) == 0) out << "MixingFileList " << donorList << "\n";
          else if (line.rfind("BackgroundMethods ", 0) == 0) out << "BackgroundMethods " << bgMethod << "\n";
          else if (line.rfind("ApplyJetVeto ", 0) == 0) out << "ApplyJetVeto 0\n";
          else if (line.rfind("TriggerSelection ", 0) == 0) out << "TriggerSelection 0\n";
          else if (line.rfind("FilledHistograms ", 0) == 0) out << "FilledHistograms 16\n";
          else out << line << "\n";
        }
        out << "MixingMaxOpenFiles 0\n";
      }
      ConfigurationCard c(tmpCardPath.c_str());
      EECAnalyzer ana({sigFile.c_str()}, &c, 1, 1, 0);
      ana.RunAnalysis();
      auto* hCov = (THnSparseD*)ana.GetHistograms()->fhJetPtUnfoldingCovariance->Clone(Form("cov_%d", bgMethod));
      return std::unique_ptr<THnSparseD>(hCov);
    };

    auto cov0 = runCase(0);
    auto cov6 = runCase(6);
    Require(cov0->GetEntries() > 0, "Expected nonempty covariance entries");
    Require(std::abs(cov0->GetEntries() - cov6->GetEntries()) < 1e-9,
            "Same-jet covariance entries must be invariant under BackgroundMethods 0 vs 6");
  }

  // 4. Test unit-area normalization covariance propagation & SystematicUncertaintyOrganizer Run-3 statuses
  {
    const double edges[4] = {0.0, 0.1, 0.2, 0.4};
    TH1D unfolded("u", "u", 3, edges);
    TH1D bg("b", "b", 3, edges);
    TH1D norm("n", "n", 3, edges);
    unfolded.SetBinContent(1, 10.0); unfolded.SetBinContent(2, 20.0); unfolded.SetBinContent(3, 5.0);
    bg.SetBinContent(1, 2.0); bg.SetBinContent(2, 4.0); bg.SetBinContent(3, 1.0);
    TMatrixD covU(3, 3), covB(3, 3), covN(3, 3);
    covU.Zero(); covB.Zero();
    covU(0, 0) = 1.0; covU(1, 1) = 4.0; covU(2, 2) = 0.25;
    covB(0, 0) = 0.25; covB(1, 1) = 1.0; covB(2, 2) = 0.05;
    EECHistogramManager::PropagateCovarianceSubtractionAndNormalization(&unfolded, &covU, &bg, &covB, &norm, &covN, 0.0, 0.4);
    const double integralCheck = norm.Integral("width");
    Require(std::abs(integralCheck - 1.0) < 1e-12, "Normalized distribution integral must be 1.0");
    Require(covN(0, 1) < 0.0, "Unit-area normalization must induce negative off-diagonal correlation");

    SystematicUncertaintyOrganizer org;
    org.ConfigureRun3PreliminaryStatus();
    Require(org.GetSourceStatus(SystematicUncertaintyOrganizer::kJetEnergyResolution) ==
            SystematicUncertaintyOrganizer::kStatusEvaluatedData,
            "JER must be EVALUATED_DATA");
    Require(org.GetSourceStatus(SystematicUncertaintyOrganizer::kTrackSelection) ==
            SystematicUncertaintyOrganizer::kStatusEvaluatedData,
            "TrackSelection must be EVALUATED_DATA");
    Require(std::string(org.GetUncertaintyAxisName(SystematicUncertaintyOrganizer::kAll).Data()) == "all",
            "kAll axis name must be 'all'");
  }

  // 5. Test exported OO and staged pp response compatibility with preliminary data cards
  {
    auto checkResponse = [&](const char* cardPath, const char* respPath, int power, const char* label) {
      if (!std::filesystem::exists(respPath)) return;
      const std::string cardRoot = (tmpDir / (std::string("card_") + label + ".root")).string();
      {
        ConfigurationCard cfg(cardPath);
        TFile fOut(cardRoot.c_str(), "RECREATE");
        cfg.WriteCard(&fOut);
        fOut.Close();
      }
      TFile fIn(cardRoot.c_str(), "READ");
      EECCard eecCard(&fIn);
      EECUnfoldConfiguration unfoldCfg(&eecCard, 0, 0, power, respPath, 4);
      Require(unfoldCfg.GetResponseFileName() == respPath,
              std::string("Response validation failed for ") + label);
    };
    checkResponse("cards/R4/preliminary/OO_Data_R04_preliminary.input",
                  "projected/OOMC/exported_preliminary/all/n1_processed.root", 1, "OO_n1");
    checkResponse("cards/R4/preliminary/OO_Data_R04_preliminary.input",
                  "projected/OOMC/exported_preliminary/all/n2_processed.root", 2, "OO_n2");
    checkResponse("cards/R4/preliminary/pp_Data_R04_preliminary.input",
                  "projected/ppMC/exported_preliminary/all/n1_processed.root", 1, "pp_n1");
    checkResponse("cards/R4/preliminary/pp_Data_R04_preliminary.input",
                  "projected/ppMC/exported_preliminary/all/n2_processed.root", 2, "pp_n2");
  }

  std::filesystem::remove_all(tmpDir);
  std::cout << "PASS: All Run-3 preliminary readiness regressions verified." << std::endl;
  return 0;
}
