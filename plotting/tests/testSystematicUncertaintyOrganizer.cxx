/* Build from the repository root with:
 * g++ $(root-config --cflags) -Iplotting plotting/tests/testSystematicUncertaintyOrganizer.cxx
 *   plotting/SystematicUncertaintyOrganizer.cxx plotting/EECCard.cxx
 *   $(root-config --libs) -o /tmp/testSystematicUncertaintyOrganizer
 * (Join the compiler command onto one line.)
 */

#include "SystematicUncertaintyOrganizer.h"
#include "EECBackgroundScale.h"

#include <TMemFile.h>
#include <TVectorT.h>

#include <iostream>
#include <stdexcept>
#include <string>

namespace {

void Require(bool condition, const char* message){
  if(!condition) throw std::runtime_error(message);
}

void WriteSingleBinCard(TMemFile& file, float dataType = 0.0f, float mcCorrType = -100.0f){
  file.mkdir("JCard")->cd();
  TVectorT<float> value(1, 1);
  value[1] = 0;
  const char* entries[] = {
    "DataType", "McCorrelationType", "FirstUnfoldedCentralityBin",
    "LastUnfoldedCentralityBin", "FirstUnfoldedJetPtBin", "LastUnfoldedJetPtBin",
    "FirstUnfoldedTrackPtBin", "LastUnfoldedTrackPtBin"
  };
  for(const char* entry : entries){
    if(std::string(entry) == "DataType") value[1] = dataType;
    else if(std::string(entry) == "McCorrelationType") value[1] = mcCorrType;
    else value[1] = 0.0f;
    value.Write(entry);
  }
  file.cd();
}

void CheckMissingInput(){
  TMemFile file("missing_uncertainties.root", "RECREATE");
  WriteSingleBinCard(file);

  bool rejected = false;
  try {
    SystematicUncertaintyOrganizer organizer(&file);
  } catch(const std::runtime_error& error){
    const std::string message = error.what();
    rejected = message.find("no systematic uncertainty histograms") != std::string::npos &&
               message.find(file.GetName()) != std::string::npos &&
               message.find("C[0,0], J[0,0], T[0,0]") != std::string::npos;
  }
  Require(rejected, "Missing uncertainty histograms must report an explicit input error");
}

void CheckPartialInput(){
  TMemFile file("partial_uncertainties.root", "RECREATE");
  WriteSingleBinCard(file);

  const double edges[] = {0.01, 0.05, 0.2, 0.4};
  TH1D reference("systematicUncertainty_jetEnergyResolution_C0J0T0", "", 3, edges);
  reference.SetDirectory(nullptr);
  for(int bin = 1; bin <= reference.GetNbinsX(); ++bin){
    reference.SetBinContent(bin, 10. * bin);
    reference.SetBinError(bin, 0.1 * bin);
  }
  reference.Write();

  SystematicUncertaintyOrganizer organizer(&file);
  for(int source = 0; source < organizer.GetNUncertaintySources(); ++source){
    TH1D* histogram = organizer.GetSystematicUncertainty(0, 0, 0, source);
    Require(histogram != nullptr, "A missing source must receive a fallback histogram");
    Require(histogram->GetNbinsX() == reference.GetNbinsX(), "Fallback must retain the reference bin count");
    for(int bin = 1; bin <= reference.GetNbinsX(); ++bin){
      Require(histogram->GetBinLowEdge(bin) == reference.GetBinLowEdge(bin), "Fallback must retain bin edges");
      Require(histogram->GetBinWidth(bin) == reference.GetBinWidth(bin), "Fallback must retain bin widths");
      Require(histogram->GetBinContent(bin) == reference.GetBinContent(bin), "Fallback must retain central values");
      const double expectedError = source == SystematicUncertaintyOrganizer::kJetEnergyResolution ? reference.GetBinError(bin) : 0.;
      Require(histogram->GetBinError(bin) == expectedError, "Existing errors must remain and missing-source errors must be zero");
    }
  }
}

void CheckRun3PreSubtractionAndHolderFiltering(){
  // Test Run-3 OO (DataType = 9) and Run-3 ppRef (DataType = 11) 3-tier filtering in CombineUncertaintySources
  const double edges[] = {0.01, 0.05, 0.2, 0.4};
  auto buildTestFile = [&](TMemFile& file, float dt){
    WriteSingleBinCard(file, dt);
    auto writeH = [&](const char* name, double errScale){
      TH1D h(name, "", 3, edges);
      h.SetDirectory(nullptr);
      for(int bin = 1; bin <= 3; ++bin){
        h.SetBinContent(bin, 1.0);
        h.SetBinError(bin, errScale * bin);
      }
      h.Write();
    };
    writeH("systematicUncertainty_unfoldingTruth_C0J0T0", 0.3);
    writeH("systematicUncertainty_backgroundSubtraction_C0J0T0", 0.4);
    writeH("systematicUncertainty_centralityShift_C0J0T0", 1.2);
    writeH("systematicUncertainty_monteCarloStatistics_C0J0T0", 0.3);
    writeH("systematicUncertainty_trackEfficiency_C0J0T0", 0.4);
    writeH("systematicUncertainty_trackPairEfficiency_C0J0T0", 1.2);
    // Inject non-zero errors into Tier-B holders (JES, JER, trackSelection) to prove CombineUncertaintySources excludes fIsRelevant == false
    writeH("systematicUncertainty_jetEnergyCorrection_C0J0T0", 9.9);
    writeH("systematicUncertainty_jetEnergyResolution_C0J0T0", 7.7);
    writeH("systematicUncertainty_trackSelection_C0J0T0", 8.8);
    writeH("systematicUncertainty_all_C0J0T0", 0.0);
  };

  {
    TMemFile ooFile("run3_oo_holders.root", "RECREATE");
    buildTestFile(ooFile, 9.0f);
    SystematicUncertaintyOrganizer ooOrg(&ooFile);
    Require(ooOrg.GetIsHeavyIonSystem(), "DataType 9 (OO) must be detected as heavy-ion system");
    Require(!ooOrg.GetSystematicUncertaintyRelevancyForPbPb(SystematicUncertaintyOrganizer::kSignalToBackgroundRatio),
            "kSignalToBackgroundRatio must be disabled in Run-3 PRE mode");
    Require(ooOrg.GetSystematicUncertaintyGroup(SystematicUncertaintyOrganizer::kBackgroundSubtraction) ==
            SystematicUncertaintyOrganizer::kCorrelatedInDeltaR,
            "kBackgroundSubtraction must be grouped as kCorrelatedInDeltaR");
    Require(ooOrg.GetSystematicUncertaintyGroup(SystematicUncertaintyOrganizer::kCentralityShift) ==
            SystematicUncertaintyOrganizer::kCorrelatedInDeltaR,
            "OO kCentralityShift must be grouped as kCorrelatedInDeltaR");
    Require(ooOrg.GetSystematicUncertaintyGroup(SystematicUncertaintyOrganizer::kTrackPairEfficiency) ==
            SystematicUncertaintyOrganizer::kUncorrelatedInDeltaR,
            "OO kTrackPairEfficiency must be grouped as kUncorrelatedInDeltaR");
    Require(ooOrg.GetSystematicUncertaintyGroup(SystematicUncertaintyOrganizer::kSignalToBackgroundRatio) ==
            SystematicUncertaintyOrganizer::kSkipped,
            "kSignalToBackgroundRatio must be kSkipped in Run-3 PRE mode");

    TH1D* corr = ooOrg.GetCorrelatedSystematicUncertainty(0, 0, 0);
    TH1D* uncorr = ooOrg.GetUncorrelatedSystematicUncertainty(0, 0, 0);
    TH1D* tot = ooOrg.GetTotalCombinedSystematicUncertainty(0, 0, 0);
    for(int bin = 1; bin <= 3; ++bin){
      // OO active correlated: unfoldingTruth (0.3) (+) backgroundSubtraction (0.4) (+) centralityShift (1.2) = 1.3 (JES 9.9 & JER 7.7 holders excluded!)
      Require(TMath::Abs(corr->GetBinError(bin) - 1.3 * bin) < 1e-12,
              "OO correlated uncertainty must include unfoldingTruth+backgroundSubtraction+centralityShift and exclude JES/JER holders");
      // OO active uncorrelated: monteCarloStatistics (0.3) (+) trackEfficiency (0.4) (+) trackPairEfficiency (1.2) = 1.3 (trackSelection 8.8 holder excluded!)
      Require(TMath::Abs(uncorr->GetBinError(bin) - 1.3 * bin) < 1e-12,
              "OO uncorrelated uncertainty must include monteCarloStatistics+trackEfficiency+trackPairEfficiency and exclude trackSelection holder");
      Require(TMath::Abs(tot->GetBinError(bin) - TMath::Sqrt(1.3 * 1.3 + 1.3 * 1.3) * bin) < 1e-12,
              "OO total combined uncertainty must equal sqrt(corr^2 + uncorr^2) of relevant Tier-A sources");
    }

    EECCard ooCard(&ooFile);
    EECBackgroundScale bgScale(&ooCard, 0);
    bool threwRun2Scale = false;
    try {
      bgScale.GetEECBackgroundScale({0.0, 30.0}, {120.0, 140.0}, 1.0, true);
    } catch(const std::runtime_error&) {
      threwRun2Scale = true;
    }
    Require(threwRun2Scale, "EECBackgroundScale must throw if queried in Run-3 OO/ppRef mode");
  }

  {
    TMemFile ppFile("run3_pp_holders.root", "RECREATE");
    buildTestFile(ppFile, 11.0f);
    SystematicUncertaintyOrganizer ppOrg(&ppFile);
    Require(!ppOrg.GetIsHeavyIonSystem(), "DataType 11 (ppRef) must be detected as pp system");
    Require(ppOrg.GetSourceStatus(SystematicUncertaintyOrganizer::kBackgroundSubtraction) ==
            SystematicUncertaintyOrganizer::kStatusPlaceholderPendingRun3,
            "ppRef kBackgroundSubtraction must be PLACEHOLDER_PENDING_RUN3_INPUT");
    Require(ppOrg.GetSourceStatus(SystematicUncertaintyOrganizer::kTrackPairEfficiency) ==
            SystematicUncertaintyOrganizer::kStatusPlaceholderPendingRun3,
            "ppRef kTrackPairEfficiency must be PLACEHOLDER_PENDING_RUN3_INPUT");
    Require(ppOrg.GetSystematicUncertaintyGroup(SystematicUncertaintyOrganizer::kCentralityShift) ==
            SystematicUncertaintyOrganizer::kSkipped,
            "ppRef kCentralityShift must be kSkipped");
    Require(!ppOrg.GetSystematicUncertaintyRelevancyForPp(SystematicUncertaintyOrganizer::kBackgroundSubtraction),
            "ppRef kBackgroundSubtraction must have fIsRelevant[0] == false while in 0% holder");
    Require(!ppOrg.GetSystematicUncertaintyRelevancyForPp(SystematicUncertaintyOrganizer::kTrackPairEfficiency),
            "ppRef kTrackPairEfficiency must have fIsRelevant[0] == false while in 0% holder");

    TH1D* corr = ppOrg.GetCorrelatedSystematicUncertainty(0, 0, 0);
    TH1D* uncorr = ppOrg.GetUncorrelatedSystematicUncertainty(0, 0, 0);
    for(int bin = 1; bin <= 3; ++bin){
      // ppRef active correlated: unfoldingTruth (0.3) only (backgroundSubtraction 0.4, centralityShift 1.2, JES 9.9, JER 7.7 excluded!)
      Require(TMath::Abs(corr->GetBinError(bin) - 0.3 * bin) < 1e-12,
              "ppRef correlated uncertainty must exclude kBackgroundSubtraction and kCentralityShift");
      // ppRef active uncorrelated: monteCarloStatistics (0.3) (+) trackEfficiency (0.4) = 0.5 (trackPairEfficiency 1.2 holder & trackSelection 8.8 holder excluded!)
      Require(TMath::Abs(uncorr->GetBinError(bin) - 0.5 * bin) < 1e-12,
              "ppRef uncorrelated uncertainty must include monteCarloStatistics+trackEfficiency and exclude kTrackPairEfficiency holder");
    }
  }
}

void CheckAxisNamesAndRun3StatusSync(){
  SystematicUncertaintyOrganizer organizer;
  const char* expectedAxisNames[] = {
    "JER", "JEC", "unfold truth", "unfold iter", "track selection", "track eff",
    "pair eff", "bg sub", "sig-to-bg ratio", "cent shift", "unfold stats", "MC non-closure", "all"
  };
  Require(organizer.GetNUncertaintySources() == 13, "Expected 13 uncertainty source slots including kAll");
  for(int i = 0; i < organizer.GetNUncertaintySources(); ++i){
    Require(std::string(organizer.GetUncertaintyAxisName(i).Data()) == expectedAxisNames[i],
            "Uncertainty axis name mismatch (check for missing comma in SystematicUncertaintyOrganizer.h)");
  }

  // OO status verification (7 active Tier-A sources, 3 Tier-B holders, 2 Tier-C skipped/validated)
  organizer.SetIsHeavyIonSystem(true);
  organizer.ConfigureRun3PreliminaryStatus();

  const int tierA_OO[] = {
    SystematicUncertaintyOrganizer::kUnfoldingTruth,
    SystematicUncertaintyOrganizer::kUnfoldingIterations,
    SystematicUncertaintyOrganizer::kSingleTrackEfficiency,
    SystematicUncertaintyOrganizer::kTrackPairEfficiency,
    SystematicUncertaintyOrganizer::kBackgroundSubtraction,
    SystematicUncertaintyOrganizer::kCentralityShift,
    SystematicUncertaintyOrganizer::kMonteCarloStatistics
  };
  for(int src : tierA_OO){
    Require(organizer.GetSourceStatus(src) == SystematicUncertaintyOrganizer::kStatusEvaluatedData,
            "OO Tier-A source must be kStatusEvaluatedData");
    Require(std::string(organizer.GetSourceStatusString(src).Data()) == "EVALUATED_DATA",
            "OO Tier-A status string must be EVALUATED_DATA");
    Require(organizer.GetSystematicUncertaintyRelevancyForPbPb(src),
            "OO Tier-A source must have fIsRelevant[1] == true");
  }

  // Only 3 Tier-B holders remain in OO: JES, JER, trackSelection
  const int tierB_OO[] = {
    SystematicUncertaintyOrganizer::kJetEnergyResolution,
    SystematicUncertaintyOrganizer::kJetEnergyScale,
    SystematicUncertaintyOrganizer::kTrackSelection
  };
  for(int src : tierB_OO){
    Require(organizer.GetSourceStatus(src) == SystematicUncertaintyOrganizer::kStatusPlaceholderPendingRun3,
            "OO Tier-B holder source must be kStatusPlaceholderPendingRun3");
    Require(std::string(organizer.GetSourceStatusString(src).Data()) == "PLACEHOLDER_PENDING_RUN3_INPUT",
            "OO Tier-B holder status string must be PLACEHOLDER_PENDING_RUN3_INPUT");
    Require(!organizer.GetSystematicUncertaintyRelevancyForPp(src) &&
            !organizer.GetSystematicUncertaintyRelevancyForPbPb(src),
            "OO Tier-B holder source must have fIsRelevant == false");
  }

  Require(organizer.GetSystematicUncertaintyGroup(SystematicUncertaintyOrganizer::kSingleTrackEfficiency) ==
          SystematicUncertaintyOrganizer::kUncorrelatedInDeltaR,
          "Run-3 kSingleTrackEfficiency must be grouped as kUncorrelatedInDeltaR");

  // ppRef status verification (4 active Tier-A, 5 Tier-B holders, kCentralityShift kSkipped)
  organizer.SetIsHeavyIonSystem(false);
  organizer.ConfigureRun3PreliminaryStatus();
  Require(organizer.GetSystematicUncertaintyRelevancyForPp(SystematicUncertaintyOrganizer::kSingleTrackEfficiency),
          "pp kSingleTrackEfficiency must have fIsRelevant[0] == true");
  Require(organizer.GetSourceStatus(SystematicUncertaintyOrganizer::kTrackPairEfficiency) ==
          SystematicUncertaintyOrganizer::kStatusPlaceholderPendingRun3,
          "pp kTrackPairEfficiency must be PLACEHOLDER_PENDING_RUN3_INPUT");
  Require(organizer.GetSourceStatus(SystematicUncertaintyOrganizer::kBackgroundSubtraction) ==
          SystematicUncertaintyOrganizer::kStatusPlaceholderPendingRun3,
          "pp kBackgroundSubtraction must be PLACEHOLDER_PENDING_RUN3_INPUT");
  Require(organizer.GetSystematicUncertaintyGroup(SystematicUncertaintyOrganizer::kCentralityShift) ==
          SystematicUncertaintyOrganizer::kSkipped,
          "pp kCentralityShift must be kSkipped");
  Require(!organizer.GetSystematicUncertaintyRelevancyForPp(SystematicUncertaintyOrganizer::kBackgroundSubtraction) &&
          !organizer.GetSystematicUncertaintyRelevancyForPp(SystematicUncertaintyOrganizer::kTrackPairEfficiency) &&
          !organizer.GetSystematicUncertaintyRelevancyForPp(SystematicUncertaintyOrganizer::kCentralityShift),
          "pp kBackgroundSubtraction, kTrackPairEfficiency, and kCentralityShift must have fIsRelevant[0] == false");

  // Tier C: kSignalToBackgroundRatio, kMonteCarloNonClosure -> kSkipped & fIsRelevant == false
  const int tierC[] = {
    SystematicUncertaintyOrganizer::kSignalToBackgroundRatio,
    SystematicUncertaintyOrganizer::kMonteCarloNonClosure
  };
  for(int src : tierC){
    Require(organizer.GetSystematicUncertaintyGroup(src) == SystematicUncertaintyOrganizer::kSkipped,
            "Tier-C source must have group kSkipped in Run-3 PRE mode");
    Require(!organizer.GetSystematicUncertaintyRelevancyForPp(src) &&
            !organizer.GetSystematicUncertaintyRelevancyForPbPb(src),
            "Tier-C source must have fIsRelevant == false");
  }
}

} // namespace

int main(){
  try {
    CheckMissingInput();
    CheckPartialInput();
    CheckRun3PreSubtractionAndHolderFiltering();
    CheckAxisNamesAndRun3StatusSync();
  } catch(const std::exception& error){
    std::cerr << error.what() << std::endl;
    return 1;
  }
  std::cout << "SystematicUncertaintyOrganizer regression checks passed" << std::endl;
  return 0;
}
