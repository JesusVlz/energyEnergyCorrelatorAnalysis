/* Build from the repository root with:
 * g++ $(root-config --cflags) -Iplotting plotting/tests/testSystematicUncertaintyOrganizer.cxx
 *   plotting/SystematicUncertaintyOrganizer.cxx plotting/EECCard.cxx
 *   $(root-config --libs) -o /tmp/testSystematicUncertaintyOrganizer
 * (Join the compiler command onto one line.)
 */

#include "SystematicUncertaintyOrganizer.h"

#include <TMemFile.h>
#include <TVectorT.h>

#include <iostream>
#include <stdexcept>
#include <string>

namespace {

void Require(bool condition, const char* message){
  if(!condition) throw std::runtime_error(message);
}

void WriteSingleBinCard(TMemFile& file){
  file.mkdir("JCard")->cd();
  TVectorT<float> value(1, 1);
  value[1] = 0;
  const char* entries[] = {
    "DataType", "McCorrelationType", "FirstUnfoldedCentralityBin",
    "LastUnfoldedCentralityBin", "FirstUnfoldedJetPtBin", "LastUnfoldedJetPtBin",
    "FirstUnfoldedTrackPtBin", "LastUnfoldedTrackPtBin"
  };
  for(const char* entry : entries) value.Write(entry);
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

void CheckRun3PreSubtractionAndBackgroundGroup(){
  TMemFile file("pre_mode_grouping.root", "RECREATE");
  WriteSingleBinCard(file);

  const double edges[] = {0.01, 0.05, 0.2, 0.4};
  TH1D bgHist("systematicUncertainty_backgroundSubtraction_C0J0T0", "", 3, edges);
  TH1D trkHist("systematicUncertainty_trackPairEfficiency_C0J0T0", "", 3, edges);
  TH1D allHist("systematicUncertainty_all_C0J0T0", "", 3, edges);
  bgHist.SetDirectory(nullptr);
  trkHist.SetDirectory(nullptr);
  allHist.SetDirectory(nullptr);
  for(int bin = 1; bin <= 3; ++bin){
    bgHist.SetBinContent(bin, 1.0);
    bgHist.SetBinError(bin, 0.3 * bin);
    trkHist.SetBinContent(bin, 1.0);
    trkHist.SetBinError(bin, 0.4 * bin);
    allHist.SetBinContent(bin, 1.0);
    allHist.SetBinError(bin, 0.5 * bin);
  }
  bgHist.Write();
  trkHist.Write();
  allHist.Write();

  SystematicUncertaintyOrganizer organizer(&file);
  Require(!organizer.GetSystematicUncertaintyRelevancyForPp(SystematicUncertaintyOrganizer::kSignalToBackgroundRatio),
          "kSignalToBackgroundRatio must be disabled for pp");
  Require(!organizer.GetSystematicUncertaintyRelevancyForPbPb(SystematicUncertaintyOrganizer::kSignalToBackgroundRatio),
          "kSignalToBackgroundRatio must be disabled by default in Run-3 PRE subtraction mode");
  Require(organizer.GetSystematicUncertaintyGroup(SystematicUncertaintyOrganizer::kBackgroundSubtraction) ==
          SystematicUncertaintyOrganizer::kCorrelatedInDeltaR,
          "kBackgroundSubtraction must be grouped as kCorrelatedInDeltaR");

  TH1D* corr = organizer.GetCorrelatedSystematicUncertainty(0, 0, 0);
  TH1D* uncorr = organizer.GetUncorrelatedSystematicUncertainty(0, 0, 0);
  for(int bin = 1; bin <= 3; ++bin){
    Require(TMath::Abs(corr->GetBinError(bin) - 0.3 * bin) < 1e-12,
            "kBackgroundSubtraction must enter GetCorrelatedSystematicUncertainty");
    Require(TMath::Abs(uncorr->GetBinError(bin) - 0.4 * bin) < 1e-12,
            "kTrackPairEfficiency must remain in GetUncorrelatedSystematicUncertainty");
  }

  organizer.SetPreUnfoldingSubtractionMode(false);
  Require(organizer.GetSystematicUncertaintyRelevancyForPbPb(SystematicUncertaintyOrganizer::kSignalToBackgroundRatio),
          "Legacy POST mode toggle must re-enable kSignalToBackgroundRatio for HI");
  organizer.SetPreUnfoldingSubtractionMode(true);
  Require(!organizer.GetSystematicUncertaintyRelevancyForPbPb(SystematicUncertaintyOrganizer::kSignalToBackgroundRatio),
          "PRE mode toggle must disable kSignalToBackgroundRatio for HI");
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

  organizer.ConfigureRun3PreliminaryStatus();
  Require(organizer.GetSourceStatus(SystematicUncertaintyOrganizer::kJetEnergyResolution) ==
          SystematicUncertaintyOrganizer::kStatusEvaluatedData,
          "kJetEnergyResolution must be EVALUATED_DATA in ConfigureRun3PreliminaryStatus");
  Require(organizer.GetSourceStatus(SystematicUncertaintyOrganizer::kTrackSelection) ==
          SystematicUncertaintyOrganizer::kStatusEvaluatedData,
          "kTrackSelection must be EVALUATED_DATA in ConfigureRun3PreliminaryStatus");
  Require(organizer.GetSystematicUncertaintyRelevancyForPp(SystematicUncertaintyOrganizer::kJetEnergyResolution) &&
          organizer.GetSystematicUncertaintyRelevancyForPbPb(SystematicUncertaintyOrganizer::kJetEnergyResolution),
          "kJetEnergyResolution must remain relevant for both pp and HI");
  Require(organizer.GetSystematicUncertaintyRelevancyForPp(SystematicUncertaintyOrganizer::kTrackSelection) &&
          organizer.GetSystematicUncertaintyRelevancyForPbPb(SystematicUncertaintyOrganizer::kTrackSelection),
          "kTrackSelection must remain relevant for both pp and HI");
  Require(!organizer.GetSystematicUncertaintyRelevancyForPbPb(SystematicUncertaintyOrganizer::kSignalToBackgroundRatio),
          "kSignalToBackgroundRatio must remain disabled in PRE mode");
}

} // namespace

int main(){
  try {
    CheckMissingInput();
    CheckPartialInput();
    CheckRun3PreSubtractionAndBackgroundGroup();
    CheckAxisNamesAndRun3StatusSync();
  } catch(const std::exception& error){
    std::cerr << error.what() << std::endl;
    return 1;
  }
  std::cout << "SystematicUncertaintyOrganizer regression checks passed" << std::endl;
  return 0;
}
