/*
 * Implementation of the EECUnfoldConfiguration class
 */

// Own includes
#include "EECUnfoldConfiguration.h"
#include "EECPreSubtractionContract.h"
#include <TDirectory.h>
#include <TFile.h>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>

namespace {
const double kMetadataTolerance = 1e-4;

const TVectorT<float>& RequireVector(const TVectorT<float>* value, const char* name, bool edges = false){
  if(!value || value->GetLwb() != 1 || value->GetNoElements() < (edges ? 2 : 1))
    throw std::invalid_argument(std::string("Unfolding metadata: missing or malformed ")+name);
  for(int i=1; i<=value->GetNoElements(); ++i){
    if(!std::isfinite((*value)[i]) || (edges && i>1 && !((*value)[i] > (*value)[i-1])))
      throw std::invalid_argument(std::string("Unfolding metadata: nonfinite or unordered ")+name);
  }
  return *value;
}

double Scalar(const TVectorT<float>* value, const char* name){
  const auto& vector = RequireVector(value, name);
  if(vector.GetNoElements() != 1)
    throw std::invalid_argument(std::string("Unfolding metadata: expected scalar ")+name);
  return vector[1];
}

int Integer(const TVectorT<float>* value, const char* name, int low, int high){
  const double result = Scalar(value, name);
  if(result != std::floor(result) || result < low || result > high)
    throw std::invalid_argument(std::string("Unfolding metadata: invalid ")+name);
  return static_cast<int>(result);
}

void ValidateResponse(const EECCard& data, const TString& path, int power){
  TDirectory::TContext context;
  std::unique_ptr<TFile> file(TFile::Open(path, "READ"));
  if(!file || file->IsZombie())
    throw std::invalid_argument("Explicit unfolding response cannot be opened: "+std::string(path.Data()));
  const auto responseEntry = [&](const char* name){
    return dynamic_cast<TVectorT<float>*>(file->Get((std::string("JCard/")+name).c_str()));
  };
  const int dataType = Integer(data.GetCardEntry(EECCard::kDataType), "data DataType", 0, 12);
  const int responseType = Integer(responseEntry("DataType"), "response DataType", 0, 12);
  const int matchingMC[] = {2,3,2,3,7,8,7,7,8,10,10,12,12};
  if(responseType != matchingMC[dataType])
    throw std::invalid_argument("Explicit unfolding response must be MC from the same collision system");
  // Response filling uses generator particles independently of the accompanying
  // EEC correlation mode. Every defined mode is valid metadata; unknown modes fail.
  Integer(responseEntry("McCorrelationType"), "response McCorrelationType", 0, 3);
  if(const auto* respSubCut = responseEntry("UnfoldingResponseSubeventCut")){
    Integer(respSubCut, "response UnfoldingResponseSubeventCut", 0, 2);
  }
  if(const auto* outlierFlag = responseEntry("RejectEmbeddedOutlierJets")){
    Integer(outlierFlag, "response RejectEmbeddedOutlierJets", 0, 1);
  }
  for(const auto& setting : {std::make_pair(EECCard::kJetType, "JetType"),
                            std::make_pair(EECCard::kJetAxis, "JetAxis")}){
    const int maximum = setting.first == EECCard::kJetAxis ? 1 : 3;
    if(Integer(data.GetCardEntry(setting.first), setting.second, 0, maximum) !=
       Integer(responseEntry(setting.second), setting.second, 0, maximum))
      throw std::invalid_argument(std::string("Explicit unfolding response has incompatible ")+setting.second);
  }
  const double dataRadius = Scalar(data.GetCardEntry(EECCard::kJetRadius), "data JetRadius");
  const double responseRadius = Scalar(responseEntry("JetRadius"), "response JetRadius");
  if(dataRadius <= 0 || responseRadius <= 0 || std::abs(dataRadius-responseRadius) > kMetadataTolerance)
    throw std::invalid_argument("Explicit unfolding response has incompatible JetRadius");
  for(const auto* powers : {data.GetCardEntry(EECCard::kWeightExponent),
                            static_cast<const TVectorT<float>*>(responseEntry("WeightExponent"))}){
    const auto& values = RequireVector(powers, "WeightExponent");
    bool found = false;
    for(int i=1; i<=values.GetNoElements(); ++i) found |= std::abs(values[i]-power) < kMetadataTolerance;
    if(!found) throw std::invalid_argument("Explicit unfolding response or input lacks the requested WeightExponent");
  }
  for(const auto& setting : {std::make_pair(EECCard::kCentralityBinEdges, "CentralityBinEdges"),
                            std::make_pair(EECCard::kJetPtBinEdgesEEC, "JetPtBinEdgesEEC"),
                            std::make_pair(EECCard::kTrackPtBinEdgesEEC, "TrackPtBinEdgesEEC")}){
    const auto& expected = RequireVector(data.GetCardEntry(setting.first), setting.second, true);
    const auto& actual = RequireVector(responseEntry(setting.second), setting.second, true);
    if(expected.GetNoElements() != actual.GetNoElements())
      throw std::invalid_argument(std::string("Explicit unfolding response has incompatible ")+setting.second);
    for(int i=1; i<=expected.GetNoElements(); ++i)
      if(std::abs(expected[i]-actual[i]) > kMetadataTolerance)
        throw std::invalid_argument(std::string("Explicit unfolding response has incompatible ")+setting.second);
  }
  for(const char* name : {"jetPtUnfoldingMeasured", "jetPtUnfoldingTruth", "jetPtUnfoldingResponse"})
    if(!file->GetDirectory(name))
      throw std::invalid_argument(std::string("Explicit unfolding response lacks ")+name);
}
} // namespace

bool EECUnfoldConfiguration::ValidateSignalResponseContract(
    const EECCard& dataCard,
    const TString& responsePath,
    int preSubtractMixedMode,
    bool genJetsInData,
    bool dataHasAnyMixedCone,
    bool dataHasCompleteMixedCones,
    int* effectiveResponseSubeventCutOut){
  TDirectory::TContext context;
  std::unique_ptr<TFile> file(TFile::Open(responsePath, "READ"));
  if(!file || file->IsZombie()){
    throw std::invalid_argument("Cannot open unfolding response for contract check: " + std::string(responsePath.Data()));
  }
  const auto entry = [&](const char* name){
    return dynamic_cast<TVectorT<float>*>(file->Get((std::string("JCard/")+name).c_str()));
  };
  const int responseType = Integer(entry("DataType"), "response DataType", 0, 12);
  const auto* explicitSub = entry("UnfoldingResponseSubeventCut");
  const auto* globalSub = entry("SubeventCut");
  const bool hasExplicit = (explicitSub != nullptr);
  const int explicitVal = hasExplicit ? Integer(explicitSub, "response UnfoldingResponseSubeventCut", 0, 2) : -1;
  const bool hasGlobal = (globalSub != nullptr);
  const int globalVal = hasGlobal ? Integer(globalSub, "response SubeventCut", 0, 2) : -1;

  bool isPureSignal = false;
  const int effCut = EECPreSubtractionContract::ResolveEffectiveResponseSubeventCut(
    hasExplicit, explicitVal, hasGlobal, globalVal, responseType, &isPureSignal);
  if(effectiveResponseSubeventCutOut) *effectiveResponseSubeventCutOut = effCut;

  const TString collisionSystem = dataCard.GetDataType();
  const bool isRun3Data = collisionSystem.Contains("OO") || collisionSystem.Contains("ppRef");
  const bool isHeavyIonResp = EECPreSubtractionContract::IsHeavyIonMcDataType(responseType);

  return EECPreSubtractionContract::ResolveSubtractionModeAndValidateContract(
    preSubtractMixedMode, isRun3Data, isHeavyIonResp, genJetsInData,
    dataHasAnyMixedCone, dataHasCompleteMixedCones, isPureSignal, effCut);
}



/*
 * Contructor
 */
EECUnfoldConfiguration::EECUnfoldConfiguration():
  fIsPbPbData(true),
  fSystematicIndex(0),
  fSplitIndex(0),
  fWeightExponent(1),
  fResponseMatrixFileName("")

{
  // Just add four to all best iteration numbers
  for(int iCentrality = 0; iCentrality < kNCentralityBins; iCentrality++){
    for(int iTrackPt = 0; iTrackPt < kNTrackPtBins; iTrackPt++){
      fBestNumberOfIterations[iCentrality][iTrackPt] = 4;
    }
  }

  // Find the actual numbers based on the study 
  InitializeArrays();
}

/*
 * Custom constructor
 */
EECUnfoldConfiguration::EECUnfoldConfiguration(EECCard* card, const int iSplit, const int iSystematic, const int iWeightExponent, const TString responseFile, const int iterations):
  fSystematicIndex(iSystematic),
  fSplitIndex(iSplit),
  fWeightExponent(iWeightExponent)
{
  if(!card) throw std::invalid_argument("Unfolding configuration requires an input card");
  TString collisionSystem = card->GetDataType();
  fIsPbPbData = collisionSystem.Contains("PbPb");
  
  // Just add four to all best iteration numbers
  for(int iCentrality = 0; iCentrality < kNCentralityBins; iCentrality++){
    for(int iTrackPt = 0; iTrackPt < kNTrackPtBins; iTrackPt++){
      fBestNumberOfIterations[iCentrality][iTrackPt] = 4;
    }
  }

  // Check that the split number is sensible
  if(fSplitIndex < 0 || fSplitIndex >= kNDatasetSplits){
    std::cout << "EECUnfoldConfiguration::ERROR! Selected split index for the response matrix is out or range!" << std::endl;
    std::cout << "You selected " << fSplitIndex << " while the allowed range is 0-" << kNDatasetSplits-1 << std::endl;
    std::cout << "Next the code will crash. Please fix your code." << std::endl;
    throw std::invalid_argument("iSplit in EECUnfoldConfiguration is out of allowed range!");
  }

  // Check that the weight exponent is sensible
  if(fWeightExponent < 1 || fWeightExponent > 2){
    std::cout << "EECUnfoldConfiguration::ERROR! Selected weight exponent for the response matrix is out or range!" << std::endl;
    std::cout << "You selected " << fWeightExponent << " while currently implemented range is 1-2" << std::endl;
    std::cout << "Next the code will crash. Please fix your code." << std::endl;
    throw std::invalid_argument("iWeightExponent in EECUnfoldConfiguration is out of allowed range!");
  }

  if((collisionSystem.Contains("OO") || collisionSystem.Contains("ppRef")) &&
     (iSystematic==kJetPtResolutionUncertaintyDown || iSystematic==kJetPtResolutionUncertaintyUp))
    throw std::invalid_argument("DEFERRED_BY_OWNER: Run-3 JER variations are disabled, including explicit responses");
  if(iSystematic<0 || iSystematic>=kNParameterSets) throw std::invalid_argument("Invalid unfolding systematic index");
  if(!responseFile.IsNull()){
    if(iterations <= 0) throw std::invalid_argument("Explicit response requires a positive independently validated iteration count");
    ValidateResponse(*card, responseFile, fWeightExponent);
    if(collisionSystem.Contains("OO") || collisionSystem.Contains("ppRef")){
      std::unique_ptr<TFile> response(TFile::Open(responseFile,"READ"));
      auto* uncertainty=dynamic_cast<TVectorT<float>*>(response->Get("JCard/JetUncertainty"));
      if(iSystematic==kJetEnergyScaleUncertaintyDown || iSystematic==kJetEnergyScaleUncertaintyUp){
        const int expected=iSystematic==kJetEnergyScaleUncertaintyDown?1:2;
        if(!uncertainty || (*uncertainty)[1]!=expected)throw std::invalid_argument("NOT_EVALUATED_MISSING_INPUT: JES requires the corresponding Run-3 varied MC response, not a nominal response");
        const auto* dataUncertainty=card->GetCardEntry(EECCard::kJetUncertaintyMode);
        if(!dataUncertainty || (*dataUncertainty)[1]!=0)throw std::invalid_argument("Response-based JES requires nominal fixed data");
      }
      if(iSystematic==kJetPtPriorUncertainty && !response->Get("Run3PriorPrescription"))
        throw std::invalid_argument("NOT_EVALUATED_MISSING_INPUT: documented consistent Run-3 prior response prescription required");
    }

    fResponseMatrixFileName = responseFile;
    fExplicitIterations = iterations;
    return;
  }
  if(iterations != 0 || collisionSystem.Contains("OO") || collisionSystem.Contains("ppRef"))
    throw std::invalid_argument("OO/ppRef unfolding requires an explicit compatible response and independent iteration study; no legacy response fallback");

  // Find the actual numbers based on the study 
  InitializeArrays();
}

/*
 * Destructor
 */
EECUnfoldConfiguration::~EECUnfoldConfiguration(){

}

/*
 * Initialization for the number of iterations with Bayesian iteration
 */
void EECUnfoldConfiguration::InitializeArrays(){
  
  // ======================================================== //
  //                                                          //
  //  M     M   EEEEEE   TTTTTTT   H    H    OOOOO    DDDD    //
  //  MMM MMM   E           T      H    H   O     O   D   D   //
  //  M  M  M   EEEEEE      T      HHHHHH   O     O   D    D  //
  //  M     M   E           T      H    H   O     O   D   D   //
  //  M     M   EEEEEE      T      H    H    OOOOO    DDDD    //
  //                                                          //
  // ======================================================== //
  
  // The best number of iterations is determined from doing a chi2 fit to the unfolded to truth ratio.
  // The fit is done separately for each jet pT bin, and then the chi2 values are summed together for each response matrix.
  // For these summer chi2 values, we find a minimum of the distribution.
  // The arrays below show the minimum of these chi2 distributions.
  // There is also the response matrix names for which these numbers are determined included in the configurations.

  // Helper to select response matrix based on the selected Monte Carlo split
  const char* splitName[kNDatasetSplits] = {"", "_part1", "_part2"};

  // Select different response matrx configurations based on the exponent given for the energy weight
  switch(fWeightExponent){

    // ======================================================== //
    //                                                          //
    //    File definitions for regular energy weight pT1*pT2    //
    //                                                          //
    // ======================================================== //

    case 1:

      // The configuration for PbPb
      if(fIsPbPbData){

        if(fSystematicIndex == kNominalSmear || fSystematicIndex == kNumberOfIterationsDown || fSystematicIndex == kNumberOfIterationsUp || fSystematicIndex == kMCStatistics){ 
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for default response matrix
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_split1_nominalSmear_4pCentShift_2023-07-12.root
          //        chi2Histograms_PbPb_split2_nominalSmear_4pCentShift_2023-07-12.root 

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_4pCentShift_cutBadPhi_optimizedUnfoldingBins_nominalSmear_responseMatrix%s_processed_2024-01-16.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 3;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 4;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 3;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 4;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 4;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 4;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 4;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 4;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kJetPtResolutionUncertaintyDown){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet pT resolution uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_split1_uncertaintySmearDown_4pCentShift_2023-07-12.root
          //        chi2Histograms_PbPb_split2_uncertaintySmearDown_4pCentShift_2023-07-12.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_4pCentShift_cutBadPhi_optimizedUnfoldingBins_uncertaintySmearDown_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 3;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 4;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 3;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 3;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 4;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 4;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 4;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 4;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kJetPtResolutionUncertaintyUp){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet pT resolution uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_split1_uncertaintySmearUp_4pCentShift_2023-07-12.root
          //        chi2Histograms_PbPb_split2_uncertaintySmearUp_4pCentShift_2023-07-12.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_4pCentShift_cutBadPhi_optimizedUnfoldingBins_uncertaintySmearUp_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 3;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 3;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 3;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 3;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 3;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 4;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 3;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 3;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kJetEnergyScaleUncertaintyDown){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet energy scale uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_split1_minusJECuncertainty_4pCentShift_2023-07-12.root
          //        chi2Histograms_PbPb_split2_minusJECuncertainty_4pCentShift_2023-07-12.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_4pCentShift_cutBadPhi_optimizedUnfoldingBins_minusJECuncertainty_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          fBestNumberOfIterations[0][3] = 4;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 4;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 4;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 4;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 4;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 4;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 4;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 4;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 5;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 4;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 4;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 4;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kJetEnergyScaleUncertaintyUp){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet energy scale uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_split1_plusJECuncertainty_4pCentShift_2023-07-12.root
          //        chi2Histograms_PbPb_split2_plusJECuncertainty_4pCentShift_2023-07-12.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_4pCentShift_cutBadPhi_optimizedUnfoldingBins_plusJECuncertainty_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 3;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 3;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 4;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 3;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 3;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 4;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 3;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 3;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kJetPtPriorUncertainty){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet pT prior uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_split1_nominalSmear_jetPtWeight_4pCentShift_2023-07-12.root
          //        chi2Histograms_PbPb_split2_nominalSmear_jetPtWeight_4pCentShift_2023-07-12.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_4pCentShift_cutBadPhi_optimizedUnfoldingBins_nominalSmear_jetPtWeight_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 3;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 4;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 4;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 3;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 4;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 4;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 4;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 4;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kCentralityShiftDown){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for centrality shift uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_split1_nominalSmear_2pCentShift_2023-07-12.root
          //        chi2Histograms_PbPb_split2_nominalSmear_2pCentShift_2023-07-12.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_2pCentShift_cutBadPhi_optimizedUnfoldingBins_nominalSmear_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 3;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 4;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 3;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 3;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 4;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 3;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 3;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 4;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kCentralityShiftUp){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for centrality shift uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_split1_nominalSmear_6pCentShift_2023-07-12.root
          //        chi2Histograms_PbPb_split2_nominalSmear_6pCentShift_2023-07-12.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_6pCentShift_cutBadPhi_optimizedUnfoldingBins_nominalSmear_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 4;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 4;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 4;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 4;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 4;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 4;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 4;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 4;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else {
          std::cout << "EECUnfoldConfiguration::ERROR! " << fSystematicIndex  << " is undefined index for unfolding parameter set!" << std::endl;
          std::cout << "Yout code will crash soon if you are reading the response matrix file name from EECUnfoldConfiguration." << std::endl;
          std::cout << "If not, default number 4 is used in all cases. Please check your code and define a number in range 0-" << kNParameterSets-1 << std::endl;
        }

      // The configuration for pp
      } else {

        if(fSystematicIndex == kNominalSmear || fSystematicIndex == kNumberOfIterationsDown || fSystematicIndex == kNumberOfIterationsUp || fSystematicIndex == kMCStatistics){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for default response matrix
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_pp_split1_nominalSmear_2023-06-23.root
          //        chi2Histograms_pp_split2_nominalSmear_2023-06-23.root

          fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_optimizedUnfoldingBins_nominalSmear_responseMatrix%s_processed_2024-01-11.root", splitName[fSplitIndex]);
          //fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_shiftedPt_nominalSmear_responseMatrix%s_processed_2024-02-14.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][3] = 9;  // track pT > 2 GeV
          fBestNumberOfIterations[0][4] = 9;  // track pT > 2.5 GeV
          fBestNumberOfIterations[0][5] = 9;  // track pT > 3 GeV

        } else if(fSystematicIndex == kJetPtResolutionUncertaintyDown){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet pT resolution uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_pp_split1_uncertaintySmearDown_2023-06-23.root
          //        chi2Histograms_pp_split2_uncertaintySmearDown_2023-06-23.root

          fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_optimizedUnfoldingBins_uncertaintySmearDown_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][3] = 7;  // track pT > 2 GeV
          fBestNumberOfIterations[0][4] = 7;  // track pT > 2.5 GeV
          fBestNumberOfIterations[0][5] = 7;  // track pT > 3 GeV

        } else if(fSystematicIndex == kJetPtResolutionUncertaintyUp){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet pT resolution uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_pp_split1_uncertaintySmearUp_2023-06-23.root
          //        chi2Histograms_pp_split2_uncertaintySmearUp_2023-06-23.root

          fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_optimizedUnfoldingBins_uncertaintySmearUp_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][3] = 7;  // track pT > 2 GeV
          fBestNumberOfIterations[0][4] = 8;  // track pT > 2.5 GeV
          fBestNumberOfIterations[0][5] = 8;  // track pT > 3 GeV

        } else if(fSystematicIndex == kJetEnergyScaleUncertaintyDown){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet energy scale uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_pp_split1_minusJECuncertainty_2023-06-23.root
          //        chi2Histograms_pp_split2_minusJECuncertainty_2023-06-23.root

          fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_optimizedUnfoldingBins_minusJECuncertainty_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][3] = 11;  // track pT > 2 GeV
          fBestNumberOfIterations[0][4] = 12;  // track pT > 2.5 GeV
          fBestNumberOfIterations[0][5] = 14;  // track pT > 3 GeV

        } else if(fSystematicIndex == kJetEnergyScaleUncertaintyUp){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet energy scale uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_pp_split1_plusJECuncertainty_2023-06-23.root
          //        chi2Histograms_pp_split2_plusJECuncertainty_2023-06-23.root

          fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_optimizedUnfoldingBins_plusJECuncertainty_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][3] = 7;  // track pT > 2 GeV
          fBestNumberOfIterations[0][4] = 7;  // track pT > 2.5 GeV
          fBestNumberOfIterations[0][5] = 8;  // track pT > 3 GeV

        } else if(fSystematicIndex == kJetPtPriorUncertainty){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet energy scale uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_pp_split1_nominalSmear_jetPtWeight_2023-06-23.root
          //        chi2Histograms_pp_split2_nominalSmear_jetPtWeight_2023-06-23.root

          // TODO: Recheck the iterations for the updated response matrix
          fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_optimizedUnfoldingBins_nominalSmear_jetPtWeight_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          fBestNumberOfIterations[0][3] = 6;  // track pT > 2 GeV
          fBestNumberOfIterations[0][4] = 6;  // track pT > 2.5 GeV
          fBestNumberOfIterations[0][5] = 6;  // track pT > 3 GeV

        } else {
          std::cout << "EECUnfoldConfiguration::ERROR! " << fSystematicIndex << " is undefined index for unfolding parameter set!" << std::endl;
          std::cout << "Yout code will crash soon if you are reading the response matrix file name from EECUnfoldConfiguration." << std::endl;
          std::cout << "If not, default number 4 is used in all cases. Please check your code and define a number in range 0-" << kNParameterSets-1 << std::endl;
        }
      }

      break;

    // ============================================================ //
    //                                                              //
    //    File definitions for squared energy weight pT1^2*pT2^2    //
    //                                                              //
    // ============================================================ //

    case 2:

        // The configuration for PbPb
      if(fIsPbPbData){

        if(fSystematicIndex == kNominalSmear || fSystematicIndex == kNumberOfIterationsDown || fSystematicIndex == kNumberOfIterationsUp || fSystematicIndex == kMCStatistics){ 
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for default response matrix
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_energyWeightSquared_nominalReflectedCone_split1_nominalSmear_4pCentShift_2023-12-04.root
          //        chi2Histograms_PbPb_energyWeightSquared_nominalReflectedCone_split2_nominalSmear_4pCentShift_2023-12-04.root 

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_4pCentShift_cutBadPhi_optimizedUnfoldingBins_energyWeightSquared_nominalSmear_responseMatrix%s_processed_2024-01-18.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 4;  // Centrality = 0-10, track pT > 1 GeV
          fBestNumberOfIterations[1][1] = 4;  // Centrality = 10-30, track pT > 1 GeV
          fBestNumberOfIterations[2][1] = 4;  // Centrality = 30-50, track pT > 1 GeV
          fBestNumberOfIterations[3][1] = 3;  // Centrality = 50-90, track pT > 1 GeV

          fBestNumberOfIterations[0][2] = 4;  // Centrality = 0-10, track pT > 1.5 GeV
          fBestNumberOfIterations[1][2] = 4;  // Centrality = 10-30, track pT > 1.5 GeV
          fBestNumberOfIterations[2][2] = 4;  // Centrality = 30-50, track pT > 1.5 GeV
          fBestNumberOfIterations[3][2] = 3;  // Centrality = 50-90, track pT > 1.5 GeV

          fBestNumberOfIterations[0][3] = 4;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 4;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 4;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 4;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 4;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 4;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 3;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 4;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 3;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kJetPtResolutionUncertaintyDown){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet pT resolution uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_energyWeightSquared_split1_uncertaintySmearDown_4pCentShift_2023-11-16.root
          //        chi2Histograms_PbPb_energyWeightSquared_split2_uncertaintySmearDown_4pCentShift_2023-11-16.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_4pCentShift_cutBadPhi_optimizedUnfoldingBins_energyWeightSquared_uncertaintySmearDown_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 3;  // Centrality = 0-10, track pT > 1 GeV
          fBestNumberOfIterations[1][1] = 3;  // Centrality = 10-30, track pT > 1 GeV
          fBestNumberOfIterations[2][1] = 3;  // Centrality = 30-50, track pT > 1 GeV
          fBestNumberOfIterations[3][1] = 3;  // Centrality = 50-90, track pT > 1 GeV

          fBestNumberOfIterations[0][2] = 3;  // Centrality = 0-10, track pT > 1.5 GeV
          fBestNumberOfIterations[1][2] = 3;  // Centrality = 10-30, track pT > 1.5 GeV
          fBestNumberOfIterations[2][2] = 3;  // Centrality = 30-50, track pT > 1.5 GeV
          fBestNumberOfIterations[3][2] = 3;  // Centrality = 50-90, track pT > 1.5 GeV

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 3;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 3;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 3;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 3;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 3;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 3;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 3;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 3;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kJetPtResolutionUncertaintyUp){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet pT resolution uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_energyWeightSquared_split1_uncertaintySmearUp_4pCentShift_2023-11-16.root
          //        chi2Histograms_PbPb_energyWeightSquared_split2_uncertaintySmearUp_4pCentShift_2023-11-16.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_4pCentShift_cutBadPhi_optimizedUnfoldingBins_energyWeightSquared_uncertaintySmearUp_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 3;  // Centrality = 0-10, track pT > 1 GeV
          fBestNumberOfIterations[1][1] = 3;  // Centrality = 10-30, track pT > 1 GeV
          fBestNumberOfIterations[2][1] = 4;  // Centrality = 30-50, track pT > 1 GeV
          fBestNumberOfIterations[3][1] = 3;  // Centrality = 50-90, track pT > 1 GeV

          fBestNumberOfIterations[0][2] = 3;  // Centrality = 0-10, track pT > 1.5 GeV
          fBestNumberOfIterations[1][2] = 3;  // Centrality = 10-30, track pT > 1.5 GeV
          fBestNumberOfIterations[2][2] = 4;  // Centrality = 30-50, track pT > 1.5 GeV
          fBestNumberOfIterations[3][2] = 3;  // Centrality = 50-90, track pT > 1.5 GeV

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 3;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 4;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 3;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 3;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 4;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 3;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 3;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 4;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kJetEnergyScaleUncertaintyDown){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet energy scale uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_energyWeightSquared_split1_minusJECuncertainty_4pCentShift_2023-11-16.root
          //        chi2Histograms_PbPb_energyWeightSquared_split2_minusJECuncertainty_4pCentShift_2023-11-16.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_4pCentShift_cutBadPhi_optimizedUnfoldingBins_energyWeightSquared_minusJECuncertainty_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 3;  // Centrality = 0-10, track pT > 1 GeV
          fBestNumberOfIterations[1][1] = 4;  // Centrality = 10-30, track pT > 1 GeV
          fBestNumberOfIterations[2][1] = 4;  // Centrality = 30-50, track pT > 1 GeV
          fBestNumberOfIterations[3][1] = 4;  // Centrality = 50-90, track pT > 1 GeV

          fBestNumberOfIterations[0][2] = 3;  // Centrality = 0-10, track pT > 1.5 GeV
          fBestNumberOfIterations[1][2] = 4;  // Centrality = 10-30, track pT > 1.5 GeV
          fBestNumberOfIterations[2][2] = 4;  // Centrality = 30-50, track pT > 1.5 GeV
          fBestNumberOfIterations[3][2] = 4;  // Centrality = 50-90, track pT > 1.5 GeV

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 4;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 4;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 4;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 3;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 4;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 4;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 4;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 3;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 4;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 4;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 4;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kJetEnergyScaleUncertaintyUp){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet energy scale uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_energyWeightSquared_split1_plusJECuncertainty_4pCentShift_2023-11-16.root
          //        chi2Histograms_PbPb_energyWeightSquared_split2_plusJECuncertainty_4pCentShift_2023-11-16.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_4pCentShift_cutBadPhi_optimizedUnfoldingBins_energyWeightSquared_plusJECuncertainty_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 3;  // Centrality = 0-10, track pT > 1 GeV
          fBestNumberOfIterations[1][1] = 3;  // Centrality = 10-30, track pT > 1 GeV
          fBestNumberOfIterations[2][1] = 4;  // Centrality = 30-50, track pT > 1 GeV
          fBestNumberOfIterations[3][1] = 3;  // Centrality = 50-90, track pT > 1 GeV

          fBestNumberOfIterations[0][2] = 3;  // Centrality = 0-10, track pT > 1.5 GeV
          fBestNumberOfIterations[1][2] = 3;  // Centrality = 10-30, track pT > 1.5 GeV
          fBestNumberOfIterations[2][2] = 4;  // Centrality = 30-50, track pT > 1.5 GeV
          fBestNumberOfIterations[3][2] = 3;  // Centrality = 50-90, track pT > 1.5 GeV

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 3;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 4;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 3;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 3;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 4;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 3;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 3;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 4;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kJetPtPriorUncertainty){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet pT prior uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_energyWeightSquared_split1_nominalSmear_jetPtWeight_4pCentShift_2023-11-16.root
          //        chi2Histograms_PbPb_energyWeightSquared_split2_nominalSmear_jetPtWeight_4pCentShift_2023-11-16.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_4pCentShift_cutBadPhi_optimizedUnfoldingBins_energyWeightSquared_nominalSmear_jetPtWeight_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 3;  // Centrality = 0-10, track pT > 1 GeV
          fBestNumberOfIterations[1][1] = 3;  // Centrality = 10-30, track pT > 1 GeV
          fBestNumberOfIterations[2][1] = 4;  // Centrality = 30-50, track pT > 1 GeV
          fBestNumberOfIterations[3][1] = 3;  // Centrality = 50-90, track pT > 1 GeV

          fBestNumberOfIterations[0][2] = 3;  // Centrality = 0-10, track pT > 1.5 GeV
          fBestNumberOfIterations[1][2] = 4;  // Centrality = 10-30, track pT > 1.5 GeV
          fBestNumberOfIterations[2][2] = 4;  // Centrality = 30-50, track pT > 1.5 GeV
          fBestNumberOfIterations[3][2] = 3;  // Centrality = 50-90, track pT > 1.5 GeV

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 4;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 3;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 3;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 4;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 3;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 3;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 4;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 3;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kCentralityShiftDown){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for centrality shift uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_energyWeightSquared_split1_nominalSmear_2pCentShift_2023-11-16.root
          //        chi2Histograms_PbPb_energyWeightSquared_split2_nominalSmear_2pCentShift_2023-11-16.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_2pCentShift_cutBadPhi_optimizedUnfoldingBins_energyWeightSquared_nominalSmear_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 3;  // Centrality = 0-10, track pT > 1 GeV
          fBestNumberOfIterations[1][1] = 3;  // Centrality = 10-30, track pT > 1 GeV
          fBestNumberOfIterations[2][1] = 4;  // Centrality = 30-50, track pT > 1 GeV
          fBestNumberOfIterations[3][1] = 3;  // Centrality = 50-90, track pT > 1 GeV

          fBestNumberOfIterations[0][2] = 3;  // Centrality = 0-10, track pT > 1.5 GeV
          fBestNumberOfIterations[1][2] = 3;  // Centrality = 10-30, track pT > 1.5 GeV
          fBestNumberOfIterations[2][2] = 4;  // Centrality = 30-50, track pT > 1.5 GeV
          fBestNumberOfIterations[3][2] = 3;  // Centrality = 50-90, track pT > 1.5 GeV

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 3;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 4;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 3;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 3;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 3;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 3;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 3;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 3;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else if(fSystematicIndex == kCentralityShiftUp){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for centrality shift uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_PbPb_energyWeightSquared_split1_nominalSmear_6pCentShift_2023-11-16.root
          //        chi2Histograms_PbPb_energyWeightSquared_split2_nominalSmear_6pCentShift_2023-11-16.root

          fResponseMatrixFileName = Form("data/unfolding/PbPbMC2018_GenGen_akFlowJets_6pCentShift_cutBadPhi_optimizedUnfoldingBins_energyWeightSquared_nominalSmear_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 3;  // Centrality = 0-10, track pT > 1 GeV
          fBestNumberOfIterations[1][1] = 3;  // Centrality = 10-30, track pT > 1 GeV
          fBestNumberOfIterations[2][1] = 3;  // Centrality = 30-50, track pT > 1 GeV
          fBestNumberOfIterations[3][1] = 3;  // Centrality = 50-90, track pT > 1 GeV

          fBestNumberOfIterations[0][2] = 3;  // Centrality = 0-10, track pT > 1.5 GeV
          fBestNumberOfIterations[1][2] = 3;  // Centrality = 10-30, track pT > 1.5 GeV
          fBestNumberOfIterations[2][2] = 3;  // Centrality = 30-50, track pT > 1.5 GeV
          fBestNumberOfIterations[3][2] = 3;  // Centrality = 50-90, track pT > 1.5 GeV

          fBestNumberOfIterations[0][3] = 3;  // Centrality = 0-10, track pT > 2 GeV
          fBestNumberOfIterations[1][3] = 3;  // Centrality = 10-30, track pT > 2 GeV
          fBestNumberOfIterations[2][3] = 3;  // Centrality = 30-50, track pT > 2 GeV
          fBestNumberOfIterations[3][3] = 3;  // Centrality = 50-90, track pT > 2 GeV

          fBestNumberOfIterations[0][4] = 3;  // Centrality = 0-10, track pT > 2.5 GeV
          fBestNumberOfIterations[1][4] = 3;  // Centrality = 10-30, track pT > 2.5 GeV
          fBestNumberOfIterations[2][4] = 3;  // Centrality = 30-50, track pT > 2.5 GeV
          fBestNumberOfIterations[3][4] = 3;  // Centrality = 50-90, track pT > 2.5 GeV

          fBestNumberOfIterations[0][5] = 3;  // Centrality = 0-10, track pT > 3 GeV
          fBestNumberOfIterations[1][5] = 3;  // Centrality = 10-30, track pT > 3 GeV
          fBestNumberOfIterations[2][5] = 3;  // Centrality = 30-50, track pT > 3 GeV
          fBestNumberOfIterations[3][5] = 3;  // Centrality = 50-90, track pT > 3 GeV

        } else {
          std::cout << "EECUnfoldConfiguration::ERROR! " << fSystematicIndex  << " is undefined index for unfolding parameter set!" << std::endl;
          std::cout << "Yout code will crash soon if you are reading the response matrix file name from EECUnfoldConfiguration." << std::endl;
          std::cout << "If not, default number 4 is used in all cases. Please check your code and define a number in range 0-" << kNParameterSets-1 << std::endl;
        }

      // The configuration for pp
      } else {

        if(fSystematicIndex == kNominalSmear || fSystematicIndex == kNumberOfIterationsDown || fSystematicIndex == kNumberOfIterationsUp || fSystematicIndex == kMCStatistics){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for default response matrix
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_pp_energyWeightSquared_split1_nominalSmear_2023-10-31.root
          //        chi2Histograms_pp_energyWeightSquared_split2_nominalSmear_2023-10-31.root
          // To determine these numbers, the 120 < jet pT < 140 GeV bin is ignored, because the results differ a lot from all other bins

          fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_optimizedUnfoldingBins_energyWeightSquared_nominalSmear_responseMatrix%s_processed_2024-01-10.root", splitName[fSplitIndex]);
          //fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_shiftedPt_energyWeightSquared_nominalSmear_responseMatrix%s_processed_2024-02-14.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 3;  // track pT > 1 GeV
          fBestNumberOfIterations[0][2] = 3;  // track pT > 1.5 GeV
          fBestNumberOfIterations[0][3] = 3;  // track pT > 2 GeV
          fBestNumberOfIterations[0][4] = 3;  // track pT > 2.5 GeV
          fBestNumberOfIterations[0][5] = 3;  // track pT > 3 GeV

        } else if(fSystematicIndex == kJetPtResolutionUncertaintyDown){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet pT resolution uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_pp_energyWeightSquared_split1_uncertaintySmearDown_2023-11-10.root
          //        chi2Histograms_pp_energyWeightSquared_split2_uncertaintySmearDown_2023-11-10.root
          // To determine these numbers, the 120 < jet pT < 140 GeV bin is ignored, because the results differ a lot from all other bins

          fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_optimizedUnfoldingBins_energyWeightSquared_uncertaintySmearDown_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 3;  // track pT > 1 GeV
          fBestNumberOfIterations[0][2] = 3;  // track pT > 1.5 GeV
          fBestNumberOfIterations[0][3] = 3;  // track pT > 2 GeV
          fBestNumberOfIterations[0][4] = 3;  // track pT > 2.5 GeV
          fBestNumberOfIterations[0][5] = 3;  // track pT > 3 GeV

        } else if(fSystematicIndex == kJetPtResolutionUncertaintyUp){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet pT resolution uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_pp_energyWeightSquared_split1_uncertaintySmearUp_2023-11-10.root
          //        chi2Histograms_pp_energyWeightSquared_split2_uncertaintySmearUp_2023-11-10.root
          // To determine these numbers, the 120 < jet pT < 140 GeV bin is ignored, because the results differ a lot from all other bins

          fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_optimizedUnfoldingBins_energyWeightSquared_uncertaintySmearUp_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 4;  // track pT > 1 GeV
          fBestNumberOfIterations[0][2] = 4;  // track pT > 1.5 GeV
          fBestNumberOfIterations[0][3] = 4;  // track pT > 2 GeV
          fBestNumberOfIterations[0][4] = 4;  // track pT > 2.5 GeV
          fBestNumberOfIterations[0][5] = 4;  // track pT > 3 GeV

        } else if(fSystematicIndex == kJetEnergyScaleUncertaintyDown){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet energy scale uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_pp_energyWeightSquared_split1_minusJECuncertainty_2023-11-10.root
          //        chi2Histograms_pp_energyWeightSquared_split2_minusJECuncertainty_2023-11-10.root
          // To determine these numbers, the 120 < jet pT < 140 GeV bin is ignored, because the results differ a lot from all other bins

          fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_optimizedUnfoldingBins_energyWeightSquared_minusJECuncertainty_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 3;  // track pT > 1 GeV
          fBestNumberOfIterations[0][2] = 3;  // track pT > 1.5 GeV
          fBestNumberOfIterations[0][3] = 3;  // track pT > 2 GeV
          fBestNumberOfIterations[0][4] = 3;  // track pT > 2.5 GeV
          fBestNumberOfIterations[0][5] = 3;  // track pT > 3 GeV

        } else if(fSystematicIndex == kJetEnergyScaleUncertaintyUp){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet energy scale uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_pp_energyWeightSquared_split1_plusJECuncertainty_2023-11-10.root
          //        chi2Histograms_pp_energyWeightSquared_split2_plusJECuncertainty_2023-11-10.root
          // To determine these numbers, the 120 < jet pT < 140 GeV bin is ignored, because the results differ a lot from all other bins

          fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_optimizedUnfoldingBins_energyWeightSquared_plusJECuncertainty_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 3;  // track pT > 1 GeV
          fBestNumberOfIterations[0][2] = 3;  // track pT > 1.5 GeV
          fBestNumberOfIterations[0][3] = 3;  // track pT > 2 GeV
          fBestNumberOfIterations[0][4] = 3;  // track pT > 2.5 GeV
          fBestNumberOfIterations[0][5] = 3;  // track pT > 3 GeV

        } else if(fSystematicIndex == kJetPtPriorUncertainty){
          // TODO: Response matrix updated, still need to double check number of iterations
          // Configuration for jet energy scale uncertainty evaluation
          // Macro from which the numbers are determined: drawUnfoldingChi2Test.C
          // Input: chi2Histograms_pp_energyWeightSquared_split1_nominalSmear_jetPtWeight_2023-11-10.root
          //        chi2Histograms_pp_energyWeightSquared_split2_nominalSmear_jetPtWeight_2023-11-10.root
          // To determine these numbers, the 120 < jet pT < 140 GeV bin is ignored, because the results differ a lot from all other bins

          fResponseMatrixFileName = Form("data/unfolding/ppMC2017_GenGen_Pythia8_pfJets_wtaAxis_optimizedUnfoldingBins_energyWeightSquared_nominalSmear_jetPtWeight_responseMatrix%s_processed_2024-01-12.root", splitName[fSplitIndex]);

          // TODO: Recheck the iterations for the updated response matrix
          fBestNumberOfIterations[0][1] = 3;  // track pT > 1 GeV
          fBestNumberOfIterations[0][2] = 3;  // track pT > 1.5 GeV
          fBestNumberOfIterations[0][3] = 3;  // track pT > 2 GeV
          fBestNumberOfIterations[0][4] = 3;  // track pT > 2.5 GeV
          fBestNumberOfIterations[0][5] = 3;  // track pT > 3 GeV

        } else {
          std::cout << "EECUnfoldConfiguration::ERROR! " << fSystematicIndex << " is undefined index for unfolding parameter set!" << std::endl;
          std::cout << "Yout code will crash soon if you are reading the response matrix file name from EECUnfoldConfiguration." << std::endl;
          std::cout << "If not, default number 4 is used in all cases. Please check your code and define a number in range 0-" << kNParameterSets-1 << std::endl;
        }

      }

      break;

    default:

      std::cout << "EECUnfoldConfiguration::ERROR!" << std::endl;
      std::cout << "It should be impossible to reach this message. Something in the code is very wrong." << std::endl;
      std::cout << "Good luck debugging! Hopefully we will never meet again!" << std::endl;

  } // End of switch-case for different energy weight exponents
  
} 

/*
 * Get the optimal number of unfolding iterations for the given bin
 *
 *  const std::pair<double,double> centralityBinBorders = Centrality bin borders for the scaling factor
 *  double trackPtBorderLow = Lower track pT border for the studied track pT bin
 *
 *  return: Scaling factor corresponding to the bin with the given bin borders
 */
double EECUnfoldConfiguration::GetNumberOfIterations(const std::pair<double,double> centralityBinBorders, double trackPtBorderLow) const{

  if(fExplicitIterations > 0) return fExplicitIterations;
  // For now, just return 4. I will redo the logic later
  if(fSystematicIndex == kNumberOfIterationsDown) return 3;
  if(fSystematicIndex == kNumberOfIterationsUp) return 5;
  return 4;

  // ******************************************************************** //
  // First, find the bin indices that correspond to the input bin borders //
  // ******************************************************************** //

  // Small number
  const double epsilon = 0.0001;

  // Search if the given centrality bin borders are included in the background scale table
  int centralityIndex = -1;
  if(fIsPbPbData){
    for(int iCentrality = 0; iCentrality < kNCentralityBins; iCentrality++){
      if(TMath::Abs(fCentralityBinBorderLow[iCentrality] - centralityBinBorders.first) < epsilon){
        if(TMath::Abs(fCentralityBinBorderHigh[iCentrality] - centralityBinBorders.second) < epsilon){
        centralityIndex = iCentrality;
          break;
        }
      }

      if(TMath::Abs(fCentralityBinBorderLowShifted[iCentrality] - centralityBinBorders.first) < epsilon){
        if(TMath::Abs(fCentralityBinBorderHighShifted[iCentrality] - centralityBinBorders.second) < epsilon){
        centralityIndex = iCentrality;
          break;
        }
      }

      // We use 2% and 6% sentrality shifts for systematic estimation. Take those into account when finding centrality bin
      if(TMath::Abs(fCentralityBinBorderLowShifted[iCentrality] - centralityBinBorders.first - 2) < epsilon){
        if(TMath::Abs(fCentralityBinBorderHighShifted[iCentrality] - centralityBinBorders.second - 2) < epsilon){
        centralityIndex = iCentrality;
          break;
        }
      }

      if(TMath::Abs(fCentralityBinBorderLowShifted[iCentrality] - centralityBinBorders.first + 2) < epsilon){
        if(TMath::Abs(fCentralityBinBorderHighShifted[iCentrality] - centralityBinBorders.second + 2) < epsilon){
        centralityIndex = iCentrality;
          break;
        }
      }
    } // Loop over centrality bins included in the scaling table

    // If centrality bin is not found, print an error message and return -1 to show we did not find a proper scaling factor.
    if(centralityIndex == -1){
      std::cout << "EECUnfoldConfiguration::Error! Centrality bin " << centralityBinBorders.first << "-" << centralityBinBorders.second << " % was not found from the table." << std::endl;
      std::cout << "Cannot provide a background scaling factor. Please check your code for errors." << std::endl;
      return -1;
    }
  } else {
    centralityIndex = 0;
  }

  // Search if the given track pT bin borders are included in the background scale table
  int trackPtIndex = -1;
  for(int iTrackPt = 0; iTrackPt < kNTrackPtBins; iTrackPt++){
    if(TMath::Abs(fTrackPtBinBorderLow[iTrackPt] - trackPtBorderLow) < epsilon){
      trackPtIndex = iTrackPt;
      break;
    }
  } // Loop over track pT bins included in the scaling table

  // If track pT bin is not found, print an error message and return -1 to show we did not find a proper scaling factor.
  if(trackPtIndex == -1){
    std::cout << "EECUnfoldConfiguration::Error! Track pT lower border " << trackPtBorderLow << " GeV was not found from the table." << std::endl;
    std::cout << "Cannot provide a background scaling factor. Please check your code for errors." << std::endl;
    return -1;
  }

  // *********************************************************************************** //
  // After the correct bin has been found, return the corresponding number of iterations //
  // *********************************************************************************** //

  return fBestNumberOfIterations[centralityIndex][trackPtIndex];

}

// Getter for the name of the file containing the response matrices
TString EECUnfoldConfiguration::GetResponseFileName() const{
  return fResponseMatrixFileName;
}


std::vector<std::pair<double,double>> EECUnfoldConfiguration::SelectUnfoldedJetPtBins(const EECCard& card){
  const auto* firstEntry = card.GetCardEntry(EECCard::kFirstUnfoldedJetPtBin);
  const auto* lastEntry = card.GetCardEntry(EECCard::kLastUnfoldedJetPtBin);
  const int first = firstEntry ? Integer(firstEntry, "FirstUnfoldedJetPtBin", -1, 1000000) : -1;
  const int last = lastEntry ? Integer(lastEntry, "LastUnfoldedJetPtBin", -1, 1000000) : -1;
  const bool explicitRange = first >= 0 || last >= 0;
  const TString system = card.GetDataType();
  const bool run3 = system.Contains("OO") || system.Contains("ppRef");
  if(!explicitRange && !run3) return {{120,140},{140,160},{160,180},{180,200}};
  const auto& edges = RequireVector(card.GetCardEntry(EECCard::kJetPtBinEdgesEEC), "JetPtBinEdgesEEC", true);
  if(explicitRange && (first < 0 || last < first || last >= edges.GetNoElements()-1))
    throw std::invalid_argument("Configured unfolded jet bins exceed or reverse the input card range");
  std::vector<std::pair<double,double>> bins;
  for(int i=0; i<edges.GetNoElements()-1; ++i){
    if(explicitRange ? (i>=first && i<=last) : (edges[i+1]>=120 && edges[i+2]<=200))
      bins.emplace_back(edges[i+1], edges[i+2]);
  }
  if(bins.empty()) throw std::invalid_argument("No complete native jet pT bins in the Run-3 120-200 GeV unfolding range");
  return bins;
}
