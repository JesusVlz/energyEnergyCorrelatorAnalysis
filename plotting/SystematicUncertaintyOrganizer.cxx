/*
 * Implementation of SystematicUncertaintyOrganizer
 */

#include "SystematicUncertaintyOrganizer.h"

#include <stdexcept>

/*
 * Default constructor
 */
SystematicUncertaintyOrganizer::SystematicUncertaintyOrganizer()
{
  for(int iCentrality = 0; iCentrality < kMaxCentralityBins; iCentrality++){
    for(int iJetPt = 0; iJetPt < kMaxJetPtBinsEEC; iJetPt++){
      for(int iTrackPt = 0; iTrackPt < kMaxTrackPtBinsEEC; iTrackPt++){
        for(int iUncertainty = 0; iUncertainty < knUncertaintySources; iUncertainty++){
          fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][iUncertainty] = NULL;
        } // Uncertainty loop
      } // Track pT loop
    } // Jet pT loop
  } // Centrality loop

  // Setup the flags for systematics grouping
  fSystematicsGroupFlag[kJetEnergyResolution] = kCorrelatedInDeltaR;
  fSystematicsGroupFlag[kJetEnergyScale] = kCorrelatedInDeltaR;
  fSystematicsGroupFlag[kUnfoldingTruth] = kCorrelatedInDeltaR;
  fSystematicsGroupFlag[kUnfoldingIterations] = kCorrelatedInDeltaR;
  fSystematicsGroupFlag[kTrackSelection] = kUncorrelatedInDeltaR;
  fSystematicsGroupFlag[kSingleTrackEfficiency] = kSkipped;
  fSystematicsGroupFlag[kTrackPairEfficiency] = kUncorrelatedInDeltaR;
  // Pedestal/method shift delta B_mix(Delta r) is smoothly correlated across wide Delta r
  // and anti-correlated with small Delta r after unit-area normalization.
  fSystematicsGroupFlag[kBackgroundSubtraction] = kCorrelatedInDeltaR;
  fSystematicsGroupFlag[kSignalToBackgroundRatio] = kSkipped;
  fSystematicsGroupFlag[kCentralityShift] = kCorrelatedInDeltaR;
  fSystematicsGroupFlag[kMonteCarloStatistics] = kUncorrelatedInDeltaR;
  fSystematicsGroupFlag[kMonteCarloNonClosure] = kSkipped;
  fSystematicsGroupFlag[kAll] = kGroupForAll;

  // Setup the standardized color scheme for different uncertainty sources
  fUncertaintyColor[kJetEnergyResolution] = kBlue;
  fUncertaintyColor[kJetEnergyScale] = kRed;
  fUncertaintyColor[kUnfoldingTruth] = kGreen+3;
  fUncertaintyColor[kUnfoldingIterations] = kGray+1;
  fUncertaintyColor[kTrackSelection] = kMagenta;
  fUncertaintyColor[kSingleTrackEfficiency] = kWhite;
  fUncertaintyColor[kTrackPairEfficiency] = kCyan;
  fUncertaintyColor[kBackgroundSubtraction] = kViolet-6;
  fUncertaintyColor[kSignalToBackgroundRatio] = kYellow+1;
  fUncertaintyColor[kCentralityShift] = kSpring;
  fUncertaintyColor[kMonteCarloStatistics] = kAzure-7;
  fUncertaintyColor[kMonteCarloNonClosure] = kOrange+7;
  fUncertaintyColor[kAll] = kBlack;

  // Define which sources are relevant for pp
  fIsRelevant[0][kJetEnergyResolution] = true;
  fIsRelevant[0][kJetEnergyScale] = true;
  fIsRelevant[0][kUnfoldingTruth] = true;
  fIsRelevant[0][kUnfoldingIterations] = true;
  fIsRelevant[0][kTrackSelection] = true;
  fIsRelevant[0][kSingleTrackEfficiency] = false;
  fIsRelevant[0][kTrackPairEfficiency] = true;
  fIsRelevant[0][kBackgroundSubtraction] = true;
  fIsRelevant[0][kSignalToBackgroundRatio] = false;
  fIsRelevant[0][kCentralityShift] = false;
  fIsRelevant[0][kMonteCarloStatistics] = true;
  fIsRelevant[0][kMonteCarloNonClosure] = false;
  fIsRelevant[0][kAll] = true;

  // Define which sources are relevant for PbPb
  fIsRelevant[1][kJetEnergyResolution] = true;
  fIsRelevant[1][kJetEnergyScale] = true;
  fIsRelevant[1][kUnfoldingTruth] = true;
  fIsRelevant[1][kUnfoldingIterations] = true;
  fIsRelevant[1][kTrackSelection] = true;
  fIsRelevant[1][kSingleTrackEfficiency] = false;
  fIsRelevant[1][kTrackPairEfficiency] = true;
  fIsRelevant[1][kBackgroundSubtraction] = true;
  // Run-3 PRE mode (pre-unfolding mixed-cone subtraction) eliminates the Run-2 post-unfolding
  // K(pT^jet) signal-to-background adjustment and its associated kSignalToBackgroundRatio systematic.
  fIsRelevant[1][kSignalToBackgroundRatio] = false;
  fIsRelevant[1][kCentralityShift] = true;
  fIsRelevant[1][kMonteCarloStatistics] = true;
  fIsRelevant[1][kMonteCarloNonClosure] = false;
  fIsRelevant[1][kAll] = true;

  for(int iUncertainty = 0; iUncertainty < knUncertaintySources; iUncertainty++){
    fSourceStatus[iUncertainty] = kStatusNotEvaluated;
  }
}

/*
 * Constructor
 */
SystematicUncertaintyOrganizer::SystematicUncertaintyOrganizer(TFile* inputFile) :
  SystematicUncertaintyOrganizer()
{
  ReadInputFile(inputFile);
}

/*
 * Copy constructor
 */
SystematicUncertaintyOrganizer::SystematicUncertaintyOrganizer(const SystematicUncertaintyOrganizer& in) :
  SystematicUncertaintyOrganizer()
{
  // Copy constructor
  for(int iCentrality = 0; iCentrality < kMaxCentralityBins; iCentrality++){
    for(int iJetPt = 0; iJetPt < kMaxJetPtBinsEEC; iJetPt++){
      for(int iTrackPt = 0; iTrackPt < kMaxTrackPtBinsEEC; iTrackPt++){
        for(int iUncertainty = 0; iUncertainty < knUncertaintySources; iUncertainty++){
          fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][iUncertainty] = in.fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][iUncertainty];
        } // Uncertainty loop
      } // Track pT loop
    } // Jet pT loop
  } // Centrality loop
  for(int iUncertainty = 0; iUncertainty < knUncertaintySources; iUncertainty++){
    fSystematicsGroupFlag[iUncertainty] = in.fSystematicsGroupFlag[iUncertainty];
    fUncertaintyColor[iUncertainty] = in.fUncertaintyColor[iUncertainty];
    fIsRelevant[0][iUncertainty] = in.fIsRelevant[0][iUncertainty];
    fIsRelevant[1][iUncertainty] = in.fIsRelevant[1][iUncertainty];
    fSourceStatus[iUncertainty] = in.fSourceStatus[iUncertainty];
  }
  fIsHeavyIonSystem = in.fIsHeavyIonSystem;
}

// Read the input file containing the uncertainty histograms
void SystematicUncertaintyOrganizer::ReadInputFile(TFile* inputFile){
  
  // The systematic uncertainty estimation is done for all unfolded bins. Read the indices for those from the card
  EECCard* card = new EECCard(inputFile);
  const TString dataType = card->GetDataType();
  const TString altDataType = card->GetAlternativeDataType(false);
  const bool isPpSystem =
    dataType.Contains("pp") || dataType.Contains("Pp") || dataType.Contains("Pythia8") ||
    altDataType.Contains("pp") || altDataType.Contains("Pp") || altDataType.Contains("Pythia8");
  fIsHeavyIonSystem = !isPpSystem;
  if(dataType.Contains("OO") || dataType.Contains("ppRef") || altDataType.Contains("OO") || altDataType.Contains("ppRef")){
    ConfigureRun3PreliminaryStatus();
  }
  
  int firstStudiedCentralityBin = card->GetFirstUnfoldedCentralityBin();
  int lastStudiedCentralityBin = card->GetLastUnfoldedCentralityBin();
  
  int firstStudiedJetPtBinEEC = card->GetFirstUnfoldedJetPtBin();
  int lastStudiedJetPtBinEEC = card->GetLastUnfoldedJetPtBin();
  
  int firstStudiedTrackPtBinEEC = card->GetFirstUnfoldedTrackPtBin();
  int lastStudiedTrackPtBinEEC = card->GetLastUnfoldedTrackPtBin();
  delete card;

  // Helper variables
  TString saveName;
  
  // Read the uncertainties from the file
  for(int iCentrality = firstStudiedCentralityBin; iCentrality <= lastStudiedCentralityBin; iCentrality++){
    for(int iJetPt = firstStudiedJetPtBinEEC; iJetPt <= lastStudiedJetPtBinEEC; iJetPt++){
      for(int iTrackPt = firstStudiedTrackPtBinEEC; iTrackPt <= lastStudiedTrackPtBinEEC; iTrackPt++){
        for(int iUncertainty = 0; iUncertainty < knUncertaintySources; iUncertainty++){
          saveName = Form("systematicUncertainty_%s_C%dJ%dT%d", fSystematicUncertaintyName[iUncertainty].Data(), iCentrality, iJetPt, iTrackPt);
          fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][iUncertainty] = (TH1D*) inputFile->Get(saveName);
        } // Uncertainty loop
      } // Track pT loop
    } // Jet pT loop
  } // Centrality loop
  
  // ============================================================================================= //
  // For all the uncertainty sources that are not defined in the file, set the uncertainty to zero //
  // ============================================================================================= //

  // First, find at least one histogram that is not NULL
  TH1D* exampleHistogram = nullptr;
  for(int iCentrality = firstStudiedCentralityBin; iCentrality <= lastStudiedCentralityBin && exampleHistogram == nullptr; iCentrality++){
    for(int iJetPt = firstStudiedJetPtBinEEC; iJetPt <= lastStudiedJetPtBinEEC && exampleHistogram == nullptr; iJetPt++){
      for(int iTrackPt = firstStudiedTrackPtBinEEC; iTrackPt <= lastStudiedTrackPtBinEEC && exampleHistogram == nullptr; iTrackPt++){
        for(int iUncertainty = 0; iUncertainty < knUncertaintySources; iUncertainty++){
          if(fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][iUncertainty] != NULL){
            exampleHistogram = fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][iUncertainty];
            break;
          }
        } // Uncertainty loop
      } // Track pT loop
    } // Jet pT loop
  } // Centrality loop

  // Without a template histogram there is no binning for the zero-error fallback.
  if(exampleHistogram == nullptr){
    throw std::runtime_error(Form("SystematicUncertaintyOrganizer::ReadInputFile: no systematic uncertainty histograms found in '%s' for C[%d,%d], J[%d,%d], T[%d,%d]; cannot infer histogram binning",
                                  inputFile->GetName(), firstStudiedCentralityBin, lastStudiedCentralityBin,
                                  firstStudiedJetPtBinEEC, lastStudiedJetPtBinEEC,
                                  firstStudiedTrackPtBinEEC, lastStudiedTrackPtBinEEC));
  }

  // Find all histograms that are NULL, and set them as error zero histograms
  for(int iCentrality = firstStudiedCentralityBin; iCentrality <= lastStudiedCentralityBin; iCentrality++){
    for(int iJetPt = firstStudiedJetPtBinEEC; iJetPt <= lastStudiedJetPtBinEEC; iJetPt++){
      for(int iTrackPt = firstStudiedTrackPtBinEEC; iTrackPt <= lastStudiedTrackPtBinEEC; iTrackPt++){
        for(int iUncertainty = 0; iUncertainty < knUncertaintySources; iUncertainty++){
          if(fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][iUncertainty] == NULL){
            fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][iUncertainty] = (TH1D*) exampleHistogram->Clone(Form("zeroErrorHistogram%d%d%d%d", iCentrality, iJetPt, iTrackPt, iUncertainty));
            for(int iBin = 1; iBin <= exampleHistogram->GetNbinsX(); iBin++){
              fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][iUncertainty]->SetBinError(iBin, 0);
            } 
          }
        } // Uncertainty loop
      } // Track pT loop
    } // Jet pT loop
  } // Centrality loop

  // Sync per-source TNamed status metadata written by produceANSystematicsResults.py when present
  const int sysIdx = fIsHeavyIonSystem ? 1 : 0;
  for(int iUncertainty = 0; iUncertainty < knUncertaintySources; iUncertainty++){
    TNamed* statusTag = dynamic_cast<TNamed*>(inputFile->Get(Form("source_status_%s", fSystematicUncertaintyName[iUncertainty].Data())));
    if(!statusTag) continue;
    const TString st = statusTag->GetTitle();
    if(st == "EVALUATED_DATA"){
      fSourceStatus[iUncertainty] = kStatusEvaluatedData;
      fIsRelevant[sysIdx][iUncertainty] = true;
    } else if(st == "PLACEHOLDER_PENDING_RUN3_INPUT"){
      fSourceStatus[iUncertainty] = kStatusPlaceholderPendingRun3;
      fIsRelevant[sysIdx][iUncertainty] = false;
    } else if(st == "VALIDATED_MC"){
      fSourceStatus[iUncertainty] = kStatusValidatedMC;
      fIsRelevant[sysIdx][iUncertainty] = false;
    } else if(st == "READY_IMPLEMENTED"){
      fSourceStatus[iUncertainty] = kStatusReadyImplemented;
      fIsRelevant[sysIdx][iUncertainty] = false;
    } else if(st.Contains("DEFERRED_BY_OWNER")){
      fSourceStatus[iUncertainty] = kStatusDeferredByOwner;
      fIsRelevant[sysIdx][iUncertainty] = false;
    } else if(st.Contains("NOT_EVALUATED") || st.Contains("NOT_APPLICABLE")){
      fSourceStatus[iUncertainty] = kStatusNotEvaluated;
      fIsRelevant[sysIdx][iUncertainty] = false;
    }
  }
  
}

// Getter for absolute systematic uncertainty for energy-energy correlators
TH1D* SystematicUncertaintyOrganizer::GetSystematicUncertainty(const int iCentrality, const int iJetPt, const int iTrackPt, const int iUncertainty) const{
  
  // Return the uncertainty in the selected bin
  return fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][iUncertainty];
}

// Combine a predefined group of systematic uncertainty sources (respecting active fIsRelevant flags)
TH1D* SystematicUncertaintyOrganizer::CombineUncertaintySources(const int iCentrality, const int iJetPt, const int iTrackPt, const int iGroup, const char* newName) const{
  if(iCentrality < 0 || iCentrality >= kMaxCentralityBins ||
     iJetPt < 0 || iJetPt >= kMaxJetPtBinsEEC ||
     iTrackPt < 0 || iTrackPt >= kMaxTrackPtBinsEEC ||
     fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][kAll] == NULL){
    return nullptr;
  }
  TH1D* uncertaintyHistogram = (TH1D*) fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][kAll]->Clone(Form("%s%d%d%d", newName, iCentrality, iJetPt, iTrackPt));

  const int sysIdx = fIsHeavyIonSystem ? 1 : 0;
  double sumOfSquares = 0;
  for(int iBin = 1; iBin <= uncertaintyHistogram->GetNbinsX(); iBin++){
    sumOfSquares = 0;
    for(int iUncertainty = 0; iUncertainty < kAll; iUncertainty++){
      if(!fIsRelevant[sysIdx][iUncertainty]) continue;
      if(iGroup == kGroupForAll || fSystematicsGroupFlag[iUncertainty] == iGroup){
        sumOfSquares = sumOfSquares + TMath::Power(fhEnergyEnergyCorrelatorUncertainty[iCentrality][iJetPt][iTrackPt][iUncertainty]->GetBinError(iBin), 2);
      }
    }  // Uncertainty type loop
    uncertaintyHistogram->SetBinError(iBin, TMath::Sqrt(sumOfSquares));
  }  // Bin loop

  return uncertaintyHistogram;
}

// Getter for the absolute systematic uncertainty from all sources correlated in DeltaR
TH1D* SystematicUncertaintyOrganizer::GetCorrelatedSystematicUncertainty(const int iCentrality, const int iJetPt, const int iTrackPt) const{
  return CombineUncertaintySources(iCentrality, iJetPt, iTrackPt, kCorrelatedInDeltaR, "correlatedUncertainties");
}

// Getter for the absolute systematic uncertainty from all sources not correlated in DeltaR
TH1D* SystematicUncertaintyOrganizer::GetUncorrelatedSystematicUncertainty(const int iCentrality, const int iJetPt, const int iTrackPt) const{
  return CombineUncertaintySources(iCentrality, iJetPt, iTrackPt, kUncorrelatedInDeltaR, "uncorrelatedUncertainties");
}

// Getter for the combined total systematic uncertainty from all relevant active sources
TH1D* SystematicUncertaintyOrganizer::GetTotalCombinedSystematicUncertainty(const int iCentrality, const int iJetPt, const int iTrackPt) const{
  return CombineUncertaintySources(iCentrality, iJetPt, iTrackPt, kGroupForAll, "totalCombinedUncertainties");
}

// Getter for a name for the source of systematic uncertainty
TString SystematicUncertaintyOrganizer::GetSystematicUncertaintyName(const int iUncertainty) const{
  return fSystematicUncertaintyName[iUncertainty];
}

// Getter for a name suitable for a legend for the source of systematic uncertainty
TString SystematicUncertaintyOrganizer::GetSystematicUncertaintyLegendName(const int iUncertainty) const{
  return fSystematicUncertaintyLegendName[iUncertainty];
}


// Getter for an axis name for the source of systematic uncertainty
TString SystematicUncertaintyOrganizer::GetUncertaintyAxisName(const int iUncertainty) const{
  return fUncertaintyAxisName[iUncertainty];
}

// Getter for an axis name for the source of systematic uncertainty
int SystematicUncertaintyOrganizer::GetNUncertaintySources() const{
  return knUncertaintySources;
}

// Getter for standardized color for each systematic uncertainty source
int SystematicUncertaintyOrganizer::GetUncertaintyColor(const int iUncertainty) const{
  return fUncertaintyColor[iUncertainty];
}

// Getter for DeltaR correlation group flag for each systematic uncertainty source
int SystematicUncertaintyOrganizer::GetSystematicUncertaintyGroup(const int iUncertainty) const{
  return fSystematicsGroupFlag[iUncertainty];
}

// Getter for information if a systematic uncertainty is relevant for pp
bool SystematicUncertaintyOrganizer::GetSystematicUncertaintyRelevancyForPp(const int iUncertainty) const{
  return GetSystematicUncertaintyRelevancy(iUncertainty, false);
}

// Getter for information if a systematic uncertainty is relevant for PbPb
bool SystematicUncertaintyOrganizer::GetSystematicUncertaintyRelevancyForPbPb(const int iUncertainty) const{
  return GetSystematicUncertaintyRelevancy(iUncertainty, true);
}

// Getter for information if a systematic uncertainty is relevant for a system (pp or PbPb)
bool SystematicUncertaintyOrganizer::GetSystematicUncertaintyRelevancy(const int iUncertainty, const bool isPbPb) const{
  return fIsRelevant[isPbPb][iUncertainty];
}

void SystematicUncertaintyOrganizer::SetIsHeavyIonSystem(const bool isHeavyIon){
  fIsHeavyIonSystem = isHeavyIon;
}

bool SystematicUncertaintyOrganizer::GetIsHeavyIonSystem() const{
  return fIsHeavyIonSystem;
}

// Toggle PRE (pre-unfolding subtraction, Run-3 default: kSignalToBackgroundRatio disabled) vs POST (legacy Run-2) mode
void SystematicUncertaintyOrganizer::SetPreUnfoldingSubtractionMode(const bool preUnfolding){
  fIsRelevant[0][kSignalToBackgroundRatio] = false;
  fIsRelevant[1][kSignalToBackgroundRatio] = !preUnfolding;
  fSystematicsGroupFlag[kSignalToBackgroundRatio] = preUnfolding ? kSkipped : kCorrelatedInDeltaR;
  fSystematicsGroupFlag[kBackgroundSubtraction] = kCorrelatedInDeltaR;
}

void SystematicUncertaintyOrganizer::SetSourceStatus(const int iUncertainty, const enumUncertaintyStatus status){
  if(iUncertainty >= 0 && iUncertainty < knUncertaintySources){
    fSourceStatus[iUncertainty] = status;
  }
}

SystematicUncertaintyOrganizer::enumUncertaintyStatus SystematicUncertaintyOrganizer::GetSourceStatus(const int iUncertainty) const{
  if(iUncertainty < 0 || iUncertainty >= knUncertaintySources) return kStatusNotEvaluated;
  return fSourceStatus[iUncertainty];
}

TString SystematicUncertaintyOrganizer::GetSourceStatusString(const int iUncertainty) const{
  switch(GetSourceStatus(iUncertainty)){
    case kStatusDeferredByOwner: return "DEFERRED_BY_OWNER / PENDING_CALIBRATION_INPUT";
    case kStatusPlaceholderPendingRun3: return "PLACEHOLDER_PENDING_RUN3_INPUT";
    case kStatusReadyImplemented: return "READY_IMPLEMENTED";
    case kStatusValidatedMC: return "VALIDATED_MC";
    case kStatusEvaluatedData: return "EVALUATED_DATA";
    case kStatusNotEvaluated:
    default: return "NOT_EVALUATED";
  }
}

void SystematicUncertaintyOrganizer::ConfigureRun3PreliminaryStatus(){
  // Tier A: Pure Run-3 evaluated today (OO has 7 active sources; ppRef has 4 active sources)
  fSourceStatus[kUnfoldingTruth] = kStatusEvaluatedData;
  fSourceStatus[kUnfoldingIterations] = kStatusEvaluatedData;
  fSourceStatus[kSingleTrackEfficiency] = kStatusEvaluatedData;
  fSourceStatus[kMonteCarloStatistics] = kStatusEvaluatedData;
  fSourceStatus[kBackgroundSubtraction] = fIsHeavyIonSystem ? kStatusEvaluatedData : kStatusPlaceholderPendingRun3;
  fSourceStatus[kTrackPairEfficiency] = fIsHeavyIonSystem ? kStatusEvaluatedData : kStatusPlaceholderPendingRun3;
  fSourceStatus[kCentralityShift] = fIsHeavyIonSystem ? kStatusEvaluatedData : kStatusNotEvaluated;

  // Tier B: Explicit 0% holders pending official Run-3 POG inputs or HiForest Loose/Tight passes
  // (3 pending holders in OO: JES, JER, trackSelection; 5 in ppRef: + trackPairEfficiency, backgroundSubtraction)
  fSourceStatus[kJetEnergyResolution] = kStatusPlaceholderPendingRun3;
  fSourceStatus[kJetEnergyScale] = kStatusPlaceholderPendingRun3;
  fSourceStatus[kTrackSelection] = kStatusPlaceholderPendingRun3;

  // Tier C: Excluded by construction / validated closed in Run-3 PRE mode
  fSourceStatus[kSignalToBackgroundRatio] = kStatusNotEvaluated;
  fSourceStatus[kMonteCarloNonClosure] = kStatusValidatedMC;
  fSourceStatus[kAll] = kStatusEvaluatedData;

  fUncertaintyColor[kSingleTrackEfficiency] = kMagenta+2;
  fSystematicsGroupFlag[kBackgroundSubtraction] = kCorrelatedInDeltaR;
  fSystematicsGroupFlag[kSingleTrackEfficiency] = kUncorrelatedInDeltaR;
  fSystematicsGroupFlag[kTrackPairEfficiency] = kUncorrelatedInDeltaR;
  fSystematicsGroupFlag[kCentralityShift] = fIsHeavyIonSystem ? kCorrelatedInDeltaR : kSkipped;
  fSystematicsGroupFlag[kSignalToBackgroundRatio] = kSkipped;
  fSystematicsGroupFlag[kMonteCarloNonClosure] = kSkipped;

  // ppRef (index 0): Tier-A unfoldingTruth, unfoldingIterations, trackEfficiency, monteCarloStatistics active
  fIsRelevant[0][kJetEnergyResolution] = false;
  fIsRelevant[0][kJetEnergyScale] = false;
  fIsRelevant[0][kUnfoldingTruth] = true;
  fIsRelevant[0][kUnfoldingIterations] = true;
  fIsRelevant[0][kTrackSelection] = false;
  fIsRelevant[0][kSingleTrackEfficiency] = true;
  fIsRelevant[0][kTrackPairEfficiency] = false;
  fIsRelevant[0][kBackgroundSubtraction] = false;
  fIsRelevant[0][kSignalToBackgroundRatio] = false;
  fIsRelevant[0][kCentralityShift] = false;
  fIsRelevant[0][kMonteCarloStatistics] = true;
  fIsRelevant[0][kMonteCarloNonClosure] = false;
  fIsRelevant[0][kAll] = true;

  // OO (index 1): Tier-A unfoldingTruth, unfoldingIterations, trackEfficiency, trackPairEfficiency,
  // backgroundSubtraction, centralityShift (0.0 in 0-100% noCentSel by construction), monteCarloStatistics active
  fIsRelevant[1][kJetEnergyResolution] = false;
  fIsRelevant[1][kJetEnergyScale] = false;
  fIsRelevant[1][kUnfoldingTruth] = true;
  fIsRelevant[1][kUnfoldingIterations] = true;
  fIsRelevant[1][kTrackSelection] = false;
  fIsRelevant[1][kSingleTrackEfficiency] = true;
  fIsRelevant[1][kTrackPairEfficiency] = true;
  fIsRelevant[1][kBackgroundSubtraction] = true;
  fIsRelevant[1][kSignalToBackgroundRatio] = false;
  fIsRelevant[1][kCentralityShift] = true;
  fIsRelevant[1][kMonteCarloStatistics] = true;
  fIsRelevant[1][kMonteCarloNonClosure] = false;
  fIsRelevant[1][kAll] = true;
}
