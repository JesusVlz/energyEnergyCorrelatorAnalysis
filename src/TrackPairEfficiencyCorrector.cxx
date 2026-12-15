/*
 * Implementation of the TrackPairEfficiencyCorrector class
 */

// Own includes
#include "TrackPairEfficiencyCorrector.h"
#include "Run3PairTableSanitizer.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <sstream>
#include <TObjString.h>

/*
 * Contructor
 */
TrackPairEfficiencyCorrector::TrackPairEfficiencyCorrector() :
  fCard(NULL),
  fInputFile(NULL),
  fnCentralityBins(0),
  fnTrackPtBins(0),
  fnJetPtBins(0),
  fDisableCorrection(false),
  fUseSmoothedCorrection(false),
  fIsPbPbData(false)
{
  for(int iCentrality = 0; iCentrality < kMaxCentralityBins; iCentrality++){
    for(int iTriggerPt = 0; iTriggerPt < kMaxTrackPtBins; iTriggerPt++){
      for(int iAssociatedPt = 0; iAssociatedPt < kMaxTrackPtBins; iAssociatedPt++){
        fCorrectionTable[iCentrality][iTriggerPt][iAssociatedPt] = NULL;
        for(int iJetPt = 0; iJetPt < kMaxJetPtBins; iJetPt++){
          fCorrectionTableCloseToJet[iCentrality][iTriggerPt][iAssociatedPt][iJetPt] = NULL;
        } // Jet pT loop
      } // Associated pT loop
    } // Trigger pT loop
  } // Centrality loop
}

/*
 * Custom constructor
 */
TrackPairEfficiencyCorrector::TrackPairEfficiencyCorrector(TString inputFileName, bool useSmoothedCorrection, bool isPbPbData) :
  TrackPairEfficiencyCorrector()
{
  fInputFile = TFile::Open(inputFileName);
  fUseSmoothedCorrection = useSmoothedCorrection;
  fIsPbPbData = isPbPbData;
  ReadCorrectionTables();
}

/*
 * Destructor
 */
TrackPairEfficiencyCorrector::~TrackPairEfficiencyCorrector(){
  delete fCard;
  fCard = nullptr;
  if(fInputFile){
    fInputFile->Close();
    delete fInputFile;
    fInputFile = nullptr;
  }
  for(int iCentrality = 0; iCentrality < kMaxCentralityBins; iCentrality++){
    for(int iTriggerPt = 0; iTriggerPt < kMaxTrackPtBins; iTriggerPt++){
      for(int iAssociatedPt = 0; iAssociatedPt < kMaxTrackPtBins; iAssociatedPt++){
        delete fCorrectionTable[iCentrality][iTriggerPt][iAssociatedPt];
        fCorrectionTable[iCentrality][iTriggerPt][iAssociatedPt] = nullptr;
        for(int iJetPt = 0; iJetPt < kMaxJetPtBins; iJetPt++){
          delete fCorrectionTableCloseToJet[iCentrality][iTriggerPt][iAssociatedPt][iJetPt];
          fCorrectionTableCloseToJet[iCentrality][iTriggerPt][iAssociatedPt][iJetPt] = nullptr;
        }
      }
    }
  }
}

/*
 * Read the track pair efficiency correction tables from the file
 */
void TrackPairEfficiencyCorrector::ReadCorrectionTables(){
  
  if(!fInputFile || fInputFile->IsZombie())
    throw std::runtime_error("Cannot open track-pair correction file");
  fIsRun3Table = fInputFile->Get("Run3PairCorrectionVersion") != nullptr;
  if(fIsRun3Table && fUseSmoothedCorrection)
    throw std::invalid_argument("Run-3 pair table has no smoothed prescription");

  // The first Run-3 schema represented unsupported cells only by NaN. Later
  // exporters also persist _valid masks; a finite value cannot override mask 0.
  auto* versionObject=fInputFile->Get("Run3PairCorrectionVersion");
  const TString run3Version=dynamic_cast<TObjString*>(versionObject)
    ? static_cast<TObjString*>(versionObject)->GetString()
    : TString(versionObject ? versionObject->GetTitle() : "");
  const bool requireSupportMask=fIsRun3Table && run3Version!="run3-an751-v1";

  // Read card from inputfile
  fCard = new BinningCard(fInputFile);
  
  // Read the dimensions of the arrays from the card
  fnCentralityBins = fCard->GetNCentralityBins();
  fnTrackPtBins = fCard->GetNTrackPairPtBins();
  fnJetPtBins = fCard->GetNJetPtBins();
  
  if(fnCentralityBins < 1 || fnCentralityBins > kMaxCentralityBins ||
     fnTrackPtBins < 1 || fnTrackPtBins > kMaxTrackPtBins ||
     fnJetPtBins < 1 || fnJetPtBins > kMaxJetPtBins)
    throw std::runtime_error("Invalid track-pair correction table dimensions");

  // Read the centrality bin borders from the card
  for(int iCentrality = 0; iCentrality < fnCentralityBins; iCentrality++){
    fCentralityBinBorders[iCentrality] = fCard->GetLowBinBorderCentrality(iCentrality);
  }
  fCentralityBinBorders[fnCentralityBins] = fCard->GetHighBinBorderCentrality(fnCentralityBins-1);
  
  // Read the track pT bin borders from the card
  for(int iTrackPt = 0; iTrackPt < fnTrackPtBins; iTrackPt++){
    fTrackPtBinBorders[iTrackPt] = fCard->GetLowBinBorderTrackPairPt(iTrackPt);
  }
  fTrackPtBinBorders[fnTrackPtBins] = fCard->GetHighBinBorderTrackPairPt(fnTrackPtBins-1);

  // Read the jet pT bin borders from the card
  for(int iJetPt = 0; iJetPt < fnJetPtBins; iJetPt++){
    fJetPtBinBorders[iJetPt] = fCard->GetLowBinBorderJetPt(iJetPt);
  }
  fJetPtBinBorders[fnJetPtBins] = fCard->GetHighBinBorderJetPt(fnJetPtBins-1);
  
  // Select the correct name for the corrections
  const char* smoothString = fUseSmoothedCorrection ? "smoothedT" : "t";

  // Read all the tables from the file
  for(int iCentrality = 0; iCentrality < fnCentralityBins; iCentrality++){
    for(int iTriggerPt = 0; iTriggerPt < fnTrackPtBins; iTriggerPt++){
      for(int iAssociatedPt = 0; iAssociatedPt <= iTriggerPt; iAssociatedPt++){
        fCorrectionTable[iCentrality][iTriggerPt][iAssociatedPt] = (TH1D*) fInputFile->Get(Form("%srackPairEfficiencyCorrection_C%dT%dA%d", smoothString, iCentrality, iTriggerPt, iAssociatedPt));
        if(fCorrectionTable[iCentrality][iTriggerPt][iAssociatedPt]){
          fCorrectionTable[iCentrality][iTriggerPt][iAssociatedPt]->SetDirectory(nullptr);
          if(fIsRun3Table) ApplyRun3SupportMask(fCorrectionTable[iCentrality][iTriggerPt][iAssociatedPt],requireSupportMask);
        }
        for(int iJetPt = 0; iJetPt < fnJetPtBins; iJetPt++){
          fCorrectionTableCloseToJet[iCentrality][iTriggerPt][iAssociatedPt][iJetPt] = (TH1D*) fInputFile->Get(Form("%srackPairEfficiencyCorrectionCloseToJet_C%dT%dA%dJ%d", smoothString, iCentrality, iTriggerPt, iAssociatedPt, iJetPt));
          if(fCorrectionTableCloseToJet[iCentrality][iTriggerPt][iAssociatedPt][iJetPt]){
            fCorrectionTableCloseToJet[iCentrality][iTriggerPt][iAssociatedPt][iJetPt]->SetDirectory(nullptr);
            if(fIsRun3Table) ApplyRun3SupportMask(fCorrectionTableCloseToJet[iCentrality][iTriggerPt][iAssociatedPt][iJetPt],requireSupportMask);
          }
        }
      }
    }
  }

  delete fCard;
  fCard = nullptr;
  if(fInputFile){
    fInputFile->Close();
    delete fInputFile;
    fInputFile = nullptr;
  }
}

// Sanitize only the detached in-memory lookup copy; never rewrite the payload.
void TrackPairEfficiencyCorrector::ApplyRun3SupportMask(TH1D* table, bool requireMask){
  auto* mask=dynamic_cast<TH1*>(fInputFile->Get(TString(table->GetName())+"_valid"));
  if(!mask){if(requireMask)throw std::runtime_error(std::string("Missing Run-3 pair support mask: ")+table->GetName());return;}
  if(mask->GetDimension()!=1 || mask->GetNbinsX()!=table->GetNbinsX())throw std::runtime_error("Run-3 pair support-mask dimensions differ");
  for(int edge=1;edge<=table->GetNbinsX()+1;++edge)if(mask->GetXaxis()->GetBinLowEdge(edge)!=table->GetXaxis()->GetBinLowEdge(edge))throw std::runtime_error("Run-3 pair support-mask angular edges differ");
  for(int bin=0;bin<table->GetNcells();++bin){
    const double valid=mask->GetBinContent(bin);
    if(valid!=0 && valid!=1)throw std::runtime_error("Run-3 pair support mask is not binary");
    if(valid==0){table->SetBinContent(bin,std::numeric_limits<double>::quiet_NaN());continue;}
    const double ratio=table->GetBinContent(bin);
    if(!std::isfinite(ratio) || ratio<=0)throw std::runtime_error("Run-3 pair mask claims support for invalid ratio");
  }
  SanitizeRun3WeightedTable(table);
}

void TrackPairEfficiencyCorrector::SanitizeRun3WeightedTable(TH1D* table){
  if(!table || !fInputFile || table->GetNbinsX()!=32) return;
  auto* genHist=dynamic_cast<TH1*>(fInputFile->Get(TString(table->GetName())+"_genPairs"));
  auto* recoHist=dynamic_cast<TH1*>(fInputFile->Get(TString(table->GetName())+"_recoPairs"));
  if(!genHist || !recoHist || genHist->GetNbinsX()!=32 || recoHist->GetNbinsX()!=32) return;

  double drLo[32], drHi[32], genPairs[32], recoPairs[32], ratio[32];
  int valid[32];
  for(int b=0;b<32;++b){
    const int bin=b+1;
    drLo[b]=table->GetXaxis()->GetBinLowEdge(bin);
    drHi[b]=table->GetXaxis()->GetBinUpEdge(bin);
    genPairs[b]=genHist->GetBinContent(bin);
    recoPairs[b]=recoHist->GetBinContent(bin);
    ratio[b]=table->GetBinContent(bin);
    valid[b]=(std::isfinite(ratio[b]) && ratio[b]>0.0) ? 1 : 0;
  }
  EECRun3Pair::SanitizePairBins32(drLo,drHi,genPairs,recoPairs,ratio,valid);
  const double nan=std::numeric_limits<double>::quiet_NaN();
  for(int b=0;b<32;++b){
    const int bin=b+1;
    if(valid[b]==1 && std::isfinite(ratio[b]) && ratio[b]>0.0){
      table->SetBinContent(bin,ratio[b]);
    }else{
      table->SetBinContent(bin,nan);
      table->SetBinError(bin,0.0);
    }
  }
}

/*
 * Find a bin index from an array
 */
int TrackPairEfficiencyCorrector::FindBinIndex(const double* array, const int nBins, const double value) const{
  
  // If the value is below the lowest index, just use the lowest index
  if(value < array[0]) return 0;
  
  // Find the value from the arrey and return the bin index
  for(int iBin = 0; iBin < nBins; iBin++){
    if(value < array[iBin+1]) return iBin;
  }
  
  // If the value is higher than the upper bin border, just use the highest index
  return nBins-1;
}


/*
 * Find centrality bin index
 */
int TrackPairEfficiencyCorrector::FindCentralityBin(const double centrality) const{
  return FindBinIndex(fCentralityBinBorders, fnCentralityBins, centrality);
}

/*
 * Find track pT bin index
 */
int TrackPairEfficiencyCorrector::FindTrackPtBin(const double trackPt) const{
  return FindBinIndex(fTrackPtBinBorders, fnTrackPtBins, trackPt);
}

/*
 * Find jet pT bin index
 */
int TrackPairEfficiencyCorrector::FindJetPtBin(const double jetPt) const{
  return FindBinIndex(fJetPtBinBorders, fnJetPtBins, jetPt);
}

/*
 * Get the weight to be given to the reflected cone track based on a data study
 *
 *  const double deltaR = DeltaR between the two tracks
 *  const double centrality = Centrality of the event
 *  const double triggerPt = Trigger particle pT
 *  const double associatedPt = Associated particle pT
 *
 *  return: std::pair<double,double> where the first number is the correction, and the second is the error of the track pair efficiency
 */
std::pair<double,double> TrackPairEfficiencyCorrector::GetTrackPairEfficiencyCorrection(const double deltaR, const double centrality, const double triggerPt, const double associatedPt, const double jetPt) const{
  
  if(fDisableCorrection) return std::make_pair(1,0);

  // Run-3 tables use the same AN histogram convention: normalized reco/gen.
  // Unsupported bins stay unsupported, including outside the stored axes.
  // A supported all-event (jet-independent) table is the only sparse fallback.
  if(fIsRun3Table){
    if(!std::isfinite(triggerPt) || !std::isfinite(associatedPt) || !std::isfinite(jetPt))
      throw std::out_of_range("Nonfinite Run-3 pair coordinates");
    const auto boundedBin = [](const double* edges, int n, double x){
      if(!std::isfinite(x) || x < edges[0] || x >= edges[n]) return -1;
      return static_cast<int>(std::upper_bound(edges, edges+n+1, x)-edges)-1;
    };
    const int c = boundedBin(fCentralityBinBorders, fnCentralityBins, centrality);
    const int t = boundedBin(fTrackPtBinBorders, fnTrackPtBins, std::max(triggerPt, associatedPt));
    const int a = boundedBin(fTrackPtBinBorders, fnTrackPtBins, std::min(triggerPt, associatedPt));
    const int j = boundedBin(fJetPtBinBorders, fnJetPtBins, jetPt);
    const auto inverse = [deltaR](TH1D* h){
      if(!h || !std::isfinite(deltaR) || deltaR < h->GetXaxis()->GetXmin() ||
         deltaR >= h->GetXaxis()->GetXmax()) return std::numeric_limits<double>::quiet_NaN();
      const double ratio = h->GetBinContent(h->FindFixBin(deltaR));
      if(!(std::isfinite(ratio) && ratio > 0)) return std::numeric_limits<double>::quiet_NaN();
      const double corr = 1.0/ratio;
      // Reject unphysical weighted-MC tail spikes so lookup falls back cleanly.
      return (corr >= 0.2 && corr <= 5.0) ? corr : std::numeric_limits<double>::quiet_NaN();
    };
    if(c >= 0 && t >= 0 && a >= 0){
      // Skip CloseToJet when the two track-pT lower bin edges already equal/exceed the jet-pT upper bin edge.
      const bool kinematicallySupportedInJet = (j >= 0) &&
        ((fTrackPtBinBorders[t] + fTrackPtBinBorders[a]) < fJetPtBinBorders[j + 1]);
      if(kinematicallySupportedInJet){
        const double value = inverse(fCorrectionTableCloseToJet[c][t][a][j]);
        // Table-statistics uncertainty requires training-event replicas; it is
        // intentionally not replaced with an independent-pair Poisson error.
        if(std::isfinite(value)){ fLastLookupKind=0; return std::make_pair(value, 0.0); }
      }
      // A positive, out-of-domain jet pT is not a request for an inclusive map.
      if(jetPt < 0 || j >= 0){
        const double value = inverse(fCorrectionTable[c][t][a]);
        if(std::isfinite(value)){ fLastLookupKind=(jetPt<0?2:1); return std::make_pair(value, 0.0); }
      }
    }
    // Fallback to unity correction (1.0, 0.0) for sparse/empty bins (e.g. very small deltaR)
    // instead of aborting the job with std::out_of_range.
    fLastLookupKind = -1;
    return std::make_pair(1.0, 0.0);
  }

  // We do not need to correct anything above 0.4, since that is outside of the analysis range
  if(deltaR > 0.4) return std::make_pair(1,0);

  // Find the higher and lower pT from trigger and associated particles
  double higherPt = triggerPt;
  double lowerPt = associatedPt;
  if(associatedPt > triggerPt){
    higherPt = associatedPt;
    lowerPt = triggerPt;
  }

  // Determine the correct bin from the centrality and track pT values
  int iCentrality = FindCentralityBin(centrality);
  int iTriggerPt = FindTrackPtBin(higherPt);
  int iAssociatedPt = FindTrackPtBin(lowerPt);
  double correction = 1;
  double error = 0;
  bool skipJetCorrection = false;

  // If jet pT is given, use the correction with jet pT bins
  if(jetPt > 0) {

    // For pp, in some of the highest bins there is not enough statistics close to the jets. Use the correction without jets in these cases
    if(!fIsPbPbData){
      if(higherPt > 50 && lowerPt > 20){
        skipJetCorrection = true;
      } else if (higherPt > 100){
        skipJetCorrection = true;
      }
    }

    // For PbPb, in some of the highest bins there is not enough statistics close to the jets. Use the correction without jets in these cases
    if(fIsPbPbData){
      if(higherPt > 50 && lowerPt > 12){
        skipJetCorrection = true;
      } else if (higherPt > 20 && lowerPt > 20){
        skipJetCorrection = true;
      }
    }

    // If we are in bins where the statistics is not a problem, do the correction in jet pT bins
    if(!skipJetCorrection){

      // For small deltaR, proceed with the correction
      int iJetPt = FindJetPtBin(jetPt);

      correction = 1.0/fCorrectionTableCloseToJet[iCentrality][iTriggerPt][iAssociatedPt][iJetPt]->GetBinContent(fCorrectionTableCloseToJet[iCentrality][iTriggerPt][iAssociatedPt][iJetPt]->FindBin(deltaR));
      error = fCorrectionTableCloseToJet[iCentrality][iTriggerPt][iAssociatedPt][iJetPt]->GetBinError(fCorrectionTableCloseToJet[iCentrality][iTriggerPt][iAssociatedPt][iJetPt]->FindBin(deltaR));

      // Check that the correction is sane
      if(1.0/correction > 0.01 && 1.0/correction < 2){
        return std::make_pair(correction,error);
      }

      // If the correction does not make sense, use the correction without jet pT bins instead
      std::cout << "Insane track pair efficiency correction in bin: triggerPt: " << iTriggerPt << " assoc pT: " << iAssociatedPt << " jetPt: " << iJetPt  << " deltaR: " << deltaR << std::endl;
      std::cout << "Using the correction without jets instead" << std::endl;

    } // If for not skipping the corrections
    
  } // If for correction with jet pT bins

  // For pp, in some of the highest bins we skip the correction since we only see fluctuations there
  if(!fIsPbPbData){
    if(higherPt > 100 && lowerPt > 50){
      if(deltaR > 0.02) return std::make_pair(1,0);
    }
  }

  // Also for PbPb, we do not apply the correction in the highest bins due to not having enough statistics
  if(fIsPbPbData){
    if(higherPt > 50){
      if(lowerPt > 50 && deltaR > 0.028) return std::make_pair(1,0);
      if(lowerPt > 20 && deltaR > 0.05) return std::make_pair(1,0);
      if(lowerPt > 16 && deltaR > 0.1) return std::make_pair(1,0);
    }
  }
    
  // Ensure that the trigger pT is higher than associated pT
  correction = 1.0/fCorrectionTable[iCentrality][iTriggerPt][iAssociatedPt]->GetBinContent(fCorrectionTable[iCentrality][iTriggerPt][iAssociatedPt]->FindBin(deltaR));
  error = fCorrectionTable[iCentrality][iTriggerPt][iAssociatedPt]->GetBinError(fCorrectionTable[iCentrality][iTriggerPt][iAssociatedPt]->FindBin(deltaR));
 
  return std::make_pair(correction, error);
}

// Getter for flag to disable the track pair efficiency correction
bool TrackPairEfficiencyCorrector::GetDisableCorrection(){
  return fDisableCorrection;
}

// Setter for disabling the correction
void TrackPairEfficiencyCorrector::SetDisableCorrection(const bool disable){
  fDisableCorrection = disable;
}