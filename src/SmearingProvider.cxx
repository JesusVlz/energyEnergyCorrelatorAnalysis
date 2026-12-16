/*
 * Implementation of the SmearingProvider class
 */

// Own includes
#include "SmearingProvider.h"
#include <memory>
#include <stdexcept>
#include <string>

/*
 * Contructor
 */
SmearingProvider::SmearingProvider() :
  fCard(NULL),
  fInputFile(NULL),
  fRng(0),
  fnCentralityBins(0),
  fnTrackPtBins(0),
  fnJetPtBins(0),
  fDisableSmearing(false),
  fHistogramName("particleDeltaRResponseMatrix"),
  fUseSmearingFactors(false),
  fIsPbPbData(false)
{
  // Initialize all histograms to NULL
  for(int iCentrality = 0; iCentrality < kMaxCentralityBins; iCentrality++){
    for(int iJetPt = 0; iJetPt < kMaxJetPtBins; iJetPt++){
      for(int iTrackPt = 0; iTrackPt < kMaxTrackPtBins; iTrackPt++){
        fSmearingFactors[iCentrality][iJetPt][iTrackPt] = NULL;
        fResponseMatrix[iCentrality][iJetPt][iTrackPt] = NULL;
      } // Track pT loop
    } // Jet pT loop
  } // Centrality loop
}

/*
 * Custom constructor
 */
SmearingProvider::SmearingProvider(TString inputFileName, TString histogramName, bool useSmearingFactors, bool isPbPbData) :
  fDisableSmearing(false),
  fHistogramName(histogramName),
  fUseSmearingFactors(useSmearingFactors),
  fIsPbPbData(isPbPbData)
{
  fInputFile = TFile::Open(inputFileName);
  if(!fInputFile || fInputFile->IsZombie()){
    throw std::runtime_error(std::string("SmearingProvider: cannot open smearing file ") + inputFileName.Data());
  }

  // Initialize the random number generator with a random seed
  fRng = new TRandom3();
  fRng->SetSeed(0);

  // Initialize all histograms to NULL
  for(int iCentrality = 0; iCentrality < kMaxCentralityBins; iCentrality++){
    for(int iJetPt = 0; iJetPt < kMaxJetPtBins; iJetPt++){
      for(int iTrackPt = 0; iTrackPt < kMaxTrackPtBins; iTrackPt++){
        fSmearingFactors[iCentrality][iJetPt][iTrackPt] = NULL;
        fResponseMatrix[iCentrality][iJetPt][iTrackPt] = NULL;
      } // Track pT loop
    } // Jet pT loop
  } // Centrality loop

  ReadSmearingTables();
}

/*
 * Read the smearing tables from the file
 */
void SmearingProvider::ReadSmearingTables(){
  if(!fInputFile || fInputFile->IsZombie()){
    throw std::runtime_error("SmearingProvider: input file is not open");
  }
  
  // Read card from inputfile
  fCard = new BinningCard(fInputFile);
  
  // Read the dimensions of the arrays from the card.
  // EECHistogramManager::WriteTrackParticleMatchingHistograms projects T%d over TrackPtBinEdgesEEC.
  const bool useEECTrackBins = (fCard->GetNTrackPtBinsEEC() > 0);
  fnCentralityBins = fCard->GetNCentralityBins();
  fnTrackPtBins = useEECTrackBins ? fCard->GetNTrackPtBinsEEC() : fCard->GetNTrackPtBins();
  fnJetPtBins = fCard->GetNJetPtBins();
  if(fnCentralityBins <= 0 || fnCentralityBins > kMaxCentralityBins ||
     fnTrackPtBins <= 0 || fnTrackPtBins > kMaxTrackPtBins ||
     fnJetPtBins <= 0 || fnJetPtBins > kMaxJetPtBins){
    throw std::runtime_error("SmearingProvider: invalid binning dimensions in smearing file");
  }
  
  // Read the centrality bin borders from the card
  for(int iCentrality = 0; iCentrality < fnCentralityBins; iCentrality++){
    fCentralityBinBorders[iCentrality] = fCard->GetLowBinBorderCentrality(iCentrality);
  }
  fCentralityBinBorders[fnCentralityBins] = fCard->GetHighBinBorderCentrality(fnCentralityBins-1);
  
  // Read the track pT bin borders from the card
  for(int iTrackPt = 0; iTrackPt < fnTrackPtBins; iTrackPt++){
    fTrackPtBinBorders[iTrackPt] = useEECTrackBins
      ? fCard->GetLowBinBorderTrackPtEEC(iTrackPt)
      : fCard->GetLowBinBorderTrackPt(iTrackPt);
  }
  fTrackPtBinBorders[fnTrackPtBins] = useEECTrackBins
    ? fCard->GetHighBinBorderTrackPtEEC(fnTrackPtBins-1)
    : fCard->GetHighBinBorderTrackPt(fnTrackPtBins-1);

  // Read the jet pT bin borders from the card
  for(int iJetPt = 0; iJetPt < fnJetPtBins; iJetPt++){
    fJetPtBinBorders[iJetPt] = fCard->GetLowBinBorderJetPt(iJetPt);
  }
  fJetPtBinBorders[fnJetPtBins] = fCard->GetHighBinBorderJetPt(fnJetPtBins-1);

  const int nRequiredCentralityBins = fIsPbPbData ? fnCentralityBins : 1;

  // Read all the smearing factors or response matrices from the file
  if(fUseSmearingFactors){
    for(int iCentrality = 0; iCentrality < nRequiredCentralityBins; iCentrality++){
      for(int iJetPt = 0; iJetPt < fnJetPtBins; iJetPt++){
        for(int iTrackPt = 0; iTrackPt < fnTrackPtBins; iTrackPt++){
          const TString objPath = Form("%s/%s_C%dJ%dT%d", fHistogramName.Data(), fHistogramName.Data(), iCentrality, iJetPt, iTrackPt);
          fSmearingFactors[iCentrality][iJetPt][iTrackPt] = dynamic_cast<TH1D*>(fInputFile->Get(objPath));
          if(!fSmearingFactors[iCentrality][iJetPt][iTrackPt]){
            throw std::runtime_error(std::string("SmearingProvider: missing TH1D ") + objPath.Data());
          }
        }
      }
    }
  } else {
    for(int iCentrality = 0; iCentrality < nRequiredCentralityBins; iCentrality++){
      for(int iJetPt = 0; iJetPt < fnJetPtBins; iJetPt++){
        for(int iTrackPt = 0; iTrackPt < fnTrackPtBins; iTrackPt++){
          const TString objPath = Form("%s/%s_C%dJ%dT%d", fHistogramName.Data(), fHistogramName.Data(), iCentrality, iJetPt, iTrackPt);
          fResponseMatrix[iCentrality][iJetPt][iTrackPt] = dynamic_cast<TH2D*>(fInputFile->Get(objPath));
          if(!fResponseMatrix[iCentrality][iJetPt][iTrackPt]){
            throw std::runtime_error(std::string("SmearingProvider: missing TH2D ") + objPath.Data());
          }
        }
      }
    }
  }
  
}

/*
 * Find a bin index from an array
 */
int SmearingProvider::FindBinIndex(const double* array, const int nBins, const double value) const{
  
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
int SmearingProvider::FindCentralityBin(const double centrality) const{
  return FindBinIndex(fCentralityBinBorders, fnCentralityBins, centrality);
}

/*
 * Find track pT bin index
 */
int SmearingProvider::FindTrackPtBin(const double trackPt) const{
  return FindBinIndex(fTrackPtBinBorders, fnTrackPtBins, trackPt);
}

/*
 * Find jet pT bin index
 */
int SmearingProvider::FindJetPtBin(const double jetPt) const{
  return FindBinIndex(fJetPtBinBorders, fnJetPtBins, jetPt);
}

/*
 * Get a smeared value based on input value and kinematic region
 *
 *  const double valueInNeedOfSmearing = Value that we want to smear
 *  const double centrality = Centrality of the event
 *  const double triggerPt = Trigger particle pT
 *  const double associatedPt = Associated particle pT
 *
 *  return: Value that is smeared according to response matrix
 */
double SmearingProvider::GetSmearedValue(const double valueInNeedOfSmearing, const double centrality, const double jetPt, const double trackPt) const{
  
  if(fDisableSmearing) return valueInNeedOfSmearing;

  // Determine the correct bin from the centrality and track pT values
  int iCentrality = fIsPbPbData ? FindCentralityBin(centrality) : 0;
  int iJetPt = FindJetPtBin(jetPt);
  int iTrackPt = FindTrackPtBin(trackPt);

  // Smearing using smearing factors
  if(fUseSmearingFactors){
    TH1D* factors = fSmearingFactors[iCentrality][iJetPt][iTrackPt];
    if(!factors || factors->Integral() <= 0.0) return valueInNeedOfSmearing;
    double smearingFactor = factors->GetRandom(fRng);
    return smearingFactor*valueInNeedOfSmearing;
  }

  // Smearing using response matrix (avoid heap leak per pair and guard unpopulated slices)
  TH2D* matrix = fResponseMatrix[iCentrality][iJetPt][iTrackPt];
  if(!matrix) return valueInNeedOfSmearing;
  int yBin = matrix->GetYaxis()->FindBin(valueInNeedOfSmearing);
  std::unique_ptr<TH1D> proj(matrix->ProjectionX("smear_proj_tmp", yBin, yBin));
  if(!proj) return valueInNeedOfSmearing;
  proj->SetDirectory(nullptr);
  if(proj->Integral() <= 0.0) return valueInNeedOfSmearing;
  return proj->GetRandom(fRng);
}

// Setter for disabling the smearing
void SmearingProvider::SetDisableSmearing(const bool disable){
  fDisableSmearing = disable;
}
