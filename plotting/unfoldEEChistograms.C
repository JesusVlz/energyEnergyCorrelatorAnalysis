#include "CoherentResponseReplica.h"
#include "EECPreSubtractionContract.h"
#include <TNamed.h>
#include <TParameter.h>
#include <memory>
#include "EECHistogramManager.h" R__LOAD_LIBRARY(plotting/DrawingClasses.so)
#include "EECCard.h"
#include "EECUnfoldConfiguration.h"
#include "JDrawer.h"

/*
 * Reset underflow and overflow bins for a one-dimensional histogram
 */
void removeOutOfRange(TH1D* histogramInNeedOfTrimming){
   histogramInNeedOfTrimming->SetBinContent(0, 0);
   histogramInNeedOfTrimming->SetBinError(0, 0);
   histogramInNeedOfTrimming->SetBinContent(histogramInNeedOfTrimming->GetNbinsX()+1, 0);
   histogramInNeedOfTrimming->SetBinError(histogramInNeedOfTrimming->GetNbinsX()+1, 0);
}

/*
 * Reset underflow and overflow bins for a two-dimensional histogram
 */
void removeOutOfRange(TH2D* histogramInNeedOfTrimming)
{
   int NX = histogramInNeedOfTrimming->GetNbinsX();
   int NY = histogramInNeedOfTrimming->GetNbinsY();

   for(int iX = 0; iX <= NX + 1; iX++)
   {
      histogramInNeedOfTrimming->SetBinContent(iX, 0, 0);
      histogramInNeedOfTrimming->SetBinError(iX, 0, 0);
      histogramInNeedOfTrimming->SetBinContent(iX, NY+1, 0);
      histogramInNeedOfTrimming->SetBinError(iX, NY+1, 0);
   }
   for(int iY = 0; iY <= NY + 1; iY++)
   {
      histogramInNeedOfTrimming->SetBinContent(0, iY, 0);
      histogramInNeedOfTrimming->SetBinError(0, iY, 0);
      histogramInNeedOfTrimming->SetBinContent(NX+1, iY, 0);
      histogramInNeedOfTrimming->SetBinError(NX+1, iY, 0);
   }
}

/*
 * Randomize a one-dimensional histogram within the statistical uncertainties of the histogram
 */
void randomizeWithinUncertainties(TH1D* randomizedHistogram){
  TRandom3* randomizer = new TRandom3();
  randomizer->SetSeed(0);
  double currentBinContent, currentBinError;
  for(int iBin = 1; iBin <= randomizedHistogram->GetNbinsX(); iBin++){
    currentBinContent = randomizedHistogram->GetBinContent(iBin);
    if(currentBinContent == 0) continue;
    currentBinError = randomizedHistogram->GetBinError(iBin);
    randomizedHistogram->SetBinContent(iBin, randomizer->Gaus(currentBinContent, currentBinError));
  }
  delete randomizer;
}

/*
 * Randomize a two-dimensional histogram within the statistical uncertainties of the histogram
 */
void randomizeWithinUncertainties(TH2D* randomizedHistogram){
  TRandom3* randomizer = new TRandom3();
  randomizer->SetSeed(0);
  double currentBinContent, currentBinError;
  for(int xBin = 1; xBin <= randomizedHistogram->GetNbinsX(); xBin++){
    for(int yBin = 1; yBin <= randomizedHistogram->GetNbinsY(); yBin++){
      currentBinContent = randomizedHistogram->GetBinContent(xBin, yBin);
      if(currentBinContent == 0) continue;
      currentBinError = randomizedHistogram->GetBinError(xBin, yBin);
      randomizedHistogram->SetBinContent(xBin, yBin, randomizer->Gaus(currentBinContent, currentBinError));
    }
  }
  delete randomizer;
}

/*
 * Macro for doing the jet pT unfolding for the 
 *
 *  Arguments:
 *   TString fileName = File from which the histograms are read and to which the processed histograms are written
 *   TString outputFileName = If given, the processed histograms are written to this file. Otherwise the fileName file is updated.
 *   const int iSplit = The Monte Carlo split used to derive the response matrix
 *                      0: Use the full Monte Carlo statistics to construct the response matrix
 *                      1: Use the first half of the Monte Carlo statistics to construct the response matrix
 *                      2: Use the second half of the Monte Carlo statistics to construct the response matrix
 *   const int iSystematic = Index for unfolding systematic uncertainty study
 *                           0: Default results, no systematic study
 *                           1: Evaluate down systematic uncertainties for jet pT resolution
 *                           2: Evaluate up systematic uncertainties for jet pT resolution
 *                           3: Evaluate down systematic uncertainties for jet energy scale
 *                           4: Evaluate up systematic uncertainties for jet energy scale
 *                           5: Evaluate systematic uncertainties for jet pT prior shape
 *                           6: Evaluate systematic uncertainty from 2% centrality shift
 *                           7: Evaluate systematic uncertainty from 6% centrality shift
 *                           8: Evaluate systematic uncertainty from fewer number of iterations in unfolding
 *                           9: Evaluate systematic uncertainty from larger number of iterations in unfolding
 *                          10: Evaluate systematic uncertainty from finite statistics of the MC sample
 *   const int iEnergyEnergyCorrelator = Energy-energy correlator index for the unfolded correlator. Indices are explained in EECHistogramManager.h
 *.  int iWeightExponent = Exponent given for the energy weights for energy-energy correaltors. 
 *                               0: Read the used weight exponent from the input file
 *                               >0: Use manually defined exponent. Currently 1 and 2 are implemented.
 */
// responseFile/iterations: explicit independently validated Run-3 inputs; no integrated-specific mode.
// preSubtractMixedMode: -1 = auto (enabled only when BOTH DATA mixed cones and pure-signal response provenance are verified),
//                        1 = force pre-unfolding mixed-cone subtraction, 0 = legacy post-unfolding.
// allowNegativeTailTruncation: false = fail on any negative Raw - B_mix active cell; true = allow documented clipping only outside physical (<300 GeV, deltaR<=R) cone.
void unfoldEEChistograms(TString dataFileName, TString outputFileName, const int iSplit = 0, const int iSystematic = 0, const int iEnergyEnergyCorrelator = EECHistogramManager::kEnergyEnergyCorrelator, int iWeightExponent = 0, TString responseFile = "", const int iterations = 0, const unsigned int replicaSeed = 12345, const int centralityIndex = -1, const double trackPtThreshold = -1, const int preSubtractMixedMode = -1, const bool handleFakes = false, const bool allowNegativeTailTruncation = false){

  // **********************************
  //       Open the input files
  // **********************************

  // First, open the data iput file and obtain the EECCard from the file
  TFile* dataInputFile = TFile::Open(dataFileName);

  if(dataInputFile == NULL || dataInputFile->IsZombie()) {
    cout << "Error! The file " << dataFileName.Data() << " does not exist!" << endl;
    cout << "Maybe you forgot the data/ folder path?" << endl;
    cout << "Will not execute the code" << endl;
    throw std::runtime_error("unfoldEEChistograms: input/response compatibility failure; see diagnostics");
  }

  EECCard* dataCard = new EECCard(dataInputFile);

  // Determine if we are dealing with pp or PbPb data
  TString collisionSystem = dataCard->GetDataType();
  bool isPbPbData = collisionSystem.Contains("PbPb");
  bool isOOData = collisionSystem.Contains("OO");
  bool hasCentrality = isPbPbData || isOOData;

  // Flag for generator level jets. If data file has generator level jets, do not unfold.
  // Running it still through this macro gives consistent histogram naming, which makes some things easier later.
  bool genJetsInData = (collisionSystem.Contains("GenGen") || collisionSystem.Contains("GenReco"));

  // If the weight exponent is 0, read the value that has been used in the input data file
  if(iWeightExponent == 0) iWeightExponent = dataCard->GetWeightExponent();

  // Use the information from the dataCard to create an unfolding configuration
  EECUnfoldConfiguration* unfoldConfigurationProvider = new EECUnfoldConfiguration(dataCard, iSplit, iSystematic, iWeightExponent, responseFile, iterations);

  // Open the response matric file based on the information on the unfolding configuration
  TFile* responseInputFile = TFile::Open(unfoldConfigurationProvider->GetResponseFileName());
  
  if(responseInputFile == NULL || responseInputFile->IsZombie()) {
    cout << "Error! The file " << unfoldConfigurationProvider->GetResponseFileName().Data() << " does not exist!" << endl;
    cout << "Maybe you forgot the data/ folder path?" << endl;
    cout << "Will not execute the code" << endl;
    throw std::runtime_error("unfoldEEChistograms: input/response compatibility failure; see diagnostics");
  }

  // Get the EECCard also from the response matrix file
  EECCard* responseCard = new EECCard(responseInputFile);
  if(!responseCard->GetDataType().Contains("MC") || responseCard->FindWeightExponentIndex(iWeightExponent) < 1)
    throw std::invalid_argument("Response must contain same-system MC and requested energy power");
  
  
  // **********************************************************************************
  //       Check that the centrality, jet pT and track pT bins match with the files
  // **********************************************************************************

  if(isPbPbData != responseCard->GetDataType().Contains("PbPb") ||
     isOOData != responseCard->GetDataType().Contains("OO") ||
     collisionSystem.Contains("ppRef") != responseCard->GetDataType().Contains("ppRef") ||
     std::abs(dataCard->GetJetRadius()-responseCard->GetJetRadius()) > 1e-5){
    cout << "You are trying to unfold pp with PbPb unfolding histograms or vice versa!" << endl;
    cout << "Please ensure that the data and unfolding histograms are comparible!" << endl;
    throw std::runtime_error("unfoldEEChistograms: input/response compatibility failure; see diagnostics");
  }

  // Only check compatible centrality bins for PbPb
  if(hasCentrality){
    const double centralityTolerance = isOOData ? 1e-4 : 6.;
    if(responseCard->GetNCentralityBins() != dataCard->GetNCentralityBins()) {
      cout << "Error! Centrality bins do not match between the two files! Cannot execute the code!" << endl;
      throw std::runtime_error("unfoldEEChistograms: input/response compatibility failure; see diagnostics");
    }
    for(int iCentrality = 0; iCentrality < responseCard->GetNCentralityBins(); iCentrality++){
      if(TMath::Abs(responseCard->GetLowBinBorderCentrality(iCentrality) - dataCard->GetLowBinBorderCentrality(iCentrality)) > centralityTolerance){
        cout << "Error! Centrality bins do not match between the two files! Cannot execute the code!" << endl;
        throw std::runtime_error("unfoldEEChistograms: input/response compatibility failure; see diagnostics");
      }
      if(TMath::Abs(responseCard->GetHighBinBorderCentrality(iCentrality) - dataCard->GetHighBinBorderCentrality(iCentrality)) > centralityTolerance){
        cout << "Error! Centrality bins do not match between the two files! Cannot execute the code!" << endl;
        throw std::runtime_error("unfoldEEChistograms: input/response compatibility failure; see diagnostics");
      }
    }
  }  // Checking compatible centrality bins

  if(responseCard->GetNTrackPtBinsEEC() != dataCard->GetNTrackPtBinsEEC()){
    cout << "Error! Track pT bins do not match between the two files! Cannot execute the code!" << endl;
    throw std::runtime_error("unfoldEEChistograms: input/response compatibility failure; see diagnostics");
  }
  for(int iTrackPt = 0; iTrackPt < responseCard->GetNTrackPtBinsEEC(); iTrackPt++){
    if(TMath::Abs(responseCard->GetLowBinBorderTrackPtEEC(iTrackPt) - dataCard->GetLowBinBorderTrackPtEEC(iTrackPt)) > 0.01){
      cout << "Error! Track pT bins do not match between the two files! Cannot execute the code!" << endl;
      throw std::runtime_error("unfoldEEChistograms: input/response compatibility failure; see diagnostics");
    }
    if(TMath::Abs(responseCard->GetHighBinBorderTrackPtEEC(iTrackPt) - dataCard->GetHighBinBorderTrackPtEEC(iTrackPt)) > 0.01){
      cout << "Error! Track pT bins do not match between the two files! Cannot execute the code!" << endl;
      throw std::runtime_error("unfoldEEChistograms: input/response compatibility failure; see diagnostics");
    }
  }  // Checking the compatibility of track pT bins

  if(responseCard->GetNJetPtBinsEEC() != dataCard->GetNJetPtBinsEEC()){
    cout << "Error! Measured jet pT bins do not match between the two files! Cannot execute the code!" << endl;
    throw std::runtime_error("unfoldEEChistograms: input/response compatibility failure; see diagnostics");
  }
  for(int iJetPt = 0; iJetPt < responseCard->GetNJetPtBinsEEC(); iJetPt++){
    if(TMath::Abs(responseCard->GetLowBinBorderJetPtEEC(iJetPt) - dataCard->GetLowBinBorderJetPtEEC(iJetPt)) > 0.01){
      cout << "Error! Measured jet pT bins do not match between the two files! Cannot execute the code!" << endl;
      throw std::runtime_error("unfoldEEChistograms: input/response compatibility failure; see diagnostics");
    }
    if(TMath::Abs(responseCard->GetHighBinBorderJetPtEEC(iJetPt) - dataCard->GetHighBinBorderJetPtEEC(iJetPt)) > 0.01){
      cout << "Error! Measured jet pT bins do not match between the two files! Cannot execute the code!" << endl;
      throw std::runtime_error("unfoldEEChistograms: input/response compatibility failure; see diagnostics");
    }
  }  // Checking the compatibility of reconstructed jet pT bins

  // ********************************************************
  //       Binning configuration for the unfolding study
  // ********************************************************
  
  // Find the number of bins from the card
  const int nCentralityBins = (hasCentrality) ? responseCard->GetNCentralityBins() : 1;
  const int nTrackPtBins = responseCard->GetNTrackPtBinsEEC();
  const int nJetPtBins = dataCard->GetNJetPtBinsEEC();

  // Bin range to be studied
  int firstStudiedCentralityBin = 0;
  int lastStudiedCentralityBin = nCentralityBins-1;
  if(centralityIndex>=0){
    if(centralityIndex>=nCentralityBins) throw std::out_of_range("Invalid unfolding centrality channel");
    firstStudiedCentralityBin=lastStudiedCentralityBin=centralityIndex;
  }
  
  int firstStudiedTrackPtBinEEC = 1;
  int lastStudiedTrackPtBinEEC = std::min(5,nTrackPtBins-1);
  const double selectedThreshold=trackPtThreshold>=0?trackPtThreshold:((isOOData || collisionSystem.Contains("ppRef"))?2.:-1.);
  if(selectedThreshold>=0){
    int selected=-1;
    for(int t=0;t<nTrackPtBins;++t)if(std::abs(dataCard->GetLowBinBorderTrackPtEEC(t)-selectedThreshold)<1e-5)selected=t;
    if(selected<0)throw std::invalid_argument("Track threshold absent from native unfolding bins");
    firstStudiedTrackPtBinEEC=lastStudiedTrackPtBinEEC=selected;
  }
  if(replicaSeed==0) throw std::invalid_argument("Response replica seed must be reproducible and nonzero");
  TRandom3 replicaRandom(replicaSeed);

  // Use explicit card bins, native Run-3 fallback, or legacy study intervals.
  std::vector<std::pair<double,double>> unfoldedJetPtBins = EECUnfoldConfiguration::SelectUnfoldedJetPtBins(*dataCard);
  if((isOOData || collisionSystem.Contains("ppRef")) && !dataCard->GetCardEntry(EECCard::kFirstUnfoldedJetPtBin)){
    unfoldedJetPtBins={{40,80},{80,120},{120,160}};
    for(const auto& bin:unfoldedJetPtBins)if(dataCard->FindBinIndexJetPtEEC(bin)<0)throw std::invalid_argument("Reporting interval absent from native response/data support");
  }

  const int nUnfoldedJetPtBins = unfoldedJetPtBins.size();

  bool includeCovariance = (!genJetsInData) && (dataCard->GetSkipCovarianceMatrix() == 0);

  bool saveFigures = false;
  TString saveComment = "_matrixInversion";
  TString figureFormat = "pdf";
    
  // ***************************************************************
  //    Create histogram managers and load the needed histograms
  // ***************************************************************

  // Define a histogram manager for unfolding response histograms
  EECHistogramManager* responseHistograms = new EECHistogramManager(responseInputFile, responseCard);

  // Define a histogram manager for the data histograms that are unfolded
  EECHistogramManager* dataHistograms = new EECHistogramManager(dataInputFile, dataCard);

  // Histograms that are needed to create the unfolding response
  TH1D* hUnfoldingMeasured[nCentralityBins][nTrackPtBins];
  TH1D* hUnfoldingTruth[nCentralityBins][nTrackPtBins];
  TH2D* hUnfoldingResponse[nCentralityBins][nTrackPtBins];
  TH2D* hUnfoldingCovariance[nCentralityBins][nTrackPtBins];
  TH1D* hUnfoldedDistribution[nCentralityBins][nTrackPtBins];
  TH2D* hCovarianceAfterUnfolding[nCentralityBins][nTrackPtBins];
  TH1D* energyEnergyCorrelatorForUnfolding[nCentralityBins][nTrackPtBins];
  TH1D* energyEnergyCorrelatorsFromData[nCentralityBins][nJetPtBins][nTrackPtBins];

  // RooUnfold response object
  RooUnfoldResponse* rooResponse[nCentralityBins][nTrackPtBins];

  // Initialize all the histograms to null
  for(int iCentrality = 0; iCentrality < nCentralityBins; iCentrality++){
    for(int iTrackPt = 0; iTrackPt < nTrackPtBins; iTrackPt++){
      hUnfoldingMeasured[iCentrality][iTrackPt] = NULL;
      hUnfoldingTruth[iCentrality][iTrackPt] = NULL;
      hUnfoldingResponse[iCentrality][iTrackPt] = NULL;
      hUnfoldingCovariance[iCentrality][iTrackPt] = NULL;
      hCovarianceAfterUnfolding[iCentrality][iTrackPt] = NULL;
      energyEnergyCorrelatorForUnfolding[iCentrality][iTrackPt] = NULL;
      rooResponse[iCentrality][iTrackPt] = NULL;
      hUnfoldedDistribution[iCentrality][iTrackPt] = NULL;
      for(int iJetPt = 0; iJetPt < nJetPtBins; iJetPt++){
        energyEnergyCorrelatorsFromData[iCentrality][iJetPt][iTrackPt] = NULL;
      }
    } // Track pT loop
  }  // Centrality loop

  // Read the histograms needed for the unfolding response and create the RooUnfold response objects
  double normalizationFactor;
  std::pair<double,double> jetPtBinBorders;
  for(int iCentrality = firstStudiedCentralityBin; iCentrality <= lastStudiedCentralityBin; iCentrality++){
    for(int iTrackPt = firstStudiedTrackPtBinEEC; iTrackPt <= lastStudiedTrackPtBinEEC; iTrackPt++){
      hUnfoldingMeasured[iCentrality][iTrackPt] = responseHistograms->GetHistogramJetPtUnfoldingMeasured(iCentrality, iTrackPt);
      hUnfoldingTruth[iCentrality][iTrackPt] = responseHistograms->GetHistogramJetPtUnfoldingTruth(iCentrality, iTrackPt);
      hUnfoldingResponse[iCentrality][iTrackPt] = responseHistograms->GetHistogramJetPtUnfoldingResponse(iCentrality, iTrackPt);

      // Revome the overflow and underflow bins from the histograms
      removeOutOfRange(hUnfoldingMeasured[iCentrality][iTrackPt]);
      removeOutOfRange(hUnfoldingTruth[iCentrality][iTrackPt]);
      removeOutOfRange(hUnfoldingResponse[iCentrality][iTrackPt]);

      // If we are estimating systematic uncertainty due to limited statistics in MC randomize response matrix, fakes, and misses within their uncertainties
      if(iSystematic == 10){
        if((isOOData || collisionSystem.Contains("ppRef"))){
          auto* weights=dynamic_cast<TVectorT<float>*>(responseInputFile->Get("JCard/JetPtWeight"));
          if(!weights || (*weights)[1]!=0)throw std::runtime_error("NOT_EVALUATED_MISSING_INPUT: response toys require verified identical matched/total fill weights; JetPtWeight 0");
        }
        EECResponseStatistics::Randomize(*hUnfoldingMeasured[iCentrality][iTrackPt],*hUnfoldingTruth[iCentrality][iTrackPt],*hUnfoldingResponse[iCentrality][iTrackPt],replicaRandom);
      }

      // Create the response object with trimmed histograms
      rooResponse[iCentrality][iTrackPt] = new RooUnfoldResponse(hUnfoldingMeasured[iCentrality][iTrackPt], hUnfoldingTruth[iCentrality][iTrackPt], hUnfoldingResponse[iCentrality][iTrackPt]);

      // Read the covariance matrix from the data file and allocate truth-space output covariance
      if(includeCovariance) {
        hUnfoldingCovariance[iCentrality][iTrackPt] = dataHistograms->GetHistogramJetPtUnfoldingCovariance(EECHistogramManager::kCovarianceMatrixMeasured, iCentrality, iTrackPt);
        if(!hUnfoldingCovariance[iCentrality][iTrackPt]){
          throw std::runtime_error(Form("unfoldEEChistograms: missing measured covariance for C%d T%d with SkipCovarianceMatrix 0", iCentrality, iTrackPt));
        }
        const TAxis* truthAxis = hUnfoldingTruth[iCentrality][iTrackPt]->GetXaxis();
        const int nTruthBins = truthAxis->GetNbins();
        std::vector<double> truthEdges(nTruthBins + 1);
        for(int b = 1; b <= nTruthBins; ++b) truthEdges[b - 1] = truthAxis->GetBinLowEdge(b);
        truthEdges[nTruthBins] = truthAxis->GetBinUpEdge(nTruthBins);
        hCovarianceAfterUnfolding[iCentrality][iTrackPt] = new TH2D(
          Form("covarianceAfterUnfolding%d%d", iCentrality, iTrackPt),
          Form("covarianceAfterUnfolding%d%d", iCentrality, iTrackPt),
          nTruthBins, truthEdges.data(), nTruthBins, truthEdges.data());
        hCovarianceAfterUnfolding[iCentrality][iTrackPt]->SetDirectory(nullptr);
      }

      for(int iJetPt = 0; iJetPt < nJetPtBins; iJetPt++){
        energyEnergyCorrelatorsFromData[iCentrality][iJetPt][iTrackPt] = dataHistograms->GetHistogramEnergyEnergyCorrelator(iEnergyEnergyCorrelator, iCentrality, iJetPt, iTrackPt);

      } // Measured jet pT loop
    } // Track pT loop
  } // Centrality loop


  // Preflight all active reconstructed bins (including migration sidebands) across every requested
  // centrality and track-pT slice, then validate the DATA + MC response signal-extraction contract.
  const auto* guardVecPreflight = dynamic_cast<TVectorT<float>*>(responseInputFile->Get("JCard/MinJetPtUnfoldingReco"));
  const double jetRadius = dataCard->GetJetRadius();
  bool dataHasAnyMixedCone = false;
  bool dataHasCompleteMixedCones = (!genJetsInData);
  bool m22PolicyInitialized = false;
  bool expectedHasM22 = false;

  if(!genJetsInData){
    int inspectedActiveBins = 0;
    for(int iCentrality = firstStudiedCentralityBin; iCentrality <= lastStudiedCentralityBin; iCentrality++){
      for(int iTrackPt = firstStudiedTrackPtBinEEC; iTrackPt <= lastStudiedTrackPtBinEEC; iTrackPt++){
        for(int iJetPt = 0; iJetPt < nJetPtBins; iJetPt++){
          const double jLow = dataCard->GetLowBinBorderJetPtEEC(iJetPt);
          const bool belowGuard = guardVecPreflight && jLow < (*guardVecPreflight)[1] - 1e-5;
          if(belowGuard) continue;
          inspectedActiveBins++;

          TH1D* hRaw = energyEnergyCorrelatorsFromData[iCentrality][iJetPt][iTrackPt];
          TH1D* hJM1 = dataHistograms->GetHistogramEnergyEnergyCorrelator(iEnergyEnergyCorrelator, iCentrality, iJetPt, iTrackPt, EECHistograms::kSignalMixedConePair);
          TH1D* hJM2 = dataHistograms->GetHistogramEnergyEnergyCorrelator(iEnergyEnergyCorrelator, iCentrality, iJetPt, iTrackPt, EECHistograms::kSignalSecondMixedConePair);
          TH1D* hM11 = dataHistograms->GetHistogramEnergyEnergyCorrelator(iEnergyEnergyCorrelator, iCentrality, iJetPt, iTrackPt, EECHistograms::kMixedConePair);
          TH1D* hM22 = dataHistograms->GetHistogramEnergyEnergyCorrelator(iEnergyEnergyCorrelator, iCentrality, iJetPt, iTrackPt, EECHistograms::kSecondMixedConePair);
          TH1D* hM12 = dataHistograms->GetHistogramEnergyEnergyCorrelator(iEnergyEnergyCorrelator, iCentrality, iJetPt, iTrackPt, EECHistograms::kMixedMixedConePair);

          if(hJM1 || hJM2 || hM11 || hM22 || hM12) dataHasAnyMixedCone = true;
          if(!hRaw || !hJM1 || !hJM2 || !hM11 || !hM12){
            dataHasCompleteMixedCones = false;
            continue;
          }
          if(!m22PolicyInitialized){
            expectedHasM22 = (hM22 != NULL);
            m22PolicyInitialized = true;
          } else if((hM22 != NULL) != expectedHasM22){
            dataHasCompleteMixedCones = false;
          }
        }
      }
    }
    if(inspectedActiveBins == 0) dataHasCompleteMixedCones = false;
  }

  int effectiveResponseSubeventCut = -1;
  const bool usePreSubtractMixed = EECUnfoldConfiguration::ValidateSignalResponseContract(
    *dataCard, unfoldConfigurationProvider->GetResponseFileName(), preSubtractMixedMode,
    genJetsInData, dataHasAnyMixedCone, dataHasCompleteMixedCones, &effectiveResponseSubeventCut);
  const std::string desiredOrderTag = usePreSubtractMixed ? "PRE_UNFOLDING_MIXED_CONE" : "POST_UNFOLDING_K_SCALED";
  const std::string resolvedResponsePath = unfoldConfigurationProvider->GetResponseFileName().Data();

  // Reject partial/in-place updates that would mix families, PRE/POST orders, or incompatible HandleFakes/response provenance.
  if(!gSystem->AccessPathName(outputFileName)){
    std::unique_ptr<TFile> existingOut(TFile::Open(outputFileName, "READ"));
    if(existingOut && !existingOut->IsZombie()){
      const auto* exOrder = dynamic_cast<const TNamed*>(existingOut->Get("BackgroundSubtractionOrder"));
      const auto* exFamOrder = dynamic_cast<const TNamed*>(existingOut->Get(Form("BackgroundSubtractionOrder_family%d", iEnergyEnergyCorrelator)));
      const auto* exHF = dynamic_cast<const TParameter<bool>*>(existingOut->Get("HandleFakes"));
      const auto* exResp = dynamic_cast<const TNamed*>(existingOut->Get("UnfoldingResponse"));
      bool hasDistinctFamily = false;
      int distinctFamily = -1;
      for(int f = 0; f < EECHistogramManager::knEnergyEnergyCorrelatorTypes; ++f){
        if(f != iEnergyEnergyCorrelator &&
           (existingOut->Get(Form("BackgroundSubtractionOrder_family%d", f)) ||
            existingOut->Get(Form("HandleFakes_family%d", f)) ||
            existingOut->Get(Form("UnfoldingResponse_family%d", f)))){
          hasDistinctFamily = true;
          distinctFamily = f;
          break;
        }
      }
      EECPreSubtractionContract::ValidateOutputFileUpdateContract(
        exOrder ? exOrder->GetTitle() : "",
        exFamOrder ? exFamOrder->GetTitle() : "",
        exHF != nullptr,
        exHF ? exHF->GetVal() : false,
        exResp ? exResp->GetTitle() : "",
        desiredOrderTag,
        handleFakes,
        resolvedResponsePath,
        hasDistinctFamily,
        distinctFamily,
        iEnergyEnergyCorrelator);
    }
  }

  // Next, transform the data histograms into RooUnfold's flattened format and run verified pre-subtraction if enabled.
  int nDeltaRBinsData = energyEnergyCorrelatorsFromData[firstStudiedCentralityBin][0][firstStudiedTrackPtBinEEC]->GetNbinsX();
  std::vector<std::vector<std::vector<double>>> preSubtractedBgCountVar(
    nCentralityBins, std::vector<std::vector<double>>(nTrackPtBins));
  std::vector<std::vector<std::unique_ptr<TH1D>>> preSubtractedSignedHistograms(nCentralityBins);
  for(int c = 0; c < nCentralityBins; ++c) preSubtractedSignedHistograms[c].resize(nTrackPtBins);

  EECPreSubtractionContract::PreSubtractionAuditSummary preSubAudit;
  double jetPtLowerBound;
  for(int iCentrality = firstStudiedCentralityBin; iCentrality <= lastStudiedCentralityBin; iCentrality++){
    if(genJetsInData) break; // No unfolding for gen jets
    for(int iTrackPt = firstStudiedTrackPtBinEEC; iTrackPt <= lastStudiedTrackPtBinEEC; iTrackPt++){
      energyEnergyCorrelatorForUnfolding[iCentrality][iTrackPt] = (TH1D*) hUnfoldingMeasured[iCentrality][iTrackPt]->Clone(Form("dataCorrelatorForUnfolding%d%d", iCentrality, iTrackPt));
      energyEnergyCorrelatorForUnfolding[iCentrality][iTrackPt]->Reset();
      preSubtractedBgCountVar[iCentrality][iTrackPt].assign(hUnfoldingMeasured[iCentrality][iTrackPt]->GetNbinsX(), 0.0);
      if(usePreSubtractMixed){
        TH1D* signedClone = (TH1D*) hUnfoldingMeasured[iCentrality][iTrackPt]->Clone(
          Form("preSubtractedSignedInput_C%dT%d_family%d", iCentrality, iTrackPt, iEnergyEnergyCorrelator));
        signedClone->SetDirectory(nullptr);
        signedClone->Reset();
        preSubtractedSignedHistograms[iCentrality][iTrackPt].reset(signedClone);
      }

      for(int iJetPt = 0; iJetPt < nJetPtBins; iJetPt++){
        jetPtLowerBound = dataCard->GetLowBinBorderJetPtEEC(iJetPt);
        const bool belowRecoGuard = guardVecPreflight && jetPtLowerBound < (*guardVecPreflight)[1] - 1e-5;
        if(belowRecoGuard){
          for(int iBin = 1; iBin <= nDeltaRBinsData; iBin++){
            const int flatBin1b = iBin + nDeltaRBinsData * iJetPt;
            energyEnergyCorrelatorForUnfolding[iCentrality][iTrackPt]->SetBinContent(flatBin1b, 0.0);
            energyEnergyCorrelatorForUnfolding[iCentrality][iTrackPt]->SetBinError(flatBin1b, 0.0);
          }
          continue;
        }

        TH1D* hRaw = energyEnergyCorrelatorsFromData[iCentrality][iJetPt][iTrackPt];
        if(usePreSubtractMixed){
          TH1D* hJM1 = dataHistograms->GetHistogramEnergyEnergyCorrelator(iEnergyEnergyCorrelator, iCentrality, iJetPt, iTrackPt, EECHistograms::kSignalMixedConePair);
          TH1D* hJM2 = dataHistograms->GetHistogramEnergyEnergyCorrelator(iEnergyEnergyCorrelator, iCentrality, iJetPt, iTrackPt, EECHistograms::kSignalSecondMixedConePair);
          TH1D* hM11 = dataHistograms->GetHistogramEnergyEnergyCorrelator(iEnergyEnergyCorrelator, iCentrality, iJetPt, iTrackPt, EECHistograms::kMixedConePair);
          TH1D* hM22 = dataHistograms->GetHistogramEnergyEnergyCorrelator(iEnergyEnergyCorrelator, iCentrality, iJetPt, iTrackPt, EECHistograms::kSecondMixedConePair);
          TH1D* hM12 = dataHistograms->GetHistogramEnergyEnergyCorrelator(iEnergyEnergyCorrelator, iCentrality, iJetPt, iTrackPt, EECHistograms::kMixedMixedConePair);

          std::vector<double> netCounts, signedCounts, bgVarCounts, rawErrCounts;
          EECPreSubtractionContract::PreflightAndSubtractMixedConeBin(
            hRaw, hJM1, hJM2, hM11, hM22, hM12, expectedHasM22,
            jetPtLowerBound, jetRadius, allowNegativeTailTruncation,
            std::string(Form("family=%d C=%d T=%d J=%d", iEnergyEnergyCorrelator, iCentrality, iTrackPt, iJetPt)),
            netCounts, signedCounts, bgVarCounts, rawErrCounts, preSubAudit);

          for(int iBin = 1; iBin <= nDeltaRBinsData; iBin++){
            const int flatBin1b = iBin + nDeltaRBinsData * iJetPt;
            const double bgVarCount = bgVarCounts[iBin - 1];
            const double rawErrCount = rawErrCounts[iBin - 1];
            const double combErr = std::sqrt(rawErrCount * rawErrCount + bgVarCount);
            preSubtractedBgCountVar[iCentrality][iTrackPt][flatBin1b - 1] = bgVarCount;
            energyEnergyCorrelatorForUnfolding[iCentrality][iTrackPt]->SetBinContent(flatBin1b, netCounts[iBin - 1]);
            energyEnergyCorrelatorForUnfolding[iCentrality][iTrackPt]->SetBinError(flatBin1b, combErr);
            preSubtractedSignedHistograms[iCentrality][iTrackPt]->SetBinContent(flatBin1b, signedCounts[iBin - 1]);
            preSubtractedSignedHistograms[iCentrality][iTrackPt]->SetBinError(flatBin1b, combErr);
          }
        } else {
          EECPreSubtractionContract::ValidateSameAxisAndFinite(
            hRaw, hRaw, std::string(Form("family=%d C=%d T=%d J=%d [Raw]", iEnergyEnergyCorrelator, iCentrality, iTrackPt, iJetPt)));
          for(int iBin = 1; iBin <= nDeltaRBinsData; iBin++){
            const int flatBin1b = iBin + nDeltaRBinsData * iJetPt;
            const double binWidth = hRaw->GetBinWidth(iBin);
            energyEnergyCorrelatorForUnfolding[iCentrality][iTrackPt]->SetBinContent(flatBin1b, hRaw->GetBinContent(iBin) * binWidth);
            energyEnergyCorrelatorForUnfolding[iCentrality][iTrackPt]->SetBinError(flatBin1b, hRaw->GetBinError(iBin) * binWidth);
          }
        }
      } // Jet pT loop
    } // Track pT loop
  }  // Centrality loop

  if(usePreSubtractMixed && preSubAudit.verifiedActiveCells <= 0){
    throw std::runtime_error("unfoldEEChistograms: PRE_UNFOLDING_MIXED_CONE verified zero active cells; refusing to proceed");
  }

  // ********************************************************
  //                     The actual unfolding
  // ********************************************************

  // Error treatment options for unfolding
  // RooUnfolding::kNoErrors;
  // RooUnfolding::kErrors;
  // RooUnfolding::kCovariance;
  // RooUnfolding::kCovToys;

  // Unfolding using Bayesian unfolding
  RooUnfoldBayes* bayesUnfold[nCentralityBins][nTrackPtBins];
  for(int iCentrality = firstStudiedCentralityBin; iCentrality <= lastStudiedCentralityBin; iCentrality++){
    if(genJetsInData) break; // No unfolding for gen jets
    for(int iTrackPt = firstStudiedTrackPtBinEEC; iTrackPt <= lastStudiedTrackPtBinEEC; iTrackPt++){
      bayesUnfold[iCentrality][iTrackPt] = new RooUnfoldBayes(rooResponse[iCentrality][iTrackPt], energyEnergyCorrelatorForUnfolding[iCentrality][iTrackPt], unfoldConfigurationProvider->GetNumberOfIterations(dataCard->GetBinBordersCentrality(iCentrality), dataCard->GetLowBinBorderTrackPtEEC(iTrackPt)));
      bayesUnfold[iCentrality][iTrackPt]->HandleFakes(handleFakes);

      // Create a matrix and set it as covariance
      if(includeCovariance){
        const int nMeasuredBins = hUnfoldingMeasured[iCentrality][iTrackPt]->GetNbinsX();
        const int nTruthBins = hUnfoldingTruth[iCentrality][iTrackPt]->GetNbinsX();
        if(hUnfoldingCovariance[iCentrality][iTrackPt]->GetNbinsX() != nMeasuredBins ||
           hUnfoldingCovariance[iCentrality][iTrackPt]->GetNbinsY() != nMeasuredBins){
          throw std::runtime_error(Form("unfoldEEChistograms: measured covariance dimensions (%dx%d) != measured histogram (%d)",
            hUnfoldingCovariance[iCentrality][iTrackPt]->GetNbinsX(),
            hUnfoldingCovariance[iCentrality][iTrackPt]->GetNbinsY(), nMeasuredBins));
        }
        const auto* recoGuard=dynamic_cast<TVectorT<float>*>(responseInputFile->Get("JCard/MinJetPtUnfoldingReco"));
        TMatrixD covarianceMatrix(nMeasuredBins, nMeasuredBins);
        for(int iBin = 0; iBin < nMeasuredBins; iBin++){
          for(int jBin = 0; jBin < nMeasuredBins; jBin++){
            covarianceMatrix(iBin, jBin) = hUnfoldingCovariance[iCentrality][iTrackPt]->GetBinContent(iBin+1, jBin+1);
            if(iBin == jBin && usePreSubtractMixed){
              covarianceMatrix(iBin, iBin) += preSubtractedBgCountVar[iCentrality][iTrackPt][iBin];
            }
            if(recoGuard && (dataCard->GetLowBinBorderJetPtEEC(iBin/nDeltaRBinsData)<(*recoGuard)[1]-1e-5 || dataCard->GetLowBinBorderJetPtEEC(jBin/nDeltaRBinsData)<(*recoGuard)[1]-1e-5))covarianceMatrix(iBin,jBin)=0;

          }
        }
        bayesUnfold[iCentrality][iTrackPt]->SetMeasuredCov(covarianceMatrix);

        // Do the actual unfolding
        hUnfoldedDistribution[iCentrality][iTrackPt] = (TH1D*)bayesUnfold[iCentrality][iTrackPt]->Hunfold(RooUnfolding::kCovariance);

        // Extract the UNFOLDED covariance matrix in truth space (not GetMeasuredCov!)
        TMatrixD unfoldedCovarianceMatrix = bayesUnfold[iCentrality][iTrackPt]->Eunfold(RooUnfolding::kCovariance);
        if(unfoldedCovarianceMatrix.GetNrows() != nTruthBins || unfoldedCovarianceMatrix.GetNcols() != nTruthBins){
          throw std::runtime_error(Form("unfoldEEChistograms: unfolded covariance dimensions (%dx%d) != truth bins (%d)",
            unfoldedCovarianceMatrix.GetNrows(), unfoldedCovarianceMatrix.GetNcols(), nTruthBins));
        }
        
        // Put the information from TMatrixD to truth-space TH2D:
        for(int iBin = 0; iBin < nTruthBins; iBin++){
          for(int jBin = 0; jBin < nTruthBins; jBin++){
            hCovarianceAfterUnfolding[iCentrality][iTrackPt]->SetBinContent(iBin+1, jBin+1, unfoldedCovarianceMatrix(iBin, jBin) / (hUnfoldingTruth[iCentrality][iTrackPt]->GetBinWidth(iBin+1)*hUnfoldingTruth[iCentrality][iTrackPt]->GetBinWidth(jBin+1)));
          }
        }
      } else {

        // Do the actual unfolding
        hUnfoldedDistribution[iCentrality][iTrackPt] = (TH1D*)bayesUnfold[iCentrality][iTrackPt]->Hunfold(RooUnfolding::kErrors);
      }

    } // Track pT loop
  }  // Centrality loop


  // *********************************************************************
  //     Transforming unfolded histograms back to one dimensional ones
  // *********************************************************************

  // Dissect the unfolded histograms in jet pT bins from the big histograms
  TH1D* hUnfolded[nCentralityBins][nUnfoldedJetPtBins][nTrackPtBins];

  // Initialize the dissected histograms to null
  for(int iCentrality = 0; iCentrality < nCentralityBins; iCentrality++){
    for(int iJetPt = 0; iJetPt < nUnfoldedJetPtBins; iJetPt++){
      for(int iTrackPt = 0; iTrackPt < nTrackPtBins; iTrackPt++){
        hUnfolded[iCentrality][iJetPt][iTrackPt] = NULL;
      } // Track pT loop
    } // Jet pT loop
  } // Centrality loop

  // Find the DeltaR binning within a single jet pT bin from the big histogram
  double previousBinWidth = 0;
  double currentBinWidth = 0;
  int nDeltaRBins = 0;
  for(int iBin = 1; iBin < hUnfoldingTruth[firstStudiedCentralityBin][firstStudiedTrackPtBinEEC]->GetNbinsX(); iBin++){
    currentBinWidth = hUnfoldingTruth[firstStudiedCentralityBin][firstStudiedTrackPtBinEEC]->GetBinWidth(iBin);
    if(currentBinWidth < previousBinWidth) break;
    previousBinWidth = currentBinWidth;
    nDeltaRBins++;
  }

  double deltaRBinning[nDeltaRBins+1];
  for(int iBin = 1; iBin <= nDeltaRBins+1; iBin++){
    deltaRBinning[iBin-1] = hUnfoldingTruth[firstStudiedCentralityBin][firstStudiedTrackPtBinEEC]->GetBinLowEdge(iBin);
  }

  // Create new histograms for the chosen bin range
  int jetPtUnfoldIndex = 0;
  for(int iCentrality = firstStudiedCentralityBin; iCentrality <= lastStudiedCentralityBin; iCentrality++){
    for(int iTrackPt = firstStudiedTrackPtBinEEC; iTrackPt <= lastStudiedTrackPtBinEEC; iTrackPt++){
      for(int iJetPt = 0; iJetPt < nUnfoldedJetPtBins; iJetPt++){
        if(genJetsInData){
          // If no unfolding is done, just copy the measured histograms directly for the unfolded collection
          jetPtUnfoldIndex = dataCard->FindBinIndexJetPtEEC(unfoldedJetPtBins.at(iJetPt));
          hUnfolded[iCentrality][iJetPt][iTrackPt] = (TH1D*) energyEnergyCorrelatorsFromData[iCentrality][jetPtUnfoldIndex][iTrackPt]->Clone(Form("hUnfolded%d%d%d", iCentrality, iTrackPt, iJetPt));
        } else {
          hUnfolded[iCentrality][iJetPt][iTrackPt] = new TH1D(Form("hUnfolded%d%d%d", iCentrality, iTrackPt, iJetPt), Form("hUnfolded%d%d%d", iCentrality, iTrackPt, iJetPt), nDeltaRBins, deltaRBinning);
        }
      } // Jet pT loop
    } // Track pT loop
  } // Centrality loop

  // Dissect the big histograms and fill small histograms based on the information
  // Also normalize the bins to bin width
  for(int iCentrality = firstStudiedCentralityBin; iCentrality <= lastStudiedCentralityBin; iCentrality++){
    if(genJetsInData) break; // No unfolding for gen jets
    for(int iTrackPt = firstStudiedTrackPtBinEEC; iTrackPt <= lastStudiedTrackPtBinEEC; iTrackPt++){
      for(int iJetPt = 0; iJetPt < nUnfoldedJetPtBins; iJetPt++){
        jetPtUnfoldIndex = dataCard->FindBinIndexJetPtEEC(unfoldedJetPtBins.at(iJetPt));

        for(int iBin = 1; iBin <= nDeltaRBins; iBin++){
          const int flatBin = iBin + nDeltaRBins*jetPtUnfoldIndex;
          const double width = hUnfoldedDistribution[iCentrality][iTrackPt]->GetBinWidth(flatBin);
          hUnfolded[iCentrality][iJetPt][iTrackPt]->SetBinContent(iBin, hUnfoldedDistribution[iCentrality][iTrackPt]->GetBinContent(flatBin) / width);
          hUnfolded[iCentrality][iJetPt][iTrackPt]->SetBinError(iBin, hUnfoldedDistribution[iCentrality][iTrackPt]->GetBinError(flatBin) / width);
        } // DeltaR bin loop

      } // Jet pT loop
    } // Track pT loop
  } // Centrality loop
  
  // *********************************************************************
  //                Save the unfolded histograms to a file
  // *********************************************************************
  
  // First, add the git hash used to unfold the histograms to the card
  int firstUnfoldedJetPtBin = dataCard->FindBinIndexJetPtEEC(unfoldedJetPtBins.at(0));
  int lastUnfoldedJetPtBin = dataCard->FindBinIndexJetPtEEC(unfoldedJetPtBins.at(nUnfoldedJetPtBins-1));
  const char* gitHash = "GITHASHHERE";
  dataCard->AddUnfoldingGitHash(gitHash);
  dataCard->AddFileName(EECCard::kResponseMatrixFile, unfoldConfigurationProvider->GetResponseFileName());
  dataCard->AddOneDimensionalVector(EECCard::kFirstUnfoldedCentralityBin, firstStudiedCentralityBin);
  dataCard->AddOneDimensionalVector(EECCard::kLastUnfoldedCentralityBin, lastStudiedCentralityBin);
  dataCard->AddOneDimensionalVector(EECCard::kFirstUnfoldedTrackPtBin, firstStudiedTrackPtBinEEC);
  dataCard->AddOneDimensionalVector(EECCard::kLastUnfoldedTrackPtBin, lastStudiedTrackPtBinEEC);
  dataCard->AddOneDimensionalVector(EECCard::kFirstUnfoldedJetPtBin, firstUnfoldedJetPtBin);
  dataCard->AddOneDimensionalVector(EECCard::kLastUnfoldedJetPtBin, lastUnfoldedJetPtBin);


  EECHistogramManager* histogramsSavedToFile = new EECHistogramManager(dataCard);
  histogramsSavedToFile->SetLoadEnergyEnergyCorrelators(iEnergyEnergyCorrelator == EECHistogramManager::kEnergyEnergyCorrelator);
  histogramsSavedToFile->SetLoadEnergyEnergyCorrelatorsEfficiencyVariationPlus(iEnergyEnergyCorrelator == EECHistogramManager::kEnergyEnergyCorrelatorEfficiencyVariationPlus);
  histogramsSavedToFile->SetLoadEnergyEnergyCorrelatorsEfficiencyVariationMinus(iEnergyEnergyCorrelator == EECHistogramManager::kEnergyEnergyCorrelatorEfficiencyVariationMinus);
  histogramsSavedToFile->SetLoadEnergyEnergyCorrelatorsPairEfficiencyVariationPlus(iEnergyEnergyCorrelator == EECHistogramManager::kEnergyEnergyCorrelatorPairEfficiencyVariationPlus);
  histogramsSavedToFile->SetLoadEnergyEnergyCorrelatorsPairEfficiencyVariationMinus(iEnergyEnergyCorrelator == EECHistogramManager::kEnergyEnergyCorrelatorPairEfficiencyVariationMinus);
  histogramsSavedToFile->SetLoadJetPtUnfoldingCovariance(includeCovariance);
  histogramsSavedToFile->SetCentralityBinRange(firstStudiedCentralityBin,lastStudiedCentralityBin);
  histogramsSavedToFile->SetTrackPtBinRangeEEC(firstStudiedTrackPtBinEEC,lastStudiedTrackPtBinEEC);
  histogramsSavedToFile->SetJetPtBinRangeEEC(0, dataCard->GetNJetPtBinsEEC());

  for(int iCentrality = firstStudiedCentralityBin; iCentrality <= lastStudiedCentralityBin; iCentrality++){
    for(int iTrackPt = firstStudiedTrackPtBinEEC; iTrackPt <= lastStudiedTrackPtBinEEC; iTrackPt++){
      if(includeCovariance) histogramsSavedToFile->SetUnfoldedCoverianceMatrix(hCovarianceAfterUnfolding[iCentrality][iTrackPt], iCentrality, iTrackPt);
      for(int iJetPt = 0; iJetPt < nUnfoldedJetPtBins; iJetPt++){
        jetPtUnfoldIndex = dataCard->FindBinIndexJetPtEEC(unfoldedJetPtBins.at(iJetPt));
        histogramsSavedToFile->SetUnfoldedEnergyEnergyCorrelator(hUnfolded[iCentrality][iJetPt][iTrackPt], iEnergyEnergyCorrelator, iCentrality, jetPtUnfoldIndex, iTrackPt);
      } // Jet pT loop
    } // Track pT loop
  } // Centrality loop

  if(outputFileName!=dataFileName && gSystem->AccessPathName(outputFileName)){
    if(gSystem->CopyFile(dataFileName,outputFileName,true)!=0)throw std::runtime_error("Cannot preserve raw/background/covariance objects in unfolding output");
  }
  histogramsSavedToFile->WriteUnfoldedEnergyEnergyCorrelators(outputFileName, "UPDATE");
  if(includeCovariance) histogramsSavedToFile->WriteCovarianceMatrixAfterUnfolding(outputFileName, "UPDATE", iEnergyEnergyCorrelator);
  {
    TFile metadata(outputFileName,"UPDATE");
    const char* covStatus = (iEnergyEnergyCorrelator != 0)
      ? "NOMINAL_COVARIANCE_REFERENCE_FOR_VARIATION_CENTRAL_VALUES; varied measured covariance not saved by producer"
      : (usePreSubtractMixed
          ? "APPROXIMATE_WITHIN_JET_RAW_COVARIANCE_PLUS_DIAGONAL_BMIX_SUMW2; omits off-diagonal V_B, JM/M cross-terms, C_RB signal-track sharing, and donor-pool reuse"
          : "NOMINAL_MEASURED_PER_JET_COVARIANCE");
    TNamed("UnfoldedCovarianceStatus",covStatus).Write("UnfoldedCovarianceStatus",TObject::kOverwrite);
    TNamed("UnfoldedCovarianceUnits","density_per_delta_r; truth-space covariance divided by both bin widths").Write("UnfoldedCovarianceUnits",TObject::kOverwrite);
    TNamed("BackgroundSubtractionOrder",desiredOrderTag.c_str()).Write("BackgroundSubtractionOrder",TObject::kOverwrite);
    TNamed(Form("BackgroundSubtractionOrder_family%d", iEnergyEnergyCorrelator), desiredOrderTag.c_str()).Write(Form("BackgroundSubtractionOrder_family%d", iEnergyEnergyCorrelator), TObject::kOverwrite);
    TParameter<bool>("HandleFakes",handleFakes).Write("HandleFakes",TObject::kOverwrite);
    TParameter<bool>(Form("HandleFakes_family%d", iEnergyEnergyCorrelator), handleFakes).Write(Form("HandleFakes_family%d", iEnergyEnergyCorrelator), TObject::kOverwrite);
    TNamed("UnfoldingResponse",resolvedResponsePath.c_str()).Write("UnfoldingResponse",TObject::kOverwrite);
    TNamed(Form("UnfoldingResponse_family%d", iEnergyEnergyCorrelator), resolvedResponsePath.c_str()).Write(Form("UnfoldingResponse_family%d", iEnergyEnergyCorrelator), TObject::kOverwrite);
    TParameter<int>("EffectiveResponseSubeventCut", effectiveResponseSubeventCut).Write("EffectiveResponseSubeventCut", TObject::kOverwrite);
    TParameter<int>("ExplicitIterations",iterations).Write("ExplicitIterations",TObject::kOverwrite);
    TParameter<Long64_t>("ResponseReplicaSeed",replicaSeed).Write("ResponseReplicaSeed",TObject::kOverwrite);
    if(usePreSubtractMixed){
      TParameter<int>(Form("PreSubtractionVerified_family%d", iEnergyEnergyCorrelator), 1).Write(Form("PreSubtractionVerified_family%d", iEnergyEnergyCorrelator), TObject::kOverwrite);
      TParameter<int>(Form("PreSubtractedVerifiedActiveCells_family%d", iEnergyEnergyCorrelator), preSubAudit.verifiedActiveCells).Write(Form("PreSubtractedVerifiedActiveCells_family%d", iEnergyEnergyCorrelator), TObject::kOverwrite);
      TParameter<int>(Form("PreSubtractedClippedTailCells_family%d", iEnergyEnergyCorrelator), preSubAudit.clippedTailCells).Write(Form("PreSubtractedClippedTailCells_family%d", iEnergyEnergyCorrelator), TObject::kOverwrite);
      TParameter<double>(Form("PreSubtractedMinSignedCount_family%d", iEnergyEnergyCorrelator), preSubAudit.minSignedCount).Write(Form("PreSubtractedMinSignedCount_family%d", iEnergyEnergyCorrelator), TObject::kOverwrite);
      TParameter<bool>(Form("AllowNegativeTailTruncation_family%d", iEnergyEnergyCorrelator), allowNegativeTailTruncation).Write(Form("AllowNegativeTailTruncation_family%d", iEnergyEnergyCorrelator), TObject::kOverwrite);
      TNamed("PreSubtractionTruncationPolicy", allowNegativeTailTruncation ? "TAIL_ONLY_OUTSIDE_PHYSICAL_CONE_OR_GE300GEV; signed input retained" : "STRICT_FAIL_ON_ANY_NEGATIVE_ACTIVE_CELL; signed input retained").Write("PreSubtractionTruncationPolicy", TObject::kOverwrite);
      if(!metadata.GetDirectory("preSubtractedSignedInput")) metadata.mkdir("preSubtractedSignedInput");
      metadata.cd("preSubtractedSignedInput");
      for(int iCentrality = firstStudiedCentralityBin; iCentrality <= lastStudiedCentralityBin; iCentrality++){
        for(int iTrackPt = firstStudiedTrackPtBinEEC; iTrackPt <= lastStudiedTrackPtBinEEC; iTrackPt++){
          if(preSubtractedSignedHistograms[iCentrality][iTrackPt]){
            preSubtractedSignedHistograms[iCentrality][iTrackPt]->Write(
              preSubtractedSignedHistograms[iCentrality][iTrackPt]->GetName(), TObject::kOverwrite);
          }
        }
      }
      metadata.cd();
    }
    if(iSystematic==10)TNamed("ResponseStatisticsApproximation","AN9.1.6 Gaussian matched/fake/miss Sumw2; totals reconstructed coherently; independent-fill approximation, shared-event correlations omitted; data fixed").Write();
  }

}
