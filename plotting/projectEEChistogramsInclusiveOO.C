#include "EECCard.h" R__LOAD_LIBRARY(plotting/DrawingClasses.so)
#include "EECHistogramManager.h"

#include <bitset>

/*
 * Project a 4-bin [0, 30, 50, 90, 100] OO eecAnalysis ROOT file directly into a single
 * centrality-unselected 1-bin [0, 100] (C0) projected ROOT file before background subtraction
 * and unfolding. Since 0 out of 8.03B OO events have hiBin < 0 or hiBin >= 200 and no event-by-event
 * weight or correction depends on CentralityBinEdges, integrating Axis 3 over [0, 100) produces
 * the exact unnormalized 1-bin inclusive OO distributions.
 */
void projectEEChistogramsInclusiveOO(
    TString inputFileName = "data/OO/OODATA_lowpt05_eta1p6_cent100_merged.root",
    const char* outputFileName = "OO_inclusive_projected.root",
    int histogramSelection = 73987,
    double weightExponent = 1) {

  cout << "Projecting 1-bin centrality-unselected [0, 100] OO histograms from " << inputFileName.Data() << endl;

  const char* fileWriteMode = "UPDATE";

  bool loadEventInformation = false;
  bool loadJets = false;
  bool loadTracks = false;
  bool loadUncorrectedTracks = false;
  bool loadMultiplicityInJet = false;
  bool loadParticleDensityAroundJet = false;
  bool loadParticlePtDensityAroundJet = false;
  bool loadMaxParticlePtWithinJetCone = false;
  bool loadEnergyEnergyCorrelators = true;
  bool loadEnergyEnergyCorrelatorsEfficiencyVariationPlus = false;
  bool loadEnergyEnergyCorrelatorsEfficiencyVariationMinus = false;
  bool loadEnergyEnergyCorrelatorsPairEfficiencyVariationPlus = false;
  bool loadEnergyEnergyCorrelatorsPairEfficiencyVariationMinus = false;
  bool loadJetPtClosure = false;
  bool loadJetPtResponseMatrix = false;
  bool loadJetPtUnfoldingHistograms = false;
  bool loadTrackParticleMatchingHistograms = false;
  bool loadReflectedConeQAHistograms = false;
  bool loadJetPtOneDimensionalUnfoldingHistograms = false;
  bool loadCovarianceMatrixForUnfolding = false;

  if (histogramSelection > 0) {
    std::bitset<17> bitChecker(histogramSelection);
    loadEventInformation = bitChecker.test(0);
    loadJets = bitChecker.test(1);
    loadTracks = bitChecker.test(2);
    loadUncorrectedTracks = bitChecker.test(3);
    loadMultiplicityInJet = bitChecker.test(4);
    loadParticleDensityAroundJet = bitChecker.test(5);
    loadParticlePtDensityAroundJet = bitChecker.test(6);
    loadMaxParticlePtWithinJetCone = bitChecker.test(7);
    loadEnergyEnergyCorrelators = bitChecker.test(8);
    loadEnergyEnergyCorrelatorsEfficiencyVariationPlus = bitChecker.test(9);
    loadEnergyEnergyCorrelatorsEfficiencyVariationMinus = bitChecker.test(9);
    loadEnergyEnergyCorrelatorsPairEfficiencyVariationPlus = bitChecker.test(10);
    loadEnergyEnergyCorrelatorsPairEfficiencyVariationMinus = bitChecker.test(10);
    loadJetPtClosure = bitChecker.test(11);
    loadJetPtResponseMatrix = bitChecker.test(12);
    loadJetPtUnfoldingHistograms = bitChecker.test(13);
    loadTrackParticleMatchingHistograms = bitChecker.test(14);
    loadJetPtOneDimensionalUnfoldingHistograms = bitChecker.test(15);
    loadCovarianceMatrixForUnfolding = bitChecker.test(16);
  }

  // Override ONLY centrality binning to a single centrality-unselected [0, 100] bin (C0)
  const bool readCentralityBinsFromFile = false;
  const bool readTrackPtBinsFromFile = true;
  const bool readEECJetPtBinsFromFile = true;
  const bool readEECTrackPtBinsFromFile = true;

  const int nCentralityBins = 1;
  const int nTrackPtBins = 7;
  const int nJetPtBinsEEC = 7;
  const int nTrackPtBinsEEC = 6;
  double centralityBinBorders[nCentralityBins + 1] = {0.0, 100.0};
  double trackPtBinBorders[nTrackPtBins + 1] = {0.7, 1, 2, 3, 4, 8, 12, 300};
  double jetPtBinBordersEEC[nJetPtBinsEEC + 1] = {120, 140, 160, 180, 200, 300, 500, 5020};
  double trackPtBinBordersEEC[nTrackPtBinsEEC + 1] = {0.7, 1, 2, 3, 4, 6, 300};

  int firstDrawnCentralityBin = 0;
  int lastDrawnCentralityBin = 0;
  int jetFlavor = 0;

  TFile* inputFile = TFile::Open(inputFileName);
  if (inputFile == NULL) {
    cout << "Error! The file " << inputFileName.Data() << " does not exist!" << endl;
    return;
  }

  EECCard* card = new EECCard(inputFile);
  const double lowOrig = card->GetLowBinBorderCentrality(0);
  const double highOrig = card->GetHighBinBorderCentrality(card->GetNCentralityBins() - 1);
  centralityBinBorders[0] = lowOrig;
  centralityBinBorders[1] = highOrig;

  if (loadEnergyEnergyCorrelators) {
    loadReflectedConeQAHistograms = true;
  }

  card->AddVector(EECCard::kCentralityBinEdges, nCentralityBins + 1, centralityBinBorders);
  card->AddFileName(EECCard::kInputFileName, inputFileName);
  const char* gitHash = "9e01da9c46a54d035c9e84be7d0b2f3d82d964f8";
  card->AddProjectionGitHash(gitHash);

  EECHistogramManager* histograms = new EECHistogramManager(inputFile, card);
  histograms->SetLoadEventInformation(loadEventInformation);
  histograms->SetLoadJetHistograms(loadJets);
  histograms->SetLoadTracks(loadTracks);
  histograms->SetLoadTracksUncorrected(loadUncorrectedTracks);
  histograms->SetLoadMultiplicityInJets(loadMultiplicityInJet);
  histograms->SetLoadParticleDensityAroundJets(loadParticleDensityAroundJet);
  histograms->SetLoadParticleDensityAroundJetsPtBinned(loadParticleDensityAroundJet);
  histograms->SetLoadParticlePtDensityAroundJets(loadParticlePtDensityAroundJet);
  histograms->SetLoadParticlePtDensityAroundJetsPtBinned(loadParticlePtDensityAroundJet);
  histograms->SetLoadMaxParticlePtWithinJetCone(loadMaxParticlePtWithinJetCone);
  histograms->SetLoadEnergyEnergyCorrelators(loadEnergyEnergyCorrelators);
  histograms->SetLoadEnergyEnergyCorrelatorsEfficiencyVariationPlus(loadEnergyEnergyCorrelatorsEfficiencyVariationPlus);
  histograms->SetLoadEnergyEnergyCorrelatorsEfficiencyVariationMinus(loadEnergyEnergyCorrelatorsEfficiencyVariationMinus);
  histograms->SetLoadEnergyEnergyCorrelatorsPairEfficiencyVariationPlus(loadEnergyEnergyCorrelatorsPairEfficiencyVariationPlus);
  histograms->SetLoadEnergyEnergyCorrelatorsPairEfficiencyVariationMinus(loadEnergyEnergyCorrelatorsPairEfficiencyVariationMinus);
  histograms->SetLoad2DHistograms(true);
  histograms->SetLoadJetPtClosureHistograms(loadJetPtClosure);
  histograms->SetLoadJetPtResponseMatrix(loadJetPtResponseMatrix);
  histograms->SetLoadJetPtUnfoldingHistograms(loadJetPtUnfoldingHistograms);
  histograms->SetLoadTrackParticleMatchingHistograms(loadTrackParticleMatchingHistograms);
  histograms->SetLoadReflectedConeQAHistograms(loadReflectedConeQAHistograms);
  histograms->SetLoadJetPtOneDimensionalUnfoldingHistograms(loadJetPtOneDimensionalUnfoldingHistograms);
  histograms->SetLoadJetPtUnfoldingCovariance(loadCovarianceMatrixForUnfolding);
  histograms->SetJetFlavor(jetFlavor);
  histograms->SetLoadedWeightExponent(weightExponent);

  histograms->SetCentralityBins(readCentralityBinsFromFile, nCentralityBins, centralityBinBorders, true);
  histograms->SetCentralityBinRange(firstDrawnCentralityBin, lastDrawnCentralityBin);
  histograms->SetTrackPtBins(readTrackPtBinsFromFile, nTrackPtBins, trackPtBinBorders, true);
  histograms->SetJetPtBinsEEC(readEECJetPtBinsFromFile, nJetPtBinsEEC, jetPtBinBordersEEC, true);
  histograms->SetTrackPtBinsEEC(readEECTrackPtBinsFromFile, nTrackPtBinsEEC, trackPtBinBordersEEC, true);

  histograms->LoadHistograms();
  histograms->Write(outputFileName, fileWriteMode);
}
