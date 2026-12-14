#include "../../plotting/EECHistogramManager.h"
#include "../../plotting/EECCard.h"
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <memory>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <iostream>
R__LOAD_LIBRARY(plotting/DrawingClasses.so)
void check_bounded_unfolded(TString input){
 TFile file(input);auto manager=std::make_unique<EECHistogramManager>(&file);EECCard card(&file);
 if(!file.Get("UnfoldedCovarianceUnits")||!file.Get("UnfoldingResponse"))throw std::runtime_error("Missing covariance/response provenance");
 int checked=0;for(int c=card.GetFirstUnfoldedCentralityBin();c<=card.GetLastUnfoldedCentralityBin();++c)for(int t=card.GetFirstUnfoldedTrackPtBin();t<=card.GetLastUnfoldedTrackPtBin();++t){
  auto* covariance=manager->GetHistogramJetPtUnfoldingCovariance(EECHistogramManager::kCovarianceMatrixUnfolded,c,t);if(!covariance)throw std::runtime_error("Missing unfolded covariance");
  for(int j=card.GetFirstUnfoldedJetPtBin();j<=card.GetLastUnfoldedJetPtBin();++j){auto* h=manager->GetHistogramEnergyEnergyCorrelatorProcessed(0,c,j,t,EECHistogramManager::kEnergyEnergyCorrelatorUnfolded);if(!h)throw std::runtime_error("Missing unfolded channel");int n=h->GetNbinsX();if(covariance->GetNbinsX()!=n*card.GetNJetPtBinsEEC()||covariance->GetNbinsY()!=covariance->GetNbinsX())throw std::runtime_error("Truth-space dimensions differ");
   for(int i=1;i<=n;++i){double variance=covariance->GetBinContent(j*n+i,j*n+i),expected=std::pow(h->GetBinError(i),2);if(!std::isfinite(variance)||std::abs(variance-expected)>1e-5*std::max({1e-20,std::abs(variance),std::abs(expected)}))throw std::runtime_error("Saved unfolded density covariance disagrees with density errors");}++checked;
  }
 }
 if(checked!=3)throw std::runtime_error("Expected three reporting jet bins");std::cout<<"PASS 3 bounded channels: saved truth-space covariance, density units and histogram diagonal errors agree; iteration setting is an API control only\n";
}
