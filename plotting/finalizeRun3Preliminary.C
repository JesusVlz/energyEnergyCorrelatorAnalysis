#include "EECHistogramManager.h"
#include "EECCard.h"
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TMatrixD.h>
#include <TSystem.h>
#include <memory>
#include <stdexcept>
#include <fstream>
#include <sstream>
R__LOAD_LIBRARY(plotting/DrawingClasses.so)
// Same native manager/legacyC1 arithmetic as closure. W is explicit and shared.
void finalizeRun3Preliminary(TString input,TString output,TString evaluatedScaleFile,double normLow,double normHigh,int family=0,int backgroundSystematic=0){
 TH1::AddDirectory(false);
 if(!gSystem->AccessPathName(output))throw std::runtime_error("Final output already exists; choose a new artifact");
 TFile file(input,"READ");if(file.IsZombie())throw std::runtime_error("Missing unfolded input");
 EECCard card(&file);const bool run3=card.GetDataType().Contains("OO")||card.GetDataType().Contains("ppRef");
 if(!run3 || !file.Get("UnfoldedCovarianceUnits"))throw std::runtime_error("Requires Run-3 unfolded density covariance with verified units");
 if(family<0 || family>4)throw std::invalid_argument("Unknown EEC family");
 if(family){auto* amplitude=dynamic_cast<TVectorT<float>*>(file.Get("JCard/TrackEfficiencyVariation"));if(!amplitude || (*amplitude)[1]==0)throw std::runtime_error("NOT_EVALUATED_MISSING_INPUT: zero tracking/pair data-MC amplitude cannot establish a nuisance result");}
 auto managerOwner=std::make_unique<EECHistogramManager>(&file);auto& manager=*managerOwner;
 manager.SetLoadEnergyEnergyCorrelators(family==0);manager.SetLoadEnergyEnergyCorrelatorsEfficiencyVariationPlus(family==1);manager.SetLoadEnergyEnergyCorrelatorsEfficiencyVariationMinus(family==2);manager.SetLoadEnergyEnergyCorrelatorsPairEfficiencyVariationPlus(family==3);manager.SetLoadEnergyEnergyCorrelatorsPairEfficiencyVariationMinus(family==4);
 manager.SetCentralityBinRange(card.GetFirstUnfoldedCentralityBin(),card.GetLastUnfoldedCentralityBin());manager.SetTrackPtBinRangeEEC(card.GetFirstUnfoldedTrackPtBin(),card.GetLastUnfoldedTrackPtBin());manager.SetJetPtBinRangeEEC(card.GetFirstUnfoldedJetPtBin(),card.GetLastUnfoldedJetPtBin());
 manager.SubtractBackgroundFromUnfolded(0,backgroundSystematic,evaluatedScaleFile);
 TFile result(output,"CREATE");if(result.IsZombie())throw std::runtime_error("Cannot create final output");card.Write(&result);result.cd();
 TNamed("ProcessingOrder","calibration+single+pair -> jet-pT unfolding -> yield-adjusted legacyC1 background subtraction -> common-window unit area").Write();
 TNamed("InputFile",input.Data()).Write();TNamed("EvaluatedBackgroundFactors",evaluatedScaleFile.Data()).Write();
 std::ifstream factorInput(evaluatedScaleFile.Data());std::ostringstream factorText;factorText<<factorInput.rdbuf();
 TNamed("BackgroundFactorPayload",factorText.str().c_str()).Write();
 TNamed("BackgroundFactorConvention","multiply_after_unfolded_over_raw").Write();
 TParameter<int>("BackgroundSystematic",backgroundSystematic).Write();TParameter<int>("EECHistogramFamily",family).Write();
 TNamed("StatisticalCovarianceStatus","APPROXIMATION: measured per-jet covariance propagated through RooUnfold; diagonal background pair Sumw2; unfolded/background cross covariance and donor-reuse correlations unavailable; fitted yield-scale correlations omitted").Write();
 TNamed("NormalizationBinConvention","native angular bins selected by centers in [NormalizationLow,NormalizationHigh]; no negative clipping").Write();
 TNamed("PhysicsStatus","PRELIMINARY_CONTROL; independent pair/full-chain qualification must be supplied before claiming validated measurement").Write();
 TParameter<double>("NormalizationLow",normLow).Write();TParameter<double>("NormalizationHigh",normHigh).Write();
 TNamed("JERStatus","DEFERRED_BY_OWNER").Write();TNamed("TrackSelectionStatus","DEFERRED_BY_OWNER").Write();
 for(int c=card.GetFirstUnfoldedCentralityBin();c<=card.GetLastUnfoldedCentralityBin();++c)for(int t=card.GetFirstUnfoldedTrackPtBin();t<=card.GetLastUnfoldedTrackPtBin();++t){
  auto* flat=manager.GetHistogramJetPtUnfoldingCovariance(EECHistogramManager::kCovarianceMatrixUnfolded,c,t);if(!flat)throw std::runtime_error("Missing unfolded covariance");
  for(double low:{40.,80.,120.}){
   std::pair<double,double> bounds{low,low==40?80:low+40};int j=card.FindBinIndexJetPtEEC(bounds);if(j<0 || j<card.GetFirstUnfoldedJetPtBin() || j>card.GetLastUnfoldedJetPtBin())continue;
   auto* u=manager.GetHistogramEnergyEnergyCorrelatorProcessed(family,c,j,t,EECHistogramManager::kEnergyEnergyCorrelatorUnfolded);
   auto* b=manager.GetHistogramEnergyEnergyCorrelatorProcessed(family,c,j,t,EECHistogramManager::kEnergyEnergyCorrelatorBackgroundAfterUnfolding);
   if(!u || !b)throw std::runtime_error("Missing unfolded/background histogram");int n=u->GetNbinsX();TMatrixD vu(n,n),vn(n,n);
   if(flat->GetNbinsX()!=n*card.GetNJetPtBinsEEC())throw std::runtime_error("Truth-space covariance layout differs");
   for(int x=0;x<n;++x)for(int y=0;y<n;++y)vu(x,y)=flat->GetBinContent(j*n+x+1,j*n+y+1);
   std::unique_ptr<TH1D> shape((TH1D*)u->Clone(Form("eec_C%d_J%.0f_%.0f_T%.0f_n%d",c,bounds.first,bounds.second,card.GetLowBinBorderTrackPtEEC(t),card.GetWeightExponent())));
   EECHistogramManager::PropagateCovarianceSubtractionAndNormalization(u,&vu,b,nullptr,shape.get(),&vn,normLow,normHigh);
   result.cd();shape->Write();vn.Write(TString(shape->GetName())+"_cov");u->Write(TString(shape->GetName())+"_unfolded");b->Write(TString(shape->GetName())+"_background");
  }
 }
 result.Close();
}
