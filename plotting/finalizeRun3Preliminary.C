#include "EECHistogramManager.h"
#include "EECCard.h"
#include "EECPreSubtractionContract.h"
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
void finalizeRun3Preliminary(TString input,TString output,TString evaluatedScaleFile="",double normLow=0.008,double normHigh=0.39,int family=0,int backgroundSystematic=0){
 TH1::AddDirectory(false);
 if(!gSystem->AccessPathName(output))throw std::runtime_error("Final output already exists; choose a new artifact");
 TFile file(input,"READ");if(file.IsZombie())throw std::runtime_error("Missing unfolded input");
 EECCard card(&file);const bool run3=card.GetDataType().Contains("OO")||card.GetDataType().Contains("ppRef");
 if(!run3 || !file.Get("UnfoldedCovarianceUnits"))throw std::runtime_error("Requires Run-3 unfolded density covariance with verified units");
 if(family<0 || family>4)throw std::invalid_argument("Unknown EEC family");
 const TNamed* bgOrderTag=dynamic_cast<const TNamed*>(file.Get("BackgroundSubtractionOrder"));
 const TNamed* famOrderTag=dynamic_cast<const TNamed*>(file.Get(Form("BackgroundSubtractionOrder_family%d",family)));
 const TParameter<int>* famVerified=dynamic_cast<const TParameter<int>*>(file.Get(Form("PreSubtractionVerified_family%d",family)));
 const bool preSubtracted=EECPreSubtractionContract::ResolveVerifiedFamilyPreSubtractionFlag(
  bgOrderTag?bgOrderTag->GetTitle():"",
  famOrderTag?famOrderTag->GetTitle():"",
  famVerified!=nullptr,
  famVerified?famVerified->GetVal():0);
 if(!preSubtracted && evaluatedScaleFile.IsNull())throw std::runtime_error("POST_UNFOLDING_K_SCALED requires an explicit evaluatedScaleFile");
 if(family){auto* amplitude=dynamic_cast<TVectorT<float>*>(file.Get("JCard/TrackEfficiencyVariation"));if(!amplitude || (*amplitude)[1]==0)throw std::runtime_error("NOT_EVALUATED_MISSING_INPUT: zero tracking/pair data-MC amplitude cannot establish a nuisance result");}
 auto managerOwner=std::make_unique<EECHistogramManager>(&file);auto& manager=*managerOwner;
 manager.SetLoadEnergyEnergyCorrelators(family==0);manager.SetLoadEnergyEnergyCorrelatorsEfficiencyVariationPlus(family==1);manager.SetLoadEnergyEnergyCorrelatorsEfficiencyVariationMinus(family==2);manager.SetLoadEnergyEnergyCorrelatorsPairEfficiencyVariationPlus(family==3);manager.SetLoadEnergyEnergyCorrelatorsPairEfficiencyVariationMinus(family==4);
 manager.SetCentralityBinRange(card.GetFirstUnfoldedCentralityBin(),card.GetLastUnfoldedCentralityBin());manager.SetTrackPtBinRangeEEC(card.GetFirstUnfoldedTrackPtBin(),card.GetLastUnfoldedTrackPtBin());manager.SetJetPtBinRangeEEC(card.GetFirstUnfoldedJetPtBin(),card.GetLastUnfoldedJetPtBin());
 manager.SubtractBackgroundFromUnfolded(0,backgroundSystematic,evaluatedScaleFile);
 TFile result(output,"CREATE");if(result.IsZombie())throw std::runtime_error("Cannot create final output");card.Write(&result);result.cd();
 TNamed("ProcessingOrder",preSubtracted?"calibration+single+pair -> pre-unfolding mixed-cone subtraction -> pure-signal jet-pT unfolding -> common-window unit area":"calibration+single+pair -> jet-pT unfolding -> yield-adjusted background subtraction -> common-window unit area").Write();
 TNamed("BackgroundSubtractionOrder",preSubtracted?"PRE_UNFOLDING_MIXED_CONE":"POST_UNFOLDING_K_SCALED").Write();
 TNamed("InputFile",input.Data()).Write();TNamed("EvaluatedBackgroundFactors",evaluatedScaleFile.Data()).Write();
 if(!preSubtracted && !evaluatedScaleFile.IsNull()){
  std::ifstream factorInput(evaluatedScaleFile.Data());std::ostringstream factorText;factorText<<factorInput.rdbuf();
  TNamed("BackgroundFactorPayload",factorText.str().c_str()).Write();
  TNamed("BackgroundFactorConvention","multiply_after_unfolded_over_raw").Write();
 } else {
  TNamed("BackgroundFactorConvention","none_required_pre_subtracted_before_unfolding").Write();
 }
 TParameter<int>("BackgroundSystematic",backgroundSystematic).Write();TParameter<int>("EECHistogramFamily",family).Write();
 TNamed("StatisticalCovarianceStatus",preSubtracted?"APPROXIMATE_WITHIN_JET_RAW_COVARIANCE_PLUS_DIAGONAL_BMIX_SUMW2; propagated through RooUnfold and unit-area normalization; omits off-diagonal V_B, JM/M cross-terms, C_RB signal-track sharing, and donor-pool reuse":"APPROXIMATE_WITHIN_JET_RAW_COVARIANCE_UNFOLDED_ONLY; post-unfolding background covariance and C_RB omitted").Write();
 TNamed("NormalizationBinConvention","native angular bins selected by centers in [NormalizationLow,NormalizationHigh]; no negative clipping").Write();
 TNamed("PhysicsStatus","PRELIMINARY_CONTROL; independent pair/full-chain qualification must be supplied before claiming validated measurement").Write();
 TParameter<double>("NormalizationLow",normLow).Write();TParameter<double>("NormalizationHigh",normHigh).Write();
 const bool isOO=card.GetDataType().Contains("OO")||card.GetAlternativeDataType(false).Contains("OO");
 TNamed("JESStatus","PLACEHOLDER_PENDING_RUN3_INPUT").Write();
 TNamed("JERStatus","PLACEHOLDER_PENDING_RUN3_INPUT").Write();
 TNamed("TrackPairEfficiencyStatus",isOO?"EVALUATED_DATA":"PLACEHOLDER_PENDING_RUN3_INPUT").Write();
 TNamed("SingleTrackEfficiencyStatus","EVALUATED_DATA").Write();
 TNamed("TrackSelectionStatus","PLACEHOLDER_PENDING_RUN3_INPUT").Write();
 TNamed("CentralityShiftStatus",isOO?"EVALUATED_DATA":"NOT_APPLICABLE_PP").Write();
 TNamed("BackgroundSubtractionStatus",isOO?"EVALUATED_DATA":"PLACEHOLDER_PENDING_RUN3_INPUT").Write();
 for(int c=card.GetFirstUnfoldedCentralityBin();c<=card.GetLastUnfoldedCentralityBin();++c)for(int t=card.GetFirstUnfoldedTrackPtBin();t<=card.GetLastUnfoldedTrackPtBin();++t){
  auto* flat=manager.GetHistogramJetPtUnfoldingCovariance(EECHistogramManager::kCovarianceMatrixUnfolded,c,t,family);if(!flat)throw std::runtime_error("Missing family-qualified unfolded covariance");
  for(int j=card.GetFirstUnfoldedJetPtBin();j<=card.GetLastUnfoldedJetPtBin();++j){
   std::pair<double,double> bounds=card.GetBinBordersJetPtEEC(j);
   auto* u=manager.GetHistogramEnergyEnergyCorrelatorProcessed(family,c,j,t,EECHistogramManager::kEnergyEnergyCorrelatorUnfolded);
   auto* b=manager.GetHistogramEnergyEnergyCorrelatorProcessed(family,c,j,t,EECHistogramManager::kEnergyEnergyCorrelatorBackgroundAfterUnfolding);
   if(!u || !b)throw std::runtime_error("Missing unfolded/background histogram");int n=u->GetNbinsX();TMatrixD vu(n,n),vn(n,n);
   if(flat->GetNbinsX()!=n*card.GetNJetPtBinsEEC())throw std::runtime_error("Truth-space covariance layout differs");
   for(int x=0;x<n;++x)for(int y=0;y<n;++y)vu(x,y)=flat->GetBinContent(j*n+x+1,j*n+y+1);
   std::unique_ptr<TH1D> shape((TH1D*)u->Clone(Form("eec_C%d_J%.0f_%.0f_T%.1f_n%d",c,bounds.first,bounds.second,card.GetLowBinBorderTrackPtEEC(t),card.GetWeightExponent())));
   EECHistogramManager::PropagateCovarianceSubtractionAndNormalization(u,&vu,b,nullptr,shape.get(),&vn,normLow,normHigh);
   result.cd();shape->Write();vn.Write(TString(shape->GetName())+"_cov");u->Write(TString(shape->GetName())+"_unfolded");b->Write(TString(shape->GetName())+"_background");
  }
 }
 result.Close();
}
