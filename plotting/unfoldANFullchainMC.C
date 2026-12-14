// Nominal RecoReco MC measurement adapter, based on the existing rectangular helper.
// Parent SHA256: 248672b2a19be941a9f54f4523a4cbc374fa8ada3171f4c0813cb145e1ce1f55
// No RecoReco truth marginal is invented: the GenGen same-fold S0 reference is separate.
// This step is inclusive unfolding, before background adjustment and signal extraction.
#include <RooUnfoldBayes.h>
#include <RooUnfoldResponse.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TMatrixD.h>
#include <TNamed.h>
#include <TObjString.h>
#include <cctype>
#include <TParameter.h>
#include <TSystem.h>
#include <TVectorD.h>
#include <TVectorT.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
R__LOAD_LIBRARY(libRooUnfold)

// Standalone diagnostic: the guarded legacy consumer remains unchanged.
// mode=mc-measured: RecoReco measured counts and an opposite-fold RecoGen response.
// Same-fold GenGen S0 truth is a separate downstream signal reference.
// OO: measured40--200 GeV; all truth5--5020 GeV. pp: native common layout.
// Native stored measured covariance is in counts; projected EECs are densities.
namespace ANFullchainRectangular {
void Need(bool value,const std::string& message){if(!value)throw std::runtime_error(message);}
std::string Text(TFile& f,const char* name){auto* o=f.Get(name);Need(o,std::string("Missing provenance marker ")+name);if(auto* t=dynamic_cast<TObjString*>(o))return t->GetString().Data();return o->GetTitle();}
std::string Quote(const std::string& s){std::string q="'";for(char c:s){if(c=='\'')q+="'\\''";else q+=c;}return q+"'";}
std::string SHA256(const char* path){std::string result=gSystem->GetFromPipe(("sha256sum -- "+Quote(path)).c_str()).Data();Need(result.size()>=64,"Cannot hash provenance input");result=result.substr(0,64);for(char c:result)Need(std::isxdigit(static_cast<unsigned char>(c)),"Invalid SHA256 output");return result;}
bool Near(double a,double b){return std::abs(a-b)<1.e-4;}
std::vector<double> Card(TFile& f,const char* name){
 auto* v=dynamic_cast<TVectorT<float>*>(f.Get((std::string("JCard/")+name).c_str()));
 Need(v&&v->GetLwb()==1,std::string("Missing card field ")+name);
 std::vector<double> out;for(int i=1;i<=v->GetNoElements();++i)out.push_back((*v)[i]);return out;
}
double Scalar(TFile& f,const char* name){auto v=Card(f,name);Need(v.size()==1,std::string("Non-scalar card field ")+name);return v[0];}
bool Equal(const std::vector<double>& a,const std::vector<double>& b){if(a.size()!=b.size())return false;for(size_t i=0;i<a.size();++i)if(!Near(a[i],b[i]))return false;return true;}
int Interval(const std::vector<double>& edges,double low,double high){for(size_t i=0;i+1<edges.size();++i)if(Near(edges[i],low)&&Near(edges[i+1],high))return i;throw std::runtime_error("Requested physical interval missing");}
int Threshold(const std::vector<double>& edges,double low){for(size_t i=0;i+1<edges.size();++i)if(Near(edges[i],low))return i;throw std::runtime_error("Requested physical track threshold missing");}
template<class T>T* Get(TFile& f,const std::string& path){auto* h=dynamic_cast<T*>(f.Get(path.c_str()));Need(h,"Missing or wrongly typed object "+path+" in "+f.GetName());return h;}
std::vector<double> AxisEdges(const TAxis& axis){std::vector<double> e(axis.GetNbins()+1);for(int i=0;i<=axis.GetNbins();++i)e[i]=axis.GetBinLowEdge(i+1);return e;}
void AxisEqual(const TAxis& a,const TAxis& b){Need(Equal(AxisEdges(a),AxisEdges(b)),"Histogram axis mismatch");}
void FlowZero(const TH1& h){Need(h.GetBinContent(0)==0&&h.GetBinContent(h.GetNbinsX()+1)==0,"Nonzero marginal flow requires explicit qualification");}
void FlowZero(const TH2& h){for(int i=0;i<=h.GetNbinsX()+1;++i)for(int j=0;j<=h.GetNbinsY()+1;++j)if(i==0||j==0||i==h.GetNbinsX()+1||j==h.GetNbinsY()+1)Need(h.GetBinContent(i,j)==0,"Nonzero response flow requires explicit qualification");}
void SaveCard(TFile& source,TFile& output,const char* name){auto* in=source.GetDirectory("JCard");Need(in,"Missing JCard");auto* out=output.mkdir(name);TDirectory::TContext context(out);TIter next(in->GetListOfKeys());while(auto* key=dynamic_cast<TKey*>(next())){std::unique_ptr<TObject> obj(key->ReadObj());obj->Write(key->GetName());}}
void SaveVector(const std::vector<double>& values,const char* name){TVectorD v(values.size());for(size_t i=0;i<values.size();++i)v[i]=values[i];v.Write(name);}
double Residual(double total,double projection,const char* what){double r=total-projection;Need(std::isfinite(r)&&r>=-5.e-5*std::max({1.,std::abs(total),std::abs(projection)}),std::string("Incoherent response component: ")+what);return r<0?0:r;}
}

// Single physical centrality/weight/track channel, three reporting jet intervals plus160--200 control.
// Call both reciprocal folds separately, with distinct fresh output paths.
// Output contains inclusive unfolded EECs and covariance; no closure scores or plots.
void unfoldANFullchainMC(const char* mode,const char* measuredPath,const char* responsePath,const char* outputPath,
 double centralityLow,double centralityHigh,int power,double threshold=2.,int maximumIterations=20,int minimumIteration=1,const char* covarianceMode="",const char* responseFold="",const char* verifiedReceipt="",const char* verifiedReceiptSHA256=""){
 using namespace ANFullchainRectangular;
 Need(std::string(mode)=="mc-measured","mode must be mc-measured; particle-level signal is supplied separately");
 const std::string trainingFold=responseFold;Need(trainingFold=="A"||trainingFold=="B","Explicit response fold A or B required");Need(std::string(verifiedReceipt).size()>0&&std::string(verifiedReceiptSHA256).size()==64,"A hash-pinned verified input receipt is required");Need(SHA256(verifiedReceipt)==verifiedReceiptSHA256,"Verified input receipt hash differs");
 const std::string covMode=covarianceMode;Need(covMode=="threshold-resolved"||covMode=="native-legacy","Explicit covariance mode required: threshold-resolved or native-legacy");
 Need(power==1||power==2,"Only energy powers1 and2 supported");Need(Near(threshold,2)||Near(threshold,2.5)||Near(threshold,3),"Supported track thresholds are2,2.5,3GeV");
 Need(minimumIteration>=1&&maximumIterations>=minimumIteration&&maximumIterations<=60,"Iteration range must be within1--60");
 Need(gSystem->AccessPathName(outputPath),"Choose a fresh output ROOT path");Need(std::string(measuredPath)!=responsePath,"Requires different measured and training files");
 TH1::AddDirectory(false);std::unique_ptr<TFile> input(TFile::Open(measuredPath)),source(TFile::Open(responsePath));Need(input&&!input->IsZombie()&&source&&!source->IsZombie(),"Cannot open measured/training input");
 const std::string measuredFold=Text(*input,"PhysicalEventFold");Need((measuredFold=="A"||measuredFold=="B")&&trainingFold!=measuredFold,"Training and measured physical folds must differ");TFile proof(verifiedReceipt,"READ");Need(!proof.IsZombie(),"Unreadable verified input receipt");Need(Text(proof,"ReceiptType")=="VERIFIED_NATIVE_MC_UNFOLDING_INPUTS_V1","Unrecognized verified input receipt");
 for(const auto& pair:std::vector<std::pair<const char*,std::string>>{{"MeasuredPath",measuredPath},{"ResponsePath",responsePath},{"MeasuredFold",measuredFold},{"ResponseFold",trainingFold},{"MeasuredSHA256",SHA256(measuredPath)},{"ResponseSHA256",SHA256(responsePath)},{"ProjectionScope",Text(*input,"ProjectionScope")}})Need(Text(proof,pair.first)==pair.second,std::string("Verified receipt mismatch: ")+pair.first);
 const int responseType=std::lround(Scalar(*source,"DataType")),inputType=std::lround(Scalar(*input,"DataType"));const bool oo=responseType==10;Need(oo||responseType==12,"Response must be OO or ppRef MC");
 Need(inputType==responseType,"Measured and response collision systems/types differ");
 Need(Near(Scalar(*input,"McCorrelationType"),0)&&Near(Scalar(*source,"McCorrelationType"),1),"Requires RecoReco measured MC and RecoGen response");
 Need(Near(Scalar(*input,"DisableTrackPairEfficiencyCorrection"),0),"Requires fixed nominal pair correction enabled");
 Need((int(std::lround(Scalar(*input,"BackgroundMethods")))&6)==6,"Requires nominal mixed and perpendicular background cone pairings");
 for(TFile* f:{input.get(),source.get()}){Need(Near(Scalar(*f,"Run3TrackSelection"),0)&&Text(*f,"JCard/Run3TrackSelectionString")=="Nominal","Requires nominal Run3 track selection");Need(Near(Scalar(*f,"TrackEfficiencyVariation"),0),"Single-track efficiency variations are deferred");Need(Near(Scalar(*f,"MinPairTrackPt"),2),"Requires fixed nominal MinPairTrackPt2");for(const auto& cut:std::vector<std::pair<const char*,double>>{{"TrackEtaCut",2.4},{"MaxTrackPtCut",500},{"MaxTrackPtRelativeError",.1},{"VertexMaxDistance",3}})Need(Near(Scalar(*f,cut.first),cut.second),std::string("Non-nominal track cut ")+cut.first);Need(Scalar(*f,"MinTrackPtCut")<=threshold+1.e-6,"Track preselection excludes requested EEC threshold");}
 Need(Near(Scalar(*input,"MinTrackPtCut"),.5),"Requires fixed nominal reconstructed-track preselection0.5");Need(Text(*input,"JCard/Run3TrackPairCorrectionFileString")==Text(proof,"NominalPairCorrectionFile"),"Nominal pair-correction provenance differs");
 for(const char* key:{"JetRadius","JetAxis","JetType","Run3JetID","Run3JEC","JetUncertainty"})Need(Near(Scalar(*input,key),Scalar(*source,key)),std::string("Selection mismatch: ")+key);
 Need(Near(Scalar(*source,"JetRadius"),.4)&&Near(Scalar(*source,"JetAxis"),1)&&Near(Scalar(*source,"JetType"),1),"Requires R=0.4 native WTA jets");
 Need(Scalar(*source,"JetUncertainty")==0&&Scalar(*source,"JetPtWeight")==0,"Requires nominal identical-fill-weight response");
 Need(Equal(Card(*input,"WeightExponent"),{double(power)})&&Equal(Card(*source,"WeightExponent"),{double(power)}),"Input/response requested power mismatch");
 Need(Equal(Card(*input,"TrackPtBinEdgesEEC"),Card(*source,"TrackPtBinEdgesEEC")),"Track layouts differ");
 Need(Near(Scalar(*source,"MinJetPtUnfoldingReco"),oo?40.:10.)&&Near(Scalar(*source,"MinJetPtUnfoldingTruth"),5.),"Unexpected response guards");
 Need(Near(Scalar(*input,"MinJetPtUnfoldingReco"),oo?40.:10.)&&Near(Scalar(*input,"MinJetPtUnfoldingTruth"),5.),"Unexpected measured guards");
 const auto truthJets=Card(*source,"JetPtBinEdgesEEC"),inputJets=Card(*input,"JetPtBinEdgesEEC");
 const std::vector<double> measuredJets=oo?std::vector<double>{40,80,120,160,200}:inputJets;
 if(oo)Need(Equal(truthJets,{5,10,20,40,80,120,160,200,300,500,5020}),"Unexpected OO truth/source jet layout");
 Need(Equal(inputJets,truthJets),"Native MC jet layout differs from the response layout");
 if(!oo)Need(Equal(inputJets,truthJets),"pp native layouts differ");
 int sourceC=Interval(Card(*source,"CentralityBinEdges"),centralityLow,centralityHigh),inputC=Interval(Card(*input,"CentralityBinEdges"),centralityLow,centralityHigh),track=Threshold(Card(*source,"TrackPtBinEdgesEEC"),threshold);
 std::string sourceTag=Form("_C%dT%d",sourceC,track),inputTag=Form("_C%dT%d",inputC,track);
 auto* originalM=Get<TH1D>(*source,"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured"+sourceTag);auto* originalT=Get<TH1D>(*source,"jetPtUnfoldingTruth/jetPtUnfoldingTruth"+sourceTag);auto* originalA=Get<TH2D>(*source,"jetPtUnfoldingResponse/jetPtUnfoldingResponse"+sourceTag);
 const int truthBlocks=truthJets.size()-1;Need(originalT->GetNbinsX()%truthBlocks==0,"Truth flattening dimensions differ");const int nDr=originalT->GetNbinsX()/truthBlocks;Need(nDr==32,"Unexpected native angular bin count");
 const int ny=originalT->GetNbinsX(),nx=(measuredJets.size()-1)*nDr;Need(originalM->GetNbinsX()==ny&&originalA->GetNbinsX()==ny&&originalA->GetNbinsY()==ny,"Source M/T/A native layouts differ");
 AxisEqual(*originalM->GetXaxis(),*originalA->GetXaxis());AxisEqual(*originalT->GetXaxis(),*originalA->GetYaxis());FlowZero(*originalM);FlowZero(*originalT);FlowZero(*originalA);
 std::vector<double> dr(nDr+1);for(int i=0;i<=nDr;++i)dr[i]=originalT->GetXaxis()->GetBinLowEdge(i+1);Need(Near(dr.front(),0)&&Near(dr.back(),.8),"Unexpected angular support");
 for(int j=0;j<truthBlocks;++j)for(int i=0;i<=nDr;++i)Need(Near(originalT->GetXaxis()->GetBinLowEdge(j*nDr+i+1)-j*dr.back(),dr[i]),"Source truth angular blocks differ");
 std::vector<int> rowMap(nx);std::vector<double> measuredFlat(nx+1);for(int j=0;j<int(measuredJets.size())-1;++j){int oldj=Interval(truthJets,measuredJets[j],measuredJets[j+1]);for(int i=0;i<nDr;++i){rowMap[j*nDr+i]=oldj*nDr+i;measuredFlat[j*nDr+i]=j*dr.back()+dr[i];}}measuredFlat[nx]=(measuredJets.size()-1)*dr.back();
 auto truthFlat=AxisEdges(*originalT->GetXaxis());TH1D modelM("selectedResponseMeasured","",nx,measuredFlat.data()),modelT("retainedResponseTruth","",ny,truthFlat.data()),observed("measuredCounts","",nx,measuredFlat.data());TH2D modelA("selectedResponseMatrix","",nx,measuredFlat.data(),ny,truthFlat.data());
 TH1D fakes("selectedResponseFakes","",nx,measuredFlat.data()),misses("retainedResponseMisses","",ny,truthFlat.data());
 modelM.Sumw2();modelT.Sumw2();modelA.Sumw2();fakes.Sumw2();misses.Sumw2();observed.Sumw2();
 for(int j=1;j<=ny;++j){modelT.SetBinContent(j,originalT->GetBinContent(j));modelT.SetBinError(j,originalT->GetBinError(j));}
 for(int i=1;i<=nx;++i){int oldi=rowMap[i-1]+1;modelM.SetBinContent(i,originalM->GetBinContent(oldi));modelM.SetBinError(i,originalM->GetBinError(oldi));double sum=0,var=0;for(int j=1;j<=ny;++j){double value=originalA->GetBinContent(oldi,j),error=originalA->GetBinError(oldi,j);modelA.SetBinContent(i,j,value);modelA.SetBinError(i,j,error);sum+=value;var+=error*error;}fakes.SetBinContent(i,Residual(modelM.GetBinContent(i),sum,"fake yield"));fakes.SetBinError(i,std::sqrt(Residual(std::pow(modelM.GetBinError(i),2),var,"fake Sumw2")));}
 for(int j=1;j<=ny;++j){double sum=0,var=0;for(int i=1;i<=nx;++i){sum+=modelA.GetBinContent(i,j);var+=std::pow(modelA.GetBinError(i,j),2);}misses.SetBinContent(j,Residual(modelT.GetBinContent(j),sum,"miss yield"));misses.SetBinError(j,std::sqrt(Residual(std::pow(modelT.GetBinError(j),2),var,"miss Sumw2")));}
 const std::string covarianceKey=covMode=="threshold-resolved"?"jetPtUnfoldingCovarianceThresholdResolved/jetPtUnfoldingCovarianceThresholdResolved":"jetPtUnfoldingCovariance/jetPtUnfoldingCovariance";auto* inputCov=Get<TH2D>(*input,covarianceKey+inputTag);const int originalInputSize=ny;Need(inputCov->GetNbinsX()==originalInputSize&&inputCov->GetNbinsY()==originalInputSize,"Measured covariance dimensions differ");TMatrixD measuredCov(nx,nx);
 auto* validationM=Get<TH1D>(*input,"jetPtUnfoldingMeasured/jetPtUnfoldingMeasured"+inputTag);AxisEqual(*validationM->GetXaxis(),*originalM->GetXaxis());AxisEqual(*inputCov->GetXaxis(),*validationM->GetXaxis());AxisEqual(*inputCov->GetYaxis(),*validationM->GetXaxis());FlowZero(*validationM);for(int i=0;i<nx;++i){observed.SetBinContent(i+1,validationM->GetBinContent(rowMap[i]+1));observed.SetBinError(i+1,validationM->GetBinError(rowMap[i]+1));}
 for(int i=0;i<nx;++i)for(int j=0;j<nx;++j){int si=rowMap[i],sj=rowMap[j];double value=inputCov->GetBinContent(si+1,sj+1),transpose=inputCov->GetBinContent(sj+1,si+1);Need(std::isfinite(value)&&std::abs(value-transpose)<=1.e-6*std::max({1.,std::abs(value),std::abs(transpose)}),"Nonfinite or asymmetric measured covariance");Need(i!=j||value>=0,"Negative measured covariance diagonal");measuredCov(i,j)=value;}
 // Existing pp reco guard removes5--10, keeping its full truth counterpart.
 for(int j=0;j<int(measuredJets.size())-1;++j)if(measuredJets[j]<Scalar(*source,"MinJetPtUnfoldingReco")-1.e-5)for(int k=0;k<nDr;++k){int i=j*nDr+k;Need(std::abs(modelM.GetBinContent(i+1))<1.e-9,"Populated response below declared reco guard");observed.SetBinContent(i+1,0);observed.SetBinError(i+1,0);for(int q=0;q<nx;++q){measuredCov(i,q)=0;measuredCov(q,i)=0;}}
 RooUnfoldResponse response(&modelM,&modelT,&modelA);
 TFile output(outputPath,"CREATE");Need(!output.IsZombie(),"Cannot create output");for(const char* key:{"ProjectionInput","ProjectionInputSHA256","ProjectionEvidence","PhysicalEventFold","ProjectionScope","PairMapIndependence","RawSourceEvents","nEvents","CovarianceProjectionPolicy","ParticleSignalCovariancePolicy"}){auto* marker=input->Get(key);Need(marker,std::string("Missing MC projection provenance: ")+key);marker->Write((std::string("Measured")+key).c_str());}SaveCard(*input,output,"MeasuredSourceJCard");SaveCard(*source,output,"ResponseSourceJCard");SaveCard(*source,output,"ResponseTruthSourceJCard");output.cd();SaveVector(measuredJets,"MeasuredJetPtEdges");SaveVector(truthJets,"TruthJetPtEdges");SaveVector(dr,"DeltaREdges");std::vector<double> mapValues;for(int x:rowMap)mapValues.push_back(x+1);SaveVector(mapValues,"SelectedSourceMeasuredBinsOneBased");
 TNamed("ResponseTrainingFold",responseFold).Write();TNamed("VerifiedInputReceipt",verifiedReceipt).Write();TNamed("VerifiedInputReceiptSHA256",verifiedReceiptSHA256).Write();TNamed("VerifiedResponseSHA256",Text(proof,"ResponseSHA256").c_str()).Write();TNamed("VerifiedMeasuredSHA256",Text(proof,"MeasuredSHA256").c_str()).Write();TNamed("EffectiveTrackDomain","Nominal track selection and MinPairTrackPt2 fixed; stored preselection minima may differ only below the requested pair threshold").Write();TNamed("Mode",mode).Write();TNamed("CollisionSystem",oo?"OO":"pp").Write();TNamed("MeasuredSource",measuredPath).Write();TNamed("ResponseSource",responsePath).Write();TNamed("SelectionStatus","DIAGNOSTIC_ONLY; iteration settings and background transfer not frozen").Write();TNamed("FlowConvention","Normal bins only; source M/T/A flows required zero; OO40<=recoPt<200; full normal truth5<=truthPt<5020 retained").Write();TNamed("CovarianceScope","Fixed training response; stored same-jet measured count covariance propagated with RooUnfold3.0.5 Eunfold(kCovariance); unavailable truth-event/cross covariance and training statistics excluded").Write();TNamed("MeasuredCovarianceMode",covarianceMode).Write();TNamed("MeasuredCovarianceSourceObject",(covarianceKey+inputTag).c_str()).Write();TNamed("SplitValidationScope","Opposite-fold response is bound by the hashed verified receipt and validated projection/merge/inventory chain; same-fold GenGen S0 reference remains downstream").Write();TNamed("EstimatorScope","Inclusive unfolding only; background adjustment, signal subtraction and same-fold GenGen S0 comparison are downstream").Write();TNamed("FakeHandling","RooUnfold3.0.5 Bayes default handleFakes=false, matching the existing rectangular response convention; fake residual is saved separately").Write();
 TParameter<double>("CentralityLow",centralityLow).Write();TParameter<double>("CentralityHigh",centralityHigh).Write();TParameter<double>("TrackThreshold",threshold).Write();TParameter<double>("MinRecoJetPt",Scalar(*source,"MinJetPtUnfoldingReco")).Write();TParameter<double>("MinTruthJetPt",Scalar(*source,"MinJetPtUnfoldingTruth")).Write();TParameter<int>("EnergyPower",power).Write();TParameter<int>("FirstStudyAngularBin",4).Write();TParameter<int>("LastStudyAngularBin",27).Write();TParameter<int>("SourceCentralityIndex",sourceC).Write();TParameter<int>("MeasuredCentralityIndex",inputC).Write();TParameter<int>("TrackIndex",track).Write();
 TParameter<int>("MinimumIteration",minimumIteration).Write();TParameter<int>("MaximumIteration",maximumIterations).Write();TNamed("CovarianceUnits","Measured and unfolded TMatrix covariances are weighted counts; TH2 density covariances divide both physical angular bin widths").Write();modelM.Write();modelT.Write();modelA.Write();fakes.Write();misses.Write();observed.Write();measuredCov.Write("measuredCovarianceCounts");
 for(int iteration=minimumIteration;iteration<=maximumIterations;++iteration){
  RooUnfoldBayes unfold(&response,&observed,iteration);unfold.SetVerbose(0);unfold.SetMeasuredCov(measuredCov);auto* u=dynamic_cast<TH1D*>(unfold.Hunfold(RooUnfolding::kCovariance));Need(u&&u->GetNbinsX()==ny,"Unfolded vector is not truth space");TMatrixD covariance=unfold.Eunfold(RooUnfolding::kCovariance);Need(covariance.GetNrows()==ny&&covariance.GetNcols()==ny,"Unfolded covariance is not truth space");
  output.cd();auto* dir=output.mkdir(Form("N%d",iteration));TDirectory::TContext context(dir);u->Write("unfoldedCounts");covariance.Write("unfoldedCovarianceCounts");TH2D densityCov("unfoldedCovarianceDensity","",ny,truthFlat.data(),ny,truthFlat.data());for(int i=1;i<=ny;++i)for(int j=1;j<=ny;++j){double value=covariance(i-1,j-1)/(u->GetBinWidth(i)*u->GetBinWidth(j));Need(std::isfinite(value),"Nonfinite unfolded covariance");densityCov.SetBinContent(i,j,value);}densityCov.Write();
  for(double low:{40.,80.,120.,160.}){const double high=low+40;int tj=Interval(truthJets,low,high),offset=tj*nDr;TH1D density(Form("unfoldedDensity_J%.0f_%.0f",low,high),"",nDr,dr.data());TH2D blockCov(Form("unfoldedCovarianceDensity_J%.0f_%.0f",low,high),"",nDr,dr.data(),nDr,dr.data());for(int i=1;i<=nDr;++i){const double width=dr[i]-dr[i-1],value=u->GetBinContent(offset+i),variance=covariance(offset+i-1,offset+i-1);Need(std::isfinite(value)&&variance>=-1.e-9*std::max(1.,std::abs(variance)),"Nonfinite unfolded value or negative variance");density.SetBinContent(i,value/width);density.SetBinError(i,std::sqrt(std::max(0.,variance))/width);for(int j=1;j<=nDr;++j)blockCov.SetBinContent(i,j,covariance(offset+i-1,offset+j-1)/(width*(dr[j]-dr[j-1])));}
   density.Write();blockCov.Write();
  }
  std::cout<<"AN_FULLCHAIN_UNFOLD "<<(oo?"OO":"pp")<<" C="<<centralityLow<<'-'<<centralityHigh<<" power="<<power<<" track="<<threshold<<" N="<<iteration<<" dimensions="<<nx<<'x'<<ny<<std::endl;
 }
 output.Close();std::cout<<"AN_FULLCHAIN_UNFOLD_PASS "<<outputPath<<std::endl;
}
