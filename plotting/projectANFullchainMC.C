// Native OO MC projection for the AN 7E/7F preparation.
// Names, cumulative track cuts, width normalization and mixed-cone stabilization
// follow EECHistogramManager::LoadEnergyEnergyCorrelatorHistograms(),
// LoadJetPtUnfoldingCovariance(), FindHistogram() and StabilizeBackground().
// THnBase deliberately supports both original THnSparseF and promoted THnSparseD.
#include <TFile.h>
#include <THnBase.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TNamed.h>
#include <TObjString.h>
#include <TParameter.h>
#include <TVectorT.h>
#include <TSystem.h>
#include <TMatrixD.h>
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace ANMCProjection {
void Need(bool ok,const std::string& why){if(!ok)throw std::runtime_error(why);}
bool Near(double a,double b){return std::abs(a-b)<=1.e-6*std::max({1.,std::abs(a),std::abs(b)});}
std::vector<double> Card(TFile& f,const char* name){auto* v=dynamic_cast<TVectorT<float>*>(f.Get((std::string("JCard/")+name).c_str()));Need(v,std::string("Missing JCard/")+name);std::vector<double> out(v->GetNrows());for(int i=0;i<v->GetNrows();++i)out[i]=v->GetMatrixArray()[i];return out;}
double Scalar(TFile& f,const char* name){auto v=Card(f,name);Need(v.size()==1,std::string("Nonscalar JCard/")+name);return v[0];}
int Edge(const std::vector<double>& e,double value){for(size_t i=0;i<e.size();++i)if(Near(e[i],value))return i;throw std::runtime_error("Missing native edge "+std::to_string(value));}
void Reset(THnBase& h){for(int i=0;i<h.GetNdimensions();++i)h.GetAxis(i)->SetRange(0,0);}
void Finite(const TH1& h){for(int i=0;i<h.GetNcells();++i)Need(std::isfinite(h.GetBinContent(i))&&std::isfinite(h.GetBinError(i)),"Nonfinite projected cell");}
std::unique_ptr<TH1D> ProjectEEC(THnBase& h,int centrality,int track,int powerBin,int pairing,int jet,int subevent){
 Reset(h);h.GetAxis(2)->SetRange(track+1,h.GetAxis(2)->GetNbins()+1);h.GetAxis(3)->SetRange(centrality+1,centrality+1);h.GetAxis(4)->SetRange(pairing+1,pairing+1);h.GetAxis(6)->SetRange(powerBin,powerBin);
 if(jet>=0)h.GetAxis(1)->SetRange(jet+1,jet+1);
 if(subevent>=0){int first=subevent+1,last=first;if(pairing!=1&&(subevent==1||subevent==2)){first=2;last=3;}h.GetAxis(5)->SetRange(first,last);}
 std::unique_ptr<TH1D> out(h.Projection(0,"E"));out->SetDirectory(nullptr);out->Scale(1.,"width");Finite(*out);return out;
}
TDirectory* Dir(TDirectory& parent,const std::string& name){auto* d=parent.GetDirectory(name.c_str());if(!d)d=parent.mkdir(name.c_str());Need(d,"Cannot create output directory "+name);return d;}
void WriteHist(TDirectory& directory,TH1& h,const std::string& name){TDirectory::TContext context(&directory);h.SetName(name.c_str());h.Write(name.c_str());}
void CopyDirectory(TDirectory& in,TDirectory& out){TIter next(in.GetListOfKeys());while(auto* k=dynamic_cast<TKey*>(next())){std::unique_ptr<TObject> o(k->ReadObj());if(o->InheritsFrom(TDirectory::Class()))CopyDirectory(*static_cast<TDirectory*>(o.get()),*Dir(out,k->GetName()));else{TDirectory::TContext context(&out);o->Write(k->GetName());}}}
const char* Names[13]={"SignalConePair","SignalReflectedConePair","ReflectedConePair","SignalMixedConePair","MixedConePair","SignalSecondMixedConePair","MixedMixedConePair","SecondMixedConePair","SignalPerpendicularConePair","PerpendicularConePair","SignalSecondPerpendicularConePair","PerpendicularPerpendicularConePair","SecondPerpendicularConePair"};
}

void projectANFullchainMC(const char* inputPath,const char* outputPath,int power,const char* fold,const char* scope,const char* sourceSHA256="",const char* evidencePath=""){
 using namespace ANMCProjection;Need(power==1||power==2,"Power must be 1 or 2");Need(std::string(fold)=="A"||std::string(fold)=="B","Fold must be A or B");Need(gSystem->AccessPathName(outputPath),"Choose a fresh output ROOT file");TH1::AddDirectory(false);
 std::unique_ptr<TFile> source(TFile::Open(inputPath,"READ"));Need(source&&!source->IsZombie()&&!source->TestBit(TFile::kRecovered),"Unreadable/recovered MC input");
 Need(Near(Scalar(*source,"DataType"),10),"Requires OO MC");int correlation=std::lround(Scalar(*source,"McCorrelationType"));Need(correlation==0||correlation==3,"Requires RecoReco or GenGen");bool reco=correlation==0;
 for(const auto& item:std::vector<std::pair<const char*,double>>{{"DisableTrackPairEfficiencyCorrection",reco?0.:1.},{"BackgroundMethods",reco?7.:0.},{"MinJetPtUnfoldingReco",40},{"MinJetPtUnfoldingTruth",5},{"MinPairTrackPt",2},{"JetRadius",.4},{"JetAxis",1},{"JetType",1},{"Run3JEC",1},{"Run3JetID",1},{"JetUncertainty",0},{"TrackEfficiencyVariation",0},{"SubeventCut",2}})Need(Near(Scalar(*source,item.first),item.second),std::string("Unexpected nominal MC card ")+item.first);
 const auto jets=Card(*source,"JetPtBinEdgesEEC"),tracks=Card(*source,"TrackPtBinEdgesEEC"),centr=Card(*source,"CentralityBinEdges"),powers=Card(*source,"WeightExponent");int powerBin=Edge(powers,power)+1;
 Need(jets.size()==11&&Near(jets[0],5)&&Near(jets[3],40)&&Near(jets.back(),5020),"Unsupported native OO jet layout");
 auto* eec=dynamic_cast<THnBase*>(source->Get("energyEnergyCorrelator"));auto* jet=dynamic_cast<THnBase*>(source->Get("inclusiveJet"));auto* compactJet=dynamic_cast<TH2*>(source->Get("inclusiveJetPtCentrality"));auto* cov=dynamic_cast<THnBase*>(source->Get("jetPtUnfoldingCovariance"));auto* events=dynamic_cast<TH1*>(source->Get("nEvents"));
 Need(eec&&(jet||compactJet)&&cov&&events,"Missing nominal EEC, native or reduced jet exposure, covariance or nEvents");Need(eec->GetNdimensions()==7&&eec->GetAxis(0)->GetNbins()==32&&eec->GetAxis(1)->GetNbins()==10&&eec->GetAxis(4)->GetNbins()==13&&cov->GetNdimensions()==5&&cov->GetAxis(0)->GetNbins()==320&&cov->GetAxis(1)->GetNbins()==320,"Unexpected sparse layout");
 std::vector<int> centralities={Edge(centr,0),Edge(centr,30),Edge(centr,50)},thresholds={Edge(tracks,2),Edge(tracks,2.5),Edge(tracks,3)};Need(Near(centr[centralities.back()+1],90),"Missing OO 50--90% native bin");
 TFile output(outputPath,"CREATE");Need(!output.IsZombie(),"Cannot create projection");auto* sourceCard=source->GetDirectory("JCard");Need(sourceCard,"Missing source card directory");auto* outputCard=Dir(output,"JCard");CopyDirectory(*sourceCard,*outputCard);
 {TDirectory::TContext context(outputCard);TVectorT<float> p(1,1);p[1]=power;p.Write("WeightExponent",TObject::kOverwrite);TObjString(inputPath).Write("InputFile",TObject::kOverwrite);TObjString(sourceSHA256).Write("RawInputSha256",TObject::kOverwrite);}
 output.cd();events->Write("nEvents");TNamed("ProjectionInput",inputPath).Write();TNamed("ProjectionInputSHA256",sourceSHA256).Write();TNamed("ProjectionEvidence",evidencePath).Write();TNamed("PhysicalEventFold",fold).Write();TNamed("ProjectionScope",scope).Write();TNamed("ProcessingOrder","Native MC projection only; no unfolding, background adjustment/subtraction or final shape normalization").Write();TNamed("AngularUnits","density per Delta r; jetPtUnfoldingMeasured and covariance remain counts").Write();TNamed("BackgroundShapePolicy","Native EECHistogramManager stabilization: total pairings 2/4/6/7 use all-jet shape scaled to each jet-bin width integral FindBin(0.008)..FindBin(0.39); rawEnergyEnergyCorrelator preserves direct shapes").Write();TNamed("ParticleSignalCovariancePolicy","S0 truth has per-pair Sumw2 errors only; inclusive covariance has no subevent axis and must not be used as S0 covariance").Write();TNamed("CovarianceProjectionPolicy","Legacy native total-inclusive per-jet second moments sum already-cumulative threshold slices; preserved for reproducibility. jetPtUnfoldingCovarianceThresholdResolved selects exactly one stored cumulative-threshold slice, with no width scaling. Neither supplies background or full event covariance").Write();TNamed("CovarianceThresholdConflict","Analyzer accumulates pair yields cumulatively per threshold and fills each threshold slice. Native manager sums these slices; exact-threshold alternative is explicit and must be selected by downstream consumers").Write();TNamed("PairMapIndependence",std::string(fold)=="B"?"Independent pair-map holdout population":"Pair-map training population: reciprocal response validation is not independent pair-map validation").Write();TParameter<double>("RawSourceEvents",events->GetBinContent(1)).Write();
 TIter top(source->GetListOfKeys());while(auto* key=dynamic_cast<TKey*>(top())){std::string name=key->GetName();if(name.rfind("Run3",0)==0||name.rfind("Merge",0)==0||name.rfind("Source",0)==0){std::unique_ptr<TObject> obj(key->ReadObj());if(!obj->InheritsFrom(TH1::Class())&&!obj->InheritsFrom(THnBase::Class())){output.cd();obj->Write(name.c_str());}}}
 auto* main=Dir(output,"energyEnergyCorrelator");auto* raw=Dir(output,"rawEnergyEnergyCorrelator");auto* jetsOut=Dir(output,"inclusiveJet");auto* exposure=Dir(output,"exposures");auto* measured=Dir(output,"jetPtUnfoldingMeasured");auto* covariance=Dir(output,"jetPtUnfoldingCovariance");auto* exactCovariance=Dir(output,"jetPtUnfoldingCovarianceThresholdResolved");auto* truthCov=Dir(output,"particleSignalCovarianceDensity");
 std::vector<double> flat(321);for(int j=0;j<10;++j)for(int b=0;b<32;++b)flat[j*32+b]=j*.8+eec->GetAxis(0)->GetBinLowEdge(b+1);flat.back()=8.;long long histogramCount=0;
 for(int c:centralities){
  std::unique_ptr<TH1D> jetPt;if(jet){Reset(*jet);int ca=jet->GetNdimensions()==4?3:4;jet->GetAxis(ca)->SetRange(c+1,c+1);jetPt.reset(jet->Projection(0,"E"));}else{Need(compactJet->GetNbinsY()==int(centr.size())-1,"Reduced exposure centrality layout differs");jetPt.reset(compactJet->ProjectionX(Form("jetPt_C%d",c),c+1,c+1,"E"));}jetPt->SetDirectory(nullptr);jetPt->Scale(1.,"width");WriteHist(*jetsOut,*jetPt,Form("inclusiveJetPt_C%d",c));
  for(int j=0;j<10;++j){int low=jetPt->FindBin(jets[j]+.01),high=jetPt->FindBin(jets[j+1]-.01);TDirectory::TContext ctx(exposure);TParameter<double>(Form("jetCount_C%dJ%d",c,j),jetPt->Integral(low,high,"width")).Write();}
  for(int t:thresholds){
   TH1D flatMeasured(Form("jetPtUnfoldingMeasured_C%dT%d",c,t),"Inclusive EEC counts reconstructed directly from nominal signal-cone EEC",320,flat.data());flatMeasured.Sumw2();
   for(int pair=0;pair<(reco?13:1);++pair){auto* mainPair=Dir(*main,Names[pair]);auto* rawPair=Dir(*raw,Names[pair]);std::vector<int> subevents=reco?std::vector<int>{-1}:std::vector<int>{-1,0,1,2,3};
    for(int sub:subevents){auto inclusive=ProjectEEC(*eec,c,t,powerBin,pair,-1,sub);std::string stem=Form("energyEnergyCorrelator%s_C%dT%d",Names[pair],c,t);std::string subTag=sub<0?"":Form("S%d",sub);WriteHist(*mainPair,*inclusive,stem+subTag);WriteHist(*rawPair,*inclusive,stem+subTag);histogramCount+=2;
     for(int j=0;j<10;++j){auto h=ProjectEEC(*eec,c,t,powerBin,pair,j,sub);std::string name=stem+Form("J%d",j)+subTag;WriteHist(*rawPair,*h,name);++histogramCount;
      if(pair==0&&sub<0)for(int b=1;b<=32;++b){flatMeasured.SetBinContent(j*32+b,h->GetBinContent(b)*h->GetBinWidth(b));flatMeasured.SetBinError(j*32+b,h->GetBinError(b)*h->GetBinWidth(b));}
      if(!reco&&sub==0){TMatrixD diag(32,32);diag.Zero();for(int b=0;b<32;++b)diag(b,b)=std::pow(h->GetBinError(b+1),2);TDirectory::TContext ctx(truthCov);diag.Write(Form("particleSignalCovarianceDensity_C%dT%dJ%dS0",c,t,j));}
      if(reco&&sub<0&&(pair==2||pair==4||pair==6||pair==7)){int lo=h->FindBin(.008),hi=h->FindBin(.39);double target=h->Integral(lo,hi,"width");if(target>0){double total=inclusive->Integral(lo,hi,"width");Need(total>0,"Nonpositive inclusive stabilization area");h.reset(static_cast<TH1D*>(inclusive->Clone()));h->SetDirectory(nullptr);h->Scale(target/total);}}
      WriteHist(*mainPair,*h,name);++histogramCount;
     }
    }
   }
   WriteHist(*measured,flatMeasured,flatMeasured.GetName());
   Reset(*cov);cov->GetAxis(2)->SetRange(t+1,cov->GetAxis(2)->GetNbins()+1);cov->GetAxis(3)->SetRange(c+1,c+1);cov->GetAxis(4)->SetRange(powerBin,powerBin);std::unique_ptr<TH2D> matrix(cov->Projection(1,0,"E"));matrix->SetDirectory(nullptr);Finite(*matrix);WriteHist(*covariance,*matrix,Form("jetPtUnfoldingCovariance_C%dT%d",c,t));cov->GetAxis(2)->SetRange(t+1,t+1);std::unique_ptr<TH2D> exactMatrix(cov->Projection(1,0,"E"));exactMatrix->SetDirectory(nullptr);Finite(*exactMatrix);WriteHist(*exactCovariance,*exactMatrix,Form("jetPtUnfoldingCovarianceThresholdResolved_C%dT%d",c,t));
  }
 }
 Reset(*eec);if(jet)Reset(*jet);Reset(*cov);output.cd();TParameter<long long>("ProjectedEECHistograms",histogramCount).Write();TNamed("ProjectionStatus","COMPLETE_NATIVE_PROJECTION_PHYSICS_CORRECTIONS_PENDING").Write();output.Close();source->Close();
}
