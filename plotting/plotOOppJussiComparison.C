#include "EECCard.h"
#include "JDrawer.h"
R__LOAD_LIBRARY(plotting/DrawingClasses.so)

#include <TDirectory.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TKey.h>
#include <TLatex.h>
#include <TLine.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <TVectorT.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

// Project with the standard EECHistogramManager first. This macro only reads
// projected inputs, computes the established cone estimators, and draws them.
// A projected S1 includes both mixed subevent orderings: never add S2 again.
namespace OOppJussi {
constexpr double kLow=0.008, kHigh=0.39, kEpsilon=0.0001;
const char* kPairNames[]={"SignalConePair","SignalReflectedConePair","ReflectedConePair",
  "SignalMixedConePair","MixedConePair","SignalSecondMixedConePair","MixedMixedConePair",
  "SecondMixedConePair","SignalPerpendicularConePair","PerpendicularConePair",
  "SignalSecondPerpendicularConePair","PerpendicularPerpendicularConePair","SecondPerpendicularConePair"};
using Histograms=std::map<std::string,std::unique_ptr<TH1D>>;

void require(bool ok,const TString& message) {
  if(!ok) throw std::runtime_error(message.Data());
}
std::string csv(const TString& text) {
  std::string result="\"";
  for(char c:std::string(text.Data())) { if(c=='\"') result+='\"'; result+=c; }
  return result+'\"';
}
std::string quote(const TString& name) {
  TString path=name.BeginsWith("/")?name:TString("./")+name;
  std::string result="'";
  for(char c:std::string(path.Data())) result+=c=='\''?"'\\''":std::string(1,c);
  return result+"'";
}
double scalar(TFile& file,const char* key) {
  auto* vector=dynamic_cast<TVectorT<float>*>(file.Get(Form("JCard/%s",key)));
  require(vector && vector->GetNrows()==1,Form("Missing scalar JCard/%s in %s",key,file.GetName()));
  return (*vector)[vector->GetLwb()];
}
void checkHistogram(const TH1D& histogram) {
  for(int b=0;b<histogram.GetNcells();++b)
    require(std::isfinite(histogram.GetBinContent(b)) && std::isfinite(histogram.GetBinError(b)),
      Form("Nonfinite content/error in %s bin %d",histogram.GetName(),b));
}
void compatible(const TH1D& a,const TH1D& b) {
  require(a.GetNbinsX()==b.GetNbinsX(),"Histogram bin counts differ");
  for(int bin=1;bin<=a.GetNbinsX()+1;++bin)
    require(std::abs(a.GetXaxis()->GetBinLowEdge(bin)-b.GetXaxis()->GetBinLowEdge(bin))<1.e-12,
      Form("Histogram edges differ: %s and %s",a.GetName(),b.GetName()));
}
TH1D* clone(Histograms& destination,const TH1D& source,const std::string& key,double scale=1.) {
  require(destination.count(key)==0,Form("Duplicate histogram key %s",key.c_str()));
  auto histogram=std::unique_ptr<TH1D>(static_cast<TH1D*>(source.Clone(key.c_str())));
  histogram->SetDirectory(nullptr); histogram->GetXaxis()->SetRange(0,0); histogram->Scale(scale);
  checkHistogram(*histogram);
  auto* result=histogram.get(); destination.emplace(key,std::move(histogram)); return result;
}
std::pair<int,int> integralBins(const TH1D& histogram) {
  const int first=histogram.GetXaxis()->FindBin(kLow+kEpsilon);
  const int last=histogram.GetXaxis()->FindBin(kHigh-kEpsilon);
  require(first>=1 && last<=histogram.GetNbinsX() && first<=last,"Normalization interval outside regular bins");
  return {first,last};
}
double area(const TH1D& histogram) {
  const auto bins=integralBins(histogram);
  return histogram.Integral(bins.first,bins.second,"width");
}
struct Sample {
  TString id,label,path,system,mode;
  bool isOO=false,isMC=false,mixed=false,perpendicular=false,truth=false;
  int cent=-1,jet=-1,track=-1,backgroundMethods=0;
  double totalArea=0.,minimumTrackPt=0.,truthResidual=0.,jetLow=40.,jetHigh=80.,centLow=0.,centHigh=30.,weightExponent=1.;
  std::unique_ptr<TFile> file;
  std::unique_ptr<EECCard> card;
  Histograms raw,common,shapes;
  std::map<std::string,TString> sources;
  std::vector<TString> notes;
  TH1D* h(const std::string& key) const { return common.at(key).get(); }
  TString selection() const {
    return isOO?TString::Format("OO %.0f#minus%.0f%%",centLow,centHigh):TString("pp reference, inclusive");
  }
  TString levelLabel() const {
    if(!isMC) return "Reco data";
    if(mode=="GenGen") return "GenGen MC (generator level)";
    if(mode=="RecoReco") return "RecoReco MC (reconstructed level)";
    return mode+" MC";
  }
};
TString pathFor(const Sample& sample,int pair,int subevent=-1) {
  TString path=Form("energyEnergyCorrelator/%s/energyEnergyCorrelator%s_C%dT%dJ%d",
    kPairNames[pair],kPairNames[pair],sample.cent,sample.track,sample.jet);
  if(subevent>=0) path+=Form("S%d",subevent);
  return path;
}
TH1D* read(Sample& sample,const std::string& key,int pair,int subevent=-1) {
  const TString path=pathFor(sample,pair,subevent);
  auto* source=dynamic_cast<TH1D*>(sample.file->Get(path));
  require(source,Form("Missing projected histogram %s:%s",sample.path.Data(),path.Data()));
  checkHistogram(*source);
  if(!sample.raw.empty()) compatible(*sample.raw.at("T"),*source);
  sample.sources[key]=path;
  return clone(sample.raw,*source,key);
}
std::unique_ptr<Sample> load(const TString& path,const TString& id,bool oo,bool mc,double jetLow,double jetHigh,double centLow,double centHigh) {
  auto sample=std::make_unique<Sample>();
  auto& s=*sample; s.path=path; s.id=id; s.isOO=oo; s.isMC=mc; s.jetLow=jetLow; s.jetHigh=jetHigh; s.centLow=centLow; s.centHigh=centHigh;
  s.file.reset(TFile::Open(path,"READ"));
  require(s.file && !s.file->IsZombie() && !s.file->TestBit(TFile::kRecovered),"Cannot open intact input: "+path);
  s.card=std::make_unique<EECCard>(s.file.get()); s.system=s.card->GetDataType();
  require(s.system.Contains(oo?"OO":"pp") && s.system.Contains("MC")==mc,
    Form("Unexpected sample type %s for %s",s.system.Data(),id.Data()));
  require(std::abs(s.card->GetJetRadius()-0.4)<1.e-6,"Expected R=0.4: "+path);
  require(std::abs(scalar(*s.file,"JetAxis")-1.)<1.e-6,"Expected WTA jet axis: "+path);
  require(s.card->GetNWeightExponents()==1 &&
    (s.card->GetWeightExponent()==1 || s.card->GetWeightExponent()==2),
    "Expected a single projected n=1 or n=2 exponent: "+path);
  s.weightExponent=s.card->GetWeightExponent();
  s.minimumTrackPt=scalar(*s.file,"MinTrackPtCut");
  require(s.minimumTrackPt<=2.+1.e-6,"Input track floor is above requested 2 GeV threshold: "+path);
  s.cent=oo?s.card->FindBinIndexCentrality(centLow,centHigh):0;
  // Integrated OO productions store [-1,100]. Use the physical 0-100 label
  // only when the event histogram proves the negative/special bins are empty.
  if(oo && s.cent<0 && centLow==0. && centHigh==100. && s.card->GetNCentralityBins()==1 &&
      s.card->GetLowBinBorderCentrality(0)==-1. && s.card->GetHighBinBorderCentrality(0)==100.) {
    auto* activity=dynamic_cast<TH1*>(s.file->Get("centrality"));
    require(activity,"Missing centrality counter for integrated OO input: "+path);
    const int first=activity->FindFixBin(0.);
    const int last=activity->FindFixBin(std::nextafter(100.,0.));
    require(activity->Integral(0,first-1)==0. && activity->Integral(last+1,activity->GetNbinsX()+1)==0.,
      "Integrated OO input contains events outside 0-100%: "+path);
    s.cent=0;
  }
  s.jet=s.card->FindBinIndexJetPtEEC(jetLow,jetHigh); s.track=s.card->GetBinIndexTrackPtEEC(2.);
  require(s.cent>=0 && s.cent<s.card->GetNCentralityBins() && s.jet>=0 &&
    s.jet<s.card->GetNJetPtBinsEEC() && s.track>=0 && s.track<s.card->GetNTrackPtBinsEEC() &&
    std::abs(s.card->GetLowBinBorderTrackPtEEC(s.track)-2.)<1.e-6,"Missing exact requested selection: "+path);
  if(mc) {
    const int mode=std::lround(scalar(*s.file,"McCorrelationType"));
    const char* names[]={"RecoReco","RecoGen","GenReco","GenGen"};
    require(mode>=0 && mode<4,"Unknown MC correlation type: "+path); s.mode=names[mode];
  } else s.mode="Reco data";
  s.label=(oo?TString("OO "):TString("pp "))+s.mode;
  s.backgroundMethods=s.card->GetBackgroundMethods();
  s.mixed=(s.backgroundMethods&4)!=0; s.perpendicular=(s.backgroundMethods&2)!=0;
  if(!mc) require(s.mixed && s.perpendicular,"Both background methods are required for data: "+path);
  read(s,"T",0);
  // Order is JC1, JC2, C1C1, C2C2, C1C2. These are full all-origin histograms.
  const int pairs[2][5]={{3,5,4,7,6},{8,10,9,12,11}};
  const char* terms[]={"JC1","JC2","C1C1","C2C2","C1C2"};
  for(int method=0;method<2;++method) {
    const std::string name=method==0?"mix":"perp";
    if(!(method==0?s.mixed:s.perpendicular)) {
      s.notes.push_back(method==0?"Mixed-cone estimate unavailable in this input":"Perpendicular-cone estimate unavailable in this input");
      continue;
    }
    for(int term=0;term<5;++term) read(s,name+"_"+terms[term],pairs[method][term]);
    auto* background=clone(s.raw,*s.raw.at(name+"_JC1"),"B"+name,0.5);
    for(int term=1;term<5;++term) background->Add(s.raw.at(name+"_"+terms[term]).get(),term==4?-1.:0.5);
    clone(s.raw,*s.raw.at("T"),"S"+name)->Add(background,-1.);
  }
  if(mc) {
    const bool pp=s.file->Get(pathFor(s,0,0)), ph=s.file->Get(pathFor(s,0,1)), hh=s.file->Get(pathFor(s,0,3));
    require(!(pp || ph || hh) || (pp && ph && hh),"Incomplete subevent truth set: "+path);
    s.truth=pp && ph && hh;
    if(s.truth) {
      read(s,"PP",0,0); read(s,"PH",0,1); read(s,"HH",0,3);
      clone(s.raw,*s.raw.at("PH"),"Btrue")->Add(s.raw.at("HH").get());
      for(int b=0;b<s.raw.at("T")->GetNcells();++b) {
        const double total=s.raw.at("T")->GetBinContent(b);
        const double sum=s.raw.at("PP")->GetBinContent(b)+s.raw.at("PH")->GetBinContent(b)+s.raw.at("HH")->GetBinContent(b);
        s.truthResidual=std::max(s.truthResidual,std::abs(total-sum)/std::max(1.,std::max(std::abs(total),std::abs(sum))));
      }
      require(s.truthResidual<=5.e-5,"MC truth decomposition does not sum to the total: "+path);
    } else s.notes.push_back("Subevent truth unavailable; no true-background or signal-closure claim");
  }
  s.totalArea=area(*s.raw.at("T"));
  require(std::isfinite(s.totalArea) && s.totalArea>0.,"Nonpositive total-area normalization: "+path);
  for(auto& item:s.raw) { checkHistogram(*item.second); clone(s.common,*item.second,item.first,1./s.totalArea); }
  for(const char* key:{"T","Smix","Sperp","PP"}) {
    if(s.raw.count(key)==0) continue;
    const double integral=area(*s.raw.at(key));
    if(!(std::isfinite(integral) && integral>0.)) {
      s.notes.push_back(Form("Unit-area shape unavailable for %s: nonpositive integral",key));
      continue;
    }
    auto* shape=clone(s.shapes,*s.raw.at(key),key,1./integral);
    require(std::abs(area(*shape)-1.)<1.e-10,"Unit-area normalization failed");
  }
  return sample;
}
struct Curve { TH1D* histogram; TString label; int color; int marker; int lineStyle=1; };
struct Ratio { TH1D* numerator; TH1D* denominator; TString name; int color; int marker; TString label=""; double rho=0.; int lineStyle=1; };
struct GraphResult { std::unique_ptr<TGraphErrors> graph; int masked=0,maskedVisible=0,validVisible=0; };
// First-order covariance propagation. This form remains valid at a=0 and
// avoids subtracting nearly equal variances for the rho=1 approximation.
double ratioUncertainty(double a,double b,double sa,double sb,double rho) {
  require(b>0. && rho>=0. && rho<=1.,"Invalid denominator or correlation");
  const double r=a/b;
  return std::hypot(sa-rho*r*sb,std::sqrt(std::max(0.,1.-rho*rho))*r*sb)/b;
}
GraphResult ratioGraph(const Ratio& ratio) {
  compatible(*ratio.numerator,*ratio.denominator);
  GraphResult result; result.graph=std::make_unique<TGraphErrors>(); result.graph->SetName(ratio.name);
  result.graph->SetLineColor(ratio.color); result.graph->SetMarkerColor(ratio.color);
  result.graph->SetMarkerStyle(ratio.marker); result.graph->SetMarkerSize(0.85);
  result.graph->SetLineWidth(2); result.graph->SetLineStyle(ratio.lineStyle);
  const auto bins=integralBins(*ratio.denominator);
  for(int b=1;b<=ratio.denominator->GetNbinsX();++b) {
    const double denominator=ratio.denominator->GetBinContent(b), numerator=ratio.numerator->GetBinContent(b);
    const bool visible=b>=bins.first && b<=bins.second;
    if(!(denominator>0.) || !std::isfinite(denominator) || !std::isfinite(numerator)) {
      ++result.masked; result.maskedVisible+=visible; continue;
    }
    const double value=numerator/denominator;
    const double error=ratioUncertainty(numerator,denominator,ratio.numerator->GetBinError(b),
      ratio.denominator->GetBinError(b),ratio.rho);
    require(std::isfinite(value) && std::isfinite(error),"Nonfinite derived ratio");
    const int point=result.graph->GetN(); result.graph->SetPoint(point,ratio.denominator->GetBinCenter(b),value);
    result.graph->SetPointError(point,0.5*ratio.denominator->GetBinWidth(b),error); result.validVisible+=visible;
  }
  return result;
}
struct Output {
  TString directory;
  double jetLow=40.,jetHigh=80.,weightExponent=1.,ratioRho=1.;
  std::unique_ptr<TFile> root;
  std::ofstream manifest,bins,ratios,notes,samples;
  std::vector<TString> pages;
};
void saveSample(Output& output,const Sample& sample) {
  auto* destination=output.root->mkdir(sample.id); require(destination,"Cannot create sample ROOT directory");
  destination->cd();
  TNamed("input_file",sample.path.Data()).Write(); TNamed("sample_type",sample.system.Data()).Write(); TNamed("mode",sample.mode.Data()).Write();
  const TString centrality=sample.isOO?TString::Format("OO centrality %.0f-%.0f%%",sample.centLow,sample.centHigh):TString("pp inclusive, stored C0");
  TNamed("selection",Form("%s; jet %.0f-%.0f GeV; track threshold 2 GeV; n=%.0f; R=0.4; WTA",centrality.Data(),sample.jetLow,sample.jetHigh,sample.weightExponent)).Write();
  TParameter<double>("weight_exponent",sample.weightExponent).Write();
  if(sample.isOO) {
    TParameter<double>("centrality_low",sample.centLow).Write();
    TParameter<double>("centrality_high",sample.centHigh).Write();
    TParameter<double>("source_centrality_low",sample.card->GetLowBinBorderCentrality(sample.cent)).Write();
    TParameter<double>("source_centrality_high",sample.card->GetHighBinBorderCentrality(sample.cent)).Write();
  }
  TParameter<double>("jet_pt_low",sample.jetLow).Write(); TParameter<double>("jet_pt_high",sample.jetHigh).Write();
  TNamed("common_scale","Every raw component divided by this sample's raw T width integral; backgrounds never independently normalized").Write();
  const auto selected=integralBins(*sample.raw.at("T"));
  TParameter<double>("raw_total_area",sample.totalArea).Write();
  TParameter<int>("normalization_first_bin",selected.first).Write(); TParameter<int>("normalization_last_bin",selected.second).Write();
  TParameter<double>("normalization_actual_low",sample.raw.at("T")->GetXaxis()->GetBinLowEdge(selected.first)).Write();
  TParameter<double>("normalization_actual_high",sample.raw.at("T")->GetXaxis()->GetBinUpEdge(selected.second)).Write();
  TParameter<int>("centrality_index",sample.cent).Write(); TParameter<int>("jet_index",sample.jet).Write(); TParameter<int>("track_index",sample.track).Write();
  TParameter<int>("background_methods",sample.backgroundMethods).Write(); TParameter<int>("has_truth",sample.truth).Write();
  TParameter<double>("truth_decomposition_max_relative_residual",sample.truthResidual).Write();
  for(const auto& item:sample.shapes)
    TParameter<double>(("unit_area_denominator_"+item.first).c_str(),area(*sample.raw.at(item.first))).Write();
  auto* card=destination->mkdir("JCard"); card->cd();
  TIter next(sample.file->GetDirectory("JCard")->GetListOfKeys());
  while(auto* key=dynamic_cast<TKey*>(next())) { std::unique_ptr<TObject> object(key->ReadObj()); object->Write(key->GetName()); }
  auto* sourcePaths=destination->mkdir("source_histogram_paths"); sourcePaths->cd();
  for(const auto& item:sample.sources) TNamed(item.first.c_str(),item.second.Data()).Write();
  const Histograms* maps[]={&sample.raw,&sample.common,&sample.shapes};
  const char* names[]={"raw","common_total_area","unit_signal_area"};
  for(int level=0;level<3;++level) {
    auto* dir=destination->mkdir(names[level]); dir->cd();
    for(const auto& item:*maps[level]) {
      item.second->Write(item.first.c_str());
      for(int b=0;b<item.second->GetNcells();++b)
        output.bins<<csv(sample.id)<<','<<names[level]<<','<<item.first<<','<<b<<','
          <<item.second->GetXaxis()->GetBinLowEdge(b)<<','<<item.second->GetXaxis()->GetBinUpEdge(b)<<','
          <<item.second->GetBinContent(b)<<','<<item.second->GetBinError(b)<<'\n';
    }
  }
  output.samples<<csv(sample.id)<<','<<csv(sample.path)<<','<<csv(sample.system)<<','<<csv(sample.mode)<<','
    <<sample.cent<<','<<sample.jet<<','<<sample.track<<','<<sample.backgroundMethods<<','<<sample.mixed<<','
    <<sample.perpendicular<<','<<sample.truth<<','<<sample.minimumTrackPt<<','<<sample.totalArea<<','
    <<selected.first<<','<<selected.second<<','<<sample.raw.at("T")->GetXaxis()->GetBinLowEdge(selected.first)<<','
    <<sample.raw.at("T")->GetXaxis()->GetBinUpEdge(selected.second)<<'\n';
  output.notes<<sample.id<<": "<<sample.path<<"\n";
  for(const auto& note:sample.notes) output.notes<<"  "<<note<<'\n';
  output.root->cd();
}
void draw(Output& output,const TString& name,const TString& heading,const TString& selection,
    const TString& caption,const std::vector<Curve>& curves,const std::vector<Ratio>& ratios,
    const TString& ylabel,const TString& ratioLabel) {
  require(!curves.empty() && !ratios.empty(),"Empty figure specification");
  for(const auto& curve:curves) compatible(*curves.front().histogram,*curve.histogram);
  auto* graphDirectory=output.root->GetDirectory("ratios")->mkdir(name);
  graphDirectory->cd();
  std::vector<GraphResult> graphs;
  int masked=0,valid=0;
  double ratioLow=0.9,ratioHigh=1.1;
  for(const auto& ratio:ratios) {
    graphs.push_back(ratioGraph(ratio)); auto& result=graphs.back(); result.graph->Write();
    TParameter<double>(ratio.name+"_rho",ratio.rho).Write();
    masked+=result.maskedVisible; valid+=result.validVisible;
    for(int point=0;point<result.graph->GetN();++point) {
      const double x=result.graph->GetPointX(point),y=result.graph->GetPointY(point);
      if(x<kLow || x>kHigh) continue;
      ratioLow=std::min(ratioLow,y-result.graph->GetErrorY(point));
      ratioHigh=std::max(ratioHigh,y+result.graph->GetErrorY(point));
    }
    for(int b=1;b<=ratio.denominator->GetNbinsX();++b) {
      const double a=ratio.numerator->GetBinContent(b),sa=ratio.numerator->GetBinError(b);
      const double d=ratio.denominator->GetBinContent(b),sd=ratio.denominator->GetBinError(b);
      output.ratios<<csv(name)<<','<<csv(ratio.name)<<','<<b<<','<<ratio.denominator->GetBinCenter(b)<<','
        <<a<<','<<sa<<','<<d<<','<<sd<<','<<ratio.rho<<',';
      if(d>0.) output.ratios<<a/d<<','<<ratioUncertainty(a,d,sa,sd,ratio.rho)<<",valid\n";
      else output.ratios<<",,masked_nonpositive_denominator\n";
    }
  }
  // Use the same split canvas, ticks, fonts, and ratio grid as Jussi's
  // validateBackgroundSubtraction.C. The canvas owns the split pads.
  JDrawer& drawer=*new JDrawer(); drawer.SetDefaultAppearanceSplitCanvas();
  drawer.SetCanvasSize(800,800); drawer.SetSplitRatio(0.36);
  drawer.SetLeftMargin(0.16); drawer.SetRightMargin(0.04); drawer.SetTopMargin(0.045);
  drawer.SetBottomMargin(0.10); drawer.SetTitleOffsetY(1.7); drawer.SetTitleOffsetX(1.0);
  drawer.SetTickX(true); drawer.SetTickY(true);
  drawer.SetLogX(true); drawer.SetGridX(false); drawer.SetGridY(false); drawer.CreateSplitCanvas();
  auto* canvas=drawer.GetUpperPad()->GetCanvas(); canvas->SetName(name);
  double low=0.,high=0.,smallest=std::numeric_limits<double>::max(); bool negative=false,topLegend=false;
  const auto shown=integralBins(*curves.front().histogram);
  for(const auto& curve:curves) {
    auto* h=curve.histogram; h->SetStats(false); h->SetLineColor(curve.color); h->SetMarkerColor(curve.color);
    h->SetMarkerStyle(curve.marker); h->SetMarkerSize(0.85); h->SetLineWidth(2); h->SetLineStyle(curve.lineStyle);
    for(int b=shown.first;b<=shown.second;++b) {
      const double y=h->GetBinContent(b),error=h->GetBinError(b);
      negative=negative || y<0.; if(y>0.) smallest=std::min(smallest,y);
      // Sparse errors can reach zero throughout the legend area on a log
      // axis. Reserve a header band instead of covering them in either panel.
      const double xNdc=0.16+0.80*std::log(h->GetBinCenter(b)/kLow)/std::log(kHigh/kLow);
      const double legendLeft=ylabel.Contains("Background")?0.60:(curves.size()>3?0.28:0.32);
      if(y>0. && y-error<=0. && xNdc>=legendLeft && xNdc<=0.96)
        topLegend=true;
      low=std::min(low,y-error); high=std::max(high,y+error);
    }
  }
  const bool logY=!negative && smallest<std::numeric_limits<double>::max() && high>0.;
  auto frame=std::unique_ptr<TH1D>(static_cast<TH1D*>(curves.front().histogram->Clone("upper_frame")));
  frame->SetDirectory(nullptr); frame->Reset("ICES"); frame->GetXaxis()->SetRangeUser(kLow,kHigh);
  if(logY) frame->GetYaxis()->SetRangeUser(smallest/(ylabel.Contains("Background")?40.:4.),high*2.5);
  else { const double span=high>low?high-low:1.; frame->GetYaxis()->SetRangeUser(low-0.10*span,high+0.8*span); }
  if(topLegend) drawer.GetUpperPad()->SetTopMargin(0.38);
  drawer.SetLogY(logY); drawer.DrawHistogramToUpperPad(frame.get(),"#Deltar",ylabel," ","AXIS");
  drawer.GetUpperPad()->GetListOfPrimitives()->Remove(frame.get()); frame->DrawCopy("AXIS");
  for(const auto& curve:curves) curve.histogram->DrawCopy("E1 SAME");
  if(negative) { TLine zero(kLow,0.,kHigh,0.); zero.SetLineStyle(3); zero.DrawClone(); }
  const bool many=curves.size()>3;
  const bool backgroundPanel=ylabel.Contains("Background");
  TLegend legend(backgroundPanel?0.60:(many?0.28:0.32),topLegend?0.64:0.045,0.96,topLegend?0.98:(backgroundPanel?0.40:(many?0.49:0.44)));
  legend.SetBorderSize(0); legend.SetFillStyle(0); legend.SetTextFont(62);
  legend.SetTextSize(backgroundPanel?(many?0.026:0.030):(many?0.032:0.037)); legend.SetMargin(0.10);
  legend.AddEntry((TObject*)nullptr,heading,"");
  legend.AddEntry((TObject*)nullptr,selection,"");
  legend.AddEntry((TObject*)nullptr,Form("%.0f < jet p_{T} < %.0f GeV",output.jetLow,output.jetHigh),"");
  legend.AddEntry((TObject*)nullptr,Form("track p_{T} > 2 GeV, n = %.0f",output.weightExponent),"");
  legend.AddEntry((TObject*)nullptr,Form("Ratio errors: #rho = %.2g (assumed)",output.ratioRho),"");
  for(const auto& curve:curves) legend.AddEntry(curve.histogram,curve.label,"lp");
  legend.DrawClone();
  auto lower=std::unique_ptr<TH1D>(static_cast<TH1D*>(frame->Clone("lower_frame")));
  lower->SetDirectory(nullptr); const double padding=0.06*(ratioHigh-ratioLow);
  const bool ratioLegend=std::any_of(ratios.begin(),ratios.end(),[](const Ratio& ratio) { return !ratio.label.IsNull(); });
  lower->GetYaxis()->SetRangeUser(ratioLow-padding,ratioHigh+(ratioLegend?0.32*(ratioHigh-ratioLow):padding));
  drawer.SetLogY(false); drawer.SetGridX(false); drawer.SetGridY(true);
  drawer.DrawHistogramToLowerPad(lower.get(),"#Deltar",ratioLabel," ","AXIS");
  drawer.GetLowerPad()->GetListOfPrimitives()->Remove(lower.get()); lower->DrawCopy("AXIS");
  // Draw reference lines explicitly: ROOT's AXIG-only copy suppresses axis
  // labels in the exported PDF, whereas AXIS retains Jussi's axis typography.
  const double gridBottom=lower->GetMinimum(),gridTop=lower->GetMaximum();
  const double roughStep=(gridTop-gridBottom)/5.;
  const double decade=std::pow(10.,std::floor(std::log10(roughStep)));
  const double mantissa=roughStep/decade;
  const double step=decade*(mantissa<=1.?1.:(mantissa<=2.?2.:(mantissa<=5.?5.:10.)));
  for(double tick=std::ceil(gridBottom/step)*step;tick<gridTop;tick+=step) {
    TLine grid(kLow,tick,kHigh,tick); grid.SetLineStyle(3); grid.SetLineColor(kGray+1); grid.DrawClone();
  }
  TLine unity(kLow,1.,kHigh,1.); unity.SetLineStyle(1); unity.SetLineColor(kGray+1); unity.DrawClone();
  for(auto& graph:graphs) graph.graph->DrawClone("P E1 SAME");
  if(ratioLegend) {
    TLegend labels(0.20,0.77,0.94,0.98);
    labels.SetNColumns(2); labels.SetBorderSize(0); labels.SetFillStyle(0);
    labels.SetTextFont(42); labels.SetTextSize(0.043); labels.SetMargin(0.12);
    for(size_t i=0;i<ratios.size();++i)
      if(!ratios[i].label.IsNull()) labels.AddEntry(graphs[i].graph.get(),ratios[i].label,"l");
    labels.DrawClone();
  }
  if(masked || !valid) {
    TLatex label; label.SetNDC(); label.SetTextSize(0.045);
    label.DrawLatex(0.20,0.72,valid?Form("%d undefined ratio points omitted",masked):"No positive denominator bins");
  }
  drawer.GetUpperPad()->RedrawAxis(); drawer.GetLowerPad()->RedrawAxis();
  canvas->Modified(); canvas->Update();
  output.root->GetDirectory("canvases")->cd(); canvas->Write(name);
  const TString base=output.directory+"/"+name; canvas->SaveAs(base+".pdf"); canvas->SaveAs(base+".png");
  require(!gSystem->AccessPathName(base+".pdf",kReadPermission),"Missing PDF: "+base);
  output.manifest<<csv(name)<<','<<csv(heading)<<','<<csv(selection)<<','<<csv(caption)<<','<<logY<<','<<masked<<','<<valid
    <<",0,1,"<<csv(base+".pdf")<<'\n';
  output.pages.push_back(base+".pdf"); delete canvas; output.root->cd();
}
void closurePanels(Output& out,Sample& mc,double rho) {
  if(!mc.truth) return;
  std::vector<Curve> backgrounds={{mc.h("Btrue"),"True background",kBlack,kFullCircle}};
  std::vector<Curve> signals={{mc.h("PP"),"True signal",kBlack,kFullCircle}};
  std::vector<Ratio> backgroundRatios,signalRatios;
  for(int m=0;m<2;++m) {
    if(!(m==0?mc.mixed:mc.perpendicular)) continue;
    const std::string suffix=m==0?"mix":"perp";
    const int color=m==0?kRed:kBlue, marker=m==0?kOpenSquare:kOpenCross;
    backgrounds.push_back({mc.h("B"+suffix),m==0?"Mixed cone":"Perpendicular cone",color,marker});
    signals.push_back({mc.h("S"+suffix),m==0?"Mixed cone subtracted":"Perpendicular subtracted",color,marker});
    backgroundRatios.push_back({mc.h("B"+suffix),mc.h("Btrue"),("B"+suffix+"_over_Btrue").c_str(),color,marker,"",rho});
    signalRatios.push_back({mc.h("S"+suffix),mc.h("PP"),("S"+suffix+"_over_PP").c_str(),color,marker,"",rho});
  }
  if(backgroundRatios.empty()) return;
  const TString heading=mc.isOO?"Pythia+Hijing OO 5.36 TeV":"Pythia pp 5.36 TeV";
  const TString centrality=Form("%s; Cent: %.0f#minus%.0f%%",mc.mode.Data(),mc.centLow,mc.centHigh);
  const TString uncertaintyCaption=rho==0.?
    "One common total-area normalization; diagonal-error approximation; shared-event covariance unavailable":
    Form("One common total-area normalization; correlated ratio approximation with assumed rho=%.2g",rho);
  draw(out,mc.id+"_background_closure",heading,centrality,
    uncertaintyCaption,backgrounds,backgroundRatios,
    "EEC Background","#frac{Estimated}{True}");
  draw(out,mc.id+"_signal_closure",heading,centrality,
    uncertaintyCaption,signals,signalRatios,
    "EEC Signal","#frac{Extracted}{True}");
}

} // namespace OOppJussi

// Run from the repository root in the configured ROOT environment:
// root -l -b -q 'plotting/plotOOppJussiComparison.C("OO_MC.root","figures/output")'
// MC-only closure study; the input must contain truth and both cone methods.
void plotOOppJussiComparison(TString ooMCName,TString outputDirectory="figures/OO_MC_background",
    double jetLow=40.,double jetHigh=80.,double sameSampleRho=1.,
    double centLow=0.,double centHigh=30.) {
  using namespace OOppJussi;
  try {
    gROOT->SetBatch(true); gStyle->SetOptStat(0); gStyle->SetPadGridX(0); gStyle->SetPadGridY(0);
    gStyle->SetGridStyle(3); gStyle->SetGridColor(kGray+1); gStyle->SetEndErrorSize(2); gStyle->SetErrorX(0.5);
    require(jetLow<jetHigh && centLow>=0. && centLow<centHigh && centHigh<=100. &&
      sameSampleRho>=0. && sameSampleRho<=1.,"Invalid jet/centrality bounds or correlation");
    TH1::AddDirectory(false);
    auto oomc=load(ooMCName,"OO_MC",true,true,jetLow,jetHigh,centLow,centHigh);
    require(oomc->truth && oomc->mixed && oomc->perpendicular,
      "MC closure requires subevent truth and both cone methods");
    require(gSystem->mkdir(outputDirectory,true)==0 || !gSystem->AccessPathName(outputDirectory),"Cannot create output directory");
    Output out; out.directory=outputDirectory; out.jetLow=jetLow; out.jetHigh=jetHigh; out.weightExponent=oomc->weightExponent; out.ratioRho=sameSampleRho; out.root.reset(TFile::Open(outputDirectory+"/numerical_histograms.root","RECREATE"));
    require(out.root && !out.root->IsZombie(),"Cannot create numerical ROOT output");
    out.manifest.open((outputDirectory+"/run_manifest.csv").Data()); out.bins.open((outputDirectory+"/histogram_bins.csv").Data());
    out.ratios.open((outputDirectory+"/ratio_bins.csv").Data()); out.notes.open((outputDirectory+"/comparison_notes.txt").Data());
    out.samples.open((outputDirectory+"/sample_manifest.csv").Data());
    require(out.manifest && out.bins && out.ratios && out.notes && out.samples,"Cannot create comparison reports");
    out.bins<<std::setprecision(17); out.ratios<<std::setprecision(17); out.samples<<std::setprecision(17);
    out.manifest<<"figure,heading,selection,caption,upper_log_y,masked_visible_ratio_points,valid_visible_ratio_points,grid_x,grid_y,pdf\n";
    out.bins<<"sample,scale,histogram,bin,low_edge,high_edge,content,error\n";
    out.ratios<<"figure,ratio,bin,x,numerator,numerator_error,denominator,denominator_error,rho,value,error,status\n";
    out.samples<<"sample,input_file,sample_type,mode,centrality_index,jet_index,track_index,background_methods,has_mixed,has_perpendicular,has_truth,input_min_track_pt,raw_total_area,first_normalization_bin,last_normalization_bin,actual_normalization_low,actual_normalization_high\n";
    const TString formula="B=0.5*(JC1+JC2+C1C1+C2C2)-C1C2; S=T-B; MC Btrue=S1+S3; MC signal=S0; projected S1 already includes S2";
    const TString normalization="MC closure plots: one common raw-T width integral for all components. Requested interval [0.008,0.39], whole bins selected with FindBin(low+0.0001), FindBin(high-0.0001); actual edges stored per sample.";
    const TString errors=Form("Ratio variance=(sa^2+r^2*sb^2-2*r*rho*sa*sb)/b^2. MC closure ratios assume rho=%.6g. Correlation is assumed, not measured. Component errors retain independent linear-term propagation; normalization factors are treated as fixed. Signed numerators retained; denominator<=0 ratio bins omitted.",sameSampleRho);
    out.root->cd(); TNamed("formula",formula.Data()).Write(); TNamed("normalization",normalization.Data()).Write(); TNamed("uncertainties",errors.Data()).Write();
    TNamed("scope","OO MC signal and background closure against subevent truth within the same sample and selection.").Write();
    out.root->mkdir("ratios"); out.root->mkdir("canvases");
    TParameter<double>("oo_centrality_low",centLow).Write();
    TParameter<double>("oo_centrality_high",centHigh).Write();
    TParameter<double>("same_sample_ratio_rho",sameSampleRho).Write(); out.notes<<formula<<"\n\n"<<normalization<<"\n\n"<<errors<<"\n\n";
    out.notes<<"OO MC closure compares estimators and truth within the same MC sample and selection.\n\n";
    saveSample(out,*oomc);
    closurePanels(out,*oomc,sameSampleRho);
    std::string command="pdfunite"; for(const auto& page:out.pages) command+=" "+quote(page);
    command+=" "+quote(outputDirectory+"/all_comparisons.pdf");
    require(gSystem->Exec(command.c_str())==0,"Failed to assemble comparison PDF");
    out.root->Write(); out.root->Close();
    std::cout<<"OO_MC_CLOSURE_PASS figures="<<out.pages.size()<<" output="<<outputDirectory<<std::endl;
  } catch(const std::exception& error) {
    std::cerr<<"OO_MC_CLOSURE_FAILED "<<error.what()<<std::endl; gSystem->Exit(1);
  }
}
