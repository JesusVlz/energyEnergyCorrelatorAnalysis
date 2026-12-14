#include <TFile.h>
#include <TVectorT.h>
#include <TObjString.h>
#include <TH1D.h>
#include <TH2D.h>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <cmath>
#include "../../plotting/CoherentResponseReplica.h"
namespace PreliminaryAudit {
void Need(bool x,const std::string& msg){if(!x)throw std::runtime_error(msg);}
std::vector<double> Card(TFile& f,const char* key){auto* v=dynamic_cast<TVectorT<float>*>(f.Get((std::string("JCard/")+key).c_str()));Need(v&&v->GetLwb()==1,std::string("Missing card: ")+key);std::vector<double> out;for(int i=1;i<=v->GetNoElements();++i)out.push_back((*v)[i]);return out;}
void Compare(const TH1& a,const TH1& b){Need(a.GetNcells()==b.GetNcells(),"Export dimensions differ");for(int i=0;i<a.GetNcells();++i)for(auto values:{std::make_pair(a.GetBinContent(i),b.GetBinContent(i)),std::make_pair(a.GetBinError(i),b.GetBinError(i))})Need(std::abs(values.first-values.second)<=1e-6*std::max({1.,std::abs(values.first),std::abs(values.second)}),"Export changed contents/errors");}
}
void auditPreliminaryResponses(const char* output="/tmp/eec-preliminary-prep/response-audit.csv"){
 using namespace PreliminaryAudit;TH1::AddDirectory(false);std::ofstream out(output);
 out<<"system,fold,centrality,power,jet_low,jet_high,measured_weight,truth_weight,matched_weight,decision,export_check,toy_components\n";
 for(std::string system:{"OO","pp"})for(std::string fold:{"all","A","B"}){
  const std::string base="projected/"+system+"MC/";
  const std::string path=base+"exported_preliminary/"+fold+"/n1_processed.root";
  TFile file(path.c_str(),"READ");Need(!file.IsZombie(),"Cannot open "+path);
  const auto jets=Card(file,"JetPtBinEdgesEEC"),cent=Card(file,"CentralityBinEdges");
  Need(Card(file,"JetRadius")[0]==.4f && Card(file,"JetType")[0]==1 && Card(file,"JetAxis")[0]==1,"Native jet contract differs");
  Need(Card(file,"Run3JetID")[0]==1 && Card(file,"Run3JEC")[0]==1 && Card(file,"JetPtWeight")[0]==0 && Card(file,"JetUncertainty")[0]==0,"Response selections differ");
  Need(Card(file,"MinJetPtUnfoldingReco")[0]==(system=="OO"?40:10) && Card(file,"MinJetPtUnfoldingTruth")[0]==5,"Validated migration support differs");
  Need(cent==(system=="OO"?std::vector<double>{0,30,50,90}:std::vector<double>{-1,100}),"Centrality export differs");
  const std::string source=base+"partial/"+(system=="OO"?"OO_MC_split_truthGuard5":"ppRef_MC_inclusive_truthGuard5")+"/projections/"+fold+"/n1_processed.root";
  std::unique_ptr<TFile> original;if(system=="OO" || fold!="all"){original.reset(TFile::Open(source.c_str()));Need(original&&!original->IsZombie(),"Missing original projection");}
  for(int c=0;c+1<(int)cent.size();++c){
   const std::string tag="_C"+std::to_string(c)+"T3"; // saved native TrackPtBinEdgesEEC: 2 GeV is index 3
   auto* m=dynamic_cast<TH1D*>(file.Get(("jetPtUnfoldingMeasured/jetPtUnfoldingMeasured"+tag).c_str()));
   auto* t=dynamic_cast<TH1D*>(file.Get(("jetPtUnfoldingTruth/jetPtUnfoldingTruth"+tag).c_str()));
   auto* a=dynamic_cast<TH2D*>(file.Get(("jetPtUnfoldingResponse/jetPtUnfoldingResponse"+tag).c_str()));
   Need(m&&t&&a,"Missing response/marginals for "+path+tag);Need(m->GetNbinsX()%(jets.size()-1)==0,"Invalid flattening");
   if(original)for(const std::string family:{"jetPtUnfoldingMeasured","jetPtUnfoldingTruth","jetPtUnfoldingResponse"}){
    const auto oldtag="_C"+std::to_string(c+(system=="OO"?1:0))+"T3";
    auto* before=dynamic_cast<TH1*>(original->Get((family+"/"+family+oldtag).c_str()));auto* after=dynamic_cast<TH1*>(file.Get((family+"/"+family+tag).c_str()));Need(before&&after,"Missing export object");Compare(*before,*after);
   }
   if(system=="pp" && fold=="all"){
    TFile fa((base+"exported_preliminary/A/n1_processed.root").c_str()),fb((base+"exported_preliminary/B/n1_processed.root").c_str());
    for(const std::string family:{"jetPtUnfoldingMeasured","jetPtUnfoldingTruth","jetPtUnfoldingResponse"}){
      const std::string key=family+"/"+family+tag;
      auto* ha=dynamic_cast<TH1*>(fa.Get(key.c_str()));auto* hb=dynamic_cast<TH1*>(fb.Get(key.c_str()));auto* hall=dynamic_cast<TH1*>(file.Get(key.c_str()));Need(ha&&hb&&hall,"Missing pp fold sum object");
      std::unique_ptr<TH1> sum((TH1*)ha->Clone());sum->Add(hb);Compare(*sum,*hall);
    }
   }
   auto mc=*m,tc=*t;auto ac=*a;TRandom3 rng(123);std::string toy="COMPONENTS_COMPATIBLE";
   try{EECResponseStatistics::Randomize(mc,tc,ac,rng);}catch(const std::exception& e){toy=e.what();}
   const int n=m->GetNbinsX()/(jets.size()-1);
   for(double low:{40.,80.,120.}){
    auto found=std::find(jets.begin(),jets.end(),low);Need(found!=jets.end(),"Missing reporting bin");int j=found-jets.begin();double sm=0,st=0,sa=0;
    for(int b=j*n+1;b<=(j+1)*n;++b){sm+=m->GetBinContent(b);st+=t->GetBinContent(b);for(int reco=1;reco<=a->GetNbinsX();++reco)sa+=a->GetBinContent(reco,b);}
    Need(sm>0 && st>0 && sa>0,"Missing populated reporting support");
    out<<system<<','<<fold<<','<<c<<",1,"<<low<<','<<jets[j+1]<<','<<sm<<','<<st<<','<<sa<<",REUSE,"<<(original?"CONTENTS_AND_ERRORS_EQUAL":"A_PLUS_B_CONTENTS_AND_ERRORS_EQUAL")<<','<<toy<<'\n';
   }
  }
 }
}
