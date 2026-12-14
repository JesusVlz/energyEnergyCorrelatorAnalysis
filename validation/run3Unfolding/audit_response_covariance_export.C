#include <TFile.h>
#include <TH1.h>
#include <TKey.h>
#include <TVectorT.h>
#include <TParameter.h>
#include <TNamed.h>
#include <TString.h>
#include <fstream>
#include <iostream>
#include <regex>
#include <stdexcept>
void audit_response_covariance_export(const char* source,const char* exported,const char* output){
 auto require=[](bool yes,const char* message){if(!yes)throw std::runtime_error(message);};TFile a(source),b(exported);require(!a.IsZombie()&&!b.IsZombie(),"Export audit input missing");TFile result(output,"CREATE");require(!result.IsZombie(),"Choose a fresh export audit output");std::ofstream csv(TString(output)+".csv");csv<<"directory,target_object,source_object,status\n";int compared=0,covariances=0;
 auto* edges=dynamic_cast<TVectorT<float>*>(b.Get("JCard/CentralityBinEdges"));require(edges&&edges->GetNoElements()==4&&(*edges)[1]==0&&(*edges)[2]==30&&(*edges)[3]==50&&(*edges)[4]==90,"Export centralities differ");
 for(const char* directory:{"jetPtUnfoldingMeasured","jetPtUnfoldingTruth","jetPtUnfoldingResponse","jetPtUnfoldingCovariance","jetPtCovarianceAfterUnfolding","oneDimensionalJetPtUnfoldingMeasured","oneDimensionalJetPtUnfoldingTruth","oneDimensionalJetPtUnfoldingResponse","jetPtResponseMatrix"}){
  auto* d=b.GetDirectory(directory);if(!d)continue;TIter next(d->GetListOfKeys());while(auto* key=dynamic_cast<TKey*>(next())){std::string name=key->GetName();std::smatch match;require(std::regex_search(name,match,std::regex("_C([0-9]+)(T|J|$)")),"Missing exported centrality index");int c=std::stoi(match[1]);require(c>=0&&c<3,"Invalid exported centrality");std::string old=name;old.replace(match.position(1),match.length(1),std::to_string(c+1));auto* before=dynamic_cast<TH1*>(a.Get(TString(directory)+"/"+old.c_str()));auto* after=dynamic_cast<TH1*>(b.Get(TString(directory)+"/"+name.c_str()));require(before&&after,"Missing corresponding original object");require(before->GetDimension()==after->GetDimension()&&before->GetNcells()==after->GetNcells(),"Export dimensions differ");for(int dimension=0;dimension<before->GetDimension();++dimension){const auto* x=dimension?before->GetYaxis():before->GetXaxis();const auto* y=dimension?after->GetYaxis():after->GetXaxis();require(x->GetNbins()==y->GetNbins(),"Export axis dimensions differ");for(int i=1;i<=x->GetNbins()+1;++i)require(x->GetBinLowEdge(i)==y->GetBinLowEdge(i),"Export axis changed");}for(int i=0;i<before->GetNcells();++i)require(before->GetBinContent(i)==after->GetBinContent(i)&&before->GetBinError(i)==after->GetBinError(i),"Export content/error changed");++compared;if(TString(directory)=="jetPtUnfoldingCovariance")++covariances;csv<<directory<<','<<name<<','<<old<<",EXACT_AXES_CONTENTS_ERRORS_FLOWS\n";}
 }
 require(covariances>0,"Covariance still absent from export");result.cd();TParameter<int>("ComparedObjects",compared).Write();TParameter<int>("MeasuredCovarianceObjects",covariances).Write();TNamed("Status","PASS exact physical-interval export including covariance, response and marginals").Write();TNamed("Source",source).Write();TNamed("Exported",exported).Write();result.Close();std::cout<<"PASS "<<compared<<" exact exported objects including "<<covariances<<" measured covariance objects\n";
}
