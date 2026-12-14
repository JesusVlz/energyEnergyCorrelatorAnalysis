#include "plotting/exportCentralityResponseIntervals.C"
#include "plotting/Run3IterationDiagnostics.h"
#include <TH2D.h>
#include <filesystem>
using Run3Iteration::Require;
int main(int argc,char** argv){Require(argc==2,"Supply a fresh local test directory");std::filesystem::path out(argv[1]);Require(!std::filesystem::exists(out),"Test directory exists");std::filesystem::create_directory(out);auto input=out/"source.root",output=out/"export.root";
 {TFile f(input.c_str(),"CREATE");f.mkdir("JCard")->cd();TVectorT<float> edges(1,6);double values[]={-1,0,30,50,90,100};for(int i=0;i<6;++i)edges[i+1]=values[i];edges.Write("CentralityBinEdges");f.cd();for(const char* name:{"jetPtUnfoldingCovariance","jetPtCovarianceAfterUnfolding"}){f.mkdir(name)->cd();for(int c=0;c<5;++c){double axis[]={0,.1,.5,1};TH2D h(Form("%s_C%dT3",name,c),"",3,axis,3,axis);for(int x=0;x<5;++x)for(int y=0;y<5;++y){h.SetBinContent(x,y,100*c+10*x+y);h.SetBinError(x,y,.1*(1+c+x+y));}h.Write();}f.cd();}}
 exportCentralityResponseIntervals(input.c_str(),output.c_str());
 {TFile source(input.c_str()),target(output.c_str());auto* edges=dynamic_cast<TVectorT<float>*>(target.Get("JCard/CentralityBinEdges"));Require(edges&&edges->GetNoElements()==4&&(*edges)[1]==0&&(*edges)[4]==90,"Export centrality metadata differs");for(const char* name:{"jetPtUnfoldingCovariance","jetPtCovarianceAfterUnfolding"})for(int c=0;c<3;++c){auto* a=dynamic_cast<TH2D*>(source.Get(Form("%s/%s_C%dT3",name,name,c+1)));auto* b=dynamic_cast<TH2D*>(target.Get(Form("%s/%s_C%dT3",name,name,c)));Require(a&&b,"Covariance lost during export");for(int x=0;x<a->GetNcells();++x)Require(a->GetBinContent(x)==b->GetBinContent(x)&&a->GetBinError(x)==b->GetBinError(x),"Covariance content/error changed");for(int i=1;i<=4;++i)Require(a->GetXaxis()->GetBinLowEdge(i)==b->GetXaxis()->GetBinLowEdge(i),"Covariance axis changed");}}
 bool rejected=false;try{exportCentralityResponseIntervals(input.c_str(),output.c_str());}catch(const std::exception&){rejected=true;}Require(rejected,"Existing ROOT output overwritten");std::cout<<"PASS measured/unfolded covariance export: physical centralities, axes, contents, errors, flows and overwrite rejection\n";
}
