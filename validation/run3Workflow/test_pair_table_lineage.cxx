#include "PairTableLineage.h"
#include <TH1D.h>
#include <limits>
#include <sstream>
#include <iostream>
template<class F>void Reject(F function){bool failed=false;try{function();}catch(const std::exception&){failed=true;}EECPairLineage::Require(failed,"Incompatible pair object was accepted");}
int main(){
 using namespace EECPairLineage;Require(SourceCentrality({0,30,50,90},{-1,0,30,50,90,100},1)==2,"Physical centrality mapping differs");Reject([]{SourceCentrality({0,30,50,90},{0,90},0);});
 double edges[]={0,.1,.4};TH1D a("a","",2,edges);a.SetBinContent(1,.8);a.SetBinError(1,.02);a.SetBinContent(2,std::numeric_limits<double>::quiet_NaN());auto b=a;CompareHistogram(a,b);b.SetBinError(1,.03);Reject([&]{CompareHistogram(a,b);});b=a;b.SetBinContent(1,.9);Reject([&]{CompareHistogram(a,b);});double changed[]={0,.1,.5};TH1D c("c","",2,changed);Reject([&]{CompareHistogram(a,c);});
 TH1D mask("mask","",2,edges);mask.SetBinContent(1,1);b=a;b.SetBinContent(2,.7);Require(MaskedContentsOnly(a,b,&mask,&mask),"Masked raw content was not classified");b.SetBinError(1,.03);Require(!MaskedContentsOnly(a,b,&mask,&mask),"Changed errors hidden by masked-content classification");b=a;b.SetBinContent(1,.9);Require(!MaskedContentsOnly(a,b,&mask,&mask),"Supported raw difference hidden by masked-content classification");
 std::cout<<"PASS pair export interval mapping, integrated-only rejection, errors, contents, angular support and NaN preservation\n";
}
