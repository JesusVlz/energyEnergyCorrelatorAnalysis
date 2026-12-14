#include "src/TrackPairEfficiencyCorrector.h"
#include <TFile.h>
#include <TH1D.h>
#include <TH1I.h>
#include <TNamed.h>
#include <TVectorT.h>
#include <filesystem>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
#include <utility>
void Require(bool yes,const char* message){if(!yes)throw std::runtime_error(message);}
template<class F>void Reject(F f){bool rejected=false;try{f();}catch(const std::exception&){rejected=true;}Require(rejected,"Invalid pair support accepted");}
void Fixture(const std::filesystem::path& path,int bad){
 TFile file(path.c_str(),"RECREATE");TNamed("Run3PairCorrectionVersion",bad>=7?"run3-an751-v1":"run3-an751-v6-32dr-lowpt").Write();file.mkdir("JCard")->cd();
 for(auto entry:{std::make_pair("DataType",std::vector<double>{10}),std::make_pair("CentralityBinEdges",std::vector<double>{0,100}),std::make_pair("TrackPairPtBinEdges",std::vector<double>{2,500}),std::make_pair("JetPtBinEdgesEEC",std::vector<double>{40,160})}){TVectorT<float> vector(1,entry.second.size());for(size_t i=0;i<entry.second.size();++i)vector[i+1]=entry.second[i];vector.Write(entry.first);}file.cd();
 double edges[]={0,.1,.4,.8},changed[]={0,.1,.4,.9};
 for(bool jet:{false,true}){TString name=jet?"trackPairEfficiencyCorrectionCloseToJet_C0T0A0J0":"trackPairEfficiencyCorrection_C0T0A0";TH1D ratio(name,"",3,edges);TH1I valid(name+"_valid","",3,bad==2?changed:edges);for(int i=1;i<=3;++i){ratio.SetBinContent(i,jet?.5:1./(i+2));valid.SetBinContent(i,jet?(i==1):(i<=2));}if(bad==3)valid.SetBinContent(1,2);if(bad==4)ratio.SetBinContent(1,std::numeric_limits<double>::quiet_NaN());if(bad==5)ratio.SetBinContent(1,0);if(bad==6)ratio.SetBinContent(1,-1);if(bad==8)for(int i=1;i<=3;++i)if(valid.GetBinContent(i)==0)ratio.SetBinContent(i,std::numeric_limits<double>::quiet_NaN());ratio.Write();if(bad!=1&&bad!=8)valid.Write();}
}
int main(int argc,char** argv){
 Require(argc==2,"Supply local scratch directory");std::filesystem::path directory(argv[1]);std::filesystem::create_directories(directory);
 for(int bad=0;bad<=8;++bad){auto path=directory/("support-"+std::to_string(bad)+".root");Fixture(path,bad);if(bad>=1&&bad<=6){Reject([&]{TrackPairEfficiencyCorrector rejected(path.c_str(),false,false);});continue;}
  TrackPairEfficiencyCorrector corrector(path.c_str(),false,false);Require(corrector.GetTrackPairEfficiencyCorrection(.05,20,3,4,60).first==2,"Supported differential correction changed");Require(corrector.GetLastLookupKind()==0,"Wrong differential lookup provenance");Require(corrector.GetTrackPairEfficiencyCorrection(.2,20,3,4,60).first==4,"Finite masked differential cell did not use supported inclusive fallback");Require(corrector.GetLastLookupKind()==1,"Missing inclusive fallback provenance");Reject([&]{corrector.GetTrackPairEfficiencyCorrection(.5,20,3,4,60);});Require(corrector.GetTrackPairEfficiencyCorrection(.1,0,2,4,40).first==4,"Lower support/internal angular boundaries differ");
  Reject([&]{corrector.GetTrackPairEfficiencyCorrection(-.01,20,3,4,60);});Reject([&]{corrector.GetTrackPairEfficiencyCorrection(.05,-1,3,4,60);});Reject([&]{corrector.GetTrackPairEfficiencyCorrection(.05,20,1,4,60);});Reject([&]{corrector.GetTrackPairEfficiencyCorrection(.05,20,3,4,39);});
  Reject([&]{corrector.GetTrackPairEfficiencyCorrection(.4,20,3,4,60);});Reject([&]{corrector.GetTrackPairEfficiencyCorrection(.8,20,3,4,60);});Reject([&]{corrector.GetTrackPairEfficiencyCorrection(.05,100,3,4,60);});Reject([&]{corrector.GetTrackPairEfficiencyCorrection(.05,20,3,500,60);});Reject([&]{corrector.GetTrackPairEfficiencyCorrection(.05,20,3,4,160);});

 }
 std::cout<<"PASS finite masked cells, supported inclusive fallback, both-unsupported rejection, missing/misaligned/nonbinary masks invalid supported ratios, boundaries and legacy v1 mask/NaN contracts\n";
}
