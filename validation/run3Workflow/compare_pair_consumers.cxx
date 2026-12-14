#include "PairTableLineage.h"
#include "src/TrackPairEfficiencyCorrector.h"
#include <iostream>
int main(int argc,char** argv){
 try{
  EECPairLineage::Require(argc==4,"Usage: compare_pair_consumers INSTALLED ORIGINAL NEW_CSV");
  TrackPairEfficiencyCorrector installed(argv[1],false,false),original(argv[2],false,false);TFile file(argv[1]);auto cent=EECPairLineage::Edges(file,"CentralityBinEdges"),pt=EECPairLineage::Edges(file,"TrackPairPtBinEdges"),jet=EECPairLineage::Edges(file,"JetPtBinEdgesEEC");auto* angular=dynamic_cast<TH1*>(file.Get("trackPairEfficiencyCorrection_C0T0A0"));EECPairLineage::Require(angular,"Missing native angular axis");
  std::ofstream csv(argv[3]);EECPairLineage::Require(bool(csv),"Cannot write effective-lookup report");csv<<"centrality_low,centrality_high,jet_low,jet_high,differential,fallback,unsupported,status\n";long long cases=0;
  for(size_t c=0;c+1<cent.size();++c)for(size_t j=0;j+1<jet.size();++j){long long counts[3]={0,0,0};for(size_t high=0;high+1<pt.size();++high)for(size_t low=0;low<=high;++low)for(int b=1;b<=angular->GetNbinsX();++b){
   const double dr=angular->GetBinCenter(b),activity=(cent[c]+cent[c+1])/2,one=(pt[high]+pt[high+1])/2,two=(pt[low]+pt[low+1])/2,momentum=(jet[j]+jet[j+1])/2;
   bool ok[2]={true,true};std::pair<double,double> values[2];int kind[2]={0,0};int i=0;for(auto* corrector:{&installed,&original}){try{values[i]=corrector->GetTrackPairEfficiencyCorrection(dr,activity,one,two,momentum);kind[i]=corrector->GetLastLookupKind();}catch(const std::out_of_range&){ok[i]=false;}++i;}
   EECPairLineage::Require(ok[0]==ok[1],"Effective support differs");if(ok[0])EECPairLineage::Require(values[0]==values[1]&&kind[0]==kind[1],"Effective correction/fallback/error differs");++counts[ok[0]?kind[0]:2];++cases;
  }csv<<cent[c]<<','<<cent[c+1]<<','<<jet[j]<<','<<jet[j+1]<<','<<counts[0]<<','<<counts[1]<<','<<counts[2]<<",EFFECTIVE_LOOKUPS_EQUAL\n";}
  std::cout<<"PASS "<<cases<<" native lookup cells: supported correction/error, inclusive fallback and unsupported outcomes identical to verified original; no physics-closure certificate\n";
 }catch(const std::exception& error){std::cerr<<error.what()<<'\n';return 1;}
}
