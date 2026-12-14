#ifndef EEC_PAIR_TABLE_LINEAGE_H
#define EEC_PAIR_TABLE_LINEAGE_H
#include <TFile.h>
#include <TKey.h>
#include <TH1.h>
#include <TVectorT.h>
#include <TObjString.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <memory>
#include <regex>
#include <stdexcept>
#include <string>
#include <vector>
// Compare physical centrality intervals and every stored map/count/support bin.
// This establishes lossless reuse/export, never physics closure.
namespace EECPairLineage {
inline void Require(bool condition,const std::string& message){if(!condition)throw std::runtime_error(message);}
inline std::vector<double> Edges(TFile& file,const char* name){auto* v=dynamic_cast<TVectorT<float>*>(file.Get((std::string("JCard/")+name).c_str()));Require(v&&v->GetNoElements()>1,std::string("Missing pair axis: ")+name);std::vector<double> result;for(int i=v->GetLwb();i<=v->GetUpb();++i)result.push_back((*v)[i]);return result;}
inline bool Equal(double a,double b){return a==b || (std::isnan(a)&&std::isnan(b));}
inline int SourceCentrality(const std::vector<double>& installed,const std::vector<double>& source,int c){Require(c>=0&&c+1<(int)installed.size(),"Invalid installed centrality index");for(int old=0;old+1<(int)source.size();++old)if(installed[c]==source[old]&&installed[c+1]==source[old+1])return old;throw std::runtime_error("Physical centrality interval is not separately stored in original table");}
inline void CompareHistogram(const TH1& a,const TH1& b){
 Require(a.GetDimension()==1&&b.GetDimension()==1&&a.GetNbinsX()==b.GetNbinsX(),"Pair angular dimensions differ");
 for(int edge=1;edge<=a.GetNbinsX()+1;++edge)Require(a.GetXaxis()->GetBinLowEdge(edge)==b.GetXaxis()->GetBinLowEdge(edge),"Pair angular edges differ");
 for(int cell=0;cell<a.GetNcells();++cell){Require(Equal(a.GetBinContent(cell),b.GetBinContent(cell)),std::string("Pair map/count/support content changed: ")+a.GetName()+" cell "+std::to_string(cell)+" installed="+std::to_string(a.GetBinContent(cell))+" original="+std::to_string(b.GetBinContent(cell)));Require(Equal(a.GetBinError(cell),b.GetBinError(cell)),std::string("Pair map/count/support error changed: ")+a.GetName()+" cell "+std::to_string(cell));}
}
// Classify raw ratio-content differences only when both unchanged masks reject
// every changed cell. Counts, support, errors and axes must still agree exactly.
inline bool MaskedContentsOnly(const TH1& a,const TH1& b,const TH1* maskA,const TH1* maskB){
 if(!maskA||!maskB)return false;
 try{CompareHistogram(*maskA,*maskB);}catch(const std::exception&){return false;}
 if(a.GetDimension()!=1||b.GetDimension()!=1||maskA->GetDimension()!=1||a.GetNbinsX()!=b.GetNbinsX()||a.GetNbinsX()!=maskA->GetNbinsX())return false;
 for(int edge=1;edge<=a.GetNbinsX()+1;++edge)if(a.GetXaxis()->GetBinLowEdge(edge)!=b.GetXaxis()->GetBinLowEdge(edge)||a.GetXaxis()->GetBinLowEdge(edge)!=maskA->GetXaxis()->GetBinLowEdge(edge))return false;
 bool changed=false;
 for(int cell=0;cell<a.GetNcells();++cell){
  if(!Equal(a.GetBinError(cell),b.GetBinError(cell)))return false;
  if(!Equal(a.GetBinContent(cell),b.GetBinContent(cell))){changed=true;if(maskA->GetBinContent(cell)!=0||maskB->GetBinContent(cell)!=0)return false;}
 }
 return changed;
}
inline std::string Metadata(TFile& file,const char* name){auto* object=file.Get(name);Require(object,std::string("Missing pair metadata: ")+name);if(auto* text=dynamic_cast<TObjString*>(object))return text->GetString().Data();return object->GetTitle();}
inline int CompareTables(TFile& installed,TFile& original,std::ostream& csv){
 Require(!installed.IsZombie()&&!original.IsZombie(),"Cannot read pair table");
 for(const char* tag:{"Run3PairCorrectionVersion","Run3TrackSelectionVersion","Run3TrackSelection","Run3PairCollisionSystem","Run3SingleTrackPayloadSHA256"})Require(Metadata(installed,tag)==Metadata(original,tag),std::string("Pair metadata differs: ")+tag);
 for(const char* axis:{"TrackPairPtBinEdges","JetPtBinEdgesEEC"})Require(Edges(installed,axis)==Edges(original,axis),std::string("Pair physical axes differ: ")+axis);
 auto current=Edges(installed,"CentralityBinEdges"),source=Edges(original,"CentralityBinEdges");
 std::vector<int> mapping;for(int c=0;c+1<(int)current.size();++c)mapping.push_back(SourceCentrality(current,source,c));
 std::regex centrality("_C([0-9]+)");TIter next(installed.GetListOfKeys());int count=0,mismatches=0;std::string firstMismatch;csv<<"installed_object,original_object,physical_centrality_low,physical_centrality_high,bins,status\n";
 while(auto* key=dynamic_cast<TKey*>(next())){
  const std::string name=key->GetName();if(name.rfind("trackPairEfficiencyCorrection",0)!=0)continue;
  std::unique_ptr<TObject> object(key->ReadObj());auto* a=dynamic_cast<TH1*>(object.get());Require(a,"Unexpected pair map class");std::smatch match;Require(std::regex_search(name,match,centrality),"Pair map has no centrality index");int c=std::stoi(match[1]);Require(c<(int)mapping.size(),"Pair map exceeds installed centrality support");
  std::string old=name;old.replace(match.position(),match.length(),"_C"+std::to_string(mapping[c]));auto* b=dynamic_cast<TH1*>(original.Get(old.c_str()));Require(b,"Missing original map/count/support object: "+old);++count;
  std::string status="CONTENTS_ERRORS_AXES_EQUAL";try{CompareHistogram(*a,*b);}catch(const std::exception& error){status="MISMATCH";if(std::regex_match(name,std::regex("trackPairEfficiencyCorrection(CloseToJet)?_C[0-9]+T[0-9]+A[0-9]+(J[0-9]+)?")) && MaskedContentsOnly(*a,*b,dynamic_cast<TH1*>(installed.Get((name+"_valid").c_str())),dynamic_cast<TH1*>(original.Get((old+"_valid").c_str()))))status="MASKED_CONTENT_ONLY";++mismatches;if(firstMismatch.empty())firstMismatch=error.what();}
  csv<<name<<','<<old<<','<<current[c]<<','<<current[c+1]<<','<<a->GetNbinsX()<<','<<status<<'\n';
 }
 Require(count>0,"No pair map/count/support objects compared");Require(mismatches==0,std::to_string(mismatches)+" / "+std::to_string(count)+" pair objects differ; "+firstMismatch);return count;
}
}
#endif
