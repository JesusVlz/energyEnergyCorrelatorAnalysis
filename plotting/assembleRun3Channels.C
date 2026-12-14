#include <TFile.h>
#include <TKey.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <fstream>
#include <memory>
#include <regex>
#include <set>
#include <vector>
#include <stdexcept>
#include <cmath>
// Lossless assembly of separately processed channels with their own iterations.
// The original per-channel files remain the authoritative JCard/provenance records.
void assembleRun3Channels(TString listFile,TString output){
 if(!gSystem->AccessPathName(output))throw std::runtime_error("Assembly output already exists");
 std::ifstream list(listFile.Data());if(!list)throw std::runtime_error("Missing saved-channel list");
 std::vector<std::unique_ptr<TFile>> inputs;std::vector<std::string> paths;std::string path;
 while(std::getline(list,path)){if(path.empty()||path[0]=='#')continue;inputs.emplace_back(TFile::Open(path.c_str()));if(!inputs.back()||inputs.back()->IsZombie())throw std::runtime_error("Missing saved channel");paths.push_back(path);}
 if(inputs.empty())throw std::runtime_error("Empty saved-channel list");
 for(const char* key:{"NormalizationLow","NormalizationHigh"}){auto* base=dynamic_cast<TParameter<double>*>(inputs[0]->Get(key));if(!base)throw std::runtime_error("Missing normalization window");for(const auto& file:inputs){auto* value=dynamic_cast<TParameter<double>*>(file->Get(key));if(!value||std::abs(value->GetVal()-base->GetVal())>1e-12)throw std::runtime_error("Channel normalization windows differ");}}
 for(const char* key:{"EECHistogramFamily","BackgroundSystematic"}){auto* base=dynamic_cast<TParameter<int>*>(inputs[0]->Get(key));for(const auto& file:inputs){auto* value=dynamic_cast<TParameter<int>*>(file->Get(key));if(bool(base)!=bool(value)||(base&&value&&base->GetVal()!=value->GetVal()))throw std::runtime_error("Channel source variations differ");}}
 const std::regex observable("eec_C[0-9]+_J[0-9]+_[0-9]+_T2_n[12](_cov|_background|_unfolded)?");std::set<std::string> seen;
 // Validate the complete key set before creating an artifact.
 for(const auto& file:inputs){TIter next(file->GetListOfKeys());while(auto* key=dynamic_cast<TKey*>(next())){std::string name=key->GetName();if(std::regex_match(name,observable)&&!seen.insert(name).second)throw std::runtime_error("Duplicate saved channel/object: "+name);}}
 if(seen.empty())throw std::runtime_error("No saved final channels");
 TFile result(output,"CREATE");for(const char* key:{"NormalizationLow","NormalizationHigh"})inputs[0]->Get(key)->Write(key);
 TNamed("AssemblyPrescription","Exact saved channel objects; no averaging, rebinning or renormalization; original files retain channel-specific JCards, iteration and response provenance").Write();
 for(size_t index=0;index<inputs.size();++index){result.cd();TNamed(Form("ChannelInput_%zu",index),paths[index].c_str()).Write();TIter next(inputs[index]->GetListOfKeys());while(auto* key=dynamic_cast<TKey*>(next())){if(!std::regex_match(key->GetName(),observable))continue;std::unique_ptr<TObject> object(key->ReadObj());result.cd();object->Write(key->GetName());}}
 result.Close();
}
