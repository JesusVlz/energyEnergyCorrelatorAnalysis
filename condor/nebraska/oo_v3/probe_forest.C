// Run-3 OO/pp data schema selected from card.input. Read one full entry when
// present; accept empty OO inputs only after all five tree schemas validate.
// An entirely branchless HLT tree is allowed only for synchronized-zero OO.
// Export physical identity branches without staging a forest.
#include <TFile.h>
#include <TTree.h>
#include <TLeaf.h>
#include <TSystem.h>
#include <TKey.h>
#include <TDirectory.h>
#include <iostream>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include <sstream>
#include <map>
#include <algorithm>
#include "src/Run3JetSelectionInputs.h"
#include "src/Run3JetBranchValidation.h"

void read_objects(TDirectory* dir) {
  TIter next(dir->GetListOfKeys());
  while(auto* key = dynamic_cast<TKey*>(next())) {
    std::unique_ptr<TObject> obj(key->ReadObj());
    if(!obj) throw std::runtime_error("Unreadable ROOT output key");
    if(auto* sub=dynamic_cast<TDirectory*>(obj.get())) read_objects(sub);
  }
}
void probe_forest(bool output=false) {
  try {
    std::string url;
    if(output) url="histograms.partial.root";
    else { std::ifstream list("inputs.txt"); std::getline(list,url); }
    std::unique_ptr<TFile> file(TFile::Open(url.c_str(),"READ"));
    if(!file || file->IsZombie() || file->TestBit(TFile::kRecovered))
      throw std::runtime_error("OPEN_FAILED_OR_RECOVERED: " + url);
    if(output) {
      if(!file->GetListOfKeys() || !file->GetListOfKeys()->GetSize() || !file->Get("JCard"))
        throw std::runtime_error("OUTPUT_MISSING_CARD_OR_KEYS");
      read_objects(file.get());
      std::cout << "OUTPUT_STRUCTURALLY_READABLE (histogram occupancy not required)\n";
    } else {
      std::map<std::string,std::string> card;
      std::ifstream cardFile("card.input");
      std::string line;
      while(std::getline(cardFile,line)) {
        std::istringstream row(line.substr(0,line.find('#')));
        std::string key,value;
        if(row>>key>>value) card[key]=value;
      }
      const bool oxygen=card["DataType"]=="9";
      std::vector<std::pair<const char*,std::vector<const char*>>> schema = {
        {"hiEvtAnalyzer/HiTree", {"vz","run","lumi","evt","hiHFPlus_pf","hiHFMinus_pf"}},
        {"ak4PFJetAnalyzer/t", {"nref","jtpt","rawpt","jteta","jtphi","trackMax","WTAeta","WTAphi",
          "jtPfCHF","jtPfNHF","jtPfCEF","jtPfNEF","jtPfMUF","jtPfCHM","jtPfNHM","jtPfCEM","jtPfNEM","jtPfMUM"}},
        {"ppTracks/trackTree", {"nTrk","trkPt","trkPhi","trkEta","trkCharge","trkPtError","highPurity",
          "trkDzFirstVtx","trkDzErrFirstVtx","trkDxyFirstVtx","trkDxyErrFirstVtx"}},
        {"hltanalysis/HltTree", {"HLT_PPRefZeroBias_v6"}},
        {"skimanalysis/HltTree", {"pprimaryVertexFilter"}}
      };
      if(oxygen) {
        // HighForestReader uses constituent-subtracted R=0.4 jets and PbPbTracks for OO MiniAOD.
        schema[1].first="akCs4PFJetAnalyzer/t";
        schema[2].first="PbPbTracks/trackTree";
        schema[0].second.push_back("hiBin");
        schema[3].second={"HLT_MinimumBiasHF_OR_BptxAND_v1"};
        schema[4].second.insert(schema[4].second.end(), {"OOpfCoincFilterPF2Th4","pileupVertexFilter"});
      }
      Long64_t entries=-1;
      bool emptyHltBranchless=false;
      for(const auto& spec:schema) {
        auto* tree=dynamic_cast<TTree*>(file->Get(spec.first));
        if(!tree || tree->GetEntries() < 0 || (!oxygen && tree->GetEntries() < 1))
          throw std::runtime_error(std::string("MISSING_OR_EMPTY_TREE: ")+spec.first);
        if(entries<0) entries=tree->GetEntries();
        if(entries!=tree->GetEntries()) throw std::runtime_error("UNEQUAL_TREE_ENTRIES");
        if(std::string(spec.first)==schema[1].first) {
          EECJetSelection::Detail::ValidateNativeJetInputs(tree);
          EECJetGeometry::RequireRun3JetBranches(tree,false,false,1,false);
        }
        tree->SetCacheSize(0);
        tree->SetBranchStatus("*",0);
        for(const char* name:spec.second) {
          if(!tree->GetBranch(name)) {
            // HLT branches may be created dynamically on the first event. An
            // empty branch list proves this narrow zero-event schema variant;
            // a partial HLT schema must still contain the required trigger.
            if(oxygen && entries==0 && std::string(spec.first)=="hltanalysis/HltTree" &&
               std::string(name)=="HLT_MinimumBiasHF_OR_BptxAND_v1" &&
               tree->GetListOfBranches() && tree->GetListOfBranches()->GetEntriesFast()==0) {
              emptyHltBranchless=true;
              continue;
            }
            throw std::runtime_error(std::string("MISSING_BRANCH: ")+spec.first+"/"+name);
          }
          tree->SetBranchStatus(name,1);
        }
        if(entries>0) {
          if(tree->GetEntry(0)<=0) throw std::runtime_error(std::string("READ_FAILED: ")+spec.first);
          std::cout << "READ_ONE_ENTRY " << spec.first << " entries=" << entries << '\n';
        }
      }
      if(oxygen && entries==0) {
        // No successful empty-input marker is emitted until every schema passes.
        if(emptyHltBranchless)
          std::cout << "EMPTY_HLT_BRANCHLESS_SCHEMA_OK hltanalysis/HltTree entries=0 branches=0\n";
        for(const auto& spec:schema)
          std::cout << "EMPTY_TREE_SCHEMA_OK " << spec.first << " entries=0\n";
        std::cout << "EMPTY_FOREST_SCHEMA_VERIFIED\n";
      }
      auto* hi=dynamic_cast<TTree*>(file->Get("hiEvtAnalyzer/HiTree"));
      hi->SetBranchStatus("*",0);
      for(const char* name:{"run","lumi","evt"}) hi->SetBranchStatus(name,1);
      Long64_t count=entries;
      if(card.count("MaxEventsPerFile")) {
        const Long64_t cap=std::stoll(card["MaxEventsPerFile"]);
        if(cap<0) throw std::runtime_error("Negative signal event cap");
        if(cap>0) count=std::min(count,cap);
      }
      std::ofstream ids("signal_ids.tsv");
      ids << "# run\tlumi\tevent\n";
      for(Long64_t entry=0;entry<count;++entry) {
        if(hi->GetEntry(entry)<=0) throw std::runtime_error("Signal identity read failed");
        ids << hi->GetLeaf("run")->GetValueLong64() << '\t'
            << hi->GetLeaf("lumi")->GetValueLong64() << '\t'
            << static_cast<ULong64_t>(hi->GetLeaf("evt")->GetValueLong64()) << '\n';
      }
      ids.close();
      if(!ids) throw std::runtime_error("Signal identity export failed");
      std::cout << "SIGNAL_IDENTITIES_EXPORTED count=" << count << '\n';
      std::cout << "FOREST_PROBE_OK " << url << '\n';
    }
    file->Close();
    gSystem->Exit(0);
  } catch(const std::exception& e) {
    std::cerr << e.what() << '\n';
    gSystem->Exit(output ? 74 : 73);
  }
}
