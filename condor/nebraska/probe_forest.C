// Schema for cardEECpp5v36TeV.input: ppRef DATA, AK4 PF/WTA, ZeroBias,
// Run-3 JetID and slim MiniAOD tracks. Read one entry; never stage the forest.
#include <TFile.h>
#include <TTree.h>
#include <TSystem.h>
#include <TKey.h>
#include <TDirectory.h>
#include <iostream>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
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
      const std::vector<std::pair<const char*,std::vector<const char*>>> schema = {
        {"hiEvtAnalyzer/HiTree", {"vz","evt","hiHFPlus_pf","hiHFMinus_pf"}},
        {"ak4PFJetAnalyzer/t", {"nref","jtpt","rawpt","jteta","jtphi","trackMax","WTAeta","WTAphi",
          "jtPfCHF","jtPfNHF","jtPfCEF","jtPfNEF","jtPfMUF","jtPfCHM","jtPfNHM","jtPfCEM","jtPfNEM","jtPfMUM"}},
        {"ppTracks/trackTree", {"nTrk","trkPt","trkPhi","trkEta","trkCharge","trkPtError","highPurity",
          "trkDzFirstVtx","trkDzErrFirstVtx","trkDxyFirstVtx","trkDxyErrFirstVtx"}},
        {"hltanalysis/HltTree", {"HLT_PPRefZeroBias_v6"}},
        {"skimanalysis/HltTree", {"pprimaryVertexFilter"}}
      };
      Long64_t entries=-1;
      for(const auto& spec:schema) {
        auto* tree=dynamic_cast<TTree*>(file->Get(spec.first));
        if(!tree || tree->GetEntries() < 1) throw std::runtime_error(std::string("MISSING_OR_EMPTY_TREE: ")+spec.first);
        if(entries<0) entries=tree->GetEntries();
        if(entries!=tree->GetEntries()) throw std::runtime_error("UNEQUAL_TREE_ENTRIES");
        if(std::string(spec.first)=="ak4PFJetAnalyzer/t") {
          EECJetSelection::Detail::ValidateNativeJetInputs(tree);
          EECJetGeometry::RequireRun3JetBranches(tree,false,false,1,false);
        }
        tree->SetCacheSize(0);
        tree->SetBranchStatus("*",0);
        for(const char* name:spec.second) {
          if(!tree->GetBranch(name)) throw std::runtime_error(std::string("MISSING_BRANCH: ")+spec.first+"/"+name);
          tree->SetBranchStatus(name,1);
        }
        if(tree->GetEntry(0)<=0) throw std::runtime_error(std::string("READ_FAILED: ")+spec.first);
        std::cout << "READ_ONE_ENTRY " << spec.first << " entries=" << entries << '\n';
      }
      std::cout << "FOREST_PROBE_OK " << url << '\n';
    }
    file->Close();
    gSystem->Exit(0);
  } catch(const std::exception& e) {
    std::cerr << e.what() << '\n';
    gSystem->Exit(output ? 74 : 73);
  }
}
