// Single-process ROOT preflight for a group of Nebraska OO or ppRef HiForest URLs.
// Retries transient XRootD TFile::Open blips (up to 3 attempts), validates the
// 5-tree HiForest schema + Run-3 jet branches, handles OO synchronized-empty
// CRAB lumisection files cleanly, and writes active_inputs.txt + preflight.json.
#include <TFile.h>
#include <TTree.h>
#include <TSystem.h>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <algorithm>
#include "src/Run3JetSelectionInputs.h"
#include "src/Run3JetBranchValidation.h"

namespace EECGroupPreflight {

std::string json_quote(const std::string& s) {
  std::ostringstream out;
  out << '"';
  for (unsigned char c : s) {
    if (c == '"' || c == '\\') out << '\\' << c;
    else if (c < 32) out << ' ';
    else out << c;
  }
  out << '"';
  return out.str();
}

std::unique_ptr<TFile> open_with_retry(const std::string& url) {
  const int delays_ms[3] = {0, 5000, 15000};
  for (int attempt = 0; attempt < 3; ++attempt) {
    if (delays_ms[attempt] > 0) {
      std::cerr << "RETRY_OPEN attempt=" << (attempt + 1) << " url=" << url << '\n';
      gSystem->Sleep(delays_ms[attempt]);
    }
    std::unique_ptr<TFile> f(TFile::Open(url.c_str(), "READ"));
    if (f && !f->IsZombie() && !f->TestBit(TFile::kRecovered)) {
      return f;
    }
  }
  throw std::runtime_error("OPEN_FAILED_OR_RECOVERED: " + url);
}

} // namespace EECGroupPreflight

void preflight_group(const char* inputList = "group_inputs.txt",
                     const char* activeList = "active_inputs.txt",
                     const char* reportJson = "preflight.json") {
  using namespace EECGroupPreflight;
  try {
    std::map<std::string, std::string> card;
    {
      std::ifstream cardFile("card.input");
      if (!cardFile) throw std::runtime_error("Cannot open card.input");
      std::string line;
      while (std::getline(cardFile, line)) {
        std::istringstream row(line.substr(0, line.find('#')));
        std::string key, value;
        if (row >> key >> value) card[key] = value;
      }
    }
    const bool oxygen = (card["DataType"] == "9");
    if (!oxygen && card["DataType"] != "11") {
      throw std::runtime_error("Unsupported DataType in card.input: " + card["DataType"]);
    }
    Long64_t cap = 0;
    if (card.count("MaxEventsPerFile")) {
      cap = std::stoll(card["MaxEventsPerFile"]);
      if (cap < 0) throw std::runtime_error("Negative MaxEventsPerFile");
    }

    std::vector<std::pair<const char*, std::vector<const char*>>> schema = {
      {"hiEvtAnalyzer/HiTree", {"vz", "run", "lumi", "evt", "hiHFPlus_pf", "hiHFMinus_pf"}},
      {"ak4PFJetAnalyzer/t", {"nref", "jtpt", "rawpt", "jteta", "jtphi", "trackMax", "WTAeta", "WTAphi",
        "jtPfCHF", "jtPfNHF", "jtPfCEF", "jtPfNEF", "jtPfMUF", "jtPfCHM", "jtPfNHM", "jtPfCEM", "jtPfNEM", "jtPfMUM"}},
      {"ppTracks/trackTree", {"nTrk", "trkPt", "trkPhi", "trkEta", "trkCharge", "trkPtError", "highPurity",
        "trkDzFirstVtx", "trkDzErrFirstVtx", "trkDxyFirstVtx", "trkDxyErrFirstVtx"}},
      {"hltanalysis/HltTree", {"HLT_PPRefZeroBias_v6"}},
      {"skimanalysis/HltTree", {"pprimaryVertexFilter"}}
    };
    if (oxygen) {
      schema[1].first = "akCs4PFJetAnalyzer/t";
      schema[2].first = "PbPbTracks/trackTree";
      schema[0].second.push_back("hiBin");
      schema[3].second = {"HLT_MinimumBiasHF_OR_BptxAND_v1"};
      schema[4].second.insert(schema[4].second.end(), {"OOpfCoincFilterPF2Th4", "pileupVertexFilter"});
    }

    std::ifstream in(inputList);
    if (!in) throw std::runtime_error(std::string("Cannot open ") + inputList);
    std::vector<std::string> urls;
    for (std::string line; std::getline(in, line); ) {
      if (!line.empty()) urls.push_back(line);
    }
    if (urls.empty()) throw std::runtime_error("Empty group input list");

    std::ofstream activeOut(activeList);
    if (!activeOut) throw std::runtime_error(std::string("Cannot write ") + activeList);

    Long64_t checkedFiles = 0;
    Long64_t nonEmptyFiles = 0;
    Long64_t verifiedEmptyFiles = 0;
    Long64_t totalEntries = 0;

    for (const std::string& url : urls) {
      std::unique_ptr<TFile> file = open_with_retry(url);
      Long64_t entries = -1;
      for (const auto& spec : schema) {
        auto* tree = dynamic_cast<TTree*>(file->Get(spec.first));
        if (!tree || tree->GetEntries() < 0 || (!oxygen && tree->GetEntries() < 1)) {
          throw std::runtime_error(std::string("MISSING_OR_EMPTY_TREE: ") + spec.first + " in " + url);
        }
        if (entries < 0) entries = tree->GetEntries();
        if (entries != tree->GetEntries()) {
          throw std::runtime_error("UNEQUAL_TREE_ENTRIES in " + url);
        }
        if (std::string(spec.first) == schema[1].first) {
          EECJetSelection::Detail::ValidateNativeJetInputs(tree);
          EECJetGeometry::RequireRun3JetBranches(tree, false, false, 1, false);
        }
        tree->SetCacheSize(0);
        tree->SetBranchStatus("*", 0);
        for (const char* bname : spec.second) {
          if (!tree->GetBranch(bname)) {
            if (oxygen && entries == 0 &&
                std::string(spec.first) == "hltanalysis/HltTree" &&
                std::string(bname) == "HLT_MinimumBiasHF_OR_BptxAND_v1" &&
                tree->GetListOfBranches() &&
                tree->GetListOfBranches()->GetEntriesFast() == 0) {
              continue;
            }
            throw std::runtime_error(std::string("MISSING_BRANCH: ") + spec.first + "/" + bname + " in " + url);
          }
          tree->SetBranchStatus(bname, 1);
        }
        if (entries > 0) {
          if (tree->GetEntry(0) <= 0) {
            throw std::runtime_error(std::string("READ_ENTRY0_FAILED: ") + spec.first + " in " + url);
          }
        }
      }
      file->Close();
      ++checkedFiles;
      if (entries == 0) {
        ++verifiedEmptyFiles;
        std::cout << "EMPTY_FOREST_SCHEMA_VERIFIED " << url << '\n';
      } else {
        ++nonEmptyFiles;
        const Long64_t effective = (cap > 0) ? std::min(entries, cap) : entries;
        totalEntries += effective;
        activeOut << url << '\n';
        std::cout << "POSITIVE_FOREST_OK entries=" << effective << " url=" << url << '\n';
      }
    }
    activeOut.close();
    if (!activeOut) throw std::runtime_error("Failed closing active_inputs.txt");

    std::ofstream rep(reportJson);
    if (!rep) throw std::runtime_error(std::string("Cannot write ") + reportJson);
    rep << "{\n"
        << "  \"status\": \"PASS\",\n"
        << "  \"checked_files\": " << checkedFiles << ",\n"
        << "  \"nonempty_files\": " << nonEmptyFiles << ",\n"
        << "  \"verified_empty_files\": " << verifiedEmptyFiles << ",\n"
        << "  \"total_entries\": " << totalEntries << "\n"
        << "}\n";
    rep.close();
    if (!rep) throw std::runtime_error("Failed closing preflight.json");
    std::cout << "GROUP_PREFLIGHT_PASS checked=" << checkedFiles
              << " nonempty=" << nonEmptyFiles
              << " empty=" << verifiedEmptyFiles
              << " total_entries=" << totalEntries << '\n';
    gSystem->Exit(0);
  } catch (const std::exception& e) {
    std::ofstream rep(reportJson);
    if (rep) {
      rep << "{\"status\":\"FAIL\",\"error\":" << json_quote(e.what()) << "}\n";
    }
    std::cerr << "GROUP_PREFLIGHT_FAIL " << e.what() << '\n';
    gSystem->Exit(73);
  }
}
