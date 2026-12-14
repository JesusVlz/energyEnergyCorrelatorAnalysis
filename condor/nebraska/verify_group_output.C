// Verify grouped low-pT EEC ROOT output: JCard parameters, DoublePrecisionCovariance=1
// (THnSparseD jetPtUnfoldingCovariance), 100% raw event coverage, finite histograms,
// and pair-correction lookup usage diagnostics.
#include <TFile.h>
#include <TDirectory.h>
#include <TKey.h>
#include <TH1.h>
#include <TH2.h>
#include <THnBase.h>
#include <THnSparse.h>
#include <TAxis.h>
#include <TObjString.h>
#include <TVectorT.h>
#include <TSystem.h>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace EECGroupVerify {

void require(bool ok, const std::string& msg) {
  if (!ok) throw std::runtime_error(msg);
}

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

void check_card(TFile* f, const char* key, const std::vector<double>& expected, double tol = 1e-6) {
  auto* obj = f->Get((std::string("JCard/") + key).c_str());
  auto* vf = dynamic_cast<TVectorT<float>*>(obj);
  auto* vd = dynamic_cast<TVectorT<double>*>(obj);
  require(vf || vd, std::string("Missing JCard/") + key);
  const int n = vf ? vf->GetNrows() : vd->GetNrows();
  require(n == static_cast<int>(expected.size()), std::string("Wrong length for JCard/") + key);
  for (int i = 0; i < n; ++i) {
    const double val = vf ? double((*vf)[vf->GetLwb() + i]) : (*vd)[vd->GetLwb() + i];
    require(std::isfinite(val) && std::abs(val - expected[i]) <= tol,
            std::string("Unexpected value for JCard/") + key);
  }
}

void check_finite_recursive(TDirectory* dir, Long64_t& histCount, Long64_t& cellCount) {
  TIter next(dir->GetListOfKeys());
  while (auto* key = dynamic_cast<TKey*>(next())) {
    std::unique_ptr<TObject> obj(key->ReadObj());
    require(bool(obj), std::string("Unreadable ROOT object: ") + key->GetName());
    if (auto* sub = dynamic_cast<TDirectory*>(obj.get())) {
      check_finite_recursive(sub, histCount, cellCount);
    } else if (auto* h1 = dynamic_cast<TH1*>(obj.get())) {
      ++histCount;
      for (int i = 0; i < h1->GetNcells(); ++i) {
        require(std::isfinite(h1->GetBinContent(i)) && std::isfinite(h1->GetBinError(i)),
                std::string("Nonfinite TH1 cell in ") + h1->GetName());
        ++cellCount;
      }
    } else if (auto* hn = dynamic_cast<THnBase*>(obj.get())) {
      ++histCount;
      for (Long64_t i = 0; i < hn->GetNbins(); ++i) {
        require(std::isfinite(hn->GetBinContent(i)) && std::isfinite(hn->GetBinError(i)),
                std::string("Nonfinite THnBase cell in ") + hn->GetName());
        ++cellCount;
      }
    }
  }
}

} // namespace EECGroupVerify

void verify_group_output(const char* rootPath = "histograms.partial.root",
                         const char* reportJson = "output_qc.json",
                         int expectedDataType = 9,
                         int expectedOpenedFiles = 1,
                         Long64_t expectedEntries = 1,
                         double expectedJetEtaCut = 2.0) {
  using namespace EECGroupVerify;
  try {
    std::unique_ptr<TFile> f(TFile::Open(rootPath, "READ"));
    require(f && !f->IsZombie() && !f->TestBit(TFile::kRecovered),
            std::string("Invalid or recovered ROOT output: ") + rootPath);

    Long64_t histCount = 0, cellCount = 0;
    check_finite_recursive(f.get(), histCount, cellCount);

    check_card(f.get(), "DataType", {double(expectedDataType)});
    check_card(f.get(), "McCorrelationType", {0});
    check_card(f.get(), "JetEtaCut", {expectedJetEtaCut});
    check_card(f.get(), "MinJetPtCut", {20.0});
    check_card(f.get(), "MaxJetPtCut", {5020.0});
    check_card(f.get(), "MinTrackPtCut", {0.5});
    check_card(f.get(), "MinPairTrackPt", {0.5});
    check_card(f.get(), "DoublePrecisionCovariance", {1.0});
    check_card(f.get(), "DisableTrackPairEfficiencyCorrection", {0.0});
    check_card(f.get(), "WeightExponent", {1.0, 2.0});
    check_card(f.get(), "JetPtBinEdgesEEC", {5, 10, 20, 30, 40, 60, 80, 100, 200, 300, 500, 5020});
    check_card(f.get(), "TrackPtBinEdgesEEC", {0.5, 1.0, 1.5, 2.0, 3.0, 300.0});
    if (expectedDataType == 9) {
      auto* centObj = f->Get("JCard/CentralityBinEdges");
      auto* centVf = dynamic_cast<TVectorT<float>*>(centObj);
      auto* centVd = dynamic_cast<TVectorT<double>*>(centObj);
      const int nCentEdges = centVf ? centVf->GetNrows() : (centVd ? centVd->GetNrows() : 0);
      if (nCentEdges == 2) {
        check_card(f.get(), "CentralityBinEdges", {-1, 100});
      } else {
        check_card(f.get(), "CentralityBinEdges", {0, 30, 50, 90, 100});
      }
    } else {
      check_card(f.get(), "CentralityBinEdges", {-1, 100});
    }

    auto* maxEvVec = dynamic_cast<TVectorT<float>*>(f->Get("JCard/MaxEventsPerFile"));
    const double maxEventsPerFile = maxEvVec ? double((*maxEvVec)[maxEvVec->GetLwb()]) : 0.0;

    auto* covObj = f->Get("jetPtUnfoldingCovariance");
    require(covObj != nullptr, "Missing jetPtUnfoldingCovariance");
    auto* covD = dynamic_cast<THnSparseD*>(covObj);
    require(covD != nullptr,
            std::string("jetPtUnfoldingCovariance is not THnSparseD: ") + covObj->ClassName());

    auto* coverage = dynamic_cast<TH2*>(f->Get("eventQA/eventCoverage"));
    require(coverage && coverage->GetNbinsY() == 4, "Missing eventQA/eventCoverage");
    const double rawRead = coverage->Integral(0, coverage->GetNbinsX() + 1, 1, 1);
    const double afterCent = coverage->Integral(0, coverage->GetNbinsX() + 1, 2, 2);
    const double selectedEvents = coverage->Integral(0, coverage->GetNbinsX() + 1, 4, 4);
    if (expectedEntries >= 0) {
      require(std::llround(rawRead) == expectedEntries,
              "Raw event coverage mismatch vs preflight total_entries");
    } else {
      require(rawRead >= (expectedDataType == 11 ? 1.0 : 0.0),
              "Unexpected negative or zero raw event count");
    }
    require(afterCent <= rawRead && selectedEvents <= afterCent,
            "Inconsistent eventQA/eventCoverage stage hierarchy");

    auto* inputStatus = dynamic_cast<TH1*>(f->Get("eventQA/inputStatus"));
    require(inputStatus != nullptr, "Missing eventQA/inputStatus");
    require(std::llround(inputStatus->GetBinContent(1)) == expectedOpenedFiles,
            "Opened file count in eventQA/inputStatus differs from expected nonempty files");
    if (maxEventsPerFile == 0.0) {
      require(inputStatus->GetBinContent(2) == 0.0, "Unexpected truncated input flag with MaxEventsPerFile=0");
    }

    auto* jets = dynamic_cast<TH1*>(f->Get("eventQA/jetExposure"));
    require(jets != nullptr, "Missing eventQA/jetExposure");
    const double jetEntries = jets->GetEntries();

    auto* eec = dynamic_cast<THnBase*>(f->Get("energyEnergyCorrelator"));
    auto* usage = dynamic_cast<THnBase*>(f->Get("run3PairCorrectionUsage"));
    require(eec && eec->GetNdimensions() == 7, "Missing or malformed energyEnergyCorrelator");
    require(usage && usage->GetNdimensions() == 8, "Missing or malformed run3PairCorrectionUsage");

    std::array<double, 5> lookupKindWeights{{0, 0, 0, 0, 0}};
    int coord[8];
    for (Long64_t i = 0; i < usage->GetNbins(); ++i) {
      const double v = usage->GetBinContent(i, coord);
      if (coord[7] >= 0 && coord[7] <= 4) lookupKindWeights[coord[7]] += v;
    }

    std::ostringstream out;
    out << std::setprecision(16)
        << "{\n"
        << "  \"status\": \"PASS\",\n"
        << "  \"covariance_class\": " << json_quote(covObj->ClassName()) << ",\n"
        << "  \"opened_files\": " << std::llround(inputStatus->GetBinContent(1)) << ",\n"
        << "  \"raw_read_events\": " << std::llround(rawRead) << ",\n"
        << "  \"after_centrality_events\": " << std::llround(afterCent) << ",\n"
        << "  \"selected_events\": " << std::llround(selectedEvents) << ",\n"
        << "  \"selected_jet_entries\": " << jetEntries << ",\n"
        << "  \"eec_entries\": " << eec->GetEntries() << ",\n"
        << "  \"finite_histograms_checked\": " << histCount << ",\n"
        << "  \"finite_cells_checked\": " << cellCount << ",\n"
        << "  \"lookup_kind_weights\": ["
        << lookupKindWeights[0] << ", " << lookupKindWeights[1] << ", "
        << lookupKindWeights[2] << ", " << lookupKindWeights[3] << ", "
        << lookupKindWeights[4] << "]\n"
        << "}\n";

    std::ofstream rep(reportJson);
    require(bool(rep), std::string("Cannot write ") + reportJson);
    rep << out.str();
    rep.close();
    require(bool(rep), "Failed closing output_qc.json");
    std::cout << "GROUP_OUTPUT_QC_PASS raw_events=" << std::llround(rawRead)
              << " selected_events=" << std::llround(selectedEvents)
              << " jets=" << jetEntries
              << " cov=" << covObj->ClassName() << '\n';
    gSystem->Exit(0);
  } catch (const std::exception& e) {
    std::ofstream rep(reportJson);
    if (rep) {
      rep << "{\"status\":\"FAIL\",\"error\":" << json_quote(e.what()) << "}\n";
    }
    std::cerr << "GROUP_OUTPUT_QC_FAIL " << e.what() << '\n';
    gSystem->Exit(76);
  }
}
