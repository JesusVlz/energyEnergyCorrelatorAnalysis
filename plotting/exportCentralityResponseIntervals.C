#include <TDirectory.h>
#include <TFile.h>
#include <TH1.h>
#include <TKey.h>
#include <TObjString.h>
#include <TString.h>
#include <TVectorT.h>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

// Export selected centrality intervals (e.g. C1, C2, C3 for 0-30, 30-50, 50-90%)
// from an existing compatible MC response ROOT file into a new ROOT file with
// re-indexed centrality histograms (C0, C1, C2) and updated JCard/CentralityBinEdges.
void exportCentralityResponseIntervals(
    const char* inputPath,
    const char* outputPath,
    const std::vector<int>& sourceCentralityIndices = {1, 2, 3},
    const std::vector<double>& targetCentralityEdges = {0.0, 30.0, 50.0, 90.0}) {
  if (sourceCentralityIndices.empty() ||
      targetCentralityEdges.size() != sourceCentralityIndices.size() + 1) {
    throw std::invalid_argument("exportCentralityResponseIntervals: targetCentralityEdges must have size N+1");
  }

  TFile* inFile = TFile::Open(inputPath, "READ");
  if (!inFile || inFile->IsZombie()) {
    throw std::runtime_error(Form("Cannot open input response file: %s", inputPath));
  }

  auto* inEdges = dynamic_cast<TVectorT<float>*>(inFile->Get("JCard/CentralityBinEdges"));
  if (!inEdges || inEdges->GetLwb() != 1) {
    inFile->Close();
    throw std::runtime_error("Missing or malformed JCard/CentralityBinEdges in input file");
  }
  const int nSourceCentrality = inEdges->GetNoElements() - 1;
  for (size_t i = 0; i < sourceCentralityIndices.size(); ++i) {
    const int idx = sourceCentralityIndices[i];
    if (idx < 0 || idx >= nSourceCentrality) {
      inFile->Close();
      throw std::out_of_range(Form("Source centrality index %d out of range [0, %d)", idx, nSourceCentrality));
    }
    const double lo = (*inEdges)[idx + 1];
    const double hi = (*inEdges)[idx + 2];
    if (std::abs(lo - targetCentralityEdges[i]) > 1e-4 ||
        std::abs(hi - targetCentralityEdges[i + 1]) > 1e-4) {
      inFile->Close();
      throw std::invalid_argument(Form(
          "Source centrality index %d has edges [%.4g, %.4g], expected [%.4g, %.4g]",
          idx, lo, hi, targetCentralityEdges[i], targetCentralityEdges[i + 1]));
    }
  }

  TFile* outFile = TFile::Open(outputPath, "CREATE");
  if (!outFile || outFile->IsZombie()) {
    inFile->Close();
    throw std::runtime_error(Form("Cannot create output response file: %s", outputPath));
  }

  // Copy JCard (and InputJCard if present), updating CentralityBinEdges
  for (const char* cardDirName : {"JCard", "InputJCard"}) {
    TDirectory* inCard = inFile->GetDirectory(cardDirName);
    if (!inCard) continue;
    TDirectory* outCard = outFile->mkdir(cardDirName);
    outCard->cd();
    TIter next(inCard->GetListOfKeys());
    TKey* key = nullptr;
    while ((key = (TKey*)next())) {
      const TString kname = key->GetName();
      TObject* obj = inCard->Get(kname);
      if (!obj) continue;
      if (kname == "CentralityBinEdges") {
        TVectorT<float> newEdges(1, static_cast<int>(targetCentralityEdges.size()));
        for (size_t i = 0; i < targetCentralityEdges.size(); ++i) {
          newEdges[static_cast<int>(i) + 1] = static_cast<float>(targetCentralityEdges[i]);
        }
        newEdges.Write("CentralityBinEdges");
      } else {
        obj->Write(kname);
      }
    }
  }

  // Preserve MergeProvenance if present
  if (TObject* mp = inFile->Get("MergeProvenance")) {
    outFile->cd();
    mp->Write("MergeProvenance");
  }

  // Record export provenance
  TString mappingStr;
  for (size_t i = 0; i < sourceCentralityIndices.size(); ++i) {
    if (i > 0) mappingStr += ",";
    mappingStr += Form("C%d->C%zu[%.0f-%.0f%%]",
                       sourceCentralityIndices[i], i,
                       targetCentralityEdges[i], targetCentralityEdges[i + 1]);
  }
  TObjString exportProv(Form("source=%s;mapping=%s", inputPath, mappingStr.Data()));
  outFile->cd();
  exportProv.Write("ExportProvenance");

  // Export response-associated directories with re-indexed centrality C{i}
  const std::vector<const char*> responseDirs = {
      "jetPtUnfoldingMeasured",
      "jetPtUnfoldingTruth",
      "jetPtUnfoldingResponse",
      "jetPtUnfoldingCovariance",
      "jetPtCovarianceAfterUnfolding",
      "oneDimensionalJetPtUnfoldingMeasured",
      "oneDimensionalJetPtUnfoldingTruth",
      "oneDimensionalJetPtUnfoldingResponse",
      "jetPtResponseMatrix"
  };

  int exportedHistCount = 0;
  for (const char* dirName : responseDirs) {
    TDirectory* inDir = inFile->GetDirectory(dirName);
    if (!inDir) continue;
    TDirectory* outDir = outFile->mkdir(dirName);
    outDir->cd();

    TIter next(inDir->GetListOfKeys());
    TKey* key = nullptr;
    while ((key = (TKey*)next())) {
      const TString hname = key->GetName();
      // Match _C<srcIdx> followed by end-of-string or 'T' or 'J'
      for (size_t newIdx = 0; newIdx < sourceCentralityIndices.size(); ++newIdx) {
        const int srcIdx = sourceCentralityIndices[newIdx];
        const TString patExact = Form("_C%d", srcIdx);
        const TString patPrefix = Form("_C%dT", srcIdx);
        const TString patJet = Form("_C%dJ", srcIdx);
        TString newName;
        if (hname.EndsWith(patExact)) {
          newName = hname;
          newName.Replace(hname.Length() - patExact.Length(), patExact.Length(),
                          Form("_C%zu", newIdx));
        } else if (hname.Contains(patPrefix)) {
          newName = hname;
          newName.ReplaceAll(patPrefix, Form("_C%zuT", newIdx));
        } else if (hname.Contains(patJet)) {
          newName = hname;
          newName.ReplaceAll(patJet, Form("_C%zuJ", newIdx));
        }
        if (!newName.IsNull()) {
          TH1* h = dynamic_cast<TH1*>(inDir->Get(hname));
          if (h) {
            TH1* hClone = (TH1*)h->Clone(newName);
            hClone->SetDirectory(outDir);
            hClone->Write(newName);
            delete hClone;
            exportedHistCount++;
          }
          break;
        }
      }
    }
  }

  outFile->Write();
  outFile->Close();
  inFile->Close();
  delete outFile;
  delete inFile;

  std::cout << "EXPORT_RESPONSE_PASS: exported " << exportedHistCount
            << " histograms (" << mappingStr.Data() << ") to " << outputPath << std::endl;
}
