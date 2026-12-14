// Read only the local pilot output. Require real mixed-cone EEC contributions.
#include <TFile.h>
#include <THnSparse.h>
#include <TSystem.h>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <vector>

void check_mixing_output() {
  try {
    std::unique_ptr<TFile> f(TFile::Open("histograms.partial.root", "READ"));
    if(!f || f->IsZombie() || f->TestBit(TFile::kRecovered))
      throw std::runtime_error("Invalid pilot output");
    auto* h=dynamic_cast<THnSparseF*>(f->Get("energyEnergyCorrelator"));
    if(!h || h->GetNdimensions()!=7 || h->GetAxis(4)->GetNbins()!=13)
      throw std::runtime_error("Missing or incompatible EEC histogram");
    const int nWeights=h->GetAxis(6)->GetNbins();
    if(nWeights!=2) throw std::runtime_error("Expected two nominal energy weights");
    std::vector<std::vector<double>> sums(nWeights,std::vector<double>(13,0));
    int bins[7];
    for(Long64_t i=0; i<h->GetNbins(); ++i) {
      const double value=h->GetBinContent(i,bins);
      if(!std::isfinite(value) || !std::isfinite(h->GetBinError(i)))
        throw std::runtime_error("Nonfinite EEC histogram value or error");
      bool inRange=true;
      // Reconstructed/data tracks have subevent=-1 (EECAnalyzer::GetSubeventCombination),
      // intentionally stored in axis-5 underflow. Physical observable flows stay excluded.
      for(int a=0;a<7;++a) inRange &= bins[a]>=(a==5 ? 0 : 1) && bins[a]<=h->GetAxis(a)->GetNbins();
      if(inRange) sums[bins[6]-1][bins[4]-1]+=value;
    }
    bool pass=true;
    for(const auto& row:sums) {
      double mixed=0;
      for(int p=3;p<=7;++p) mixed+=row[p];
      pass &= row[0]>0 && mixed>0;
    }
    std::ofstream report("mixing-histograms.json");
    report << "{\"status\":\"" << (pass?"PASS":"FAIL") << "\",\"eec_entries\":"
           << h->GetEntries() << ",\"pairing_sums_by_weight\":[";
    for(int w=0;w<nWeights;++w) {
      if(w) report << ',';
      report << '[';
      for(int p=0;p<13;++p) { if(p) report << ','; report << sums[w][p]; }
      report << ']';
    }
    report << "],\"mixed_pairing_indices\":[3,4,5,6,7],\"includes_data_subevent_underflow\":true,\"includes_other_flow_bins\":false}\n";
    report.close();
    if(!pass) throw std::runtime_error("No in-range signal or mixed EEC contribution for an energy weight");
    std::cout << "MIXING_HISTOGRAMS_PASS entries=" << h->GetEntries() << '\n';
    gSystem->Exit(0);
  } catch(const std::exception& e) {
    std::cerr << e.what() << '\n';
    gSystem->Exit(75);
  }
}
