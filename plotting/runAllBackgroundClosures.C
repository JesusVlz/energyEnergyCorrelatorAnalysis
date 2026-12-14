#include "compareDifferentEECpairingsRun3.C"
#include <TSystem.h>
#include <iostream>
#include <vector>
#include <utility>

void runAllBackgroundClosures() {
  std::vector<TString> files = {
    "projected/OOMC/complete/OO_MC_split_GenGen_allCones_fast/projections/raw/n1_processed.root",
    "projected/OOMC/complete/OO_MC_split_GenGen_allCones_fast/projections/raw/n2_processed.root"
  };
  TString outDir = "figures/closure";
  TString archiveDir = "figures/closure/archive";

  gSystem->mkdir(archiveDir, true);

  std::vector<std::pair<double, double>> cents = {
    {0.0, 30.0},
    {30.0, 50.0},
    {50.0, 90.0}
  };

  std::vector<std::pair<double, double>> jets = {
    {40.0, 80.0},
    {80.0, 120.0},
    {120.0, 160.0}
  };

  for (const auto& file : files) {
    for (const auto& c : cents) {
      for (const auto& j : jets) {
        std::cout << "\n========================================================" << std::endl;
        std::cout << "=== Running closure for " << file << " Cent [" << c.first << ", " << c.second 
                  << "] Jet [" << j.first << ", " << j.second << "] ===" << std::endl;
        std::cout << "========================================================" << std::endl;

        // 1. Signal comparison (extracted / true, unit-area normalized)
        std::cout << "-> Generating Signal closure (unit-area normalized)..." << std::endl;
        compareDifferentEECpairingsRun3(file, "signal", false, j.first, j.second, c.first, c.second, 2.0, outDir, false, true);

        // 2. Background comparison (estimated / true, unit-area normalized)
        std::cout << "-> Generating Background closure (unit-area normalized)..." << std::endl;
        compareDifferentEECpairingsRun3(file, "background", false, j.first, j.second, c.first, c.second, 2.0, outDir, false, true, 0.8, 1.2, true);
      }
    }
  }

  std::cout << "\nMoving non-PDF files (.png, .root, .csv) to " << archiveDir << "..." << std::endl;
  gSystem->Exec(Form("mv %s/*.png %s/*.root %s/*.csv %s/ 2>/dev/null || true", outDir.Data(), outDir.Data(), outDir.Data(), archiveDir.Data()));

  std::cout << "All closures completed successfully and non-PDFs archived!" << std::endl;
}
