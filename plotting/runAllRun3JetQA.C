#include "plotRun3JetQA.C"
#include <iostream>

void runAllRun3JetQA() {
  const char* ooSplit = "/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/Run3MC_R4_20261112_v1/merged_condor_20261113_v1/OOMC/OO_MC_split_jetResponse/OO_MC_split_jetResponse.root";
  const char* ooIntegrated = "/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/Run3MC_R4_20261112_v1/merged_condor_20261113_v1/OOMC/OO_MC_integrated_jetResponse/OO_MC_integrated_jetResponse.root";
  const char* ppInclusive = "/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/Run3MC_R4_20261112_v1/merged_condor_20261113_v1/ppMC/ppRef_MC_inclusive_jetResponse/ppRef_MC_inclusive_jetResponse.PARTIAL.root";

  gSystem->mkdir("figures/jetQA", true);

  std::cout << ">>> Running Jet QA for OO split C0-30..." << std::endl;
  plotRun3JetQA(ooSplit, "figures/jetQA/OO_MC_split_jetResponse_C0-30", 0.0, 30.0);

  std::cout << ">>> Running Jet QA for OO split C30-50..." << std::endl;
  plotRun3JetQA(ooSplit, "figures/jetQA/OO_MC_split_jetResponse_C30-50", 30.0, 50.0);

  std::cout << ">>> Running Jet QA for OO split C50-90..." << std::endl;
  plotRun3JetQA(ooSplit, "figures/jetQA/OO_MC_split_jetResponse_C50-90", 50.0, 90.0);

  std::cout << ">>> Running Jet QA for OO integrated..." << std::endl;
  plotRun3JetQA(ooIntegrated, "figures/jetQA/OO_MC_integrated_jetResponse_integrated", 0.0, 100.0);

  std::cout << ">>> Running Jet QA for pp inclusive..." << std::endl;
  plotRun3JetQA(ppInclusive, "figures/jetQA/ppRef_MC_inclusive_jetResponse", -1.0, 100.0);

  std::cout << ">>> Finished all Jet QA runs." << std::endl;
}
