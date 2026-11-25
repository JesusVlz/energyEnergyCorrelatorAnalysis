#include "plotRun3JetKinematicsAllBins.C"
void runAllBins(){
plotRun3JetKinematicsAllBins("/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/PreapprovalV6_ppNoID_20261115_v2/ppMC/ppRef_MC_inclusive_JetQA_RecoReco_noJetID/pilot/job00000/attempt_a26151bd66b746bbb0f47910691b3e5f/raw.root","/eos/home-j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/preapproval/evidence_v6_20261115/qa_all_bins_pp_noID/pp_inclusive_Reco","Reco",-1,100);
plotRun3JetKinematicsAllBins("/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/PreapprovalV6_ppNoID_20261115_v2/ppMC/ppRef_MC_inclusive_EEC_GenGen_noJetID/pilot/job00000/attempt_9c0c23e82a864bed8ee730f075b6e8c3/raw.root","/eos/home-j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/preapproval/evidence_v6_20261115/qa_all_bins_pp_noID/pp_inclusive_Gen","Gen",-1,100);
}
