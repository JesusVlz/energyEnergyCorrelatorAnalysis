#!/bin/bash
set -eo pipefail
cd /eos/home-j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh
root -l -b -q /eos/home-j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/preapproval/evidence_v6_20261115/qa_all_bins_pp_noID/source_snapshot/runAllBins.C > /eos/home-j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/preapproval/evidence_v6_20261115/qa_all_bins_pp_noID/run.log 2>&1
