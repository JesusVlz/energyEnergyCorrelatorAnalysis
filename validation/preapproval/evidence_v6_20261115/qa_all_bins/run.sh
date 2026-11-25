#!/usr/bin/env bash
set -eo pipefail
cd /eos/home-j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh
set -u
root -l -b -q validation/preapproval/evidence_v6_20261115/qa_all_bins/source_snapshot/runAllBins.C > validation/preapproval/evidence_v6_20261115/qa_all_bins/run.log 2>&1
