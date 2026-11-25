#!/usr/bin/env bash
set -eo pipefail
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /eos/user/j/jvelazqu/Foresting/CMSSW_15_0_11/src
eval "$(scram runtime -sh)"
exec python3 /eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/run_tests.py
