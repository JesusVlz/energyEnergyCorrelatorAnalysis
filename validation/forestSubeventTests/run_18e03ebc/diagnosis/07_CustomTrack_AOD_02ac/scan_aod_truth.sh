#!/usr/bin/env bash
set -eo pipefail
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /cvmfs/cms.cern.ch/el9_amd64_gcc12/cms/cmssw/CMSSW_15_0_18/src
eval "$(scram runtime -sh)"
cd /eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/diagnosis/07_CustomTrack_AOD_02ac
exec python3 /eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/diagnosis/07_CustomTrack_AOD_02ac/scan_aod_truth.py
