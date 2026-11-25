#!/usr/bin/env bash
set -eo pipefail
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /eos/user/j/jvelazqu/Foresting/CMSSW_15_0_11/src
eval "$(scram runtime -sh)"
cd /eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/diagnosis/07_CustomTrack_AOD_02ac
exec python3 /eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/diagnosis/07_CustomTrack_AOD_02ac/check_subevent_activity.py
