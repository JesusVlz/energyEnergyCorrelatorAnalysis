#!/usr/bin/env bash
set -eo pipefail
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /eos/user/j/jvelazqu/Foresting/CMSSW_15_0_11/src
eval "$(scram runtime -sh)"
cd /eos/home-j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/diagnosis/07_CustomTrack_AOD_02ac
python3 check_subevent_activity_aod.py
exec python3 /eos/home-j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/aod_config_validation/check_aod_forest.py --input /tmp/jvelazqu/eec_aod_02ac/input_aod.root --forest forest.root --events 500 --process SIM --report aod_forest_validation.json
