#!/usr/bin/env bash
set -eo pipefail
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /eos/user/j/jvelazqu/Foresting/CMSSW_15_0_11/src
eval "$(scram runtime -sh)"
cd /eos/home-j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/diagnosis/07_CustomTrack_AOD_02ac
exec cmsRun -j forest_FrameworkJobReport.xml /eos/user/j/jvelazqu/Foresting/CMSSW_15_0_11/src/HeavyIonsAnalysis/Configuration/forest_AOD_run3_MC.py inputFiles=file:/tmp/jvelazqu/eec_aod_02ac/input_aod.root maxEvents=500 outputFile=forest.root genProcess=SIM
