from pathlib import Path
exec(compile(Path('/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/original_forest_miniAOD_run3_MC.py').read_text(), 'original_forest_miniAOD_run3_MC.py', 'exec'))
process.source.fileNames = cms.untracked.vstring('file:/tmp/jvelazqu/eec_aod_02ac/miniAOD.root')
process.maxEvents.input = cms.untracked.int32(500)
process.TFileService.fileName = cms.string('/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/diagnosis/07_CustomTrack_AOD_02ac/forest.root')
process.MessageLogger.cerr.FwkReport.reportEvery = 100
process.options.wantSummary = cms.untracked.bool(True)
