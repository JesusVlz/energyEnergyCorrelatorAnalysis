from pathlib import Path
exec(compile(Path('/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/original_forest_miniAOD_run3_MC.py').read_text(), '/eos/user/j/jvelazqu/Foresting/CMSSW_15_0_11/src/HeavyIonsAnalysis/Configuration/forest_miniAOD_run3_MC.py', 'exec'))
process.source.fileNames = cms.untracked.vstring('/store/mc/HINOOSpring25MiniAOD/Dijet_pThat-15to1200_TuneCP5_5p36TeV_pythia8/MINIAODSIM/NoPU_150X_mcRun3_2025_forOO_realistic_v9-v1/2520000/01c9cd33-f34f-46d4-b621-22bebb3daeb5.root')
process.maxEvents.input = cms.untracked.int32(500)
process.TFileService.fileName = cms.string('/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/04_NoPU_01c9/forest.root')
process.MessageLogger.cerr.FwkReport.reportEvery = 100
process.options.wantSummary = cms.untracked.bool(True)
