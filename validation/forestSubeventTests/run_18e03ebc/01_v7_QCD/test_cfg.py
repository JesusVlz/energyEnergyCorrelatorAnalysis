from pathlib import Path
exec(compile(Path('/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/original_forest_miniAOD_run3_MC.py').read_text(), '/eos/user/j/jvelazqu/Foresting/CMSSW_15_0_11/src/HeavyIonsAnalysis/Configuration/forest_miniAOD_run3_MC.py', 'exec'))
process.source.fileNames = cms.untracked.vstring('/store/mc/HINOOSpring25MiniAOD/QCD-dijet_Pthat-15_TuneCP5_OO_5p36TeV_pythia8/MINIAODSIM/150X_mcRun3_2025_forOO_realistic_v7-v2/2520000/d1f329d4-2107-47e4-a6ee-c7e5fd7e8c9c.root')
process.maxEvents.input = cms.untracked.int32(500)
process.TFileService.fileName = cms.string('/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/01_v7_QCD/forest.root')
process.MessageLogger.cerr.FwkReport.reportEvery = 100
process.options.wantSummary = cms.untracked.bool(True)
