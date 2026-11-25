from pathlib import Path
exec(compile(Path('/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/original_forest_miniAOD_run3_MC.py').read_text(), '/eos/user/j/jvelazqu/Foresting/CMSSW_15_0_11/src/HeavyIonsAnalysis/Configuration/forest_miniAOD_run3_MC.py', 'exec'))
process.source.fileNames = cms.untracked.vstring('/store/mc/HINOOSpring25MiniAOD/QCD-dijet_pThat15-event-weighted_TuneCP5_5p36TeV_pythia8/MINIAODSIM/CustomTrack_150X_mcRun3_2025_forOO_realistic_v9-v2/120000/021d35a4-19c3-433d-b276-d69f30aef036.root')
process.maxEvents.input = cms.untracked.int32(500)
process.TFileService.fileName = cms.string('/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/validation/forestSubeventTests/run_18e03ebc/03_CustomTrack_021d/forest.root')
process.MessageLogger.cerr.FwkReport.reportEvery = 100
process.options.wantSummary = cms.untracked.bool(True)
