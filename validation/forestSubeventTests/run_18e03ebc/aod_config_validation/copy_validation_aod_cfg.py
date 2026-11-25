import FWCore.ParameterSet.Config as cms
process=cms.Process('COPY')
process.source=cms.Source('PoolSource', fileNames=cms.untracked.vstring('root://cmsxrootd-site.fnal.gov//store/mc/HINOOSpring25Reco/QCD-dijet_Pthat-15_TuneCP5_OO_5p36TeV_pythia8/AODSIM/150X_mcRun3_2025_forOO_realistic_v7-v2/2520000/3127ceb9-213c-443e-8068-712c71455f9a.root'))
process.maxEvents=cms.untracked.PSet(input=cms.untracked.int32(5))
process.out=cms.OutputModule('PoolOutputModule', fileName=cms.untracked.string('/tmp/jvelazqu/eec_validation_aod_v7_5events.root'), outputCommands=cms.untracked.vstring('keep *'))
process.end=cms.EndPath(process.out)
