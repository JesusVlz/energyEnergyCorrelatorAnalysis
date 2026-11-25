"""OO MC HiForest from AODSIM, with in-memory PAT/slimming preparation.

Run from the configured Foresting CMSSW environment, for example:
  cmsRun forest_AOD_run3_MC.py maxEvents=500 outputFile=HiForest_AOD_MC.root
  cmsRun forest_AOD_run3_MC.py inputFiles=file:/path/to/input.root genProcess=SIM

The default SIM truth source is explicit: missing genParticles::SIM is an error.
Use genProcess=HLT to compare that collection, or genProcess=LATEST to request
normal process-history lookup. AODSIM must actually retain mixed generator
particles for sube=1 to be populated. As in the MiniAOD forest, sube is binary:
collisionId==0 maps to 0, and all other collision IDs map to 1.

AODPAT produces the packed/slimmed products consumed by the HiForest subprocess.
No intermediate MiniAOD file is written. The two processes isolate PAT module
names from the forest's own jet reclustering and use the same oxygen era.
"""

import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
from Configuration.Eras.Era_Run3_2025_OXY_cff import Run3_2025_OXY

options = VarParsing('analysis')
# Honour outputFile exactly, without VarParsing's automatic event-count suffix.
options.setType('outputFile', VarParsing.varType.string)
options.setDefault('maxEvents', 500)
options.setDefault('outputFile', 'HiForest_AOD_MC.root')
options.setDefault('inputFiles', [
    '/store/mc/HINOOSpring25Reco/QCD-dijet_pThat15-event-weighted_TuneCP5_5p36TeV_pythia8/AODSIM/CustomTrack_150X_mcRun3_2025_forOO_realistic_v9-v2/120000/02ac1de6-33d4-42bd-abe9-f2f9dde15104.root'
])
options.register('genProcess', 'SIM', VarParsing.multiplicity.singleton,
                 VarParsing.varType.string,
                 'Process owning AOD genParticles: SIM, HLT, or LATEST')
options.parseArguments()
if not options.genProcess:
    raise ValueError('Specify genProcess=SIM, HLT, or LATEST explicitly')

process = cms.Process('HiForest', Run3_2025_OXY)

###############################################################################

# HiForest info
process.load("HeavyIonsAnalysis.EventAnalysis.HiForestInfo_cfi")
process.HiForestInfo.info = cms.vstring(
    "HiForest, AODSIM, 150X, mc; in-memory PAT",
    "Generator source: genParticles::" + options.genProcess,
)

###############################################################################

# AODSIM input; command-line inputFiles overrides the default above.
process.source = cms.Source('PoolSource',
    duplicateCheckMode=cms.untracked.string('noDuplicateCheck'),
    fileNames=cms.untracked.vstring(options.inputFiles),
    secondaryFileNames=cms.untracked.vstring(options.secondaryInputFiles),
)

# number of events to process, set to -1 to process all events
process.maxEvents = cms.untracked.PSet(
    input = cms.untracked.int32(options.maxEvents)
    )

###############################################################################

# load Global Tag, geometry, etc.
process.load('Configuration.Geometry.GeometryDB_cff')
process.load('Configuration.StandardSequences.Services_cff')
process.load('Configuration.StandardSequences.MagneticField_38T_cff')
process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')
process.load('FWCore.MessageService.MessageLogger_cfi')


from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, '150X_mcRun3_2025_forOO_realistic_v9', '')
process.HiForestInfo.GlobalTagLabel = process.GlobalTag.globaltag
process.GlobalTag.snapshotTime = cms.string("9999-12-31 23:59:59.000")
process.GlobalTag.toGet.extend([
    cms.PSet(record = cms.string("BTagTrackProbability3DRcd"),
             tag = cms.string("JPcalib_MC103X_2018PbPb_v4"),
             connect = cms.string("frontier://FrontierProd/CMS_CONDITIONS")
         )
])

# Define centrality binning
process.load("RecoHI.HiCentralityAlgos.CentralityBin_cfi")
process.centralityBin.Centrality = cms.InputTag("hiCentrality")
process.centralityBin.centralityVariable = cms.string("HFtowers")

###############################################################################

# root output
process.TFileService = cms.Service("TFileService",
    fileName = cms.string(options.outputFile))

# # edm output for debugging purposes
# process.output = cms.OutputModule(
#     "PoolOutputModule",
#     fileName = cms.untracked.string('HiForestEDM.root'),
#     outputCommands = cms.untracked.vstring(
#         'keep *',
#         )
#     )

# process.output_path = cms.EndPath(process.output)

###############################################################################

#############################
# Gen Analyzer
#############################
process.load('HeavyIonsAnalysis.EventAnalysis.HiGenAnalyzer_cfi')

# event analysis
process.load('HeavyIonsAnalysis.EventAnalysis.hltanalysis_cfi')
process.load('HeavyIonsAnalysis.EventAnalysis.particleFlowAnalyser_cfi')
process.load('HeavyIonsAnalysis.EventAnalysis.hievtanalyzer_mc_cfi')
process.load('HeavyIonsAnalysis.EventAnalysis.skimanalysis_cfi')
process.load('HeavyIonsAnalysis.EventAnalysis.hltobject_cfi')
process.load('HeavyIonsAnalysis.EventAnalysis.l1object_cfi')

from HeavyIonsAnalysis.EventAnalysis.hltobject_cfi import trigger_list_mc_OO
process.hltobject.triggerNames = trigger_list_mc_OO

################################
# electrons, photons, muons
process.load('HeavyIonsAnalysis.EGMAnalysis.ggHiNtuplizer_cfi')
process.ggHiNtuplizer.doGenParticles = cms.bool(True)
process.ggHiNtuplizer.doMuons = cms.bool(False)
process.load("TrackingTools.TransientTrack.TransientTrackBuilder_cfi")
################################
# jet reco sequence
process.load('HeavyIonsAnalysis.JetAnalysis.akCs4PFJetSequence_pponPbPb_mc_cff')
################################
# tracks
process.load("HeavyIonsAnalysis.TrackAnalysis.TrackAnalyzers_cff")
#muons
process.load("HeavyIonsAnalysis.MuonAnalysis.unpackedMuons_cfi")
process.load("HeavyIonsAnalysis.MuonAnalysis.muonAnalyzer_cfi")
process.muonAnalyzer.doGen = cms.bool(True)

###############################################################################

#########################
# ZDC RecHit Producer && Analyzer
#########################
# to prevent crash related to HcalSeverityLevelComputerRcd record
process.load("RecoLocalCalo.HcalRecAlgos.hcalRecAlgoESProd_cfi")
process.load('HeavyIonsAnalysis.ZDCAnalysis.ZDCAnalyzersPbPb_cff')




########################


###############################################################################
# main forest sequence
process.forest = cms.Path(
    process.HiForestInfo +
    process.centralityBin +
    process.hiEvtAnalyzer +
    process.hltanalysis +
    #process.hltobject +
    #process.l1object
    process.trackSequencePbPb +
#   process.particleFlowAnalyser +
    process.HiGenParticleAna
#   process.ggHiNtuplizer +
#   process.zdcSequencePbPb
#   process.unpackedMuons +
#   process.muonAnalyzer
    )

#customisation

# Select the types of jets filled
matchJets = True             # Enables q/g and heavy flavor jet identification in MC
jetPtMin = 15
jetAbsEtaMax = 2.5

# Choose which additional information is added to jet trees
doHIJetID = True             # Fill jet ID and composition information branches
doWTARecluster = True        # Add jet phi and eta for WTA axis
doBtagging = False           # EEC does not consume b-tag discriminator branches

# 0 means use original mini-AOD jets, otherwise use R value, e.g., 3,4,8
# Generator level jets in original miniAOD jets contain neutrinos
# You will need to do reclustering with R-value to get generator level jets without neutrinos
# Add all the values you want to process to the list
# These will create collections of CS subtracted jets (only eta dependent background)
jetLabelsCS = ["4","8"]

# For this list, give the R-values for flow subtracted CS jets (eta and phi dependent background)
jetLabelsFlowCS = []

# Combine the two lists such that all selected jets can be easily looped over
# Also add "Flow" tag for the flow jets to distinguish them from non-flow jets
allJetLabels = jetLabelsCS + [flowR + "Flow" for flowR in jetLabelsFlowCS]

# add candidate tagging, copy/paste to add other jet radii
from HeavyIonsAnalysis.JetAnalysis.setupJets_PbPb_cff import candidateBtaggingMiniAOD

for jetLabel in allJetLabels:
    candidateBtaggingMiniAOD(process, isMC = True, jetPtMin = jetPtMin, jetCorrLevels = ['L2Relative', 'L3Absolute'], doBtagging = doBtagging, labelR = jetLabel)

    # setup jet analyzer
    setattr(process,"akCs"+jetLabel+"PFJetAnalyzer",process.akCs4PFJetAnalyzer.clone())
    getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").jetTag =  "selectedUpdatedPatJetsAK"+jetLabel+"PFBtag"
    getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").jetName = 'akCs'+jetLabel+'PF'
    getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").matchJets = matchJets
    getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").matchTag = 'patJetsAK'+jetLabel+'PFUnsubJets'
    getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").doBtagging = doBtagging
    getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").doHiJetID = doHIJetID
    getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").doWTARecluster = doWTARecluster
    getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").jetPtMin = jetPtMin
    getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").jetAbsEtaMax = cms.untracked.double(jetAbsEtaMax)
    getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").rParam = 0.4 if jetLabel=="0" else  float(jetLabel.replace("Flow",""))*0.1
    getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").jetFlavourInfos = "ak"+jetLabel+"PFUnsubJetFlavourInfos"
    if jetLabel != "0": getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").genjetTag = "ak"+jetLabel+"GenJetsReclusterNoNu"
    if doBtagging:
        getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").pfJetProbabilityBJetTag = cms.untracked.string("pfJetProbabilityBJetTagsAK"+jetLabel+"PFBtag")
        getattr(process,"akCs"+jetLabel+"PFJetAnalyzer").pfUnifiedParticleTransformerAK4JetTags = cms.untracked.string("pfUnifiedParticleTransformerAK4JetTagsAK"+jetLabel+"PFBtag")
    process.forest += getattr(process,"akCs"+jetLabel+"PFJetAnalyzer")


#########################
# Event Selection -> add the needed filters here
#########################

process.load('HeavyIonsAnalysis.EventAnalysis.collisionEventSelection_cff')
process.pclusterCompatibilityFilter = cms.Path(process.clusterCompatibilityFilter)
process.pprimaryVertexFilter = cms.Path(process.primaryVertexFilter)
process.load('HeavyIonsAnalysis.EventAnalysis.hffilter_cfi')
process.load('HeavyIonsAnalysis.EventAnalysis.hffilterPF_cfi')

from HeavyIonsAnalysis.TrackAnalysis.unpackedTracksAndVertices_cfi import *
process.unpackedTracksAndVertices = unpackedTracksAndVertices
process.load('HeavyIonsAnalysis.VertexAnalysis.pileupvertexfilter_cfi')
process.pileupvertexfilter.doOO = True
process.pileupvertexfilter.doNeNe = False

process.PAcollisionEventSelection = cms.Sequence(
    # process.phfCoincFilterPF2Th4 *
    # process.PAprimaryVertexFilter *
    # process.clusterCompatibilityFilter *
    process.unpackedTracksAndVertices *
    process.pileupvertexfilter
    )
process.OOphfCoincFilterPF2Th4 = cms.Path(process.phfCoincFilterPF2Th4)
process.OOpfCoincFilterPF2Th10 = cms.Path(process.phfCoincFilterPF2Th10) #bug!!!!!
process.OOpfCoincFilterPF2Th13 = cms.Path(process.phfCoincFilterPF2Th13) #bug!!!!
process.pileupVertexFilter = cms.Path(process.PAcollisionEventSelection)
process.pAna = cms.EndPath(process.skimanalysis)

process.MessageLogger.cerr.FwkReport.reportEvery = 300

# Save the EEC input contract directly during forest production.
from HeavyIonsAnalysis.Configuration.eecSlimContent_cff import configureEECSlimForest
configureEECSlimForest(process, isMC=True, isOO=True)


# Run3_2025_OXY is required by the AOD packing recipe. Pin the forest's jet
# settings to the original pp_on_PbPb forest values instead of inheriting
# different OXY defaults for matching, correction inputs, and flavour tagging.
for radius in allJetLabels:
    for label in ('patJetCorrFactorsAK' + radius + 'PFBtag',
                  'patJetCorrFactorsAK' + radius + 'PFUnsubJets',
                  'patJetCorrFactorsAKCs' + radius + 'PF'):
        getattr(process, label).useNPV = cms.bool(False)
        getattr(process, label).useRho = cms.bool(False)
    for suffix in ('AK' + radius + 'PFUnsubJets', 'AKCs' + radius + 'PF'):
        getattr(process, 'patJetGenJetMatch' + suffix).resolveByMatchQuality = cms.bool(True)
        getattr(process, 'patJetPartonAssociationLegacy' + suffix).partons = cms.InputTag('allPartons')
        if not doBtagging:
            getattr(process, 'patJets' + suffix).addDiscriminators = cms.bool(False)
            getattr(process, 'patJets' + suffix).discriminatorSources = cms.VInputTag()
    getattr(process, 'patJetsAKCs' + radius + 'PF').useLegacyJetMCFlavour = cms.bool(True)


###############################################################################
# Prepare AOD products in a parent process. This follows the standard PATMC
# recipe (including miniAOD_customizeAllMC) with Run3_2025_OXY. The parent task
# produces only the products requested by the forest; no EDM output is needed.
forestProcess = process
process = cms.Process('AODPAT', Run3_2025_OXY)
for fragment in (
    'Configuration.StandardSequences.Services_cff',
    'SimGeneral.HepPDTESSource.pythiapdt_cfi',
    'FWCore.MessageService.MessageLogger_cfi',
    'Configuration.StandardSequences.GeometryRecoDB_cff',
    'Configuration.StandardSequences.MagneticField_cff',
    'Configuration.StandardSequences.PATMC_cff',
    'Configuration.StandardSequences.FrontierConditions_GlobalTag_cff',
):
    process.load(fragment)

process.GlobalTag = GlobalTag(process.GlobalTag,
                             forestProcess.GlobalTag.globaltag.value(), '')
process.source = forestProcess.source.clone()
process.maxEvents = forestProcess.maxEvents.clone()
process.options = cms.untracked.PSet(
    numberOfThreads=cms.untracked.uint32(1),
    numberOfStreams=cms.untracked.uint32(1),
    wantSummary=cms.untracked.bool(True),
)
process.MessageLogger.cerr.FwkReport.reportEvery = 100

# TFileService is process-wide and must be configured at the top level.
process.TFileService = cms.Service('TFileService',
                                 fileName=cms.string(options.outputFile))
del forestProcess.source
del forestProcess.TFileService

process.prepareAOD = cms.Path()
process.schedule = cms.Schedule(process.prepareAOD)
process.schedule.associate(process.patTask)
from PhysicsTools.PatAlgos.tools.helpers import associatePatAlgosToolsTask
associatePatAlgosToolsTask(process)
from PhysicsTools.PatAlgos.slimming.miniAOD_tools import miniAOD_customizeAllMC
process = miniAOD_customizeAllMC(process)

# Apply the same original generator collection to every PAT consumer, including
# pruning, packing, signal-reference associations, and parton/flavour inputs.
# In this campaign a newer HLT collection can mask the mixed SIM collection.
from FWCore.ParameterSet.MassReplace import MassSearchReplaceAnyInputTagVisitor
truthSource = cms.InputTag('genParticles', '',
                           '' if options.genProcess == 'LATEST' else options.genProcess)
replaceTruth = MassSearchReplaceAnyInputTagVisitor(cms.InputTag('genParticles'),
                                                  truthSource)
for module in list(process.producers_().values()) + list(process.filters_().values()):
    replaceTruth.enter(module)

# Fail at configuration time if a customization breaks the association chain.
for actual in (process.prunedGenParticlesWithStatusOne.src,
               process.packedGenParticles.inputOriginal,
               process.packedGenParticlesSignal.genParticles):
    if actual != truthSource:
        raise RuntimeError('Inconsistent AOD generator source: ' + str(actual))

# Keep input AOD products available as well as the new PAT products. Parent
# Task producers are resolved on demand by consumes declarations in HiForest.
process.addSubProcess(cms.SubProcess(forestProcess,
    outputCommands=cms.untracked.vstring('keep *')))
