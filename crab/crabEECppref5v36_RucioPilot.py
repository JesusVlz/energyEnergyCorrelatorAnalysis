"""One Vanderbilt signal file, Nebraska mixing pool, Vanderbilt Rucio output.

Save beside crabEECppref5v36.py in crab/ on your main checkout. Keep the
prepared Vanderbilt chunks and your locally edited Nebraska mixing pool.
The submitted analysis card must have Run3UsePpL1FastJet 0 and Run3JEC 1:
only L1FastJet is disabled, not the other nominal jet corrections.

From crab/, after initializing CMSSW/CRAB:
    python3 makeOOAnalysisTar.py
    python3 crabEECppref5v36_RucioPilot.py
    crab checkwrite --site=T2_US_Vanderbilt --lfn=/store/user/rucio/jvelazqu/eec
    crab submit -c crabEECppref5v36_RucioPilot.py

Do not rerun splitPPRefForestFiles.py over an intentionally edited pool.
The adjacent config supplies the existing partition and 35-donor checks,
worker files, resources and execution whitelist. PPREF_CRAB_PART and
PPREF_CRAB_CHUNK retain their existing meaning. Only the first signal file
is submitted; all configured mixing donors remain available to the mixer.

Loading this file does not rewrite the chunks, mixing pool or analysis card,
contact XRootD, build the archive, submit a task, or modify Git.
"""

from pathlib import Path
import runpy
import tarfile
from urllib.parse import urlsplit

baseDirectory = Path(__file__).resolve().parent
baseConfig = baseDirectory / 'crabEECppref5v36.py'
if not baseConfig.is_file():
    raise ValueError('Save this pilot beside ' + str(baseConfig))

# Execute the local production configuration, including its list checks.
baseline = runpy.run_path(str(baseConfig))
config = baseline['config']
splitTag = baseline['splitTag']
signalFiles = list(config.Data.userInputFiles)
if not signalFiles or config.Data.splitting != 'FileBased':
    raise ValueError('Expected a nonempty FileBased signal partition')

# Keep the selected chunk entry unchanged. Bare LFNs use location=2 below;
# full URLs must already point to Vanderbilt, because the reader preserves them.
signalFile = signalFiles[0]
if '://' in signalFile:
    parsedSignal = urlsplit(signalFile)
    if (parsedSignal.scheme != 'root'
            or parsedSignal.hostname != 'xrootd-vanderbilt.sites.opensciencegrid.org'):
        raise ValueError('The first signal file must use Vanderbilt: ' + signalFile)
elif not signalFile.startswith('/store/'):
    raise ValueError('Expected a /store/ signal LFN or a Vanderbilt ROOT URL')

scriptArgs = list(config.JobType.scriptArgs)


def argument_index(key):
    indices = [i for i, value in enumerate(scriptArgs)
               if value.startswith(key + '=')]
    if len(indices) != 1:
        raise ValueError('Expected exactly one ' + key + '= worker argument')
    return indices[0]


# Validate the actual submitted card, rather than assuming the main default.
cardValue = scriptArgs[argument_index('card')].split('=', 1)[1]
cardPath = Path(cardValue)
if not cardPath.is_absolute():
    cardPath = baseDirectory / cardPath
cardSettings = {}
for line in cardPath.read_text().splitlines():
    fields = line.split('#', 1)[0].split()
    if fields:
        cardSettings.setdefault(fields[0], []).append(fields[1:])


def setting(key):
    values = cardSettings.get(key, [])
    if len(values) != 1 or len(values[0]) != 1:
        raise ValueError('Expected one single-valued ' + key + ' setting in ' + str(cardPath))
    return values[0][0]


if setting('Run3UsePpL1FastJet') != '0':
    raise ValueError('Set Run3UsePpL1FastJet 0 in ' + str(cardPath)
                     + '; this pilot must not apply L1FastJet to Vanderbilt inputs')
if setting('Run3JEC') != '1':
    raise ValueError('Keep Run3JEC 1; disable only Run3UsePpL1FastJet')
if setting('DataType') != '11':
    raise ValueError('This pilot requires ppRef DATA: DataType 11')
if not (int(setting('BackgroundMethods')) & 4) or setting('MegaSkimMixing') != '0':
    raise ValueError('Enable mixed cones with regular donor forests')

poolMember = 'mixingFileList/ppRef2024_pool_pilot.txt'
if setting('MixingFileList') != poolMember:
    raise ValueError('The card must use MixingFileList ' + poolMember)
poolPath = baseDirectory.parent / poolMember
if Path(baseline['mixingPool']).resolve() != poolPath.resolve():
    raise ValueError('The base configuration validates a different mixing pool')
poolFiles = baseline['readFileList'](poolPath)
for value in poolFiles:
    parsedPool = urlsplit(value)
    if (parsedPool.scheme != 'root'
            or parsedPool.hostname != 'xrootd-local.unl.edu'
            or parsedPool.port not in (None, 1094)
            or not parsedPool.path.lstrip('/').startswith('store/')):
        raise ValueError('Mixing entries must be full Nebraska ROOT URLs, e.g. '
                         'root://xrootd-local.unl.edu:1094//store/...: ' + value)

jobTag = f'eecAnalysis_ppRef_VandyIn_NebMix_VandyOut_NoL1_{splitTag}_v1'
outputFile = jobTag + '.root'
scriptArgs[argument_index('output')] = 'output=' + outputFile
scriptArgs[argument_index('location')] = 'location=2'

config.General.requestName = jobTag
config.General.workArea = jobTag
config.General.transferOutputs = True
config.General.transferLogs = False
config.JobType.scriptArgs = scriptArgs
config.JobType.outputFiles = [outputFile]
config.Data.userInputFiles = signalFiles[:1]
config.Data.splitting = 'FileBased'
config.Data.unitsPerJob = 1
config.Data.totalUnits = 1
config.Data.outputDatasetTag = jobTag
config.Data.outLFNDirBase = '/store/user/rucio/jvelazqu/eec'
config.Data.publication = False
config.Site.storageSite = 'T2_US_Vanderbilt'
# Leave the allowed execution sites and resource requests unchanged.

workerFiles = [config.JobType.psetName, config.JobType.scriptExe]
workerFiles.extend(config.JobType.inputFiles)
workerPaths = [Path(value) if Path(value).is_absolute() else baseDirectory / value
               for value in workerFiles]
missing = [str(path) for path in workerPaths
           if not path.is_file() or path.stat().st_size == 0]
if missing:
    raise ValueError('Missing or empty worker inputs: ' + ', '.join(missing)
                     + '; rebuild with python3 makeOOAnalysisTar.py')
inputPaths = {Path(value).resolve() if Path(value).is_absolute()
              else (baseDirectory / value).resolve()
              for value in config.JobType.inputFiles}
if cardPath.resolve() not in inputPaths:
    raise ValueError('The selected card must be present in JobType.inputFiles')
archives = [path for path in inputPaths if path.name == 'eecOO.tar.gz']
if len(archives) != 1:
    raise ValueError('Expected exactly one eecOO.tar.gz in JobType.inputFiles')

# Detect a stale worker package without extracting anything to disk.
with tarfile.open(archives[0], 'r:gz') as archive:
    try:
        member = archive.getmember(poolMember)
    except KeyError as exc:
        raise ValueError('Worker archive lacks the ppRef mixing pool; rebuild it') from exc
    if not member.isfile():
        raise ValueError('Expected a regular mixing-pool file in the worker archive')
    with archive.extractfile(member) as stream:
        if stream.read() != poolPath.read_bytes():
            raise ValueError('Worker archive has a different mixing pool; run '
                             'python3 makeOOAnalysisTar.py after editing the pool')

if __name__ == '__main__':
    print('Base configuration:', baseConfig)
    print('Request:', config.General.requestName)
    print('Signal (one Vanderbilt file):', config.Data.userInputFiles[0])
    print('Mixing pool:', poolPath)
    print('Nebraska mixing files:', len(poolFiles))
    print('First mixing URL:', poolFiles[0])
    print('Run3UsePpL1FastJet: 0; Run3JEC: 1')
    print('Worker arguments:', config.JobType.scriptArgs)
    print('Output destination:', config.Site.storageSite)
    print('Output LFN base:', config.Data.outLFNDirBase)
    print('Local checks passed, including the packaged pool. No job was submitted.')
