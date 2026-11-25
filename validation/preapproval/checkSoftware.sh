#!/bin/bash
# Run only software fixtures; never read forest events on the login node.
set -euo pipefail
mkdir -p software_evidence
make -j2 CXX='g++ -O2' > software_evidence/rebuild.log 2>&1
g++ -O2 -fno-access-control $(root-config --cflags) validation/preapproval/checkExtendedProfile.cxx src/*.o $(root-config --libs) -lEG -o software_evidence/checkExtendedProfile
software_evidence/checkExtendedProfile cards/OO_MC_integrated_Response_RecoGen_truthGuard5.input cards/historical_response.input software_evidence/covariance_fixture.root > software_evidence/extended_profile.log 2>&1
g++ -shared -fPIC -O2 -I. plotting/EECHistogramManager.cxx plotting/EECCard.cxx plotting/AlgorithmLibrary.cxx plotting/EECBackgroundScale.cxx plotting/EECSignalToBackgroundUnfoldingScale.cxx plotting/EECUnfoldConfiguration.cxx src/ConfigurationCard.cxx src/EECHistograms.cxx $(root-config --cflags --libs) -lEG -o plotting/standardManager.so
python3 -m unittest discover -s validation/preapproval -p 'test_*.py' -v > software_evidence/v6_tests.log 2>&1
python3 -m unittest discover -s condor -p test_run3_mc.py -v > software_evidence/campaign_tests.log 2>&1
python3 -m unittest discover -s validation/run3Pairs -p test_run3_preparation.py -v > software_evidence/pair_preparation_tests.log 2>&1
printf '%s\n' 'PASS: software checks only; no forest event loop or physics qualification.'
if [[ -f cards/ppRef_MC_inclusive_JetQA_RecoReco_noJetID.input ]]; then
  g++ -O2 -fno-access-control $(root-config --cflags) validation/preapproval/checkPpJetIDOff.cxx src/*.o $(root-config --libs) -lEG -o software_evidence/checkPpJetIDOff
  software_evidence/checkPpJetIDOff cards/ppRef_MC_inclusive_JetQA_RecoReco_noJetID.input software_evidence/pp_no_id.root > software_evidence/pp_no_id.log 2>&1
fi
