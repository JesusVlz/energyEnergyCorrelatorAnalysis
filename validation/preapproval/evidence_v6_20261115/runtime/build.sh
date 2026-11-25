#!/bin/bash
set -eo pipefail
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh
set -u
root-config --version
g++ -shared -fPIC -O2 -I. plotting/EECHistogramManager.cxx plotting/EECCard.cxx plotting/AlgorithmLibrary.cxx plotting/EECBackgroundScale.cxx plotting/EECSignalToBackgroundUnfoldingScale.cxx plotting/EECUnfoldConfiguration.cxx src/ConfigurationCard.cxx src/EECHistograms.cxx $(root-config --cflags --libs) -lEG -o validation/preapproval/evidence_v6_20261115/runtime/standardManager.so
python3 - <<'PY'
import ROOT,json,pathlib,sys
sys.path.insert(0,'validation/run3Unfolding')
from study_root import load_root,sha256
p=pathlib.Path('validation/preapproval/evidence_v6_20261115/runtime')
r=load_root(str(p/'standardManager.so'))
(p/'environment.json').write_text(json.dumps(dict(status='LOAD_AND_DICTIONARY_PASS',root_version=r.gROOT.GetVersion(),setup='/cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh',drawing_sha256=sha256(p/'standardManager.so'),roounfold_path=r.gSystem.DynamicPathName('libRooUnfold'),solver='RooUnfoldBayes',qualification='runtime only; no closure inferred'),indent=2)+'\n')
print((p/'environment.json').read_text())
PY
