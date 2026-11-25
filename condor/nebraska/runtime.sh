#!/bin/bash
set -Eeuo pipefail
[[ -r /cvmfs/cms.cern.ch/cmsset_default.sh ]] || { echo RUNTIME_MISSING >&2; exit 70; }
set +u
# shellcheck disable=SC1091
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
cd /cvmfs/cms.cern.ch/el9_amd64_gcc12/cms/cmssw/CMSSW_15_0_11
runtime_setup=$(scram runtime -sh)
eval "$runtime_setup"
set -u
[[ ${CMSSW_VERSION:-} == CMSSW_15_0_11 && $SCRAM_ARCH == el9_amd64_gcc12 ]]
cd "$EEC_WORKDIR"
exec "$@"
