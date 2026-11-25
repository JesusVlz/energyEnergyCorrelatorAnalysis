#!/bin/bash
set -Eeuo pipefail
[[ $# == 2 && "$1" =~ ^[A-Za-z0-9_]+$ && "$2" =~ ^[a-f0-9]{64}$ ]]
eec_card=$1
eec_sha=$2
eec_scratch=$(pwd -P)
case "$eec_scratch" in /afs/*|/eos/*) exit 64 ;; esac
printf '%s  merge_payload.tar.gz\n' "$eec_sha" | sha256sum -c -
eec_work=$(mktemp -d "$eec_scratch/eec-merge.XXXXXXXX")
tar -xzf merge_payload.tar.gz -C "$eec_work"
export OMP_NUM_THREADS=1
export XRD_REQUESTTIMEOUT=120
export XRD_CONNECTIONWINDOW=60
set +u
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
cd /cvmfs/cms.cern.ch/el9_amd64_gcc12/cms/cmssw/CMSSW_15_0_11
eval "$(scram runtime -sh)"
set -u
cd "$eec_work"
exec python3 mergeRun3MC.py --work-dir "$eec_work" --card "$eec_card"
