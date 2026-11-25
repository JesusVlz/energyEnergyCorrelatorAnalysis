#!/bin/bash
# Run one frozen R4 MC shard in Condor scratch.
set -Eeuo pipefail
if [[ $# != 3 && $# != 4 && $# != 5 ]]; then
    echo "Usage: $0 CARD_ID SHARD_INDEX PAYLOAD_SHA256 [pilot|production] [ATTEMPT_ID]" >&2
    exit 64
fi
eec_card=$1
eec_shard=$2
eec_sha=$3
[[ "$eec_card" =~ ^[A-Za-z0-9_]+$ && "$eec_shard" =~ ^[0-9]+$ && "$eec_sha" =~ ^[a-f0-9]{64}$ ]]
eec_scratch=$(pwd -P)
case "$eec_scratch" in /afs/*|/eos/*)
    echo "Workers must run in local scratch." >&2; exit 64 ;;
esac
printf '%s  analysis_payload.tar.gz\n' "$eec_sha" | sha256sum -c -
eec_work=$(mktemp -d "$eec_scratch/eec-r4.XXXXXXXX")
tar -xzf analysis_payload.tar.gz -C "$eec_work"
set +u
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
cd /cvmfs/cms.cern.ch/el9_amd64_gcc12/cms/cmssw/CMSSW_15_0_11
eval "$(scram runtime -sh)"
set -u
cd "$eec_work/analysis"
export PYTHONDONTWRITEBYTECODE=1
exec python3 condor/run3_mc_worker.py "$eec_card" "$eec_shard" "$eec_sha" "${4:-historical}" "${5:-legacy}"
