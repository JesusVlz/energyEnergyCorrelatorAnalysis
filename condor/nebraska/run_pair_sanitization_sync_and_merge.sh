#!/bin/bash
# Sync sanitized lowpt05 pair tables + TrackPairEfficiencyCorrector fix to CMS Connect,
# repair all outlier-contaminated shards across OO_withPU, pp, and OO_noPU, re-merge via hadd -j 8,
# and copy the cleaned merged ROOT + summary JSON files back to CERN EOS.
set -Eeuo pipefail

WS="/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis"
SSH_TARGET="${1:-cmsconnect}"
EOS_OO_DIR="/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA"
EOS_PP_DIR="/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA"

if [[ -S "/tmp/cmsc-agent.sock" ]]; then
  SSH_MUX=(-o "ControlPath=/tmp/cmsc-agent.sock")
else
  SSH_MUX=(-o ControlMaster=auto -o "ControlPath=/tmp/cmsc-san-${USER}-$$" -o ControlPersist=10m)
fi

echo "=== 1. Syncing fixed TrackPairEfficiencyCorrector + sanitized lowpt05 tables to CMS Connect ==="
for REMOTE_REPO in "EECFW/energyEnergyCorrelatorAnalysis" "EECFW_noPileupFilter/energyEnergyCorrelatorAnalysis"; do
  rsync -az -e "ssh ${SSH_MUX[*]}" \
    "$WS/src/TrackPairEfficiencyCorrector.cxx" \
    "${SSH_TARGET}:${REMOTE_REPO}/src/TrackPairEfficiencyCorrector.cxx"
  rsync -az -e "ssh ${SSH_MUX[*]}" \
    "$WS/validation/run3Pairs/pair_counts.py" \
    "${SSH_TARGET}:${REMOTE_REPO}/validation/run3Pairs/pair_counts.py"
  rsync -az --exclude='*.bak.root' -e "ssh ${SSH_MUX[*]}" \
    "$WS/trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202/" \
    "${SSH_TARGET}:${REMOTE_REPO}/trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202/"
  rsync -az --exclude='*.bak.root' -e "ssh ${SSH_MUX[*]}" \
    "$WS/trackCorrectionTables/pp2024/pair/lowpt_weighted_20261202/" \
    "${SSH_TARGET}:${REMOTE_REPO}/trackCorrectionTables/pp2024/pair/lowpt_weighted_20261202/"
done

scp "${SSH_MUX[@]}" \
  "$WS/projected/pairEfficiency/lowpt05_sanitized_transitions.json" \
  "$WS/condor/nebraska/repair_and_remerge_lowpt05_eta2p0_cmsconnect.py" \
  "${SSH_TARGET}:/tmp/"

echo "=== 2. Running shard repair, recompilation, and hadd re-merge on CMS Connect ==="
ssh "${SSH_MUX[@]}" "$SSH_TARGET" \
  'EEC_WORKDIR=$HOME/EECFW/energyEnergyCorrelatorAnalysis bash $HOME/EECFW/energyEnergyCorrelatorAnalysis/condor/nebraska/runtime.sh python3 /tmp/repair_and_remerge_lowpt05_eta2p0_cmsconnect.py'

echo "=== 3. Copying sanitized merged outputs back to CERN EOS ==="
rsync -avz --no-times -e "ssh ${SSH_MUX[*]}" \
  "${SSH_TARGET}:EECFW/merges/lowpt05_eta2p0_cent100_20261205/OODATA_lowpt05_eta2p0_cent100_merged.*" \
  "${SSH_TARGET}:EECFW/merges/lowpt05_eta2p0_cent100_20261205/OODATA_noPileupFilter_lowpt05_eta2p0_cent100_merged.*" \
  "$EOS_OO_DIR/"
rsync -avz --no-times -e "ssh ${SSH_MUX[*]}" \
  "${SSH_TARGET}:EECFW/merges/lowpt05_eta2p0_cent100_20261205/ppDATA_ZeroBiasPlusForward1_lowpt05_eta2p0_merged.*" \
  "$EOS_PP_DIR/"

ls -lh "$EOS_OO_DIR"/OODATA_*lowpt05_eta2p0* "$EOS_PP_DIR"/ppDATA_ZeroBiasPlusForward1_lowpt05_eta2p0_merged.*
