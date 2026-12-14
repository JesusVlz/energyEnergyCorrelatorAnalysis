#!/bin/bash
# Standalone launcher to create ~/EECFW_noPileupFilter/energyEnergyCorrelatorAnalysis
# directly ON CMS Connect (disabling OO PileupFilter, compiling eecAnalysis under CMSSW_15_0_11)
# and submit nebraska_oo_noPileupFilter_lowpt05_eta2p0_cent100_20261205 (5,988 parallel jobs),
# without touching or re-submitting any nominal OO or pp ZeroBias campaigns.
set -Eeuo pipefail

SSH_TARGET="${1:-cmsconnect}"
LOCAL_BUNDLE_ROOT="/afs/cern.ch/user/j/jvelazqu/EEC_Nebraska_condor/lowpt05_eta2p0_cent100_20261205"
LOCAL_REPO="/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis"
OO_CAMPAIGN="nebraska_oo_lowpt05_eta2p0_cent100_20261205"
OONOPU_CAMPAIGN="nebraska_oo_noPileupFilter_lowpt05_eta2p0_cent100_20261205"

if [[ -S "/tmp/cmsc-agent.sock" ]]; then
  CTRL_SOCK="/tmp/cmsc-agent.sock"
  OWN_MUX=0
  SSH_MUX=(-o "ControlPath=$CTRL_SOCK")
else
  CTRL_SOCK="/tmp/cmsc-nopu-${USER}-$$"
  OWN_MUX=1
  SSH_MUX=(-o ControlMaster=auto -o "ControlPath=$CTRL_SOCK" -o ControlPersist=10m)
fi
cleanup_mux() {
  if [[ "$OWN_MUX" -eq 1 ]]; then
    ssh -o "ControlPath=$CTRL_SOCK" -O exit "$SSH_TARGET" >/dev/null 2>&1 || true
    rm -f "$CTRL_SOCK"
  fi
}
trap cleanup_mux EXIT

LOCAL_PROXY_PATH=$(voms-proxy-info -path 2>/dev/null || true)
LOCAL_PROXY_LEFT=$(voms-proxy-info -timeleft 2>/dev/null || echo 0)
if [[ ! "$LOCAL_PROXY_LEFT" =~ ^[0-9]+$ ]]; then LOCAL_PROXY_LEFT=0; fi
REMOTE_PROXY_LEFT=$(ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'voms-proxy-info -file "$HOME/.credentials/cms.proxy" -timeleft 2>/dev/null || echo 0')
if [[ ! "$REMOTE_PROXY_LEFT" =~ ^[0-9]+$ ]]; then REMOTE_PROXY_LEFT=0; fi

if [[ -n "$LOCAL_PROXY_PATH" && -f "$LOCAL_PROXY_PATH" && "$LOCAL_PROXY_LEFT" -gt "$REMOTE_PROXY_LEFT" && "$LOCAL_PROXY_LEFT" -ge 7200 ]]; then
  ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'mkdir -p "$HOME/.credentials" && chmod 700 "$HOME/.credentials"'
  scp "${SSH_MUX[@]}" -p "$LOCAL_PROXY_PATH" "${SSH_TARGET}:.credentials/cms.proxy"
  ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'chmod 600 "$HOME/.credentials/cms.proxy"'
fi

echo "=== Syncing updated helpers + lowpt05 tables to ${SSH_TARGET}:~/EECFW ==="
rsync -avz -e "ssh ${SSH_MUX[*]}" --relative \
  "$LOCAL_REPO/./trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202/" \
  "$LOCAL_REPO/./cards/R4/lowpt_eta2p0_cent100_20261205/" \
  "$LOCAL_REPO/./cardEECOO_lowpt.input" \
  "$LOCAL_REPO/./condor/nebraska/payload_contract.py" \
  "$LOCAL_REPO/./condor/nebraska/grouped_lowpt_worker.py" \
  "$LOCAL_REPO/./condor/nebraska/run_grouped_lowpt.sh" \
  "$LOCAL_REPO/./condor/nebraska/preflight_group.C" \
  "$LOCAL_REPO/./condor/nebraska/verify_group_output.C" \
  "$LOCAL_REPO/./condor/nebraska/prepare_cmsconnect_noPileupFilter.py" \
  "${SSH_TARGET}:EECFW/energyEnergyCorrelatorAnalysis/"

ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'mkdir -p "$HOME/EECFW_noPileupFilter/campaigns"'
scp "${SSH_MUX[@]}" \
  "$LOCAL_BUNDLE_ROOT/$OO_CAMPAIGN/campaign-inputs.txt.gz" \
  "${SSH_TARGET}:EECFW_noPileupFilter/campaigns/oo-campaign-inputs.txt.gz"

echo "=== Building ~/EECFW_noPileupFilter ON CMS Connect & submitting $OONOPU_CAMPAIGN (5,988 jobs) ==="
ssh "${SSH_MUX[@]}" "$SSH_TARGET" bash -s -- "$OONOPU_CAMPAIGN" <<'EOF'
set -Eeuo pipefail
camp="$1"
export X509_USER_PROXY="$HOME/.credentials/cms.proxy"
voms-proxy-info -file "$X509_USER_PROXY" -exists -valid 2:00

python3 "$HOME/EECFW/energyEnergyCorrelatorAnalysis/condor/nebraska/prepare_cmsconnect_noPileupFilter.py" \
  --src-repo "$HOME/EECFW/energyEnergyCorrelatorAnalysis" \
  --dst-repo "$HOME/EECFW_noPileupFilter/energyEnergyCorrelatorAnalysis" \
  --inputs-gz "$HOME/EECFW_noPileupFilter/campaigns/oo-campaign-inputs.txt.gz" \
  --campaign-out "$HOME/EECFW_noPileupFilter/campaigns/$camp" \
  --x509-proxy "$HOME/.credentials/cms.proxy" \
  --priority 0

cd "$HOME/EECFW_noPileupFilter/campaigns/$camp"
mkdir -p logs
sha256sum -c bundle.sha256
/usr/bin/condor_submit -dry-run dryrun.ad -maxjobs 2 -single-cluster job.sub
rm -f dryrun.ad
if [[ -f submission.attempted ]]; then
  echo "NOTE: $camp already submitted ($(cat submission.attempted)); skipping duplicate submit."
  cat submission.receipt || true
else
  date -u +%FT%TZ > submission.attempted
  cp job.sub submitted.sub
  /usr/local/bin/condor_submit submitted.sub 2>&1 | tee submission.receipt
fi
condor_q "$USER" -batch || condor_q "$USER"
EOF
