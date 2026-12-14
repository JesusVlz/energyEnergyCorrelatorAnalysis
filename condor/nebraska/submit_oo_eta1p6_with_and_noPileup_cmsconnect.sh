#!/bin/bash
# Turnkey single-SSH launcher to CMS Connect (login.uscms.org) for the OO 2025 DATA
# |eta_jet| < 1.6 campaigns (sanitized lowpt05 pair correction table + fixed TrackPairEfficiencyCorrector):
#   1. nebraska_oo_lowpt05_eta1p6_cent100_20261208                 (With PileupFilter,    5,988 jobs, priority=8)
#   2. nebraska_oo_noPileupFilter_lowpt05_eta1p6_cent100_20261208  (Without PileupFilter, 5,988 jobs, priority=5)
# Preserves all currently running ppZB0to16 campaigns untouched!
set -Eeuo pipefail

SSH_TARGET="cmsconnect"
LOCAL_BUNDLE_ROOT="/afs/cern.ch/user/j/jvelazqu/EEC_Nebraska_condor/lowpt05_oo_eta1p6_cent100_20261208"
LOCAL_REPO="/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis"
OO_PU_CAMPAIGN="nebraska_oo_lowpt05_eta1p6_cent100_20261208"
OO_NOPU_CAMPAIGN="nebraska_oo_noPileupFilter_lowpt05_eta1p6_cent100_20261208"
CARD_REL="cards/R4/lowpt_oo_eta1p6_20261208/OO_Data_lowpt05_eta1p6_cent0to100.input"
DRY_RUN_ONLY=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ssh-target) SSH_TARGET="$2"; shift 2 ;;
    --dry-run-only) DRY_RUN_ONLY=1; shift ;;
    *) echo "Unknown argument: $1" >&2; exit 2 ;;
  esac
done

if [[ ! -f "$LOCAL_BUNDLE_ROOT/$OO_PU_CAMPAIGN/bundle.sha256" || ! -f "$LOCAL_BUNDLE_ROOT/$OO_PU_CAMPAIGN/job.sub" ]]; then
  echo "ERROR: Missing prepared OO eta 1.6 bundle at $LOCAL_BUNDLE_ROOT/$OO_PU_CAMPAIGN" >&2
  exit 1
fi

EXPECTED_JOBS=$(wc -l < "$LOCAL_BUNDLE_ROOT/$OO_PU_CAMPAIGN/group-indices.txt" | tr -d ' ')

if [[ -S "/tmp/cmsc-agent.sock" ]]; then
  CTRL_SOCK="/tmp/cmsc-agent.sock"
  OWN_MUX=0
  SSH_MUX=(-o "ControlPath=$CTRL_SOCK")
else
  CTRL_SOCK="/tmp/cmsc-oo-eta1p6-${USER}-$$"
  OWN_MUX=1
  SSH_MUX=(-o ControlMaster=auto -o "ControlPath=$CTRL_SOCK" -o ControlPersist=15m)
fi
cleanup_mux() {
  if [[ "$OWN_MUX" -eq 1 ]]; then
    ssh -o "ControlPath=$CTRL_SOCK" -O exit "$SSH_TARGET" >/dev/null 2>&1 || true
    rm -f "$CTRL_SOCK"
  fi
}
trap cleanup_mux EXIT

echo "=== [1/4] Verifying remote VOMS proxy on ${SSH_TARGET} ==="
REMOTE_PROXY_LEFT=$(ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'voms-proxy-info -file "$HOME/.credentials/cms.proxy" -timeleft 2>/dev/null || echo 0')
echo "Remote cmsconnect ~/.credentials/cms.proxy timeleft: ${REMOTE_PROXY_LEFT}s"
if [[ ! "$REMOTE_PROXY_LEFT" =~ ^[0-9]+$ || "$REMOTE_PROXY_LEFT" -lt 7200 ]]; then
  echo "ERROR: cmsconnect ~/.credentials/cms.proxy has <2h remaining (${REMOTE_PROXY_LEFT}s)." >&2
  exit 1
fi

echo "=== [2/4] Syncing sanitized OO lowpt05 table + OO eta 1.6 card + updated noPileupFilter builder to ${SSH_TARGET}:~/EECFW ==="
rsync -avz --exclude='*.bak.root' -e "ssh ${SSH_MUX[*]}" --relative \
  "$LOCAL_REPO/./src/TrackPairEfficiencyCorrector.cxx" \
  "$LOCAL_REPO/./trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202/" \
  "$LOCAL_REPO/./cards/R4/lowpt_oo_eta1p6_20261208/" \
  "$LOCAL_REPO/./condor/nebraska/payload_contract.py" \
  "$LOCAL_REPO/./condor/nebraska/grouped_lowpt_worker.py" \
  "$LOCAL_REPO/./condor/nebraska/run_grouped_lowpt.sh" \
  "$LOCAL_REPO/./condor/nebraska/preflight_group.C" \
  "$LOCAL_REPO/./condor/nebraska/verify_group_output.C" \
  "$LOCAL_REPO/./condor/nebraska/prepare_cmsconnect_noPileupFilter.py" \
  "${SSH_TARGET}:EECFW/energyEnergyCorrelatorAnalysis/"

echo "=== [3/4] Streaming nominal OO eta 1.6 (${EXPECTED_JOBS} jobs, With PileupFilter) to ~/EECFW/campaigns ==="
ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'mkdir -p "$HOME/EECFW/campaigns" "$HOME/EECFW_noPileupFilter/campaigns"'
tar -C "$LOCAL_BUNDLE_ROOT" -cf - "$OO_PU_CAMPAIGN" \
  | ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'tar -C "$HOME/EECFW/campaigns" -xf -'

echo "=== [4/4] Submitting OO eta 1.6 With PileupFilter, then building & submitting OO eta 1.6 Without PileupFilter on CMS Connect ==="
ssh "${SSH_MUX[@]}" "$SSH_TARGET" bash -s -- "$OO_PU_CAMPAIGN" "$OO_NOPU_CAMPAIGN" "$EXPECTED_JOBS" "$CARD_REL" "$DRY_RUN_ONLY" <<'SUBMIT_EOF'
set -Eeuo pipefail
oo_pu="$1"
oo_nopu="$2"
n_jobs="$3"
card_rel="$4"
dry_only="$5"

export X509_USER_PROXY="$HOME/.credentials/cms.proxy"
voms-proxy-info -file "$X509_USER_PROXY" -exists -valid 2:00

submit_dir() {
  local dir="$1"
  local expected_jobs="$2"
  local camp
  camp=$(basename "$dir")
  cd "$dir"
  mkdir -p logs
  echo "--- Verifying SHA-256 bundle in $dir ---"
  sha256sum -c bundle.sha256
  local job_count
  job_count=$(wc -l < group-indices.txt | tr -d ' ')
  if [[ "$job_count" -ne "$expected_jobs" ]]; then
    echo "ERROR: Expected $expected_jobs group indices in $camp, found $job_count" >&2
    exit 1
  fi

  echo "--- Running native /usr/bin/condor_submit -dry-run on $camp ---"
  /usr/bin/condor_submit -dry-run dryrun.ad -maxjobs 2 -single-cluster job.sub
  rm -f dryrun.ad

  if [[ "$dry_only" -eq 1 ]]; then
    echo "DRY_RUN_ONLY=1: verified $camp ($expected_jobs jobs) without submitting."
    return 0
  fi

  if [[ -f submission.attempted ]]; then
    echo "NOTE: $camp already has submission.attempted ($(cat submission.attempted)); skipping duplicate submit."
    cat submission.receipt || true
    return 0
  fi

  date -u +%FT%TZ > submission.attempted
  cp job.sub submitted.sub
  echo "=== SUBMITTING $camp ($expected_jobs parallel jobs -> T2_US_Nebraska) ==="
  /usr/local/bin/condor_submit submitted.sub 2>&1 | tee submission.receipt
}

echo ">>> STEP A (priority=8): Submitting OO |eta_jet| < 1.6 WITH PileupFilter ($oo_pu, $n_jobs jobs) <<<"
submit_dir "$HOME/EECFW/campaigns/$oo_pu" "$n_jobs"

echo ">>> STEP B (priority=5): Preparing ~/EECFW_noPileupFilter ON CMS Connect & submitting OO |eta_jet| < 1.6 WITHOUT PileupFilter ($oo_nopu, $n_jobs jobs) <<<"
python3 "$HOME/EECFW/energyEnergyCorrelatorAnalysis/condor/nebraska/prepare_cmsconnect_noPileupFilter.py" \
  --src-repo "$HOME/EECFW/energyEnergyCorrelatorAnalysis" \
  --dst-repo "$HOME/EECFW_noPileupFilter/energyEnergyCorrelatorAnalysis" \
  --inputs-gz "$HOME/EECFW/campaigns/$oo_pu/campaign-inputs.txt.gz" \
  --campaign-out "$HOME/EECFW_noPileupFilter/campaigns/$oo_nopu" \
  --x509-proxy "$HOME/.credentials/cms.proxy" \
  --card-rel "$card_rel" \
  --jet-eta "1.6" \
  --batch-name "oo_noPileup_lowpt05_eta1p6" \
  --priority 5
submit_dir "$HOME/EECFW_noPileupFilter/campaigns/$oo_nopu" "$n_jobs"

echo "=== Live CMS Connect Condor Queue Summary ==="
condor_q "$USER" -batch || condor_q "$USER"
SUBMIT_EOF

echo "=== DONE: Both OO |eta_jet| < 1.6 campaigns (With and Without PileupFilter) submitted ==="
