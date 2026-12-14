#!/bin/bash
# Turnkey single-SSH launcher to CMS Connect (login.uscms.org):
#   1. Validates / refreshes VOMS proxy -> cmsconnect:~/.credentials/cms.proxy
#   2. Syncs lowpt05 pair tables + cards + Nebraska worker helpers to ~/EECFW/energyEnergyCorrelatorAnalysis
#   3. Cleans old completed outputs in ~/EECFW/{campaigns,merges,pilots} (when queue is empty)
#   4. Streams & submits in strict HTCondor priority order:
#        Step A (priority=10): Nominal OO       (~/EECFW/campaigns/nebraska_oo_lowpt05_eta2p0_cent100_20261205, 5,988 jobs)
#        Step B (priority=5):  Nominal pp ZBias (~/EECFW/campaigns/nebraska_ppZB_lowpt05_eta2p0_20261205,         882 jobs)
#   5. Directly ON CMS Connect: creates ~/EECFW_noPileupFilter/energyEnergyCorrelatorAnalysis,
#      disables OO PileupFilter, compiles eecAnalysis under CMSSW_15_0_11, builds & submits:
#        Step C (priority=0):  OO noPileupFilter (~/EECFW_noPileupFilter/campaigns/nebraska_oo_noPileupFilter_lowpt05_eta2p0_cent100_20261205, 5,988 jobs)
set -Eeuo pipefail

SSH_TARGET="cmsconnect"
LOCAL_BUNDLE_ROOT="/afs/cern.ch/user/j/jvelazqu/EEC_Nebraska_condor/lowpt05_eta2p0_cent100_20261205"
LOCAL_REPO="/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis"
OO_CAMPAIGN="nebraska_oo_lowpt05_eta2p0_cent100_20261205"
PPZB_CAMPAIGN="nebraska_ppZB_lowpt05_eta2p0_20261205"
OONOPU_CAMPAIGN="nebraska_oo_noPileupFilter_lowpt05_eta2p0_cent100_20261205"
CLEANUP_OLD=1
DRY_RUN_ONLY=0
INCLUDE_NOPU=1

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ssh-target) SSH_TARGET="$2"; shift 2 ;;
    --keep-old-outputs) CLEANUP_OLD=0; shift ;;
    --skip-oo-no-pileup) INCLUDE_NOPU=0; shift ;;
    --dry-run-only) DRY_RUN_ONLY=1; shift ;;
    *) echo "Unknown argument: $1" >&2; exit 2 ;;
  esac
done

for dir in "$LOCAL_BUNDLE_ROOT/$OO_CAMPAIGN" "$LOCAL_BUNDLE_ROOT/$PPZB_CAMPAIGN"; do
  if [[ ! -f "$dir/bundle.sha256" || ! -f "$dir/job.sub" ]]; then
    echo "ERROR: Missing prepared campaign bundle at $dir" >&2
    exit 1
  fi
done

if [[ "$CLEANUP_OLD" -eq 1 ]]; then
  for eos_merged in \
    /eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_merged.root \
    /eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_lowpt_merged.root \
    /eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_merged.root \
    /eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_ZeroBiasPlusForward1_lowpt_merged.root; do
    if [[ ! -s "$eos_merged" ]]; then
      echo "ERROR: Missing CERN EOS merged backup $eos_merged; refusing old-output cleanup." >&2
      exit 1
    fi
  done
fi

LOCAL_PROXY_PATH=""
LOCAL_PROXY_LEFT=0
if command -v voms-proxy-info >/dev/null 2>&1; then
  LOCAL_PROXY_PATH=$(voms-proxy-info -path 2>/dev/null || true)
  LOCAL_PROXY_LEFT=$(voms-proxy-info -timeleft 2>/dev/null || echo 0)
  if [[ ! "$LOCAL_PROXY_LEFT" =~ ^[0-9]+$ ]]; then LOCAL_PROXY_LEFT=0; fi
fi
echo "=== [1/6] Local lxplus VOMS proxy timeleft: ${LOCAL_PROXY_LEFT}s (${LOCAL_PROXY_PATH:-none}) ==="
if [[ "$LOCAL_PROXY_LEFT" -gt 0 && "$LOCAL_PROXY_LEFT" -lt 172800 ]]; then
  echo "NOTE: Local VOMS proxy has <48h left ($((LOCAL_PROXY_LEFT/3600))h). Consider renewing to 192h:"
  echo "      voms-proxy-init -voms cms -valid 192:00 && scp \$(voms-proxy-info -path) ${SSH_TARGET}:~/.credentials/cms.proxy"
fi

if [[ -S "/tmp/cmsc-agent.sock" ]]; then
  CTRL_SOCK="/tmp/cmsc-agent.sock"
  OWN_MUX=0
  SSH_MUX=(-o "ControlPath=$CTRL_SOCK")
else
  CTRL_SOCK="/tmp/cmsc-submit-${USER}-$$"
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

echo "=== [2/6] Opening SSH connection to ${SSH_TARGET} (enter passphrase once if prompted) ==="
REMOTE_PROXY_LEFT=$(ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'voms-proxy-info -file "$HOME/.credentials/cms.proxy" -timeleft 2>/dev/null || echo 0')
if [[ ! "$REMOTE_PROXY_LEFT" =~ ^[0-9]+$ ]]; then REMOTE_PROXY_LEFT=0; fi
echo "Remote cmsconnect ~/.credentials/cms.proxy timeleft: ${REMOTE_PROXY_LEFT}s"

if [[ -n "$LOCAL_PROXY_PATH" && -f "$LOCAL_PROXY_PATH" && "$LOCAL_PROXY_LEFT" -gt "$REMOTE_PROXY_LEFT" && "$LOCAL_PROXY_LEFT" -ge 7200 ]]; then
  echo "Uploading fresher local VOMS proxy (${LOCAL_PROXY_LEFT}s) -> ${SSH_TARGET}:~/.credentials/cms.proxy ..."
  ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'mkdir -p "$HOME/.credentials" && chmod 700 "$HOME/.credentials"'
  scp "${SSH_MUX[@]}" -p "$LOCAL_PROXY_PATH" "${SSH_TARGET}:.credentials/cms.proxy"
  ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'chmod 600 "$HOME/.credentials/cms.proxy"'
  REMOTE_PROXY_LEFT=$(ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'voms-proxy-info -file "$HOME/.credentials/cms.proxy" -timeleft 2>/dev/null || echo 0')
fi

if [[ "$REMOTE_PROXY_LEFT" -lt 7200 ]]; then
  echo "ERROR: cmsconnect ~/.credentials/cms.proxy has <2h remaining (${REMOTE_PROXY_LEFT}s)." >&2
  echo "Run: voms-proxy-init -voms cms -valid 192:00   and then re-run this script!" >&2
  exit 1
fi

echo "=== [3/6] Syncing lowpt05 tables + cards + Nebraska helpers to ${SSH_TARGET}:~/EECFW ==="
rsync -avz -e "ssh ${SSH_MUX[*]}" --relative \
  "$LOCAL_REPO/./trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202/" \
  "$LOCAL_REPO/./trackCorrectionTables/pp2024/pair/lowpt_weighted_20261202/" \
  "$LOCAL_REPO/./cards/R4/lowpt_eta2p0_cent100_20261205/" \
  "$LOCAL_REPO/./cardEECOO_lowpt.input" \
  "$LOCAL_REPO/./cardEECpp5v36TeV_ZeroBiasPlusForward1_lowpt.input" \
  "$LOCAL_REPO/./condor/nebraska/payload_contract.py" \
  "$LOCAL_REPO/./condor/nebraska/grouped_lowpt_worker.py" \
  "$LOCAL_REPO/./condor/nebraska/run_grouped_lowpt.sh" \
  "$LOCAL_REPO/./condor/nebraska/preflight_group.C" \
  "$LOCAL_REPO/./condor/nebraska/verify_group_output.C" \
  "$LOCAL_REPO/./condor/nebraska/prepare_cmsconnect_noPileupFilter.py" \
  "${SSH_TARGET}:EECFW/energyEnergyCorrelatorAnalysis/"

if [[ "$CLEANUP_OLD" -eq 1 ]]; then
  ssh "${SSH_MUX[@]}" "$SSH_TARGET" bash -s -- "$OO_CAMPAIGN" "$PPZB_CAMPAIGN" <<'CLEAN_EOF'
set -Eeuo pipefail
oo_keep="$1"
pp_keep="$2"
active_run_idle=$(condor_q "$USER" -constraint 'JobStatus == 1 || JobStatus == 2' -af ClusterId 2>/dev/null | wc -l || echo 0)
if [[ "$active_run_idle" -eq 0 ]]; then
  echo "No running/idle Condor jobs; removing old held Dec 1 clusters (if any) and cleaning old 74 GB outputs ..."
  condor_rm "$USER" -constraint 'JobStatus == 5' >/dev/null 2>&1 || true
  sleep 2
  if [[ -d "$HOME/EECFW/campaigns" ]]; then
    find "$HOME/EECFW/campaigns" -mindepth 1 -maxdepth 1 \
      ! -name "$oo_keep" ! -name "$pp_keep" -exec rm -rf -- {} + || true
    find "$HOME/EECFW/campaigns" -mindepth 1 -maxdepth 1 \
      ! -name "$oo_keep" ! -name "$pp_keep" -exec rm -rf -- {} + || true
  fi
  rm -rf -- "$HOME/EECFW/merges"/* "$HOME/EECFW/merges_lowpt_20261202" "$HOME/EECFW/pilots"/* 2>/dev/null || true
  df -h "$HOME" || true
else
  echo "Skipping old-output cleanup because $active_run_idle Condor job(s) are currently running/idle."
fi
CLEAN_EOF
fi

echo "=== [4/6] Streaming nominal OO (5,988 jobs) and pp ZBias (882 jobs) bundles to ~/EECFW/campaigns ==="
ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'mkdir -p "$HOME/EECFW/campaigns"'
tar -C "$LOCAL_BUNDLE_ROOT" -cf - "$OO_CAMPAIGN" "$PPZB_CAMPAIGN" \
  | ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'tar -C "$HOME/EECFW/campaigns" -xf -'

echo "=== [5/6] Submitting Nominal OO -> pp ZBias, then building & submitting ~/EECFW_noPileupFilter on CMS Connect ==="
ssh "${SSH_MUX[@]}" "$SSH_TARGET" bash -s -- "$OO_CAMPAIGN" "$PPZB_CAMPAIGN" "$OONOPU_CAMPAIGN" "$DRY_RUN_ONLY" "$INCLUDE_NOPU" <<'SUBMIT_EOF'
set -Eeuo pipefail
oo_camp="$1"
pp_camp="$2"
oonopu_camp="$3"
dry_only="$4"
inc_nopu="$5"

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
  job_count=$(wc -l < group-indices.txt)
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

echo ">>> STEP A (priority=10): Submitting ALL Nominal OO jobs in parallel ($oo_camp, 5988 jobs) <<<"
submit_dir "$HOME/EECFW/campaigns/$oo_camp" 5988

echo ">>> STEP B (priority=5): Submitting Nominal pp ZeroBias jobs ($pp_camp, 882 jobs) <<<"
submit_dir "$HOME/EECFW/campaigns/$pp_camp" 882

if [[ "$inc_nopu" -eq 1 ]]; then
  echo ">>> STEP C (priority=0): Preparing ~/EECFW_noPileupFilter ON CMS Connect & submitting $oonopu_camp (5988 jobs) <<<"
  python3 "$HOME/EECFW/energyEnergyCorrelatorAnalysis/condor/nebraska/prepare_cmsconnect_noPileupFilter.py" \
    --src-repo "$HOME/EECFW/energyEnergyCorrelatorAnalysis" \
    --dst-repo "$HOME/EECFW_noPileupFilter/energyEnergyCorrelatorAnalysis" \
    --inputs-gz "$HOME/EECFW/campaigns/$oo_camp/campaign-inputs.txt.gz" \
    --campaign-out "$HOME/EECFW_noPileupFilter/campaigns/$oonopu_camp" \
    --x509-proxy "$HOME/.credentials/cms.proxy" \
    --priority 0
  submit_dir "$HOME/EECFW_noPileupFilter/campaigns/$oonopu_camp" 5988
fi

echo "=== [6/6] Live CMS Connect Condor Queue Summary ==="
condor_q "$USER" -batch || condor_q "$USER"
SUBMIT_EOF

echo "=== DONE: Nominal OO + pp ZBias + CMS Connect EECFW_noPileupFilter OO workflow finished ==="
