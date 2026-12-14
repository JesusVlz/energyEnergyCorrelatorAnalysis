#!/bin/bash
# Turnkey single-SSH launcher to CMS Connect (login.uscms.org) for the refreshed
# ppRef 2024 ZeroBiasPlusForward0..16 (~106.7k files = 12.06 streams) EECFW campaigns:
#   1. nebraska_ppZB0to16_lowpt05_eta2p0_20261208  (|eta_jet| < 2.0)
#   2. nebraska_ppZB0to16_lowpt05_eta1p6_20261208  (|eta_jet| < 1.6)
set -Eeuo pipefail

SSH_TARGET="cmsconnect"
LOCAL_BUNDLE_ROOT="/afs/cern.ch/user/j/jvelazqu/EEC_Nebraska_condor/lowpt05_ppZB0to16_eta1p6_eta2p0_20261208"
LOCAL_REPO="/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis"
ETA2P0_CAMPAIGN="nebraska_ppZB0to16_lowpt05_eta2p0_20261208"
ETA1P6_CAMPAIGN="nebraska_ppZB0to16_lowpt05_eta1p6_20261208"
CLEANUP_OLD=1
DRY_RUN_ONLY=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --ssh-target) SSH_TARGET="$2"; shift 2 ;;
    --keep-old-outputs) CLEANUP_OLD=0; shift ;;
    --dry-run-only) DRY_RUN_ONLY=1; shift ;;
    *) echo "Unknown argument: $1" >&2; exit 2 ;;
  esac
done

for dir in "$LOCAL_BUNDLE_ROOT/$ETA2P0_CAMPAIGN" "$LOCAL_BUNDLE_ROOT/$ETA1P6_CAMPAIGN"; do
  if [[ ! -f "$dir/bundle.sha256" || ! -f "$dir/job.sub" || ! -f "$dir/group-indices.txt" ]]; then
    echo "ERROR: Missing prepared campaign bundle at $dir" >&2
    exit 1
  fi
done

EXPECTED_JOBS_ETA2P0=$(wc -l < "$LOCAL_BUNDLE_ROOT/$ETA2P0_CAMPAIGN/group-indices.txt" | tr -d ' ')
EXPECTED_JOBS_ETA1P6=$(wc -l < "$LOCAL_BUNDLE_ROOT/$ETA1P6_CAMPAIGN/group-indices.txt" | tr -d ' ')

if [[ "$CLEANUP_OLD" -eq 1 ]]; then
  for eos_merged in \
    /eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_lowpt05_eta2p0_cent100_merged.root \
    /eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_noPileupFilter_lowpt05_eta2p0_cent100_merged.root \
    /eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_ZeroBiasPlusForward1_lowpt05_eta2p0_merged.root; do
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
echo "=== [1/5] Local lxplus VOMS proxy timeleft: ${LOCAL_PROXY_LEFT}s (${LOCAL_PROXY_PATH:-none}) ==="
if [[ "$LOCAL_PROXY_LEFT" -gt 0 && "$LOCAL_PROXY_LEFT" -lt 86400 ]]; then
  echo "NOTE: Local VOMS proxy has <24h left ($((LOCAL_PROXY_LEFT/3600))h). Recommended before multi-hour run:"
  echo "      voms-proxy-init -voms cms -valid 192:00"
fi

if [[ -S "/tmp/cmsc-agent.sock" ]]; then
  CTRL_SOCK="/tmp/cmsc-agent.sock"
  OWN_MUX=0
  SSH_MUX=(-o "ControlPath=$CTRL_SOCK")
else
  CTRL_SOCK="/tmp/cmsc-ppzb0to16-${USER}-$$"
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

echo "=== [2/5] Opening SSH connection to ${SSH_TARGET} (enter passphrase once if prompted) ==="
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

echo "=== [3/5] Syncing sanitized lowpt05 tables + cards + updated Nebraska helpers + 0..16 manifest to ${SSH_TARGET}:~/EECFW ==="
rsync -avz --exclude='*.bak.root' -e "ssh ${SSH_MUX[*]}" --relative \
  "$LOCAL_REPO/./src/TrackPairEfficiencyCorrector.cxx" \
  "$LOCAL_REPO/./trackCorrectionTables/pp2024/pair/lowpt_weighted_20261202/" \
  "$LOCAL_REPO/./cards/R4/lowpt_ppZB0to16_20261208/" \
  "$LOCAL_REPO/./signalFileList/pp_ZeroBiasPlusForward0to16_Nebraska.txt" \
  "$LOCAL_REPO/./signalFileList/pp_ZeroBiasPlusForward0to16_Nebraska.summary.json" \
  "$LOCAL_REPO/./condor/nebraska/payload_contract.py" \
  "$LOCAL_REPO/./condor/nebraska/grouped_lowpt_worker.py" \
  "$LOCAL_REPO/./condor/nebraska/run_grouped_lowpt.sh" \
  "$LOCAL_REPO/./condor/nebraska/preflight_group.C" \
  "$LOCAL_REPO/./condor/nebraska/verify_group_output.C" \
  "${SSH_TARGET}:EECFW/energyEnergyCorrelatorAnalysis/"

if [[ "$CLEANUP_OLD" -eq 1 ]]; then
  ssh "${SSH_MUX[@]}" "$SSH_TARGET" bash -s -- "$ETA2P0_CAMPAIGN" "$ETA1P6_CAMPAIGN" <<'CLEAN_EOF'
set -Eeuo pipefail
keep1="$1"
keep2="$2"
active_run_idle=$(condor_q "$USER" -constraint 'JobStatus == 1 || JobStatus == 2' -af ClusterId 2>/dev/null | wc -l || echo 0)
if [[ "$active_run_idle" -eq 0 ]]; then
  echo "No running/idle Condor jobs; freeing old already-backed-up Dec 5 shard directories on cmsconnect ..."
  condor_rm "$USER" -constraint 'JobStatus == 5' >/dev/null 2>&1 || true
  sleep 1
  if [[ -d "$HOME/EECFW/campaigns" ]]; then
    find "$HOME/EECFW/campaigns" -mindepth 1 -maxdepth 1 \
      ! -name "$keep1" ! -name "$keep2" -exec rm -rf -- {} + || true
  fi
  if [[ -d "$HOME/EECFW_noPileupFilter/campaigns" ]]; then
    rm -rf -- "$HOME/EECFW_noPileupFilter/campaigns"/* || true
  fi
  df -h "$HOME" || true
else
  echo "Skipping old-output cleanup because $active_run_idle Condor job(s) are currently running/idle."
  df -h "$HOME" || true
fi
CLEAN_EOF
fi

echo "=== [4/5] Streaming eta 2.0 (${EXPECTED_JOBS_ETA2P0} jobs) and eta 1.6 (${EXPECTED_JOBS_ETA1P6} jobs) bundles to ~/EECFW/campaigns ==="
ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'mkdir -p "$HOME/EECFW/campaigns"'
tar -C "$LOCAL_BUNDLE_ROOT" -cf - "$ETA2P0_CAMPAIGN" "$ETA1P6_CAMPAIGN" \
  | ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'tar -C "$HOME/EECFW/campaigns" -xf -'

echo "=== [5/5] Verifying and submitting both ppZB0to16 campaigns (eta 2.0 & eta 1.6) on CMS Connect ==="
ssh "${SSH_MUX[@]}" "$SSH_TARGET" bash -s -- "$ETA2P0_CAMPAIGN" "$EXPECTED_JOBS_ETA2P0" "$ETA1P6_CAMPAIGN" "$EXPECTED_JOBS_ETA1P6" "$DRY_RUN_ONLY" <<'SUBMIT_EOF'
set -Eeuo pipefail
c_eta20="$1"
n_eta20="$2"
c_eta16="$3"
n_eta16="$4"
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

echo ">>> STEP A: Submitting ppZB 0..16 |eta_jet| < 2.0 ($c_eta20, $n_eta20 jobs) <<<"
submit_dir "$HOME/EECFW/campaigns/$c_eta20" "$n_eta20"

echo ">>> STEP B: Submitting ppZB 0..16 |eta_jet| < 1.6 ($c_eta16, $n_eta16 jobs) <<<"
submit_dir "$HOME/EECFW/campaigns/$c_eta16" "$n_eta16"

echo "=== Live CMS Connect Condor Queue Summary ==="
condor_q "$USER" -batch || condor_q "$USER"
SUBMIT_EOF

echo "=== DONE: Both ppRef ZeroBiasPlusForward 0..16 campaigns (eta 2.0 & eta 1.6) submitted ==="
