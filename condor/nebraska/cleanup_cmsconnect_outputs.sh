#!/usr/bin/env bash
# Safely clean up all EECFW campaign/merge/pilot outputs on cmsconnect while
# preserving ~/EECFW/energyEnergyCorrelatorAnalysis, ~/EECFW/deployment-backups,
# and ~/.credentials/cms.proxy.
#
# Options:
#   --dry-run            Connect to cmsconnect and list exact directories/sizes to be removed without deleting.
#   --with-lowpt05-sync  Also deploy & SHA-256 verify the new lowpt05 pair tables + cards in the SAME SSH session (1 passphrase prompt).
set -Eeuo pipefail

DRY_RUN=0
WITH_SYNC=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --dry-run) DRY_RUN=1; shift ;;
    --with-lowpt05-sync) WITH_SYNC=1; shift ;;
    *) break ;;
  esac
done

HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
REPO=$(cd -- "$HERE/../.." && pwd -P)
REMOTE_HOST="${1:-cmsconnect}"

# 1. Local safety gate: verify all 4 merged DATA ROOT files exist & are non-empty on CERN EOS first!
REQUIRED_MERGED=(
  "/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_merged.root"
  "/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA/OODATA_lowpt_merged.root"
  "/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_merged.root"
  "/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA/ppDATA_ZeroBiasPlusForward1_lowpt_merged.root"
)
echo "=== [Local Preflight] Verifying merged DATA ROOT files on CERN EOS ==="
for f in "${REQUIRED_MERGED[@]}"; do
  if [[ ! -s "$f" ]]; then
    echo "ABORT: Missing or empty merged file on CERN EOS: $f" >&2
    exit 1
  fi
  ls -lh "$f"
done

STAGE=$(mktemp -d /tmp/eec-cmsconnect-clean.XXXXXXXX)
trap 'rm -rf -- "$STAGE"' EXIT

if [[ "$WITH_SYNC" -eq 1 ]]; then
  REL_FILES=(
    "trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202/trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root"
    "trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202/manifest.json"
    "trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202/SHA256SUMS"
    "trackCorrectionTables/pp2024/pair/lowpt_weighted_20261202/trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root"
    "trackCorrectionTables/pp2024/pair/lowpt_weighted_20261202/manifest.json"
    "trackCorrectionTables/pp2024/pair/lowpt_weighted_20261202/SHA256SUMS"
    "cardEECOO_lowpt.input"
    "cardEECpp5v36TeV_ZeroBiasPlusForward1_lowpt.input"
    "cards/R4/lowpt_eta2p0_cent100_20261205/OO_Data_lowpt05_eta2p0_cent0to100.input"
    "cards/R4/lowpt_eta2p0_cent100_20261205/pp_Data_ZeroBiasPlusForward1_lowpt05_eta2p0.input"
    "cards/R4/lowpt_eta2p0_cent100_20261205/pp_Data_HardProbes_lowpt05_eta2p0.input"
    "condor/nebraska/payload_contract.py"
  )
  for rel in "${REL_FILES[@]}"; do
    mkdir -p "$STAGE/$(dirname "$rel")"
    cp -p "$REPO/$rel" "$STAGE/$rel"
  done
  (
    cd "$STAGE"
    sha256sum "${REL_FILES[@]}" > LOWPT05_DEPLOY.sha256
    tar --sort=name --owner=0 --group=0 --numeric-owner \
      -czf "$STAGE/payload.tar.gz" LOWPT05_DEPLOY.sha256 "${REL_FILES[@]}"
  )
else
  tar -czf "$STAGE/payload.tar.gz" --files-from /dev/null
fi

REMOTE_CMD='set -Eeuo pipefail
DRY_RUN="$1"
WITH_SYNC="$2"

EECFW_DIR="$HOME/EECFW"
REPO_DIR="$EECFW_DIR/energyEnergyCorrelatorAnalysis"
[[ -d "$EECFW_DIR" ]] || { echo "ERROR: $EECFW_DIR does not exist on $(hostname -f)" >&2; exit 1; }
[[ -d "$REPO_DIR" ]] || { echo "ERROR: $REPO_DIR does not exist on $(hostname -f)" >&2; exit 1; }

# Step A: Optional lowpt05 pair-table sync in the same SSH connection
if [[ "$WITH_SYNC" -eq 1 ]]; then
  echo "=== [CMS Connect] Syncing lowpt05 pair tables & cards into $REPO_DIR ==="
  TMPD=$(mktemp -d /tmp/eec-lowpt05-recv.XXXXXXXX)
  tar -xzf - -C "$TMPD"
  (cd "$TMPD" && sha256sum -c LOWPT05_DEPLOY.sha256 >/dev/null)
  if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "[DRY-RUN] Verified incoming lowpt05 bundle SHA-256:"
    cat "$TMPD/LOWPT05_DEPLOY.sha256"
  else
    TS=$(date -u +%Y%m%d_%H%M%S)
    BACKUP="$EECFW_DIR/deployment-backups/lowpt05_pair_tables_${TS}"
    mkdir -p "$BACKUP"
    while read -r _sha rel; do
      if [[ -f "$REPO_DIR/$rel" ]]; then
        mkdir -p "$BACKUP/$(dirname "$rel")"
        cp -p "$REPO_DIR/$rel" "$BACKUP/$rel"
      fi
      mkdir -p "$REPO_DIR/$(dirname "$rel")"
      cp -p "$TMPD/$rel" "$REPO_DIR/$rel"
    done < "$TMPD/LOWPT05_DEPLOY.sha256"
    cp -p "$TMPD/LOWPT05_DEPLOY.sha256" "$BACKUP/LOWPT05_DEPLOY.sha256"
    (cd "$REPO_DIR" && sha256sum -c "$BACKUP/LOWPT05_DEPLOY.sha256")
    echo "CMSCONNECT_LOWPT05_SYNC_OK"
  fi
  rm -rf -- "$TMPD"
else
  cat >/dev/null
fi

# Step B: Check HTCondor queue before deleting any campaign outputs
echo "=== [CMS Connect] Checking HTCondor queue ==="
if command -v condor_q >/dev/null 2>&1; then
  ACTIVE=$(condor_q "$USER" -const "JobStatus == 1 || JobStatus == 2 || JobStatus == 6" -af ClusterId ProcId 2>/dev/null | wc -l || true)
  HELD=$(condor_q "$USER" -const "JobStatus == 5" -af ClusterId ProcId 2>/dev/null | wc -l || true)
  echo "HTCondor active (idle/running/transferring): $ACTIVE | held: $HELD"
  if [[ "$ACTIVE" -gt 0 ]]; then
    echo "ABORT: $ACTIVE HTCondor job(s) are still idle/running/transferring; refusing to delete outputs." >&2
    condor_q "$USER" -nobatch | head -n 30 >&2 || true
    exit 2
  fi
  if [[ "$HELD" -gt 0 ]]; then
    if [[ "$DRY_RUN" -eq 1 ]]; then
      echo "[DRY-RUN] Would remove $HELD leftover held HTCondor job(s) via condor_rm $USER before removing campaign directories."
    else
      echo "Removing $HELD leftover held HTCondor job(s) before deleting campaign directories..."
      condor_rm "$USER" || true
    fi
  fi
fi

echo "=== [CMS Connect] Disk usage BEFORE cleanup ==="
df -h "$HOME" || true
du -sh "$EECFW_DIR"/* 2>/dev/null || true

# Step C: Enumerate all output directories inside ~/EECFW (protecting ONLY energyEnergyCorrelatorAnalysis & deployment-backups)
TARGETS=()
shopt -s nullglob dotglob
for item in "$EECFW_DIR"/*; do
  base=$(basename "$item")
  case "$base" in
    .|..|energyEnergyCorrelatorAnalysis|deployment-backups)
      continue
      ;;
    *)
      TARGETS+=("$item")
      ;;
  esac
done
if [[ -d "$REPO_DIR/output" ]]; then
  for out_item in "$REPO_DIR/output"/*; do
    [[ -e "$out_item" ]] && TARGETS+=("$out_item")
  done
fi
shopt -u nullglob dotglob

if [[ "${#TARGETS[@]}" -eq 0 ]]; then
  echo "Nothing to clean — ~/EECFW outputs are already empty."
else
  echo "=== [CMS Connect] Output targets (${#TARGETS[@]}) ==="
  printf "  %s\n" "${TARGETS[@]}"
  if [[ "$DRY_RUN" -eq 1 ]]; then
    echo "[DRY-RUN] No files deleted."
  else
    echo "Deleting ${#TARGETS[@]} output path(s)..."
    rm -rf -- "${TARGETS[@]}"
    echo "=== [CMS Connect] Disk usage AFTER cleanup ==="
    df -h "$HOME" || true
    du -sh "$EECFW_DIR"/* 2>/dev/null || true
    echo "CMSCONNECT_CLEANUP_OK"
  fi
fi
'

echo "=== Connecting to ${REMOTE_HOST} (dry_run=${DRY_RUN}, with_lowpt05_sync=${WITH_SYNC}) ==="
ssh "$REMOTE_HOST" bash -c "$REMOTE_CMD" _ "$DRY_RUN" "$WITH_SYNC" < "$STAGE/payload.tar.gz"
