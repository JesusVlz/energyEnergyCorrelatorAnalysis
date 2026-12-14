#!/usr/bin/env bash
# Atomically deploy and SHA-256 verify the lowpt05 (12 x 11 x 32) OO & ppRef
# track-pair efficiency tables, updated low-pT cards, and payload_contract.py
# to cmsconnect:EECFW/energyEnergyCorrelatorAnalysis over a single SSH stream.
set -Eeuo pipefail

DRY_RUN=0
if [[ "${1:-}" == "--dry-run" ]]; then
  DRY_RUN=1
  shift
fi

HERE=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
REPO=$(cd -- "$HERE/../.." && pwd -P)
REMOTE_HOST="${1:-cmsconnect}"
REMOTE_REPO="${2:-EECFW/energyEnergyCorrelatorAnalysis}"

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

STAGE=$(mktemp -d /tmp/eec-cmsconnect-lowpt05.XXXXXXXX)
trap 'rm -rf -- "$STAGE"' EXIT

for rel in "${REL_FILES[@]}"; do
  src="$REPO/$rel"
  [[ -s "$src" ]] || { echo "ERROR: Missing local file: $src" >&2; exit 1; }
  mkdir -p "$STAGE/$(dirname "$rel")"
  cp -p "$src" "$STAGE/$rel"
done

(
  cd "$STAGE"
  sha256sum "${REL_FILES[@]}" > LOWPT05_DEPLOY.sha256
  sha256sum -c LOWPT05_DEPLOY.sha256 >/dev/null
  tar --sort=name --owner=0 --group=0 --numeric-owner \
    -czf "$STAGE/lowpt05_pair_bundle.tar.gz" LOWPT05_DEPLOY.sha256 "${REL_FILES[@]}"
)

echo "Local bundle verified ($(stat -c '%s' "$STAGE/lowpt05_pair_bundle.tar.gz") bytes, ${#REL_FILES[@]} files)."
if [[ "$DRY_RUN" -eq 1 ]]; then
  cat "$STAGE/LOWPT05_DEPLOY.sha256"
  echo "DRY_RUN_OK"
  exit 0
fi

REMOTE_CMD='set -Eeuo pipefail
REMOTE_REPO="$1"
TS=$(date -u +%Y%m%d_%H%M%S)
TARGET="$HOME/$REMOTE_REPO"
BACKUP="$HOME/EECFW/deployment-backups/lowpt05_pair_tables_${TS}"
[[ -d "$TARGET" ]] || { echo "ERROR: Remote repo not found: $TARGET" >&2; exit 1; }
TMPD=$(mktemp -d /tmp/eec-lowpt05-recv.XXXXXXXX)
trap "rm -rf -- \"$TMPD\"" EXIT
tar -xzf - -C "$TMPD"
(cd "$TMPD" && sha256sum -c LOWPT05_DEPLOY.sha256 >/dev/null)
mkdir -p "$BACKUP"
while read -r _sha rel; do
  if [[ -f "$TARGET/$rel" ]]; then
    mkdir -p "$BACKUP/$(dirname "$rel")"
    cp -p "$TARGET/$rel" "$BACKUP/$rel"
  fi
  mkdir -p "$TARGET/$(dirname "$rel")"
  cp -p "$TMPD/$rel" "$TARGET/$rel"
done < "$TMPD/LOWPT05_DEPLOY.sha256"
cp -p "$TMPD/LOWPT05_DEPLOY.sha256" "$BACKUP/LOWPT05_DEPLOY.sha256"
(cd "$TARGET" && sha256sum -c "$BACKUP/LOWPT05_DEPLOY.sha256")
echo "CMSCONNECT_LOWPT05_SYNC_OK target=$TARGET backup=$BACKUP"
'

echo "Streaming to ${REMOTE_HOST}:~/${REMOTE_REPO} ..."
ssh "$REMOTE_HOST" bash -c "$REMOTE_CMD" _ "$REMOTE_REPO" < "$STAGE/lowpt05_pair_bundle.tar.gz"
