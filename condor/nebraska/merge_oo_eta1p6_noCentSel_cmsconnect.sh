#!/usr/bin/env bash
# Merge completed outputs of nebraska_oo_lowpt05_eta1p6_noCentSel_20261210 (CentralityBinEdges -1 100)
# on CMS Connect (login.uscms.org) using parallel hadd -f -j 8.
set -euo pipefail

CAMPAIGN_DIR="${HOME}/EECFW/campaigns/nebraska_oo_lowpt05_eta1p6_noCentSel_20261210"
MERGE_OUT_DIR="${HOME}/EECFW/merged"
OUT_ROOT="${MERGE_OUT_DIR}/OODATA_lowpt05_eta1p6_noCentSel_merged.root"
OUT_JSON="${MERGE_OUT_DIR}/OODATA_lowpt05_eta1p6_noCentSel_merged.summary.json"

mkdir -p "${MERGE_OUT_DIR}"

set +u
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
cd /cvmfs/cms.cern.ch/el9_amd64_gcc12/cms/cmssw/CMSSW_15_0_11
eval "$(scramv1 runtime -sh)"
set -u

TMP_WORK="$(mktemp -d "${TMPDIR:-/tmp}/merge_oo_nocentsel.XXXXXX")"
trap 'rm -rf "${TMP_WORK}"' EXIT

find "${CAMPAIGN_DIR}" -maxdepth 2 -type f -name 'group_*.root' -size +1024c | sort > "${TMP_WORK}/roots.txt"
N_ROOTS="$(wc -l < "${TMP_WORK}/roots.txt")"
echo "[merge] Found ${N_ROOTS} completed group ROOT files in ${CAMPAIGN_DIR}"
if [[ "${N_ROOTS}" -lt 1 ]]; then
  echo "ERROR: No group ROOT files found to merge!" >&2
  exit 1
fi

split -l 250 -d -a 3 "${TMP_WORK}/roots.txt" "${TMP_WORK}/chunk_"
PARTIALS=()
for chunk in "${TMP_WORK}"/chunk_*; do
  cid="$(basename "${chunk}")"
  pout="${TMP_WORK}/partial_${cid}.root"
  echo "[merge] Merging ${cid} -> ${pout}"
  hadd -f -j 8 "${pout}" $(cat "${chunk}")
  PARTIALS+=("${pout}")
done

echo "[merge] Final merge of ${#PARTIALS[@]} chunks -> ${OUT_ROOT}"
hadd -f -j 8 "${TMP_WORK}/final.root" "${PARTIALS[@]}"
mv -f "${TMP_WORK}/final.root" "${OUT_ROOT}"

SHA="$(sha256sum "${OUT_ROOT}" | awk '{print $1}')"
BYTES="$(stat -c '%s' "${OUT_ROOT}")"
python3 - <<PY
import json
from datetime import datetime, timezone
doc = {
    "campaign": "nebraska_oo_lowpt05_eta1p6_noCentSel_20261210",
    "centrality_bin_edges": "-1 100",
    "merged_groups": int("${N_ROOTS}"),
    "total_groups": 5988,
    "completion_pct": round(100.0 * int("${N_ROOTS}") / 5988.0, 4),
    "merged_root": "${OUT_ROOT}",
    "bytes": int("${BYTES}"),
    "sha256": "${SHA}",
    "merged_utc": datetime.now(timezone.utc).isoformat(),
}
with open("${OUT_JSON}", "w") as f:
    json.dump(doc, f, indent=2)
    f.write("\n")
print(json.dumps(doc, indent=2))
PY
