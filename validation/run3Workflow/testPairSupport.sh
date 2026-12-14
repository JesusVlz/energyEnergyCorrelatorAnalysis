#!/bin/bash
# Native reader/export regressions and metadata tests; no forests or scheduler.
set -Eeuo pipefail
[[ $# == 1 ]] || { echo 'Usage: testPairSupport.sh NEW_LOCAL_OUTPUT' >&2; exit 64; }
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)
out=$(realpath -m "$1")
[[ ! -e $out ]] || { echo 'Choose a new output directory' >&2; exit 64; }
mkdir -p "$out"
read -r -a root_cflags <<< "$(root-config --cflags)"
read -r -a root_libs <<< "$(root-config --libs)"
common=(-I"$repo" -I"$repo/validation/run3Workflow" "${root_cflags[@]}")
root-config --version > "$out/root-version.txt"
cd "$repo"
for name in test_pair_table_lineage audit_pair_table_lineage;do
 "${CXX:-c++}" "${common[@]}" "validation/run3Workflow/$name.cxx" "${root_libs[@]}" -o "$out/$name"
done
for name in test_pair_support_masks compare_pair_consumers diagnose_pair_support;do
 "${CXX:-c++}" "${common[@]}" "validation/run3Workflow/$name.cxx" src/TrackPairEfficiencyCorrector.cxx src/BinningCard.cxx "${root_libs[@]}" -o "$out/$name"
done
"$out/test_pair_table_lineage"
"$out/test_pair_support_masks" "$out/fixtures"
python3 validation/run3Workflow/test_pair_training_binding.py
sha256sum src/TrackPairEfficiencyCorrector.{h,cxx} src/BinningCard.{h,cxx} validation/run3Workflow/{PairTableLineage.h,*pair*.cxx,audit_pair_training_binding.py,test_pair_training_binding.py,testPairSupport.sh} > "$out/source-files.sha256"
printf 'PASS pair-support software tests; no physics-closure qualification: %s\n' "$out"
