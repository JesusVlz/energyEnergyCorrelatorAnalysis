#!/bin/bash
# Pinned offline runtime required; no forest inputs.
set -Eeuo pipefail
[[ $# == 1 && ! -e $1 ]] || { echo 'Usage: testIterationDiagnostics.sh NEW_LOCAL_OUTPUT' >&2;exit 64; }
out=$(realpath -m "$1");mkdir -p "$out";ulimit -c 0
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P);cd "$repo"
read -r -a flags <<< "$(root-config --cflags)";read -r -a libs <<< "$(root-config --libs)"
view=/cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt
for name in test_iteration_diagnostics test_response_covariance_export;do
 "${CXX:-c++}" "${flags[@]}" -I. -Iplotting/roounfold_compat -I"$view/include" "validation/run3Unfolding/$name.cxx" "${libs[@]}" -L"$view/lib" -lRooUnfold -o "$out/$name"
done
"$out/test_iteration_diagnostics"
"$out/test_response_covariance_export" "$out/export-fixture"
