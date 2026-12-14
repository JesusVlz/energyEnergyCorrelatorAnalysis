#!/bin/bash
# One explicit channel/source; no inferred iteration, background scale or window.
set -Eeuo pipefail
[[ $# -ge 9 && $# -le 10 ]] || { echo 'Usage: processRun3Channel.sh RAW NEW_DIR RESPONSE VALIDATED_ITERATIONS CENTRALITY EVALUATED_BG_FACTORS POWER NORM_LOW NORM_HIGH [FAMILY=0]';exit 64; }
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
raw=$(realpath "$1");out=$(realpath -m "$2");response=$(realpath "$3");iterations=$4;centrality=$5;factors=$(realpath "$6");power=$7;low=$8;high=$9;family=${10:-0}
[[ ! -e $out && -r $raw && -r $response && -r $factors ]] || { echo 'Missing explicit input or output already exists' >&2;exit 64; }
mkdir -p "$out"
json_args(){ python3 - "$@" <<'PY'
import json,sys
# Every type is explicitly chosen by the caller using s: / i: / f: prefixes.
print(json.dumps([x[2:] if x[:2]=='s:' else int(x[2:]) if x[:2]=='i:' else float(x[2:]) for x in sys.argv[1:]],allow_nan=False))
PY
}
args=$(json_args "s:$raw" "s:$out/projected.root" i:67331 "i:$power")
bash "$repo/validation/run3Workflow/runRootMacro.sh" "$repo/plotting/projectEEChistograms.C" projectEEChistograms "$args" "$out/projected.root" "$out/projection.log" "$repo"
bash "$repo/unfoldEnergyEnergyCorrelators.sh" "$out/projected.root" -o "$out/unfolded.root" -r "$response" -i "$iterations" -c "$centrality" -t 2 -w "$power" -e "$family" -l "$out/unfold.log"
args=$(json_args "s:$out/unfolded.root" "s:$out/final.root" "s:$factors" "f:$low" "f:$high" "i:$family" i:0)
bash "$repo/validation/run3Workflow/runRootMacro.sh" "$repo/plotting/finalizeRun3Preliminary.C" finalizeRun3Preliminary "$args" "$out/final.root" "$out/finalize.log" "$repo"
sha256sum "$raw" "$response" "$factors" > "$out/inputs.sha256"
printf 'Saved final channel: %s\n' "$out/final.root"
