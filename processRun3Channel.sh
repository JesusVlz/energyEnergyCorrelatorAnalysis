#!/bin/bash
# One explicit channel/source; no inferred iteration, background scale or window.
# EVALUATED_BG_FACTORS may be "NONE" (or empty) ONLY when PRE_SUBTRACT_MODE=1.
set -Eeuo pipefail
[[ $# -ge 9 && $# -le 13 ]] || {
  echo 'Usage: processRun3Channel.sh RAW NEW_DIR RESPONSE VALIDATED_ITERATIONS CENTRALITY EVALUATED_BG_FACTORS_OR_NONE POWER NORM_LOW NORM_HIGH [FAMILY=0] [PRE_SUBTRACT_MODE=auto_from_factors] [TRACK_THRESHOLD=2] [ALLOW_TAIL_TRUNCATION=0]' >&2
  exit 64
}
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
raw=$(realpath -m -- "$1")
out=$(realpath -m -- "$2")
response=$(realpath -m -- "$3")
iterations=$4
centrality=$5
factors_arg=$6
power=$7
low=$8
high=$9
family=${10:-0}

if [[ -z $factors_arg || $factors_arg == "NONE" ]]; then
  factors=""
  default_presub=1
else
  factors=$(realpath -m -- "$factors_arg")
  default_presub=0
fi
presub=${11:-$default_presub}
threshold=${12:-2}
allow_tail=${13:-0}

if [[ $presub != "0" && $presub != "1" ]]; then
  echo 'Explicit PRE_SUBTRACT_MODE must be 0 (POST) or 1 (PRE) in processRun3Channel.sh' >&2
  exit 64
fi
if [[ $allow_tail != "0" && $allow_tail != "1" ]]; then
  echo 'Explicit ALLOW_TAIL_TRUNCATION must be 0 (strict) or 1 (outer/overflow tail clipping) in processRun3Channel.sh' >&2
  exit 64
fi
if [[ $presub == "0" && ( -z $factors || ! -r $factors ) ]]; then
  echo 'POST_UNFOLDING_K_SCALED mode requires a readable EVALUATED_BG_FACTORS file' >&2
  exit 64
fi
if [[ $presub == "1" && -n $factors ]]; then
  echo 'PRE_UNFOLDING_MIXED_CONE mode must pass NONE (or "") for EVALUATED_BG_FACTORS' >&2
  exit 64
fi
[[ ! -e $out && -r $raw && -r $response ]] || { echo 'Missing explicit input or output already exists' >&2; exit 64; }
mkdir -p "$out"
json_args(){ python3 - "$@" <<'PY'
import json,sys
# Every type is explicitly chosen by the caller using s: / i: / f: prefixes.
print(json.dumps([x[2:] if x[:2]=='s:' else int(x[2:]) if x[:2]=='i:' else float(x[2:]) for x in sys.argv[1:]],allow_nan=False))
PY
}
args=$(json_args "s:$raw" "s:$out/projected.root" i:67331 "i:$power")
bash "$repo/validation/run3Workflow/runRootMacro.sh" "$repo/plotting/projectEEChistograms.C" projectEEChistograms "$args" "$out/projected.root" "$out/projection.log" "$repo"
bash "$repo/unfoldEnergyEnergyCorrelators.sh" "$out/projected.root" -o "$out/unfolded.root" -r "$response" -i "$iterations" -c "$centrality" -t "$threshold" -w "$power" -e "$family" -p "$presub" -f 0 -n "$allow_tail" -l "$out/unfold.log"
args=$(json_args "s:$out/unfolded.root" "s:$out/final.root" "s:$factors" "f:$low" "f:$high" "i:$family" i:0)
bash "$repo/validation/run3Workflow/runRootMacro.sh" "$repo/plotting/finalizeRun3Preliminary.C" finalizeRun3Preliminary "$args" "$out/final.root" "$out/finalize.log" "$repo"
if [[ -n $factors ]]; then
  sha256sum "$raw" "$response" "$factors" > "$out/inputs.sha256"
else
  sha256sum "$raw" "$response" > "$out/inputs.sha256"
fi
printf 'Saved final channel: %s\n' "$out/final.root"
