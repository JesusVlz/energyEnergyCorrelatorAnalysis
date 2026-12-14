#!/bin/bash
# Three native EECFW runs on precisely one existing MC forest, no submission.
set -Eeuo pipefail
[[ $# == 4 ]] || { echo 'Usage: runBoundedPairCheck.sh OO|pp ONE_FILE_LIST NEW_OUTPUT MAX_EVENTS';exit 64; }
system=$1;input=$(realpath "$2");out=$(realpath -m "$3");events=$4
[[ $out =~ ^/[A-Za-z0-9_./-]+$ ]] && [[ $system == OO || $system == pp ]] && [[ $events =~ ^[1-9][0-9]*$ && $events -le 10000 && ! -e $out ]] || exit 64
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)
mkdir -p "$out"
python3 - "$repo" "$system" "$input" "$out" "$events" <<'PY'
from pathlib import Path
import sys
repo,system,inputs,out,cap=sys.argv[1:];out=Path(out)
lines=[x.split('#',1)[0].strip() for x in Path(inputs).read_text().splitlines() if x.split('#',1)[0].strip()]
if len(lines)!=1:raise SystemExit('Bounded control requires exactly one forest')
(out/'inputs.txt').write_text(lines[0]+'\n')
base=(Path(repo)/'cards/R4/preliminary'/f'{system}_MC_R04_pairOn_validation.input').read_text()
for mode,pair,correlation in [('single',1,0),('pair',0,0),('gen',1,1)]:
 settings={'DisableTrackPairEfficiencyCorrection':str(pair),'McCorrelationType':str(correlation),'BackgroundMethods':'0','MaxEventsPerFile':cap}
 rows=[]
 for line in base.splitlines():
  fields=line.split('#',1)[0].split()
  if fields and fields[0] in settings:rows.append(fields[0]+' '+settings.pop(fields[0]))
  else:rows.append(line)
 rows += [k+' '+v for k,v in settings.items()]
 (out/(mode+'.input')).write_text('\n'.join(rows)+'\n')
PY
ulimit -c 0 # Unsupported input is reported through logs/exit status without a large core dump.
cd "$repo"
for mode in single pair gen;do
 printf '%q ' ./eecAnalysis "$out/inputs.txt" "$out/$mode.input" "$out/$mode.root" 4 true 1 > "$out/$mode.command"
 timeout -k 10 600 ./eecAnalysis "$out/inputs.txt" "$out/$mode.input" "$out/$mode.root" 4 true 1 > "$out/$mode.log" 2>&1
 sha256sum "$out/$mode.input" "$out/$mode.root" > "$out/$mode.sha256"
done
timeout -k 10 180 root -l -b -q "validation/run3Workflow/comparePairCheck.C(\"$out\")" > "$out/comparison.log" 2>&1
printf 'Bounded MC control: %s (independence must be established from training identities)\n' "$out"
