#!/bin/bash
# Run under validation/run3Workflow/offline_runtime.sh. Reads saved projections only.
set -Eeuo pipefail
[[ $# -ge 2 && $# -le 4 ]] || { echo 'Usage: runIterationStudy.sh NEW_OUTPUT MAX_ITERATIONS [MIN_ITERATION=1] [all|OO_0_30|OO_30_50|OO_50_90|pp]' >&2;exit 64; }
out=$(realpath -m "$1");maximum=$2;minimum=${3:-1};channel=${4:-all}
[[ $out =~ ^/[A-Za-z0-9_./-]+$ && $maximum =~ ^[0-9]+$ && $minimum =~ ^[0-9]+$ && $maximum -le 60 && $minimum -ge 1 && $minimum -lt $maximum && ! -e $out ]] || exit 64
[[ $channel == all || $channel == OO_0_30 || $channel == OO_30_50 || $channel == OO_50_90 || $channel == pp ]] || exit 64
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)
mkdir -p "$out";cd "$repo";ulimit -c 0
for name in OO_0_30 OO_30_50 OO_50_90 pp;do
 [[ $channel == all || $channel == "$name" ]] || continue
 case "$name" in OO_0_30) low=0;high=30;;OO_30_50) low=30;high=50;;OO_50_90) low=50;high=90;;pp) low=-1;high=100;;esac
 if [[ $name == pp ]];then
  source=projected/ppMC/exported_preliminary;fallback=projected/ppMC/partial/ppRef_MC_inclusive_truthGuard5/projections
 else
  source=projected/OOMC/exported_preliminary_covariance_v2;fallback=projected/OOMC/partial/OO_MC_split_truthGuard5/projections
 fi
 [[ -f $source/A/n1_processed.root && -f $source/B/n1_processed.root ]] || source=$fallback
 args=$(python3 - "$source" "$out/$name" "$low" "$high" "$maximum" "$minimum" <<'PY'
import json,sys
source,out,low,high,maximum,minimum=sys.argv[1:]
print(json.dumps([source+'/A/n1_processed.root',source+'/B/n1_processed.root',out,int(low),int(high),int(maximum),4,27,2,int(minimum)]))
PY
)
 timeout -k 10 1200 bash validation/run3Workflow/runRootMacro.sh plotting/scanRun3UnfoldingIterations.C scanRun3UnfoldingIterations "$args" "$out/$name/scan.root" "$out/$name.log" "$repo"
 draw_args=$(python3 - "$out/$name" "$name" <<'PY'
import json,sys
label='ppRef' if sys.argv[2]=='pp' else sys.argv[2].replace('_',' ')
print(json.dumps([sys.argv[1],label+'; n=1; track pT>2 GeV']))
PY
)
 timeout -k 10 180 bash validation/run3Workflow/runRootMacro.sh plotting/drawRun3IterationScan.C drawRun3IterationScan "$draw_args" "$out/$name/iteration_metrics.root" "$out/$name-draw.log" "$repo"
done
printf 'Saved native iteration diagnostics, no forests or scheduler: %s\n' "$out"
