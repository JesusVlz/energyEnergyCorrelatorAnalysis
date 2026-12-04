#!/bin/bash
# Existing ROOT unfolding entry point; no source rewriting or scheduler actions.
set -Eeuo pipefail
usage(){
  cat <<'HELP'
Usage: unfoldEnergyEnergyCorrelators.sh INPUT [-o OUTPUT] [-s SPLIT] [-u SYSTEMATIC]
       [-e FAMILY] [-w POWER] [-r RESPONSE] [-i VALIDATED_ITERATIONS]
       [-c CENTRALITY_INDEX] [-t TRACK_THRESHOLD] [-S REPLICA_SEED]
       [-p PRE_SUBTRACT_MODE] [-f HANDLE_FAKES] [-n ALLOW_TAIL_TRUNCATION] [-l LOG]
Legacy defaults are retained. Run-3 requires an explicit response and validated
iterations. Run-3 defaults to tracks >2 GeV; -c selects one centrality channel.
-p: -1 auto (requires verified DATA mixed-cone inputs AND pure-signal response provenance), 1 force pre-subtract, 0 legacy post-subtract.
-f: 0 (default, HandleFakes=false) or 1 (HandleFakes=true).
-n: 0 (default, fail on any negative Raw-B_mix active cell) or 1 (allow documented tail clipping outside <300 GeV, deltaR<=R cone).
Systematics: 0 nominal, 3/4 JES responses, 5 prior response, 8/9 iteration study,
10 coherent response-statistics toy. Run-3 JER 1/2 is deferred by the owner.
EEC_ROOUNFOLD_LIBRARY optionally selects the installed compatible RooUnfold.
HELP
}
[[ $# -gt 0 ]] || { usage; exit 64; }
[[ $1 != -h && $1 != --help ]] || { usage; exit 0; }
original=("$0" "$@")
input=$(realpath -m -- "$1");shift
output=$input split=0 systematic=0 family=0 power=0 response='' iterations=0 centrality=-1 threshold=-1 seed=12345 presub=-1 handlefakes=0 tailtrunc=0 log=''
while getopts ':o:s:u:e:w:r:i:c:t:S:p:f:n:l:' opt; do
 case $opt in
 o) output=$(realpath -m -- "$OPTARG");; s) split=$OPTARG;; u) systematic=$OPTARG;;
 e) family=$OPTARG;; w) power=$OPTARG;; r) response=$(realpath -m -- "$OPTARG");;
 i) iterations=$OPTARG;; c) centrality=$OPTARG;; t) threshold=$OPTARG;; S) seed=$OPTARG;;
 p) presub=$OPTARG;; f) handlefakes=$OPTARG;; n) tailtrunc=$OPTARG;;
 l) log=$(realpath -m -- "$OPTARG");;
 *) echo "Invalid or missing option: -$OPTARG" >&2;exit 64;;
 esac
done
shift "$((OPTIND-1))"
[[ $# == 0 && -r $input && ( -z $response || -r $response ) ]] || { echo 'Unreadable local input/response or extra arguments' >&2;exit 64; }
repo=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
log=${log:-$output.unfold.log}
for artifact in "$log" "$log.meta" "$log.driver.C";do
 [[ $artifact != "$input" && $artifact != "$output" && $artifact != "$response" && $artifact != "$repo/plotting/unfoldEEChistograms.C" ]] || exit 64
done
mkdir -p -- "$(dirname -- "$log")" "$(dirname -- "$output")"
python3 - "$log.driver.C" "$repo" "$input" "$output" "$split" "$systematic" "$family" "$power" "$response" "$iterations" "$seed" "$centrality" "$threshold" "$presub" "$handlefakes" "$tailtrunc" <<'PY'
import json,os,sys
path,repo,data,out,split,syst,family,power,response,iterations,seed,cent,threshold,presub,hf,tailtrunc=sys.argv[1:]
nums=[int(x) for x in (split,syst,family,power,iterations,seed,cent,presub,hf,tailtrunc)]
if any(abs(x)>2147483647 for x in nums) or not 0<=nums[0]<=2 or not 0<=nums[1]<=10 or not 0<=nums[2]<=4 or not 0<=nums[3]<=2 or nums[4]<0 or nums[5]<=0 or nums[6]<-1 or nums[7] not in (-1,0,1) or nums[8] not in (0,1) or nums[9] not in (0,1):
 raise SystemExit('Invalid integer unfolding argument')
t=float(threshold)
if not -1<=t<1000:raise SystemExit('Invalid track threshold')
if bool(response)!=(nums[4]>0):raise SystemExit('Explicit response and positive validated iterations must be supplied together')
q=json.dumps
call='unfoldEEChistograms(%s,%s,%d,%d,%d,%d,%s,%d,%dU,%d,%.17g,%d,%s,%s);'%(q(data),q(out),nums[0],nums[1],nums[2],nums[3],q(response),nums[4],nums[5],nums[6],t,nums[7],'true' if nums[8] else 'false','true' if nums[9] else 'false')
code='''#include <TROOT.h>
#include <TSystem.h>
#include <TInterpreter.h>
#include <TFile.h>
#include <iostream>
{
 try {
  if(gSystem->Load(%s)<0)throw std::runtime_error("Compatible RooUnfold library unavailable");
  Int_t error=0;
  if(gROOT->LoadMacro(%s,&error)<0 || error)throw std::runtime_error("Cannot load unfolding macro");
  gROOT->ProcessLine(%s,&error);
  if(error)throw std::runtime_error("Unfolding interpreter failure");
  TFile check(%s,"READ");
  if(check.IsZombie() || !check.Get("UnfoldingResponse"))throw std::runtime_error("Missing completed unfolding output");
  gSystem->Exit(0);
 }catch(const std::exception& e){std::cerr<<"UNFOLD_FAILURE: "<<e.what()<<std::endl;gSystem->Exit(1);}
}
'''%(q(os.getenv('EEC_ROOUNFOLD_LIBRARY','libRooUnfold')),q(repo+'/plotting/unfoldEEChistograms.C'),q(call),q(out))
open(path,'w').write(code)
PY
{
 printf 'command=';printf '%q ' "${original[@]}";printf '\nroot_command=';printf '%q ' root -l -b -q "$log.driver.C";printf '\n'
 printf 'iterations=%s\nseed=%s\ncentrality=%s\ntrack_threshold=%s\npre_subtract_mode=%s\nhandle_fakes=%s\nallow_tail_truncation=%s\n' "$iterations" "$seed" "$centrality" "$threshold" "$presub" "$handlefakes" "$tailtrunc"
 git -C "$repo" rev-parse HEAD 2>/dev/null || true
 sha256sum -- "$input" "$repo/plotting/unfoldEEChistograms.C" "$repo/plotting/DrawingClasses.so" "$log.driver.C"
 if [[ -n $response ]];then sha256sum -- "$response";fi
} > "$log.meta"
set +e
(cd "$repo" && root -l -b -q "$log.driver.C") 2>&1 | tee "$log"
statuses=("${PIPESTATUS[@]}")
set -e
code=${statuses[0]}
[[ $code != 0 || ${statuses[1]} == 0 ]] || code=${statuses[1]}
printf 'exit_status=%s\n' "$code" >> "$log.meta"
exit "$code"
