#!/bin/bash
# Serialization/execution only. Physics stays in the existing ROOT macro.
set -Eeuo pipefail
[[ $# == 6 ]] || { echo 'Usage: runRootMacro.sh MACRO FUNCTION JSON_ARGS EXPECTED_OUTPUT LOG REPO';exit 64; }
macro=$1 function=$2 arguments=$3 expected=$4 log=$5 repo=$6
mkdir -p "$(dirname "$log")"
python3 - "$macro" "$function" "$arguments" "$expected" "$log.driver.C" <<'PY'
import json,re,sys
macro,function,args,expected,driver=sys.argv[1:]
if not re.fullmatch(r'[A-Za-z_][A-Za-z0-9_]*',function):raise SystemExit('Invalid ROOT function')
values=json.loads(args)
if not isinstance(values,list) or any(type(v) not in (str,int,float) for v in values):raise SystemExit('Expected scalar JSON arguments')
q=json.dumps
call=function+'('+','.join(q(x,allow_nan=False) for x in values)+');'
source='''#include <TROOT.h>
#include <TSystem.h>
#include <TInterpreter.h>
#include <TFile.h>
#include <iostream>
{
 try{Int_t error=0;if(gROOT->LoadMacro(%s,&error)<0||error)throw std::runtime_error("Macro load failed");gROOT->ProcessLine(%s,&error);if(error)throw std::runtime_error("ROOT interpreter failure");TFile check(%s,"READ");if(check.IsZombie())throw std::runtime_error("Missing ROOT output");gSystem->Exit(0);}
 catch(const std::exception& e){std::cerr<<e.what()<<std::endl;gSystem->Exit(1);}
}
'''%(q(macro),q(call),q(expected))
open(driver,'w').write(source)
PY
(cd "$repo";root -l -b -q "$log.driver.C") 2>&1 | tee "$log"
sha256sum "$expected" "$macro" "$log.driver.C" > "$log.sha256"
