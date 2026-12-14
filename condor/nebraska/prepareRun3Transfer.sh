#!/bin/bash
# Build a frozen, explicit transfer bundle. Never contacts a scheduler.
set -Eeuo pipefail
[[ $# == 1 ]] || { echo 'Usage: prepareRun3Transfer.sh NEW_DIRECTORY';exit 64; }
repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd -P)
out=$(realpath -m "$1")
[[ ! -e $out ]] || { echo 'Output already exists';exit 64; }
mkdir -p "$out"
work=$(mktemp -d /tmp/eec-transfer.XXXXXXXX)
trap 'rm -rf -- "$work"' EXIT
root=$work/analysis
mkdir -p "$root/src" "$root/plotting" "$root/condor/nebraska/tests" "$root/cards/R4/preliminary" "$root/validation/run3Workflow" "$root/signalFileList"
cp "$repo/Makefile" "$repo/eecAnalysis.cxx" "$repo/buildMixingLookupTable.cxx" "$repo/eecAnalysis" "$repo/buildMixingLookupTable" "$repo/unfoldEnergyEnergyCorrelators.sh" "$repo/processRun3Channel.sh" "$root/"
cp "$repo"/src/*.h "$repo"/src/*.cxx "$root/src/"
cp "$repo"/plotting/*.h "$repo"/plotting/*.cxx "$repo"/plotting/*.C "$repo/plotting/Makefile" "$root/plotting/"
mkdir -p "$root/plotting/roounfold_compat"
cp "$repo"/plotting/roounfold_compat/* "$root/plotting/roounfold_compat/"
cp "$repo"/condor/nebraska/*.sh "$repo"/condor/nebraska/*.py "$repo"/condor/nebraska/*.C "$repo"/condor/nebraska/*.md "$repo/condor/nebraska/config.example.env" "$root/condor/nebraska/"
cp "$repo"/condor/nebraska/tests/*.sh "$repo"/condor/nebraska/tests/*.py "$root/condor/nebraska/tests/"
cp "$repo"/cards/R4/preliminary/*.input "$root/cards/R4/preliminary/"
cp "$repo"/validation/run3Workflow/*.h "$repo"/validation/run3Workflow/*.C "$repo"/validation/run3Workflow/*.cxx "$repo"/validation/run3Workflow/*.py "$repo"/validation/run3Workflow/*.sh "$root/validation/run3Workflow/"
if [[ -d $repo/validation/run3Workflow/preliminary_delivery ]];then
 mkdir -p "$root/validation/run3Workflow/preliminary_delivery"
 python3 - "$repo/validation/run3Workflow/preliminary_delivery" "$root/validation/run3Workflow/preliminary_delivery" <<'REPORTPY'
from pathlib import Path
import shutil,sys
source,target=map(Path,sys.argv[1:])
for path in source.rglob('*'):
 if path.is_file() and (path.suffix in ('.md','.json','.csv','.txt','.log','.pdf','.root','.sha256','.input','.command') or path.name.endswith(('.json.gz','.tar.gz'))):
  dest=target/path.relative_to(source);dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(path,dest)
REPORTPY
fi
for suite in run3Pairs run3Mixing run3Unfolding;do
 mkdir -p "$root/validation/$suite"
 python3 - "$repo/validation/$suite" "$root/validation/$suite" <<'TESTPY'
from pathlib import Path
import shutil,sys
source,target=map(Path,sys.argv[1:])
for path in source.iterdir():
 if path.is_file() and path.suffix in ('.py','.cxx','.h','.C','.sh','.md'):
  shutil.copy2(path,target/path.name)
for name in ('cards','fixtures','examples','batch'):
 folder=source/name
 if folder.is_dir():
  for path in folder.iterdir():
   if path.is_file() and path.suffix in ('.input','.json','.txt','.py','.cxx','.C','.sh','.md','.csv'):
    (target/name).mkdir(exist_ok=True);shutil.copy2(path,target/name/path.name)
TESTPY
done
mkdir -p "$root/validation/run3Workflow/cards"
cp "$repo"/validation/run3Workflow/cards/*.input "$root/validation/run3Workflow/cards/"
for system in OO pp;do
 python3 "$repo/condor/nebraska/payload_contract.py" "$repo" "$repo/cards/R4/preliminary/${system}_Data_R04_production.input" --files-out "$out/$system-runtime-files.txt" --report "$out/$system-payload.json"
 while IFS= read -r path;do
  mkdir -p "$root/$(dirname "$path")";cp "$repo/$path" "$root/$path"
 done < "$out/$system-runtime-files.txt"
 for fold in all A B;do
  mkdir -p "$root/projected/${system}MC/exported_preliminary/$fold"
  cp "$repo/projected/${system}MC/exported_preliminary/$fold/n1_processed.root" "$root/projected/${system}MC/exported_preliminary/$fold/"
 done
done
python3 - "$repo" "$root" <<'PY'
from pathlib import Path
import hashlib,json,sys
repo,root=map(Path,sys.argv[1:]);report={}
sys.path.insert(0,str(repo/'condor/nebraska'))
from payload_contract import canonical
for system,name in [('OO','OOForestFiles.txt'),('pp','ppData2024ForestFiles.txt')]:
 source=repo/'crab'/name;seen=set();rows=[];duplicates=0
 for line in source.read_text().splitlines():
  value=line.split('#',1)[0].strip()
  if not value:continue
  if value.startswith('/store/'):value='root://xrootd-local.unl.edu:1094/'+value
  key=canonical(value)
  if key in seen:duplicates+=1;continue
  seen.add(key);rows.append(value)
 if not rows:raise SystemExit('Empty signal manifest')
 path=root/'signalFileList'/f'{system}_Nebraska.txt';path.write_text('\n'.join(rows)+'\n')
 report[system]={'source':str(source),'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'files':len(rows),'exact_canonical_duplicates_removed':duplicates,'manifest_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'physical_event_overlap':'NOT_ESTABLISHED_FOR_FULL_MANIFEST; Stage4 checked 1000 identities per system','signal_trigger':8,'certification':'OWNER_CONFIRMED_UPSTREAM_2026-11-26; golden JSON/provenance path not supplied'}
(root/'signalFileList/manifest.json').write_text(json.dumps(report,indent=2)+'\n')
PY
{
 printf 'checkout=%s\n' "$repo";git -C "$repo" rev-parse HEAD;git -C "$repo" status --short
} > "$out/checkout-state.txt"
git -C "$repo" diff -- Makefile src plotting condor/nebraska unfoldEnergyEnergyCorrelators.sh processRun3Channel.sh > "$out/working-source.patch"
cp "$out/checkout-state.txt" "$out/working-source.patch" "$root/"
cp "$out/OO-payload.json" "$out/pp-payload.json" "$root/"
(cd "$work";find analysis -type f -print0 | sort -z | xargs -0 sha256sum > "$out/transfer-files.sha256";tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -czf "$out/eec-run3-transfer.tar.gz" analysis)
(cd "$out";sha256sum eec-run3-transfer.tar.gz transfer-files.sha256 checkout-state.txt > SHA256SUMS)
printf 'Prepared transfer bundle, no jobs submitted: %s\n' "$out/eec-run3-transfer.tar.gz"
