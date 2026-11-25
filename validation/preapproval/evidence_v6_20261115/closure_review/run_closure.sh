#!/bin/bash
set -eo pipefail
sha256sum -c closure_payload.tar.gz.sha256
tar -xzf closure_payload.tar.gz
cd analysis
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh
export ROOT_INCLUDE_PATH="$PWD/runtime/RooUnfold305_templates:$ROOT_INCLUDE_PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
set -u
python3 - <<'VERIFY'
import hashlib,json,pathlib
for name,digest in json.loads(pathlib.Path('payload_files.json').read_text()).items():
 assert hashlib.sha256(pathlib.Path(name).read_bytes()).hexdigest()==digest,name
VERIFY
set +e
python3 validation/run3Unfolding/run3_study.py scan --manifest channels.json --output scan_results --drawing-library runtime/standardManager.so > scan.log 2>&1
scan_rc=$?
root -l -b -q -e 'gSystem->Load("runtime/standardManager.so");gSystem->Load("libRooUnfold");' runJetPt.C > jet_pt.log 2>&1
jet_rc=$?
python3 render.py > render.log 2>&1
render_rc=$?
set -e
printf '%s %s %s\n' "$scan_rc" "$jet_rc" "$render_rc" > exit_codes.txt
mkdir -p jet_pt closure_figures
tar -czf closure_results.tar.gz scan_results jet_pt closure_figures scan.log jet_pt.log render.log exit_codes.txt channels.json input_origins.json payload_files.json evidence
python3 - <<'RECEIPT'
import pathlib,hashlib,json,datetime,csv
p=pathlib.Path('closure_results.tar.gz')
r=dict(status='EXECUTED_DIAGNOSTIC',exit_codes=list(map(int,pathlib.Path('exit_codes.txt').read_text().split())),artifact_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),artifact_bytes=p.stat().st_size,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),channels=list(csv.DictReader(open('scan_results/channel_status.csv'))),qualification='NOT_PHYSICS_QUALIFIED')
pathlib.Path('../review_receipt.json').write_text(json.dumps(r,indent=2)+'\n')
RECEIPT
xrdfs root://eoscms.cern.ch mkdir -p /eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/PreapprovalV6_ppNoID_20261115_v2/review/screenshot_closure_01
xrdcp --nopbar --cksum adler32 --posc closure_results.tar.gz root://eoscms.cern.ch//eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/PreapprovalV6_ppNoID_20261115_v2/review/screenshot_closure_01/closure_results.tar.gz
xrdcp --nopbar --cksum adler32 --posc ../review_receipt.json root://eoscms.cern.ch//eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/PreapprovalV6_ppNoID_20261115_v2/review/screenshot_closure_01/review_receipt.json
