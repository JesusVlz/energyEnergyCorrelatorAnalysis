#!/bin/bash
# Run inside a fresh extracted prepare.sh payload. No scheduler is invoked.
set -Eeuo pipefail
umask 077
if [[ $# != 2 || ! $1 =~ ^trackCorrectionTables/[A-Za-z0-9_./-]+\.root$ || $1 == *..* || ! $2 =~ ^[a-f0-9]{64}$ ]]; then
    echo 'Usage: bash run_direct_pilot.sh PAIR_RELATIVE_PATH PAIR_SHA256' >&2
    exit 64
fi
export EEC_DIRECT_PAIR_PATH=$1 EEC_DIRECT_PAIR_SHA256=$2
export EEC_WORKDIR=$(pwd -P)
[[ ! -e direct-pilot && ! -e histograms.partial.root && ! -e signal_ids.tsv ]] || {
    echo 'Use a fresh extracted payload: output or signal identities already exist.' >&2; exit 64;
}
mkdir direct-pilot
state=STARTING
export EEC_DIRECT_STARTED_UTC=$(date -u +%FT%TZ)
export EEC_DIRECT_HOSTNAME=$(hostname -f)
export EEC_DIRECT_REPORT="$EEC_WORKDIR/direct-pilot/output-qc.json"
write_status() {
    python3 - "$state" "$1" <<'PY'
import json, os, sys
from pathlib import Path
p = Path('direct-pilot/status.json')
d = dict(execution_mode='direct_single_forest', hostname=os.environ['EEC_DIRECT_HOSTNAME'],
         started_utc=os.environ['EEC_DIRECT_STARTED_UTC'], stage=sys.argv[1], exit_code=int(sys.argv[2]),
         status='SUCCESS' if sys.argv[1] == 'SUCCESS' else ('RUNNING' if sys.argv[2] == '-1' else 'FAIL'))
t = p.with_suffix('.json.tmp')
t.write_text(json.dumps(d, indent=2) + '\n'); t.replace(p)
PY
}
finish() {
    code=$?
    trap - EXIT
    write_status "$code" || true
    python3 - "$state" "$code" <<'PY' || true
import datetime, hashlib, json, os, sys
from pathlib import Path
names = ['SHA256SUMS', 'card.input', 'inputs.txt', 'eecAnalysis', 'runtime.sh',
         'run_direct_pilot.sh', 'check_direct_pilot.C', 'probe_forest.C',
         'check_mixing_output.C', 'check_mixing_pilot.py', 'payload_contract.py',
         'payload-contract.json', 'signal_ids.tsv', 'mixing-histograms.json',
         os.environ['EEC_DIRECT_PAIR_PATH'], 'histograms.partial.root',
         'direct-pilot/histograms.root', 'direct-pilot/preflight.json',
         'direct-pilot/probe.txt', 'direct-pilot/runtime.txt', 'direct-pilot/analysis.txt',
         'direct-pilot/payload-check.txt', 'direct-pilot/table-check-before.txt',
         'direct-pilot/table-check-after.txt', 'direct-pilot/mixing-qc.json',
         'direct-pilot/mixing-qc.log', 'direct-pilot/output-check.txt',
         'direct-pilot/mixing-output-check.txt', 'direct-pilot/output-qc.log',
         'direct-pilot/output-qc.json', 'direct-pilot/status.json']
files = {}
for name in names:
    p = Path(name)
    if p.is_file():
        h = hashlib.sha256()
        with p.open('rb') as f:
            for b in iter(lambda: f.read(1024 * 1024), b''):
                h.update(b)
        files[name] = dict(bytes=p.stat().st_size, sha256=h.hexdigest())
d = dict(execution_mode='direct_single_forest', hostname=os.environ['EEC_DIRECT_HOSTNAME'],
         started_utc=os.environ['EEC_DIRECT_STARTED_UTC'],
         finished_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
         stage=sys.argv[1], exit_code=int(sys.argv[2]),
         pair_path=os.environ['EEC_DIRECT_PAIR_PATH'],
         expected_pair_sha256=os.environ['EEC_DIRECT_PAIR_SHA256'],
         physics_closure='NOT_ASSESSED_BY_THIS_EXECUTION_CHECK', files=files)
p = Path('direct-pilot/manifest.json'); t = p.with_suffix('.json.tmp')
t.write_text(json.dumps(d, indent=2, allow_nan=False) + '\n'); t.replace(p)
PY
    exit "$code"
}
trap finish EXIT
write_status -1
state=PAYLOAD_INVALID
for file in SHA256SUMS eecAnalysis runtime.sh card.input inputs.txt timeout-seconds.txt probe_forest.C check_direct_pilot.C payload-contract.json payload_contract.py check_mixing_pilot.py check_mixing_output.C; do
    [[ -s $file ]] || { echo "Missing payload component: $file" >&2; exit 64; }
done
sha256sum -c SHA256SUMS > direct-pilot/payload-check.txt 2>&1
printf '%s  %s\n' "$EEC_DIRECT_PAIR_SHA256" "$EEC_DIRECT_PAIR_PATH" | sha256sum -c - > direct-pilot/table-check-before.txt 2>&1
python3 - <<'PY'
import json, os
from pathlib import Path
from payload_contract import card_values, urls
c = card_values(Path('card.input'))
expected = dict(DataType='9', McCorrelationType='0', MinJetPtCut='40', MaxJetPtCut='200',
                JetPtBinEdgesEEC='40 80 120 160 200', FirstUnfoldedJetPtBin='0',
                LastUnfoldedJetPtBin='3', MinPairTrackPt='2', MaxEventsPerFile='0',
                DisableTrackPairEfficiencyCorrection='0', Run3TrackSelection='Nominal',
                Run3TrackPairCorrectionFile=os.environ['EEC_DIRECT_PAIR_PATH'])
for key, value in expected.items():
    if c.get(key) != value:
        raise ValueError(f'Unexpected card {key}: {c.get(key)!r}; required {value!r}')
if c.get('OOClosurePilot', '0') != '0':
    raise ValueError('Use ordinary RecoReco; OOClosurePilot disables the correction')
lines = Path('inputs.txt').read_text().splitlines()
if len(lines) != 1 or not lines[0] or lines[0] != lines[0].strip() or len(urls('inputs.txt')) != 1:
    raise ValueError('Exactly one qualified, unmodified Nebraska forest URL is required')
contract = json.loads(Path('payload-contract.json').read_text())
if contract.get('data_type') != 9 or contract.get('background_methods') != int(c['BackgroundMethods']):
    raise ValueError('Prepared payload contract differs from active OO card')
if contract.get('sha256', {}).get(os.environ['EEC_DIRECT_PAIR_PATH']) != os.environ['EEC_DIRECT_PAIR_SHA256']:
    raise ValueError('Prepared contract differs from requested pair payload SHA256')
Path('direct-pilot/preflight.json').write_text(json.dumps(dict(status='PASS',
    execution_mode='direct_single_forest', hostname=os.environ['EEC_DIRECT_HOSTNAME'],
    input_url=lines[0], required_card=expected, background_methods=int(c['BackgroundMethods']),
    min_jet_pt_boundary='40 GeV accepted; jets below 40 rejected',
    max_jet_pt_boundary='exactly 200 GeV accepted but histogram overflow'), indent=2) + '\n')
PY
if [[ -z ${X509_USER_PROXY:-} && -r $HOME/.credentials/cms.proxy ]]; then
    export X509_USER_PROXY="$HOME/.credentials/cms.proxy"
fi
if [[ -n ${X509_USER_PROXY:-} ]]; then
    [[ -r $X509_USER_PROXY ]] || { echo 'Configured X509_USER_PROXY is unreadable' >&2; exit 67; }
fi
state=RUNTIME_FAILED
write_status -1
timeout -k 10 120 bash runtime.sh bash -c 'set -e; printf "CMSSW=%s\nSCRAM_ARCH=%s\n" "$CMSSW_VERSION" "$SCRAM_ARCH"; root-config --version; g++ --version; ldd ./eecAnalysis' > direct-pilot/runtime.txt 2>&1
if grep -q 'not found' direct-pilot/runtime.txt; then exit 70; fi
export XRD_CONNECTIONWINDOW=30 XRD_REQUESTTIMEOUT=30 XRD_STREAMTIMEOUT=30 XRD_REDIRECTLIMIT=4
state=FOREST_PROBE_FAILED
write_status -1
timeout -k 10 600 bash runtime.sh root -l -b -q 'probe_forest.C(false)' > direct-pilot/probe.txt 2>&1
EEC_DIRECT_FOREST_ENTRIES=$(python3 - <<'PY'
import re
from pathlib import Path
text = Path('direct-pilot/probe.txt').read_text()
counts = [int(x) for x in re.findall(r'^READ_ONE_ENTRY .* entries=(\d+)$', text, re.M)]
exported = re.findall(r'^SIGNAL_IDENTITIES_EXPORTED count=(\d+)$', text, re.M)
if len(counts) != 5 or len(set(counts)) != 1 or counts[0] <= 0 or exported != [str(counts[0])]:
    raise ValueError('Probe did not establish equal full-tree entries and full signal-ID coverage')
print(counts[0])
PY
)
export EEC_DIRECT_FOREST_ENTRIES
[[ $EEC_DIRECT_FOREST_ENTRIES =~ ^[1-9][0-9]*$ ]] || exit 73
limit=${EEC_DIRECT_TIMEOUT_SECONDS:-$(cat timeout-seconds.txt)}
[[ $limit =~ ^[1-9][0-9]*$ ]] || { echo 'Invalid wall-time limit' >&2; exit 64; }
state=ANALYSIS_FAILED
write_status -1
timeout -k 30 "$limit" bash runtime.sh ./eecAnalysis inputs.txt card.input histograms.partial.root 4 true 1 > direct-pilot/analysis.txt 2>&1
printf '%s  %s\n' "$EEC_DIRECT_PAIR_SHA256" "$EEC_DIRECT_PAIR_PATH" | sha256sum -c - > direct-pilot/table-check-after.txt 2>&1
state=MIXING_QC_FAILED
write_status -1
python3 check_mixing_pilot.py --work "$EEC_WORKDIR" --log "$EEC_WORKDIR/direct-pilot/analysis.txt" --report "$EEC_WORKDIR/direct-pilot/mixing-qc.json" > direct-pilot/mixing-qc.log 2>&1
state=OUTPUT_INVALID
write_status -1
timeout -k 10 180 bash runtime.sh root -l -b -q 'probe_forest.C(true)' > direct-pilot/output-check.txt 2>&1
if python3 -c 'import json,sys; sys.exit(json.load(open("payload-contract.json"))["background_methods"] != 6)'; then
    state=MIXING_HISTOGRAMS_FAILED
    timeout -k 10 600 bash runtime.sh root -l -b -q 'check_mixing_output.C()' > direct-pilot/mixing-output-check.txt 2>&1
fi
state=DIRECT_OUTPUT_QC_FAILED
write_status -1
timeout -k 10 600 bash runtime.sh root -l -b -q 'check_direct_pilot.C()' > direct-pilot/output-qc.log 2>&1
mv histograms.partial.root direct-pilot/histograms.root
state=SUCCESS
printf 'Direct single-forest pilot completed: %s/direct-pilot/histograms.root\n' "$EEC_WORKDIR"
