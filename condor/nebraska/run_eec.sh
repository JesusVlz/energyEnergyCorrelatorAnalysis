#!/bin/bash
set -Eeuo pipefail
umask 077
scratch=$(pwd -P)
mkdir -p results
report="$scratch/results/execution.txt"
state=STARTING
finish() {
    code=$?
    trap - EXIT
    # Retain failed output for diagnosis; only validated output gets the campaign name.
    if [[ $code != 0 && -s "$scratch/work/histograms.partial.root" ]]; then
        cp "$scratch/work/histograms.partial.root" "$scratch/results/diagnostic-failed.root" || true
    fi
    printf 'status=%s\nexit_code=%s\nfinished_utc=%s\n' "$state" "$code" "$(date -u +%FT%TZ)" >> "$report"
    exit "$code"
}
trap finish EXIT
printf 'hostname=%s\nstarted_utc=%s\n' "$(hostname -f)" "$(date -u +%FT%TZ)" > "$report"
[[ $# == 4 ]] || { state=BAD_ARGUMENTS; exit 64; }
mode=$1 campaign=$2 attempt=$3 expected_sha=$4
if ! [[ $mode == probe || $mode == pilot ]] || ! [[ $campaign =~ ^[A-Za-z0-9_-]+$ && $attempt =~ ^[0-9]+\.[0-9]+$ && $expected_sha =~ ^[a-f0-9]{64}$ ]]; then state=BAD_ARGUMENTS; exit 64; fi
printf 'mode=%s\ncampaign=%s\nattempt=%s\n' "$mode" "$campaign" "$attempt" >> "$report"
case "$scratch" in /afs/*|/eos/*) state=NOT_WORKER_SCRATCH; exit 64;; esac
state=SITE_UNVERIFIED
[[ -n ${_CONDOR_MACHINE_AD:-} && -r $_CONDOR_MACHINE_AD ]] || exit 65
# Read actual matched-machine evidence, never DESIRED_Sites from the job ad.
site=$(awk -F'"' '/^[[:space:]]*GLIDEIN_CMSSite[[:space:]]*=/ { if(NF==3) { print $2; n++ } else bad=1 } END { if(n!=1 || bad) exit 1 }' "$_CONDOR_MACHINE_AD") || exit 65
printf 'site_evidence=_CONDOR_MACHINE_AD.GLIDEIN_CMSSite\nsite=%s\n' "$site" >> "$report"
[[ $site == T2_US_Nebraska ]] || { state=SITE_MISMATCH; exit 66; }
state=PAYLOAD_INVALID
printf '%s  payload.tar.gz\n' "$expected_sha" | sha256sum -c - >> "$report" 2>&1
mkdir work
tar -xzf payload.tar.gz -C work
cd work
sha256sum -c SHA256SUMS > "$scratch/results/payload-check.txt"
export EEC_WORKDIR=$PWD
state=RUNTIME_FAILED
# Variables expand inside the runtime shell.
# shellcheck disable=SC2016
timeout -k 10 120 bash runtime.sh bash -c 'set -e; printf "CMSSW=%s\nSCRAM_ARCH=%s\n" "$CMSSW_VERSION" "$SCRAM_ARCH"; root-config --version; g++ --version; ldd ./eecAnalysis' > "$scratch/results/runtime.txt" 2>&1
if grep -q 'not found' "$scratch/results/runtime.txt"; then exit 70; fi
state=FOREST_PROBE_FAILED
export XRD_CONNECTIONWINDOW=30 XRD_REQUESTTIMEOUT=30 XRD_STREAMTIMEOUT=30 XRD_REDIRECTLIMIT=4
timeout -k 10 600 bash runtime.sh root -l -b -q 'probe_forest.C(false)' > "$scratch/results/probe.txt" 2>&1
if [[ $mode == pilot ]]; then
    state=ANALYSIS_FAILED
    limit=$(cat timeout-seconds.txt)
    [[ $limit =~ ^[0-9]+$ ]] || exit 64
    printf 'command=./eecAnalysis inputs.txt card.input histograms.partial.root 4 true 1\n' >> "$report"
    timeout -k 30 "$limit" bash runtime.sh ./eecAnalysis inputs.txt card.input histograms.partial.root 4 true 1 > "$scratch/results/analysis.txt" 2>&1
    state=MIXING_QC_FAILED
    if [[ -f payload-contract.json ]]; then
        cp signal_ids.tsv "$scratch/results/" 2>/dev/null || true
        python3 check_mixing_pilot.py --work "$PWD" --log "$scratch/results/analysis.txt" --report "$scratch/results/mixing-qc.json"
    fi
    state=OUTPUT_INVALID
    timeout -k 10 120 bash runtime.sh root -l -b -q 'probe_forest.C(true)' > "$scratch/results/output-check.txt" 2>&1
    if [[ -f payload-contract.json ]] && python3 -c 'import json,sys; sys.exit(json.load(open("payload-contract.json"))["background_methods"] != 6)'; then
        state=MIXING_HISTOGRAMS_FAILED
        qc_code=0
        timeout -k 10 600 bash runtime.sh root -l -b -q 'check_mixing_output.C()' > "$scratch/results/mixing-output-check.txt" 2>&1 || qc_code=$?
        cp mixing-histograms.json "$scratch/results/" 2>/dev/null || true
        [[ $qc_code == 0 ]] || exit "$qc_code"
    fi
    mv histograms.partial.root "$scratch/results/${campaign}_${attempt}.root"
fi
state=SUCCESS
