#!/bin/bash
# Build once in scratch; freeze exactly one signal file. Never submit.
set -Eeuo pipefail
umask 077
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
# shellcheck source=common.sh
source "$here/common.sh"
[[ $# -ge 3 && $# -le 5 ]] || fail 'Usage: prepare.sh REPO ONE_FILE_LIST NEW_CAMPAIGN_DIR [probe|pilot] [MAX_EVENTS=100; 0=full-file]'
repo=$(cd "$1" && pwd -P)
input=$(realpath "$2")
out=$(realpath -m "$3")
mode=${4:-pilot}
events=${5:-100}
[[ $mode == probe || $mode == pilot ]] || fail 'Mode must be probe or pilot'
[[ $events =~ ^[0-9]+$ ]] || fail 'Invalid event limit'
[[ $out =~ ^/[A-Za-z0-9_./-]+$ ]] || fail 'Campaign path must not contain whitespace or submit metacharacters'
[[ ! -e $out ]] || fail 'Campaign already exists; choose a new name'
url=$(normalize_one "$input")
# This deliberately small backend supports the inspected ppRef card only.
card="$repo/cardEECpp5v36TeV.input"
for setting in 'DataType 11' 'McCorrelationType 0' 'JetType 1' 'JetAxis 1' 'TriggerSelection 8' 'BackgroundMethods 0' 'Run3JEC 1' 'Run3UsePpL1FastJet 0' 'Run3TrackSelection Nominal' 'ApplyJetVeto 1' 'SmearDeltaR 0' 'SmearEnergyWeight 0'; do
    read -r key val <<< "$setting"
    actual=$(awk -v key="$key" '$1==key {print $2}' "$card")
    [[ $actual == "$val" ]] || fail "Unsupported card setting $key=$actual; dependency/schema review required"
done
mkdir -p "$out/logs" "$out/results"
work=$(mktemp -d /tmp/eec-nebraska-build.XXXXXXXX)
trap 'rm -rf -- "$work"' EXIT
mkdir -p "$work/build/src" "$work/payload/src"
cp "$repo/Makefile" "$repo/eecAnalysis.cxx" "$work/build/"
# Only the bounded source directory, no recursive repository/dependency copy.
cp "$repo"/src/*.h "$repo"/src/*.cxx "$work/build/src/"
(
    cd "$work/build"
    sha256sum Makefile eecAnalysis.cxx src/*.h src/*.cxx
) > "$out/source.sha256"
{
    printf 'git_commit='; git -C "$repo" rev-parse HEAD
    printf 'git_status_begin\n'; git -C "$repo" status --short; printf 'git_status_end\n'
    printf 'source_checkout=%s\nmode=%s\nmax_events=%s\n' "$repo" "$mode" "$events"
    printf 'input_selection=one explicit candidate; not production approval\ninput=%s\n' "$url"
} > "$out/provenance.txt"
export EEC_WORKDIR="$work/build"
timeout -k 30 600 bash "$here/runtime.sh" bash -c 'set -e; root-config --version; g++ --version; make -j2; ldd ./eecAnalysis' > "$out/build.log" 2>&1
if grep -q 'not found' "$out/build.log"; then fail 'Missing build shared library; see build.log'; fi
cp "$work/build/eecAnalysis" "$work/payload/"
cp "$card" "$work/payload/card.input"
# An operational truncation supported by the framework; leave physics cuts intact.
if rg -q '^MaxEventsPerFile[[:space:]]' "$work/payload/card.input"; then
    sed -i "s/^MaxEventsPerFile[[:space:]].*/MaxEventsPerFile $events/" "$work/payload/card.input"
else
    printf '\n# Single-file Condor operational test limit (0 = full file).\nMaxEventsPerFile %s\n' "$events" >> "$work/payload/card.input"
fi
printf '%s\n' "$url" > "$work/payload/inputs.txt"
printf '3000\n' > "$work/payload/timeout-seconds.txt"
cp "$here/runtime.sh" "$here/probe_forest.C" "$work/payload/"
cp "$repo/src/Run3JetSelectionInputs.h" "$repo/src/Run3JetBranchValidation.h" "$work/payload/src/"
# Explicit runtime allowlist: correction ROOT files are included; forests,
# credentials, .git and analysis outputs are never inputs to this copy.
files=(
  jetEnergyCorrections/pp2024/Prompt24HIpp_V2_MC_L2Relative_AK4PF.txt
  jetEnergyCorrections/pp2024/Prompt24HIpp_V1_DATA_L2Residual_AK4PF.txt
  jetEnergyCorrections/CorrectionNotAppliedPF.txt
  trackCorrectionTables/pp2024/Eff_ppref_2024_Pythia_QCD_pThat15_NopU_2D_Nominal_Official.root
)
for key in JetVetoMapFile Run3TrackPairCorrectionFile; do
    value=$(awk -v key="$key" '$1==key {print $2}' "$card")
    [[ $value =~ ^(jetVetoMaps|trackCorrectionTables)/[A-Za-z0-9_./-]+\.root$ && $value != *..* ]] || fail "Invalid $key"
    files+=("$value")
done
for path in "${files[@]}"; do
    [[ -s $repo/$path ]] || fail "Missing runtime payload: $path"
    mkdir -p "$work/payload/$(dirname "$path")"
    cp "$repo/$path" "$work/payload/$path"
done
cp "$out/source.sha256" "$out/provenance.txt" "$work/payload/"
(
    cd "$work/payload"
    # Enumeration is restricted to the tiny locally generated allowlisted payload.
    # SHA256SUMS is explicitly excluded.
# shellcheck disable=SC2094
    find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS
    tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -czf "$out/payload.tar.gz" .
)
cp "$work/payload/SHA256SUMS" "$out/payload-files.sha256"
cp "$work/payload/inputs.txt" "$out/inputs.txt"
cp "$work/payload/card.input" "$out/card.input"
cp "$here/run_eec.sh" "$out/run_eec.sh"
printf '%s\n' "$mode" > "$out/mode.txt"
(cd "$out" && sha256sum payload.tar.gz inputs.txt card.input run_eec.sh mode.txt > frozen.sha256)
printf 'Prepared %s\n' "$out"
stat -c 'Package: %s bytes' "$out/payload.tar.gz"
printf 'No submission performed. Run: %q %q --validate-offline\n' "$here/control.sh" "$out"
