#!/bin/bash
# Build once in scratch; freeze exactly one signal file. Never submit.
set -Eeuo pipefail
umask 077
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
# shellcheck source=common.sh
source "$here/common.sh"
[[ $# -ge 3 && $# -le 6 ]] || fail 'Usage: prepare.sh REPO ONE_FILE_LIST NEW_CAMPAIGN_DIR [probe|pilot] [MAX_EVENTS=100; 0=full-file] [CARD=cardEECpp5v36TeV.input]'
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
card=$(realpath "$repo/${6:-cardEECpp5v36TeV.input}")
[[ $card == "$repo/"* ]] || fail 'Card must be inside REPO'
# Review the explicit active payload before building; never scan donor forests.
mkdir -p "$out/logs" "$out/results"
python3 "$here/payload_contract.py" "$repo" "$card" --files-out "$out/runtime-files.txt" --report "$out/payload-contract.json"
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
    if [[ -e $repo/.git ]]; then
        printf 'git_commit='; git -C "$repo" rev-parse HEAD
        printf 'git_status_begin\n'; git -C "$repo" status --short; printf 'git_status_end\n'
    else
        printf 'git_metadata=unavailable; source.sha256 identifies packaged source\n'
        if [[ -n ${EEC_SOURCE_PROVENANCE:-} ]]; then
            cp "$EEC_SOURCE_PROVENANCE" "$out/deployment-provenance.json"
            printf 'deployment_origin_sha256='; sha256sum "$out/deployment-provenance.json"
        fi
    fi
    printf 'source_checkout=%s\nmode=%s\nmax_events=%s\ncard=%s\n' "$repo" "$mode" "$events" "$card"
    printf 'input_selection=one explicit candidate; not production approval\ninput=%s\n' "$url"
} > "$out/provenance.txt"
export EEC_WORKDIR="$work/build"
timeout -k 30 600 bash "$here/runtime.sh" bash -c 'set -e; root-config --version; g++ --version; make -j2; ldd ./eecAnalysis' > "$out/build.log" 2>&1
if grep -q 'not found' "$out/build.log"; then fail 'Missing build shared library; see build.log'; fi
cp "$work/build/eecAnalysis" "$work/payload/"
cp "$card" "$work/payload/card.input"
# An operational truncation supported by the framework; leave physics cuts intact.
if grep -q '^MaxEventsPerFile[[:space:]]' "$work/payload/card.input"; then
    sed -i "s/^MaxEventsPerFile[[:space:]].*/MaxEventsPerFile $events/" "$work/payload/card.input"
else
    printf '\n# Single-file Condor operational test limit (0 = full file).\nMaxEventsPerFile %s\n' "$events" >> "$work/payload/card.input"
fi
# An explicit lookup makes stale/missing tables fatal instead of scanning donor forests.
python3 - "$work/payload/card.input" <<'CARDPY'
from pathlib import Path
import sys
p = Path(sys.argv[1])
values = {}
for line in p.read_text().splitlines():
    row = line.split('#', 1)[0].split()
    if row:
        values[row[0]] = row[1:]
if values.get('BackgroundMethods') == ['6'] and 'MixingLookupTable' not in values:
    with p.open('a') as stream:
        stream.write('\nMixingLookupTable ' + values['MixingFileList'][0] + '.lookup.tsv\n')
CARDPY
printf '%s\n' "$url" > "$work/payload/inputs.txt"
printf '3000\n' > "$work/payload/timeout-seconds.txt"
cp "$here/runtime.sh" "$here/probe_forest.C" "$here/check_mixing_output.C" "$work/payload/"
cp "$repo/src/Run3JetSelectionInputs.h" "$repo/src/Run3JetBranchValidation.h" "$work/payload/src/"
# Explicit runtime allowlist: correction ROOT files are included; forests,
# credentials, .git and analysis outputs are never inputs to this copy.
mapfile -t files < "$out/runtime-files.txt"
for path in "${files[@]}"; do
    [[ -s $repo/$path ]] || fail "Missing runtime payload: $path"
    mkdir -p "$work/payload/$(dirname "$path")"
    cp "$repo/$path" "$work/payload/$path"
done
cp "$out/source.sha256" "$out/provenance.txt" "$out/payload-contract.json" "$here/payload_contract.py" "$here/check_mixing_pilot.py" "$work/payload/"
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
(cd "$out" && sha256sum payload.tar.gz inputs.txt card.input run_eec.sh mode.txt payload-contract.json runtime-files.txt > frozen.sha256)
printf 'Prepared %s\n' "$out"
stat -c 'Package: %s bytes' "$out/payload.tar.gz"
printf 'No submission performed. Run: %q %q --validate-offline\n' "$here/control.sh" "$out"
