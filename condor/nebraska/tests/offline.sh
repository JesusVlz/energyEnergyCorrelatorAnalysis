#!/bin/bash
set -Eeuo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
# shellcheck source=common.sh
source "$here/common.sh"
work=$(mktemp -d /tmp/eec-nebraska-tests.XXXXXXXX)
trap 'rm -rf -- "$work"' EXIT
pass=0
ok() { printf 'PASS %s\n' "$*"; pass=$((pass+1)); }
url=root://xrootd-local.unl.edu:1094//store/user/test/production/123/0000/HiForestMiniAOD_1.root
printf '# comment\n\n %s \r\n' "$url" > "$work/one.txt"
[[ $(normalize_one "$work/one.txt") == "$url" ]]; ok 'exact URL preservation; whitespace/comments'
oo_url=${url/HiForestMiniAOD_1/L1_object_data_1}
printf '%s\n' "$oo_url" > "$work/oo.txt"
[[ $(normalize_one "$work/oo.txt") == "$oo_url" ]]; ok 'OO signal filename accepted'
printf '%s\n' "${oo_url#root://xrootd-local.unl.edu:1094/}" > "$work/lfn.txt"
[[ $(normalize_one "$work/lfn.txt") == "$oo_url" ]]; ok 'LFN normalized to fixed Nebraska redirector'
for variant in empty duplicate wrong-host bare-path malformed; do
    case $variant in
      empty) : > "$work/bad.txt" ;;
      duplicate) printf '%s\n%s\n' "$url" "$url" > "$work/bad.txt" ;;
      wrong-host) printf '%s\n' "${url/xrootd-local.unl.edu/eoscms.cern.ch}" > "$work/bad.txt" ;;
      bare-path) printf '/store/file.root\n' > "$work/bad.txt" ;;
      malformed) printf '%s?token=secret\n' "$url" > "$work/bad.txt" ;;
    esac
    if (normalize_one "$work/bad.txt") > /dev/null 2>&1; then exit 1; fi
    ok "reject $variant"
done
sha=$(printf '0%.0s' {1..64})
for kind in missing mismatch ambiguous; do
    mkdir "$work/$kind"
    case $kind in
      missing) : > "$work/$kind/machine.ad" ;;
      mismatch) printf 'GLIDEIN_CMSSite = "T2_CH_CERN"\n' > "$work/$kind/machine.ad" ;;
      ambiguous) printf 'GLIDEIN_CMSSite = "T2_US_Nebraska"\nGLIDEIN_CMSSite = "T2_CH_CERN"\n' > "$work/$kind/machine.ad" ;;
    esac
    code=0
    (cd "$work/$kind"; _CONDOR_MACHINE_AD="$PWD/machine.ad" bash "$here/run_eec.sh" pilot test 1.0 "$sha") || code=$?
    if [[ $kind == mismatch ]]; then [[ $code == 66 ]]; else [[ $code == 65 ]]; fi
    [[ -s $work/$kind/results/execution.txt && ! -d $work/$kind/work ]]
    ok "site $kind stops before payload/forest and retains report"
done
mkdir -p "$work/fake-payload" "$work/success" "$work/probe-failure"
cat > "$work/fake-payload/runtime.sh" <<'MOCK'
#!/bin/bash
if [[ $1 == bash ]]; then echo 'Mock runtime only'; exit 0; fi
if [[ $1 == root && $3 == -b && $5 == 'probe_forest.C(false)' ]]; then
    [[ ${FAIL_PROBE:-0} == 0 ]] || exit 73
    echo 'Mock forest probe only'; exit 0
fi
if [[ $1 == ./eecAnalysis ]]; then
    [[ $* == './eecAnalysis inputs.txt card.input histograms.partial.root 4 true 1' ]] || exit 90
    printf 'mock-output' > histograms.partial.root
    exit 0
fi
if [[ $1 == root && $5 == 'probe_forest.C(true)' ]]; then exit 0; fi
exit 91
MOCK
printf '10\n' > "$work/fake-payload/timeout-seconds.txt"
(cd "$work/fake-payload"; sha256sum runtime.sh timeout-seconds.txt > SHA256SUMS; tar -czf "$work/payload.tar.gz" .)
sha=$(sha256sum "$work/payload.tar.gz" | cut -d' ' -f1)
for kind in success probe-failure; do
    cp "$work/payload.tar.gz" "$work/$kind/"
    printf 'GLIDEIN_CMSSite = "T2_US_Nebraska"\n' > "$work/$kind/machine.ad"
    code=0
    (cd "$work/$kind"; export _CONDOR_MACHINE_AD="$PWD/machine.ad"; export FAIL_PROBE=0; [[ $kind == success ]] || export FAIL_PROBE=1; bash "$here/run_eec.sh" pilot test 42.0 "$sha") || code=$?
    if [[ $kind == success ]]; then
        [[ $code == 0 && -f $work/$kind/results/test_42.0.root ]]
        grep -q 'status=SUCCESS' "$work/$kind/results/execution.txt"
    else
        [[ $code == 73 && ! -f $work/$kind/results/test_42.0.root ]]
        grep -q 'status=FOREST_PROBE_FAILED' "$work/$kind/results/execution.txt"
    fi
    ok "mocked worker $kind and output naming"
done
mkdir -p "$work/campaign" "$work/bin"
cp "$work/payload.tar.gz" "$work/campaign/"
cp "$here/run_eec.sh" "$work/campaign/"
printf '%s\n' "$url" > "$work/campaign/inputs.txt"
printf 'card fixture\n' > "$work/campaign/card.input"
printf 'pilot\n' > "$work/campaign/mode.txt"
(cd "$work/campaign"; sha256sum payload.tar.gz run_eec.sh inputs.txt card.input > frozen.sha256)
for tool in condor_submit condor_status condor_q condor_ping condor_transfer_data; do
    cat > "$work/bin/$tool" <<'MOCK'
#!/bin/bash
printf '%s %s\n' "${0##*/}" "$*" >> "$TEST_COMMAND_LOG"
case ${0##*/} in
 condor_status) echo schedd.example.invalid ;;
 condor_submit) echo '42.0 - 42.0' ;;
esac
MOCK
    chmod +x "$work/bin/$tool"
done
export EEC_NATIVE_CONDOR_SUBMIT="$work/bin/condor_submit"
export TEST_COMMAND_LOG="$work/commands.log"
: > "$TEST_COMMAND_LOG"
export PATH="$work/bin:$PATH"
if bash "$here/control.sh" "$work/campaign" --submit "$here/config.example.env" > "$work/blocker.txt" 2>&1; then exit 1; fi
grep -q BLOCKED_SUBMISSION_CONFIGURATION "$work/blocker.txt"
[[ ! -s $TEST_COMMAND_LOG ]]; ok 'missing route blocks submission without any Condor call'
cat > "$work/approved.env" <<'CONFIG'
SUBMISSION_ROUTE=cms-global-pool-remote
CONDOR_POOL=pool.example.invalid
CONDOR_SCHEDD=schedd.example.invalid
SERVICE_APPROVED=yes
ACCOUNTING_CONFIRMED=yes
SCHEDULER_AUTH_CONFIGURED=yes
STORAGE_AUTH=public
CONFIG
bash "$here/control.sh" "$work/campaign" --submit "$work/approved.env" >/dev/null
[[ $(grep -c 'condor_submit.*-remote' "$TEST_COMMAND_LOG") == 1 ]]
[[ -s $work/campaign/submission.receipt ]]
if bash "$here/control.sh" "$work/campaign" --submit "$work/approved.env" >/dev/null 2>&1; then exit 1; fi
[[ $(grep -c 'condor_submit.*-remote' "$TEST_COMMAND_LOG") == 1 ]]
ok 'mocked submission is exactly once and receipt is retained'
bash "$here/control.sh" "$work/campaign" --status "$work/approved.env" 42.0 >/dev/null
bash "$here/control.sh" "$work/campaign" --retrieve "$work/approved.env" 42.0 >/dev/null
if grep -v -- '-pool pool.example.invalid' "$TEST_COMMAND_LOG"; then exit 1; fi
if grep -v '^condor_status ' "$TEST_COMMAND_LOG" | grep -vE -- '-(name|remote) schedd.example.invalid'; then exit 1; fi
ok 'all mocked scheduler/control commands preserve explicit route'
printf 'CONDOR_POOL=changed.example.invalid\n' >> "$work/approved.env"
if bash "$here/control.sh" "$work/campaign" --status "$work/approved.env" 42.0 >/dev/null 2>&1; then exit 1; fi
ok 'route changes rejected after submission attempt'
[[ $(grep -c '^queue 1$' "$work/campaign/job.sub") == 1 ]]
grep -Fq 'TARGET.GLIDEIN_CMSSite =?= "T2_US_Nebraska"' "$work/campaign/job.sub"
grep -q '^transfer_output_files = results$' "$work/campaign/job.sub"
ok 'one-job submit description and diagnostic-directory transfer'
printf '%s offline checks passed; mocked tests are not live-job evidence.\n' "$pass"
