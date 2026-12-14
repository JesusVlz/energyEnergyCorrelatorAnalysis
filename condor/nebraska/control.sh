#!/bin/bash
set -Eeuo pipefail
umask 077
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
# shellcheck source=common.sh
source "$here/common.sh"
[[ $# -ge 2 ]] || fail 'Usage: control.sh CAMPAIGN --validate-offline | CAMPAIGN --preflight|--dry-run|--submit|--status|--retrieve CONFIG [CLUSTER.PROC]'
campaign=$(cd "$1" && pwd -P)
action=$2
config=${3:-}
if [[ -n $config ]]; then config=$(realpath -m "$config"); fi
job=${4:-}
cd "$campaign"
sha256sum -c frozen.sha256 >/dev/null
mode=$(cat mode.txt)
# CMS Connect's /usr/local wrapper may ignore -dry-run and submit a real job.
# Every inert syntax check must use the native executable explicitly.
native_submit=${EEC_NATIVE_CONDOR_SUBMIT:-/usr/bin/condor_submit}
[[ $mode == pilot || $mode == probe ]] || fail 'Invalid mode'
[[ ${campaign##*/} =~ ^[A-Za-z0-9_-]+$ ]] || fail 'Invalid campaign basename'
render() {
    for number in "${REQUEST_CPUS:-1}" "${REQUEST_MEMORY_MB:-4000}" "${REQUEST_DISK_MB:-4000}" "${MAX_RUNTIME_SECONDS:-3600}"; do
        [[ $number =~ ^[1-9][0-9]*$ ]] || fail 'Resources must be positive integers'
    done
    [[ ${MAX_RUNTIME_SECONDS:-3600} -ge 3600 ]] || fail 'Runtime must allow the frozen 3000 s analysis plus setup/probe/checks (>=3600)'
    {
        printf 'universe = vanilla\nexecutable = run_eec.sh\n'
        # Condor expands these macros.
# shellcheck disable=SC2016
        printf 'arguments = %s %s $(ClusterId).$(ProcId) %s\n' "$mode" "${campaign##*/}" "$(sha256sum payload.tar.gz | cut -d' ' -f1)"
        cat <<'SUB'
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = payload.tar.gz
transfer_output_files = results
output = logs/job.$(ClusterId).$(ProcId).out
error = logs/job.$(ClusterId).$(ProcId).err
log = logs/job.$(ClusterId).log
getenv = False
+DESIRED_Sites = "T2_US_Nebraska"
requirements = (TARGET.GLIDEIN_CMSSite =?= "T2_US_Nebraska") && (TARGET.Arch == "X86_64") && (TARGET.OpSys == "LINUX") && (TARGET.OpSysMajorVer == 9) && (TARGET.Cpus >= RequestCpus) && (TARGET.HAS_CVMFS_cms_cern_ch =?= True)
SUB
        printf 'request_cpus = %s\nrequest_memory = %sMB\nrequest_disk = %sMB\n' "${REQUEST_CPUS:-1}" "${REQUEST_MEMORY_MB:-4000}" "${REQUEST_DISK_MB:-4000}"
        # A generic hold bound, not a CERN-specific JobFlavour request.
        printf 'periodic_hold = (JobStatus == 2) && ((time() - JobCurrentStartDate) > %s)\n' "${MAX_RUNTIME_SECONDS:-3600}"
        printf '+EECCampaign = "%s"\n' "${campaign##*/}"
        for key in ACCOUNTING_GROUP ACCOUNTING_GROUP_USER; do
            value=${!key:-}
            [[ -z $value || $value =~ ^[A-Za-z0-9_.@-]+$ ]] || fail 'Invalid accounting value'
            if [[ -n $value ]]; then printf '%s = %s\n' "${key,,}" "$value"; fi
        done
        if [[ ${STORAGE_AUTH:-} == x509 ]]; then
            [[ -f ${X509_PROXY_PATH:-} && $X509_PROXY_PATH =~ ^/[A-Za-z0-9_./-]+$ ]] || fail 'BLOCKED_STORAGE_AUTHENTICATION: X509_PROXY_PATH required'
            printf 'use_x509userproxy = True\nx509userproxy = %s\n' "$X509_PROXY_PATH"
        fi
        if [[ -n ${SERVICE_SUBMIT_FILE:-} ]]; then
            # Restrict service extras to reviewed metadata/resource attributes.
            awk '/^[[:space:]]*(#|$)/ {next}
              /^\+(MaxRuntime|ProjectName|AccountingGroup|AccountingGroupUser)[[:space:]]*=/ {print; next}
              {bad=1} END {if(bad) exit 1}' "$SERVICE_SUBMIT_FILE" || fail 'Unsupported service submit directive; review needed'
        fi
        printf 'queue 1\n'
    } > job.sub.tmp
    mv job.sub.tmp job.sub
}
if [[ $action == --validate-offline ]]; then
    render
    # Explicit inert identity; dry-run does not use the default CERN scheduler.
    timeout -k 5 30 "$native_submit" -pool offline.invalid -addr '<127.0.0.1:1>' -dry-run offline.ad -maxjobs 1 -single-cluster job.sub
    echo 'SYNTAX_ONLY: no scheduler connectivity, authorization or forest read proven'
    exit
fi
load_config "$config"
route_check
# Once a submission is attempted, every operation must retain its route.
route=$(printf '%s\n%s\n' "$CONDOR_POOL" "$CONDOR_SCHEDD")
if [[ -f submission.route ]]; then
    [[ $(cat submission.route) == "$route" ]] || fail 'ROUTE_MISMATCH: use the original collector and schedd'
fi
preflight() {
    for tool in condor_submit condor_status condor_q condor_ping condor_transfer_data; do
        command -v "$tool" || fail "TOOL_MISSING: $tool"
    done
    printf 'route=%s\npool=%s\nschedd=%s\n' "$SUBMISSION_ROUTE" "$CONDOR_POOL" "$CONDOR_SCHEDD"
    if [[ $STORAGE_AUTH == x509 ]]; then
        [[ -f ${X509_PROXY_PATH:-} ]] || fail 'BLOCKED_STORAGE_AUTHENTICATION: proxy absent'
        timeout 10 voms-proxy-info -file "$X509_PROXY_PATH" -exists -valid 2:00 || fail 'BLOCKED_STORAGE_AUTHENTICATION: proxy must have >=2 h remaining'
        printf 'storage_proxy_seconds='; timeout 10 voms-proxy-info -file "$X509_PROXY_PATH" -timeleft
    else
        echo 'storage_auth=public (must be verified by worker ROOT read)'
    fi
    timeout -k 5 20 condor_status -pool "$CONDOR_POOL" -schedd -constraint "Name == \"$CONDOR_SCHEDD\"" -af Name > scheduler.txt || fail 'SCHEDULER_CONNECTIVITY_FAILED'
    [[ $(cat scheduler.txt) == "$CONDOR_SCHEDD" ]] || fail 'SCHEDULER_IDENTITY_NOT_FOUND'
    timeout -k 5 20 condor_q -pool "$CONDOR_POOL" -name "$CONDOR_SCHEDD" -limit 1 >/dev/null || fail 'SCHEDULER_QUERY_FAILED'
    timeout -k 5 20 condor_ping -pool "$CONDOR_POOL" -name "$CONDOR_SCHEDD" -type SCHEDD WRITE || fail 'SCHEDULER_WRITE_AUTHENTICATION_FAILED'
    echo 'WRITE check passed; accounting/queue submission authorization remains unproven until submit.'
}
case "$action" in
  --preflight) preflight ;;
  --dry-run)
    render
    timeout -k 5 30 "$native_submit" -pool "$CONDOR_POOL" -name "$CONDOR_SCHEDD" -dry-run route.ad -maxjobs 1 -single-cluster job.sub
    echo 'Dry-run does not establish submission authorization.' ;;
  --submit)
    [[ ! -e submission.attempted ]] || fail 'SUBMISSION_ALREADY_ATTEMPTED: inspect the saved receipt and queue; no automatic retry'
    preflight
    render
    timeout -k 5 30 "$native_submit" -pool "$CONDOR_POOL" -name "$CONDOR_SCHEDD" -dry-run route.ad -maxjobs 1 -single-cluster job.sub
    # Acquire the one-attempt guard atomically before any actual submission.
    (set -o noclobber; date -u +%FT%TZ > submission.attempted) || fail 'Submission attempt already recorded'
    printf '%s\n' "$route" > submission.route
    cp job.sub submitted.sub
    echo 'Submitting exactly one job; a timeout is ambiguous. Never automatically resubmit.'
    timeout -k 10 90 condor_submit -pool "$CONDOR_POOL" -remote "$CONDOR_SCHEDD" -maxjobs 1 -single-cluster -terse submitted.sub 2>&1 | tee submission.receipt
    ;;
  --status|--retrieve)
    [[ $job =~ ^[0-9]+\.[0-9]+$ ]] || fail 'Supply exactly one CLUSTER.PROC from the saved receipt'
    if [[ $action == --status ]]; then
        timeout -k 5 30 condor_q -pool "$CONDOR_POOL" -name "$CONDOR_SCHEDD" "$job" -af ClusterId ProcId JobStatus HoldReason LastRemoteHost
    else
        timeout -k 10 120 condor_transfer_data -pool "$CONDOR_POOL" -name "$CONDOR_SCHEDD" "$job"
    fi ;;
  *) fail 'Unknown action' ;;
esac
