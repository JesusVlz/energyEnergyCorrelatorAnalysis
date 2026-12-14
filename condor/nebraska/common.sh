#!/bin/bash
# Shared helpers; no scheduler commands occur while sourcing this file.
fail() { printf '%s\n' "$*" >&2; exit 64; }
normalize_one() {
    awk '
      { sub(/\r$/, ""); sub(/#.*/, ""); gsub(/^[ \t]+|[ \t]+$/, "") }
      !length { next }
      /^\/store\// { $0="root://xrootd-local.unl.edu:1094/" $0 }
      !/^root:\/\/xrootd-local\.unl\.edu(:1094)?\/\/store\/[A-Za-z0-9_./-]+\/(HiForestMiniAOD|L1_object_data)_[0-9]+\.root$/ { bad=1; next }
      /\/\.\.?\// { bad=1; next }
      { value=$0; n++ }
      END { if(bad || n != 1) exit 1; print value }
    ' "$1" || fail 'INPUT_INVALID: provide exactly one Nebraska HiForest URL or /store LFN'
}
load_config() {
    [[ -f $1 ]] || fail "BLOCKED_SUBMISSION_CONFIGURATION: missing $1"
    # This is a trusted, user-maintained shell configuration.
    # shellcheck disable=SC1090
    source "$1"
}
route_check() {
    [[ ${SUBMISSION_ROUTE:-} == cms-global-pool-remote ]] || fail 'BLOCKED_SUBMISSION_CONFIGURATION: set approved SUBMISSION_ROUTE=cms-global-pool-remote'
    [[ ${CONDOR_POOL:-} =~ ^[A-Za-z0-9_.:-]+$ && ${CONDOR_SCHEDD:-} =~ ^[A-Za-z0-9_.@:-]+$ ]] || fail 'BLOCKED_SUBMISSION_CONFIGURATION: approved CONDOR_POOL and CONDOR_SCHEDD required'
    [[ $CONDOR_POOL != *cern.ch* && $CONDOR_SCHEDD != *cern.ch* ]] || fail 'BLOCKED_SUBMISSION_CONFIGURATION: this pilot does not use CERN schedulers'
    [[ ${SERVICE_APPROVED:-} == yes ]] || fail 'BLOCKED_SUBMISSION_AUTHORIZATION: approved account/route not confirmed'
    [[ ${ACCOUNTING_CONFIRMED:-} == yes ]] || fail 'BLOCKED_SUBMISSION_CONFIGURATION: confirm service accounting requirements'
    [[ ${SCHEDULER_AUTH_CONFIGURED:-} == yes ]] || fail 'BLOCKED_SCHEDULER_AUTHENTICATION: configure service-supported client credentials'
    [[ ${STORAGE_AUTH:-} == x509 || ${STORAGE_AUTH:-} == public ]] || fail 'BLOCKED_STORAGE_AUTHENTICATION: select service-supported x509 or confirmed public access'
}
