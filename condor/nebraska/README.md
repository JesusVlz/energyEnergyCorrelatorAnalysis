# One-file Nebraska Condor test

This is the reduced single-job workflow requested for
`/afs/cern.ch/user/j/jvelazqu/EEC_Nebraska_condor`. It builds the current EEC
source once in local scratch, transfers a frozen payload, checks the matched
worker site, reads one forest entry, and optionally runs EEC on at most 100
entries from that one file. It does not inventory the dataset or choose a donor
pool. Only `queue 1` is supported. No CRAB commands or packaging are used.

The prepared campaign is `single_file_pilot_v1`. Its selected input is exactly:

```
root://xrootd-local.unl.edu:1094//store/user/jvelazqu/HiForest/ppref2024/DATA/PPRefHardProbes0/HiForest_ppref2024_DATA_PPRefHardProbes0_Nebraska_v1/261110_082129/0000/HiForestMiniAOD_1.root
```

This was selected explicitly from the existing candidate inventory
`lists/ppref_20261120T051032Z_v6ZZGL/PPRefHardProbes0.candidates.txt` for a transport
and execution test. It is not approval of an entire production. No inventory
was regenerated. Different production paths can contain repeated events.

## Current blocker

No approved remote pool/scheduler/accounting configuration was supplied. The
installed defaults are CERN collectors `tweetybird04.cern.ch,tweetybird03.cern.ch`
and scheduler `bigbird28.cern.ch`; this backend will not submit there.
`config.example.env` intentionally leaves service values unset. Missing route
configuration produces `BLOCKED_SUBMISSION_CONFIGURATION` before invoking any
scheduler command. User authorization for exactly one test job is already given;
the missing item is an accessible, approved service, not another confirmation.

Supply the approved collector, schedd Name, account/accounting values (or confirm
none are required), and the service's scheduler authentication setup. Configure
that client authentication separately from storage: CERN Kerberos and possession
of a CMS storage proxy do not establish permission on an external scheduler.
This backend supports HTCondor-managed `x509userproxy` delegation only when the
service supports it, or explicitly confirmed public forest reads. Token-based
worker storage authentication needs the approved service's configuration before
extending this small backend. Never put private keys, proxies or tokens in the
payload, input lists, configuration values or Git.

A CMS Connect login-node route is an alternative only with an approved account
and its service instructions. This task did not establish such an account.
Do not guess a pool or use the CERN scheduler to stream Nebraska data.

## Commands

From the AFS working area (scripts are installed there as well as in
`condor/nebraska/` in the repository):

```bash
cd /afs/cern.ch/user/j/jvelazqu/EEC_Nebraska_condor
./control.sh "$PWD/single_file_pilot_v1" --validate-offline
cp config.example.env config.env
# Edit config.env using the approved service details; do not invent them.
./control.sh "$PWD/single_file_pilot_v1" --preflight "$PWD/config.env"
./control.sh "$PWD/single_file_pilot_v1" --dry-run "$PWD/config.env"
# Already authorized for exactly one test; execute only with a valid route:
./control.sh "$PWD/single_file_pilot_v1" --submit "$PWD/config.env"
# Replace 123.0 with the receipt's actual cluster.proc:
./control.sh "$PWD/single_file_pilot_v1" --status "$PWD/config.env" 123.0
./control.sh "$PWD/single_file_pilot_v1" --retrieve "$PWD/config.env" 123.0
```

The actual submission uses
`condor_submit -pool "$CONDOR_POOL" -remote "$CONDOR_SCHEDD" -maxjobs 1 -single-cluster -terse submitted.sub`.
Status and retrieval use the same explicit `-pool` and `-name`. Remote submission
spools inputs, and outputs need `condor_transfer_data`; see the
[HTCondor remote-submission manual](https://htcondor.readthedocs.io/en/25.0/users-manual/submitting-a-remote-job.html).
The receipt and original route are saved. `submission.attempted` prevents a
second submission, including after an ambiguous timeout. Do not delete this
guard to retry: inspect the original queue and receipt first. There are no
automatic retries. A later, separately authorized retry prepares a new campaign
from this same one-line input, after resolving the original job's state.

For a new frozen probe or pilot (new directory required):

```bash
repo=/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis
./prepare.sh "$repo" "$PWD/single_file_pilot_v1/inputs.txt" "$PWD/single_file_probe_v2" probe 100
./prepare.sh "$repo" "$PWD/single_file_pilot_v1/inputs.txt" "$PWD/single_file_pilot_v2" pilot 100
```

Each invocation builds in `/tmp`; workers never compile the analysis. The
baseline is pinned to `CMSSW_15_0_11 / el9_amd64_gcc12`; this preparation verified
ROOT 6.32.13 and GCC 12.3.1. Only EL9, x86-64 Linux slots advertising CMS CVMFS
are accepted. A different service runtime/container arrangement needs explicit
review. `MaxEventsPerFile 0` would process the selected file in full; the prepared
pilot uses the existing framework limit of 100. The selected card is otherwise
unchanged and has `BackgroundMethods 0` (no donor pool).

## Source-derived invocation and checks

The actual standalone worker command is:

```bash
./eecAnalysis inputs.txt card.input histograms.partial.root 4 true 1
```

`true` selects the ordinary newline-separated list reader, preserving complete
URLs verbatim. The location number `4` is the Nebraska endpoint; local list mode
does not prepend it. With a nonnegative location and `true`, `fLocalMixing=0`, so
complete donor URLs would also remain intact. A negative location plus `true`
activates ACCRE/local mixing and strips donor redirectors; do not use it here.
The last argument explicitly selects mixing index 1. Run-3 mixing requires an
explicit `MixingFileList`; numeric indices do not choose a ppRef donor pool.
The narrowed backend rejects mixing-enabled cards rather than silently choosing
or changing their pool.

The probe matches the inspected ppRef MiniAOD reader: `hiEvtAnalyzer/HiTree`,
`ak4PFJetAnalyzer/t`, `ppTracks/trackTree`, `hltanalysis/HltTree`, and
`skimanalysis/HltTree`. It checks their selected branches, equal nonzero entry
counts, native jet leaf types, and reads only entry zero. This is a bounded
schema/storage probe, not a physics-validation result. The pilot additionally
runs the actual executable. The base card uses `TriggerSelection 8` /
`HLT_PPRefZeroBias_v6` even though the chosen candidate is from HardProbes0.
Trigger acceptance/physics yield is not established; that setting was preserved.
A missing branch fails clearly instead of changing the selection.

The worker requires `_CONDOR_MACHINE_AD` with exactly one
`GLIDEIN_CMSSite = "T2_US_Nebraska"` before runtime or forest access. Requested
`DESIRED_Sites` alone is not evidence. The matched machine advertisement must be
provided by the approved service. Missing evidence exits 65 (`SITE_UNVERIFIED`),
a different site exits 66 (`SITE_MISMATCH`), ROOT probe failure exits 73 and
invalid output exits 74. Timeout exits 124; other process failures retain their
exit code and phase in `results/execution.txt`.

`results/` exists before checks and is always the transfer target. Successful
pilots return `results/CAMPAIGN_CLUSTER.PROC.root`; a partial file stays outside
that directory. Output validation opens every key, rejects recovered/zombie
files, and requires the saved `JCard`. Empty physics histograms are allowed by
this structural check. Read logs and histogram counts separately when assessing
physics. Fatal kills or inability to launch the wrapper can still prevent final
report creation; Condor logs remain the source of evidence in those cases.

## Files and provenance

- `prepare.sh`: one-file validation, controlled scratch build and explicit runtime
  allowlist, manifest/checksum recording. No submission or remote forest reads.
- `run_eec.sh`, `runtime.sh`, `probe_forest.C`: worker site gate, pinned runtime,
  bounded input probe, pilot execution and structural output validation.
- `control.sh`, `common.sh`, `config.example.env`: explicit routing, credentials,
  one-attempt submission guard, status/retrieval, and inline submit template.
- `tests/offline.sh`, `tests/root_checks.sh`: isolated mocked control/worker tests
  and real ROOT tests using synthetic local files only.

The archive includes the newly built executable, card, one-line manifest,
ROOT schema helper headers, two active JEC text files, dummy uncertainty text,
tracking efficiency ROOT table, selected pair-correction ROOT table and veto-map
ROOT file. No private shared libraries were needed: the build's `ldd` resolves
against CMS CVMFS and system libraries. Forests, unrelated ROOT outputs,
credentials, `.git` and caches are excluded by the explicit file allowlist.

`provenance.txt` records commit `53612fdbf5b2b4e410846ea12676e7e2965d0c9f`
and the dirty checkout state. `source.sha256` records the actual copied source;
`payload-files.sha256` and `frozen.sha256` record packaged/runtime and campaign
checksums. The commit alone does not reproduce this dirty checkout. `build.log`
records runtime versions, compilation and linked libraries. AFS quota was 57%
used before preparation; the initial payload is about 3 MB. Nothing was committed
or pushed. Keep generated campaigns and config.env out of Git.

## Validation and limits

Run `bash -n` on each shell script, then `shellcheck -x *.sh tests/*.sh` from this
directory. `./tests/offline.sh` checks URL preservation, malformed/duplicate/empty
inputs, site rejection before forest access, diagnostics and output naming,
missing route rejection without scheduler calls, explicit routing, one-attempt
submission and route locking. `./tests/root_checks.sh CAMPAIGN` uses tiny local
ROOT fixtures to check structural success with empty histograms, missing-tree
failure, corrupt-output failure and correction ROOT inclusion.

`--validate-offline` uses `condor_submit -dry-run` with an explicit inert address
`<127.0.0.1:1>`, avoiding default-scheduler discovery. An invalid schedd name
alone was insufficient: this installed Condor attempted to resolve it. The
resulting ad was inspected for one process, Nebraska-only/CVMFS/resource
requirements and explicit file transfers. Syntax success is not authorization.
Preflight separates identity lookup, connectivity/query, scheduler WRITE
permission and storage-proxy lifetime; WRITE success still does not prove
accounting/queue-policy acceptance.

Not tested: live external-scheduler authentication/authorization, real Nebraska
worker placement, actual forest reading, physics yield or output retrieval from
a submitted job. No donor overlap/inventory tests apply to this reduced,
no-mixing single-file workflow. A broader campaign needs separate manifest and
donor-pool approval and validation.

Existing source findings were not changed: compiler warnings about initializer
order, signedness and enum/float arithmetic; the legacy negative mixing-index
branch uses `else if (ForestReader::kPPb_pToMinusEta)` without comparing the data
type; `JetUncertainty.cxx` requests a getline bound one byte beyond its declared
buffer. The selected pair table is labelled preliminary with JetID-on closure
pending. None was changed to make this deployment pass.
