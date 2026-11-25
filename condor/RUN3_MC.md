# R4 OO and ppRef MC production on CERN HTCondor

This is the complete 33-configuration MC plan selected by
crab/submitRun3MCComplete.py: 20 OO studies and 13 ppRef studies.
Preparation does not submit jobs. The active production is
/afs/cern.ch/user/j/jvelazqu/condor/production.

campaign.tsv lists exact cards, resource requests and job counts.
manifest.json freezes input URLs, sizes/mtimes, card settings, calibration
and source hashes, compiler context, and the output namespace.
cards/ contains byte-identical copies of the R4 CRAB cards. The shared
analysis_payload.tar.gz contains a freshly compiled optimized executable,
calibration payloads, cards and worker code. Jobs use local scratch
and the CVMFS CMSSW_15_0_11 / el9_amd64_gcc12 runtime.

## Studies and corrections

- OO integrated and activity-split RecoReco, with reflected, perpendicular and
  mixed-cone components using the complete existing four-file HIJING pool A.
- ppRef inclusive RecoReco, with reflected and perpendicular cones.
- RecoGen, GenReco and GenGen closure for each scope.
- RecoGen 5 GeV truth-guard response, reconstructed-jet QA/response,
  and track-pair angular/momentum response.
- Nominal/Loose/Tight RecoReco and RecoGen pair-preparation for both systems.

Run-3 JEC, single-track efficiency/fake/secondary/multiple-reconstruction
corrections, Jet ID, veto maps, and the existing MC event weights are preserved.
The OO and ppRef Nominal/Loose/Tight tracking payloads are packaged explicitly.
OO uses Prompt25HIOO_V1_MC_L2Relative_AK4PF; ppRef uses
Prompt24HIpp_V2_MC_L2Relative_AK4PF. Data residual JEC is not applied to MC.
The generator/cross-section weight remains unity under the existing analyzer
policy; this workflow does not supply or certify sample stitching.

Residual pair corrections remain disabled pending compatible, qualified maps.
The pair-preparation cards retain their 10,000-event **per-file** cap and their
covariance setting. All core cards remain uncapped. Training and independent
holdout preparation/qualification must precede applying derived pair maps.
The card set alone does not establish independent response folds.

pp L1FastJet remains off as configured. Unsupported JER and response-smearing
variations remain off. Ordinary OO mixing retains the legacy matching behavior;
these outputs are distinct from strict reserved-donor GenGen closure.
Unfolding, final background subtraction, normalization, and OO/pp ratios are
downstream procedures, not operations performed by these analyzer cards.

## Prepare and validate

From the analysis checkout, choose a new staging directory and output tag:

    python3 condor/prepareRun3MC.py \
      --prepare-root /tmp/new-eec-production \
      --target-root /afs/cern.ch/user/j/jvelazqu/condor/production \
      --tag UNIQUE_RUN_TAG

Preparation rejects a nonempty staging directory or an existing EOS output
namespace. It never deletes an existing campaign. The requested replacement
must be installed separately after reviewing it. Historical template records
for this replacement are retained under reference/; these are not runnable
production queues.

After installation:

    cd /afs/cern.ch/user/j/jvelazqu/condor/production
    ./submit.sh --dry-run

This validates all 99 submit descriptions and the independent optional DAG without
submitting jobs. It writes validation/submission_validation.json.
A prepared campaign is not evidence of successful batch execution.

## Submit later, only when requested

    cd /afs/cern.ch/user/j/jvelazqu/condor/production
    ./submit.sh
    ./status.sh

The default driver submits all 33 configurations as independent Condor clusters.
All 9,840 jobs (3,340 OO and 6,500 ppRef) become eligible immediately, without
pilot dependencies or a workflow concurrency throttle. Actual simultaneous
execution depends on CERN batch resources and account quotas. Submission commands
are issued consecutively; jobs execute independently in parallel.

The optional campaign.dag likewise contains 33 independent nodes. Use only one
submission mechanism for a campaign. The --pilot-only option submits only the
first shard of each card as an alternative. submission.json prevents overlapping
submissions, records each attempted card before contacting Condor, and saves
cluster IDs and counts immediately. Reconcile partial or interrupted submissions
using EECRun3Attempt in both condor_q and condor_history before any retry.

Each job stages two signal forests (the final shard may contain one), and
mixed-cone jobs stage all four donor files. Input size/mtime is checked before
and after checksum-verified transfer. Workers use credentials supplied by the
batch service, not a packaged login proxy or inherited login-shell environment.
Validate worker EOS access and runtime with initial jobs before interpreting
production. Queue delay and full-file runtime are not measured by preparation.

Results use the unique output_root in the manifest. The default storage base is
/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu, accessed through
eoscms.cern.ch. Each campaign has a unique subdirectory:

<output_root>/<sample>/<card>/jobNNNNN.root, each with a .run.json completion
receipt written last. Receipts contain input/card/archive identities, event
coverage, output size and SHA256. An output is complete only with a matching
successful receipt. A retry checks an existing complete result rather than
overwriting it; an unpublished partial result may be replaced.

## Monitor and consume

Use ./status.sh, the per-card logs/ directories, and condor_q.
The status helper selects only this campaign's ClassAds. submission.json records
all cluster IDs. Do not resubmit the campaign over active or completed shards.

Merge each card separately, checking the receipt and checksum of every expected
shard. Keep integrated, split, background, selection and correlation studies
distinct. manifest.json gives the complete expected shard set.
The repository's condor/merge_root.py and pair/unfolding tools provide downstream
machinery; no merges or correction fits run during preparation.

## Merge the frozen MC campaign per card

After production, use the receipt-aware merger from the analysis checkout in a
CMSSW runtime, or use production/merge.sh, which initializes that runtime:

    ./merge.sh --work-dir /tmp/eec-card-merge --workers 2

Incomplete cards are refused unless --allow-partial is explicitly supplied. With
that option, complete cards and available shards of incomplete cards are merged
separately. Partial ROOT and report filenames contain .PARTIAL. No missing shard
is silently included or treated as zero. Different physics cards are never mixed.

The merger freezes plan.json, verifies each production receipt against the
campaign/archive/card/shard/input identity, and verifies size and SHA256 while
staging every source ROOT file to local scratch. It checks the saved physics
card, histogram classes/axes/errors, every merged dense or allocated sparse bin,
and summed event/jet/EEC counters. It keeps one canonical JCard and stores
leaf-shard provenance, receipt hashes, and all missing shard IDs. Source shards
are not modified. Completed artifacts are published with checksum readback; the
per-card report is written last. Existing unrelated merge products are refused.

Results are stored under:

    <output_root>/merged/<sample>/<card>/<card>[.PARTIAL].root
    <output_root>/merged/<sample>/<card>/<card>[.PARTIAL].merge.json

merge_summary.json and merge_plan.json index the complete reduction. Independent
card merges run in separate processes (two by default). Reuse the same work-dir
to resume that frozen plan; a successful existing card is checksum-checked and
skipped. If a process was interrupted during publication or a lock remains,
inspect its logs and reconcile the artifact before retrying.

### Parallel Condor merge submission, 2026-11-13

The active merge controls are in production/condor_20261113_v1. Cluster 9717366
contains 26 independent card jobs (20 complete OO inputs and six partial ppRef
pair inputs), without dependencies. Seven completed ppRef merges were reused
only after exact leaf membership, receipt identity, event totals, and output
SHA256 checks. Their relocation reports preserve the original ROOT provenance.

    condor_q 9717366

All 33 card destinations are indexed by merge_index.json. The frozen plan and
submission receipt are retained alongside the outputs at:

    <output_root>/merged_condor_20261113_v1/<sample>/<card>/

This separate destination avoids conflicts with earlier local merge processes.
The frozen worker payload contains its code, cards, and input plan; workers stage
and publish through XRootD and do not require mounted EOS or the submitting host's
scratch. Failures are held for inspection. A ROOT artifact without its completion
report requires reconciliation before retrying.

ppRef coverage is 5/500 shards for the seven main cards and 129/500 for the six
pair cards. Missing shards include deterministic Jet ID input failures, so these
PARTIAL subsets may be biased. No full-sample extrapolation is applied. Ratios
and derived corrections require matched shard membership and event limits.


## Full-sample response closure (2026-11-15)

`FullClosure_20261115_v1` freezes all 333 OO and 999 pp forests, with two files per
shard and uncapped production entries. It reruns the three U0 configurations
(OO integrated, OO split, pp inclusive), preserving original physical-event
A/B assignment. The pp card disables Jet ID explicitly. All new v6 cards opt in
to `DoublePrecisionCovariance 1`; historical cards retain float covariance.

Recovery DAG **9723708** is controlled in
`/afs/cern.ch/user/j/jvelazqu/condor/production/FullClosure_20261115_v1/full_dag_v5`.
It waits for old DAG **9720109** (`full_dag_v4`) and every associated worker to
drain before transferring ownership under the existing controller lock. The
recovery retains 834 production nodes (43 already marked DONE from independently
hash-validated receipts), three merge/closure nodes, and one NOOP drain gate.
Every productive branch, including all closure jobs, depends on that gate.
Its eight-worker cap reserves four slots under the shared twelve-worker budget.
No automatic worker retry is enabled.
The earlier DAG 9720102 failed during parsing, before any child submission; its
unused intents and logs are retained. Draft DAG directories are not active.

The scheduler-side diagnostic (`post_diagnostic_v1`, DAG 9723549) established
that `bigbird28.cern.ch` has no `/eos/cms` mount. The old filesystem-dependent
POST verifier therefore rejected successful workers. Recovery removes that
unusable POST step; native worker validation and mandatory independent XRootD
receipt, checksum, coverage, original-event-ledger, and ROOT checks before merge
remain unchanged. The analysis and downstream workflow archives are byte-identical
to v4. Later successes produced during drain are recognized by the native worker's
`ALREADY_COMPLETE` path, which verifies prior receipt identity and artifact hashes
without rerunning a forest event loop. Original artifact attempt paths are retained.

`recoverFullClosureDAG.py` prepares this controlled recovery; it is not a second
production owner. `fullClosureRecoveryGate.py` uses only AFS controls and scheduler
queries. It requires terminal metrics for the exact previous DAG and a successful
queue query showing no previous controller/workers, then checks the global worker
budget. A persisted 24-hour deadline bounds deferral. Scheduler uncertainty or
changed ownership blocks all productive descendants. Do not submit another copy.
The read-only status command below follows both the draining and pending controller,
and follows the new owner after handoff. `full_dag_v5/handoff.json` records the
actual transfer. [HTCondor documents drain/halt behavior](https://htcondor.readthedocs.io/en/lts/automated-workflows/dagman-interaction.html).

Recovery evidence is in `validation/preapproval/evidence_full_closure_20261115/`:
`post_scheduler_diagnostic.log`, `post_failure_receipt_audit.json`,
`recovery_plan.json`, `recovery_graph_audit.json`, and `recovery_tests.log`.
The complete recovery graph passed the installed DAGMan parser; 16 admission and
handoff tests passed, including corrupted-bundle and wrong-job negative cases.

Use `validation/preapproval/evidence_full_closure_20261115/check_status.sh` for
read-only monitoring. DAGMan owns production scheduling: do not launch another
production controller or another DAG for these same logical jobs. On a failure,
inspect the existing DAG/node identity, history and canonical receipts before
using a rescue workflow; never blindly reset submission intents.

`prepareFullClosureDAG.py` extends the existing frozen native worker and controller
receipts. `fullClosureWorker.py` verifies every expected production receipt,
original identity ledger and both folds, then invokes the existing ROOT merger,
standard projections, RooUnfold scan and C++ plotters. Partial production cannot
satisfy a merge. Input/support/covariance failures remain explicit; completed
jobs do not establish physics closure. Scientific failures publish diagnostics
before returning a failing status.

Outputs are under
`/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/FullClosure_20261115_v1`:
`merged_full/` contains verified separate A/B ROOT merges; each configuration in
`closure_full/` contains `projected/{A,B}_n{1,2}.root`, `closure_results.tar.gz`, and
`closure_receipt.json`. The archive contains response figures, jet-pT closure,
EEC spectra, split ratios/chi-squared curves where supported, original ledgers,
and diagnostic status tables. Results appear after the full parent set completes.


## FullClosure independent submission, 2026-11-16 (current)

At the user's explicit request, the old FullClosure DAG 9720109, pending recovery
DAG 9723708, their remaining workers, and diagnostic 9723718 were cancelled.
The user explicitly overrode the previous 12-worker limit and authorized all
remaining shards at once. A successful query of bigbird28 confirmed the old
campaign queue was empty before replacement.

`parallelFullClosure.py` owns the replacement through the shared controller lock
and `v6_submissions.json` entry `full_closure_parallel`. Controls, immutable
itemdata, logs, exact attempts, and submission acknowledgments are under
`/afs/cern.ch/user/j/jvelazqu/condor/production/FullClosure_20261115_v1/parallel_v1`.
This supersedes the active-DAG instructions above; keep those directories as
historical evidence and do not release or resubmit their controllers.

The complete audit retained 47 validated shards: 17 OO integrated, 17 OO split,
and 13 pp. The remaining 787 independent workers are 150, 150, and 487 respectively.
Each process reads one existing two-file shard (one file for the final short
shard), without an event cap. Every remaining process is submitted immediately;
there is no DAG, staged wave, materialization cap, or application concurrency
limit. Actual simultaneous execution depends on CERN scheduler capacity.

A separate checksum-bound `fullClosureReuse.py` control repairs completed-output
reuse without modifying the frozen analysis archive. The old native path copied
multiple artifacts to the same local name, so xrdcp failed on the second file.
The preflight verifies the exact frozen identity, all three required artifacts,
A/B source coverage, sizes and SHA-256 hashes, and an unchanged canonical receipt.
Only definite receipt absence invokes the original frozen event processor;
unreadable or invalid publications fail closed. Original attempt provenance stays
intact. The repository native worker is also corrected for future payloads.
A real three-artifact XRootD reuse check passed without forest access; 26 workflow
tests passed, and Condor dry runs materialized all 787 intended process identities.

Every configuration has a unique durable submission-intent token. Ambiguous
submission returns remain unresolved and cannot be retried automatically; inspect
queue and history using the exact intent before taking further action. Preserve
completed products and never blindly reset the index or controller state.

The three unchanged complete-only downstream submit descriptions are prepared
but are not submitted with production. Each configuration's merge/projection/
closure requires its complete canonical shard set (167, 167, or 500) and mandatory
artifact/identity audits; the complete campaign comprises 834 shards. Independent
production completion alone does not establish physics closure. Output paths
remain those documented above. `check_status.sh` now follows the parallel owner.


### OO completion and independent closure admission, 2026-11-16 UTC

Both OO configurations now have all 167 expected shards with verified canonical
receipts, identities, artifact sizes and SHA-256 hashes. Each covers the same
333 input files and 9,970,000 events; A/B totals are 4,985,002 and 4,984,998.
All 150 new workers per configuration terminated with exit zero. Their standard
error files are empty; one split worker was evicted and subsequently succeeded.
The audit is `validation/preapproval/evidence_full_closure_20261115/oo_completion_audit.json`.

`submitFullClosureFinalization.py` submits a completed configuration independently.
The original DAG also required only that configuration's parents; OO closure does
not wait for pp production. Before submission it rechecks all dependency hashes,
the frozen physics/workflow controls, exclusive current ownership, and an explicit
successful scheduler query showing no competing producers/closure. A durable
per-configuration intent precedes submission. An uncertain acknowledgment cannot
be retried automatically. Five finalization tests cover these state transitions.
The unchanged batch worker still performs the full physical-event ledger audit,
ROOT merge, projection, support/covariance gates, and closure scans.

At continuation, authenticated queries to bigbird28 failed with
`SECMAN:2007:Read failure during security negotiation` despite valid Kerberos
credentials. A longer network timeout did not resolve it. No authentication
policy was relaxed. `parallel_v1/finalization/controller_v1` holds the frozen
admission controls. A logged, bounded local process retries only pre-submission
scheduler admission for these two OO configurations, every 60 seconds between
attempts, until 2026-11-16 03:48:12 UTC. It stops if ownership changes, any input
changes, or any submission becomes uncertain. The durable `wait_status.json`
records progress; `waiter_launch.json` identifies its host/PID and command.
This is not a production DAG and imposes no limit on independent pp workers.
Do not launch a second closure submitter while these intents are pending.

### Manual OO hadd workflow, 2026-11-16 UTC

The user subsequently requested manual hadd, projections, and the discussed
plots. The scheduler had recovered and admitted OO jobs 9724961.0 and 9724964.0;
both were cancelled for this switch, and their absence was confirmed before
manual ownership was recorded. The admission retry process finished. Independent
pp production remains running; it is not eligible for a complete merge yet.

The local runtime is
`/tmp/jvelazqu/FullClosure_manual_20261116_v1/analysis` on lxplus992. Both frozen
archives were checked before extraction. The numerical analysis and projection
configuration is unchanged. The separately hashed operational merge overlay
selects actual `hadd -n 20` with `EEC_MERGE_BACKEND=hadd`; default merging behavior
elsewhere remains unchanged. ROOT 6.34 hadd has no object exclusion option, so
single-input TFileMerger filtering creates private scratch copies without
nonadditive metadata before hadd. ROOT matches bare object names in this filter;
every requested exclusion is checked, and the final schema/bin checks reject any
unintended histogram exclusion. The initial UPDATE/delete preparation was slow
and was superseded before any merge was published. Both OO workflows resumed
from their completed identity audit after every receipt, bundle, and extracted
ledger hash was revalidated. Old logs and checkpoint plans remain available.
Canonical metadata is restored afterward, and all existing per-bin, error,
schema, counter, checksum, and physical-event identity checks still apply.
Original shard files are never modified. Five integration tests pass, and a
weighted THnSparseD covariance fixture matches the original merger exactly.

Each complete OO configuration runs `condor/fullClosureWorker.py --config ID`
with the LCG_107 environment, retaining separate A/B folds. Runtime logs and
`manual_status.json` are beside the analysis directory. Evidence is under
`validation/preapproval/evidence_full_closure_20261115/manual_*`. A display-only
overlay removes an obsolete partial-sample label from the ratio plot macro.
The exact operational sources are frozen under
`parallel_v1/finalization/manual_controller_v1` with SHA-256 checksums. A bounded
local pp continuation waits for all 500 canonical receipts, then runs the same
manual workflow; its state is `pp_manual_status.json`. A separate completion
process runs the all-bin display and publication helpers after each workflow
finishes; its state is `review_status.json`. These local processes do not impose
a production-worker concurrency limit.

Merged files remain under campaign `merged_full/OOMC/CONFIG__A` and `CONFIG__B`.
Projected files and the results archive are published under
`closure_full/CONFIG` only after their corresponding workflow stages succeed.
`plotFullClosureAllBins.py` reuses completed scan vectors, frozen numerical
helpers, and the existing C++ drawing macros to cover all eleven stored intervals;
unsupported intervals remain explicit in its coverage inventory. A complete
input sample or successful workflow is not a physics closure qualification.
