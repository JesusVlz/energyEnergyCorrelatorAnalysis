# Focused OO decomposition versus subtraction study

> **Superseded plan:** The final authorized production is GenGen-only. Its scope,
> optimized card, campaign replacement and validation are recorded in
> [OO_GENGEN_BACKGROUND_PRODUCTION_20261120.md](OO_GENGEN_BACKGROUND_PRODUCTION_20261120.md).
> The RecoGen recommendation and campaign-preservation instructions below are
> historical planning statements, not instructions for the released campaign.

Planning and code-review record, 20 November 2026. This document does not change
the active Condor campaigns. The target is all 817 frozen OO input forests,
99,668,000 source events, R4, both energy powers, inclusive and split centrality.

## Recommended processing unit

Run one RecoGen all-cone analysis per input forest. Reconstructed jets keep the
measurement selection; generator particles provide the Pythia/HIJING origins.
Store every cone pairing and origin category in the same pass. Do not run
separate cards for SS, SB, BB, powers, subtraction methods, or inclusive centrality.

| Setting | Proposed study |
|---|---|
| McCorrelationType | 1, RecoGen |
| BackgroundMethods | 7: reflected, perpendicular, mixed |
| SubeventCut | 2: retain every origin |
| WeightExponent | 1 2 |
| CentralityBinEdges | -1 0 30 50 90 100 |
| MaxEventsPerFile | 0 |
| EEC particle threshold | Both particles strictly above 2 GeV |
| Reporting bins | 40–80, 80–120, 120–160 GeV |
| Native jet-pT domain | Initially retain 40–5020 GeV for reference parity |
| Generator-particle corrections | Unity tracking and pair factors |
| Reconstructed-jet corrections | Retain JEC, ID, veto, eta and WTA selection |

Sum raw centrality-bin yields and exposures before normalization to obtain the
inclusive result. Preserve the sentinel and 90–100 bins and flow slots. Summing
regular bins corresponds to the stored [-1,100) interval; unrestricted selected
totals additionally need flow bins. Compare these projections against the old
integrated configuration on identical events before relying on the replacement.

This is 817 focused executions. The current broader suite contains 18,791
executions for 23 different configurations; those include other physics tasks.
The ratio of task counts is not an elapsed-time speedup estimate.

## Remove unnecessary work in priority order

1. Prefilter only the EEC pair inputs at strict pT > 2, preserving their original
   order. Currently particles above 0.5 enter quadratic loops and are rejected
   after distance and metadata calculations. Keep lower-pT particles for any
   retained QA or independent NH matching definition. Cache the pair threshold.
2. Replace the existing unfolding covariance with compact joint method/truth
   event statistics for this study. The old calculation performs
   2 powers × 8 thresholds × 32 × 32 = 16,384 sparse fills per selected jet,
   including zero products. It combines all cone pairings into one vector and
   does not supply the needed method-versus-truth covariance. Setting
   SkipCovarianceMatrix 1 alone is a central-value benchmark, not a complete
   uncertainty implementation.
3. Use the study histogram mask (18: jets and EEC), with the independent source
   coverage and selection counters retained. Avoid track/cone-density QA,
   response matrices and systematic copies in this production. Validate required
   exposures before adopting the smaller mask.
4. Cache selected HIJING donor particles and eligibility metadata once per
   worker. Avoid repeated generator-particle reads through the extra jet-veto
   reader. Preserve donor identities, selection, order and matching behavior.
5. Cache invariant configuration/axis calculations. A pair correction, when
   enabled, is common to n=1 and n=2 and need not be evaluated twice.

### Measured covariance-only experiment

Using the frozen executable and the first 500 source events in the first OO
forest, RecoGen same-event processing gave:

| Configuration | First wall time | Reverse-order repeat | Repeat user CPU |
|---|---:|---:|---:|
| Existing unfolding covariance | 11.52 s | 9.11 s | 7.56 s |
| Covariance disabled | 1.89 s | 2.35 s | 0.75 s |

The repeat is 3.88 times faster in wall time and 10.08 times in user CPU. All
31,802 EEC fills, 4,342 allocated EEC bins, contents and sumw2 agree exactly in
both comparisons, verified using explicit C++ sparse-bin overloads. The initial
PyROOT comparison emitted an overload-related signal; the independent C++
comparison supersedes it. Native analyzer executions all returned zero.

This isolates one cost on a small same-event sample, with remote-input startup
and cache effects. It does not measure all-cone speed or include the proposed
replacement statistics. The missing covariance histogram is an intentional
benchmark difference, not a claim of full output equivalence. Evidence is in
[report.json](results/2026-11-20-decomposition-performance/report.json), alongside
the cards, logs and timing records.

The frozen OO executable is already compiled with -O2, verified from its DWARF
producer flags. Rebuilding unchanged code with optimization is not the solution.

The current full-cone loop has six self-pair and seven cross-pair sets. At equal
cone occupancy it visits approximately 20 times as many candidate pairs as the
same-cone calculation. Donor I/O adds further cost. Profile stages separately;
do not infer all-cone timing from the same-event benchmark.

## Execution and resource choice

Start by measuring one CPU per file. The current 806 running OO jobs were
allocated 3,224 CPUs while using approximately 800; the grouped driver runs one
single-threaded analysis at a time. Reported RSS was approximately 977 MB median
and 1,221 MB maximum, but that is not a peak-memory guarantee for a new cache.

Benchmark a 1 CPU / 3 GB worker, then choose memory from the measured maximum
including donor caching, serialization and output validation. Scheduling remains
subject to CERN allocation and fair share.

An alternative is four independent file workers per 4 CPU job, producing 205
jobs for 817 inputs. Stage the shared donor pool before forking, or add proper
cache locking. The current cache is not safe for simultaneous initial writers.
Use this only if measurements or scheduling favor it; it does not reduce CPU
work and cannot be injected into already-running frozen workers.

Do not split events by changing MaxEventsPerFile: it limits a prefix starting at
zero. Proper entry ranges require explicit offset support and exact coverage
and deterministic-mixing tests. Whole-file tasks are the simpler first choice.

## Physics and statistics that must survive optimization

For the same-jet raw origin bins, SS=C0, SB=C1+C2, BB=C3. Check T=SS+SB+BB.
For each two-cone mixed or perpendicular estimator, retain all five terms:

    B = 0.5*(JC1 + JC2 + C1C1 + C2C2) - C1C2
    S = T - B

Compare B with SB+BB, and S with SS, on the same selected jet exposure and
weighting. Preserve both ordered mixed-origin categories and merge them once.
Keep raw reflected JR and RR components. The existing reflected prescription
uses JR divided by a scale; do not silently invent JR-RR or borrow an unqualified
OO scale. Use direct raw projections so automatic background-shape stabilization
in the histogram manager does not enter unnoticed.

The current ordinary cards match hiBin/vz, not NH/vz. Changing this prescription
is a physics study, not a speed optimization. Fix donor identities during parity
tests; changing caching or job layout must not silently change assignments.
Pure-HIJING donors have stored sube=0 in the checked sample and must be labelled
background by verified source provenance. Preserve event/donor identities and
reuse counts. The strict closure pilot already has provenance-aware matching but
is GenGen-only, excludes reflected cones and has signal/pool caps; it is not a
full-production RecoGen switch.

Retain compact joint event contributions or sufficient moments for truth,
methods and jet exposure. State which uncertainties condition on the fixed donor
pool; donor reuse and repeated embedded backgrounds cannot be treated as fresh
independent events. Benchmark the statistics representation as well as the EEC
loop so output size does not become a new bottleneck.

The current frozen analyzer forces the Run-3 generator factor to unity despite
varying stored event weights. Keep the policy identical in performance parity
tests, but resolve and document the sample weighting before interpreting a final
physics study. Optimization does not establish the weighting prescription.

## Existing output reuse

- RecoGen without auxiliary cones: same-event truth reference at reconstructed
  jet level, subject to matching selection, weights and exposure.
- RecoReco all-cones: reconstructed-track method comparison, without truth labels.
- GenGen all-cones: generator-jet cross-check. Inclusive method totals and
  same-event truth remain usable despite the donor-origin error; origin-resolved
  mixed-cone diagnostics are misclassified.
- Existing PASS receipts remain the checkpoint boundary for any later campaign
  replacement. Do not cancel or overwrite outputs to implement this plan.

## Benchmark required before a new production

Use identical frozen events and donor assignments for the reference and optimized
RecoGen all-cone paths. First compare raw contents, sumw2, event/jet exposure,
truth-sum residuals, all cone terms, centrality aggregation and method/truth
statistics. Time pool preparation, signal reads, donor matching/reads, pair loops,
statistics, staging and publication separately. Then run at least three complete
forests spanning input size and measured multiplicity/centrality workload.

Use measured events/second, peak memory, output size and observed running slots
to estimate CPU-hours and elapsed completion time. Include scheduling delays;
the existing new response campaign was waiting despite satisfiable requirements.
No production ETA or all-cone speedup is established by a short same-event test.
