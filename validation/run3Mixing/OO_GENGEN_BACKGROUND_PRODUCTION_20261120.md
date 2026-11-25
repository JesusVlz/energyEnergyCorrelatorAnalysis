# OO GenGen background production, 20 November 2026

The requested replacement runs only R4 GenGen with `BackgroundMethods 7`,
one complete forest per Condor process. The frozen input list contains 817
files and 99,668,000 events. Centrality edges are `-1 0 30 50 90 100`, and
both energy powers are calculated together. Inclusive distributions are obtained
by summing raw centrality-bin yields and the corresponding jet exposure before
normalizing; retain the sentinel and flow information when defining that sum.

The selected card is
[OO_MC_split_GenGen_allCones_fast.input](../../cards/R4/OO/background-optimized/OO_MC_split_GenGen_allCones_fast.input).
The native jet domain remains 40–5020 GeV, with the inherited reported bins
40–80, 80–120 and 120–160 GeV. Both EEC particles must have pT strictly above
2 GeV. All Pythia/HIJING origins and all 13 cone pairings are retained.

## Frozen campaign

- Campaign: `oomc_gengen_background_20261120_180307`.
- Controls: `/afs/cern.ch/user/j/jvelazqu/condor/production/OOMC/gengen_background/oomc_gengen_background_20261120_180307`.
- Outputs: `/eos/user/j/jvelazqu/HIN/eec-outputs/OOMC/oomc_gengen_background_20261120_180307`.
- Exactly 817 jobs, one CPU, 3000 MB RAM and 8000 MB scratch. The initial
  eight-hour ceiling was reduced in the live queue to one hour; see the scheduling update below.
- All processes are submitted together, without an application concurrency cap;
  actual concurrency depends on CERN scheduling and fair share.
- One retry is permitted. Workers verify source identity, checksums, complete
  event coverage, finite histograms and saved card settings before publication.
- Executable SHA256: `1a5711a036b5ba97d05d8c182eef507fba3e0fab110a548e69b9e979383af9ea`.
- Archive SHA256: `96d21bd611c6840da2a29aab83dbb7f25ed66cb20a1fc5cca8c1a9650cf16341`.

The complete-file worker check passed. The final scheduler receipt and
validation reports are retained with the controls and this record.

## Changes that reduce processing time

The pair loop first selects eligible particle indices in their original order,
avoiding calculations for pairs that would fail the existing pT threshold.
The selected-donor cache reuses accepted tracks while retaining ordinary hiBin/vz
matching, event cuts, donor ordering and jet vetoes. The cache is populated in source-entry order before signal processing, avoiding
repeated ROOT basket decompression from random first-use reads. Its retained
storage is bounded at 512 MiB; the complete pool occupies 149,177,272 bytes
(about 142 MiB). The two readers used only for reconstructed-jet vetoes skip
duplicate generator-particle reads. These reader changes are enabled only for
the focused cached GenGen configuration.

The card retains the jet and EEC histograms (`FilledHistograms 18`), event QA
and source coverage. It skips separate jet QA and the existing unfolding
covariance calculation. This production therefore supplies raw background
comparison terms, rather than a complete final statistical covariance model.

The old ordinary mixer exposed only the first donor file's 30,097 entries
(28,293 eligible). The explicit single-file HIJING list preserves that effective
pool and avoids staging three unused files. Pure HIJING donor particles are
labelled as background by provenance even when their stored `sube` is zero.
The signal, reflected and perpendicular origins are unchanged.

`MixingSeed 12345` and each immutable input ROOT UUID determine the per-file
random stream, including its first donor-start index. All 817 derived seeds
are distinct. Retrying a file preserves this stream regardless of staging path.

## Validation

The final reference retains the original pair loop, histogram mask, QA and
covariance work. Both reference and optimized executions use the same fixed
seed policy and audited pure-donor origin convention. On identical 500 events:

| Execution | Wall time | User CPU | Peak RSS |
|---|---:|---:|---:|
| Reference | 99.16 s | 92.58 s | 577,588 KiB |
| On-demand cache | 38.96 s | 35.04 s | 410,500 KiB |
| Final sequential cache | 5.01 s | 2.17 s | 501,608 KiB |

The final version is 19.79× faster in wall time and 42.66× in user CPU on
this startup-dominated sample; this is not a full-campaign completion estimate.
The sequential cache fill takes about 1.03 s and all 1,066 donor consumptions
are cache hits. Its output also matches the validated on-demand cache exactly. Exact comparisons pass for EEC
coordinates, contents, squared errors and entries, jet counts, source exposure
and event QA. All 26 pairing/power channels are populated. The EEC has 40,074
fills and 8,038 allocated bins in both runs. There are no pure-donor origin
violations. A separate comparison with the origin correction disabled verifies
unchanged totals after collapsing only the affected mixed-cone origin axis.

Source-extracted regressions cover the pair loop and bounded cache, including
edge cases, ordering, cache saturation and disabled settings. The focused
campaign preparer has five passing unit tests. Native reader guard checks and
the final compiled reference/optimized comparisons also pass.

Evidence is retained under
[results/2026-11-20-gengen-background-performance](results/2026-11-20-gengen-background-performance).
The campaign installation additionally requires successful processing and
validation of every event in a complete source forest using its frozen worker.

## Interpretation

The Run-3 generator factor retains the existing unity policy; stored event
weights are not applied. The final normalization prescription remains a separate
physics decision. This optimization does not establish closure or validate a
new weighting convention.

Keep the per-file ROOT products and their exposure information. File-block
resampling is conditional on the common donor pool; repeated embedded
backgrounds and donor reuse require additional treatment for final uncertainty
coverage. Preserve raw reflected terms and qualify any reflected-cone scale
before interpreting the subtraction. Existing completed OO products remain
separate; pp jobs are unaffected by this replacement.

## Complete-file measurements

The final frozen worker processed and validated all 38,000 events of input 166
in 24.59 s end to end (23.796 s within the card task), peaking at 554,444 KiB RSS.
Independent ROOT checks confirm exact source coverage, zero truncation, 40,405
selected jets, matching weighted exposure, 3,030,268 EEC fills and all requested
cone/origin/centrality axes. The 108,000-event and largest 167,000-event forests
completed their native analyses in 14.65 s and 21.87 s, with peak RSS 524,744 and
531,740 KiB. These use locally staged inputs; batch transfer, startup, output
publication and queue waiting add time. Earlier on-demand-cache full runs were
stopped intentionally after final-version validation passed.

## Submission

Submitted at 2026-11-20 18:06:30 UTC as cluster **9773201**, processes 0–816.
The scheduler acknowledged all 817 jobs. Queue verification confirms one distinct
input index per process and the frozen resource requests. See the saved
submission receipt and timestamped queue verification in the evidence directory.

Independent ROOT inspection of both native full runs confirms all 108,000 and
167,000 source entries were read, one input opened per run, zero truncation and
saved production event cap 0; see `native_full_coverage_checks.json`.

## Scheduling update: 20 November 2026, 13:32 America/Chicago

All 817 jobs remained idle with zero starts and no holds. The main CERN
negotiator explicitly listed this account as share-limited in three consecutive
cycles. At the diagnostic snapshot, 176 running pp jobs used 704 CPU units;
the parent CMS u_zh.users group used approximately 53,000 against an effective
share of approximately 22,000. This is fair-share scheduling, not an explicit
704-CPU user ceiling (the advertised user Ceiling is -1).

Live idle OO jobs were updated in place to MaxRuntime 3600, JobFlavour
microcentury and JobPrio 10. A reschedule request was sent. This prioritizes OO
within the user queue and removes an unnecessarily long runtime requirement;
it does not override CERN accounting. Running pp jobs were not changed.
The original frozen submission controls retain their historical values;
`scheduling_adjustment_20261120.json` records the verified scheduler override.
