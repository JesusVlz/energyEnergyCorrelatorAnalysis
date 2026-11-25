# OOMC R4 configurations

This directory contains 26 configured analyzer cards, six pair-corrected card
templates, and two OO-only unfolding-study templates. All paths in cards resolve
from the repository root. No analysis jobs are submitted by creating this set.
`catalog.json` records source cards, exact overrides, hashes and HIJING lists.

Use `integrated` for `CentralityBinEdges -1 100`, and `split` for
`-1 0 30 50 90 100`. Split outputs contain the 0-30, 30-50 and 50-90 percent
intervals plus bookkeeping bins. The broad integrated interval is a selected-event
storage interval, not a certification of percentile acceptance. Both powers n=1,2
are filled in each card. The jet-pT reporting range is 40-160 GeV, with the inherited
response migration bins retained; this is not the extended 10-160 GeV v6 profile.

| Directory | Files | Purpose |
|---|---:|---|
| `jet-qa` | 2 | Jet QA, calibration closure and jet response; mask 67 |
| `measurement` | 2 | RecoReco EEC and reflected/perpendicular/mixed components |
| `mc-closure` | 6 | RecoGen, GenReco and GenGen comparisons without cone backgrounds |
| `background-closure` | 2 | Ordinary GenGen all-cone components, including reflected cones |
| `background-benchmark` | 2 | Strict bounded GenGen NH/vz mixed/perpendicular benchmark |
| `particle-response` | 2 | Track-pair angle/momentum matching; mask 279 |
| `response` | 4 | RecoGen response: nominal truthGuard5 and truthGuard10 comparison |
| `pairs` | 6 | Nominal/Loose/Tight RecoReco+RecoGen pair-preparation inputs |
| `corrected-templates` | 6 | Matching selections, integrated/split; pair payload still required |
| `unfolding` | 2 | Response-marginal and ordinary-GenGen study manifests, eight OO channels each |

## Existing HIJING inputs

Ordinary mixed-cone cards use
`mixingFileList/OO2025_HIJING_MC_pool_pilot_A.txt` (four files), as in the existing
OO MC production. This list is a file reference: the ordinary matcher does not
apply the historical event-level pool-A ledger, and the A/B list names do not
establish independent whole-file pools.

The strict NH/vz benchmark uses
`mixingFileList/OO2025_HIJING_MC_pool_pilot.txt` (33 files), with native event and
observed-background overlap screening. All referenced donor files were checked
for accessibility/nonzero size, and there is no path overlap with the new 817-file
signal list. This does not certify hidden embedding-source independence.

The strict benchmark retains its 10000-signal/100000-pool limits and partition
policy 0. It is a bounded comparison, not a full-file production configuration.
Its integrated/split ledger prefixes are distinct under `output/`; use a new
prefix for each run/shard. The analyzer refuses to overwrite existing ledgers.
Run through the existing closure-pilot workflow with the supplied configuration.

## Pair preparation and application

The six pair cards have `MaxEventsPerFile 0` (uncapped), replacing the source
cards' 10000-event cap. Other settings are inherited. They retain reconstructed
jet pT 40-160 GeV and source-event centrality bins 0,30,50,90,100. The same exports
support inclusive and split validation; no second integrated pair-export sample
is necessary. Use the native `validation/run3Pairs/export_forest.py` and matching
`pair_counts.py` workflow. Export wrappers can override event limits; supply the
intended full-file limit explicitly. Histograms alone are not the pair tables.

Derive tables from n=0 momentum pair counts with event and single-track factors,
using common reconstructed jets and independent physical-event training/holdout
folds. Do not derive a table by dividing energy-weighted EECs. Qualify the map over
the full application domain before enabling it; the 40-160 GeV training domain
does not automatically cover the response's high-pT migration region.

`corrected-templates/*.input.in` already contain the selected HIJING list, but
retain `@PAIR_PAYLOAD@`. Supply an independently qualified OO payload for the
matching Nominal/Loose/Tight selection using `cards/build_r4_catalog.py materialize`.
A single-track efficiency table is not a residual pair table.

## Response and unfolding

Response cards create input histograms and covariance; they do not unfold.
Produce synchronized independent A/B physical-event folds, project each power and
activity, then resolve the paths and split evidence in `unfolding/*.json.in`.
Use `validation/run3Unfolding/run3_study.py` for the two-direction iteration study.
The ordinary-GenGen test additionally needs its four matching ordinary reference
products. The JSON templates contain OO channels only, with all four activity
selections and both powers. Final background adjustment/subtraction is downstream
of jet-pT unfolding, followed by normalization.

## Weighting and validation

The new QCD sample stores varying event weights. The current analyzer's Run-3
branch in `src/EECAnalyzer.cxx` still assigns the generator factor to one.
These cards preserve that code policy; establish the applicable event-weight
prescription before interpreting production spectra, responses or closure.

All analyzer cards are checked with the existing R4 parser/validator, their
mixing paths are resolved, and no configured `.input` contains template tokens.
The original generated catalog remains separately managed by
`cards/build_r4_catalog.py`; its check excludes this user-maintained `OO` subtree.
`validation.json` records the checks performed for this card set.
