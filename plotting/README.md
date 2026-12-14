# Histogram projection and plotting

This directory contains the histogram manager, drawing library, ROOT macros,
and Python plotting tools. Run commands from the repository root in a ROOT
or CMSSW environment; Python tools additionally require PyROOT.

```bash
make -C plotting
```

`EECHistogramManager` projects and loads analysis histograms. Its unfolding
covariance loader accepts both `THnSparseF` and `THnSparseD` and reports a
missing or incompatible covariance object instead of using an unchecked cast.
The producer's optional precision setting is described in the
[source README](../src/README.md).

## Run-3 jet selection, calibration, and veto plots

`plotRun3JetQA.C` reads merged analyzer files produced with `Run3JetQA 1`.
It plots cumulative and independent selections, calibration stages for a
fixed selected jet population, selected WTA eta/phi, and detector-veto maps
and event counts. Selection ratios share the same event exposure; they do
not receive independent/binomial error bars. Jet ID disabled in pp MC is
explicitly labelled, and inactive ID stages are omitted.

```bash
mkdir -p figures/run3_jets
root -l -b -q \
  'plotting/plotRun3JetQA.C("merged_OO.root","figures/run3_jets/OO",-1,100)'
root -l -b -q \
  'plotting/plotRun3JetQA.C("merged_pp.root","figures/run3_jets/pp",-1,0)'
```

Activity ranges are half-open: `[-1,100)` selects integrated OO and `[-1,0)`
selects pp. Selected eta/phi plots require the six exact jet-pT intervals
10-20, 20-30, 30-40, 40-80, 80-120, and 120-160 GeV from the new producer.
Veto occupancy ranges must align with the stored activity boundaries
`{-1,0,30,50,90,100}`. Older files without the new histograms report missing
inputs and skip those panels. Plots use weighted yields per bin width;
veto occupancy and event counts are unweighted. PNG/PDF figures, a
`<prefix>_numerical.root` file, and veto-event CSV accompany the plots.

`plotOOJetVetoMap.py` displays the nonzero support of the configured OO veto
map and compares it with the pinned payload. Its provenance JSON must provide
`inputs.integrated.path` and `inputs.integrated.sha256`; the merged input must
contain the configured map and `VetoMapFile`/`VetoMapKey` metadata.

```bash
python3 plotting/plotOOJetVetoMap.py \
  --provenance /path/to/provenance.json \
  --output-prefix figures/run3_jets/OO_veto
```

## All stored jet-pT intervals

```cpp
plotRun3JetKinematicsAllBins(input, prefix, jetLevel,
                            activityLow=-1, activityHigh=100);
```

`jetLevel` is `"Reco"` for RecoReco inputs or `"Gen"` for GenGen inputs.
This macro reads native `inclusiveJet` histograms for the v6 ordinary-jet
profile: minimum pT 10 GeV, maximum 5020 GeV, WTA axis, |eta| < 1.6,
`MatchJets 0`, `JetUncertainty 0`, and `JetPtWeight 0`. It requires the
11 card intervals with edges `{5,10,20,30,40,80,120,160,200,300,500,5020}`
and the native 5 GeV pT bins through 500 GeV.

It draws pT, eta, and phi separately for each interval and a pT overview,
preserving weighted counts and Sumw2. The 5-10 GeV interval is outside the
selection. The 500-5020 GeV interval aggregates native overflow; it cannot
resolve sub-bins or isolate the exact upper endpoint. Numerical ROOT and
coverage CSV files accompany the figures. Use `activityLow=-1` and
`activityHigh=0` for pp, and create the prefix's parent directory first.

## Tracking and pair-correction payload views

```cpp
plotRun3TrackingTables(input, outputDirectory, system, workingPoint);
plotRun3PairEfficiency(input, prefix, system, selection,
                      activity=0, jet=-1,
                      sampleLabel="Candidate; full training sample");
```

Both tools accept `system="OO"` or `"pp"`. The tracking plotter displays
existing efficiency, fake, secondary, and multiple-reconstruction tables:
OO uses eta/pT/hiBin tables and pp uses eta/pT tables. It preserves payload
bin contents and errors without deriving or averaging corrections.

The pair plotter reads an existing residual n=0 pair payload and its support
mask. It requires exact 6-8 and 3-4 GeV particle-pT cells, matching collision
system and track selection metadata, and valid activity/jet indices.
`jet=-1` selects jet-independent pairs. Unsupported cells are omitted;
horizontal bars represent bin widths and finite-training uncertainty is not
estimated. This quantity uses pair yields, without EEC momentum weights.
Create the prefix's parent directory before running the pair plotter.

## Response plots and existing guides

`Run3ResponsePlotTools.h` supports OO and pp reference MC and labels pp
samples with disabled Jet ID. Native jet-response slices extend over all
11 stored intervals when `MinJetPtCut` is 10 GeV; flattened response and
covariance displays mark jet-pT block boundaries while retaining guard bins.
Pair-response plots retain their existing 40-160 GeV reporting intervals.

See [response plotting](README_Run3Response.md),
[tracking and EEC plotting](README_Run3Tracking.md), and
[MC weights](README_Run3MCWeights.md) for the existing workflows and input
contracts. Generated plots, ROOT products, and study artifacts are separate
from the source files documented here.

## 7D — DATA refolding following the PbPb analysis note

`produceDataRefoldingAN.py` and `drawDataRefoldingAN.C` adapt the paired
ratio/iteration panels of `drawUnfoldingChi2Test.C` and AN2023_081_v13
Figures 115–116 (n=1), 123–124 (n=2). Rendering uses `JDrawer.h`.
The saved November 30 inclusive DATA scans are the inputs; no forest jobs
or new background-transfer fits are needed.

Current products are in `figures/OO_pp_DATA_refolding_7D_AN2023_081/` and
`projected/DATA_refolding_7D_20261201/`. There are eight PDFs: pp and three
OO centralities for each exponent. Each has three pages, for track
thresholds 2, 2.5, and 3 GeV. Columns show reporting jet-pT bins 40–80,
80–120, and 120–160 GeV; ratios are above the N=1–20 iteration scans.
OO overlays the working N=5 with 4/6. pp overlays candidates 5–8, with no
nominal selected. The 160–200 GeV control is saved in ROOT and CSV.
`DataRefolding_7D_review.pdf` combines the 24 pages, ordered by exponent,
then pp and the three OO centralities. Logarithmic chi2 axes resolve the
candidate region; raw window-yield ratios are printed on the ratio panels.

The forward projection is `P_ij = A_ij / T_j`, followed by `P*u_N` in
weighted counts, using every retained truth bin before selecting measured
jet bins. This preserves efficiencies and migration across the OO measured
40–200 GeV boundary. The matched-column normalization in the old
`determineNumberOfUnfoldingIterations.C::forwardFold` would remove these
efficiencies and assumes a common measured/truth layout, so it is not used.
The explicit `handleFakes=false` check reproduces the saved RooUnfold3.0.5
algorithm: no separate fake subtraction or additive fake component.
Agreement here cannot validate that fake-treatment choice.

As in the AN, each angular distribution is normalized separately with
`FindBin(0.008)..FindBin(0.39)`, inclusive, using count sums (density width
integrals). Actual native bin edges are recorded in `validation.json`.
The AN diagnostic chi2 is the fixed-unity ratio score in that angular-center
range, checked against `TH1::Chisquare`. Its errors use the full fixed-response
refolded covariance `P*C_unfolded*P^T`, then independent histogram-ratio
propagation with fixed normalizers. Shared DATA/refolded fluctuations,
normalization uncertainty, and response-MC statistics are omitted. No p-value
or fitted degrees of freedom is inferred. Raw refolded/measured ratios and
window-yield ratios are also retained; this is an inclusive DATA diagnostic,
not a background-subtracted result or final iteration selection.

The production command, from the repository root, requires a fresh numerical
output and fresh figure/canvas targets. `inputs.json` records the 24 exact
scan paths and hashes; eight scans were retained from the removed remake.

```bash
bash validation/run3Workflow/offline_runtime.sh python3 plotting/produceDataRefoldingAN.py
```

For a new numerical production, create a new product directory, copy the
current `inputs.json` into it, and pass `--product NEW_PRODUCT_DIRECTORY
--figures NEW_FIGURE_DIRECTORY`. To redraw existing validated values:

```bash
bash validation/run3Workflow/offline_runtime.sh root -l -b -q \
  'plotting/drawDataRefoldingAN.C("projected/DATA_refolding_7D_20261201/data_refolding.root","NEW_FIGURE_DIRECTORY","NEW_CANVASES.root")'
```

Validation reproduces N=5 unfolding and covariance in all 24 channels,
checks the DATA Jacobian, the exact RooUnfold response probabilities and
vector folding, training projection, measured-total conservation, ROOT's
constant-one score, fixed scored-bin support, and all eight three-page PDFs.
`metrics.csv`, `validation.json`, `data_refolding.root`, and `canvases.root`
provide the numerical and graphical backing. `replacement_receipt.json`
records removal of the 160 Jussi remake PDFs and their four tools; the
original 91 November 30 PDFs and native projections were retained.

## AN sections7D–9: background, closure, uncertainties and results

The current section review and exact coverage are documented in
[the section index](../projected/AN_sections_20261201/README.md).
The collection is partial physics output, not a final OO/pp measurement.
The section reports distinguish plotted diagnostics, conditional corrected
signals, missing MC constituents, and unevaluated DATA systematic sources.
No unavailable correction is replaced by unity and no missing uncertainty
is replaced by zero.

The entry points are:

- `produceANBackgroundSignal.py`, `drawANBackgroundSignal.C`:7E measured
  background-shape tests, total/background fits, peak/shift evidence,
  conditional scale factors, and supported inclusive/background/signal and
  mixed/perpendicular signal comparisons. A separate unsplit GenGen
  subtraction baseline is explicitly not post-unfolding adjustment validation.
- `produceANFullClosure.py`, `drawANFullClosure.C`:7F audited input contract,
  corrected/particle-signal panels and OO/pp double closure. Actual full-chain
  RecoRecoMC and same-validation-fold GenGen signal inputs are required;
  existing inclusive RecoGen unfolding scans are rejected.
- `produceANSystematicsResults.py`, `drawANSystematicsResults.C`:8A/8B use
  the [canonical repository source policy](../projected/AN_sections_20261201/source_review/systematic_source_policy.md)
  and the [evaluated-input contract](../projected/AN_sections_20261201/source_review/systematic_input_contract.md).
  8A displays each evaluated source's final varied/nominal result, after all
  affected unfolding, background subtraction and normalization steps. 8B uses
  exactly the same evaluated sources and the label "Evaluated systematic
  uncertainties." Statistical uncertainties stay separate. OO/pp inputs require
  documented inter-system nuisance correlations, saved final numerator and
  denominator readbacks, and the same pp realization across OO centralities.
  Source names/IDs, angular groups and explicitly referenced repository
  prescriptions are preserved; AN examples do not activate legacy sources.
  The [supplied DATA inventory](../projected/AN_sections_20261201/source_review/data_outputs_inventory.json)
  found no evaluated variations in `eec-outputs/OODATA` or `ppDATA`; no source
  shift or combined systematic band is assigned. Section9 remains conditional.
  The subsequently supplied [authoritative nominal DATA files](../projected/AN_sections_20261201/source_review/latest_data_inputs.json)
  exist at the exact group-storage URLs recorded in the November30 projection
  run; the empty-folder observation applies only to the earlier eec-outputs
  locations. Their native covariance threshold convention needs producer and
  projection review, so historical 7D/7E/9 statistical errors remain conditional.
- `assembleANReview.py`:verify reported PDF hashes/page counts, assemble the
  available section PDFs with a coverage page, and record the source/report
  hashes. Existing7D products are reused.

Current7E and conditional9 signal products use track pT>2GeV. The7D review
also contains2.5/3GeV pages. Final signal normalization for9 uses native
FindBin(0.008)..FindBin(0.39), bins5..27, with the full normalization
Jacobian. The7E decomposition preserves its documented common-inclusive
normalization; it is not mistaken for signal unit-area normalization.

Each consumer has fresh-output checks and section-specific instructions in
its generated artifact directory. Run ROOT/Python through
`validation/run3Workflow/offline_runtime.sh`. After all section reports are
ready, assemble fresh review outputs with:

```bash
bash validation/run3Workflow/offline_runtime.sh python3 plotting/assembleANReview.py
```

Missing inputs are listed in the section reports and the master manifest.
Nominal tracking tables, track selections and pair corrections stay fixed.
Single-track efficiency, track-selection and residual pair data/MC variations
remain owner-deferred, alongside the earlier JER deferral. Pair-table statistics
stays a separate pending component under `trackPairEfficiency`; it is not newly
relabeled as owner-deferred. Deferred and missing sources contribute no
zero-valued placeholders. Residual MC nonclosure needs an assessed full-chain
7F result, an explicit uncertainty assignment and a double-counting review.
Old planning percentages are not evaluated DATA inputs.

The current 8A/8B status and summary JSON bind the policy and DATA inventory by
SHA256, with their previous records preserved in
[`status_before_owner_policy`](../projected/AN_sections_20261201/source_review/status_before_owner_policy).
[Software validation](../projected/AN_sections_20261201/source_review/systematic_policy_software_checks.json)
passed 37 checks, including in-memory final-ratio readbacks and shared-pp
consistency. [The metadata binding proof](../projected/AN_sections_20261201/source_review/systematic_status_binding_validation.json)
records that six existing physics ROOT products stayed unchanged and no
systematic source was activated. This proof establishes software behavior
and metadata consistency, not an evaluated DATA uncertainty band.


## Latest merged DATA and explicit threshold covariance

`prepareANLatestData.py` binds the two owner-supplied merged DATA files by SHA256
and UUID, checks native nominal EECs and jet exposures against the original
projections, and creates fresh explicit-threshold covariance copies. The latest
proofs and24 N1–20 scans are in `projected/AN_latest_DATA_20261201/`. Legacy
covariance matrices and all historical products are retained. DATA producer
lineage remains unverified; new statistical errors use a documented per-jet
inclusive covariance convention, not a complete event/background covariance.

`produceANBackgroundSignal.py --input-dir projected/AN_latest_DATA_20261201`
uses these fresh fits/scans. Factor coverage and panels are derived from actual
support; undefined inverses produce no correction. Higher-threshold background
transfer, MC validation and the n1-to-n2 shift assumption remain pending.

`produceANSystematicsResults.py --pp-prescription unsubtracted` preserves the
repository's nominal pp signal definition. `--pp-prescription mixed-subtracted`
produces a separately labeled conditional comparison in a different output base.
Both keep pp N5–8 as candidates. Neither turns missing sources into zero
uncertainty; 8A/8B share the same evaluated sources and use the canonical policy.

Current merged-DATA/pp-MC reviews and the exact missing full-chain requirements
are under `projected/AN_sections_20261201/source_review/`. The new MC projector
and verified unfolding adapter require receipt-bound physical folds and explicit
covariance semantics. OO and pp particle-level subevent conventions differ.
