# pp MC R4 cards

35 runnable analyzer cards, nine qualified-pair-payload templates and two
pp-only unfolding templates. Requested report bins: 10-20, 20-30, 30-40,
40-80, 80-120 and 120-160 GeV, with both n=1 and n=2. No mixed cones.
Run card paths from the repository root. Creating this set submits no jobs.

Input snapshot:
`/eos/user/j/jvelazqu/Foresting/ppMC/ppMC_QCD_pThat15to1200_PPrefProd_prod_v1.txt`
(183 files, 58,815,000 events at inventory time). `catalog.json` pins this list,
source cards, correction payloads and every generated card. The source production
may acquire more files; refresh and validate the inventory before a new campaign.

## Card families

| Directory | Runnable / templates | Purpose |
|---|---:|---|
| `jet-qa` | 2 / 0 | Inclusive jet QA and a separate matched jet response |
| `measurement` | 3 / 0 | Nominal/Loose/Tight single-track-corrected RecoReco EEC |
| `mc-closure` | 5 / 0 | RecoGen, GenReco, GenGen, plus matched-only RR/RG comparisons |
| `tracking-closure` | 9 / 0 | Three selections: single-only RR/RG and preliminary pair-on RR |
| `pairs` | 6 / 0 | Nominal/Loose/Tight RR/RG residual pair-table derivation inputs |
| `particle-response` | 3 / 0 | Selection-specific track-pair angular/momentum response |
| `response` | 2 / 0 | EEC and jet-pT unfolding response; truth guards 5 and 10 GeV |
| `unfolding-reference` | 2 / 0 | Ordinary RG/GG references with the required 2 GeV track cut |
| `background-closure` | 3 / 0 | RR/RG/GG reflected and perpendicular cone components |
| `corrected-templates` | 0 / 9 | Selection-specific updated-map closure, spectrum and cone cards |
| `unfolding` | 0 / 2 | Two-fold response-marginal and ordinary-GenGen study manifests |

All cards use pp MC (`DataType 12`), inclusive `CentralityBinEdges -1 100`,
R4 WTA, jet |eta|<1.6, track |eta|<2.4, strict pair pT>2 GeV, Jet ID/JEC/veto ON,
L1FastJet OFF, trigger OFF and `MaxEventsPerFile 0`. Nominal/Loose/Tight keep their
matching single-track tables and vertex-significance limits 3/5/2. No pp centrality
splitting is introduced. The shared response axis is
`5 10 20 30 40 80 120 160 200 300 500 5020`, report indices 1-6, reco guard 10 GeV.
Most cards retain jets up to 5020 GeV for migration support. Tracking-closure cards
and their new-map templates restrict the application to 10-160 GeV to compare the
existing tables on a common domain. Low-pT acceptance/retention still needs MC validation.

## Jet QA and two kinds of response

`jetQA.input` uses mask 3 with `MatchJets 0`. The separate
`jetResponse_matchedJets.input` uses mask 67 with `MatchJets 1`: native
`jetPtClosure` is filled only for matched jets and retains the code's factor-two
reco/gen pT compatibility requirement. This matched distribution is a calibration
closure diagnostic, with its own selected population.

The `response` cards use mask 147, RecoGen, `MatchJets 0`, track pT>=2 GeV,
pair correction OFF and covariance ON. They include the native one-dimensional
jet-pT unfolding response and flattened EEC response with misses/fakes. Nominal
truthGuard5 is compatible with the current low-pT unfolding profile; truthGuard10
is a separate guard-sensitivity diagnostic. It is not accepted by that profile's
strict metadata checks.

## Tracking closure and table updates

The six `*_singleOnly` cards provide corrected/raw inclusive track histograms and
RR/RG EEC closure using common reconstructed jets. Compare identical physical
events and the same selection. A GenGen comparison also changes jet population
and axis and is not by itself a pure tracking test.

The three `*_preliminaryPairOn` cards explicitly use the installed original
20261116 pp pair tables over 10-160 GeV. These tables were derived with Jet ID OFF;
the new Jet-ID-ON application must establish support and closure. Check installation:

```sh
python3 cards/install_ppref_pair_tables.py --check
```

These cards prepare a **residual pair-table update**. Analyzer cards do not rebuild
the single-track component tables `hEff_2D`, `hFak_2D`, `hSec_2D`, `hMul_2D`; that
requires a separate matched reconstruction/truth derivation. The selected existing
single-track table is applied once per reconstructed particle.

Use the low-pT exporter profile explicitly; the default historical profile resets
jet selection to 40-160 GeV. Example for one input file and the Nominal selection:

```sh
python3 validation/run3Pairs/export_forest.py /path/to/HiForest.root /new/output/pp_Nominal.jsonl \
  --system pp --sample-namespace ppRef2024_QCD_pThat15to1200_PPrefProd_prod_v1 \
  --card cards/R4/pp/pairs/pp_Nominal_RecoReco.input \
  --profile preapproval-v6 --max-events 0 --parity
```

One exporter invocation produces both RR and RG; execute it once per file and
selection, not once for each paired card. Use the same physical sample namespace
across all files/selections. Keep exact event-identity ledgers, train/holdout
separation and parity evidence. Use `preapproval-v6` consistently in
`pair_counts.py` and `batch_pairs.py`; their 32-bin angular reference supplies only
bin edges, not a Run-2 correction. Globally merge unnormalized n=0 momentum-pair
counts before large-angle normalization. Do not divide energy-weighted EECs to
make a pair table. Broad exported jet coverage does not guarantee sufficient map
support; qualify every application bin, including migration bins above 160 GeV.

The nine new-map templates retain `@PAIR_PAYLOAD@`. Materialize with an actual
qualified pp payload for the matching selection and single-track-table identity:

```sh
python3 cards/build_r4_catalog.py materialize \
  cards/R4/pp/corrected-templates/ppRef_MC_Nominal_fullSpectrum_pairOn.input.in \
  --profile pp-mc-lowpt --values /path/to/real-bindings.json \
  --output /new/path/ppRef_MC_Nominal_fullSpectrum_pairOn.input
```

Bindings have the form `{"PAIR_PAYLOAD":"/absolute/path/to/qualified.root"}`.
Payload support and independent closure are required beyond path validation.

## Background and unfolding

Background mask 3 fills reflected and perpendicular components in the same run;
there is no `MixingFileList` and no mixed-cone template. pp nominal remains
unsubtracted. Cards fill components; any justified adjustment/subtraction is a
downstream operation after jet-pT unfolding, before final normalization.

For unfolding, use synchronized physical-event A/B folds, project separately for
n=1,2, then bind actual ROOT products and split evidence in `unfolding/*.json.in`.
The manifests use the existing `preapproval-v6` study profile and pp channels only.
The ordinary-GenGen test additionally needs the dedicated `unfolding-reference`
RG/GG outputs with `MinTrackPtCut 2`, using the same folds as the response. Generic
closure cards retain 0.5 GeV tracks and do not satisfy that metadata contract.
`validation/run3Unfolding/run3_study.py` scans both directions and all six report
bins; no iteration count is selected here. Its existing drawing helper currently
plots only 40-160 GeV and labels lower bins as guards; low-pT figures require a
separate plotting update.

## Checks and interpretation

```sh
python3 cards/R4/pp/build_cards.py --check
```

`validation.json` records configuration checks and bounded native checks. These
are not full-sample physics closure. `--write` regenerates only this pp catalog;
existing base cards and OO production cards remain separate. The global generated
catalog excludes this directory. Templates must be resolved before execution.

Native event weighting is unchanged: the current analyzer uses generator factor
one for Run-3 MC and retains the existing pp vz weighting. Establish the intended
sample normalization before interpreting spectra, responses or closure.
