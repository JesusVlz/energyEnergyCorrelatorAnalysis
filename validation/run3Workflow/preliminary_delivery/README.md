# Run-3 OO / pp preliminary implementation handoff — 2026-11-26

Latest iteration study: [iteration-study-20261126/README.txt](iteration-study-20261126/README.txt), with [numeric report](iteration-study-20261126/report.json) and combined review plots in `figures/unfolding/iterationValidation_20261126/`. Native reciprocal-fold scans cover n=1, track pT>2 GeV and all reporting bins, N1–20 plus targeted N20–40 extensions. No final DATA iteration count is frozen. pp has a normalized covariance-score minimum at 16; OO 50–90% at 5; OO 0–30% and 30–50% remain boundary minima at 40 with non-improving shape residuals. These are diagnostics rather than recommendations. New OO exports at `projected/OOMC/exported_preliminary_covariance_v2/{A,B,all}/n1_processed.root` retain the original response/marginals and include the previously omitted stored measured covariance; exact checks pass. No new response production was required. Transfer this stage using `output/run3_preliminary_transfer_maskfix_v2/iteration-study-update.tar.gz` after the base and owner metadata overlay.

Latest owner clarification: [OO-nominal-owner-update.json](OO-nominal-owner-update.json). Keep the owner-validated full-MC OO nominal table for 0–30%, 30–50% and 50–90%; its figure-directory and installed ROOT copies have identical SHA256. This supersedes the earlier blanket nominal-table qualification/rederivation statement. The 332 GeV lookup is a separate migration/application-support question. Stale Figure 54 CSV inputs are recorded independently; no correction payload or figure was overwritten. The metadata transfer overlay is `output/run3_preliminary_transfer_maskfix_v2/OO-nominal-owner-update.tar.gz`.

The source and worker inputs are prepared for transfer. No new jobs or full campaign were submitted. This is a software handoff with explicit physics inputs still missing; it is not a validated pair-corrected measurement or complete uncertainty band.

Checkout: `/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis`; commit `b3dfa21f67657ea099da9f5b2668a0a562084cd1`. The checkout was already dirty. `starting-working-tree.txt` records the initial state; the two large CRAB signal lists were already modified. No reset, commit, push or unrelated overwrite was performed. The transfer contains the current source, its patch and checksums, rather than claiming the commit alone identifies the executable.

Owner decisions: keep pp signal ZeroBias (`TriggerSelection 8`), retain independently validated iteration values as required inputs, and accept upstream data certification as confirmed by the owner. The exact golden JSON and certification provenance path were not supplied; no new mask was invented or applied. JER scaling and loose/tight tracking selections remain `DEFERRED_BY_OWNER` and do not block raw nominal preparation.

## Implemented behavior

- Dedicated OO/pp pilot (1000 events/file) and production (0 = full file) cards preserve native R=0.4 WTA jets, nominal tracks, system corrections, independent trackMax/rawPt selection, applicable veto and Jet ID. Data uses types 9/11, MatchJets 0, histogram bits 63, background bits 6, covariance on, pair threshold 2 GeV and nominal JetUncertainty 0. Histogram bits 63 are event, jets, tracks, multiplicity, EEC and track/pair weight families; response/matching bits are absent. Background bits 6 are perpendicular and mixed; the final nominal subtraction remains the existing tested legacyC1 arithmetic.
- The unfolding wrapper forwards an explicit response, iteration count, centrality, threshold and seeded response replica, retains legacy local-file calls, records commands and hashes, and propagates failures without rewriting the ROOT macro. Run-3 nominal operation requires explicit responses and iterations. Explicit responses cannot bypass JER/JES/prior qualification guards.
- Response statistics fluctuate matched A, exclusive fake f and miss m, then rebuild M=sum(A)+f and T=sum(A)+m. This implements the AN-style independent Gaussian histogram-bin approximation, not event-level covariance. It assumes the same fill weights/exposure and normal-bin flow convention; materially inconsistent residual yields/Sumw2 fail. Data remains fixed. No final-data replica ensemble has been evaluated.
- The measured covariance remains same-jet only. Unfolding uses the measured covariance when requested and saves RooUnfold 3.0.5 `Eunfold(kCovariance)`, with truth-space dimensions and both density bin-width factors. Duplicate definitions of the covariance-normalization helper were removed.
- Run-3 tracking amplitudes require a numerical input and provenance. The pair residual-inefficiency helper uses inverse correction c, efficiency e=1/c, delta=max(2*a*abs(1-e), sigma_e), and corrections 1/(e+delta), 1/(e-delta). Positive finite denominators are required; ratios above unity are retained. The formula is tested in efficiency units; zero amplitudes/errors remain missing-input statuses, not evaluated zero uncertainties. Physical same-source pair applicability is retained. The current reader honors stored validity masks; a new EEC-weighted sparse histogram records jet-map versus inclusive fallback usage.
- Run-3 post-unfolding background factors have explicit evaluated/missing status. The manager multiplies the legacy background by unfolded/raw yield and then the channel factor. Index 3 (lower S/B) uses the larger background multiplier; index 4 uses the smaller multiplier. Missing factors/support fail instead of returning unqualified unity. Existing Run-2 tables remain available.
- `finalizeRun3Preliminary.C` saves subtracted unit-area distributions, statistical covariance, raw unfolded/background controls, an explicit common window and the exact factor payload. `assembleRun3Channels.C` copies separately processed channel objects without averaging or renormalizing. `collectRun3Source.C` saves signed shifts and asymmetric paired envelopes, or sample replica covariance/spread. It rejects different normalization windows. `formRun3Ratio.C` uses the exact saved shapes and includes the shared pp covariance across OO centralities. Shared sources must be varied coherently before forming ratios; separate sources vary one system at a time. No unsupported total band is produced.
- The native Condor binary is used for inert dry-runs: the CMS Connect service wrapper was documented to ignore `-dry-run`. Frozen worker allowlists include active payloads, donor metadata and source hashes. Credentials and forests are not packaged.

## Response reuse and pair evidence

`response-audit.csv` contains 36 n=1 channel/fold/reporting-bin checks. `input-metadata-audit.json` records saved JCards, actual producer receipts and verified merged artifact hashes, export metadata, selections and pair-table provenance. The exported OO and pp all/A/B nominal responses are **REUSE**. Original OO products required **REPROJECT/EXPORT**, already performed from separately stored requested intervals; contents and errors match the original C1–C3. pp A/B match their original objects and pp all equals A+B including Sumw2. No nominal response `TARGETED_RERUN` was identified. The OO collection is a partial MC collection; nonzero reporting support is not proof of angular statistical adequacy or full closure.

Retain supported guards: OO reconstructed 40 GeV, truth 5 GeV; pp reconstructed 10 GeV, truth 5 GeV. No new 20/10 profile was imposed. The measured-covariance repair and pair-weight nuisance do not require nominal response regeneration. n=2 remains supported in cards/existing readiness tests, but the detailed export audit and transfer response payload prioritize n=1.

Both installed pair tables identify nominal system/track selections and the actual single-track payload hashes. Their embedded provenance says **BLOCKED_NOT_A_PRODUCTION_PAYLOAD**. Both have zero stored errors. pp derivation provenance records Jet ID off, whereas application uses Jet ID on. Training identity separation from the current validation controls is not established; an old training pathname being absent does not establish independence.

The new native bounded MC runs used exactly the first 1000 events of one existing production forest per system, each replayed single-track only, pair-on, and all-selected-generator reference on the same reconstructed jets. Common exposure counters agree. Files are under `OO-mc-control/` and `pp-mc-control/`: CSV residuals and support, EEC-weighted inclusive fallback fractions, JDrawer PDFs with unrestricted ratio ranges, native ROOT distributions, cards, commands and hashes. Truth is all selected charged generator particles, with saved SubeventCut 2; it is not restricted to reco-track matches. Individual native Sumw2 is saved; shared numerator/gen covariance is unavailable and ratio errors are explicitly NOT_EVALUATED. Yield controls are retained alongside separate shape controls, so shape normalization cannot hide yield failures. These are **common-exposure controls**, not independent pair closure or full-chain closure. New nominal tables were not tuned on these samples.

The existing Stage4 Nebraska DATA pilots (1000 events each; OO 28/28 and pp 748/748 donor requests matched, no failures) were reused for current offline projection/unfolding checks. `Nebraska-stage4-evidence.md` identifies their job IDs, original outputs and limitations. Current code unfolded those measured products using explicit saved responses with **one iteration solely as an API control**, not an iteration recommendation. The resulting truth-space density covariance diagonals agree with saved histogram errors for all three reporting bins in each system.

## Source status and limitations

`source-status.json` is the source-by-source status record. No source is labeled EVALUATED_DATA from a software test. Missing Run-3 single-track amplitude, pair data/MC input, pair training statistics/replicas, qualified JES uncertainty/varied responses, prior prescription and background transfer remain **NOT_EVALUATED_MISSING_INPUT**. The OO nominal pair table is retained as VALIDATED_MC by owner confirmation; its migration/application-support lookup remains a separate unresolved question. pp independent pair qualification remains missing. Final nominal measurement additionally requires qualified per-channel iterations, an explicit common window and full-chain closure.

Final statistical covariance is an explicitly labeled approximation: unfolded measured covariance plus diagonal background native pair Sumw2, followed by the normalization Jacobian. Unfolded/background cross covariance, component correlations from shared jets/donors, donor reuse, cross-centrality OO correlations and fitted yield-scale correlations are not recovered from the existing ordinary histograms. The helper accepts an optional U/B cross covariance when available. OO/pp propagates the shared pp reference across centralities but assumes unavailable OO cross-centrality correlations are zero. Ratio construction rejects unsupported/nonpositive pp bins rather than silently clipping them. These limitations prevent calling the final statistical or systematic band complete.

Ordinary saved nominal EECs cannot recover arbitrary pair-table reweightings. Supported existing up/down families can be processed with the same nominal response, including their matching backgrounds; table-statistical reweighting needs saved contributions or a targeted replay. A genuine nonzero uniform single-track scale cancels after consistent area normalization in the regression; that is distinct from identical families produced with zero input amplitude.

## AN source and background inputs

The actual source read was `/eos/user/j/jvelazqu/HIN/Plan/AN2023_081_v13.pdf`, including 7.5.1, 7.5.9, 9.1.6, 9.2, 9.4 and 9.5. Section 7.5.9 evaluates the jet-pT dependence in data: verify background shape stability, fit (signal+background)/background versus mean jet pT, fit the EEC peaks (local cubic fits), interpolate peak versus mean pT (quadratic), infer the unfolding-induced relative pT shift and spread, and evaluate the ratio at original and shifted mean pT. Its additional factor multiplies the already yield-rescaled background. Applicable low-pT/system assumptions and MC behavior must be checked. No PbPb transfer numbers, Run-2 uncertainty percentages or generator-only substitutes were imported. This handoff implements the evaluated-payload consumer, not a claim that the Run-3 data-driven derivation has been completed. Other listed AN sections were not independently certified by this implementation.

Required real factor file format (numbers below are symbolic, not an evaluated payload):

```text
EEC_RUN3_BACKGROUND_V1
system OO
power 1
convention multiply_after_unfolded_over_raw
status EVALUATED_DATA
provenance <derivation artifact/fit inputs, covariance, support and MC validation>
channel 0 30 40 80 2 <nominal> <down> <up>
```

Provide every requested centrality/jet/track channel; pp uses centrality -1 100. Values must be finite, positive and ordered down<=nominal<=up. Store the numerical factors and the underlying raw/unfolded peak fits, S+B/B fit, mean jet pT, shift/spread, support and derivation/MC records together. Evaluated unity is accepted. Synthetic factors used by the regression are never packaged as real evaluated inputs.

## Executable bounded commands

From the checkout or extracted `analysis/` directory:

```bash
export EEC_WORKDIR="$PWD"
bash condor/nebraska/runtime.sh make -j2
# These one-file lists are included with the evidence, bound to actual production receipts.
bash condor/nebraska/runtime.sh bash validation/run3Workflow/runBoundedPairCheck.sh \
  OO validation/run3Workflow/preliminary_delivery/OO-mc-control/inputs.txt /tmp/OO-pair-check-new 1000
bash condor/nebraska/runtime.sh bash validation/run3Workflow/runBoundedPairCheck.sh \
  pp validation/run3Workflow/preliminary_delivery/pp-mc-control/inputs.txt /tmp/pp-pair-check-new 1000
```

The transfer's `signalFileList/OO_Nebraska.txt` and `pp_Nebraska.txt` are generated from the existing CRAB lists, with exact canonical LFN duplicates removed and fixed Nebraska URLs. Their manifest records hashes/counts and owner-confirmed upstream certification. It does not claim a full physical-event overlap audit. Donor identities are audited separately; the existing 1000-event pilots checked signal/donor overlap only for those pilot identities.

Prepare one bounded data worker package per system (these commands build and freeze; they do not submit):

```bash
sed -n '1p' signalFileList/OO_Nebraska.txt > /tmp/OO-data-one.txt
sed -n '1p' signalFileList/pp_Nebraska.txt > /tmp/pp-data-one.txt
bash condor/nebraska/prepare.sh "$PWD" /tmp/OO-data-one.txt /tmp/OO-data-pilot-new \
  pilot 1000 cards/R4/preliminary/OO_Data_R04_pilot.input
bash condor/nebraska/prepare.sh "$PWD" /tmp/pp-data-one.txt /tmp/pp-data-pilot-new \
  pilot 1000 cards/R4/preliminary/pp_Data_R04_pilot.input
# Local bounded worker execution requires the qualified worker site/storage environment.
# Existing remote operational evidence is the Stage4 report. A new remote submission is a separate stage.
```

Use `control.sh CAMPAIGN --validate-offline` for inert syntax validation and the existing configured CMS Connect route for subsequent owner-authorized pilot execution. No production scheduler command is part of this handoff. Full cards are separate; their presence does not qualify missing pair/correction support across all migration bins.

Offline processing uses LCG_107 ROOT 6.34.02 / RooUnfold 3.0.5, separately from CMSSW worker ROOT 6.32.13. Rebuild DrawingClasses under the offline environment before use:

```bash
bash validation/run3Workflow/offline_runtime.sh make -C plotting -j2
: "${N_OO_C0:?supply validated OO 0-30 iteration count}"
: "${N_OO_C1:?supply validated OO 30-50 iteration count}"
: "${N_OO_C2:?supply validated OO 50-90 iteration count}"
: "${N_PP:?supply validated pp iteration count}"
: "${BG_OO:?supply evaluated OO factor file}"
: "${BG_PP:?supply evaluated pp factor file}"
: "${NORM_LOW:?supply common normalization lower edge}"
: "${NORM_HIGH:?supply common normalization upper edge}"
# OO_RAW and PP_RAW are the saved, corrected measured worker outputs.
for c in 0 1 2;do
  case "$c" in 0) n=$N_OO_C0;;1) n=$N_OO_C1;;2) n=$N_OO_C2;;esac
  bash validation/run3Workflow/offline_runtime.sh bash processRun3Channel.sh \
    "$OO_RAW" "/tmp/OO-final-C$c-new" projected/OOMC/exported_preliminary_covariance_v2/all/n1_processed.root \
    "$n" "$c" "$BG_OO" 1 "$NORM_LOW" "$NORM_HIGH" 0
done
bash validation/run3Workflow/offline_runtime.sh bash processRun3Channel.sh \
  "$PP_RAW" /tmp/pp-final-new projected/ppMC/exported_preliminary/all/n1_processed.root \
  "$N_PP" 0 "$BG_PP" 1 "$NORM_LOW" "$NORM_HIGH" 0
printf '%s\n' /tmp/OO-final-C0-new/final.root /tmp/OO-final-C1-new/final.root /tmp/OO-final-C2-new/final.root > /tmp/OO-final-channels.txt
bash validation/run3Workflow/offline_runtime.sh root -l -b -q \
  'plotting/assembleRun3Channels.C("/tmp/OO-final-channels.txt","/tmp/OO-final-saved.root")'
bash validation/run3Workflow/offline_runtime.sh root -l -b -q \
  'plotting/formRun3Ratio.C("/tmp/OO-final-saved.root","/tmp/pp-final-new/final.root","/tmp/OO-over-pp.root")'
```

These commands intentionally stop at missing inputs; no iteration or background number was invented. The original Figure79 producer scans 1–20 iterations but contains no frozen per-channel choices. The new study extends selected channels to 40, saves covariance-aware diagnostics and unrestricted residuals, and still does not qualify final DATA settings; see the latest iteration report above. For supported single/pair weight sources rerun with family 1/2 or 3/4, preserving response/iteration and matching background family. For JES use nominal measured data with wrapper `-u 3/4` and qualified varied responses. For prior use `-u 5` with documented weighted response; iteration studies use `-u 8/9` with explicit study choices. Response statistics uses `-u 10 -S <nonzero reproducible seed>` for each replica; nominal data is fixed. Save each final distribution after the same subtraction/window normalization. Background-factor variations use finalizer's last argument 3/4 on the same unfolded input. No source requires JER activation.

For a saved pair of variations or replica ensemble, list final files one per line, then:

```bash
bash validation/run3Workflow/offline_runtime.sh root -l -b -q \
  'plotting/collectRun3Source.C("nominal-final.root","source-final-files.txt","source-name","updown","source-summary.root")'
# Use "replicas" for the specified replica sample spread/covariance.
```

Coherently construct ratio variations first for shared sources; vary OO or pp alone for system-specific sources, using the same pp realization for every OO centrality. Combine only evaluated sources with documented correlations. No general missing-source combination is supplied.

## Executed verification

Compilation passed for the worker under CMSSW and plotting under the pinned offline runtime. The official unmodified RooUnfold 3.0.5 `RooUnfoldHelpers.tpp`, omitted from this LCG installation, is included with upstream tag/commit, matching header hash and template SHA in `plotting/roounfold_compat/PROVENANCE.json`; it is not a replacement statistical implementation.

Passed checks include 31 existing mixing/selection tests, the native pair loader test (inclusive fallback, unsupported bins and ratios above unity), 47 unfolding regressions (one CMSSW RooUnfold skip, separately run and passed under pinned LCG), 18 offline Nebraska controls, 5 mixing-QC tests, native readiness including same-event measured covariance invariance/no JER activation, two wrapper forwarding/failure regressions, numerical-input rejection in the actual analyzer, coherent totals/seeds, background factor parsing/direction, normalization Jacobian/cancellation/negative-bin preservation, 36 actual response-export/support rows, exact saved source/ratio covariance and channel assembly, synthetic native three-channel finalization, and both actual bounded data output covariance checks. Logs are adjacent to this report. One thousand existing MC events per system were processed in each of three modes; no new forests or simulated events were requested.

The first integration tests exposed a stack-sized manager allocation and its ownership of EECCard; both were corrected before the successful finalization regression. Early failure logs remain in `/tmp/eec-preliminary-prep`; only the final successful checks are cited here. Software PASS is not physics closure.
