# OO GenGen background production

[OO_MC_split_GenGen_allCones_fast.input](OO_MC_split_GenGen_allCones_fast.input)
is the authorized GenGen-only configuration for all 817 frozen OO forests
(99,668,000 source events). The [production record](../../../../validation/run3Mixing/OO_GENGEN_BACKGROUND_PRODUCTION_20261120.md)
contains the release evidence and campaign locations.

The card uses generator jets and particles (`McCorrelationType 3`), R4 WTA,
both energy powers (`1 2`), and reflected, perpendicular and mixed cones
(`BackgroundMethods 7`). Jet matching is optional (`MatchJets 0`). All particle
origins are retained (`SubeventCut 2`);
both EEC particles must have pT strictly above 2 GeV. Native jet pT spans
40–5020 GeV; reporting bins are 40–80, 80–120 and 120–160 GeV. Event selection,
the reconstructed-jet veto, and the applicable Run-3 selection remain active.

`FilledHistograms 18` retains jet/EEC products and the independent coverage and
selection counters. `Run3JetQA 0` and `SkipCovarianceMatrix 1` remove the additional
jet diagnostics and unfolding covariance calculation. The optimized path filters
EEC pair inputs early, preloads selected donor particles sequentially into a
cache bounded at 512 MiB, and avoids duplicate generator-particle reads in the
two jet-only companion readers.
One complete source file runs per job, with `MaxEventsPerFile 0`.

Each file produces raw ROOT components and a validated completion receipt.
Retain the file boundaries, jet exposures, both powers and all origin/cone axes.
For the same-jet origins, SS=C0, SB=C1+C2 and BB=C3. The centrality edges are
`-1 0 30 50 90 100`; form inclusive results by summing raw yields and exposures
before normalization. Summing all regular bins gives the stored [-1,100) range,
including the sentinel and 90–100 bins. Keep flow bins available when defining
unrestricted totals. An extra inclusive analysis pass is unnecessary.

The [mixing list](../../../../mixingFileList/OO2025_HIJING_MC_fast_singlepool.txt)
contains only `unembedded_L1HLT_objects_MC_1.root` (30,097 events): the old ordinary
reader exposed only that first file despite listing four donors. This retains
the effective pool while avoiding unused transfers. `MixingDonorIsPureBackground 1`
labels these verified pure-HIJING donors as background even when their stored
subevent is zero. `MixingSeed 12345` and the immutable input ROOT UUID determine
the per-file random stream and initial mixing position, independently of scratch
paths or retries. Ordinary matching is retained; this is separate from strict NH
benchmark processing.

The generator normalization factor retains the inherited unity policy; stored
generator weights are not applied. Existing vertex and centrality weighting
remain active. Final sample normalization and joint method/truth covariance are
not qualified by this production. Per-file products support file-block resampling
conditional on the fixed donor pool; repeated donors are not independent new
exposure. Select merge inputs from canonical PASS receipts.
