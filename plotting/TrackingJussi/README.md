# Tracking figures in the Jussi style

This isolated plotting adapter draws saved ROOT histograms with ROOT and assembles ten vector PDFs with plain pdfTeX. It reads the 18 existing nominal OO `n=1` archives and adds three pp single-track comparisons from existing projected ROOT files. The archived OO histogram contents, errors, edges, ratio graphs, and validity masks remain exact copies. It performs no event processing, projection, fit, or rebinning.

Run from the repository root:

```bash
bash validation/run3Workflow/offline_runtime.sh \
  python3 plotting/TrackingJussi/run.py
```

The default output is `figures/closure/tracking_JussiStyle_v1`. Every invocation requires a nonexistent output directory beneath `figures/closure`; refusal occurs before a ROOT import or invocation. Choose another fresh tag to repeat a run:

```bash
bash validation/run3Workflow/offline_runtime.sh \
  python3 plotting/TrackingJussi/run.py \
  --out figures/closure/tracking_JussiStyle_review2
```

The existing runtime wrapper supplies ROOT/PyROOT. The driver also requires `pdftex`, `pdfinfo`, and `pdfimages`. ROOT draws all panels; Python only orchestrates, reads numerical objects for verification, writes metadata/captions, and invokes vector PDF assembly. No PNG is generated. Temporary panels and assembly inputs remain in a uniquely named `/tmp/tracking_jussi_*` directory whose exact path is recorded.

## Figures and ordering

| Output | Pages | Columns |
| --- | --- | --- |
| `main/OO_C0_30_tracking.pdf` | 1 | Track pT, eta, phi |
| `main/OO_C30_50_tracking.pdf` | 1 | Track pT, eta, phi |
| `main/OO_C50_90_tracking.pdf` | 1 | Track pT, eta, phi |
| `main/pp_tracking.pdf` | 1 | Track pT, eta, phi |
| `appendix/OO_trackPt_centralities.pdf` | 1 | 50–90%, 30–50%, 0–30% |
| `appendix/OO_trackEta_centralities.pdf` | 1 | 50–90%, 30–50%, 0–30% |
| `appendix/OO_trackPhi_centralities.pdf` | 1 | 50–90%, 30–50%, 0–30% |
| `appendix/OO_EEC_J40-80_T2.pdf` | 2 | 50–90%, 30–50%, 0–30% |
| `appendix/OO_EEC_J80-120_T2.pdf` | 2 | 50–90%, 30–50%, 0–30% |
| `appendix/OO_EEC_J120-160_T2.pdf` | 2 | 50–90%, 30–50%, 0–30% |

Each panel is embedded at 56.6667 mm width, giving approximately 170 mm wide three-column pages. OO appendix centralities follow the peripheral-first Jussi reference. EEC page 1 retains the full native distribution on a linear Δr axis from 0 to 0.8, including the large first-bin ratio excess. Page 2 provides the additional reporting view on logarithmic Δr from 0.008 to 0.39. Ratio ranges include displayed error bars; the reporting zoom does not replace the full view. The main and appendix single-track figures reuse the same numerical panels. Track-pT frames span 0–50 GeV. Numerical exports retain all source bins and flow bins, including the nonzero pp overflow at and above 50 GeV. Partly accepted first bins and angular boundary effects remain unaltered; zero-content, zero-error bins cannot appear on the logarithmic upper pad, and unsupported ratio bins remain masked rather than replaced by zero or unity.

The helper uses the established Jussi markers: generated particles use filled squares (21, color 38), corrected tracks use red filled circles (20, color 2), and uncorrected tracks use blue filled circles (20, color 4). Labels identify PYTHIA+HIJING OO and Pythia pp simulation at 5.36 TeV. The OO display-label correction follows the owner's instruction and is recorded separately from preserved source provenance. No pp generator version is inferred.

## Saved inputs and definitions

The 18 OO sources are exactly:

```text
figures/closure/tracking/archive/
  Nominal_C{0-30,30-50,50-90}_n1_{trackPt,trackEta,trackPhi,
    EEC_J40-80_T2,EEC_J80-120_T2,EEC_J120-160_T2}.root
```

The matching CSV files, original parent-directory PDFs, and three `*_input_checks.txt` files are protected and hashed before/after the run, along with the original tracking macros, tracking documentation, JDrawer, original driver, and runtime wrapper.

The pp sources are read-only:

```text
projected/ppMC/partial/ppRef_MC_inclusive_Nominal_RecoReco/projections/raw/n1_processed.root
  fb330033df9014f10aa6aecca77dd818b6a96766d1d8c694e40c3ff91c1620a0
projected/ppMC/partial/ppRef_MC_inclusive_RecoGen/projections/raw/n1_processed.root
  d3e5e937b48be3b01cf063c17bb02ac493aaca5b8b44e99fe775df31fb493b47
```

Each adjacent `projection.json` must have `status=PASS`, `system=ppMC`, raw stage, and exactly one matching product with `power=1` and a checksum equal to the actual file and the pinned checksum above. Receipt correlation types must be 0 for RecoReco and 1 for RecoGen. Source ROOT cards and selected exposure are checked by the C++ adapter.

Single tracks are inclusive in selected events; they are not restricted to the three EEC reporting jet-pT intervals. The angular distributions use the exact saved 2–3 GeV slice (`T2`), rather than an integrated threshold selection (`T7`). OO single-track histograms already carry their archived per-selected-weighted-event normalization. OO archive binning is retained.

The pp histograms are already bin-width densities. The adapter scales contents and stored errors once by the inverse common selected weighted-event sum, **48,240,166.376722224**, from `eventQA/selectedActivityWeighted`, bin 5 (`pp selected`). It does not divide by bin width again. All native pp bins are retained: 500 pT, 50 eta, and 64 phi bins, with underflow and overflow included in numerical exports. Saved source selection is track pT above 0.5 GeV, track |eta| below 2.4, R=0.4 reconstructed jets with pT 10–5020 GeV and |eta| below 1.6, with jet matching off. Matching aggregate provenance UUIDs/counts for 176 sources and 56,585,000 source events support the shared exposure; they do not establish physical event-ID agreement.

EEC comparisons use same-jet all-subevent `n=1` histograms, nominal single-track correction, and residual pair correction OFF. RecoReco and RecoGen both use reconstructed jets and change the track source from reconstructed tracks to generated particles. The saved common raw exposure and common selected reconstructed-jet population are retained. There is no independent area normalization, background subtraction, or unfolding. These comparisons are not a full analysis-closure result.

Ratios use stored marginal histogram Sumw2 errors with the independent-histogram approximation, fixed normalizers, and zero cross-histogram covariance. No event-level covariance is inferred and normalization uncertainty is not propagated. OO ratio graphs and masks are copied exactly. The pp source has no saved ratio for this comparison; the C++ adapter constructs its documented ratio from the saved normalized histograms. Nonpositive denominators remain invalid and are exported as NaN with validity 0.

## Review artifacts and checks

The output directory contains:

- `main/` and `appendix/`: exactly ten vector PDFs, totaling 13 pages.
- `numerical/`: `numerical.root`, `histograms.csv` (regular and flow bins), and `ratios.csv` (all regular bins, explicit masks).
- `captions/`: individual LaTeX figure captions with semantic labels, plus combined `captions.tex`. Graphics paths are relative to the output directory.
- `provenance/`: a JSON/CSV manifest mapping all 18 originals and three added pp datasets to panels, output pages, columns and duplicate representations; copied source receipts/checks; before/after source hashes; adapter hashes; exact command arguments and working directories; and assembly TeX inputs.
- `qa/`: numerical checks, display ranges, independent PyROOT readback, PDF page/raster checks, and `selection_and_checks.json`.
- `logs/`: ROOT and individual pdfTeX assembly logs.

C++ snapshots and reads back the numerical ROOT objects to verify unchanged values, edges, Sumw2, ratios, and masks. Python independently compares the exported ROOT values/errors/Sumw2 and ratio graph points/masks to the new CSV files, then compares all regular OO numerical fields to the existing source CSVs. The pp native bin counts are checked independently. Final PDF checks require four one-page main PDFs, three one-page single-track appendices, three two-page EEC appendices, no embedded raster images, and no PNG files. The driver requires the ROOT marker `TRACKING_JUSSI_PASS` and unchanged protected-source hashes.

A `PASS` is a software and plotting-fidelity check, not a physics-closure verdict. pp EEC is outside the current request, and saved OO `n=2` archives are unavailable; neither channel is manufactured.

## Adapter interface

```cpp
drawTrackingJussi(archiveDirectory, ppRecoFile, ppGenFile,
                  outputDirectory, panelDirectory);
```

The driver creates the seven output subdirectories and invokes this macro with `root -l -b -q`. ROOT creates 21 numerical datasets and 30 temporary panel PDFs (18 OO panels, three pp panels, and nine extra EEC zoom panels). Plain pdfTeX direct shipout then assembles the final pages. Existing output directories and numerical ROOT files are never overwritten.

The current pp RecoReco n1 ROOT SHA-256 is `08cc813c25bf9d8efee057e8d37f5c2bc19c8fb6a80d2734a34e7abba30dd058`, while its saved projection receipt declares `fb330033df9014f10aa6aecca77dd818b6a96766d1d8c694e40c3ff91c1620a0`. This is recorded as `SOURCE_RECEIPT_MISMATCH`; the chosen current payload is used read-only and its values/errors are checked without repairing the input or receipt. The pp RecoGen hash matches its receipt. Plotting success does not resolve this provenance discrepancy.

Layout details: split canvases retain Jussi marker shapes, colors and centered axes, with enlarged text for three panels across 170 mm. The ratio fraction is 0.32. EEC canvases reserve a separate metadata region above the spectrum frame; this prevents labels from obscuring curves. Inherited axis display limits are cleared on detached plotting copies only, so all original native bins remain available in full views.

## V2 revision: coarse raw weighted yields

The later explicit user request authorizes coarser Jussi binning, removal of event normalization, the label **Reco/Gen**, and smaller legends. This revision supersedes the earlier native-bin and per-event instructions for the twelve OO/pp single-track datasets. The v1 instructions above describe the retained historical output. V1 PDFs, its numerical ROOT file, and all production sources remain protected; this revision creates a new output directory.

Run the revision from the repository root:

    bash validation/run3Workflow/offline_runtime.sh \
      python3 plotting/TrackingJussi/raw_yields.py

The default fresh destination is figures/closure/tracking_JussiStyle_v2. To repeat, specify a new nonexistent destination:

    bash validation/run3Workflow/offline_runtime.sh \
      python3 plotting/TrackingJussi/raw_yields.py \
      --out figures/closure/tracking_JussiStyle_v2_review2

An existing destination is refused before ROOT import, invocation or output creation. The ten final PDF names, 13 pages, main/appendix ordering, full 0–50 GeV track-pT view, full EEC pages and additional EEC reporting views are the same as the v1 table above. Every v2 panel uses a 35-pixel legend (previously 39) and the compact Reco/Gen ratio label. Generated particles remain filled squares (21/color 38), corrected tracks red circles (20), and uncorrected tracks blue circles (20). OO is labelled PYTHIA+HIJING at 5.36 TeV; pp is labelled Pythia at 5.36 TeV without inventing a generator version.

### Single-track source and transformation

OO single tracks now come directly from these read-only projected files:

    projected/OOMC/partial/OO_Nominal_RecoReco/projections/reco/n1_processed.root
    projected/OOMC/partial/OO_Nominal_RecoGen/projections/gen/n1_processed.root

The pp source paths remain the two files listed above. The current chosen pp RecoReco SHA-256 remains 08cc813c25bf9d8efee057e8d37f5c2bc19c8fb6a80d2734a34e7abba30dd058; the receipt declares fb330033df9014f10aa6aecca77dd818b6a96766d1d8c694e40c3ff91c1620a0. This remains SOURCE_RECEIPT_MISMATCH. The current payload is used read-only and is not claimed to have a validated matching receipt. RecoGen still has the matching d3e5e937b48be3b01cf063c17bb02ac493aaca5b8b44e99fe775df31fb493b47 hash. No input or receipt is repaired.

OO physical centralities 0–30%, 30–50%, 50–90% use source indices C0, C1, C2; pp uses C0. Exact corrected/generated keys are track/trackPt_Cc, track/trackEta_CcT2 and track/trackPhi_CcT2. Uncorrected RecoReco keys are trackUncorrected/trackUncorrectedPt_Cc, trackUncorrected/trackUncorrectedEta_CcT2 and trackUncorrected/trackUncorrectedPhi_CcT2. Here c is the centrality index. T2 is the exact 2–3 GeV slice, checked against the source card. Single tracks remain inclusive within selected events and have no restriction to an EEC jet-pT reporting interval.

All twelve native inputs have 500 pT, 50 eta and 64 phi bins. They are already bin-width densities. Factors 10, 2 and 2 produce common 50, 25 and 32 bin outputs, matching the archived coarse OO binning and Jussi references. For regular source-bin density y_i, source width w_i, native variance s_i and grouped width W:

    grouped density = sum(y_i * w_i) / W
    grouped Sumw2   = sum(s_i * w_i**2) / W**2

No selected-event sum divides these yields. In particular, pp does not receive its old inverse-event scaling or another native-width division. OO RecoReco and RecoGen have slightly different selected weighted-event sums, so their actual separate exposures remain in the raw yields and ratios. Event-QA sums are exported only as provenance. Matching pp aggregate coverage of 176 forests and 56,585,000 source events does not prove physical event-ID equality.

After grouping, ROOT constructs corrected and uncorrected Reco/Gen ratios from the grouped yields. Ratios are never averaged from native bins or taken from the old per-event OO curves. A positive generated denominator is required; otherwise the value/error is NaN with validity 0. The independent marginal Sumw2 error is hypot(sigma_n/d, (n/d)*sigma_d/d), including zero numerators correctly. Cross-histogram covariance is zero; there is no event-normalizer denominator or propagated normalizer uncertainty.

Native underflow and overflow contents, errors and Sumw2 are retained exactly as opaque numerical values. They are not divided by new flow widths and have no physical flow-width interpretation. GetEntries is restored to each source value; it is not an event denominator. Regular-bin integrated weights are conserved. Numerical export therefore records a requested transformation rather than claiming unchanged single-track bins or values.

### EEC preservation and independent checks

The nine archived OO n=1 EEC histograms retain their existing common raw exposure, native bins, errors, graphs and masks exactly. They are not rebinned or recalculated. Reco/Gen denotes the saved RecoReco/RecoGen ratio with reconstructed jets in both samples. Pair correction remains OFF; there is no independent area normalization, background subtraction or unfolding. PP EEC remains outside this request and saved OO n=2 archives remain unavailable.

The new ROOT interface is:

    drawTrackingJussiRaw(archiveDirectory, ooRecoFile, ooGenFile,
                         ppRecoFile, ppGenFile, outputDirectory, panelDirectory);

The driver requires TRACKING_JUSSI_RAW_PASS, the existing exported ROOT/CSV schemas and the new qa/rebin_checks.tsv. That table has 36 dataset/role checks with factor, native/output bin counts, source/grouped weighted integrals, maximum group-content and variance discrepancies, and flow preservation.

Additional output artifacts are:

- numerical/numerical.root contains native_source/<dataset>/generated, reconstructed_corrected and reconstructed_uncorrected snapshots for all twelve single-track datasets, retaining the original native Sumw2 arrays, entries and flows.
- provenance/input_object_manifest.json records exact source files and keys for each role.
- provenance/coarse_bin_edges.json records the actual grouped edges, factors and bin counts.
- provenance/selected_event_provenance.json records source selected-event sums with used_as_denominator=false.
- qa/independent_numerical_readback.json records independent serialized ROOT/CSV, source-snapshot, density-grouping, ratio and archived-EEC checks.

The Python audit independently compares all native snapshots with the current source ROOT objects, reconstructs every regular grouped density/error/variance and both new ratios, checks flow preservation and entries, and verifies the 36 rebin QA rows. It compares only the nine unchanged EEC datasets to the old OO CSV/ROOT sources; it does not compare the changed raw single tracks to old per-event CSV values. Every exported ROOT content/error/Sumw2 and ratio graph/mask is checked against its CSV.

Before/after hashes cover the original 67 protected v1 input/production files, the two OO projected files, all ten v1 PDFs, the v1 numerical ROOT file and its PDF manifest (81 files). Adapter hashes cover the old/new Python drivers, old/new ROOT macros, style helper and this README. The figure manifest maps all eighteen original OO figures and three pp datasets; single-track entries are marked USER_REQUESTED_RAW_YIELD_REBIN and EEC entries RESTYLED_UNCHANGED_ARCHIVED_EEC. Captions and metadata describe the authorized transformation and preserve the unresolved pp receipt discrepancy.

Final PDF checks still require ten vector PDFs, 13 pages and no embedded raster images or PNG products. PASS is a software, numerical-transformation and presentation check, not a tracking-closure verdict.
