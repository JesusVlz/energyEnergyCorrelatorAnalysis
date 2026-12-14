# Saved L2Relative jet-response plots

Run from the checkout:

    bash plotting/JetL2Response/run.sh --out figures/jetQA/<fresh_run_tag>

The default output is figures/jetQA/L2RelativeResponse_20261127_v1. Existing output directories are refused. ROOT 6.34.02 is selected by the existing offline_runtime.sh wrapper; no framework rebuild is needed.

plotJetL2Response.C uses ROOT and the existing JDrawer header. It reads the saved matched-jet projections and fits their reco/gen distributions with the existing constructJetPtClosures.C Gaussian convention over 0.5--1.5. The figures show Gaussian mu and sigma, not arithmetic moments or sigma/mu. This new request for response summaries authorizes these fits; no response production, scale-factor extraction, unfolding, forest reading, or job submission is performed. Input histograms are detached and preserved without normalization, rebinning, smoothing, or clipping.

Six four-panel sheets cover OO 0--30%, 30--50%, 50--90%, 90--100%, separately integrated OO 0--100%, and pp. The momentum slices retain the native 45 ten-GeV generator-pT bins from 50 to 500 GeV. The eta slices use reconstructed WTA jet eta and preserve the stored selected-population integration. The 18 empty eta slices outside |eta|<1.6 per channel are exported as unavailable rather than zeros. All nonempty source slices are fitted without a minimum-effective-entry cut.

ROOT weighted-bin chi-square errors are used. A plotted point requires fit status zero, covariance status three, positive NDF, and finite positive sigma/parameter errors. The fit status, covariance quality, chi-square, effective weighted entries, source object, and all fitted parameters remain in fits.csv. Complete source histograms, including tails and flow bins, and TFitResult objects remain in numerical.root; all source contents/errors also appear in source_bins.csv.

The original figures/jetQA inputs have MatchJets=0 and empty matched closure histograms. The plotted distributions come from separately identified matched companion productions in projected/. OO companions have four input forests and 506,000 input events; the pp companion has a different stored reco-pT threshold (10 GeV, versus 40 GeV in the original jetQA). Plots and captions state those selections. Check provenance/matched_sources.json for exact source coverage rather than interpreting a partial sample as the full campaign.

The original inputs, their known workspace projections, and four named OO campaign configurations were audited. Their calibration spectra contain only pT versus JEC stage versus centrality; they do not preserve the joint raw-reco/gen response or eta information. raw.root means analyzer output, not an uncorrected-JEC sample. Before-L2Relative response is unavailable and is not inferred from mean correction factors. The campaign audit and original-file trace are recorded in provenance/.

The simulation display is owner-confirmed PYTHIA+HIJING at 5.36 TeV for OO; pp retains the PYTHIA label of its corresponding original presentation. No generator version is invented.

PDF plots are made by ROOT. High-resolution PNGs are rasterized from the vector PDFs with pdftoppm -cropbox so the geometry and font proportions remain identical. Python handles manifests and numerical audits only.

The driver verifies all 570 source projections after cloning, after fitting, and after ROOT output readback; independently checks every CSV source content/error and every graph parameter/error; and verifies SHA-256 hashes of numerical sources, original jetQA figures, producer definitions, and the audited manifests. These are plotting/source-integrity checks, not physics validation.


## Blue curve rows from saved fits

The additive drawBlueResponseRows.C adapter reads the previous numerical.root graphs directly. It makes four-panel OO rows and two-panel pp/integrated-OO comparisons for both gen-pT and reco-WTA-eta, with blue straight segments joining adjacent valid bins. Existing fits, uncertainties, point order and validity support are preserved; no fits are repeated. The row order is the actual stored 90--100,50--90,30--50,0--30 percent sequence. All sheets are intended for 170 mm inclusion width, with at least 8.8 pt effective labels. The compact ordinates use mu(q) and sigma(q), with q=reco-pT/gen-pT defined in the header. Sigma is not sigma/mu.

    bash validation/run3Workflow/offline_runtime.sh python3 plotting/JetL2Response/blue_rows.py --out figures/jetQA/<fresh_run_tag>

Default output: figures/jetQA/L2RelativeResponse_blueRows_v1. Existing directories are refused. Eight vector PDFs, high-resolution PNGs, the eight-page all_blue_layouts.pdf, graph ROOT/CSV exports, source-fit status, LaTeX captions and source hashes are included. The graph-only audits check 24 graphs and 924 unchanged points with all error components, without reading forests or rerunning response fits.

## Exact Jussi-style pp PDF

The drawJussiPPResponse.C adapter follows constructJetPtClosures.C::drawClosureHistogram and unmodified JDrawer defaults. It preserves the original black All jets style, default markers,10GeV bins, legend and mean/sigma axes, and adds only Pythia pp5.36TeV. The two panels are composed as vector pages into one PDF; no PNG is produced.

    bash validation/run3Workflow/offline_runtime.sh python3 plotting/JetL2Response/jussi_pp.py --out figures/jetQA/<fresh_run_tag>

Default output: figures/jetQA/pp_JussiStyle_response_v1. Jussi minGenPt7 is retained, so the displayed generator range is120--500GeV on the original50--500GeV frame. The40GeV reconstructed selection is satisfied in this range: an audit of the exact source sparse finds zero reco<50GeV content and native Sumw2. Its production base threshold remains10GeV in provenance; the verified40GeV cut equivalence is not asserted for lower-gen or eta-integrated distributions. No fits are repeated. All38 saved ratio distributions were checked against their exact projected-source revision. Two isolated temporary ROOT panel PDFs are assembled with plain pdfTeX; the delivered directory contains exactly one PDF and no PNG.

## Jussi-style OO PDF, 40--500 GeV display

The additive `drawJussiOOResponse.C` adapter uses the same JDrawer defaults and black All jets presentation as the pp adapter. One PDF has three pages for OO 0--30%, 30--50%, and 50--90%, each pairing the matched reco/gen Gaussian mean and width. The display label is PYTHIA+HIJING OO 5.36 TeV.

    bash validation/run3Workflow/offline_runtime.sh python3 plotting/JetL2Response/jussi_oo.py --out figures/jetQA/<fresh_run_tag>

Default output: `figures/jetQA/OO_JussiStyle_response_v1`. Existing directories are refused. The generator-pT frame spans 40--500 GeV; all 45 existing 10 GeV bins from 50 to 500 GeV are drawn. The source has no native 40--50 GeV response slice, so that interval remains blank. The former 120 GeV display restriction is removed. The selected reconstructed jet threshold is 40 GeV, verified in the original and projected OO cards. No fits are repeated and no PNG is produced. All 270 saved fit values/errors and 135 source distributions are checked; source files and the existing pp output remain unchanged. These are plotting-fidelity checks, not physics validation.

## Four separate Jussi-style PDFs

    bash validation/run3Workflow/offline_runtime.sh python3 plotting/JetL2Response/separate_pdfs.py --out figures/jetQA/<fresh_run_tag>

Default output: `figures/jetQA/JussiStyle_separate_v1`. Four single-page PDFs each contain mean and width: pp, OO 0--30%, OO 30--50%, and OO 50--90%. The three OO vector pages are extracted unchanged. A local C++/ROOT/JDrawer adapter changes only the pp frame lower edge to 40 GeV; pp keeps its existing points from 120--500 GeV, where the prior audit establishes the requested reconstructed 40 GeV cut. All frames span 40--500 GeV. The unsupported lower pp interval and unsaved OO 40--50 GeV interval remain blank. Native binning, saved fit values/errors, colors, markers and legends are preserved. No fits or PNGs are produced. Source hashes, numerical exports, captions and page mapping are recorded. Existing output directories are refused.
