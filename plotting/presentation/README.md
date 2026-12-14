# Run-3 OO & pp Presentation Figure Suite (`CMS Internal`, 5.36 TeV)

Self-contained ROOT plotting scripts producing all individual single-plot `.pdf` figures
(`figures/presentation_individual/`, 561 PDFs) and multi-panel slide overview `.pdf` figures
(`figures/presentation_update/`, 64 PDFs) across all 6 analysis stages:

1. **Stage 1 (`S1`)**: Event `hiBin`/`v_z` & jet-`p_T` MC weights and matched-jet `L2Relative` JES (`mu`) & JER (`sigma`) from `20` to `500 GeV`.
2. **Stage 2 (`S2`)**: Single-track closure and 2-track `Delta r` pair efficiency before/after corrections.
3. **Stage 3 (`S3`)**: Per-centrality 5-term mixed-cone & perpendicular-cone background and signal MC closure, plus data `S/B`.
4. **Stage 4 (`S4`)**: Per-centrality 2D D'Agostini unfolding iterations (`1..20`, nominal `N_iter = 5`) in MC and data, plus split-sample `chi^2/ndf`.
5. **Stage 5 (`S5`)**: `B = 50` block-jackknife covariance diagnostics, 9-source Run-3 `PRE`-mode systematic breakdowns, and PWG backup checks.
6. **Stage 6 (`S6`)**: Unfolded EEC spectra, `OO / pp` ratios, separate `R_CP^EEC`, pileup-filter centrality checks, selection-matched MIT Hybrid / LANL `SCET_G` comparisons, and data-only `AA / pp` system-size comparisons (`OO` vs. `PbPb` `10-30%`, `30-50%`, `50-90%`).

## Enforced Presentation Guidelines
- Consistent nominal `withPileupFilter` OO event selection (`5.63 B` MB events) across **both** inclusive `OO 0-100%` (`noCentSel`, rendered in separate figures) and centrality-binned `OO` (`0-30%, 30-50%, 50-90%`); `noPileupFilter` is used strictly in the dedicated Backup `B10` cross-check (`render_pileup_filter_centrality_pdfs.py`) and the `backgroundSubtraction` donor-pool systematic.
- Integrated `OO 0-100%` rendered in separate figures and excluded from `0-30%, 30-50%, 50-90%` centrality evolution.
- `pp` naming everywhere (zero `ppRef` in labels, headers, or filenames).
- Thin `LineWidth = 1`, regular Helvetica `font = 42` `CMS Internal` histogram style, with `TGaxis::SetExponentOffset(-0.068, 0.005, "y")` so y-axis multipliers (`x10^3` on Backup `B3`) sit left of the `CMS Internal` header.
- Strictly `.pdf` outputs in `figures/presentation_individual/` and `figures/presentation_update/`, verified via `verify_all_guidelines.py`.

## Reproducible Cache & Figure Rebuild

```bash
# 1. Rebuild final_signoff_eta1p6_bundle.npz and final_signoff_eta1p6_summary.json
python3 plotting/buildFinalSignOffSystematicsCache.py

# 2. Refresh individual & overview presentation PDFs (consistent withPileupFilter OO 0-100%, B3 exponent offset & B11/B12 backup plots)
python3 plotting/presentation/render_ind_stages_1_2.py
python3 plotting/presentation/render_ind_stages_3_4.py
python3 plotting/presentation/render_ind_stages_5_6.py
python3 plotting/presentation/render_pileup_filter_centrality_pdfs.py
python3 plotting/presentation/run_pwg_minor_checks_and_backup_plots.py
python3 plotting/presentation/render_updated_overview_pdfs.py
python3 plotting/presentation/verify_all_guidelines.py
```

## Beamer Deck (`high_pt_update.tex`) Sync Checklist
- **Update inclusive `OO 0-100%` `\includegraphics` filenames where `_noPileupFilter` / `noPU` was replaced by nominal `withPileupFilter`:**
  - Slide 15(a): `S6_001_Results_JetPtScaling_OO_0to100_n1_T1p0.pdf`
  - Slide 17(a,b): `S6_039_Results_Ratio_OO0to100_over_pp_TrackPtEvolution_J40to60_n1.pdf`, `S6_045_Results_Ratio_OO0to100_over_pp_EnergyWeight_n1vsn2_J40to60.pdf` (and matching `OO0to100` filenames for any other jet bin)
  - Backup `B1(b)`: `S1_04_MCWeights_JetPt_OO_0to100.pdf` (or `03b_S1_MCWeights_JetPt_OO_0to100_Separate.pdf`)
  - Backup `B7`: `16b_S5_Uncertainties_RelBreakdown_OO_0to100_Separate.pdf` (or `S5_09..13` / `S5_29..43` with `OO_0to100` / `Ratio_OO0to100_over_pp`)
  - MIT Hybrid `0-100%`: `S6_124_Results_Theory_MITHybrid_J40to80_OO0to100_over_pp_T0p5.pdf`, `S6_125_Results_Theory_MITHybrid_J40to80_OO0to100_over_pp_T2p0.pdf`
- **Place `\appendix` right before `BACKUP INDEX` and run `pdflatex` twice:** Fixes main-talk numbering to `1/20`–`20/20` (instead of `21/22` on `BACKUP INDEX` and `22/22` on `B1`) and resolves the stale/truncated `Appendix 9/16` footer at `B10`.
- **Restore missing `B11` & `B12` slides (and update `BACKUP INDEX` `B11` label):**
  - `B11` (inclusive `0-100% OO / pp` vs. `PbPb / pp` at `100-200 GeV`, `p_T^ch > 1` & `> 2 GeV`): `S6_130_Results_SystemSize_AAoverPp_DataOnly_J100to200_OO0to100_Separate_T1p0.pdf` and `S6_131_Results_SystemSize_AAoverPp_DataOnly_J100to200_OO0to100_Separate_T2p0.pdf` (rename `B11` index entry from `"hard-track Hybrid tests and inclusive-OO system comparison"` to `"inclusive-OO (0-100%) vs. PbPb system-size comparison"`).
  - `B12` (PWG cross-checks): `26_S5_Uncertainties_Backup_PWG_TrackSlopeTilt_CoherentCentShift_and_ppPileupActivity.pdf` (or individual `S5_69_...pdf`, `S5_70_...pdf`, `S6_281_...pdf`).
  - Optional Slide 19b Q&A internal-OO `R_CP` (`100-200 GeV`, `p_T^ch > 2 GeV`) check: `S6_111_Results_RCP_J100to200_n1_T2p0.pdf` and `S6_117_Results_RCP_TrackPtEvolution_J100to200_n1.pdf`.
- **Summary Slide (Slide 20, Bullet 2 `Corrections`) JEC wording:** Replace *"residual OO jet corrections"* with *"Run-3 MC L2Relative (OO) and L2Relative + L2Residual (pp) jet calibrations"* (consistent with Slide 6; Run-3 OO applies MC `Prompt25HIOO_V1 L2Relative` only).
- **Typography:** Format plain-text `RCP` as `$R_{\mathrm{CP}}$` (`BACKUP INDEX` `B10` & `B10` title) and `higher-pT` as `higher-$p_{\mathrm{T}}$` (`B4` title).
