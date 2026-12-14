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
- Integrated `OO 0-100%` (no pileup filter) rendered in separate figures and excluded from `0-30%, 30-50%, 50-90%` centrality evolution.
- `pp` naming everywhere (zero `ppRef` in labels, headers, or filenames).
- Thin `LineWidth = 1`, regular Helvetica `font = 42` `CMS Internal` histogram style.
- Strictly `.pdf` outputs in `figures/presentation_individual/` and `figures/presentation_update/`, verified via `verify_all_guidelines.py`.
