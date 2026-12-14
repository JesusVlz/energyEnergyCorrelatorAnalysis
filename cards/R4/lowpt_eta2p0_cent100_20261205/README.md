# Low-$p_{\mathrm{T}}$ (`pT_trk > 0.5 GeV`), $|\eta_{\mathrm{jet}}| < 2.0$, `0–100%` Centrality Campaign Cards (`2026-12-05`)

## Key Physics & Calibration Settings

| Parameter | OO DATA (`OO_Data_lowpt05_eta2p0_cent0to100.input`) | ppRef DATA (`pp_Data_*_lowpt05_eta2p0.input`) |
| :--- | :--- | :--- |
| **`DataType` / `TriggerSelection`** | `9` (`HLT_MinimumBiasHF_OR_BptxAND_v1`, `8`) | `11` (`HLT_PPRefZeroBias_v6`, `8`) |
| **`JetRadius` / `JetAxis`** | `R = 0.4`, WTA (`1`) | `R = 0.4`, WTA (`1`) |
| **`JetEtaCut`** | **`2.0`** ($|\eta_{\mathrm{jet}}| < 2.0$, cone within $|\eta_{\mathrm{trk}}| < 2.4$) | **`2.0`** ($|\eta_{\mathrm{jet}}| < 2.0$, cone within $|\eta_{\mathrm{trk}}| < 2.4$) |
| **`CentralityBinEdges`** | **`0 30 50 90 100`** (`C0..C3`, full `0–100%`) | **`-1 100`** (`C0`, inclusive) |
| **`MinTrackPtCut` / `MinPairTrackPt`** | **`0.5` GeV** / **`0.5` GeV** | **`0.5` GeV** / **`0.5` GeV** |
| **`TrackPtBinEdgesEEC`** | `0.5 1 1.5 2 3 300` GeV | `0.5 1 1.5 2 3 300` GeV |
| **`JetPtBinEdgesEEC`** | `5 10 20 30 40 60 80 100 200 300 500 5020` GeV | `5 10 20 30 40 60 80 100 200 300 500 5020` GeV |
| **`Run3TrackPairCorrectionFile`** | `trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202/trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root` | `trackCorrectionTables/pp2024/pair/lowpt_weighted_20261202/trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root` |
| **`BackgroundMethods`** | `6` (Perpendicular + 2-partner Mixed Cone, prebuilt lookup) | `6` (Perpendicular + 2-partner Mixed Cone, prebuilt lookup) |
| **`DoublePrecisionCovariance`** | `1` (`THnSparseD` unfolding covariance) | `1` (`THnSparseD` unfolding covariance) |
