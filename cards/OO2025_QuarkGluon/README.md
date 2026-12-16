# Run-3 `OO` (`2025`) & `ppRef` (`2024`) Quark/Gluon Fraction Reweighting Cards

## Physics Purpose
Because no official CMS full-GEANT4 `HERWIG 7 + HIJING` embedded `OO` production exists, sensitivity of the `OO` detector unfolding response $P(\mathrm{reco}\mid\mathrm{gen})$ and close-pair efficiency maps to medium-induced fragmentation and flavor changes is bracketed directly inside `PYTHIA 8 + HIJING` using the native initiating-parton branch `refparton_flavorForB` bound in `HighForestReader`, `GeneratorLevelForestReader`, and `UnfoldingForestReader`:
- **Quark-initiated jets (`1 <= |refparton_flavorForB| <= 6`):** scaled by `Run3QuarkJetWeight`
- **Gluon-initiated jets (`|refparton_flavorForB| == 21`):** scaled by `Run3GluonJetWeight`
- **Unmatched / pure-UE / unclassified jets:** kept at `1.0`

Per-jet flavor weights are applied **coherently at generator level** across `fhUnfoldingResponse`, `fhUnfoldingTruth`, `fhUnfoldingMeasured` (preserving `M >= sum_j A` and `T >= sum_i A` identically), `fhInclusiveJet`, `fhEnergyEnergyCorrelator`, `PairExportFile` JSONL (`"parton_flavor"` and `"jet_weight"`), and `WritePythiaPriorCompanion 1` outputs.

## Provided Variations
- **`OOMC_lowpt_quarkEnriched_signalResponse.input`** (`Run3QuarkJetWeight 1.25`, `Run3GluonJetWeight 0.75`, $w_q / w_g = 1.67$): models QGP color-factor energy-loss enrichment of surviving `OO` jets in narrower/harder quark jets ($C_A / C_F = 9/4$).
- **`OOMC_lowpt_gluonEnriched_signalResponse.input`** (`Run3QuarkJetWeight 0.75`, `Run3GluonJetWeight 1.25`, $w_q / w_g = 0.60$): symmetric opposite variation.
- **`ppRefMC_lowpt_quarkEnriched_signalResponse.input` & `ppRefMC_lowpt_gluonEnriched_signalResponse.input`**: matching `5.36 TeV` `ppRef` variations for correlated vs. differential (`OO`-only quenching flavor shift vs. coherent vacuum $q/g$ PDF/shower uncertainty) propagation onto `OO / pp`.
