# Run-3 `2024 ppRef` (`5.36 TeV`) Official `HERWIG 7` (`TuneCH3`) Cards

## Official CMS Campaign & EOS Forest Location
- **DAS Dataset (`HIN-RunIIIpp5p36Winter24MiniAOD-00125`):**
  `/QCD_Pt-15to1200_TuneCH3_Flat_5p36TeV_herwig7/RunIIIpp5p36Winter24MiniAOD-141X_mcRun3_2024_realistic_ppRef5TeV_v7-v2/MINIAODSIM`
- **Generator Physics:** `HERWIG 7` `MEQCD2to2` (`15 < kT < 1200 GeV`, angular-ordered parton shower + cluster hadronization, `TuneCH3`), providing an independent shower and hadronization model against nominal `PYTHIA 8 CP5` ($p_{\mathrm{T}}$-ordered shower + Lund string fragmentation).
- **Reference EOS HiForest Directory (`lxplus`):**
  `/eos/cms/store/group/phys_heavyions/hbossi/OOJetSubstructure/MCForests/pp/`

## Card Roles
1. **`ppRef_Herwig7_lowpt_signalResponse.input`**
   - Paired 1-to-1 with `cardEECpp5v36TeVMC_lowpt_signalResponse.input` (`PYTHIA 8`).
   - Produces both the 1D-spectrum-reweighted `HERWIG 7` response (`JetPtWeight 2`) and the unweighted native `HERWIG 7` prior companion (`WritePythiaPriorCompanion 1`) in a single pass.
   - Used to evaluate:
     - **Cross-generator closure:** unfolding `HERWIG 7` `Reco` (`M`) with the `PYTHIA 8` response (`A, T`) vs. `HERWIG 7` `Truth`,
     - **Detector/fragmentation response variation:** unfolding `ppRef` data with the `HERWIG 7` response vs. the `PYTHIA 8` response.
2. **`ppRef_Herwig7_Nominal_RecoReco_pairs.input` & `ppRef_Herwig7_Nominal_RecoGen_pairs.input`**
   - Derive `RecoReco / RecoGen` close-pair efficiency maps in `HERWIG 7` for direct comparison against `PYTHIA 8` at small opening angles (`Delta r < 0.03`).
3. **`ppRef_Herwig7_Nominal_trackPairResolution.input`**
   - Fills `particleDeltaRResponse` and `particlePtResponse` (`FilledHistograms 279`).
   - Convert raw output into a `SmearingProvider`-compatible Run-3 smearing payload (`Run3DeltaRSmearingFile` / `Run3EnergyWeightSmearingFile`) via `plotting/evaluateHerwig7AndParticleSmearing.py build-smearing-file`.

> **Note on `Run3UsePpL1FastJet`:** All cards default to `Run3UsePpL1FastJet 0` to match `cardEECpp5v36TeVMC_lowpt_signalResponse.input`. When running on `ppRef` forests containing `ggHiNtuplizer/EventTree/rho` and `ak4PFJetAnalyzer/t/jtarea` with `Run3UsePpL1FastJet 1`, flip `Run3UsePpL1FastJet` to `1` coherently across Data, `PYTHIA 8`, and `HERWIG 7`.
