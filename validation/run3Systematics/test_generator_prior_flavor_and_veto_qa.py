#!/usr/bin/env python3
"""Unit & C++/Python contract tests for Run-3 Quark/Gluon Reweighting (B4),
HERWIG 7 + Track-Particle Smearing (B5), Generator-Level 2D Prior Reweighting (B6),
and Whole-Event Jet Veto Asymmetry QA (A3).
"""
from __future__ import annotations

import csv
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import uproot

REPO_ROOT = Path(__file__).resolve().parents[2]
PLOTTING_DIR = REPO_ROOT / "plotting"
if str(PLOTTING_DIR) not in sys.path:
    sys.path.insert(0, str(PLOTTING_DIR))

import auditRun3JetVetoQA as veto_qa  # noqa: E402
import evaluateHerwig7AndParticleSmearing as hw_eval  # noqa: E402
import reweightRun3Gen2DPrior as gen_rw  # noqa: E402


def _parse_card_kv(card_path: Path) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for raw_line in card_path.read_text().splitlines():
        line = raw_line.split("#", 1)[0].strip()
        if not line:
            continue
        tokens = line.split()
        out[tokens[0]] = tokens[1:]
    return out


def _make_synthetic_unfolding_system(seed: int = 42) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Create a realistic 11 x 11 x 32 jet-pT migration + EEC response satisfying T2 >= sum_jr Ad."""
    rng = np.random.default_rng(seed)
    n_j, n_dr = 11, 32
    dr = gen_rw.DR_GEOM_CENTERS
    Ad = np.zeros((n_j, n_j, n_dr), dtype=float)
    T2 = np.zeros((n_j, n_dr), dtype=float)

    # Steeply falling jet-pT spectrum with mildly pT-dependent EEC peak shifting to smaller Delta-r
    pt_yields = np.array([4000.0, 2600.0, 1600.0, 950.0, 620.0, 320.0, 170.0, 95.0, 25.0, 8.0, 2.0])
    peak_dr = np.array([0.090, 0.075, 0.062, 0.052, 0.044, 0.036, 0.030, 0.024, 0.019, 0.015, 0.012])

    for jt in range(n_j):
        pk = peak_dr[jt]
        shape = ((dr / pk) ** 0.9 / (1.0 + (dr / pk) ** 2.3)) * gen_rw.DR_WIDTHS
        shape /= np.sum(shape)
        t_spec = pt_yields[jt] * shape
        T2[jt, :] = t_spec

        # Smear truth jet pT across nearby reco jet bins with ~92% reconstruction efficiency above 20 GeV
        eff = 0.35 if jt == 0 else (0.70 if jt == 1 else 0.94)
        mig = np.zeros(n_j, dtype=float)
        for jr in range(max(0, jt - 2), min(n_j, jt + 3)):
            mig[jr] = math.exp(-0.5 * ((jr - jt) / 0.65) ** 2)
        mig = eff * mig / np.sum(mig)
        for jr in range(n_j):
            Ad[jr, jt, :] = mig[jr] * t_spec * (1.0 + 0.005 * rng.normal(size=n_dr))
            Ad[jr, jt, :] = np.maximum(0.0, Ad[jr, jt, :])
        T2[jt, :] = np.maximum(T2[jt, :], np.sum(Ad[:, jt, :], axis=0) * 1.03)

    # Zero sub-20 GeV reco bins per PR #7 low-pT signal response contract
    Ad[:2, :, :] = 0.0
    measured = np.sum(Ad, axis=1)
    return measured, Ad, T2


class TestQuarkGluonCppAndCards(unittest.TestCase):
    def test_cpp_quark_gluon_header_and_smearing_guards(self) -> None:
        harness_cpp = r"""
#include <cassert>
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include "Run3QuarkGluonWeight.h"

int main(int argc, char** argv) {
  using namespace EECRun3Flavor;
  assert(argc == 2);
  const std::string validRootPath = argv[1];

  // 1. PDG parton flavor classification
  for (int q : {-6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6}) {
    assert(ClassifyPartonFlavor(q) == PartonCategory::kQuark);
  }
  assert(ClassifyPartonFlavor(21) == PartonCategory::kGluon);
  assert(ClassifyPartonFlavor(-21) == PartonCategory::kGluon);
  assert(ClassifyPartonFlavor(0) == PartonCategory::kUnclassified);
  assert(ClassifyPartonFlavor(-999) == PartonCategory::kUnclassified);
  assert(ClassifyPartonFlavor(99) == PartonCategory::kUnclassified);

  // 2. Configuration validation
  ValidateQuarkGluonWeightConfig(1.0, 1.0, true, true, false);  // inactive on real data is fine
  ValidateQuarkGluonWeightConfig(1.0, 1.0, false, false, false); // inactive on legacy PbPb without keys is fine
  ValidateQuarkGluonWeightConfig(1.25, 0.75, false, true, true); // active on Run-3 MC

  bool caughtData = false;
  try { ValidateQuarkGluonWeightConfig(1.25, 0.75, true, true, true); }
  catch (const std::invalid_argument&) { caughtData = true; }
  assert(caughtData);

  bool caughtLegacy = false;
  try { ValidateQuarkGluonWeightConfig(1.25, 0.75, false, false, true); }
  catch (const std::invalid_argument&) { caughtLegacy = true; }
  assert(caughtLegacy);

  bool caughtNeg = false;
  try { ValidateQuarkGluonWeightConfig(-0.1, 1.0, false, true, true); }
  catch (const std::invalid_argument&) { caughtNeg = true; }
  assert(caughtNeg);

  bool caughtNan = false;
  try { ValidateQuarkGluonWeightConfig(std::numeric_limits<double>::quiet_NaN(), 1.0, false, true, true); }
  catch (const std::invalid_argument&) { caughtNan = true; }
  assert(caughtNan);

  // 3. Per-jet weight evaluation & coherent unfolding weights (M >= sum A, T >= sum A)
  assert(std::abs(EvaluateQuarkGluonWeight(2, 1.25, 0.75, true, false) - 1.25) < 1e-12);
  assert(std::abs(EvaluateQuarkGluonWeight(21, 1.25, 0.75, true, false) - 0.75) < 1e-12);
  assert(std::abs(EvaluateQuarkGluonWeight(0, 1.25, 0.75, true, false) - 1.0) < 1e-12);
  assert(std::abs(EvaluateQuarkGluonWeight(2, 1.25, 0.75, false, false) - 1.0) < 1e-12);
  assert(std::abs(EvaluateQuarkGluonWeight(2, 1.25, 0.75, true, true) - 1.0) < 1e-12);

  // Coherent Run-3 unfolding with genJetPt >= minTruthJetPtCut (5 GeV): uses weightAtGenPt * jetFlavorWeight
  const auto wMatch = ComputeCoherentUnfoldingWeights(true, 2, 52.0, 48.0, 5.0, 1.4, 2.0, 1.25);
  assert(std::abs(wMatch.recoWeight - 2.5) < 1e-12);
  assert(std::abs(wMatch.genWeight - 2.5) < 1e-12);
  assert(std::abs(wMatch.responseWeight - 2.5) < 1e-12);
  assert(std::abs(wMatch.companionWeight - 1.25) < 1e-12);

  // Coherent Run-3 fake/unmatched reco jet (genJetPt < minTruthJetPtCut): uses weightAtRecoPt * jetFlavorWeight
  const auto wFakeGlu = ComputeCoherentUnfoldingWeights(true, 2, 35.0, -999.0, 5.0, 1.6, 1.0, 0.75);
  assert(std::abs(wFakeGlu.recoWeight - 1.2) < 1e-12);
  assert(std::abs(wFakeGlu.companionWeight - 0.75) < 1e-12);

  // 4. Smearing path guards (preserving checkAnalyzerConfiguration.cxx error substrings)
  assert(ValidateRun3SmearingPath(validRootPath, false, "Run3DeltaRSmearingFile", "SmearDeltaR 0") == validRootPath);

  bool caughtEmpty = false;
  try { ValidateRun3SmearingPath("", false, "Run3DeltaRSmearingFile", "SmearDeltaR 0"); }
  catch (const std::invalid_argument& e) {
    caughtEmpty = (std::string(e.what()).find("SmearDeltaR 0") != std::string::npos);
  }
  assert(caughtEmpty);

  bool caughtRealDataSmear = false;
  try { ValidateRun3SmearingPath(validRootPath, true, "Run3EnergyWeightSmearingFile", "SmearEnergyWeight 0"); }
  catch (const std::invalid_argument& e) {
    caughtRealDataSmear = (std::string(e.what()).find("SmearEnergyWeight 0") != std::string::npos);
  }
  assert(caughtRealDataSmear);

  bool caughtLegacy2018 = false;
  try { ValidateRun3SmearingPath("smearingFiles/PbPbMC2018_DeltaR.root", false, "Run3DeltaRSmearingFile", "SmearDeltaR 0"); }
  catch (const std::invalid_argument&) { caughtLegacy2018 = true; }
  assert(caughtLegacy2018);

  bool caughtMissingFile = false;
  try { ValidateRun3SmearingPath("/nonexistent/run3_smear.root", false, "Run3DeltaRSmearingFile", "SmearDeltaR 0"); }
  catch (const std::invalid_argument&) { caughtMissingFile = true; }
  assert(caughtMissingFile);

  return 0;
}
"""
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            cpp_file = tmp_dir / "harness.cxx"
            bin_file = tmp_dir / "harness"
            dummy_root = tmp_dir / "run3_ppRef_smearing_tables.root"
            dummy_root.write_bytes(b"ROOT")
            cpp_file.write_text(harness_cpp)
            subprocess.run(
                [
                    "g++",
                    "-std=c++17",
                    "-O2",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                    f"-I{REPO_ROOT / 'src'}",
                    str(cpp_file),
                    "-o",
                    str(bin_file),
                ],
                check=True,
            )
            subprocess.run([str(bin_file), str(dummy_root)], check=True)

    def test_quark_gluon_and_herwig7_cards_parity(self) -> None:
        oo_nom = _parse_card_kv(REPO_ROOT / "cardEECOOMC_lowpt_signalResponse.input")
        pp_nom = _parse_card_kv(REPO_ROOT / "cardEECpp5v36TeVMC_lowpt_signalResponse.input")

        qg_dir = REPO_ROOT / "cards/OO2025_QuarkGluon"
        oo_q = _parse_card_kv(qg_dir / "OOMC_lowpt_quarkEnriched_signalResponse.input")
        oo_g = _parse_card_kv(qg_dir / "OOMC_lowpt_gluonEnriched_signalResponse.input")
        pp_q = _parse_card_kv(qg_dir / "ppRefMC_lowpt_quarkEnriched_signalResponse.input")
        pp_g = _parse_card_kv(qg_dir / "ppRefMC_lowpt_gluonEnriched_signalResponse.input")

        self.assertEqual(oo_q["Run3QuarkJetWeight"], ["1.25"])
        self.assertEqual(oo_q["Run3GluonJetWeight"], ["0.75"])
        self.assertEqual(oo_g["Run3QuarkJetWeight"], ["0.75"])
        self.assertEqual(oo_g["Run3GluonJetWeight"], ["1.25"])
        self.assertEqual(pp_q["Run3QuarkJetWeight"], ["1.25"])
        self.assertEqual(pp_q["Run3GluonJetWeight"], ["0.75"])
        self.assertEqual(pp_g["Run3QuarkJetWeight"], ["0.75"])
        self.assertEqual(pp_g["Run3GluonJetWeight"], ["1.25"])

        # Every key in nominal low-pT signalResponse must match exactly except the added flavor weights
        for key, val in oo_nom.items():
            self.assertEqual(oo_q[key], val, f"OO quark card drift on {key}")
            self.assertEqual(oo_g[key], val, f"OO gluon card drift on {key}")
        for key, val in pp_nom.items():
            self.assertEqual(pp_q[key], val, f"ppRef quark card drift on {key}")
            self.assertEqual(pp_g[key], val, f"ppRef gluon card drift on {key}")

        # Verify HERWIG 7 ppRef 2024 campaign cards
        hw_dir = REPO_ROOT / "cards/ppRef2024_Herwig7"
        hw_resp = _parse_card_kv(hw_dir / "ppRef_Herwig7_lowpt_signalResponse.input")
        hw_rr = _parse_card_kv(hw_dir / "ppRef_Herwig7_Nominal_RecoReco_pairs.input")
        hw_rg = _parse_card_kv(hw_dir / "ppRef_Herwig7_Nominal_RecoGen_pairs.input")
        hw_res = _parse_card_kv(hw_dir / "ppRef_Herwig7_Nominal_trackPairResolution.input")

        for card in (hw_resp, hw_rr, hw_rg, hw_res):
            self.assertEqual(card["DataType"], ["12"])
            self.assertEqual(card["Run3JEC"], ["1"])
            self.assertEqual(card["Run3UsePpL1FastJet"], ["0"])
            self.assertEqual(card["Run3JetID"], ["1"])
            self.assertEqual(card["ApplyJetVeto"], ["1"])
            self.assertEqual(card["JetVetoPtConvention"], ["stored"])
            self.assertEqual(card["DisableTrackPairEfficiencyCorrection"], ["1"])

        # Response card matches nominal PYTHIA 8 ppRef low-pT signalResponse 1-to-1
        for key, val in pp_nom.items():
            self.assertEqual(hw_resp[key], val, f"HERWIG 7 response card drift on {key}")
        self.assertEqual(hw_resp["WritePythiaPriorCompanion"], ["1"])
        self.assertEqual(hw_resp["FilledHistograms"], ["131"])
        self.assertEqual(hw_rr["McCorrelationType"], ["0"])
        self.assertEqual(hw_rg["McCorrelationType"], ["1"])
        self.assertEqual(hw_rr["FilledHistograms"], ["23"])
        self.assertEqual(hw_rg["FilledHistograms"], ["23"])
        self.assertEqual(hw_res["FilledHistograms"], ["279"])

        # Verify SmearingProvider uses TrackPtBinEdgesEEC to match WriteTrackParticleMatchingHistograms
        smear_src = (REPO_ROOT / "src/SmearingProvider.cxx").read_text()
        self.assertIn("GetNTrackPtBinsEEC", smear_src)
        self.assertIn("GetLowBinBorderTrackPtEEC", smear_src)


class TestGenerator2DPriorReweighting(unittest.TestCase):
    def test_gen_only_invariance_and_reco_rejection(self) -> None:
        measured, Ad, T2 = _make_synthetic_unfolding_system(seed=7)
        table = gen_rw.make_benchmark_quenched_table("jewel_recoils")
        W = gen_rw.build_theory_weight_grid_from_table(table)

        with self.assertRaisesRegex(ValueError, "Reco-level prior reweighting"):
            gen_rw.reweight_2d_response_gen_only(Ad, T2, W, target_axis="reco")

        # Shape-only preserves 1D truth jet-pT marginals AND P(reco | gen) to < 1e-12
        Ad_sh, T2_sh, _ = gen_rw.reweight_2d_response_gen_only(Ad, T2, W, mode="shape_only")
        np.testing.assert_allclose(np.sum(T2_sh, axis=1), np.sum(T2, axis=1), rtol=1e-12)
        diff_sh = gen_rw.verify_forward_kernel_invariance(Ad, T2, Ad_sh, T2_sh)
        self.assertLess(diff_sh, 1e-12)

        # Joint 2D modifies 1D truth jet-pT spectrum while STILL keeping P(reco | gen) invariant to < 1e-12
        Ad_jt, T2_jt, _ = gen_rw.reweight_2d_response_gen_only(Ad, T2, W, mode="joint_2d")
        self.assertFalse(np.allclose(np.sum(T2_jt, axis=1), np.sum(T2, axis=1)))
        diff_jt = gen_rw.verify_forward_kernel_invariance(Ad, T2, Ad_jt, T2_jt)
        self.assertLess(diff_jt, 1e-12)

        # Physics verification: 5-iteration D'Agostini damps genuine gen-level prior variation,
        # whereas naive reco-coordinate scaling corrupts P(reco | gen) and inflates the shift.
        summary = gen_rw.evaluate_prior_shift_summary(measured, Ad, T2, W, mode="joint_2d", n_iter=5)
        gen_j4_shift = summary["jet_bins"]["J4"]["max_abs_rel_shift_pct"]
        self.assertLess(gen_j4_shift, 2.5)

        Ad_bad_reco = Ad * W[:, None, :]
        T2_bad_reco = np.maximum(T2, np.sum(Ad_bad_reco, axis=0))
        with self.assertRaises(ValueError):
            gen_rw.verify_forward_kernel_invariance(Ad, T2, Ad_bad_reco, T2_bad_reco)

    def test_table_formats_and_cli(self) -> None:
        measured, Ad, T2 = _make_synthetic_unfolding_system(seed=11)
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            in_npz = tdir / "oo_bundle.npz"
            np.savez(in_npz, measured_oo=measured, Ad_nom=Ad, T2_nom=T2, unfolded_pp=T2)

            # CSV format with quenched & vacuum columns
            csv_path = tdir / "hybrid_table.csv"
            with csv_path.open("w", newline="") as f:
                w = csv.writer(f)
                w.writerow(["pt_low", "pt_high", "delta_r", "quenched", "vacuum", "pt_scale"])
                for lo, hi in [(20.0, 40.0), (40.0, 80.0), (80.0, 200.0)]:
                    for dr_v in [0.008, 0.04, 0.15, 0.38]:
                        w.writerow([lo, hi, dr_v, 1.0 + 0.3 * dr_v, 1.0, 0.96])

            out_json = tdir / "rw_report.json"
            rc = gen_rw.main([
                "--input-npz", str(in_npz),
                "--theory-table", str(csv_path),
                "--mode", "joint_2d",
                "--output-json", str(out_json),
            ])
            self.assertEqual(rc, 0)
            rep = json.loads(out_json.read_text())
            self.assertLess(rep["forward_kernel_max_abs_diff"], 1e-12)
            self.assertIn("oo_over_pp_max_abs_rel_shift_pct", rep["jet_bins"]["J45"])


class TestHerwig7AndSmearingEvaluator(unittest.TestCase):
    def test_cross_generator_unfolding_and_uproot_pair_shift(self) -> None:
        m_py, Ad_py, T2_py = _make_synthetic_unfolding_system(seed=19)

        # Identity closure when HERWIG == PYTHIA
        id_rep = hw_eval.evaluate_cross_generator_unfolding(m_py, Ad_py, T2_py, T2_py, n_iter=6)
        self.assertLess(id_rep["cross_generator_closure"]["J4"]["max_abs_nonclosure_pct"], 1e-9)

        # Perturbed HERWIG 7 angular & migration model
        tilt = 1.0 + 0.08 * np.log(np.maximum(gen_rw.DR_GEOM_CENTERS, 1e-3) / 0.05)
        Ad_hw = Ad_py * tilt[None, None, :]
        T2_hw = T2_py * tilt[None, :]
        m_hw = np.sum(Ad_hw, axis=1)
        rep = hw_eval.evaluate_cross_generator_unfolding(
            m_hw, Ad_py, T2_py, T2_hw, measured_data=m_hw, Ad_herwig=Ad_hw, n_iter=5
        )
        self.assertIn("data_response_model_shift", rep)
        self.assertGreater(rep["data_response_model_shift"]["J4"]["max_abs_rel_shift_pct"], 0.0)

        # Uproot pair-efficiency comparison: plateau normalization cancels overall scale factor (e.g. 2.5x)
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            dr = gen_rw.DR_GEOM_CENTERS
            base_spec = ((dr / 0.04) ** 0.8 / (1.0 + (dr / 0.04) ** 2.1)) * 1e4
            eff_py = np.where(dr < 0.10, 0.92 + 0.8 * dr, 1.0)
            eff_hw = np.where(dr < 0.10, 0.90 + 1.0 * dr, 1.0)

            paths = [tdir / f"{name}.root" for name in ("py_rr", "py_rg", "hw_rr", "hw_rg")]
            arrays = [2.5 * base_spec * eff_py, base_spec, 0.7 * base_spec * eff_hw, base_spec]
            for p, arr in zip(paths, arrays):
                with uproot.recreate(p) as rf:
                    rf["energyEnergyCorrelator/energyEnergyCorrelator_Signal_C0J4T1"] = (
                        arr.astype(np.float64),
                        gen_rw.DELTA_R_EDGES,
                    )

            out_json = tdir / "pair_shift.json"
            rc = hw_eval.main([
                "pair-efficiency",
                "--pythia-reco-reco", str(paths[0]),
                "--pythia-reco-gen", str(paths[1]),
                "--herwig-reco-reco", str(paths[2]),
                "--herwig-reco-gen", str(paths[3]),
                "--output-json", str(out_json),
            ])
            self.assertEqual(rc, 0)
            prep = json.loads(out_json.read_text())
            b0 = prep["bins"]["C0J4T1"]
            # Above Delta-r >= 0.10 both corrections equal 1.0 exactly; below 0.10 ~2% fragmentation shift
            self.assertGreater(b0["active_max_abs_shift_pct"], 1.5)
            self.assertLess(b0["active_max_abs_shift_pct"], 3.0)

    def test_smearing_table_audit_via_uproot(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            smear_root = tdir / "smear_tables.root"
            # C0J4T1: exact diagonal 32x32 matrix -> 0.0% folded shift
            diag_mat = np.diag(np.full(32, 500.0))
            # C0J5T1: tri-diagonal angular smearing -> non-zero folded shift
            tri_mat = np.diag(np.full(32, 400.0)) + np.diag(np.full(31, 45.0), 1) + np.diag(np.full(31, 45.0), -1)
            w_edges = np.linspace(0.5, 1.5, 51)
            w_centers = 0.5 * (w_edges[:-1] + w_edges[1:])
            w_hist = np.exp(-0.5 * ((w_centers - 1.005) / 0.04) ** 2) * 1000.0

            with uproot.recreate(smear_root) as rf:
                rf["particleDeltaRResponseMatrix/particleDeltaRResponseMatrix_C0J4T1"] = (
                    diag_mat, gen_rw.DELTA_R_EDGES, gen_rw.DELTA_R_EDGES
                )
                rf["particleDeltaRResponseMatrix/particleDeltaRResponseMatrix_C0J5T1"] = (
                    tri_mat, gen_rw.DELTA_R_EDGES, gen_rw.DELTA_R_EDGES
                )
                rf["particlePairPtClosure/particlePairPtClosure_C0J4T1"] = (w_hist, w_edges)

            rep = hw_eval.evaluate_particle_smearing_tables(smear_root)
            self.assertEqual(rep["n_populated_angular_matrices"], 2)
            self.assertLess(rep["angular_response"]["C0J4T1"]["folded_eec_max_abs_shift_pct"], 1e-12)
            self.assertGreater(rep["angular_response"]["C0J5T1"]["folded_eec_max_abs_shift_pct"], 0.1)
            self.assertAlmostEqual(
                rep["energy_weight_closure"]["C0J4T1"]["mean_weight_ratio"], 1.005, places=2
            )


def _write_synthetic_veto_root(
    path: Path,
    *,
    checked: int = 10000,
    vetoed: int = 1520,
    mix_vetoed: int | None = None,
    strip_boost: float = 1.0,
    zero_forward: bool = False,
    leak_hot_zone: float = 0.0,
    convention: str = "stored",
    jet_id_disabled: bool = False,
) -> None:
    kept = checked - vetoed
    m_vetoed = vetoed if mix_vetoed is None else mix_vetoed
    m_kept = checked - m_vetoed
    ev_counts = np.array([checked, kept, vetoed, checked, m_kept, m_vetoed], dtype=np.float64)
    ev_edges = np.linspace(-0.5, 5.5, 7)

    eta_edges = np.linspace(-5.2, 5.2, 105)
    phi_edges = np.linspace(-math.pi, math.pi, 73)
    eta_c = 0.5 * (eta_edges[:-1] + eta_edges[1:])
    abs_eta = np.abs(eta_c)

    veto_map = np.zeros((104, 72), dtype=np.float64)
    veto_map[55:58, 10:15] = 100.0  # active hot zone

    before = np.where(abs_eta[:, None] <= 5.0, 20.0, 0.0) * np.ones((104, 72), dtype=np.float64)
    if zero_forward:
        before[abs_eta >= 1.6, :] = 0.0
    strip_mask = (abs_eta >= 0.8) & (abs_eta <= 1.3)
    before[strip_mask, :] *= strip_boost

    after = before * (kept / checked)
    after[veto_map > 0.0] = leak_hot_zone

    act_edges_x = np.array([-0.5, 0.5, 1.5, 2.5])
    act_edges_y = np.array([-1.0, 0.0, 30.0, 50.0, 90.0, 100.0])
    act_vals = np.zeros((3, 5), dtype=np.float64)
    # Populate OO 0-30, 30-50, 50-90 evenly
    for c_idx, frac in ((1, 0.35), (2, 0.25), (3, 0.40)):
        c_chk = round(checked * frac)
        c_rej = round(vetoed * frac)
        act_vals[:, c_idx] = [c_chk, c_chk - c_rej, c_rej]

    # 3D selectionPtCounts: (500, 7, 101)
    pt_edges = np.linspace(0.0, 1000.0, 501)
    sel_edges = np.linspace(-0.5, 6.5, 8)
    cent_edges = np.linspace(-1.0, 100.0, 102)
    sel_counts = np.zeros((500, 7, 101), dtype=np.float64)
    pt_c = 0.5 * (pt_edges[:-1] + pt_edges[1:])
    spec = 800.0 * np.exp(-pt_c / 45.0)
    sel_counts[:, 0, 10] = spec
    sel_counts[:, 1, 10] = 0.98 * spec
    if not jet_id_disabled:
        sel_counts[:, 2, 10] = 0.99 * spec
        sel_counts[:, 3, 10] = 0.97 * spec
        sel_counts[:, 5, 10] = 0.97 * spec * (kept / checked)
    else:
        sel_counts[:, 5, 10] = 0.98 * spec * (kept / checked)

    with uproot.recreate(path) as rf:
        rf["jetVetoEventCounts"] = (ev_counts, ev_edges)
        rf["signalEligibleJetEtaPhiBeforeVeto"] = (before, eta_edges, phi_edges)
        rf["signalEligibleJetEtaPhiAfterVeto"] = (after, eta_edges, phi_edges)
        rf["mixingEligibleJetEtaPhiBeforeVeto"] = (before, eta_edges, phi_edges)
        rf["mixingEligibleJetEtaPhiAfterVeto"] = (after, eta_edges, phi_edges)
        rf["run3JetQA/signalVetoEventsActivity"] = (act_vals, act_edges_x, act_edges_y)
        rf["run3JetQA/configuredJetVetoMap"] = (veto_map, eta_edges, phi_edges)
        rf["run3JetQA/selectionPtCounts"] = (sel_counts, pt_edges, sel_edges, cent_edges)
        rf["run3JetQA/JetIDState"] = (
            "DISABLED by explicit pp MC card" if jet_id_disabled else "ENABLED"
        )
        rf["JCard/JetVetoPtConventionString"] = convention


class TestRun3JetVetoQAAuditor(unittest.TestCase):
    def test_healthy_vs_asymmetric_and_faulty_veto_qa(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            data_ok = tdir / "oo_data_stored.root"
            mc_ok = tdir / "oo_mc_recomp.root"
            mc_bad_asym = tdir / "oo_mc_asym20.root"
            mc_bad_leak = tdir / "oo_mc_leak.root"
            pp_mc_noid = tdir / "pp_mc_noid.root"

            _write_synthetic_veto_root(data_ok, vetoed=1520, convention="stored")
            _write_synthetic_veto_root(mc_ok, vetoed=1575, convention="stored")
            _write_synthetic_veto_root(mc_bad_asym, vetoed=2040, strip_boost=2.4, convention="stored")
            _write_synthetic_veto_root(mc_bad_leak, vetoed=1560, zero_forward=True, leak_hot_zone=3.0, convention="stored")
            _write_synthetic_veto_root(pp_mc_noid, vetoed=1540, convention="recomputed", jet_id_disabled=True)

            # 1. Healthy Data vs MC passes strict mode
            out_ok_json = tdir / "ok.json"
            out_ok_md = tdir / "ok.md"
            rc_ok = veto_qa.main([
                "--data", str(data_ok),
                "--mc", str(mc_ok),
                "--output-json", str(out_ok_json),
                "--output-md", str(out_ok_md),
                "--strict",
            ])
            self.assertEqual(rc_ok, 0)
            rep_ok = json.loads(out_ok_json.read_text())
            self.assertEqual(rep_ok["status"], "PASS")
            self.assertIn("PASS", out_ok_md.read_text())

            # 2. HIN-26-018-style 20.4% MC vs 15.2% Data asymmetry + |eta|~1 strip excess is caught!
            out_bad_json = tdir / "asym.json"
            rc_asym = veto_qa.main([
                "--data", str(data_ok),
                "--mc", str(mc_bad_asym),
                "--alt-mc", str(pp_mc_noid),
                "--output-json", str(out_bad_json),
                "--strict",
            ])
            self.assertEqual(rc_asym, 1)
            rep_asym = json.loads(out_bad_json.read_text())
            self.assertEqual(rep_asym["status"], "FLAGGED")
            joined_flags = "\n".join(rep_asym["flags"])
            self.assertIn("signal rejection rate asymmetry MC - Data = +5.20 pp", joined_flags)
            self.assertIn("0.8 <= |eta| <= 1.3", joined_flags)
            self.assertIn("convention_comparison", rep_asym)

            # 3. Hot-zone leakage & missing forward |eta| in [1.6, 5.0] are caught, and ppRef JetID-disabled stage-1 fallback works
            rep_leak = veto_qa.audit_veto_consistency(veto_qa.extract_veto_qa_from_root(mc_bad_leak))
            self.assertEqual(rep_leak["status"], "FLAGGED")
            leak_flags = "\n".join(rep_leak["flags"])
            self.assertIn("zero eligible jets in forward 1.6 <= |eta| <= 5.0", leak_flags)
            self.assertIn("non-zero surviving jets inside active veto zones", leak_flags)

            rep_pp_noid = veto_qa.audit_veto_consistency(veto_qa.extract_veto_qa_from_root(pp_mc_noid))
            self.assertEqual(rep_pp_noid["status"], "PASS")
            self.assertAlmostEqual(
                rep_pp_noid["data"]["jet_pt_survival"]["J4_40_60"]["survival_pct"], 84.6, places=1
            )


if __name__ == "__main__":
    unittest.main()
