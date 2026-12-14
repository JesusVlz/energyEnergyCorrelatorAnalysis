"""Automated regression suite covering PR #7 first- and second-review contracts, C++ preflight,
dual-role response isolation, coupled MC refolding, shared-donor mixing, cards, and driver CLI."""
from __future__ import annotations

import copy
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import textwrap
import unittest

import numpy as np

from pilot_contract import read_card, validate_product_metadata
from study_root import CONTRACT_KEYS, assert_compatible

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "plotting"))
import buildMethodologyFixedUnfoldingCache as fixed_cache  # noqa: E402
import makeMethodSuperiorityProof as proof_mod  # noqa: E402


CPP_HARNESS = r"""
#include "EECPreSubtractionContract.h"
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

struct StubHist1D {
  std::vector<double> edges;
  std::vector<double> vals;
  std::vector<double> errs;
  StubHist1D(const std::vector<double>& e, const std::vector<double>& v, const std::vector<double>& er)
    : edges(e), vals(v), errs(er) {}
  int GetNbinsX() const { return static_cast<int>(vals.size()); }
  double GetBinLowEdge(int b) const { return edges.at(b - 1); }
  double GetBinWidth(int b) const { return edges.at(b) - edges.at(b - 1); }
  double GetBinContent(int b) const { return vals.at(b - 1); }
  double GetBinError(int b) const { return errs.at(b - 1); }
};

template <typename Fn>
void ExpectThrows(Fn fn, const char* label){
  bool threw = false;
  try { fn(); } catch(const std::exception&) { threw = true; }
  if(!threw){
    std::cerr << "FAIL: expected exception for " << label << "\n";
    std::exit(1);
  }
}

int main(){
  using namespace EECPreSubtractionContract;

  // 1. Response subevent provenance & PRE/POST/UE-only contract checks
  bool pure = true;
  int effOldOO = ResolveEffectiveResponseSubeventCut(false, -1, true, 2, 10, &pure);
  assert(effOldOO == 2 && !pure);
  int effNewOO = ResolveEffectiveResponseSubeventCut(true, 0, true, 2, 10, &pure);
  assert(effNewOO == 0 && pure);
  int effUeOO = ResolveEffectiveResponseSubeventCut(true, 1, true, 2, 10, &pure);
  assert(effUeOO == 1 && !pure);
  int effIncPP = ResolveEffectiveResponseSubeventCut(true, 2, true, 2, 12, &pure);
  assert(effIncPP == 2 && !pure);

  // Auto (-1) and forced PRE (1) MUST reject Run-3 mixed-cone DATA paired with inclusive OO response:
  ExpectThrows([&]{
    ResolveSubtractionModeAndValidateContract(-1, true, true, false, true, true, false, 2);
  }, "auto PRE with inclusive OO response");
  ExpectThrows([&]{
    ResolveSubtractionModeAndValidateContract(1, true, true, false, true, true, false, 2);
  }, "forced PRE with inclusive OO response");
  // POST (0) MUST reject BOTH pure-signal (0) AND UE-only (1) heavy-ion responses:
  ExpectThrows([&]{
    ResolveSubtractionModeAndValidateContract(0, true, true, false, true, true, true, 0);
  }, "POST with pure-signal OO response");
  ExpectThrows([&]{
    ResolveSubtractionModeAndValidateContract(0, true, true, false, true, true, false, 1);
  }, "POST with UE-only (1) OO response");
  ExpectThrows([&]{
    ResolveSubtractionModeAndValidateContract(0, true, false, false, true, true, false, 1);
  }, "POST with UE-only (1) pp response");
  ExpectThrows([&]{
    ResolveSubtractionModeAndValidateContract(-1, false, true, false, false, false, false, 1);
  }, "auto non-Run3 with UE-only (1) response");

  // Verified PRE succeeds when both DATA mixed cones and pure-signal response (0) hold:
  assert(ResolveSubtractionModeAndValidateContract(-1, true, true, false, true, true, true, 0) == true);
  assert(ResolveSubtractionModeAndValidateContract(1, true, true, false, true, true, true, 0) == true);
  // Legacy POST succeeds when explicitly requested (-p 0) with inclusive response (2):
  assert(ResolveSubtractionModeAndValidateContract(0, true, true, false, true, true, false, 2) == false);

  // 2. Outlier veto retains truth jet once as miss (M=0, A=0, T=12, Miss=12)
  auto noVeto = EvaluateOutlierVetoBookkeeping(25.0, 65.0, 30.0, 5.0, 20.0, true, false, 12.0);
  assert(!noVeto.vetoedRecoJet && noVeto.measuredFill == 12.0 && noVeto.responseFill == 12.0 && noVeto.truthFill == 12.0 && noVeto.missFill == 0.0);
  auto withVeto = EvaluateOutlierVetoBookkeeping(25.0, 65.0, 30.0, 5.0, 20.0, true, true, 12.0);
  assert(withVeto.vetoedRecoJet && !withVeto.consumedMatchedGenJet);
  assert(withVeto.measuredFill == 0.0 && withVeto.responseFill == 0.0 && withVeto.truthFill == 12.0 && withVeto.missFill == 12.0);

  // 3. Missing JM2/M11/M12 or axis mismatch MUST fail fast
  std::vector<double> edges = {0.01, 0.11, 0.51};
  StubHist1D hRaw(edges, {10.0, 10.0}, {1.0, 1.0});
  StubHist1D hJM1(edges, {3.0, 3.0}, {0.5, 0.5});
  StubHist1D hJM2(edges, {3.0, 3.0}, {0.5, 0.5});
  StubHist1D hM11(edges, {2.0, 2.0}, {0.4, 0.4});
  StubHist1D hM22(edges, {2.0, 2.0}, {0.4, 0.4});
  StubHist1D hM12(edges, {1.0, 1.0}, {0.3, 0.3});

  std::vector<double> netOut, signedOut, bgVarOut, rawErrOut;
  PreSubtractionAuditSummary audit;
  ExpectThrows([&]{
    PreflightAndSubtractMixedConeBin<StubHist1D>(
      &hRaw, &hJM1, nullptr, &hM11, &hM22, &hM12, true, 40.0, 0.4, false, "stub_missing_JM2",
      netOut, signedOut, bgVarOut, rawErrOut, audit);
  }, "missing JM2");

  PreSubtractionAuditSummary auditNoM22;
  PreflightAndSubtractMixedConeBin<StubHist1D>(
    &hRaw, &hJM1, &hJM2, &hM11, nullptr, &hM12, false, 40.0, 0.4, false, "stub_no_M22",
    netOut, signedOut, bgVarOut, rawErrOut, auditNoM22);
  assert(std::abs(netOut[0] - 0.6) < 1e-12);
  assert(bgVarOut[0] > 0.0);

  // 4. Negative Raw - B_mix cell handling
  StubHist1D hJM1_big(edges, {11.0, 11.0}, {0.5, 0.5});
  StubHist1D hJM2_big(edges, {11.0, 11.0}, {0.5, 0.5});
  ExpectThrows([&]{
    PreSubtractionAuditSummary a1;
    PreflightAndSubtractMixedConeBin<StubHist1D>(
      &hRaw, &hJM1_big, &hJM2_big, &hM11, &hM22, &hM12, true, 40.0, 0.4, false, "neg_strict",
      netOut, signedOut, bgVarOut, rawErrOut, a1);
  }, "negative cell strict mode");
  ExpectThrows([&]{
    PreSubtractionAuditSummary a2;
    PreflightAndSubtractMixedConeBin<StubHist1D>(
      &hRaw, &hJM1_big, &hJM2_big, &hM11, &hM22, &hM12, true, 40.0, 0.4, true, "neg_in_cone",
      netOut, signedOut, bgVarOut, rawErrOut, a2);
  }, "negative cell inside physical cone even with tail truncation");
  PreSubtractionAuditSummary aTail;
  PreflightAndSubtractMixedConeBin<StubHist1D>(
    &hRaw, &hJM1_big, &hJM2_big, &hM11, &hM22, &hM12, true, 300.0, 0.4, true, "neg_tail_300",
    netOut, signedOut, bgVarOut, rawErrOut, aTail);
  assert(netOut[0] == 0.0 && signedOut[0] < 0.0 && aTail.clippedTailCells == 2);

  // 5. Second-review provenance & multi-family update guards:
  // (a) File-level PRE tag with stripped family keys MUST throw:
  ExpectThrows([&]{
    ResolveVerifiedFamilyPreSubtractionFlag("PRE_UNFOLDING_MIXED_CONE", "", false, 0);
  }, "file-level PRE tag alone without family keys");
  // (b) Family PRE tag without explicit PreSubtractionVerified_family<N>=1 MUST throw:
  ExpectThrows([&]{
    ResolveVerifiedFamilyPreSubtractionFlag("PRE_UNFOLDING_MIXED_CONE", "PRE_UNFOLDING_MIXED_CONE", false, 0);
  }, "family PRE tag without verification param");
  ExpectThrows([&]{
    ResolveVerifiedFamilyPreSubtractionFlag("", "PRE_UNFOLDING_MIXED_CONE", false, 0);
  }, "family PRE tag alone without verification param");
  ExpectThrows([&]{
    ResolveVerifiedFamilyPreSubtractionFlag("PRE_UNFOLDING_MIXED_CONE", "PRE_UNFOLDING_MIXED_CONE", true, 0);
  }, "family PRE tag with verification param=0");
  // (c) Multi-family in-place update MUST throw:
  ExpectThrows([&]{
    ValidateOutputFileUpdateContract(
      "PRE_UNFOLDING_MIXED_CONE", "", true, false, "r.root",
      "PRE_UNFOLDING_MIXED_CONE", false, "r.root", true, 0, 1);
  }, "in-place multi-family update");
  ExpectThrows([&]{
    ValidateOutputFileUpdateContract(
      "POST_UNFOLDING_K_SCALED", "", true, false, "r.root",
      "PRE_UNFOLDING_MIXED_CONE", false, "r.root");
  }, "mixed POST then PRE update");
  ExpectThrows([&]{
    ResolveVerifiedFamilyPreSubtractionFlag("PRE_UNFOLDING_MIXED_CONE", "POST_UNFOLDING_K_SCALED", true, 1);
  }, "disagreeing file vs family tags");
  assert(ResolveVerifiedFamilyPreSubtractionFlag("PRE_UNFOLDING_MIXED_CONE", "PRE_UNFOLDING_MIXED_CONE", true, 1) == true);
  assert(ResolveVerifiedFamilyPreSubtractionFlag("POST_UNFOLDING_K_SCALED", "", false, 0) == false);

  std::cout << "PASS: all C++ first- and second-review pre-subtraction, provenance, and multi-family contracts\n";
  return 0;
}
"""


class PR7ReviewContractTests(unittest.TestCase):
    def test_cpp_presubtraction_and_outlier_contracts(self):
        with tempfile.TemporaryDirectory(prefix="eec-pr7-cpp-") as td:
            td_path = Path(td)
            src = td_path / "harness.cxx"
            exe = td_path / "harness"
            src.write_text(CPP_HARNESS)
            cmd = [
                "g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
                f"-I{REPO / 'plotting'}", str(src), "-o", str(exe),
            ]
            comp = subprocess.run(cmd, text=True, capture_output=True)
            self.assertEqual(comp.returncode, 0, msg=comp.stderr)
            run = subprocess.run([str(exe)], text=True, capture_output=True)
            self.assertEqual(run.returncode, 0, msg=run.stderr + run.stdout)
            self.assertIn("PASS:", run.stdout)

    def test_python_compatibility_rejects_response_subevent_mismatch(self):
        base = {k: [1.0] for k in CONTRACT_KEYS}
        base["SubeventCut"] = [2.0]
        pure = dict(base, UnfoldingResponseSubeventCut=[0.0])
        inc = dict(base, UnfoldingResponseSubeventCut=[2.0])
        with self.assertRaisesRegex(ValueError, "UnfoldingResponseSubeventCut"):
            assert_compatible(pure, inc)
        with self.assertRaisesRegex(ValueError, "UnfoldingResponseSubeventCut"):
            assert_compatible(pure, base)
        self.assertIsNone(assert_compatible(pure, copy.deepcopy(pure)))

        import json
        folder = Path(__file__).parent / "fixtures/pilot_cards"
        manifest = json.loads((folder / "manifest.json").read_text())
        card = read_card(folder / manifest["tasks"][0]["card"])
        card_pure = copy.deepcopy(card)
        card_pure["UnfoldingResponseSubeventCut"] = [0.0]
        with self.assertRaisesRegex(ValueError, "UnfoldingResponseSubeventCut"):
            validate_product_metadata(card_pure, card, manifest["tasks"][0]["power"])

    def test_cache_provenance_and_per_file_centrality_validation(self):
        class FakeVec:
            def __init__(self, v):
                self._v = v
            def member(self, _):
                return self._v

        fake_oo_inc = {"JCard/SubeventCut": FakeVec([2.0])}
        with self.assertRaisesRegex(ValueError, "allow-collinear-anchored-surrogate"):
            fixed_cache.check_mc_signal_response_provenance(fake_oo_inc, "OO_old.root", is_oo=True, allow_surrogate=False)
        self.assertEqual(
            fixed_cache.check_mc_signal_response_provenance(fake_oo_inc, "OO_old.root", is_oo=True, allow_surrogate=True),
            "COLLINEAR_ANCHORED_SURROGATE_FROM_INCLUSIVE_SUBEVENT2_MC",
        )
        fake_oo_pure = {"JCard/SubeventCut": FakeVec([2.0]), "JCard/UnfoldingResponseSubeventCut": FakeVec([0.0])}
        self.assertEqual(
            fixed_cache.check_mc_signal_response_provenance(fake_oo_pure, "OO_sube0.root", is_oo=True, allow_surrogate=False),
            "NATIVE_SUBEVENT0_MC",
        )
        # Inclusive reference validator MUST reject pure-signal OO file so Step 3 / legacy POST stay immutable:
        with self.assertRaisesRegex(ValueError, "inclusive subevent selector=2"):
            fixed_cache.check_mc_inclusive_reference_provenance(fake_oo_pure, "OO_sube0.root", is_oo=True)

        # Centrality validator distinguishes 3-bin vs 5-bin OO and rejects unknown layouts:
        self.assertEqual(
            fixed_cache.resolve_mc_centrality_tag({"JCard/CentralityBinEdges": FakeVec([0, 30, 50, 90])}, "OO", "C1", "C0", "oo3"),
            "C0",
        )
        self.assertEqual(
            fixed_cache.resolve_mc_centrality_tag({"JCard/CentralityBinEdges": FakeVec([-1, 0, 30, 50, 90, 100])}, "OO", "C1", "C0", "oo5"),
            "C1",
        )
        with self.assertRaisesRegex(ValueError, "CentralityBinEdges"):
            fixed_cache.resolve_mc_centrality_tag({"JCard/CentralityBinEdges": FakeVec([0, 10, 50, 90])}, "OO", "C1", "C0", "oobad")

    def test_dual_role_distinct_inclusive_and_signal_matrices_run_and_respond(self):
        """Second-review Item 1 acceptance check: deliberately distinct inclusive and signal matrices
        must both pass flat-vs-block parity (<=1e-12), preserve distinct Step-3 vs Step-4 operators,
        and produce a measurable response in Step 4 - Step 3.
        """
        dr_w = np.geomspace(0.002, 0.06, fixed_cache.N_DR)
        dr_centers = np.cumsum(dr_w)
        T2_sig = np.zeros((fixed_cache.N_JET, fixed_cache.N_DR), dtype=float)
        Ad_sig = np.zeros((fixed_cache.N_JET, fixed_cache.N_JET, fixed_cache.N_DR), dtype=float)

        for jt in range(2, fixed_cache.N_JET):
            pt_scale = (fixed_cache.JET_EDGES[jt] / 50.0) ** (-2.5)
            # Softer truth bins peak at slightly wider angles than harder truth bins
            shape_sig = np.exp(-0.5 * ((np.log(dr_centers / (0.08 * (50.0 / fixed_cache.JET_EDGES[jt]) ** 0.3))) / 0.65) ** 2)
            T2_sig[jt, :] = 1000.0 * pt_scale * shape_sig
            for jr in range(2, fixed_cache.N_JET):
                mig = np.exp(-0.5 * ((jr - jt) / 0.85) ** 2)
                Ad_sig[jr, jt, :] = 0.28 * mig * T2_sig[jt, :]
            T2_sig[jt, :] = np.maximum(T2_sig[jt, :], Ad_sig[:, jt, :].sum(axis=0) * 1.05)

        # Deliberately distinct inclusive matrix with +25% wide-angle UE uplift in truth & upward reco migration
        wide_boost = 1.0 + 0.35 * (dr_centers / np.max(dr_centers)) ** 1.5
        T2_inc = T2_sig * wide_boost[None, :]
        Ad_inc = Ad_sig * wide_boost[None, None, :]
        for jt in range(2, fixed_cache.N_JET - 1):
            Ad_inc[jt + 1, jt, :] += 0.18 * T2_inc[jt, :]
            T2_inc[jt, :] = np.maximum(T2_inc[jt, :], Ad_inc[:, jt, :].sum(axis=0) * 1.05)

        obs_pre = Ad_sig.sum(axis=1)
        res = fixed_cache.evaluate_dual_role_response_isolation(Ad_inc, T2_inc, Ad_sig, T2_sig, obs_pre, dr_w, n_iter=5)
        self.assertLessEqual(res["inc_diag_vs_flat_rel_diff"], 1e-12)
        self.assertLessEqual(res["sig_diag_vs_flat_rel_diff"], 1e-12)
        diff_j4 = float(np.max(np.abs(res["q_sig_by_jb"][4][fixed_cache.WIN] - res["q_inc_by_jb"][4][fixed_cache.WIN])))
        self.assertGreater(diff_j4, 1e-2, msg="Step 4 vs Step 3 must respond to distinct signal vs inclusive matrices")

    def test_coupled_mc_refold_variance_is_identically_zero_for_1bin_efficiency(self):
        """Second-review Item 4a check: for a 1-bin invertible efficiency problem u = y/eps,
        the coupled refold eps^(r) * u^(r) == y for every MC draw eps^(r), so V_MC^refold == 0.
        """
        Ad = np.zeros((fixed_cache.N_JET, fixed_cache.N_JET, fixed_cache.N_DR), dtype=float)
        Adv = np.zeros_like(Ad)
        T2 = np.zeros((fixed_cache.N_JET, fixed_cache.N_DR), dtype=float)
        T2v = np.zeros_like(T2)
        obs2 = np.zeros((fixed_cache.N_JET, fixed_cache.N_DR), dtype=float)
        dr_w = np.ones(fixed_cache.N_DR, dtype=float)

        # Populate a single active diagonal bin (jr=4, jt=4, b=10) with efficiency eps = 800 / 1000 = 0.8
        Ad[4, 4, 10] = 800.0
        Adv[4, 4, 10] = 800.0
        T2[4, 10] = 1000.0
        T2v[4, 10] = 1000.0  # Miss = 200, Miss_var = 200
        obs2[4, 10] = 500.0

        _, cov_mc_folded = fixed_cache.run_mc_replicas_and_coupled_refold_cov(
            Ad, Adv, T2, T2v, obs2, dr_w, n_rep=80, n_iter=5, seed=42, jbins=[4]
        )
        idx = 4 * fixed_cache.N_DR + 10
        self.assertLessEqual(abs(float(cov_mc_folded[idx, idx])), 1e-20)

    def test_shared_donor_mixing_sampler_is_independent_and_positively_correlated(self):
        """Second-review Item 2 check: B_hat_mix is independently estimated via shared signal + reused donor pool."""
        dr_w = np.ones(fixed_cache.N_DR, dtype=float) * 0.01
        jet_blk = np.full((fixed_cache.N_DR, fixed_cache.N_DR), 0.25) + np.eye(fixed_cache.N_DR) * 0.25
        cov_raw = np.kron(np.eye(fixed_cache.N_JET), jet_blk)
        dch = {
            "jm1_d": np.full((fixed_cache.N_JET, fixed_cache.N_DR), 200.0),
            "jm2_d": np.full((fixed_cache.N_JET, fixed_cache.N_DR), 200.0),
            "m11_d": np.full((fixed_cache.N_JET, fixed_cache.N_DR), 30.0),
            "m22_d": np.full((fixed_cache.N_JET, fixed_cache.N_DR), 30.0),
            "m12_d": np.full((fixed_cache.N_JET, fixed_cache.N_DR), 45.0),
            "jm1_v_d": np.full((fixed_cache.N_JET, fixed_cache.N_DR), 4.0),
            "jm2_v_d": np.full((fixed_cache.N_JET, fixed_cache.N_DR), 4.0),
            "m11_v_d": np.full((fixed_cache.N_JET, fixed_cache.N_DR), 0.5),
            "m22_v_d": np.full((fixed_cache.N_JET, fixed_cache.N_DR), 0.5),
            "m12_v_d": np.full((fixed_cache.N_JET, fixed_cache.N_DR), 0.8),
            "raw2_counts": np.full((fixed_cache.N_JET, fixed_cache.N_DR), 10.0),
            "cov_raw": cov_raw,
        }
        S_fold = np.full((fixed_cache.N_JET, fixed_cache.N_DR), 8.0)
        S_fold[:2] = 0.0
        samp = proof_mod.prepare_shared_donor_channel_sampler(dch, dr_w, n_sig_macro=120, n_pool_macro=60)
        rng = np.random.default_rng(12345)
        raw_sums, bhat_sums, net_means = [], [], []
        for _ in range(400):
            r_t, b_t = proof_mod.draw_shared_donor_pseudoexperiment(rng, S_fold, samp)
            self.assertGreater(float(np.max(np.abs((r_t[4] - S_fold[4]) - b_t[4]))), 1e-5)
            raw_sums.append(float(np.sum(r_t[4])))
            bhat_sums.append(float(np.sum(b_t[4])))
            net_means.append(float(np.mean(r_t[4] - b_t[4])))
        # Shared signal events induce positive covariance between Raw and B_hat_mix, and E[Raw - B_hat] == S_fold
        self.assertGreater(float(np.cov(raw_sums, bhat_sums)[0, 1]), 0.0)
        self.assertAlmostEqual(float(np.mean(net_means)), 8.0, delta=0.15)

    def test_lowpt_and_preliminary_card_contracts(self):
        oo_d = read_card(REPO / "cardEECOO_lowpt.input")
        oo_m = read_card(REPO / "cardEECOOMC_lowpt_signalResponse.input")
        oo_inc = read_card(REPO / "cardEECOOMC_lowpt_inclusiveControl.input")
        pp_d = read_card(REPO / "cardEECpp5v36TeV_ZeroBiasPlusForward1_lowpt.input")
        pp_m = read_card(REPO / "cardEECpp5v36TeVMC_lowpt_signalResponse.input")

        for d_card, m_card, expected_cent, allowed_data_cents in [
            (oo_d, oo_m, [0.0, 30.0, 50.0, 90.0], ([0.0, 30.0, 50.0, 90.0], [0.0, 30.0, 50.0, 90.0, 100.0])),
            (pp_d, pp_m, [-1.0, 100.0], ([-1.0, 100.0],)),
        ]:
            for shared_key in (
                "JetType", "JetAxis", "JetRadius",
                "JetPtBinEdgesEEC", "TrackPtBinEdgesEEC", "MinTrackPtCut", "MinPairTrackPt",
                "MinJetPtUnfoldingReco", "MinJetPtUnfoldingTruth",
                "FirstUnfoldedJetPtBin", "LastUnfoldedJetPtBin", "WeightExponent",
            ):
                self.assertEqual(d_card[shared_key], m_card[shared_key], msg=shared_key)
            self.assertEqual(m_card["CentralityBinEdges"], expected_cent)
            self.assertIn(d_card["CentralityBinEdges"], allowed_data_cents)
            self.assertEqual(d_card["CentralityBinEdges"][:len(expected_cent)], expected_cent)
            self.assertEqual(d_card["FirstUnfoldedJetPtBin"], [3.0])
            self.assertEqual(d_card["LastUnfoldedJetPtBin"], [7.0])
            self.assertEqual(d_card["MinPairTrackPt"], [0.5])
            self.assertEqual(m_card["UnfoldingResponseSubeventCut"], [0.0])
            self.assertEqual(m_card["RejectEmbeddedOutlierJets"], [0.0])
            self.assertEqual(m_card["Run3JetPtWeightClampGeV"], [20.0, 240.0])
            self.assertEqual(len(m_card["Run3JetPtWeightLogPoly"]), 6)

        # Controlled OO inclusive vs signal card pair must match on EVERY key except SubeventCut / UnfoldingResponseSubeventCut
        self.assertEqual(set(oo_m.keys()), set(oo_inc.keys()))
        for k in oo_m:
            if k in ("SubeventCut", "UnfoldingResponseSubeventCut"):
                self.assertEqual(oo_m[k], [0.0])
                self.assertEqual(oo_inc[k], [2.0])
            else:
                self.assertEqual(oo_m[k], oo_inc[k], msg=f"Controlled card mismatch on {k}")

        oo_coarse = read_card(REPO / "cards/R4/weighted_response_20261201/OO_MC_split_wgen_dualResponse.input")
        pp_coarse = read_card(REPO / "cards/R4/weighted_response_20261201/ppRef_MC_inclusive_wgen_dualResponse.input")
        self.assertEqual(oo_coarse["Run3JetPtWeightClampGeV"], [40.0, 200.0])
        self.assertEqual(pp_coarse["Run3JetPtWeightClampGeV"], [40.0, 300.0])

        prelim = REPO / "cards/R4/preliminary"
        for fname in (
            "OO_Data_R04_preliminary.input", "OO_Data_R04_production.input", "OO_MC_R04_response_nominal.input",
            "pp_Data_R04_preliminary.input", "pp_Data_R04_production.input", "pp_MC_R04_response_nominal.input",
        ):
            c = read_card(prelim / fname)
            self.assertEqual(c["MinPairTrackPt"], [2.0], msg=fname)
            self.assertEqual(c["FirstUnfoldedJetPtBin"], [4.0], msg=fname)
            self.assertEqual(c["LastUnfoldedJetPtBin"], [6.0], msg=fname)

    def test_tracked_scripts_exist_and_have_no_value_tuned_pp_selection(self):
        scripts = [
            REPO / "plotting/buildMethodologyFixedUnfoldingCache.py",
            REPO / "plotting/makeMethodologyFixedVerificationSuite.py",
            REPO / "plotting/makeJussiRepoComparisonPlot.py",
            REPO / "plotting/makeMethodSuperiorityProof.py",
            REPO / "plotting/makeLiteratureTheoryComparisonPlot.py",
            REPO / "plotting/evaluateControlledSubevent0Check.py",
            REPO / "condor/prepareControlledLowPtSubeventCheck.py",
            REPO / "validation/run3Workflow/runRootMacro.sh",
            REPO / "processRun3Channel.sh",
        ]
        for s in scripts:
            self.assertTrue(s.is_file(), msg=f"Missing tracked file: {s}")
            if s.suffix == ".py":
                txt = s.read_text()
                self.assertNotIn("1.020", txt, msg=f"Value-dependent selection token found in {s}")
                res = subprocess.run([sys.executable, str(s), "--help"], text=True, capture_output=True)
                self.assertEqual(res.returncode, 0, msg=res.stderr)

        # Verify eecAnalysis.cxx persists *_pythiaPrior.root with JetPtWeight=0 when WritePythiaPriorCompanion 1 is set
        eec_main = (REPO / "eecAnalysis.cxx").read_text()
        self.assertIn("GetCompanionHistograms()", eec_main)
        self.assertIn('"_pythiaPrior.root"', eec_main)
        self.assertIn('vZero.Write("JetPtWeight"', eec_main)

    def test_process_run3_channel_driver_pre_post_and_tail_truncation_modes(self):
        with tempfile.TemporaryDirectory(prefix="eec-driver-") as td:
            td_path = Path(td)
            bin_dir = td_path / "bin"
            bin_dir.mkdir()
            mock_root = bin_dir / "root"
            mock_root.write_text(textwrap.dedent("""\
                #!/usr/bin/env python3
                from pathlib import Path
                import re, sys
                driver = Path(sys.argv[-1]).read_text()
                for m in re.findall(r'"(/[^"]+\\.root)"', driver):
                    p = Path(m)
                    if not p.exists():
                        p.parent.mkdir(parents=True, exist_ok=True)
                        p.write_bytes(b"MOCK_ROOT_ARTIFACT")
                sys.exit(0)
            """))
            mock_root.chmod(0o755)
            so_path = REPO / "plotting/DrawingClasses.so"
            created_so = False
            if not so_path.exists():
                so_path.write_bytes(b"STUB_SO")
                created_so = True
            try:
                env = dict(os.environ, PATH=f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
                raw = td_path / "raw.root"; raw.write_bytes(b"RAW")
                resp = td_path / "resp.root"; resp.write_bytes(b"RESP")
                fac = td_path / "factors.txt"; fac.write_text("0 30 40 80 0.85\n")

                # 1) PRE mode default forwards -p 1 and -n 0
                out_pre = td_path / "out_pre"
                r_pre = subprocess.run(
                    ["bash", str(REPO / "processRun3Channel.sh"), str(raw), str(out_pre), str(resp), "5", "0", "NONE", "1", "0.008", "0.39"],
                    env=env, text=True, capture_output=True,
                )
                self.assertEqual(r_pre.returncode, 0, msg=r_pre.stderr + r_pre.stdout)
                meta_pre = (out_pre / "unfold.log.meta").read_text()
                self.assertIn("pre_subtract_mode=1", meta_pre)
                self.assertIn("allow_tail_truncation=0", meta_pre)

                # 2) PRE mode with explicit ALLOW_TAIL_TRUNCATION=1 forwards -n 1
                out_tail = td_path / "out_tail"
                r_tail = subprocess.run(
                    [
                        "bash", str(REPO / "processRun3Channel.sh"),
                        str(raw), str(out_tail), str(resp), "5", "0", "NONE", "1", "0.008", "0.39",
                        "0", "1", "0.5", "1",
                    ],
                    env=env, text=True, capture_output=True,
                )
                self.assertEqual(r_tail.returncode, 0, msg=r_tail.stderr + r_tail.stdout)
                meta_tail = (out_tail / "unfold.log.meta").read_text()
                self.assertIn("allow_tail_truncation=1", meta_tail)

                # 3) POST mode with NONE factors MUST fail with exit 64
                r_bad = subprocess.run(
                    ["bash", str(REPO / "processRun3Channel.sh"), str(raw), str(td_path / "out_bad"), str(resp), "5", "0", "NONE", "1", "0.008", "0.39", "0", "0"],
                    env=env, text=True, capture_output=True,
                )
                self.assertEqual(r_bad.returncode, 64)

                # 4) POST mode with readable factors succeeds and passes -p 0
                out_post = td_path / "out_post"
                r_post = subprocess.run(
                    ["bash", str(REPO / "processRun3Channel.sh"), str(raw), str(out_post), str(resp), "5", "0", str(fac), "1", "0.008", "0.39"],
                    env=env, text=True, capture_output=True,
                )
                self.assertEqual(r_post.returncode, 0, msg=r_post.stderr + r_post.stdout)
                self.assertIn("pre_subtract_mode=0", (out_post / "unfold.log.meta").read_text())
            finally:
                if created_so:
                    so_path.unlink(missing_ok=True)

    def test_run_hadd_rejects_corrupt_shard_without_writing_target(self):
        """Verify run_hadd omits -k so any corrupt shard fails before writing target, while valid shards merge."""
        import importlib.util

        spec = importlib.util.spec_from_file_location(
            "prepareControlledLowPtSubeventCheck",
            REPO / "condor/prepareControlledLowPtSubeventCheck.py",
        )
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        with tempfile.TemporaryDirectory(prefix="eec-hadd-test-") as td:
            td_path = Path(td)
            bin_dir = td_path / "bin"
            bin_dir.mkdir()
            mock_hadd = bin_dir / "hadd"
            mock_hadd.write_text(textwrap.dedent("""\
                #!/usr/bin/env python3
                from pathlib import Path
                import sys
                args = sys.argv[1:]
                skip_corrupt = "-k" in args
                positional = [a for a in args if not a.startswith("-")]
                dst = Path(positional[0])
                srcs = [Path(p) for p in positional[1:]]
                good = []
                for s in srcs:
                    data = s.read_bytes()
                    if not data.startswith(b"root"):
                        if skip_corrupt:
                            continue
                        sys.stderr.write(f"Corrupt ROOT shard: {s}\\n")
                        sys.exit(1)
                    good.append(data)
                dst.write_bytes(b"root_merged:" + b"+".join(good))
                sys.exit(0)
            """))
            mock_hadd.chmod(0o755)

            valid1 = td_path / "shard0.root"
            valid2 = td_path / "shard1.root"
            corrupt = td_path / "shard_bad.root"
            valid1.write_bytes(b"root_v1")
            valid2.write_bytes(b"root_v2")
            corrupt.write_bytes(b"CORRUPT_TRUNCATED")

            old_path = os.environ.get("PATH", "")
            os.environ["PATH"] = f"{bin_dir}{os.pathsep}{old_path}"
            try:
                bad_target = td_path / "merged" / "partial_should_not_exist.root"
                with self.assertRaises(subprocess.CalledProcessError):
                    mod.run_hadd(bad_target, [valid1, corrupt])
                self.assertFalse(bad_target.exists(), msg="Target must not be written when a shard is corrupt")

                good_target = td_path / "merged" / "valid_merged.root"
                mod.run_hadd(good_target, [valid1, valid2])
                self.assertTrue(good_target.is_file())
                self.assertEqual(good_target.read_bytes(), b"root_merged:root_v1+root_v2")
            finally:
                os.environ["PATH"] = old_path


if __name__ == "__main__":
    unittest.main()

