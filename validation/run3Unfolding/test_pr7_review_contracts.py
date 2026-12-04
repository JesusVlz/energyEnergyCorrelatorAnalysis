"""Automated regression suite covering all PR #7 review contract, C++ preflight, card, and driver checks."""
from __future__ import annotations

import copy
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import textwrap
import unittest

from pilot_contract import read_card, validate_product_metadata
from study_root import CONTRACT_KEYS, assert_compatible

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "plotting"))
import buildMethodologyFixedUnfoldingCache as fixed_cache  # noqa: E402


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

  // 1. Finding #1: Response subevent provenance & PRE/POST contract checks
  bool pure = true;
  // Old inclusive OO MC (DataType=10, SubeventCut=2, no UnfoldingResponseSubeventCut) is NOT pure signal:
  int effOldOO = ResolveEffectiveResponseSubeventCut(false, -1, true, 2, 10, &pure);
  assert(effOldOO == 2 && !pure);
  // Explicit UnfoldingResponseSubeventCut=0 on OO MC IS pure signal:
  int effNewOO = ResolveEffectiveResponseSubeventCut(true, 0, true, 2, 10, &pure);
  assert(effNewOO == 0 && pure);
  // Explicit UnfoldingResponseSubeventCut=2 on ppRef MC is inclusive (NOT pure signal):
  int effIncPP = ResolveEffectiveResponseSubeventCut(true, 2, true, 2, 12, &pure);
  assert(effIncPP == 2 && !pure);

  // Auto (-1) and forced PRE (1) MUST reject Run-3 mixed-cone DATA paired with inclusive OO response:
  ExpectThrows([&]{
    ResolveSubtractionModeAndValidateContract(-1, true, true, false, true, true, false);
  }, "auto PRE with inclusive OO response");
  ExpectThrows([&]{
    ResolveSubtractionModeAndValidateContract(1, true, true, false, true, true, false);
  }, "forced PRE with inclusive OO response");
  // POST (0) MUST reject pairing inclusive Raw unfolding with heavy-ion pure-signal response:
  ExpectThrows([&]{
    ResolveSubtractionModeAndValidateContract(0, true, true, false, true, true, true);
  }, "POST with pure-signal OO response");
  // Verified PRE succeeds when both DATA mixed cones and pure-signal response hold:
  assert(ResolveSubtractionModeAndValidateContract(-1, true, true, false, true, true, true) == true);
  assert(ResolveSubtractionModeAndValidateContract(1, true, true, false, true, true, true) == true);
  // Legacy POST succeeds when explicitly requested (-p 0) with inclusive response:
  assert(ResolveSubtractionModeAndValidateContract(0, true, true, false, true, true, false) == false);

  // 2. Finding #2: Outlier veto retains truth jet once as miss (M=0, A=0, T=12, Miss=12)
  auto noVeto = EvaluateOutlierVetoBookkeeping(25.0, 65.0, 30.0, 5.0, 20.0, true, false, 12.0);
  assert(!noVeto.vetoedRecoJet && noVeto.measuredFill == 12.0 && noVeto.responseFill == 12.0 && noVeto.truthFill == 12.0 && noVeto.missFill == 0.0);
  auto withVeto = EvaluateOutlierVetoBookkeeping(25.0, 65.0, 30.0, 5.0, 20.0, true, true, 12.0);
  assert(withVeto.vetoedRecoJet && !withVeto.consumedMatchedGenJet);
  assert(withVeto.measuredFill == 0.0 && withVeto.responseFill == 0.0 && withVeto.truthFill == 12.0 && withVeto.missFill == 12.0);

  // 3. Finding #3: Missing JM2/M11/M12 or axis mismatch MUST fail fast (never leave Raw=10 unsubtracted)
  std::vector<double> edges = {0.01, 0.11, 0.51}; // bin 1 <= 0.4, bin 2 > 0.4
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

  // Optional M22 == nullptr works cleanly when expectedHasM22 == false:
  PreSubtractionAuditSummary auditNoM22;
  PreflightAndSubtractMixedConeBin<StubHist1D>(
    &hRaw, &hJM1, &hJM2, &hM11, nullptr, &hM12, false, 40.0, 0.4, false, "stub_no_M22",
    netOut, signedOut, bgVarOut, rawErrOut, auditNoM22);
  // bgDensity = 0.5*(3+3) + 2 - 1 = 4; bin1 width=0.1 -> net = (10 - 4)*0.1 = 0.6
  assert(std::abs(netOut[0] - 0.6) < 1e-12);
  assert(bgVarOut[0] > 0.0);

  // 4. Finding #5: Negative Raw - B_mix cell (Raw=10, B=12 -> -2)
  StubHist1D hJM1_big(edges, {11.0, 11.0}, {0.5, 0.5});
  StubHist1D hJM2_big(edges, {11.0, 11.0}, {0.5, 0.5});
  // bgDensity = 11 + 2 - 1 = 12 > Raw=10!
  ExpectThrows([&]{
    PreSubtractionAuditSummary a1;
    PreflightAndSubtractMixedConeBin<StubHist1D>(
      &hRaw, &hJM1_big, &hJM2_big, &hM11, &hM22, &hM12, true, 40.0, 0.4, false, "neg_strict",
      netOut, signedOut, bgVarOut, rawErrOut, a1);
  }, "negative cell strict mode");
  // Even with allowTailTruncation=true, negative cell inside physical cone (<300 GeV, binUp<=0.4) MUST throw:
  ExpectThrows([&]{
    PreSubtractionAuditSummary a2;
    PreflightAndSubtractMixedConeBin<StubHist1D>(
      &hRaw, &hJM1_big, &hJM2_big, &hM11, &hM22, &hM12, true, 40.0, 0.4, true, "neg_in_cone",
      netOut, signedOut, bgVarOut, rawErrOut, a2);
  }, "negative cell inside physical cone even with tail truncation");
  // In overflow jet bin (>=300 GeV) with allowTailTruncation=true, clips netOut=0 while retaining signedOut < 0 and counting clipped cell:
  PreSubtractionAuditSummary aTail;
  PreflightAndSubtractMixedConeBin<StubHist1D>(
    &hRaw, &hJM1_big, &hJM2_big, &hM11, &hM22, &hM12, true, 300.0, 0.4, true, "neg_tail_300",
    netOut, signedOut, bgVarOut, rawErrOut, aTail);
  assert(netOut[0] == 0.0 && signedOut[0] < 0.0 && aTail.clippedTailCells == 2);

  // 5. Finding #7: Partial/in-place update provenance guard
  ExpectThrows([&]{
    ValidateOutputFileUpdateContract("POST_UNFOLDING_K_SCALED", "", true, false, "r.root", "PRE_UNFOLDING_MIXED_CONE", false, "r.root");
  }, "mixed POST then PRE update");
  ExpectThrows([&]{
    ResolveVerifiedFamilyPreSubtractionFlag("PRE_UNFOLDING_MIXED_CONE", "POST_UNFOLDING_K_SCALED", true, 1);
  }, "disagreeing file vs family tags");
  ExpectThrows([&]{
    ResolveVerifiedFamilyPreSubtractionFlag("PRE_UNFOLDING_MIXED_CONE", "PRE_UNFOLDING_MIXED_CONE", true, 0);
  }, "unverified PRE flag");
  assert(ResolveVerifiedFamilyPreSubtractionFlag("PRE_UNFOLDING_MIXED_CONE", "PRE_UNFOLDING_MIXED_CONE", true, 1) == true);

  std::cout << "PASS: all C++ pre-subtraction, provenance, negative-cell, partial-update, and outlier contracts\n";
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

        # Also test pilot_contract.validate_product_metadata
        import json
        folder = Path(__file__).parent / "fixtures/pilot_cards"
        manifest = json.loads((folder / "manifest.json").read_text())
        card = read_card(folder / manifest["tasks"][0]["card"])
        card_pure = copy.deepcopy(card)
        card_pure["UnfoldingResponseSubeventCut"] = [0.0]
        with self.assertRaisesRegex(ValueError, "UnfoldingResponseSubeventCut"):
            validate_product_metadata(card_pure, card, manifest["tasks"][0]["power"])

    def test_cache_provenance_gate_rejects_inclusive_oo_without_explicit_flag(self):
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

    def test_lowpt_and_preliminary_card_contracts(self):
        oo_d = read_card(REPO / "cardEECOO_lowpt.input")
        oo_m = read_card(REPO / "cardEECOOMC_lowpt_signalResponse.input")
        pp_d = read_card(REPO / "cardEECpp5v36TeV_ZeroBiasPlusForward1_lowpt.input")
        pp_m = read_card(REPO / "cardEECpp5v36TeVMC_lowpt_signalResponse.input")

        for d_card, m_card, expected_cent in [
            (oo_d, oo_m, [0.0, 30.0, 50.0, 90.0]),
            (pp_d, pp_m, [-1.0, 100.0]),
        ]:
            for shared_key in (
                "JetType", "JetAxis", "JetRadius", "CentralityBinEdges",
                "JetPtBinEdgesEEC", "TrackPtBinEdgesEEC", "MinTrackPtCut", "MinPairTrackPt",
                "MinJetPtUnfoldingReco", "MinJetPtUnfoldingTruth",
                "FirstUnfoldedJetPtBin", "LastUnfoldedJetPtBin", "WeightExponent",
            ):
                self.assertEqual(d_card[shared_key], m_card[shared_key], msg=shared_key)
            self.assertEqual(d_card["CentralityBinEdges"], expected_cent)
            self.assertEqual(d_card["FirstUnfoldedJetPtBin"], [3.0])
            self.assertEqual(d_card["LastUnfoldedJetPtBin"], [7.0])
            self.assertEqual(d_card["MinPairTrackPt"], [0.5])
            self.assertEqual(m_card["UnfoldingResponseSubeventCut"], [0.0])
            self.assertEqual(m_card["RejectEmbeddedOutlierJets"], [0.0])
            self.assertEqual(m_card["Run3JetPtWeightClampGeV"], [20.0, 200.0])

        # Coarse 40-160 GeV preliminary/production cards must share MinPairTrackPt = 2 and matching CentralityBinEdges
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

    def test_process_run3_channel_driver_pre_and_post_modes(self):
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
                # Extract target output ROOT paths referenced in driver and materialize non-empty stub files
                for m in re.findall(r'"(/[^"]+\\.root)"', driver):
                    p = Path(m)
                    if not p.exists():
                        p.parent.mkdir(parents=True, exist_ok=True)
                        p.write_bytes(b"MOCK_ROOT_ARTIFACT")
                sys.exit(0)
            """))
            mock_root.chmod(0o755)
            # Ensure DrawingClasses.so exists or temporarily stub it if clean tree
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

                # 1) PRE mode with NONE factors succeeds and passes -p 1
                out_pre = td_path / "out_pre"
                r_pre = subprocess.run(
                    ["bash", str(REPO / "processRun3Channel.sh"), str(raw), str(out_pre), str(resp), "5", "0", "NONE", "1", "0.008", "0.39"],
                    env=env, text=True, capture_output=True,
                )
                self.assertEqual(r_pre.returncode, 0, msg=r_pre.stderr + r_pre.stdout)
                self.assertTrue((out_pre / "final.root").is_file())
                self.assertIn("pre_subtract_mode=1", (out_pre / "unfold.log.meta").read_text())

                # 2) POST mode with NONE factors MUST fail with exit 64
                r_bad = subprocess.run(
                    ["bash", str(REPO / "processRun3Channel.sh"), str(raw), str(td_path / "out_bad"), str(resp), "5", "0", "NONE", "1", "0.008", "0.39", "0", "0"],
                    env=env, text=True, capture_output=True,
                )
                self.assertEqual(r_bad.returncode, 64)

                # 3) POST mode with readable factors succeeds and passes -p 0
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


if __name__ == "__main__":
    unittest.main()
