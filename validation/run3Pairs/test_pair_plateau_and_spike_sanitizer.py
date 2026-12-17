#!/usr/bin/env python3
"""Regression and C++/Python parity tests for Run-3 32-bin pair-efficiency
control-alpha de-biasing, weighted-vs-unweighted pThat-spike rejection,
AN-2023/081 Sec. 7.5.1 Delta-r >= 0.10 control-plateau unity, in-jet _genPairs
fragmentation weighting, and post-projection eta1p6 outlier transition algebra.
"""
from __future__ import annotations

import ctypes
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[2]
PAIRS_DIR = REPO / "validation" / "run3Pairs"
PLOTTING_DIR = REPO / "plotting"
for p in (str(PAIRS_DIR), str(PLOTTING_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

import pair_counts as pc
import sanitizeLowPtWeightedPairTables as san
import buildFinalSignOffSystematicsCache as bsc
import repairProjectedEta1p6PairOutliers as rep


OO_V7_ROOT = REPO / "trackCorrectionTables/OO2025/pair/lowpt_weighted_20261202/trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root"
PP_V7_ROOT = REPO / "trackCorrectionTables/pp2024/pair/lowpt_weighted_20261202/trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root"


class PairPlateauAndSpikeSanitizerTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._tmp_dir = tempfile.TemporaryDirectory(prefix="test_cpp_pair_sanitizer_")
        tmp = Path(cls._tmp_dir.name)
        wrapper_cpp = tmp / "sanitizer_c_api.cxx"
        so_path = tmp / "libsanitizer_c_api.so"
        wrapper_cpp.write_text(
            '#include "Run3PairTableSanitizer.h"\n'
            'extern "C" int sanitize_pair_bins_32_c(\n'
            '    const double* dr_lo,\n'
            '    const double* dr_hi,\n'
            '    const double* gen_pairs,\n'
            '    const double* reco_pairs,\n'
            '    double* ratio_inout,\n'
            '    int* valid_inout) {\n'
            '  return EECRun3Pair::SanitizePairBins32(dr_lo, dr_hi, gen_pairs, reco_pairs, ratio_inout, valid_inout) ? 1 : 0;\n'
            '}\n'
        )
        cxx = shutil.which("g++") or shutil.which("c++")
        if cxx is None:
            raise unittest.SkipTest("No C++ compiler found")
        subprocess.run(
            [
                cxx,
                "-std=c++17",
                "-O2",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-shared",
                "-fPIC",
                f"-I{REPO / 'src'}",
                str(wrapper_cpp),
                "-o",
                str(so_path),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        cls._lib = ctypes.CDLL(str(so_path))
        cls._fn = cls._lib.sanitize_pair_bins_32_c
        d_ptr = ctypes.POINTER(ctypes.c_double)
        i_ptr = ctypes.POINTER(ctypes.c_int)
        cls._fn.argtypes = [d_ptr, d_ptr, d_ptr, d_ptr, d_ptr, i_ptr]
        cls._fn.restype = ctypes.c_int

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp_dir.cleanup()

    def _call_cpp(
        self,
        ratio: np.ndarray,
        valid: np.ndarray,
        gp: np.ndarray,
        rp: np.ndarray,
        dr_edges: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray]:
        dr_lo = np.ascontiguousarray(dr_edges[:-1], dtype=np.float64)
        dr_hi = np.ascontiguousarray(dr_edges[1:], dtype=np.float64)
        gp_c = np.ascontiguousarray(gp, dtype=np.float64)
        rp_c = np.ascontiguousarray(rp, dtype=np.float64)
        rat_c = np.ascontiguousarray(ratio, dtype=np.float64).copy()
        val_c = np.ascontiguousarray(valid, dtype=np.int32).copy()
        self._fn(
            dr_lo.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            dr_hi.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            gp_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            rp_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            rat_c.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            val_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        )
        return rat_c, val_c

    def test_cpp_python_bit_for_bit_parity_and_idempotency_all_4680_real_histograms(self) -> None:
        total_checked = 0
        for root_path in (OO_V7_ROOT, PP_V7_ROOT):
            with uproot.open(root_path) as uf:
                keys = [k.split(";")[0] for k in uf.keys()]
                dr_edges = np.asarray(uf["trackPairEfficiencyCorrection_C0T0A0"].axis().edges(), dtype=np.float64)
                hkeys = [
                    k
                    for k in keys
                    if k.startswith("trackPairEfficiencyCorrection")
                    and not k.endswith(("_valid", "_genPairs", "_recoPairs", "_controlSingleOverGen"))
                    and "CIntegrated" not in k
                ]
                for hk in hkeys:
                    r0 = np.asarray(uf[hk].values(), dtype=np.float64)
                    v0 = np.asarray(uf[hk + "_valid"].values(), dtype=np.float64)
                    gp = np.asarray(uf[hk + "_genPairs"].values(), dtype=np.float64)
                    rp = np.asarray(uf[hk + "_recoPairs"].values(), dtype=np.float64)

                    py_r1, py_v1 = san.sanitize_run3_pair_ratio_32(r0, v0, gp, rp, dr_edges)
                    cpp_r1, cpp_v1 = self._call_cpp(r0, v0, gp, rp, dr_edges)

                    np.testing.assert_array_equal(py_v1, cpp_v1, err_msg=f"valid mismatch on {hk}")
                    np.testing.assert_allclose(py_r1, cpp_r1, rtol=1e-15, atol=1e-15, equal_nan=True, err_msg=f"ratio mismatch on {hk}")

                    # Verify strict idempotency on second pass in both Python and C++
                    py_r2, py_v2 = san.sanitize_run3_pair_ratio_32(py_r1, py_v1, gp, rp, dr_edges)
                    cpp_r2, cpp_v2 = self._call_cpp(cpp_r1, cpp_v1, gp, rp, dr_edges)
                    np.testing.assert_array_equal(py_v1, py_v2, err_msg=f"Python non-idempotent valid on {hk}")
                    np.testing.assert_allclose(py_r1, py_r2, rtol=0.0, atol=0.0, equal_nan=True, err_msg=f"Python non-idempotent ratio on {hk}")
                    np.testing.assert_array_equal(cpp_v1, cpp_v2, err_msg=f"C++ non-idempotent valid on {hk}")
                    np.testing.assert_allclose(cpp_r1, cpp_r2, rtol=0.0, atol=0.0, equal_nan=True, err_msg=f"C++ non-idempotent ratio on {hk}")
                    total_checked += 1
        self.assertEqual(total_checked, 4680)

    def test_slide19_culprit_spikes_removed_and_genuine_hit_merging_preserved(self) -> None:
        with uproot.open(OO_V7_ROOT) as uf:
            dr_edges = np.asarray(uf["trackPairEfficiencyCorrection_C0T0A0"].axis().edges(), dtype=np.float64)

            def clean(name: str) -> tuple[np.ndarray, np.ndarray]:
                r, v = san.sanitize_run3_pair_ratio_32(
                    uf[name].values(),
                    uf[name + "_valid"].values(),
                    uf[name + "_genPairs"].values(),
                    uf[name + "_recoPairs"].values(),
                    dr_edges,
                )
                corr = np.where(v == 1, 1.0 / np.where(v == 1, r, 1.0), np.nan)
                return corr, v

            # 1. C0T8A7J7 had b26 = 2.2057 spike on control plateau, while b4 = 1.2248 is genuine close-pair hit merging
            c_87, v_87 = clean("trackPairEfficiencyCorrectionCloseToJet_C0T8A7J7")
            self.assertAlmostEqual(float(1.0 / uf["trackPairEfficiencyCorrectionCloseToJet_C0T8A7J7"].values()[26]), 2.2057, places=3)
            self.assertEqual(int(v_87[26]), 1)
            self.assertEqual(float(c_87[26]), 1.0)
            self.assertTrue(np.all(c_87[17:] == 1.0))
            self.assertEqual(int(v_87[4]), 1)
            self.assertAlmostEqual(float(c_87[4]), 1.2248, places=3)
            # b6 = 1.4992 was a pThat-weight spike vs unw_corr = 1.054 -> rejected to NaN so it falls back to inclusive
            self.assertEqual(int(v_87[6]), 0)

            # 2. C0T9A5J7 (b26 = 1.797) and C0T7A5J7 (b26 = 1.389) wide-angle spikes -> 1.0 on plateau
            c_95, _ = clean("trackPairEfficiencyCorrectionCloseToJet_C0T9A5J7")
            c_75, _ = clean("trackPairEfficiencyCorrectionCloseToJet_C0T7A5J7")
            self.assertEqual(float(c_95[26]), 1.0)
            self.assertEqual(float(c_75[26]), 1.0)

            # 3. C0T10A7J7 had poisoned control integral alpha = 1.4169 shifting all bins up to ~1.37
            c_107, v_107 = clean("trackPairEfficiencyCorrectionCloseToJet_C0T10A7J7")
            self.assertTrue(np.all(c_107[17:] == 1.0))
            self.assertEqual(int(v_107[5]), 1)
            self.assertTrue(1.03 < float(c_107[5]) < 1.13)
            self.assertTrue(0.97 < float(c_107[10]) < 1.05)

            # 4. C0T4A2J7 had small-angle pThat-weight spikes at b9 (1.312), b12 (0.630), b16 (1.392)
            _, v_42 = clean("trackPairEfficiencyCorrectionCloseToJet_C0T4A2J7")
            for spike_bin in (9, 12, 16):
                self.assertEqual(int(v_42[spike_bin]), 0)

    def test_pair_counts_32bin_finalize_table_sanitizes_outliers_and_serializes_json(self) -> None:
        saved_state = (pc.PT, pc.JET, pc.DR, pc.VERSION, pc.PROFILE, pc.REFERENCE)
        try:
            pc.PT = (2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 20.0, 50.0, 100.0, 500.0)
            pc.JET = (5.0, 10.0, 20.0, 30.0, 40.0, 60.0, 80.0, 100.0, 200.0, 300.0, 500.0, 5020.0)
            pc.DR = tuple(float(x) for x in san.DEFAULT_DELTA_R_EDGES_32)
            pc.PROFILE = "preapproval-v6"

            base = ("OO", "R04", 0, 7, 6, 4)
            cells = {}
            ctrl = pc.count_cell()
            # Poison control alpha upward by 1.35x while keeping raw unweighted reco/gen = 0.80
            ctrl.update(gen=1000.0, single=1080.0, raw=800.0, gen_sumw2=20.0, single_sumw2=25.0, gen_pairs=500, reco_pairs=400)
            controls = {base: ctrl}

            # Genuine b4 hit-merging cell: unw reco/gen = 64/100 = 0.64 -> unw_corr = 0.80 / 0.64 = 1.25
            # Before alpha de-biasing: single/gen = 0.64 -> raw corr = 1.08 / 0.64 = 1.6875; after de-biasing (alpha_bias=1.35) -> 1.25!
            c4 = pc.count_cell()
            c4.update(gen=100.0, single=64.0, raw=64.0, gen_sumw2=2.0, single_sumw2=1.0, gen_pairs=100, reco_pairs=64)
            cells[(*base, 4)] = c4

            # Spiked b12 transition cell: unweighted reco/gen = 80/100 = 0.80 (unw_corr = 1.0), but weighted single=40 -> corr ~ 2.0 -> rejected!
            c12 = pc.count_cell()
            c12.update(gen=100.0, single=40.0, raw=80.0, gen_sumw2=2.0, single_sumw2=0.5, gen_pairs=100, reco_pairs=80)
            cells[(*base, 12)] = c12

            # Clean control bins b19..b24 (single/gen = 0.80, poisoned by alpha=1.08 -> raw corr = 1.35) + spiked b26 (raw corr = 2.20)
            for b in range(19, 25):
                cb = pc.count_cell()
                cb.update(gen=100.0, single=80.0, raw=80.0, gen_sumw2=2.0, single_sumw2=1.5, gen_pairs=100, reco_pairs=80)
                cells[(*base, b)] = cb
            c26 = pc.count_cell()
            c26.update(gen=100.0, single=49.09, raw=80.0, gen_sumw2=2.0, single_sumw2=1.0, gen_pairs=100, reco_pairs=80)
            cells[(*base, 26)] = c26

            out = pc.finalize_table(cells, controls, min_pairs=10)
            json.dumps({str(k): v for k, v in out.items()}, allow_nan=False)

            self.assertTrue(out[(*base, 4)]["valid"])
            self.assertAlmostEqual(out[(*base, 4)]["correction"], 1.25, places=3)
            self.assertFalse(out[(*base, 12)]["valid"])
            self.assertIsNone(out[(*base, 12)]["correction"])
            self.assertTrue(out[(*base, 26)]["valid"])
            self.assertEqual(out[(*base, 26)]["correction"], 1.0)
        finally:
            pc.PT, pc.JET, pc.DR, pc.VERSION, pc.PROFILE, pc.REFERENCE = saved_state

    def test_nominal_profiles_enforce_plateau_and_injet_fragmentation_weighting(self) -> None:
        pt_edges = np.linspace(0.5, 50.5, 51)
        pt_centers = 0.5 * (pt_edges[:-1] + pt_edges[1:])
        # Steep MB track spectrum (~ pT^-5.5)
        mb_1d = pt_centers ** (-5.5)
        oo_trk4 = np.broadcast_to(mb_1d[None, None, :], (4, 10, 50)).copy()

        prof = bsc.build_pair_table_nominal_profiles(True, oo_trk4, pt_edges, power=1, sanitize=True, pair_root_override=OO_V7_ROOT)
        c_close = prof["c_close"]
        c_indep = prof["c_indep"]

        # Wide-angle plateau (b >= 17, Delta-r_geom >= 0.10) is identically unity
        np.testing.assert_allclose(c_close[:, 2:10, :, 17:], 1.0, rtol=0.0, atol=1e-12)
        np.testing.assert_allclose(c_indep[:, :, 17:], 1.0, rtol=0.0, atol=1e-12)

        # In J7 (100-200 GeV), m=4 (pT_lo >= 3 GeV), b4 (Delta-r = 0.0085), in-jet _genPairs fragmentation
        # properly weights the hard jet core (CloseToJet hit-merging turn-on > 1.15)
        self.assertGreater(float(c_close[0, 7, 4, 4]), 1.15)
        self.assertLess(float(c_close[0, 7, 4, 4]), 1.40)

    def test_post_correction_yield_share_transition_and_block_conservation(self) -> None:
        # Exact algebraic check: p_close=0.5, p_indep=0.5, c_close: 2.0 -> 1.0, c_indep: 1.0 -> 1.0
        # Y_old = 0.5*2 + 0.5*1 = 1.5, Y_clean = 0.5*1 + 0.5*1 = 1.0 => Y_clean / Y_old = 2/3.
        # Post-correction shares recorded in run3PairCorrectionUsage are f_close = 1.0/1.5 = 2/3, f_indep = 0.5/1.5 = 1/3.
        c_close_old = np.full((11, 5, 32), 2.0)
        c_close_cln = np.ones((11, 5, 32))
        c_indep_old = np.ones((5, 32))
        c_indep_cln = np.ones((5, 32))
        fc = np.full((5, 11, 32), 2.0 / 3.0)
        fi = np.full((5, 11, 32), 1.0 / 3.0)

        r_raw, r_ind = rep.compute_exclusive_slice_pair_transition(
            c_close_old, c_indep_old, c_close_cln, c_indep_cln, fc, fi
        )
        np.testing.assert_allclose(r_raw[:, 2:, :], 2.0 / 3.0, rtol=1e-14, atol=1e-14)
        np.testing.assert_allclose(r_raw[:, :2, :], 1.0, rtol=0.0, atol=0.0)
        np.testing.assert_allclose(r_ind, 1.0, rtol=1e-14, atol=1e-14)

        # Verify exact block-sum conservation across B=10 blocks, 4 centralities, and 5 cumulative thresholds
        rng = np.random.default_rng(42)
        exc_blk = rng.uniform(1.0, 5.0, size=(10, 2, 4, 5, 11, 6, 32))
        cum_blk = np.zeros_like(exc_blk)
        acc = np.zeros((10, 2, 4, 11, 6, 32))
        for m in range(4, -1, -1):
            acc = acc + exc_blk[:, :, :, m]
            cum_blk[:, :, :, m] = acc

        r_raw_all = rng.uniform(0.85, 1.05, size=(2, 4, 5, 11, 32))
        r_raw_all[:, :, :, :2, :] = 1.0
        r_ind_all = rng.uniform(0.95, 1.02, size=(2, 4, 5, 32))

        rep_blk = rep.apply_transition_to_block_array(cum_blk, r_raw_all, r_ind_all)
        for pw_i in range(2):
            for c in range(4):
                orig_raw_cum = np.sum(cum_blk[:, pw_i, c, :, :, 0, :], axis=0)
                new_raw_cum, _, _ = rep.apply_transition_to_cumulative_5(
                    orig_raw_cum, orig_raw_cum * 0.1, r_raw_all[pw_i, c]
                )
                np.testing.assert_allclose(
                    np.sum(rep_blk[:, pw_i, c, :, :, 0, :], axis=0),
                    new_raw_cum,
                    rtol=1e-13,
                    atol=1e-13,
                )


if __name__ == "__main__":
    unittest.main()
