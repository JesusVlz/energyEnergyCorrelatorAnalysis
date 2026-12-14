"""Regression tests for Run-3 PRE-mode sign-off systematics cache and presentation suite fixes:
  1. pp mixed-cone background systematic (+15%) is applied once (not double-counted 15% (+) 15% = 21.2%).
  2. Tracked jetQA_20to500_summary.json and literatureTheoryPredictions.json resolve without hardcoded .gemini/PR7_WS paths.
  3. Consistent nominal withPileupFilter OO selection is enforced across inclusive OO 0-100% (noCentSel) and centrality-binned OO (C0-30, C30-50, C50-90) in both the cache builder and all nominal presentation scripts.
  4. cms_internal_style configures TGaxis::SetExponentOffset(-0.068, 0.005, 'y') so x10^3 clears the CMS Internal header, and unifies REPO == SCRATCH.parent.parent across presentation scripts.
"""
from __future__ import annotations

import ast
import json
from pathlib import Path
import sys
import unittest

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "plotting"))
sys.path.insert(0, str(REPO / "plotting" / "presentation"))

import buildFinalSignOffSystematicsCache as bsc  # noqa: E402
import cms_internal_style as cis  # noqa: E402


class TestSignOffAndPresentationFixes(unittest.TestCase):
    def test_pp_mixed_cone_background_not_double_counted(self) -> None:
        raw2_d = np.full((11, 32), 10.0, dtype=float)
        bmix2_d = np.full((11, 32), 2.0, dtype=float)
        ch_d = {"raw2_d": raw2_d, "bmix2_d": bmix2_d}

        s_bkg_mc, s_bkg_donor = bsc.build_mixed_cone_varied_counts(
            is_oo=False,
            ch_d_nom=ch_d,
            ch_d_nopu=None,
            mc_shape_rel=None,
        )
        s_nom = np.zeros((11, 32), dtype=float)
        s_nom[2:11] = (raw2_d[2:11] - bmix2_d[2:11]) * bsc.DR_W[None, :]

        # Donor variation must be identically nominal for pp so quadrature equals exact +15% on B_mix
        np.testing.assert_allclose(s_bkg_donor, s_nom, rtol=0.0, atol=1e-15)
        expected_db = 0.15 * bmix2_d[2:11] * bsc.DR_W[None, :]
        np.testing.assert_allclose(s_nom[2:11] - s_bkg_mc[2:11], expected_db, rtol=1e-12, atol=1e-15)

        dq_mc = s_bkg_mc - s_nom
        dq_donor = s_bkg_donor - s_nom
        np.testing.assert_allclose(np.hypot(dq_mc, dq_donor), np.abs(dq_mc), rtol=1e-12, atol=1e-15)

    def test_oo_mixed_cone_background_preserves_mc_and_donor_components(self) -> None:
        raw2_d = np.full((11, 32), 20.0, dtype=float)
        bmix2_d = np.full((11, 32), 4.0, dtype=float)
        ch_nom = {"raw2_d": raw2_d, "bmix2_d": bmix2_d}
        ch_npu = {"raw2_d": raw2_d * 1.10, "bmix2_d": bmix2_d * 1.12}
        mc_shape = np.full((11, 32), 0.06, dtype=float)

        s_bkg_mc, s_bkg_donor = bsc.build_mixed_cone_varied_counts(
            is_oo=True,
            ch_d_nom=ch_nom,
            ch_d_nopu=ch_npu,
            mc_shape_rel=mc_shape,
        )
        s_nom = np.zeros((11, 32), dtype=float)
        s_nom[2:11] = (raw2_d[2:11] - bmix2_d[2:11]) * bsc.DR_W[None, :]
        self.assertGreater(float(np.max(np.abs(s_bkg_mc[2:11] - s_nom[2:11]))), 0.0)
        self.assertGreater(float(np.max(np.abs(s_bkg_donor[2:11] - s_nom[2:11]))), 0.0)

    def test_no_private_gemini_paths_and_tracked_json_resolvers_work(self) -> None:
        src_txt = (REPO / "plotting" / "buildFinalSignOffSystematicsCache.py").read_text()
        self.assertNotIn(".gemini/antigravity/brain", src_txt)

        fits = bsc.load_saved_l2relative_closure_points()
        self.assertIn("OO_C0_30", fits)
        self.assertIn("OO_integrated_0_100", fits)
        self.assertIn("pp_inclusive", fits)

        theory_p = bsc.resolve_literature_theory_path()
        self.assertTrue(theory_p.is_file())
        theory = json.loads(theory_p.read_text())
        self.assertIn("Hybrid_Model_OO_5p36TeV_R04_40_80GeV", theory)

    def test_consistent_with_pileup_filter_nominal_oo_across_cache_and_presentation(self) -> None:
        ch_keys = [spec[1] for spec in bsc.CHANNEL_SPECS]
        self.assertEqual(ch_keys, ["ppRef", "noCentSel", "C0-30", "C30-50", "C50-90"])

        pres_dir = REPO / "plotting" / "presentation"
        nominal_oo_scripts = [
            "render_ind_stages_1_2.py",
            "render_ind_stages_3_4.py",
            "render_ind_stages_5_6.py",
            "render_updated_overview_pdfs.py",
            "run_pwg_minor_checks_and_backup_plots.py",
        ]
        forbidden_tokens = (
            "noCentSelNoPU",
            "noCentSel_noPileupFilter",
            "OO_0to100_noPU_over_pp",
            "OO_DATA_lowpt05_eta1p6_noPileupFilter_",
            "OODATA_noPileupFilter_",
            "no pileup filter",
            "no PU filter",
        )
        for sname in nominal_oo_scripts:
            txt = (pres_dir / sname).read_text()
            for tok in forbidden_tokens:
                self.assertNotIn(tok, txt, msg=f"{sname} must use consistent nominal withPileupFilter OO selection (found {tok!r})")

    def test_presentation_style_exponent_offset_and_repo_alignment(self) -> None:
        # Leftward y-axis exponent shift prevents x10^3 from overlapping 'CMS Internal' at x0 = 0.15
        self.assertLessEqual(cis.Y_AXIS_EXPONENT_OFFSET[0], -0.05)

        pres_dir = REPO / "plotting" / "presentation"
        for py_file in sorted(pres_dir.glob("*.py")):
            src = py_file.read_text()
            ast.parse(src, filename=str(py_file))
            if py_file.name != "cms_internal_style.py":
                self.assertIn("cis.resolve_repo_root()", src, msg=f"{py_file.name} must use cis.resolve_repo_root()")
                self.assertNotIn('Path(__file__).resolve().parents[2] / "projected"', src)


if __name__ == "__main__":
    unittest.main()
