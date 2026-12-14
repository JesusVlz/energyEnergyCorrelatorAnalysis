#!/usr/bin/env python3
"""Compute unfolded + background-subtracted OO centrality EECs (0-30%, 30-50%, 50-90%)
WITH pileup filter vs. WITHOUT pileup filter (|eta_jet| < 1.6, n = 1, 2; pT^ch > 0.5, 1.0, 2.0 GeV),
and render both:
  1. Individual single-plot .pdf figures in figures/presentation_individual/
  2. Multi-panel slide overview .pdf figures in figures/presentation_update/

Strictly follows all 6 guidelines:
  - Centrality evolution / centrality plots include ONLY 0-30%, 30-50%, 50-90% (NEVER 0-100%).
  - 'pp' naming everywhere (never 'ppRef').
  - CMS Internal thin non-bold style (LineWidth=1, font=42, horizontal bin bars, translucent syst boxes).
  - Strictly .pdf files only in presentation_individual/ and presentation_update/.
"""
from __future__ import annotations

from array import array
import math
import os
from pathlib import Path
import sys

import numpy as np
import ROOT

PRES_DIR = Path(__file__).resolve().parent
SCRATCH = Path(__file__).resolve().parents[2] / "projected" / "final_signoff_eta1p6"
REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
PR7_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws")

sys.path.insert(0, str(PRES_DIR))
sys.path.insert(0, str(REPO / "plotting"))
if (PR7_WS / "plotting").is_dir():
    sys.path.append(str(PR7_WS / "plotting"))

import cms_internal_style as cis  # noqa: E402

IND_DIR = REPO / "figures" / "presentation_individual"
UPD_DIR = REPO / "figures" / "presentation_update"
CACHE_DIR = REPO / "projected" / "final_signoff_eta1p6"

JET_BINS_5 = [
    ("J3",  [3],    "J30to40",   "30 < p_{T,jet} < 40 GeV"),
    ("J4",  [4],    "J40to60",   "40 < p_{T,jet} < 60 GeV"),
    ("J5",  [5],    "J60to80",   "60 < p_{T,jet} < 80 GeV"),
    ("J6",  [6],    "J80to100",  "80 < p_{T,jet} < 100 GeV"),
    ("J7",  [7],    "J100to200", "100 < p_{T,jet} < 200 GeV"),
]
JET_BINS_6 = JET_BINS_5 + [("J45", [4, 5], "J40to80", "40 < p_{T,jet} < 80 GeV")]

CENT_CLASSES = [
    (0, "C0-30",  "Cent0to30",  "OO 0-30%",  "Cent: 0-30%",  ROOT.kRed + 1,    20, 24),
    (1, "C30-50", "Cent30to50", "OO 30-50%", "Cent: 30-50%", ROOT.kOrange + 7, 21, 25),
    (2, "C50-90", "Cent50to90", "OO 50-90%", "Cent: 50-90%", ROOT.kGreen + 2,  22, 26),
]

TRK_CUTS = [
    (0, "T0p5", "p_{T}^{ch} > 0.5 GeV"),
    (1, "T1p0", "p_{T}^{ch} > 1.0 GeV"),
    (3, "T2p0", "p_{T}^{ch} > 2.0 GeV"),
]


def thin_style(obj, color: int, marker: int, msize: float = 0.80, lstyle: int = 1) -> None:
    obj.SetLineColor(color)
    obj.SetLineWidth(1)
    obj.SetLineStyle(lstyle)
    obj.SetMarkerColor(color)
    obj.SetMarkerStyle(marker)
    obj.SetMarkerSize(msize)


def compute_centrality_pileup_bundle(base_npz) -> dict[str, np.ndarray]:
    """Unfold OO centrality classes (C0-30, C30-50, C50-90) WITHOUT pileup filter using the exact
    same pure-signal 2D Bayesian unfolding + mixed-cone subtraction pipeline as With-PileupFilter,
    and compute NoPU / WithPU ratios with nested-subset statistical uncertainties.
    """
    cache_path = SCRATCH / "oo_centrality_pileup_effect_eta1p6.npz"
    if cache_path.is_file():
        return dict(np.load(cache_path))
    import uproot
    import buildFinalSignOffSystematicsCache as bsc
    import buildMethodologyFixedUnfoldingCache as pr7
    out: dict[str, np.ndarray] = {}

    for pw in (1, 2):
        f_mc = uproot.open(REPO / f"projected/MC_responses_signal/OO_lowpt_wgen_dataMatched_n{pw}.root")
        f_nopu = uproot.open(REPO / f"projected/DATA/OO_DATA_lowpt05_eta1p6_noPileupFilter_cent0to100_n{pw}_projected.root")
        f_wpu = uproot.open(REPO / f"projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n{pw}_projected.root")

        for ci, ckey, _, _, _, _, _, _ in CENT_CLASSES:
            for ti, ttag, _ in TRK_CUTS:
                if pw == 2 and ttag == "T0p5":
                    continue
                Ad, _, T2, _, _ = pr7.extract_diag_mc(f_mc, f"C{ci}T{ti}")
                T2 = np.maximum(T2, Ad.sum(axis=0))

                ch_np = pr7.load_data_channel(f_nopu, ci, ti, bsc.DR_W)
                ch_wp = pr7.load_data_channel(f_wpu, ci, ti, bsc.DR_W)

                u_np, _, dU_np = pr7.compute_unfolded_jacobian_and_cov(
                    Ad, T2, ch_np["s_reco2_counts"], ch_np["cov_pre"], bsc.DR_W, n_iter=5, jbins=[3, 4, 5, 6, 7]
                )
                u_wp, _, dU_wp = pr7.compute_unfolded_jacobian_and_cov(
                    Ad, T2, ch_wp["s_reco2_counts"], ch_wp["cov_pre"], bsc.DR_W, n_iter=5, jbins=[3, 4, 5, 6, 7]
                )

                j_list = JET_BINS_6 if pw == 1 else JET_BINS_5
                for jk, jbins, _, _ in j_list:
                    q_np = bsc.extract_jet_spec_q(u_np, jbins)
                    q_wp = base_npz[f"q__{ckey}__n{pw}__{ttag}__{jk}"]

                    # Analytical THnSparse variance for NoPU & WithPU + B=50 block inflation factor
                    def calc_thn_stat(u_mat, dU_mat, cov_pre):
                        J_sum = np.zeros((32, pr7.N_FLAT), dtype=float)
                        for jt in jbins:
                            for jr in range(2, pr7.N_JET):
                                for b_dr in range(32):
                                    J_sum[b_dr, jr * 32 + b_dr] += dU_mat[jt, jr, b_dr] / bsc.DR_W[b_dr]
                        cd = J_sum @ cov_pre @ J_sum.T
                        _, cq, _ = pr7.normalize_on_win(np.sum(u_mat[jbins], axis=0) / bsc.DR_W, 0.5 * (cd + cd.T), bsc.DR_W)
                        return np.sqrt(np.maximum(0.0, np.diag(cq)))

                    st_thn_np = calc_thn_stat(u_np, dU_np, ch_np["cov_pre"])
                    st_thn_wp = base_npz[f"stat_thn__{ckey}__n{pw}__{ttag}__{jk}"]
                    st_blk_wp = base_npz[f"stat_blk__{ckey}__n{pw}__{ttag}__{jk}"]
                    infl = st_blk_wp / np.maximum(st_thn_wp, 1e-30)
                    st_blk_np = st_thn_np * infl

                    # Nested-subset statistical uncertainty on NoPU / WithPU (WithPU is ~90.5% subset of NoPU)
                    rat_np_wp = q_np / np.maximum(q_wp, 1e-30)
                    rel_var_diff = np.abs((st_blk_wp / np.maximum(q_wp, 1e-30)) ** 2 - (st_blk_np / np.maximum(q_np, 1e-30)) ** 2)
                    # Floor at 20% of st_blk_wp/q_wp so numerical near-cancellation never understates stat error
                    st_rat = rat_np_wp * np.maximum(np.sqrt(rel_var_diff), 0.20 * st_blk_wp / np.maximum(q_wp, 1e-30))

                    tag = f"{ckey}__n{pw}__{ttag}__{jk}"
                    out[f"q_noPU__{tag}"] = q_np
                    out[f"stat_noPU__{tag}"] = st_blk_np
                    out[f"q_withPU__{tag}"] = q_wp
                    out[f"stat_withPU__{tag}"] = st_blk_wp
                    out[f"syst_withPU__{tag}"] = base_npz[f"syst_tot__{ckey}__n{pw}__{ttag}__{jk}"]
                    out[f"rat_noPU_over_withPU__{tag}"] = rat_np_wp
                    out[f"stat_rat_noPU_over_withPU__{tag}"] = st_rat

                    # OO / pp ratio without pileup filter (Note: (OO_noPU/pp) / (OO_withPU/pp) == rat_np_wp identically!)
                    q_pp = np.maximum(base_npz[f"q__ppRef__n{pw}__{ttag}__{jk}"], 1e-30)
                    st_pp = base_npz[f"stat_blk__ppRef__n{pw}__{ttag}__{jk}"]
                    r_oopp_np = q_np / q_pp
                    st_oopp_np = r_oopp_np * np.hypot(st_blk_np / np.maximum(q_np, 1e-30), st_pp / q_pp)
                    out[f"r_oopp_noPU__{tag}"] = r_oopp_np
                    out[f"stat_oopp_noPU__{tag}"] = st_oopp_np
                    out[f"r_oopp_withPU__{tag}"] = base_npz[f"r__OO_{ckey}_over_ppRef__n{pw}__{ttag}__{jk}"]
                    out[f"stat_oopp_withPU__{tag}"] = base_npz[f"r_stat_blk__OO_{ckey}_over_ppRef__n{pw}__{ttag}__{jk}"]
                    out[f"syst_oopp_withPU__{tag}"] = base_npz[f"r_syst_tot__OO_{ckey}_over_ppRef__n{pw}__{ttag}__{jk}"]

        # Also propagate R_CP (0-30% / 50-90% and 30-50% / 50-90%) without pileup filter!
        for ti, ttag, _ in TRK_CUTS:
            if pw == 2 and ttag == "T0p5":
                continue
            j_list = JET_BINS_6 if pw == 1 else JET_BINS_5
            for jk, _, _, _ in j_list:
                t_den = f"C50-90__n{pw}__{ttag}__{jk}"
                q_den_np = np.maximum(out[f"q_noPU__{t_den}"], 1e-30)
                st_den_np = out[f"stat_noPU__{t_den}"]
                r_den = out[f"rat_noPU_over_withPU__{t_den}"]
                sr_den = out[f"stat_rat_noPU_over_withPU__{t_den}"]
                for c_num, rcp_base_k in [("C0-30", "RCP_C0-30_over_C50-90"), ("C30-50", "RCP_C30-50_over_C50-90")]:
                    t_num = f"{c_num}__n{pw}__{ttag}__{jk}"
                    q_num_np = out[f"q_noPU__{t_num}"]
                    st_num_np = out[f"stat_noPU__{t_num}"]
                    r_num = out[f"rat_noPU_over_withPU__{t_num}"]
                    sr_num = out[f"stat_rat_noPU_over_withPU__{t_num}"]

                    rcp_np = q_num_np / q_den_np
                    st_rcp_np = rcp_np * np.hypot(st_num_np / np.maximum(q_num_np, 1e-30), st_den_np / q_den_np)
                    rcp_wp = base_npz[f"r__{rcp_base_k}__n{pw}__{ttag}__{jk}"]
                    st_rcp_wp = base_npz[f"r_stat_blk__{rcp_base_k}__n{pw}__{ttag}__{jk}"]
                    sy_rcp_wp = base_npz[f"r_syst_tot__{rcp_base_k}__n{pw}__{ttag}__{jk}"]

                    rat_rcp = rcp_np / np.maximum(rcp_wp, 1e-30)
                    st_rat_rcp = rat_rcp * np.hypot(sr_num / np.maximum(r_num, 1e-30), sr_den / np.maximum(r_den, 1e-30))

                    rtag = f"{rcp_base_k}__n{pw}__{ttag}__{jk}"
                    out[f"r_noPU__{rtag}"] = rcp_np
                    out[f"stat_noPU__{rtag}"] = st_rcp_np
                    out[f"r_withPU__{rtag}"] = rcp_wp
                    out[f"stat_withPU__{rtag}"] = st_rcp_wp
                    out[f"syst_withPU__{rtag}"] = sy_rcp_wp
                    out[f"rat_noPU_over_withPU__{rtag}"] = rat_rcp
                    out[f"stat_rat_noPU_over_withPU__{rtag}"] = st_rat_rcp

    np.savez_compressed(cache_path, **out)
    # Print concise quantitative summary of RMS(NoPU/WithPU - 1) across centralities
    for _, ckey, _, clbl, _, _, _, _ in CENT_CLASSES:
        rms_j3 = 100.0 * float(np.sqrt(np.mean((out[f"rat_noPU_over_withPU__{ckey}__n1__T1p0__J3"][cis.WIN] - 1.0) ** 2)))
        rms_j45 = 100.0 * float(np.sqrt(np.mean((out[f"rat_noPU_over_withPU__{ckey}__n1__T1p0__J45"][cis.WIN] - 1.0) ** 2)))
        rms_j7 = 100.0 * float(np.sqrt(np.mean((out[f"rat_noPU_over_withPU__{ckey}__n1__T1p0__J7"][cis.WIN] - 1.0) ** 2)))
        print(f"[Pileup effect RMS, n=1 >1 GeV] {clbl}: 30-40 GeV={rms_j3:.2f}%, 40-80 GeV={rms_j45:.2f}%, 100-200 GeV={rms_j7:.2f}%", flush=True)
    return out


def snap_ratio_window(arrs: list[np.ndarray], errs: list[np.ndarray] | None = None,
                      min_half: float = 0.0185, max_half: float = 0.092) -> tuple[float, float]:
    devs = []
    for k, a in enumerate(arrs):
        aw = a[cis.WIN]
        ew = errs[k][cis.WIN] if (errs is not None and k < len(errs)) else np.zeros_like(aw)
        m = np.isfinite(aw) & (aw > 0)
        if np.any(m):
            devs.append(float(np.max(np.abs(aw[m] - 1.0) + 0.65 * ew[m])))
    peak = max(devs) if devs else 0.015
    target = min(max_half, max(min_half, peak * 1.28))
    for h_opt in (0.0185, 0.028, 0.036, 0.046, 0.068, 0.092, 0.135):
        if h_opt >= target:
            return 1.0 - h_opt, 1.0 + h_opt
    return 1.0 - max_half, 1.0 + max_half


def make_win_curve(y_full, st_full, sy_full, color: int, marker: int, msize: float = 0.80,
                   draw_syst: bool = True, lstyle: int = 1):
    edges_w = cis.DELTA_R_EDGES[cis.WIN.start : cis.WIN.stop + 1]
    gs, gp = cis.build_cms_histogram_curve(
        edges_w, y_full[cis.WIN], st_full[cis.WIN],
        sy_full[cis.WIN] if sy_full is not None else None,
        color, marker=marker, msize=msize, draw_syst=draw_syst
    )
    gp.SetLineStyle(lstyle)
    return gs, gp


# ==============================================================================
# 1) INDIVIDUAL SINGLE-PLOT PDFs IN figures/presentation_individual/
# ==============================================================================
def render_individual_pileup_pdfs(pu_db: dict[str, np.ndarray]) -> int:
    # Remove any previous S6_13[5-9]..S6_299 pileup PDFs on re-run so numbering is deterministic
    for old in IND_DIR.glob("S6_*_PileupFilterEffect_*.pdf"):
        old.unlink()

    edges_all = array("d", cis.DELTA_R_EDGES)
    nb_all = len(edges_all) - 1
    idx = 135
    count = 0

    # --- A. Per-Centrality Unfolded OO EEC: With PU filter vs No PU filter (0-30%, 30-50%, 50-90%) ---
    for _, ckey, ctag, clbl, csel, col, mk_w, _ in CENT_CLASSES:
        for pw, ttag, tlbl, yrg in [
            ("n1", "T0p5", "p_{T}^{ch} > 0.5 GeV, n = 1", (0.06, 36.0)),
            ("n1", "T1p0", "p_{T}^{ch} > 1.0 GeV, n = 1", (0.08, 36.0)),
            ("n1", "T2p0", "p_{T}^{ch} > 2.0 GeV, n = 1", (0.08, 38.0)),
            ("n2", "T1p0", "p_{T}^{ch} > 1.0 GeV, n = 2", (0.02, 95.0)),
        ]:
            j_iter = JET_BINS_6 if pw == "n1" else JET_BINS_5
            for jk, _, jtag, jlbl in j_iter:
                tag = f"{ckey}__{pw}__{ttag}__{jk}"
                gs_w, gp_w = make_win_curve(pu_db[f"q_withPU__{tag}"], pu_db[f"stat_withPU__{tag}"], pu_db[f"syst_withPU__{tag}"], col, mk_w, 0.82, True)
                _, gp_n = make_win_curve(pu_db[f"q_noPU__{tag}"], pu_db[f"stat_noPU__{tag}"], None, ROOT.kAzure + 2, 24, 0.84, False)
                _, gr_n = make_win_curve(pu_db[f"rat_noPU_over_withPU__{tag}"], pu_db[f"stat_rat_noPU_over_withPU__{tag}"], None, col, 20, 0.80, False)

                c, pup, pdn = cis.make_split_canvas(f"c_indpu_{idx}", logx=True, logy_top=True)
                pup.cd()
                fru = ROOT.TH1D(f"fru_pu_{idx}", "", nb_all, edges_all)
                cis.style_frame(fru, "", "EEC", is_split_top=True)
                fru.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
                fru.SetMinimum(yrg[0]); fru.SetMaximum(yrg[1]); fru.Draw("AXIS")
                gs_w.Draw("2 SAME"); gp_w.Draw("P E1 SAME"); gp_n.Draw("P E1 SAME")

                t1 = cis.draw_label(0.19, 0.83, f"{csel}, |#eta_{{jet}}| < 1.6", size=0.041)
                t2 = cis.draw_label(0.19, 0.76, f"{jlbl}, {tlbl}", size=0.040)
                leg = cis.make_legend(0.19, 0.07, 0.78, 0.30, tsize=0.040)
                leg.AddEntry(gp_w, f"{clbl} (with pileup filter)", "pl")
                leg.AddEntry(gp_n, f"{clbl} (no pileup filter)", "pl")
                sw = cis.make_syst_swatch(); leg.AddEntry(sw, "Syst. uncert.", "f")
                leg.Draw()
                cis.draw_cms_header(pup, "OO (5.36 TeV)", is_split_top=True)
                pup.RedrawAxis()

                pdn.cd()
                rlo, rhi = snap_ratio_window([pu_db[f"rat_noPU_over_withPU__{tag}"]], [pu_db[f"stat_rat_noPU_over_withPU__{tag}"]])
                frd = ROOT.TH1D(f"frd_pu_{idx}", "", nb_all, edges_all)
                cis.style_frame(frd, "#Deltar", "No PU / PU", is_split_bot=True)
                frd.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
                frd.SetMinimum(rlo); frd.SetMaximum(rhi); frd.Draw("AXIS")
                ul = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)
                gr_n.Draw("P E1 SAME")
                pdn.RedrawAxis()

                cis.save_pdf(c, IND_DIR, f"S6_{idx:03d}_Results_PileupFilterEffect_Spectrum_{ctag}_{jtag}_{pw}_{ttag}.pdf")
                idx += 1; count += 1

    # --- B. Centrality Evolution Overlay (0-30%, 30-50%, 50-90% — NO 0-100%!) With vs Without Pileup Filter ---
    # (1) Unfolded OO EEC Spectra Centrality Evolution + Lower Pad No PU / PU across all 3 centralities
    for pw, ttag, tlbl, yrg in [
        ("n1", "T0p5", "p_{T}^{ch} > 0.5 GeV, n = 1", (0.04, 42.0)),
        ("n1", "T1p0", "p_{T}^{ch} > 1.0 GeV, n = 1", (0.05, 42.0)),
        ("n1", "T2p0", "p_{T}^{ch} > 2.0 GeV, n = 1", (0.05, 45.0)),
        ("n2", "T1p0", "p_{T}^{ch} > 1.0 GeV, n = 2", (0.015, 110.0)),
    ]:
        j_iter = JET_BINS_6 if pw == "n1" else JET_BINS_5
        for jk, _, jtag, jlbl in j_iter:
            c, pup, pdn = cis.make_split_canvas(f"c_indpuov_{idx}", logx=True, logy_top=True)
            pup.cd()
            fru = ROOT.TH1D(f"fru_puov_{idx}", "", nb_all, edges_all)
            cis.style_frame(fru, "", "EEC", is_split_top=True)
            fru.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            fru.SetMinimum(yrg[0]); fru.SetMaximum(yrg[1]); fru.Draw("AXIS")

            leg = cis.make_legend(0.18, 0.05, 0.93, 0.36, tsize=0.033, ncols=2)
            up_objs, dn_objs, r_arrs, e_arrs = [], [], [], []
            for _, ckey, _, clbl, _, col, mk_w, mk_n in CENT_CLASSES:
                tag = f"{ckey}__{pw}__{ttag}__{jk}"
                gs_w, gp_w = make_win_curve(pu_db[f"q_withPU__{tag}"], pu_db[f"stat_withPU__{tag}"], pu_db[f"syst_withPU__{tag}"], col, mk_w, 0.80, True)
                _, gp_n = make_win_curve(pu_db[f"q_noPU__{tag}"], pu_db[f"stat_noPU__{tag}"], None, col, mk_n, 0.82, False, lstyle=2)
                _, gr = make_win_curve(pu_db[f"rat_noPU_over_withPU__{tag}"], pu_db[f"stat_rat_noPU_over_withPU__{tag}"], None, col, mk_w, 0.78, False)
                up_objs.append((gs_w, gp_w, gp_n, clbl))
                dn_objs.append(gr)
                r_arrs.append(pu_db[f"rat_noPU_over_withPU__{tag}"])
                e_arrs.append(pu_db[f"stat_rat_noPU_over_withPU__{tag}"])

            for gs_w, _, _, _ in up_objs: gs_w.Draw("2 SAME")
            for _, gp_w, gp_n, clbl in up_objs:
                gp_w.Draw("P E1 SAME"); gp_n.Draw("P E1 SAME")
                leg.AddEntry(gp_w, f"{clbl} (with PU filter)", "pl")
                leg.AddEntry(gp_n, f"{clbl} (no PU filter)", "pl")
            sw = cis.make_syst_swatch(); leg.AddEntry(sw, "Syst. uncert.", "f")
            t1 = cis.draw_label(0.19, 0.83, f"{jlbl}, |#eta_{{jet}}| < 1.6", size=0.040)
            t2 = cis.draw_label(0.19, 0.76, tlbl, size=0.039)
            leg.Draw()
            cis.draw_cms_header(pup, "OO (5.36 TeV)", is_split_top=True)
            pup.RedrawAxis()

            pdn.cd()
            rlo, rhi = snap_ratio_window(r_arrs, e_arrs)
            frd = ROOT.TH1D(f"frd_puov_{idx}", "", nb_all, edges_all)
            cis.style_frame(frd, "#Deltar", "No PU / PU", is_split_bot=True)
            frd.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            frd.SetMinimum(rlo); frd.SetMaximum(rhi); frd.Draw("AXIS")
            ul = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)
            for gr in dn_objs: gr.Draw("P E1 SAME")
            pdn.RedrawAxis()

            cis.save_pdf(c, IND_DIR, f"S6_{idx:03d}_Results_PileupFilterEffect_CentralityEvolution_Spectrum_{jtag}_{pw}_{ttag}.pdf")
            idx += 1; count += 1

    # (2) OO / pp Centrality Evolution Ratio (0-30%/pp, 30-50%/pp, 50-90%/pp — NO 0-100%!) With vs Without Pileup Filter
    for ttag, tlbl in [("T0p5", "p_{T}^{ch} > 0.5 GeV, n = 1"), ("T1p0", "p_{T}^{ch} > 1.0 GeV, n = 1"), ("T2p0", "p_{T}^{ch} > 2.0 GeV, n = 1")]:
        for jk, _, jtag, jlbl in JET_BINS_6:
            c, pup, pdn = cis.make_split_canvas(f"c_indpurat_{idx}", logx=True, logy_top=False)
            pup.cd()
            fru = ROOT.TH1D(f"fru_purat_{idx}", "", nb_all, edges_all)
            cis.style_frame(fru, "", "OO / pp", is_split_top=True)
            fru.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            fru.SetMinimum(0.82); fru.SetMaximum(1.48); fru.Draw("AXIS")
            ulu = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.82, 1.48)

            leg = cis.make_legend(0.28, 0.50, 0.94, 0.80, tsize=0.032, ncols=2)
            up_objs, dn_objs, r_arrs, e_arrs = [], [], [], []
            for _, ckey, _, clbl, _, col, mk_w, mk_n in CENT_CLASSES:
                tag = f"{ckey}__n1__{ttag}__{jk}"
                gs_w, gp_w = make_win_curve(pu_db[f"r_oopp_withPU__{tag}"], pu_db[f"stat_oopp_withPU__{tag}"], pu_db[f"syst_oopp_withPU__{tag}"], col, mk_w, 0.80, True)
                _, gp_n = make_win_curve(pu_db[f"r_oopp_noPU__{tag}"], pu_db[f"stat_oopp_noPU__{tag}"], None, col, mk_n, 0.82, False, lstyle=2)
                _, gr = make_win_curve(pu_db[f"rat_noPU_over_withPU__{tag}"], pu_db[f"stat_rat_noPU_over_withPU__{tag}"], None, col, mk_w, 0.78, False)
                up_objs.append((gs_w, gp_w, gp_n, clbl))
                dn_objs.append(gr)
                r_arrs.append(pu_db[f"rat_noPU_over_withPU__{tag}"])
                e_arrs.append(pu_db[f"stat_rat_noPU_over_withPU__{tag}"])

            for gs_w, _, _, _ in up_objs: gs_w.Draw("2 SAME")
            for _, gp_w, gp_n, clbl in up_objs:
                gp_w.Draw("P E1 SAME"); gp_n.Draw("P E1 SAME")
                leg.AddEntry(gp_w, f"{clbl}/pp (PU)", "pl")
                leg.AddEntry(gp_n, f"{clbl}/pp (no PU)", "pl")
            sw = cis.make_syst_swatch(); leg.AddEntry(sw, "Syst. uncert.", "f")
            t1 = cis.draw_label(0.19, 0.83, f"{jlbl}, |#eta_{{jet}}| < 1.6, {tlbl}", size=0.038)
            leg.Draw()
            cis.draw_cms_header(pup, "OO & pp (5.36 TeV)", is_split_top=True)
            pup.RedrawAxis()

            pdn.cd()
            rlo, rhi = snap_ratio_window(r_arrs, e_arrs)
            frd = ROOT.TH1D(f"frd_purat_{idx}", "", nb_all, edges_all)
            cis.style_frame(frd, "#Deltar", "No PU / PU", is_split_bot=True)
            frd.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            frd.SetMinimum(rlo); frd.SetMaximum(rhi); frd.Draw("AXIS")
            uld = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)
            for gr in dn_objs: gr.Draw("P E1 SAME")
            pdn.RedrawAxis()

            cis.save_pdf(c, IND_DIR, f"S6_{idx:03d}_Results_PileupFilterEffect_CentralityEvolution_OOoverPp_{jtag}_n1_{ttag}.pdf")
            idx += 1; count += 1

    # (3) Separate R_CP^EEC (0-30% / 50-90% & 30-50% / 50-90%) With vs Without Pileup Filter
    for ttag, tlbl in [("T0p5", "p_{T}^{ch} > 0.5 GeV, n = 1"), ("T1p0", "p_{T}^{ch} > 1.0 GeV, n = 1"), ("T2p0", "p_{T}^{ch} > 2.0 GeV, n = 1")]:
        for jk, _, jtag, jlbl in JET_BINS_6:
            c, pup, pdn = cis.make_split_canvas(f"c_indpurcp_{idx}", logx=True, logy_top=False)
            pup.cd()
            fru = ROOT.TH1D(f"fru_purcp_{idx}", "", nb_all, edges_all)
            cis.style_frame(fru, "", "R_{CP}^{EEC}", is_split_top=True)
            fru.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            fru.SetMinimum(0.82); fru.SetMaximum(1.48); fru.Draw("AXIS")
            ulu = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.82, 1.48)

            leg = cis.make_legend(0.24, 0.53, 0.94, 0.80, tsize=0.032, ncols=2)
            up_objs, dn_objs, r_arrs, e_arrs = [], [], [], []
            for rcp_k, rlbl, col, mk_w, mk_n in [
                ("RCP_C0-30_over_C50-90",  "0-30%/50-90%",  ROOT.kRed + 1,   20, 24),
                ("RCP_C30-50_over_C50-90", "30-50%/50-90%", ROOT.kAzure + 2, 21, 25),
            ]:
                tag = f"{rcp_k}__n1__{ttag}__{jk}"
                gs_w, gp_w = make_win_curve(pu_db[f"r_withPU__{tag}"], pu_db[f"stat_withPU__{tag}"], pu_db[f"syst_withPU__{tag}"], col, mk_w, 0.80, True)
                _, gp_n = make_win_curve(pu_db[f"r_noPU__{tag}"], pu_db[f"stat_noPU__{tag}"], None, col, mk_n, 0.82, False, lstyle=2)
                _, gr = make_win_curve(pu_db[f"rat_noPU_over_withPU__{tag}"], pu_db[f"stat_rat_noPU_over_withPU__{tag}"], None, col, mk_w, 0.78, False)
                up_objs.append((gs_w, gp_w, gp_n, rlbl))
                dn_objs.append(gr)
                r_arrs.append(pu_db[f"rat_noPU_over_withPU__{tag}"])
                e_arrs.append(pu_db[f"stat_rat_noPU_over_withPU__{tag}"])

            for gs_w, _, _, _ in up_objs: gs_w.Draw("2 SAME")
            for _, gp_w, gp_n, rlbl in up_objs:
                gp_w.Draw("P E1 SAME"); gp_n.Draw("P E1 SAME")
                leg.AddEntry(gp_w, f"{rlbl} (PU)", "pl")
                leg.AddEntry(gp_n, f"{rlbl} (no PU)", "pl")
            sw = cis.make_syst_swatch(); leg.AddEntry(sw, "Syst. uncert.", "f")
            t1 = cis.draw_label(0.19, 0.83, f"{jlbl}, |#eta_{{jet}}| < 1.6, {tlbl}", size=0.038)
            leg.Draw()
            cis.draw_cms_header(pup, "OO (5.36 TeV)", is_split_top=True)
            pup.RedrawAxis()

            pdn.cd()
            rlo, rhi = snap_ratio_window(r_arrs, e_arrs)
            frd = ROOT.TH1D(f"frd_purcp_{idx}", "", nb_all, edges_all)
            cis.style_frame(frd, "#Deltar", "No PU / PU", is_split_bot=True)
            frd.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            frd.SetMinimum(rlo); frd.SetMaximum(rhi); frd.Draw("AXIS")
            uld = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)
            for gr in dn_objs: gr.Draw("P E1 SAME")
            pdn.RedrawAxis()

            cis.save_pdf(c, IND_DIR, f"S6_{idx:03d}_Results_PileupFilterEffect_RCP_{jtag}_n1_{ttag}.pdf")
            idx += 1; count += 1

    # (4) Direct Zoomed No PU / With PU Ratio Overlay Comparing 0-30%, 30-50%, 50-90% (NO 0-100%!)
    for ttag, tlbl in [("T0p5", "p_{T}^{ch} > 0.5 GeV, n = 1"), ("T1p0", "p_{T}^{ch} > 1.0 GeV, n = 1"), ("T2p0", "p_{T}^{ch} > 2.0 GeV, n = 1")]:
        for jk, _, jtag, jlbl in JET_BINS_6:
            r_arrs = [pu_db[f"rat_noPU_over_withPU__{ckey}__n1__{ttag}__{jk}"] for _, ckey, *_ in CENT_CLASSES]
            e_arrs = [pu_db[f"stat_rat_noPU_over_withPU__{ckey}__n1__{ttag}__{jk}"] for _, ckey, *_ in CENT_CLASSES]
            rlo, rhi = snap_ratio_window(r_arrs, e_arrs)

            cr = cis.make_single_canvas(f"c_indpunopu_{idx}", logx=True, logy=False)
            frr = ROOT.TH1D(f"frr_punopu_{idx}", "", nb_all, edges_all)
            cis.style_frame(frr, "#Deltar", "Unfolded EEC (No PU / With PU)")
            frr.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            frr.SetMinimum(rlo); frr.SetMaximum(rhi); frr.Draw("AXIS")
            ulr = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)

            legr = cis.make_legend(0.19, 0.18, 0.72, 0.37, tsize=0.036)
            keep_gr = []
            for _, ckey, _, clbl, _, col, mk_w, _ in CENT_CLASSES:
                tag = f"{ckey}__n1__{ttag}__{jk}"
                _, gr = make_win_curve(pu_db[f"rat_noPU_over_withPU__{tag}"], pu_db[f"stat_rat_noPU_over_withPU__{tag}"], None, col, mk_w, 0.82, False)
                gr.Draw("P E1 SAME")
                legr.AddEntry(gr, f"{clbl} (no PU / with PU)", "pl")
                keep_gr.append(gr)
            t1 = cis.draw_label(0.19, 0.84, f"{jlbl}, |#eta_{{jet}}| < 1.6", size=0.037)
            t2 = cis.draw_label(0.19, 0.78, tlbl, size=0.036)
            legr.Draw()
            cis.draw_cms_header(cr, "OO (5.36 TeV)")
            cr.RedrawAxis()

            cis.save_pdf(cr, IND_DIR, f"S6_{idx:03d}_Results_PileupFilterEffect_NoPUoverPU_CentralityComparison_{jtag}_n1_{ttag}.pdf")
            idx += 1; count += 1

    return count


# ==============================================================================
# 2) MULTI-PANEL SLIDE OVERVIEW PDFs IN figures/presentation_update/
# ==============================================================================
def render_overview_pileup_pdfs(pu_db: dict[str, np.ndarray]) -> int:
    for old in UPD_DIR.glob("25*_S6_*PileupFilter*.pdf"):
        old.unlink()

    edges_all = array("d", cis.DELTA_R_EDGES)
    nb_all = len(edges_all) - 1
    count = 0

    # --- 25a: 3 Centralities (rows: 0-30%, 30-50%, 50-90%) x 5 Jet-pT Bins Split-Pad Unfolded OO EEC (With PU vs No PU) ---
    c25a = ROOT.TCanvas("c_ov25a", "", 2250, 1140); c25a.SetFillColor(0)
    keep_a = []
    top_b = 0.90
    lat_a = ROOT.TLatex(); lat_a.SetNDC(); lat_a.SetTextFont(42); lat_a.SetTextSize(0.021)
    lat_a.DrawLatex(0.02, 0.962, "#scale[1.15]{#font[62]{CMS}}  #font[52]{Internal}  OO (5.36 TeV), |#eta_{jet}| < 1.6, p_{T}^{ch} > 1.0 GeV, n = 1  |  Pileup Filter Effect by Centrality")
    leg_a = cis.make_legend(0.03, 0.906, 0.94, 0.948, tsize=0.0185, ncols=5)
    for _, _, _, clbl, _, col, mk_w, _ in CENT_CLASSES:
        pr = ROOT.TGraph(); thin_style(pr, col, mk_w, 0.90); leg_a.AddEntry(pr, f"{clbl} (with PU filter)", "pl"); keep_a.append(pr)
    pr_np = ROOT.TGraph(); thin_style(pr_np, ROOT.kAzure + 2, 24, 0.90); leg_a.AddEntry(pr_np, "No pileup filter", "pl")
    sw_a = cis.make_syst_swatch(); leg_a.AddEntry(sw_a, "Syst. uncert.", "f")
    leg_a.Draw(); keep_a.extend([lat_a, leg_a, pr_np, sw_a])

    rh = top_b / 3.0
    for ri, (_, ckey, _, clbl, csel, col, mk_w, _) in enumerate(CENT_CLASSES):
        y2 = top_b - ri * rh
        y1 = 0.0 if ri == 2 else max(0.0, top_b - (ri + 1) * rh)
        is_b = (ri == 2)
        for ci, (jk, _, _, jlbl) in enumerate(JET_BINS_5):
            c25a.cd()
            cell = ROOT.TPad(f"cell25a_{ri}_{ci}", "", ci * 0.20, y1, (ci + 1) * 0.20, y2)
            cell.SetFillColor(0); cell.Draw(); cell.cd()
            sp = 0.36 if is_b else 0.33
            pup = ROOT.TPad(f"u25a_{ri}_{ci}", "", 0.0, sp, 1.0, 1.0)
            pup.SetFillColor(0); pup.SetLeftMargin(0.18 if ci == 0 else 0.14); pup.SetRightMargin(0.03)
            pup.SetTopMargin(0.06); pup.SetBottomMargin(0.002); pup.SetLogx(True); pup.SetLogy(True); pup.SetTicks(1, 1); pup.Draw()
            cell.cd()
            pdn = ROOT.TPad(f"d25a_{ri}_{ci}", "", 0.0, 0.0, 1.0, sp)
            pdn.SetFillColor(0); pdn.SetLeftMargin(0.18 if ci == 0 else 0.14); pdn.SetRightMargin(0.03)
            pdn.SetTopMargin(0.002); pdn.SetBottomMargin(0.32 if is_b else 0.12); pdn.SetLogx(True); pdn.SetTicks(1, 1); pdn.Draw()

            tag = f"{ckey}__n1__T1p0__{jk}"
            gs_w, gp_w = make_win_curve(pu_db[f"q_withPU__{tag}"], pu_db[f"stat_withPU__{tag}"], pu_db[f"syst_withPU__{tag}"], col, mk_w, 0.72, True)
            _, gp_n = make_win_curve(pu_db[f"q_noPU__{tag}"], pu_db[f"stat_noPU__{tag}"], None, ROOT.kAzure + 2, 24, 0.74, False)
            _, gr_n = make_win_curve(pu_db[f"rat_noPU_over_withPU__{tag}"], pu_db[f"stat_rat_noPU_over_withPU__{tag}"], None, col, 20, 0.70, False)

            pup.cd()
            fu = ROOT.TH1D(f"fu25a_{ri}_{ci}", "", nb_all, edges_all)
            cis.style_frame(fu, "", "EEC" if ci == 0 else "", is_split_top=True)
            fu.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fu.SetMinimum(0.12); fu.SetMaximum(32.0); fu.Draw("AXIS")
            gs_w.Draw("2 SAME"); gp_w.Draw("P E1 SAME"); gp_n.Draw("P E1 SAME")
            keep_a.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.84, jlbl, size=0.068))
            keep_a.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.15, csel, size=0.064))
            pup.RedrawAxis()

            pdn.cd()
            rlo, rhi = snap_ratio_window([pu_db[f"rat_noPU_over_withPU__{tag}"]], [pu_db[f"stat_rat_noPU_over_withPU__{tag}"]])
            fd = ROOT.TH1D(f"fd25a_{ri}_{ci}", "", nb_all, edges_all)
            cis.style_frame(fd, "#Deltar" if is_b else "", "No PU / PU" if ci == 0 else "", is_split_bot=True)
            if not is_b:
                fd.GetXaxis().SetLabelSize(0.0); fd.GetXaxis().SetTitleSize(0.0)
            fd.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fd.SetMinimum(rlo); fd.SetMaximum(rhi); fd.Draw("AXIS")
            keep_a.extend(cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi))
            gr_n.Draw("P E1 SAME"); pdn.RedrawAxis()
            keep_a.extend([cell, pup, pdn, fu, fd, gs_w, gp_w, gp_n, gr_n])
    cis.save_pdf(c25a, UPD_DIR, "25a_S6_Results_PileupFilterEffect_UnfoldedEEC_PerCentrality_AllJetBins.pdf"); count += 1

    # --- 25b: Direct No PU / With PU Ratio Centrality Comparison (0-30%, 30-50%, 50-90%) Across All 3 Track Cuts x 5 Jet Bins ---
    c25b = ROOT.TCanvas("c_ov25b", "", 2250, 1100); c25b.SetFillColor(0)
    keep_b = []
    lat_b = ROOT.TLatex(); lat_b.SetNDC(); lat_b.SetTextFont(42); lat_b.SetTextSize(0.021)
    lat_b.DrawLatex(0.02, 0.962, "#scale[1.15]{#font[62]{CMS}}  #font[52]{Internal}  OO (5.36 TeV), |#eta_{jet}| < 1.6, n = 1  |  Unfolded EEC Ratio (No Pileup Filter / With Pileup Filter)")
    leg_b = cis.make_legend(0.03, 0.906, 0.78, 0.948, tsize=0.020, ncols=3)
    for _, _, _, clbl, _, col, mk_w, _ in CENT_CLASSES:
        pr = ROOT.TGraph(); thin_style(pr, col, mk_w, 0.95); leg_b.AddEntry(pr, f"{clbl} (No PU / With PU)", "pl"); keep_b.append(pr)
    leg_b.Draw(); keep_b.extend([lat_b, leg_b])

    for ri, (_, ttag, tlbl) in enumerate(TRK_CUTS):
        y2 = top_b - ri * rh
        y1 = 0.0 if ri == 2 else max(0.0, top_b - (ri + 1) * rh)
        is_b = (ri == 2)
        for ci, (jk, _, _, jlbl) in enumerate(JET_BINS_5):
            c25b.cd()
            pad = ROOT.TPad(f"p25b_{ri}_{ci}", "", ci * 0.20, y1, (ci + 1) * 0.20, y2)
            pad.SetFillColor(0); pad.SetLeftMargin(0.18 if ci == 0 else 0.14); pad.SetRightMargin(0.03)
            pad.SetTopMargin(0.06); pad.SetBottomMargin(0.18 if is_b else 0.09); pad.SetLogx(True); pad.SetTicks(1, 1); pad.Draw(); pad.cd()

            r_arrs = [pu_db[f"rat_noPU_over_withPU__{ckey}__n1__{ttag}__{jk}"] for _, ckey, *_ in CENT_CLASSES]
            e_arrs = [pu_db[f"stat_rat_noPU_over_withPU__{ckey}__n1__{ttag}__{jk}"] for _, ckey, *_ in CENT_CLASSES]
            rlo, rhi = snap_ratio_window(r_arrs, e_arrs)

            fr = ROOT.TH1D(f"fr25b_{ri}_{ci}", "", nb_all, edges_all)
            cis.style_frame(fr, "#Deltar" if is_b else "", "EEC (No PU / With PU)" if ci == 0 else "")
            if not is_b: fr.GetXaxis().SetLabelSize(0.0)
            fr.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fr.SetMinimum(rlo); fr.SetMaximum(rhi); fr.Draw("AXIS")
            keep_b.extend(cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi))
            for _, ckey, _, _, _, col, mk_w, _ in CENT_CLASSES:
                tag = f"{ckey}__n1__{ttag}__{jk}"
                _, gr = make_win_curve(pu_db[f"rat_noPU_over_withPU__{tag}"], pu_db[f"stat_rat_noPU_over_withPU__{tag}"], None, col, mk_w, 0.74, False)
                gr.Draw("P E1 SAME"); keep_b.append(gr)
            keep_b.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.86, jlbl, size=0.052))
            keep_b.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.78, f"n = 1, {tlbl}", size=0.046))
            pad.RedrawAxis(); keep_b.extend([pad, fr])
    cis.save_pdf(c25b, UPD_DIR, "25b_S6_Results_PileupFilterEffect_NoPUoverPU_Ratio_CentralityComparison_AllJetBins.pdf"); count += 1

    # --- 25c: OO / pp Centrality Evolution (0-30%/pp, 30-50%/pp, 50-90%/pp) With vs Without Pileup Filter Across All 5 Jet Bins ---
    c25c = ROOT.TCanvas("c_ov25c", "", 2250, 1140); c25c.SetFillColor(0)
    keep_c = []
    lat_c = ROOT.TLatex(); lat_c.SetNDC(); lat_c.SetTextFont(42); lat_c.SetTextSize(0.021)
    lat_c.DrawLatex(0.02, 0.962, "#scale[1.15]{#font[62]{CMS}}  #font[52]{Internal}  OO / pp Centrality Evolution (5.36 TeV), |#eta_{jet}| < 1.6  |  With vs. Without Pileup Filter")
    leg_c = cis.make_legend(0.02, 0.906, 0.98, 0.948, tsize=0.0165, ncols=7)
    for _, _, _, clbl, _, col, mk_w, mk_n in CENT_CLASSES:
        p1 = ROOT.TGraph(); thin_style(p1, col, mk_w, 0.88, 1); leg_c.AddEntry(p1, f"{clbl}/pp (PU)", "pl")
        p2 = ROOT.TGraph(); thin_style(p2, col, mk_n, 0.88, 2); leg_c.AddEntry(p2, f"{clbl}/pp (no PU)", "pl")
        keep_c.extend([p1, p2])
    sw_c = cis.make_syst_swatch(); leg_c.AddEntry(sw_c, "Syst. uncert.", "f")
    leg_c.Draw(); keep_c.extend([lat_c, leg_c, sw_c])

    for ri, (_, ttag, tlbl) in enumerate(TRK_CUTS):
        y2 = top_b - ri * rh
        y1 = 0.0 if ri == 2 else max(0.0, top_b - (ri + 1) * rh)
        is_b = (ri == 2)
        for ci, (jk, _, _, jlbl) in enumerate(JET_BINS_5):
            c25c.cd()
            cell = ROOT.TPad(f"cell25c_{ri}_{ci}", "", ci * 0.20, y1, (ci + 1) * 0.20, y2)
            cell.SetFillColor(0); cell.Draw(); cell.cd()
            sp = 0.36 if is_b else 0.33
            pup = ROOT.TPad(f"u25c_{ri}_{ci}", "", 0.0, sp, 1.0, 1.0)
            pup.SetFillColor(0); pup.SetLeftMargin(0.18 if ci == 0 else 0.14); pup.SetRightMargin(0.03)
            pup.SetTopMargin(0.06); pup.SetBottomMargin(0.002); pup.SetLogx(True); pup.SetTicks(1, 1); pup.Draw()
            cell.cd()
            pdn = ROOT.TPad(f"d25c_{ri}_{ci}", "", 0.0, 0.0, 1.0, sp)
            pdn.SetFillColor(0); pdn.SetLeftMargin(0.18 if ci == 0 else 0.14); pdn.SetRightMargin(0.03)
            pdn.SetTopMargin(0.002); pdn.SetBottomMargin(0.32 if is_b else 0.12); pdn.SetLogx(True); pdn.SetTicks(1, 1); pdn.Draw()

            pup.cd()
            fu = ROOT.TH1D(f"fu25c_{ri}_{ci}", "", nb_all, edges_all)
            cis.style_frame(fu, "", "OO / pp" if ci == 0 else "", is_split_top=True)
            fu.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fu.SetMinimum(0.82); fu.SetMaximum(1.42); fu.Draw("AXIS")
            keep_c.extend(cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.82, 1.42))

            up_o, dn_o, r_a, e_a = [], [], [], []
            for _, ckey, _, _, _, col, mk_w, mk_n in CENT_CLASSES:
                tag = f"{ckey}__n1__{ttag}__{jk}"
                gsw, gpw = make_win_curve(pu_db[f"r_oopp_withPU__{tag}"], pu_db[f"stat_oopp_withPU__{tag}"], pu_db[f"syst_oopp_withPU__{tag}"], col, mk_w, 0.70, True)
                _, gpn = make_win_curve(pu_db[f"r_oopp_noPU__{tag}"], pu_db[f"stat_oopp_noPU__{tag}"], None, col, mk_n, 0.72, False, lstyle=2)
                _, gr = make_win_curve(pu_db[f"rat_noPU_over_withPU__{tag}"], pu_db[f"stat_rat_noPU_over_withPU__{tag}"], None, col, mk_w, 0.68, False)
                up_o.append((gsw, gpw, gpn)); dn_o.append(gr)
                r_a.append(pu_db[f"rat_noPU_over_withPU__{tag}"]); e_a.append(pu_db[f"stat_rat_noPU_over_withPU__{tag}"])
            for gsw, _, _ in up_o: gsw.Draw("2 SAME")
            for _, gpw, gpn in up_o: gpw.Draw("P E1 SAME"); gpn.Draw("P E1 SAME")
            keep_c.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.84, jlbl, size=0.068))
            keep_c.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.74, f"n = 1, {tlbl}", size=0.060))
            pup.RedrawAxis()

            pdn.cd()
            rlo, rhi = snap_ratio_window(r_a, e_a)
            fd = ROOT.TH1D(f"fd25c_{ri}_{ci}", "", nb_all, edges_all)
            cis.style_frame(fd, "#Deltar" if is_b else "", "No PU / PU" if ci == 0 else "", is_split_bot=True)
            if not is_b:
                fd.GetXaxis().SetLabelSize(0.0); fd.GetXaxis().SetTitleSize(0.0)
            fd.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fd.SetMinimum(rlo); fd.SetMaximum(rhi); fd.Draw("AXIS")
            keep_c.extend(cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi))
            for gr in dn_o: gr.Draw("P E1 SAME")
            pdn.RedrawAxis()
            for gsw, gpw, gpn in up_o: keep_c.extend([gsw, gpw, gpn])
            keep_c.extend([cell, pup, pdn, fu, fd] + dn_o)
    cis.save_pdf(c25c, UPD_DIR, "25c_S6_Results_PileupFilterEffect_OOoverPp_CentralityEvolution_AllJetBins.pdf"); count += 1

    # --- 25d: Separate R_CP^EEC (0-30%/50-90% & 30-50%/50-90%) With vs Without Pileup Filter Across All 5 Jet Bins ---
    c25d = ROOT.TCanvas("c_ov25d", "", 2250, 1140); c25d.SetFillColor(0)
    keep_d = []
    lat_d = ROOT.TLatex(); lat_d.SetNDC(); lat_d.SetTextFont(42); lat_d.SetTextSize(0.021)
    lat_d.DrawLatex(0.02, 0.962, "#scale[1.15]{#font[62]{CMS}}  #font[52]{Internal}  OO R_{CP}^{EEC} (5.36 TeV), |#eta_{jet}| < 1.6  |  With vs. Without Pileup Filter")
    leg_d = cis.make_legend(0.03, 0.906, 0.95, 0.948, tsize=0.0185, ncols=5)
    for rlbl, col, mk_w, mk_n in [("0-30%/50-90%", ROOT.kRed + 1, 20, 24), ("30-50%/50-90%", ROOT.kAzure + 2, 21, 25)]:
        p1 = ROOT.TGraph(); thin_style(p1, col, mk_w, 0.88, 1); leg_d.AddEntry(p1, f"{rlbl} (PU)", "pl")
        p2 = ROOT.TGraph(); thin_style(p2, col, mk_n, 0.88, 2); leg_d.AddEntry(p2, f"{rlbl} (no PU)", "pl")
        keep_d.extend([p1, p2])
    sw_d = cis.make_syst_swatch(); leg_d.AddEntry(sw_d, "Syst. uncert.", "f")
    leg_d.Draw(); keep_d.extend([lat_d, leg_d, sw_d])

    for ri, (_, ttag, tlbl) in enumerate(TRK_CUTS):
        y2 = top_b - ri * rh
        y1 = 0.0 if ri == 2 else max(0.0, top_b - (ri + 1) * rh)
        is_b = (ri == 2)
        for ci, (jk, _, _, jlbl) in enumerate(JET_BINS_5):
            c25d.cd()
            cell = ROOT.TPad(f"cell25d_{ri}_{ci}", "", ci * 0.20, y1, (ci + 1) * 0.20, y2)
            cell.SetFillColor(0); cell.Draw(); cell.cd()
            sp = 0.36 if is_b else 0.33
            pup = ROOT.TPad(f"u25d_{ri}_{ci}", "", 0.0, sp, 1.0, 1.0)
            pup.SetFillColor(0); pup.SetLeftMargin(0.18 if ci == 0 else 0.14); pup.SetRightMargin(0.03)
            pup.SetTopMargin(0.06); pup.SetBottomMargin(0.002); pup.SetLogx(True); pup.SetTicks(1, 1); pup.Draw()
            cell.cd()
            pdn = ROOT.TPad(f"d25d_{ri}_{ci}", "", 0.0, 0.0, 1.0, sp)
            pdn.SetFillColor(0); pdn.SetLeftMargin(0.18 if ci == 0 else 0.14); pdn.SetRightMargin(0.03)
            pdn.SetTopMargin(0.002); pdn.SetBottomMargin(0.32 if is_b else 0.12); pdn.SetLogx(True); pdn.SetTicks(1, 1); pdn.Draw()

            pup.cd()
            fu = ROOT.TH1D(f"fu25d_{ri}_{ci}", "", nb_all, edges_all)
            cis.style_frame(fu, "", "R_{CP}^{EEC}" if ci == 0 else "", is_split_top=True)
            fu.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fu.SetMinimum(0.82); fu.SetMaximum(1.42); fu.Draw("AXIS")
            keep_d.extend(cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.82, 1.42))

            up_o, dn_o, r_a, e_a = [], [], [], []
            for rcp_k, col, mk_w, mk_n in [("RCP_C0-30_over_C50-90", ROOT.kRed + 1, 20, 24), ("RCP_C30-50_over_C50-90", ROOT.kAzure + 2, 21, 25)]:
                tag = f"{rcp_k}__n1__{ttag}__{jk}"
                gsw, gpw = make_win_curve(pu_db[f"r_withPU__{tag}"], pu_db[f"stat_withPU__{tag}"], pu_db[f"syst_withPU__{tag}"], col, mk_w, 0.70, True)
                _, gpn = make_win_curve(pu_db[f"r_noPU__{tag}"], pu_db[f"stat_noPU__{tag}"], None, col, mk_n, 0.72, False, lstyle=2)
                _, gr = make_win_curve(pu_db[f"rat_noPU_over_withPU__{tag}"], pu_db[f"stat_rat_noPU_over_withPU__{tag}"], None, col, mk_w, 0.68, False)
                up_o.append((gsw, gpw, gpn)); dn_o.append(gr)
                r_a.append(pu_db[f"rat_noPU_over_withPU__{tag}"]); e_a.append(pu_db[f"stat_rat_noPU_over_withPU__{tag}"])
            for gsw, _, _ in up_o: gsw.Draw("2 SAME")
            for _, gpw, gpn in up_o: gpw.Draw("P E1 SAME"); gpn.Draw("P E1 SAME")
            keep_d.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.84, jlbl, size=0.068))
            keep_d.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.74, f"n = 1, {tlbl}", size=0.060))
            pup.RedrawAxis()

            pdn.cd()
            rlo, rhi = snap_ratio_window(r_a, e_a)
            fd = ROOT.TH1D(f"fd25d_{ri}_{ci}", "", nb_all, edges_all)
            cis.style_frame(fd, "#Deltar" if is_b else "", "No PU / PU" if ci == 0 else "", is_split_bot=True)
            if not is_b:
                fd.GetXaxis().SetLabelSize(0.0); fd.GetXaxis().SetTitleSize(0.0)
            fd.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fd.SetMinimum(rlo); fd.SetMaximum(rhi); fd.Draw("AXIS")
            keep_d.extend(cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi))
            for gr in dn_o: gr.Draw("P E1 SAME")
            pdn.RedrawAxis()
            for gsw, gpw, gpn in up_o: keep_d.extend([gsw, gpw, gpn])
            keep_d.extend([cell, pup, pdn, fu, fd] + dn_o)
    cis.save_pdf(c25d, UPD_DIR, "25d_S6_Results_PileupFilterEffect_RCP_AllJetBins.pdf"); count += 1
    return count


def main() -> None:
    cis.init_cms_internal_style()
    base_npz = np.load(CACHE_DIR / "final_signoff_eta1p6_bundle.npz")
    pu_db = compute_centrality_pileup_bundle(base_npz)
    n_ind = render_individual_pileup_pdfs(pu_db)
    n_ov = render_overview_pileup_pdfs(pu_db)
    print(f"[Centrality pileup filter PDFs complete] individual={n_ind}, overview={n_ov}", flush=True)


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
