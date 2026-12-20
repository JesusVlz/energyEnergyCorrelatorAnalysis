#!/usr/bin/env python3
"""Compare unfolded + unit-area normalized Run-3 pp (5.36 TeV, |eta_jet| < 1.6) EEC
WITH ZeroBias 5-term Mixed-Cone background subtraction vs. WITHOUT subtraction (Unsubtracted Raw),
and propagate both choices into OO / pp (0-100%/pp and 0-30%/pp).

Renders:
  1. Slide overview PDFs in figures/presentation_update/:
     - 27a_S5_Uncertainties_Backup_pp_MixedSubtracted_vs_Unsubtracted_UnfoldedEEC_AllJetBins.pdf
     - 27b_S5_Uncertainties_Backup_pp_MixedSubtracted_vs_Unsubtracted_RatioSummary_n1_and_n2.pdf
     - 27c_S6_Results_Backup_OOoverPp_ppMixedSubtracted_vs_ppUnsubtracted_AllJetBins.pdf
  2. Individual single-plot PDFs in figures/presentation_individual/ (S5_71..S5_99 & S6_282..S6_299,
     all tagged with '_Backup_' so render_ind_stages_5_6.py preserves them automatically).
  3. Optional PNG preview copy outside presentation directories (--preview-png <path>).

Strictly follows all 6 presentation guidelines:
  - 'pp' naming everywhere (never 'ppRef').
  - CMS Internal thin non-bold style (LineWidth=1, font=42, horizontal bin-width bars, soft syst boxes).
  - Strictly .pdf files only in presentation_individual/ and presentation_update/.
"""
from __future__ import annotations

from array import array
import json
import math
import os
from pathlib import Path
import sys

import numpy as np
import ROOT
import uproot

PRES_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(PRES_DIR))
import cms_internal_style as cis  # noqa: E402

REPO = cis.resolve_repo_root()
PR7_WS = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/pr7_subevent_check_ws")
for _plot_dir in (cis.LOCAL_CODE_ROOT / "plotting", REPO / "plotting", PR7_WS / "plotting"):
    if _plot_dir.is_dir() and str(_plot_dir) not in sys.path:
        sys.path.append(str(_plot_dir))

import buildMethodologyFixedUnfoldingCache as pr7  # noqa: E402

IND_DIR = REPO / "figures" / "presentation_individual"
UPD_DIR = REPO / "figures" / "presentation_update"
CACHE_DIR = REPO / "projected" / "final_signoff_eta1p6"
DR_W = np.diff(np.asarray(cis.DELTA_R_EDGES, dtype=float))

JET_BINS_5 = [
    ("J3",  [3],    "J30to40",   "30 < p_{T,jet} < 40 GeV"),
    ("J4",  [4],    "J40to60",   "40 < p_{T,jet} < 60 GeV"),
    ("J5",  [5],    "J60to80",   "60 < p_{T,jet} < 80 GeV"),
    ("J6",  [6],    "J80to100",  "80 < p_{T,jet} < 100 GeV"),
    ("J7",  [7],    "J100to200", "100 < p_{T,jet} < 200 GeV"),
]
JET_BINS_6 = JET_BINS_5 + [("J45", [4, 5], "J40to80", "40 < p_{T,jet} < 80 GeV")]

TRK_CUTS = [
    (0, "T0p5", "p_{T}^{ch} > 0.5 GeV", ROOT.kBlue + 1,   20),
    (1, "T1p0", "p_{T}^{ch} > 1.0 GeV", ROOT.kGreen + 2,  21),
    (3, "T2p0", "p_{T}^{ch} > 2.0 GeV", ROOT.kRed + 1,    22),
]


def thin_style(obj, color: int, marker: int, msize: float = 0.80, lstyle: int = 1) -> None:
    obj.SetLineColor(color)
    obj.SetLineWidth(1)
    obj.SetLineStyle(lstyle)
    obj.SetMarkerColor(color)
    obj.SetMarkerStyle(marker)
    obj.SetMarkerSize(msize)


def extract_jet_spec_q(u2: np.ndarray, jbins: list[int]) -> np.ndarray:
    u_sum = np.sum(u2[jbins, :], axis=0)
    q, _, _ = pr7.normalize_on_win(u_sum / DR_W, None, DR_W)
    return q


def make_win_curve(y_full, st_full, sy_full, color: int, marker: int, msize: float = 0.80,
                   draw_syst: bool = True, lstyle: int = 1):
    edges_w = cis.DELTA_R_EDGES[cis.WIN.start : cis.WIN.stop + 1]
    gs, gp = cis.build_cms_histogram_curve(
        edges_w,
        y_full[cis.WIN],
        st_full[cis.WIN],
        sy_full[cis.WIN] if sy_full is not None else None,
        color,
        marker=marker,
        msize=msize,
        draw_syst=draw_syst,
    )
    gp.SetLineStyle(lstyle)
    return gs, gp


def draw_pm2pct_band(xmin: float, xmax: float) -> ROOT.TBox:
    bx = ROOT.TBox(xmin, 0.98, xmax, 1.02)
    bx.SetFillColorAlpha(ROOT.kGray + 1, 0.20)
    bx.SetLineWidth(0)
    bx.Draw()
    return bx


def compute_pp_mixed_vs_raw_bundle(base_npz) -> tuple[dict[str, np.ndarray], dict]:
    """Unfold both Mixed-Cone Subtracted pp and Raw (Unsubtracted) pp across all B=50
    ZeroBias blocks so the correlated signal-jet statistical fluctuations cancel exactly
    in the Delete-1 Block-Jackknife ratio Unsubtracted / Subtracted.
    """
    blk_npz = np.load(CACHE_DIR / "block_resampled_eta1p6_DATA_B50.npz")
    n_blocks = int(blk_npz["n_blocks"][0])
    pp_blocks = blk_npz["pp_blocks"][:, :, 0]  # (50, 2, 5, 11, 6, 32)

    out: dict[str, np.ndarray] = {}
    report: dict = {"n_blocks": n_blocks, "n1": {}, "n2": {}}

    for pw in (1, 2):
        fd = uproot.open(REPO / f"projected/DATA/pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n{pw}_projected.root")
        fmc = uproot.open(REPO / f"projected/MC_responses_signal/pp_lowpt_wgen_dataMatched_n{pw}.root")

        for ti, ttag, _, _, _ in TRK_CUTS:
            report[f"n{pw}"][ttag] = {}
            ch_d = pr7.load_data_channel(fd, 0, ti, DR_W)
            s_sub = ch_d["s_reco2_counts"]
            s_raw = np.maximum(0.0, ch_d["raw2_d"] * DR_W[None, :])

            Ad, _, T2, _, _ = pr7.extract_diag_mc(fmc, f"C0T{ti}")
            T2 = np.maximum(T2, Ad.sum(axis=0))

            u_sub = pr7.bayes_unfold_diag(Ad, T2, s_sub, n_iter=5)
            u_raw = pr7.bayes_unfold_diag(Ad, T2, s_raw, n_iter=5)

            blk_ct = pp_blocks[:, pw - 1, ti, :, :, :]
            blk_R = blk_ct[:, :, 0, :]
            blk_B = 0.5 * (blk_ct[:, :, 1, :] + blk_ct[:, :, 3, :]) + 0.5 * (blk_ct[:, :, 2, :] + blk_ct[:, :, 5, :]) - blk_ct[:, :, 4, :]
            blk_Y = blk_R - blk_B

            u_sub_jk = np.zeros((n_blocks, 11, 32), dtype=float)
            u_raw_jk = np.zeros((n_blocks, 11, 32), dtype=float)
            for b in range(n_blocks):
                u_sub_jk[b] = pr7.bayes_unfold_diag(Ad, T2, np.maximum(0.0, s_sub - blk_Y[b]), n_iter=5)
                u_raw_jk[b] = pr7.bayes_unfold_diag(Ad, T2, np.maximum(0.0, s_raw - blk_R[b]), n_iter=5)

            j_list = JET_BINS_6 if pw == 1 else JET_BINS_5
            for jk, jbins, _, jlbl in j_list:
                tag = f"n{pw}__{ttag}__{jk}"
                q_sub = base_npz[f"q__ppRef__{tag}"]
                st_sub = base_npz[f"stat_blk__ppRef__{tag}"]
                sy_sub = base_npz[f"syst_tot__ppRef__{tag}"]
                q_raw = extract_jet_spec_q(u_raw, jbins)

                q_sub_jk = np.array([extract_jet_spec_q(u_sub_jk[b], jbins) for b in range(n_blocks)])
                q_raw_jk = np.array([extract_jet_spec_q(u_raw_jk[b], jbins) for b in range(n_blocks)])

                st_raw = np.sqrt(((n_blocks - 1.0) / n_blocks) * np.sum((q_raw_jk - np.mean(q_raw_jk, axis=0, keepdims=True)) ** 2, axis=0))

                # Unsubtracted / Subtracted ratio with exact B=50 paired block-jackknife statistical error
                rat_raw_over_sub = q_raw / np.maximum(q_sub, 1e-30)
                rat_jk = q_raw_jk / np.maximum(q_sub_jk, 1e-30)
                st_rat = np.sqrt(((n_blocks - 1.0) / n_blocks) * np.sum((rat_jk - np.mean(rat_jk, axis=0, keepdims=True)) ** 2, axis=0))

                # Reciprocal Subtracted / Unsubtracted == (OO / pp_unsub) / (OO / pp_sub)
                rat_sub_over_raw = q_sub / np.maximum(q_raw, 1e-30)
                rat_inv_jk = q_sub_jk / np.maximum(q_raw_jk, 1e-30)
                st_rat_inv = np.sqrt(((n_blocks - 1.0) / n_blocks) * np.sum((rat_inv_jk - np.mean(rat_inv_jk, axis=0, keepdims=True)) ** 2, axis=0))

                out[f"q_sub__{tag}"] = q_sub
                out[f"stat_sub__{tag}"] = st_sub
                out[f"syst_sub__{tag}"] = sy_sub
                out[f"q_raw__{tag}"] = q_raw
                out[f"stat_raw__{tag}"] = st_raw
                out[f"rat_raw_over_sub__{tag}"] = rat_raw_over_sub
                out[f"stat_rat_raw_over_sub__{tag}"] = st_rat
                out[f"rat_sub_over_raw__{tag}"] = rat_sub_over_raw
                out[f"stat_rat_sub_over_raw__{tag}"] = st_rat_inv

                # Propagate into OO 0-100% / pp and OO 0-30% / pp
                for oo_key in ("noCentSel", "C0-30"):
                    q_oo = base_npz[f"q__{oo_key}__{tag}"]
                    st_oo = base_npz[f"stat_blk__{oo_key}__{tag}"]
                    r_sub = base_npz[f"r__OO_{oo_key}_over_ppRef__{tag}"]
                    sr_sub = base_npz[f"r_stat_blk__OO_{oo_key}_over_ppRef__{tag}"]
                    syr_sub = base_npz[f"r_syst_tot__OO_{oo_key}_over_ppRef__{tag}"]

                    r_raw = q_oo / np.maximum(q_raw, 1e-30)
                    sr_raw = r_raw * np.hypot(st_oo / np.maximum(q_oo, 1e-30), st_raw / np.maximum(q_raw, 1e-30))

                    out[f"oopp_sub__{oo_key}__{tag}"] = r_sub
                    out[f"oopp_stat_sub__{oo_key}__{tag}"] = sr_sub
                    out[f"oopp_syst_sub__{oo_key}__{tag}"] = syr_sub
                    out[f"oopp_raw__{oo_key}__{tag}"] = r_raw
                    out[f"oopp_stat_raw__{oo_key}__{tag}"] = sr_raw

                rms_pct = 100.0 * float(np.sqrt(np.mean((rat_raw_over_sub[cis.WIN] - 1.0) ** 2)))
                col_pct = 100.0 * float(np.mean(rat_raw_over_sub[pr7.REG_COL] - 1.0))
                wid_pct = 100.0 * float(np.mean(rat_raw_over_sub[pr7.REG_WID] - 1.0))
                max_pct = 100.0 * float(np.max(np.abs(rat_raw_over_sub[cis.WIN] - 1.0)))
                report[f"n{pw}"][ttag][jk] = {
                    "jet_label": jlbl,
                    "rms_raw_over_sub_pct": round(rms_pct, 3),
                    "collinear_shift_pct": round(col_pct, 3),
                    "wide_shift_pct": round(wid_pct, 3),
                    "max_abs_shift_pct": round(max_pct, 3),
                }

        fd.close()
        fmc.close()

    np.savez_compressed(CACHE_DIR / "pp_mixed_vs_unsubtracted_eta1p6.npz", **out)
    (CACHE_DIR / "pp_mixed_vs_unsubtracted_report.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    return out, report


# ==============================================================================
# 1) MULTI-PANEL SLIDE OVERVIEW PDFs IN figures/presentation_update/
# ==============================================================================
def render_overview_pdfs(db: dict[str, np.ndarray], report: dict, preview_png: Path | None = None) -> int:
    edges_all = array("d", cis.DELTA_R_EDGES)
    nb_all = len(edges_all) - 1
    top_b = 0.892
    rh = top_b / 3.0
    count = 0

    # --- 27a: 5 Jet Bins x 3 Track Cuts Split-Canvas Unfolded pp (Mixed-Subtracted vs Unsubtracted) ---
    c27a = ROOT.TCanvas("c_ov27a", "", 2250, 1140)
    c27a.SetFillColor(0)
    keep_a = []
    lat_a = ROOT.TLatex(); lat_a.SetNDC(); lat_a.SetTextFont(42); lat_a.SetTextSize(0.021)
    lat_a.DrawLatex(
        0.02, 0.962,
        "#scale[1.15]{#font[62]{CMS}}  #font[52]{Internal}  pp (5.36 TeV), |#eta_{jet}| < 1.6, n = 1  |  Unfolded EEC: ZeroBias Mixed-Cone Subtracted vs. Unsubtracted (Raw)"
    )
    leg_a = cis.make_legend(0.03, 0.906, 0.92, 0.948, tsize=0.0195, ncols=4)
    p_sub = ROOT.TGraph(); thin_style(p_sub, ROOT.kAzure + 2, 20, 0.92, 1)
    p_raw = ROOT.TGraph(); thin_style(p_raw, ROOT.kRed + 1,   25, 0.92, 2)
    sw_a = cis.make_syst_swatch()
    bx_a = ROOT.TH1D("sw_pm2_a", "", 1, 0.0, 1.0)
    bx_a.SetFillColorAlpha(ROOT.kGray + 1, 0.20); bx_a.SetLineWidth(0)
    leg_a.AddEntry(p_sub, "pp (mixed-cone subtracted)", "pl")
    leg_a.AddEntry(p_raw, "pp (unsubtracted)", "pl")
    leg_a.AddEntry(sw_a, "Tier-A syst. uncert.", "f")
    leg_a.AddEntry(bx_a, "#pm2% reference band (ratio)", "f")
    leg_a.Draw()
    keep_a.extend([lat_a, leg_a, p_sub, p_raw, sw_a, bx_a])

    for ri, (_, ttag, tlbl, _, _) in enumerate(TRK_CUTS):
        y2 = top_b - ri * rh
        y1 = 0.0 if ri == 2 else max(0.0, top_b - (ri + 1) * rh)
        is_b = (ri == 2)
        for ci, (jk, _, _, jlbl) in enumerate(JET_BINS_5):
            c27a.cd()
            cell = ROOT.TPad(f"cell27a_{ri}_{ci}", "", ci * 0.20, y1, (ci + 1) * 0.20, y2)
            cell.SetFillColor(0); cell.Draw(); cell.cd()
            sp = 0.37 if is_b else 0.34
            pup = ROOT.TPad(f"u27a_{ri}_{ci}", "", 0.0, sp, 1.0, 1.0)
            pup.SetFillColor(0); pup.SetLeftMargin(0.18 if ci == 0 else 0.14); pup.SetRightMargin(0.03)
            pup.SetTopMargin(0.06); pup.SetBottomMargin(0.002); pup.SetLogx(True); pup.SetLogy(True); pup.SetTicks(1, 1); pup.Draw()
            cell.cd()
            pdn = ROOT.TPad(f"d27a_{ri}_{ci}", "", 0.0, 0.0, 1.0, sp)
            pdn.SetFillColor(0); pdn.SetLeftMargin(0.18 if ci == 0 else 0.14); pdn.SetRightMargin(0.03)
            pdn.SetTopMargin(0.002); pdn.SetBottomMargin(0.32 if is_b else 0.12); pdn.SetLogx(True); pdn.SetTicks(1, 1); pdn.Draw()

            tag = f"n1__{ttag}__{jk}"
            gs_s, gp_s = make_win_curve(db[f"q_sub__{tag}"], db[f"stat_sub__{tag}"], db[f"syst_sub__{tag}"], ROOT.kAzure + 2, 20, 0.72, True)
            _, gp_r = make_win_curve(db[f"q_raw__{tag}"], db[f"stat_raw__{tag}"], None, ROOT.kRed + 1, 25, 0.74, False, lstyle=2)
            _, gr_d = make_win_curve(db[f"rat_raw_over_sub__{tag}"], db[f"stat_rat_raw_over_sub__{tag}"], None, ROOT.kRed + 1, 20, 0.68, False)

            pup.cd()
            fu = ROOT.TH1D(f"fu27a_{ri}_{ci}", "", nb_all, edges_all)
            cis.style_frame(fu, "", "EEC" if ci == 0 else "", is_split_top=True)
            fu.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fu.SetMinimum(0.08); fu.SetMaximum(36.0); fu.Draw("AXIS")
            gs_s.Draw("2 SAME"); gp_s.Draw("P E1 SAME"); gp_r.Draw("P E1 SAME")
            rms_v = report["n1"][ttag][jk]["rms_raw_over_sub_pct"]
            keep_a.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.84, jlbl, size=0.068))
            keep_a.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.16, f"{tlbl} (RMS = {rms_v:.2f}%)", size=0.058))
            pup.RedrawAxis()

            pdn.cd()
            rlo, rhi = (0.91, 1.10) if ttag == "T0p5" else ((0.93, 1.075) if ttag == "T1p0" else (0.955, 1.045))
            fd = ROOT.TH1D(f"fd27a_{ri}_{ci}", "", nb_all, edges_all)
            cis.style_frame(fd, "#Deltar" if is_b else "", "Unsub. / Sub." if ci == 0 else "", is_split_bot=True)
            if not is_b:
                fd.GetXaxis().SetLabelSize(0.0); fd.GetXaxis().SetTitleSize(0.0)
            fd.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fd.SetMinimum(rlo); fd.SetMaximum(rhi); fd.Draw("AXIS")
            keep_a.append(draw_pm2pct_band(cis.DR_MIN, cis.DR_MAX))
            keep_a.extend(cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi))
            gr_d.Draw("P E1 SAME"); pdn.RedrawAxis()
            keep_a.extend([cell, pup, pdn, fu, fd, gs_s, gp_s, gp_r, gr_d])

    cis.save_pdf(c27a, UPD_DIR, "27a_S5_Uncertainties_Backup_pp_MixedSubtracted_vs_Unsubtracted_UnfoldedEEC_AllJetBins.pdf")
    if preview_png is not None:
        preview_png.parent.mkdir(parents=True, exist_ok=True)
        c27a.SaveAs(str(preview_png))
    count += 1

    # --- 27b: Direct Ratio Summary (Unsubtracted / Subtracted) Across Track Thresholds for n=1 & n=2 ---
    c27b = ROOT.TCanvas("c_ov27b", "", 2250, 860)
    c27b.SetFillColor(0)
    keep_b = []
    lat_b = ROOT.TLatex(); lat_b.SetNDC(); lat_b.SetTextFont(42); lat_b.SetTextSize(0.024)
    lat_b.DrawLatex(
        0.02, 0.955,
        "#scale[1.15]{#font[62]{CMS}}  #font[52]{Internal}  pp (5.36 TeV), |#eta_{jet}| < 1.6  |  Unfolded Ratio: Unsubtracted (Raw) / Mixed-Cone Subtracted (n = 1 and n = 2)"
    )
    leg_b = cis.make_legend(0.03, 0.892, 0.90, 0.938, tsize=0.022, ncols=4)
    for _, _, tlbl, tcol, tmk in TRK_CUTS:
        pt = ROOT.TGraph(); thin_style(pt, tcol, tmk, 0.92, 1)
        leg_b.AddEntry(pt, f"{tlbl} (Unsub. / Sub.)", "pl")
        keep_b.append(pt)
    bx_b = ROOT.TH1D("sw_pm2_b", "", 1, 0.0, 1.0)
    bx_b.SetFillColorAlpha(ROOT.kGray + 1, 0.20); bx_b.SetLineWidth(0)
    leg_b.AddEntry(bx_b, "#pm2% reference band", "f")
    leg_b.Draw()
    keep_b.extend([lat_b, leg_b, bx_b])

    top_b2 = 0.880
    rh2 = top_b2 / 2.0
    for ri, pw in enumerate((1, 2)):
        y2 = top_b2 - ri * rh2
        y1 = 0.0 if ri == 1 else max(0.0, top_b2 - (ri + 1) * rh2)
        is_b = (ri == 1)
        for ci, (jk, _, _, jlbl) in enumerate(JET_BINS_5):
            c27b.cd()
            pad = ROOT.TPad(f"p27b_{ri}_{ci}", "", ci * 0.20, y1, (ci + 1) * 0.20, y2)
            pad.SetFillColor(0); pad.SetLeftMargin(0.18 if ci == 0 else 0.14); pad.SetRightMargin(0.03)
            pad.SetTopMargin(0.06); pad.SetBottomMargin(0.19 if is_b else 0.10); pad.SetLogx(True); pad.SetTicks(1, 1); pad.Draw(); pad.cd()

            rlo, rhi = (0.94, 1.105) if pw == 1 else (0.955, 1.085)
            fr = ROOT.TH1D(f"fr27b_{ri}_{ci}", "", nb_all, edges_all)
            cis.style_frame(fr, "#Deltar" if is_b else "", "pp (Unsub. / Sub.)" if ci == 0 else "")
            if not is_b:
                fr.GetXaxis().SetLabelSize(0.0)
            fr.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fr.SetMinimum(rlo); fr.SetMaximum(rhi); fr.Draw("AXIS")
            keep_b.append(draw_pm2pct_band(cis.DR_MIN, cis.DR_MAX))
            keep_b.extend(cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi))

            rms_strs = []
            for _, ttag, _, tcol, tmk in TRK_CUTS:
                tag = f"n{pw}__{ttag}__{jk}"
                _, gr = make_win_curve(db[f"rat_raw_over_sub__{tag}"], db[f"stat_rat_raw_over_sub__{tag}"], None, tcol, tmk, 0.76, False)
                gr.Draw("P E1 SAME"); keep_b.append(gr)
                rms_strs.append(f"{report[f'n{pw}'][ttag][jk]['rms_raw_over_sub_pct']:.1f}%")

            keep_b.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.86, f"{jlbl} (n = {pw})", size=0.052))
            keep_b.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.78, f"RMS (>0.5/>1/>2): {' / '.join(rms_strs)}", size=0.041))
            pad.RedrawAxis(); keep_b.extend([pad, fr])

    cis.save_pdf(c27b, UPD_DIR, "27b_S5_Uncertainties_Backup_pp_MixedSubtracted_vs_Unsubtracted_RatioSummary_n1_and_n2.pdf")
    count += 1

    # --- 27c: Impact on OO / pp (0-100%/pp and 0-30%/pp) of Mixed-Subtracted pp vs Unsubtracted pp ---
    c27c = ROOT.TCanvas("c_ov27c", "", 2250, 1140)
    c27c.SetFillColor(0)
    keep_c = []
    lat_c = ROOT.TLatex(); lat_c.SetNDC(); lat_c.SetTextFont(42); lat_c.SetTextSize(0.021)
    lat_c.DrawLatex(
        0.02, 0.962,
        "#scale[1.15]{#font[62]{CMS}}  #font[52]{Internal}  OO / pp (5.36 TeV), |#eta_{jet}| < 1.6, n = 1  |  Effect of Mixed-Cone Subtracted pp vs. Unsubtracted pp Baseline"
    )
    leg_c = cis.make_legend(0.02, 0.906, 0.98, 0.948, tsize=0.0175, ncols=5)
    oo_specs = [
        ("noCentSel", "OO 0-100% / pp", ROOT.kAzure + 2, 20, 24),
        ("C0-30",     "OO 0-30% / pp",  ROOT.kRed + 1,   21, 25),
    ]
    for _, olbl, col, mk_s, mk_r in oo_specs:
        ps = ROOT.TGraph(); thin_style(ps, col, mk_s, 0.88, 1); leg_c.AddEntry(ps, f"{olbl} (pp sub.)", "pl")
        pr = ROOT.TGraph(); thin_style(pr, col, mk_r, 0.88, 2); leg_c.AddEntry(pr, f"{olbl} (pp unsub.)", "pl")
        keep_c.extend([ps, pr])
    sw_c = cis.make_syst_swatch(); leg_c.AddEntry(sw_c, "Tier-A syst. uncert.", "f")
    leg_c.Draw(); keep_c.extend([lat_c, leg_c, sw_c])

    for ri, (_, ttag, tlbl, _, _) in enumerate(TRK_CUTS):
        y2 = top_b - ri * rh
        y1 = 0.0 if ri == 2 else max(0.0, top_b - (ri + 1) * rh)
        is_b = (ri == 2)
        for ci, (jk, _, _, jlbl) in enumerate(JET_BINS_5):
            c27c.cd()
            cell = ROOT.TPad(f"cell27c_{ri}_{ci}", "", ci * 0.20, y1, (ci + 1) * 0.20, y2)
            cell.SetFillColor(0); cell.Draw(); cell.cd()
            sp = 0.37 if is_b else 0.34
            pup = ROOT.TPad(f"u27c_{ri}_{ci}", "", 0.0, sp, 1.0, 1.0)
            pup.SetFillColor(0); pup.SetLeftMargin(0.18 if ci == 0 else 0.14); pup.SetRightMargin(0.03)
            pup.SetTopMargin(0.06); pup.SetBottomMargin(0.002); pup.SetLogx(True); pup.SetTicks(1, 1); pup.Draw()
            cell.cd()
            pdn = ROOT.TPad(f"d27c_{ri}_{ci}", "", 0.0, 0.0, 1.0, sp)
            pdn.SetFillColor(0); pdn.SetLeftMargin(0.18 if ci == 0 else 0.14); pdn.SetRightMargin(0.03)
            pdn.SetTopMargin(0.002); pdn.SetBottomMargin(0.32 if is_b else 0.12); pdn.SetLogx(True); pdn.SetTicks(1, 1); pdn.Draw()

            tag = f"n1__{ttag}__{jk}"
            pup.cd()
            fu = ROOT.TH1D(f"fu27c_{ri}_{ci}", "", nb_all, edges_all)
            cis.style_frame(fu, "", "OO / pp" if ci == 0 else "", is_split_top=True)
            fu.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fu.SetMinimum(0.84); fu.SetMaximum(1.36); fu.Draw("AXIS")
            keep_c.extend(cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.84, 1.36))

            up_o = []
            for ok, _, col, mk_s, mk_r in oo_specs:
                gss, gps = make_win_curve(db[f"oopp_sub__{ok}__{tag}"], db[f"oopp_stat_sub__{ok}__{tag}"], db[f"oopp_syst_sub__{ok}__{tag}"], col, mk_s, 0.70, True)
                _, gpr = make_win_curve(db[f"oopp_raw__{ok}__{tag}"], db[f"oopp_stat_raw__{ok}__{tag}"], None, col, mk_r, 0.72, False, lstyle=2)
                up_o.append((gss, gps, gpr))
            for gss, _, _ in up_o: gss.Draw("2 SAME")
            for _, gps, gpr in up_o: gps.Draw("P E1 SAME"); gpr.Draw("P E1 SAME")
            keep_c.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.84, jlbl, size=0.068))
            keep_c.append(cis.draw_label(0.20 if ci == 0 else 0.16, 0.74, f"n = 1, {tlbl}", size=0.060))
            pup.RedrawAxis()

            pdn.cd()
            rlo, rhi = (0.91, 1.09) if ttag == "T0p5" else ((0.935, 1.065) if ttag == "T1p0" else (0.96, 1.04))
            fd = ROOT.TH1D(f"fd27c_{ri}_{ci}", "", nb_all, edges_all)
            cis.style_frame(fd, "#Deltar" if is_b else "", "Unsub./Sub." if ci == 0 else "", is_split_bot=True)
            if not is_b:
                fd.GetXaxis().SetLabelSize(0.0); fd.GetXaxis().SetTitleSize(0.0)
            fd.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX); fd.SetMinimum(rlo); fd.SetMaximum(rhi); fd.Draw("AXIS")
            keep_c.append(draw_pm2pct_band(cis.DR_MIN, cis.DR_MAX))
            keep_c.extend(cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi))
            _, gr_inv = make_win_curve(db[f"rat_sub_over_raw__{tag}"], db[f"stat_rat_sub_over_raw__{tag}"], None, ROOT.kBlack, 20, 0.68, False)
            gr_inv.Draw("P E1 SAME"); pdn.RedrawAxis()
            for gss, gps, gpr in up_o: keep_c.extend([gss, gps, gpr])
            keep_c.extend([cell, pup, pdn, fu, fd, gr_inv])

    cis.save_pdf(c27c, UPD_DIR, "27c_S6_Results_Backup_OOoverPp_ppMixedSubtracted_vs_ppUnsubtracted_AllJetBins.pdf")
    count += 1
    return count


# ==============================================================================
# 2) INDIVIDUAL SINGLE-PLOT PDFs IN figures/presentation_individual/
# ==============================================================================
def render_individual_pdfs(db: dict[str, np.ndarray], report: dict) -> int:
    for old in list(IND_DIR.glob("S5_*_Backup_ppMixedVsUnsubtracted_*.pdf")) + list(IND_DIR.glob("S6_*_Backup_OOoverPp_ppMixedVsUnsubtracted_*.pdf")):
        old.unlink()

    edges_all = array("d", cis.DELTA_R_EDGES)
    nb_all = len(edges_all) - 1
    s5_idx = 71
    s6_idx = 282
    count = 0

    # --- A. Individual Unfolded pp EEC: Mixed-Cone Subtracted vs Unsubtracted (n=1, 6 jet bins x 3 track cuts) ---
    for _, ttag, tlbl, _, _ in TRK_CUTS:
        rlo, rhi = (0.91, 1.10) if ttag == "T0p5" else ((0.93, 1.075) if ttag == "T1p0" else (0.955, 1.045))
        for jk, _, jtag, jlbl in JET_BINS_6:
            tag = f"n1__{ttag}__{jk}"
            gs_s, gp_s = make_win_curve(db[f"q_sub__{tag}"], db[f"stat_sub__{tag}"], db[f"syst_sub__{tag}"], ROOT.kAzure + 2, 20, 0.82, True)
            _, gp_r = make_win_curve(db[f"q_raw__{tag}"], db[f"stat_raw__{tag}"], None, ROOT.kRed + 1, 25, 0.84, False, lstyle=2)
            _, gr_d = make_win_curve(db[f"rat_raw_over_sub__{tag}"], db[f"stat_rat_raw_over_sub__{tag}"], None, ROOT.kRed + 1, 20, 0.80, False)

            c, pup, pdn = cis.make_split_canvas(f"c_inds5_pp_{s5_idx}", logx=True, logy_top=True)
            pup.cd()
            fru = ROOT.TH1D(f"fru_pp_{s5_idx}", "", nb_all, edges_all)
            cis.style_frame(fru, "", "EEC", is_split_top=True)
            fru.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            fru.SetMinimum(0.08); fru.SetMaximum(36.0); fru.Draw("AXIS")
            gs_s.Draw("2 SAME"); gp_s.Draw("P E1 SAME"); gp_r.Draw("P E1 SAME")

            rms_v = report["n1"][ttag][jk]["rms_raw_over_sub_pct"]
            t1 = cis.draw_label(0.19, 0.83, f"{jlbl}, |#eta_{{jet}}| < 1.6", size=0.041)
            t2 = cis.draw_label(0.19, 0.76, f"{tlbl}, n = 1 (RMS diff. = {rms_v:.2f}%)", size=0.039)
            leg = cis.make_legend(0.19, 0.07, 0.80, 0.31, tsize=0.039)
            leg.AddEntry(gp_s, "pp (mixed-cone subtracted)", "pl")
            leg.AddEntry(gp_r, "pp (unsubtracted)", "pl")
            sw = cis.make_syst_swatch(); leg.AddEntry(sw, "Tier-A syst. uncert.", "f")
            leg.Draw()
            cis.draw_cms_header(pup, "pp (5.36 TeV)", is_split_top=True)
            pup.RedrawAxis()

            pdn.cd()
            frd = ROOT.TH1D(f"frd_pp_{s5_idx}", "", nb_all, edges_all)
            cis.style_frame(frd, "#Deltar", "Unsub. / Sub.", is_split_bot=True)
            frd.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            frd.SetMinimum(rlo); frd.SetMaximum(rhi); frd.Draw("AXIS")
            bx = draw_pm2pct_band(cis.DR_MIN, cis.DR_MAX)
            ul = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)
            gr_d.Draw("P E1 SAME")
            pdn.RedrawAxis()

            cis.save_pdf(c, IND_DIR, f"S5_{s5_idx:02d}_Uncertainties_Backup_ppMixedVsUnsubtracted_Spectrum_{jtag}_n1_{ttag}.pdf")
            s5_idx += 1; count += 1

    # --- B. Individual Direct Ratio Overlays Across Track Thresholds (n=1 & n=2) ---
    for pw in (1, 2):
        j_list = JET_BINS_6 if pw == 1 else JET_BINS_5
        rlo, rhi = (0.94, 1.105) if pw == 1 else (0.955, 1.085)
        for jk, _, jtag, jlbl in j_list:
            c = cis.make_single_canvas(f"c_inds5_ppr_{s5_idx}", logx=True, logy=False)
            fr = ROOT.TH1D(f"fr_ppr_{s5_idx}", "", nb_all, edges_all)
            cis.style_frame(fr, "#Deltar", "Unfolded pp Ratio (Unsubtracted / Mixed-Subtracted)")
            fr.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            fr.SetMinimum(rlo); fr.SetMaximum(rhi); fr.Draw("AXIS")
            bx = draw_pm2pct_band(cis.DR_MIN, cis.DR_MAX)
            ul = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)

            leg = cis.make_legend(0.19, 0.56, 0.88, 0.78, tsize=0.034)
            grs = []
            for _, ttag, tlbl, tcol, tmk in TRK_CUTS:
                tag = f"n{pw}__{ttag}__{jk}"
                _, gr = make_win_curve(db[f"rat_raw_over_sub__{tag}"], db[f"stat_rat_raw_over_sub__{tag}"], None, tcol, tmk, 0.84, False)
                gr.Draw("P E1 SAME"); grs.append(gr)
                rv = report[f"n{pw}"][ttag][jk]["rms_raw_over_sub_pct"]
                leg.AddEntry(gr, f"{tlbl} (RMS = {rv:.2f}%)", "pl")
            sw_b = ROOT.TH1D(f"sw_ppr_{s5_idx}", "", 1, 0.0, 1.0)
            sw_b.SetFillColorAlpha(ROOT.kGray + 1, 0.20); sw_b.SetLineWidth(0)
            leg.AddEntry(sw_b, "#pm2% reference band", "f")
            t1 = cis.draw_label(0.19, 0.83, f"{jlbl}, |#eta_{{jet}}| < 1.6, n = {pw}", size=0.039)
            leg.Draw()
            cis.draw_cms_header(c, "pp (5.36 TeV)")
            c.RedrawAxis()

            cis.save_pdf(c, IND_DIR, f"S5_{s5_idx:02d}_Uncertainties_Backup_ppMixedVsUnsubtracted_RatioTrackPtOverlay_{jtag}_n{pw}.pdf")
            s5_idx += 1; count += 1

    # --- C. Individual OO / pp (0-100%/pp & 0-30%/pp) Comparison With pp Subtracted vs Unsubtracted ---
    oo_specs = [
        ("noCentSel", "OO 0-100% / pp", ROOT.kAzure + 2, 20, 24),
        ("C0-30",     "OO 0-30% / pp",  ROOT.kRed + 1,   21, 25),
    ]
    for _, ttag, tlbl, _, _ in TRK_CUTS:
        rlo, rhi = (0.91, 1.09) if ttag == "T0p5" else ((0.935, 1.065) if ttag == "T1p0" else (0.96, 1.04))
        for jk, _, jtag, jlbl in JET_BINS_6:
            tag = f"n1__{ttag}__{jk}"
            c, pup, pdn = cis.make_split_canvas(f"c_inds6_oopp_{s6_idx}", logx=True, logy_top=False)
            pup.cd()
            fru = ROOT.TH1D(f"fru_oopp_{s6_idx}", "", nb_all, edges_all)
            cis.style_frame(fru, "", "OO / pp", is_split_top=True)
            fru.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            fru.SetMinimum(0.84); fru.SetMaximum(1.40); fru.Draw("AXIS")
            ulu = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, 0.84, 1.40)

            leg = cis.make_legend(0.19, 0.50, 0.94, 0.77, tsize=0.032, ncols=2)
            up_o = []
            for ok, olbl, col, mk_s, mk_r in oo_specs:
                gss, gps = make_win_curve(db[f"oopp_sub__{ok}__{tag}"], db[f"oopp_stat_sub__{ok}__{tag}"], db[f"oopp_syst_sub__{ok}__{tag}"], col, mk_s, 0.80, True)
                _, gpr = make_win_curve(db[f"oopp_raw__{ok}__{tag}"], db[f"oopp_stat_raw__{ok}__{tag}"], None, col, mk_r, 0.82, False, lstyle=2)
                up_o.append((gss, gps, gpr, olbl))
            for gss, _, _, _ in up_o: gss.Draw("2 SAME")
            for _, gps, gpr, olbl in up_o:
                gps.Draw("P E1 SAME"); gpr.Draw("P E1 SAME")
                leg.AddEntry(gps, f"{olbl} (pp sub.)", "pl")
                leg.AddEntry(gpr, f"{olbl} (pp unsub.)", "pl")
            sw = cis.make_syst_swatch(); leg.AddEntry(sw, "Tier-A syst. uncert.", "f")
            t1 = cis.draw_label(0.19, 0.83, f"{jlbl}, |#eta_{{jet}}| < 1.6, {tlbl}, n = 1", size=0.038)
            leg.Draw()
            cis.draw_cms_header(pup, "OO and pp (5.36 TeV)", is_split_top=True)
            pup.RedrawAxis()

            pdn.cd()
            frd = ROOT.TH1D(f"frd_oopp_{s6_idx}", "", nb_all, edges_all)
            cis.style_frame(frd, "#Deltar", "Unsub. / Sub.", is_split_bot=True)
            frd.GetXaxis().SetRangeUser(cis.DR_MIN, cis.DR_MAX)
            frd.SetMinimum(rlo); frd.SetMaximum(rhi); frd.Draw("AXIS")
            bx = draw_pm2pct_band(cis.DR_MIN, cis.DR_MAX)
            uld = cis.draw_unity_and_grid(cis.DR_MIN, cis.DR_MAX, rlo, rhi)
            _, gr_inv = make_win_curve(db[f"rat_sub_over_raw__{tag}"], db[f"stat_rat_sub_over_raw__{tag}"], None, ROOT.kBlack, 20, 0.78, False)
            gr_inv.Draw("P E1 SAME")
            pdn.RedrawAxis()

            cis.save_pdf(c, IND_DIR, f"S6_{s6_idx:03d}_Results_Backup_OOoverPp_ppMixedVsUnsubtracted_{jtag}_n1_{ttag}.pdf")
            s6_idx += 1; count += 1

    return count


def main() -> None:
    preview_png = None
    if "--preview-png" in sys.argv:
        p_i = sys.argv.index("--preview-png")
        preview_png = Path(sys.argv[p_i + 1])

    cis.init_cms_internal_style()
    UPD_DIR.mkdir(parents=True, exist_ok=True)
    IND_DIR.mkdir(parents=True, exist_ok=True)

    base_npz = np.load(CACHE_DIR / "final_signoff_eta1p6_bundle.npz")
    db, report = compute_pp_mixed_vs_raw_bundle(base_npz)
    n_ov = render_overview_pdfs(db, report, preview_png=preview_png)
    n_in = render_individual_pdfs(db, report)
    print(f"[pp Mixed-Subtracted vs Unsubtracted PDFs complete] overview={n_ov}, individual={n_in}", flush=True)


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
