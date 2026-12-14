#!/usr/bin/env python3
"""Generate the new low-pT weighted MC track-pair efficiency tables & Figure 54 plots (PNG ONLY)
under figures/pairEfficiency/lowpt_weighted/, mirroring figures/pairEfficiency/:

  - Standard AN Figure 54 slice: 6.0 < pT,t < 8.0 GeV, 3.0 < pT,a < 4.0 GeV (T6A4 in 12-bin PT)
      * Figure54_trackPairEfficiency_Run3.png (6 panels: pp, OO 50-90, 30-50, 0-30, 90-100, 0-100%)
      * Figure54_trackPairEfficiency_Overlay_Run3.png
      * panels/Figure54_panel_*.png
      * tables/trackPairEfficiency_example_pt6to8_pt3to4.csv
  - New low-pT companion slice: 2.0 < pT,t < 3.0 GeV, 0.5 < pT,a < 1.0 GeV (T3A0 in 12-bin PT)
      * Figure54_trackPairEfficiency_LowPt_pt2to3_pt0p5to1_Run3.png
      * Figure54_trackPairEfficiency_LowPt_pt2to3_pt0p5to1_Overlay_Run3.png
      * panels/Figure54_LowPt_panel_*.png
      * tables/trackPairEfficiency_example_pt2to3_pt0p5to1.csv
  - Full CSV & augmented ROOT tables under figures/pairEfficiency/lowpt_weighted/tables/
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import os
from pathlib import Path
import shutil
import sys
import tempfile

import ROOT

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
ROOT.gStyle.SetOptStat(0)

REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
OUT_DIR = REPO / "figures" / "pairEfficiency" / "lowpt_weighted"
PANELS_DIR = OUT_DIR / "panels"
TABLES_DIR = OUT_DIR / "tables"
ARTIFACT_DIR = Path("/afs/cern.ch/user/j/jvelazqu/.gemini/antigravity/brain/302b69d3-f1c3-4496-9226-02c0d3f785db")

OO_ROOT = REPO / "projected" / "pairEfficiency" / "trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root"
PP_ROOT = REPO / "projected" / "pairEfficiency" / "trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root"
OO_JSON = REPO / "projected" / "pairEfficiency" / "pair_counts_OO_lowpt05_merged.json.gz"
PP_JSON = REPO / "projected" / "pairEfficiency" / "pair_counts_pp_lowpt05_merged.json.gz"

PT_EDGES = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 20.0, 50.0, 100.0, 500.0]


def compute_oo_integrated_slice(oo_doc: dict, t_idx: int, a_idx: int, min_pairs: int = 10) -> dict[int, tuple[float, int]]:
    """Compute exact 0-100% integrated OO normalized reco/gen directly from raw merged counts."""
    indep_rows = [
        r for r in oo_doc["jet_independent_map"]
        if r["key"][0] == "OO" and r["key"][3] == t_idx and r["key"][4] == a_idx
    ]
    # Control sums (one per activity bin 0..3)
    seen_act = set()
    ctrl_single = ctrl_gen = 0.0
    ctrl_gp = ctrl_rp = 0
    ctrl_unsupp = 0
    for r in indep_rows:
        act = r["key"][2]
        if act in seen_act:
            continue
        seen_act.add(act)
        c = r["control"]
        ctrl_single += c["single"]
        ctrl_gen += c["gen"]
        ctrl_gp += c["gen_pairs"]
        ctrl_rp += c["reco_pairs"]
        ctrl_unsupp += c["unsupported_single_pairs"]
    alpha_100 = (ctrl_single / ctrl_gen) if (ctrl_gen > 0 and ctrl_unsupp == 0) else 0.0

    bins = {}
    for dr_b in range(32):
        brows = [r for r in indep_rows if r["key"][5] == dr_b]
        s_sum = sum(r["single"] for r in brows)
        g_sum = sum(r["gen"] for r in brows)
        gp = sum(r["gen_pairs"] for r in brows)
        rp = sum(r["reco_pairs"] for r in brows)
        uns = sum(r["unsupported_single_pairs"] for r in brows)
        val = (s_sum / (alpha_100 * g_sum)) if (alpha_100 > 0 and g_sum > 0) else 0.0
        supp = int(uns == 0 and ctrl_unsupp == 0 and gp >= min_pairs and rp >= min_pairs and ctrl_gp >= min_pairs and ctrl_rp >= min_pairs and val > 0 and math.isfinite(val))
        bins[dr_b] = (val, supp)
    return bins


def export_full_csv(root_path: Path, system: str, out_csv: Path) -> int:
    f = ROOT.TFile.Open(str(root_path), "READ")
    cent_names = [("C0", "0-30%"), ("C1", "30-50%"), ("C2", "50-90%"), ("C3", "90-100%")] if system == "OO" else [("C0", "inclusive")]
    rows = []
    for ctag, clabel in cent_names:
        for t in range(len(PT_EDGES) - 1):
            for a in range(t + 1):
                h = f.Get(f"trackPairEfficiencyCorrection_{ctag}T{t}A{a}")
                m = f.Get(f"trackPairEfficiencyCorrection_{ctag}T{t}A{a}_valid")
                if not h:
                    continue
                for b in range(1, h.GetNbinsX() + 1):
                    val = h.GetBinContent(b)
                    valid = int(m.GetBinContent(b) > 0 and math.isfinite(val) and val > 0) if m else 0
                    rows.append({
                        "system": system,
                        "centrality": clabel,
                        "trigger_pt_low": PT_EDGES[t],
                        "trigger_pt_high": PT_EDGES[t + 1],
                        "assoc_pt_low": PT_EDGES[a],
                        "assoc_pt_high": PT_EDGES[a + 1],
                        "dr_bin": b,
                        "delta_r_low": h.GetBinLowEdge(b),
                        "delta_r_high": h.GetBinLowEdge(b) + h.GetBinWidth(b),
                        "delta_r_center": h.GetBinCenter(b),
                        "efficiency": val if valid else "",
                        "correction": (1.0 / val) if (valid and val > 0) else "",
                        "supported": valid,
                    })
    f.Close()
    with out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return len(rows)


def style_axis(h: ROOT.TH1) -> None:
    h.SetStats(False)
    h.SetTitle("")
    h.GetXaxis().SetTitle("#DeltaR")
    h.GetYaxis().SetTitle("Reco yield / Gen yield")
    h.GetXaxis().CenterTitle(True); h.GetYaxis().CenterTitle(True)
    h.GetXaxis().SetTitleFont(42); h.GetYaxis().SetTitleFont(42)
    h.GetXaxis().SetLabelFont(42); h.GetYaxis().SetLabelFont(42)
    h.GetXaxis().SetTitleSize(0.052); h.GetYaxis().SetTitleSize(0.052)
    h.GetXaxis().SetLabelSize(0.044); h.GetYaxis().SetLabelSize(0.044)
    h.GetXaxis().SetTitleOffset(1.10); h.GetYaxis().SetTitleOffset(1.25)
    h.GetXaxis().SetRangeUser(0.004, 0.8)
    h.SetMinimum(0.4); h.SetMaximum(1.6)


def produce_slice_suite(
    f_pp: ROOT.TFile,
    f_oo: ROOT.TFile,
    oo_doc: dict,
    t_idx: int,
    a_idx: int,
    pt_t_label: str,
    pt_a_label: str,
    csv_name: str,
    combo_name: str,
    overlay_name: str,
    panel_prefix: str,
) -> tuple[list[str], dict[int, tuple[float, int]]]:
    oo_100 = compute_oo_integrated_slice(oo_doc, t_idx, a_idx, min_pairs=10)
    h_pp = f_pp.Get(f"trackPairEfficiencyCorrection_C0T{t_idx}A{a_idx}")
    m_pp = f_pp.Get(f"trackPairEfficiencyCorrection_C0T{t_idx}A{a_idx}_valid")
    oo_keys = [
        ("OO_C50_90", f"trackPairEfficiencyCorrection_C2T{t_idx}A{a_idx}"),
        ("OO_C30_50", f"trackPairEfficiencyCorrection_C1T{t_idx}A{a_idx}"),
        ("OO_C0_30",  f"trackPairEfficiencyCorrection_C0T{t_idx}A{a_idx}"),
        ("OO_C90_100", f"trackPairEfficiencyCorrection_C3T{t_idx}A{a_idx}"),
    ]
    h_oos = [(name, f_oo.Get(k), f_oo.Get(k + "_valid")) for name, k in oo_keys]

    rows = []
    panel_defs = [
        ("pp",         "pp",                  "pp",                    ROOT.TGraphErrors()),
        ("OO_C50_90",  "Centrality: 50-90%",  "OO Cent: 50#minus90%",  ROOT.TGraphErrors()),
        ("OO_C30_50",  "Centrality: 30-50%",  "OO Cent: 30#minus50%",  ROOT.TGraphErrors()),
        ("OO_C0_30",   "Centrality: 0-30%",   "OO Cent: 0#minus30%",   ROOT.TGraphErrors()),
        ("OO_C90_100", "Centrality: 90-100%", "OO Cent: 90#minus100%", ROOT.TGraphErrors()),
        ("OO_C0_100",  "Centrality: 0-100%",  "OO Cent: 0#minus100%",  ROOT.TGraphErrors()),
    ]
    for pid, _, _, g in panel_defs:
        g.SetName(f"g_{panel_prefix}_{pid}")
        g.SetLineColor(ROOT.kBlue); g.SetMarkerColor(ROOT.kBlue)
        g.SetMarkerStyle(20); g.SetMarkerSize(0.85); g.SetLineWidth(1)

    for b in range(1, h_pp.GetNbinsX() + 1):
        dr_lo = h_pp.GetBinLowEdge(b)
        dr_w = h_pp.GetBinWidth(b)
        dr_hi = dr_lo + dr_w
        dr_c = h_pp.GetBinCenter(b)
        dx = 0.5 * dr_w

        v_pp = h_pp.GetBinContent(b)
        s_pp = int(m_pp.GetBinContent(b) > 0 and math.isfinite(v_pp) and v_pp > 0)
        row = {
            "dr_bin": b, "delta_r_low": dr_lo, "delta_r_high": dr_hi,
            "delta_r_center": dr_c, "delta_r_width": dr_w,
            "pp_ratio": v_pp if s_pp else "", "pp_supported": s_pp,
        }
        vals_supp = [(v_pp, s_pp)]
        for name, ho, mo in h_oos:
            vo = ho.GetBinContent(b) if ho else 0.0
            so = int(mo.GetBinContent(b) > 0 and math.isfinite(vo) and vo > 0) if mo else 0
            row[f"{name}_ratio"] = vo if so else ""
            row[f"{name}_supported"] = so
            vals_supp.append((vo, so))
        v100, s100 = oo_100.get(b - 1, (0.0, 0))
        row["OO_C0_100_ratio"] = v100 if s100 else ""
        row["OO_C0_100_supported"] = s100
        vals_supp.append((v100, s100))
        rows.append(row)

        if dr_c > 0.001:
            for idx_p, (val, supp) in enumerate(vals_supp):
                if supp > 0 and math.isfinite(val) and val > 0:
                    g = panel_defs[idx_p][3]
                    pt_i = g.GetN()
                    g.SetPoint(pt_i, dr_c, val)
                    g.SetPointError(pt_i, dx, 0.0)

    csv_path = TABLES_DIR / csv_name
    with csv_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    saved = []
    unity = ROOT.TLine(0.004, 1.0, 0.8, 1.0)
    unity.SetLineStyle(2); unity.SetLineColor(ROOT.kBlack); unity.SetLineWidth(1)

    # 1. Individual panels
    for i, (pid, title, _, g) in enumerate(panel_defs):
        c = ROOT.TCanvas(f"c_{panel_prefix}_{pid}", title, 700, 650)
        c.SetLeftMargin(0.15); c.SetRightMargin(0.05); c.SetTopMargin(0.06); c.SetBottomMargin(0.13)
        c.SetLogx(True); c.SetTicks(1, 1)
        frame = ROOT.TH1D(f"fr_{panel_prefix}_{pid}", "", 100, 0.004, 0.8)
        style_axis(frame); frame.DrawCopy("AXIS"); unity.DrawClone("SAME"); g.Draw("P SAME")
        tex = ROOT.TLatex(); tex.SetNDC(); tex.SetTextFont(62); tex.SetTextSize(0.038)
        tex.DrawLatex(0.20, 0.88, "Pythia pp 5.36 TeV (w_{gen})" if pid == "pp" else "Pythia+Hijing OO 5.36 TeV (w_{gen})")
        tex.SetTextSize(0.036)
        if pid != "pp": tex.DrawLatex(0.20, 0.82, title)
        y1, y2 = (0.76, 0.70) if pid != "pp" else (0.82, 0.76)
        tex.SetTextSize(0.034); tex.DrawLatex(0.20, y1, pt_t_label); tex.DrawLatex(0.20, y2, pt_a_label)
        leg = ROOT.TLegend(0.19, y2 - 0.08, 0.48, y2 - 0.02); leg.SetBorderSize(0); leg.SetFillStyle(0)
        leg.SetTextFont(62); leg.SetTextSize(0.034); leg.AddEntry(g, "Yield ratio", "lp"); leg.DrawClone()
        out_p = PANELS_DIR / f"{panel_prefix}_panel_{pid}.png"
        c.SaveAs(str(out_p)); saved.append(str(out_p))

    # 2. Combined 6-panel canvas
    c_combo = ROOT.TCanvas(f"cCombo_{panel_prefix}", "Figure 54", 1300, 800)
    coords = [
        (0.02, 0.50, 0.34, 0.96), (0.35, 0.50, 0.67, 0.96), (0.68, 0.50, 1.00, 0.96),
        (0.02, 0.04, 0.34, 0.50), (0.35, 0.04, 0.67, 0.50), (0.68, 0.04, 1.00, 0.50),
    ]
    keep = []
    for i, (pid, title, _, g) in enumerate(panel_defs):
        c_combo.cd()
        pad = ROOT.TPad(f"pad_{panel_prefix}_{i}", "", *coords[i])
        pad.SetLeftMargin(0.17); pad.SetRightMargin(0.05); pad.SetTopMargin(0.07); pad.SetBottomMargin(0.15)
        pad.SetLogx(True); pad.SetTicks(1, 1); pad.Draw(); pad.cd(); keep.append(pad)
        fr = ROOT.TH1D(f"frc_{panel_prefix}_{i}", "", 100, 0.004, 0.8)
        style_axis(fr)
        fr.GetXaxis().SetTitleSize(0.055); fr.GetYaxis().SetTitleSize(0.055)
        fr.GetXaxis().SetLabelSize(0.048); fr.GetYaxis().SetLabelSize(0.048)
        fr.GetXaxis().SetTitleOffset(1.05); fr.GetYaxis().SetTitleOffset(1.20)
        fr.DrawCopy("AXIS"); unity.DrawClone("SAME"); g.Draw("P SAME")
        tex = ROOT.TLatex(); tex.SetNDC(); tex.SetTextFont(62); tex.SetTextSize(0.043)
        tex.DrawLatex(0.21, 0.87, "Pythia pp 5.36 TeV" if pid == "pp" else "Pythia+Hijing OO 5.36 TeV")
        if pid != "pp": tex.DrawLatex(0.21, 0.80, title)
        y1, y2 = (0.73, 0.66) if pid != "pp" else (0.80, 0.73)
        tex.SetTextSize(0.039); tex.DrawLatex(0.21, y1, pt_t_label); tex.DrawLatex(0.21, y2, pt_a_label)
        leg = ROOT.TLegend(0.20, y2 - 0.09, 0.55, y2 - 0.02); leg.SetBorderSize(0); leg.SetFillStyle(0)
        leg.SetTextFont(62); leg.SetTextSize(0.039); leg.AddEntry(g, "Yield ratio", "lp"); leg.DrawClone()
        keep.extend([fr, tex, leg])

    c_combo.cd()
    hdr = ROOT.TLatex(); hdr.SetNDC(); hdr.SetTextFont(62); hdr.SetTextSize(0.025)
    hdr.DrawLatex(0.04, 0.975, "Pythia pp 5.36 TeV / Pythia+Hijing OO 5.36 TeV (w_{gen}-weighted, p_{T,trk} > 0.5 GeV)")
    hdr.DrawLatex(0.62, 0.975, "Nominal track-pair efficiency")
    out_combo = OUT_DIR / combo_name
    c_combo.SaveAs(str(out_combo)); saved.append(str(out_combo))

    # 3. Overlay canvas
    c_ov = ROOT.TCanvas(f"cOv_{panel_prefix}", "Overlay", 850, 750)
    c_ov.SetLeftMargin(0.14); c_ov.SetRightMargin(0.05); c_ov.SetTopMargin(0.07); c_ov.SetBottomMargin(0.12)
    c_ov.SetLogx(True); c_ov.SetTicks(1, 1)
    fr_ov = ROOT.TH1D(f"frov_{panel_prefix}", "", 100, 0.004, 0.8)
    style_axis(fr_ov); fr_ov.DrawCopy("AXIS"); unity.DrawClone("SAME")
    ov_colors = [ROOT.kBlack, ROOT.kBlue + 1, ROOT.kRed + 1, ROOT.kGreen + 2, ROOT.kMagenta + 2, ROOT.kAzure + 7]
    ov_markers = [20, 21, 22, 33, 34, 29]
    leg_ov = ROOT.TLegend(0.46, 0.56, 0.92, 0.91); leg_ov.SetBorderSize(0); leg_ov.SetFillStyle(0)
    leg_ov.SetTextFont(42); leg_ov.SetTextSize(0.030)
    leg_ov.AddEntry(ROOT.nullptr, pt_t_label, ""); leg_ov.AddEntry(ROOT.nullptr, pt_a_label, "")
    ov_keep = []
    for i, (_, _, slabel, g) in enumerate(panel_defs):
        gc = g.Clone(f"gov_{panel_prefix}_{i}"); ov_keep.append(gc)
        gc.SetLineColor(ov_colors[i]); gc.SetMarkerColor(ov_colors[i])
        gc.SetMarkerStyle(ov_markers[i]); gc.SetMarkerSize(0.95); gc.Draw("P SAME")
        leg_ov.AddEntry(gc, slabel, "lp")
    leg_ov.DrawClone()
    to = ROOT.TLatex(); to.SetNDC(); to.SetTextFont(62); to.SetTextSize(0.031)
    to.DrawLatex(0.14, 0.945, "Pythia pp 5.36 TeV & Pythia+Hijing OO 5.36 TeV (w_{gen}, low-p_{T} binning)")
    out_ov = OUT_DIR / overlay_name
    c_ov.SaveAs(str(out_ov)); saved.append(str(out_ov))
    return saved, oo_100


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    PANELS_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)

    with gzip.open(OO_JSON, "rt") as gz:
        oo_doc = json.load(gz)

    f_pp = ROOT.TFile.Open(str(PP_ROOT), "READ")
    f_oo = ROOT.TFile.Open(str(OO_ROOT), "READ")
    if not f_pp or f_pp.IsZombie() or not f_oo or f_oo.IsZombie():
        raise RuntimeError("Missing merged OO or pp pair-efficiency ROOT tables")

    saved = []
    # 1. Standard Figure 54 slice: 6.0 < pT,t < 8.0, 3.0 < pT,a < 4.0 GeV -> T6A4
    s_std, oo100_std = produce_slice_suite(
        f_pp, f_oo, oo_doc, 6, 4,
        "6.0 < p_{T,t} < 8.0 GeV", "3.0 < p_{T,a} < 4.0 GeV",
        "trackPairEfficiency_example_pt6to8_pt3to4.csv",
        "Figure54_trackPairEfficiency_Run3.png",
        "Figure54_trackPairEfficiency_Overlay_Run3.png",
        "Figure54",
    )
    saved.extend(s_std)

    # 2. Low-pT companion slice: 2.0 < pT,t < 3.0, 0.5 < pT,a < 1.0 GeV -> T3A0
    s_low, oo100_low = produce_slice_suite(
        f_pp, f_oo, oo_doc, 3, 0,
        "2.0 < p_{T,t} < 3.0 GeV", "0.5 < p_{T,a} < 1.0 GeV",
        "trackPairEfficiency_example_pt2to3_pt0p5to1.csv",
        "Figure54_trackPairEfficiency_LowPt_pt2to3_pt0p5to1_Run3.png",
        "Figure54_trackPairEfficiency_LowPt_pt2to3_pt0p5to1_Overlay_Run3.png",
        "Figure54_LowPt",
    )
    saved.extend(s_low)
    f_pp.Close(); f_oo.Close()

    # Export full CSV tables + copy ROOT payloads with CIntegrated slices
    n_oo_csv = export_full_csv(OO_ROOT, "OO", TABLES_DIR / "trackPairEfficiency_OO_Nominal_lowpt05.csv")
    n_pp_csv = export_full_csv(PP_ROOT, "pp", TABLES_DIR / "trackPairEfficiency_pp_Nominal_lowpt05.csv")
    shutil.copy2(PP_ROOT, TABLES_DIR / "trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root")
    oo_copy = TABLES_DIR / "trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root"
    with tempfile.TemporaryDirectory(prefix="oo_pair_upd_") as tmpdir:
        local_oo = Path(tmpdir) / oo_copy.name
        shutil.copy2(OO_ROOT, local_oo)
        f_upd = ROOT.TFile.Open(str(local_oo), "UPDATE")
        if not f_upd or f_upd.IsZombie() or f_upd.TestBit(ROOT.TFile.kRecovered):
            raise RuntimeError(f"Failed to open local OO table copy for update: {local_oo}")
        for tag, bins_map in (("T6A4", oo100_std), ("T3A0", oo100_low)):
            href = f_upd.Get(f"trackPairEfficiencyCorrection_C0{tag}")
            h100 = href.Clone(f"trackPairEfficiencyCorrection_CIntegrated{tag}"); h100.Reset()
            m100 = href.Clone(f"trackPairEfficiencyCorrection_CIntegrated{tag}_valid"); m100.Reset()
            for b in range(1, h100.GetNbinsX() + 1):
                v, s = bins_map.get(b - 1, (0.0, 0))
                h100.SetBinContent(b, v if s else float("nan")); h100.SetBinError(b, 0.0)
                m100.SetBinContent(b, 1.0 if s else 0.0)
            f_upd.cd()
            h100.Write(h100.GetName(), ROOT.TObject.kOverwrite)
            m100.Write(m100.GetName(), ROOT.TObject.kOverwrite)
        f_upd.Close()
        shutil.copy2(local_oo, oo_copy)

    # Copy key summary PNGs to artifact directory
    for name in (
        "Figure54_trackPairEfficiency_Run3.png",
        "Figure54_trackPairEfficiency_Overlay_Run3.png",
        "Figure54_trackPairEfficiency_LowPt_pt2to3_pt0p5to1_Run3.png",
        "Figure54_trackPairEfficiency_LowPt_pt2to3_pt0p5to1_Overlay_Run3.png",
    ):
        src = OUT_DIR / name
        if src.is_file():
            shutil.copy2(src, ARTIFACT_DIR / f"lowpt_weighted_{name}")

    summary = {"n_pngs": len(saved), "oo_csv_rows": n_oo_csv, "pp_csv_rows": n_pp_csv, "pngs": saved}
    (OUT_DIR / "pair_efficiency_suite_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({"n_pngs": len(saved), "oo_csv_rows": n_oo_csv, "pp_csv_rows": n_pp_csv, "out_dir": str(OUT_DIR)}, indent=2))


if __name__ == "__main__":
    main()
    sys.stdout.flush()
    os._exit(0)
