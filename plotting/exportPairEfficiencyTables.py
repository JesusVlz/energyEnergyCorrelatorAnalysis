#!/usr/bin/env python3
"""Export track pair efficiency tables to CSV and organized ROOT files.

Exports full tables and the specific AN Fig 54 example slice (6 < pt,t < 8 GeV, 3 < pt,a < 4 GeV)
for pp, individual Oxygen-Oxygen (OO) centrality bins, and the integrated 0-100% centrality.
"""
import csv
import math
from pathlib import Path
import ROOT

ROOT.gROOT.SetBatch(True)

OUT_DIR = Path("figures/pairEfficiency")
TABLES_DIR = OUT_DIR / "tables"
TABLES_DIR.mkdir(parents=True, exist_ok=True)

PP_FILE = "trackCorrectionTables/pp2024/pair/20261116/Nominal/trackPairEfficiencyCorrection_pp_run3-an751-v6-32dr-lowpt.root"
OO_FILE = "figures/OOMC/tracking_pair_efficiency/Nominal/tables/trackPairEfficiencyCorrection_OO_run3-an751-v6-32dr-lowpt.root"
OO_CELLS_CSV = "figures/OOMC/tracking_pair_efficiency/Nominal/tables/all_table_cells.csv"

f_pp = ROOT.TFile.Open(PP_FILE, "READ")
f_oo = ROOT.TFile.Open(OO_FILE, "READ")

# 1. Compute 0-100% integrated OO slice for T3A1 (6 < pt,t < 8, 3 < pt,a < 4 GeV)
with open(OO_CELLS_CSV) as f:
    reader = csv.DictReader(f)
    oo_rows = [r for r in reader if r["jet_bin"] == "independent" and float(r["pt_high_low"]) == 6.0 and float(r["pt_low_low"]) == 3.0]

control_single_tot = sum(float(r["control_single"]) for r in oo_rows if int(r["dr_bin"]) == 0)
control_gen_tot = sum(float(r["control_gen"]) for r in oo_rows if int(r["dr_bin"]) == 0)
alpha_100 = control_single_tot / control_gen_tot if control_gen_tot > 0 else 1.0

oo_100_bins = {}
for b in range(32):
    b_rows = [r for r in oo_rows if int(r["dr_bin"]) == b]
    reco_single_sum = sum(float(r["reco_single"]) for r in b_rows)
    gen_sum = sum(float(r["gen"]) for r in b_rows)
    gen_pairs_tot = sum(float(r["gen_pairs"]) for r in b_rows)
    reco_pairs_tot = sum(float(r["reco_pairs"]) for r in b_rows)
    val = (reco_single_sum / (alpha_100 * gen_sum)) if gen_sum > 0 else 0
    supported = int(gen_pairs_tot >= 10 and reco_pairs_tot >= 10 and val > 0)
    oo_100_bins[b] = (val, supported)

# 2. Export example slice (T3A1)
example_rows = []
h_pp = f_pp.Get("trackPairEfficiencyCorrection_C0T3A1")
m_pp = f_pp.Get("trackPairEfficiencyCorrection_C0T3A1_valid")

oo_keys = [
    ("OO_C50_90", "trackPairEfficiencyCorrection_C2T3A1", "trackPairEfficiencyCorrection_C2T3A1_valid"),
    ("OO_C30_50", "trackPairEfficiencyCorrection_C1T3A1", "trackPairEfficiencyCorrection_C1T3A1_valid"),
    ("OO_C0_30",  "trackPairEfficiencyCorrection_C0T3A1", "trackPairEfficiencyCorrection_C0T3A1_valid"),
    ("OO_C90_100","trackPairEfficiencyCorrection_C3T3A1", "trackPairEfficiencyCorrection_C3T3A1_valid")
]

h_oos = [(name, f_oo.Get(k), f_oo.Get(m)) for name, k, m in oo_keys]

for b in range(1, h_pp.GetNbinsX() + 1):
    dr_low = h_pp.GetBinLowEdge(b)
    dr_high = dr_low + h_pp.GetBinWidth(b)
    dr_center = h_pp.GetBinCenter(b)
    dr_width = h_pp.GetBinWidth(b)
    
    val_pp = h_pp.GetBinContent(b)
    val_pp_valid = int(m_pp.GetBinContent(b) > 0 and math.isfinite(val_pp) and val_pp > 0)
    
    row = {
        "dr_bin": b,
        "delta_r_low": dr_low,
        "delta_r_high": dr_high,
        "delta_r_center": dr_center,
        "delta_r_width": dr_width,
        "pp_ratio": val_pp if val_pp_valid else "",
        "pp_supported": val_pp_valid
    }
    
    for name, h_oo, m_oo in h_oos:
        val_oo = h_oo.GetBinContent(b) if h_oo else 0
        valid_oo = int(m_oo.GetBinContent(b) > 0 and math.isfinite(val_oo) and val_oo > 0) if m_oo else 0
        row[f"{name}_ratio"] = val_oo if valid_oo else ""
        row[f"{name}_supported"] = valid_oo
        
    val_100, supp_100 = oo_100_bins.get(b - 1, (0, 0))
    row["OO_C0_100_ratio"] = val_100 if supp_100 else ""
    row["OO_C0_100_supported"] = supp_100
        
    example_rows.append(row)

example_csv_path = TABLES_DIR / "trackPairEfficiency_example_pt6to8_pt3to4.csv"
with open(example_csv_path, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(example_rows[0].keys()))
    writer.writeheader()
    writer.writerows(example_rows)
print(f"Wrote example slice table: {example_csv_path}")

# 3. Export full PP table to CSV
pt_edges = [2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 20.0, 50.0, 100.0, 500.0]
pp_rows = []
for t in range(len(pt_edges) - 1):
    for a in range(t + 1):
        hist_name = f"trackPairEfficiencyCorrection_C0T{t}A{a}"
        mask_name = f"trackPairEfficiencyCorrection_C0T{t}A{a}_valid"
        h = f_pp.Get(hist_name)
        m = f_pp.Get(mask_name)
        if not h:
            continue
        for b in range(1, h.GetNbinsX() + 1):
            val = h.GetBinContent(b)
            valid = int(m.GetBinContent(b) > 0 and math.isfinite(val) and val > 0) if m else 0
            pp_rows.append({
                "system": "pp",
                "centrality": "inclusive",
                "trigger_pt_low": pt_edges[t],
                "trigger_pt_high": pt_edges[t+1],
                "assoc_pt_low": pt_edges[a],
                "assoc_pt_high": pt_edges[a+1],
                "dr_bin": b,
                "delta_r_low": h.GetBinLowEdge(b),
                "delta_r_high": h.GetBinLowEdge(b) + h.GetBinWidth(b),
                "delta_r_center": h.GetBinCenter(b),
                "efficiency": val if valid else "",
                "correction": (1.0 / val) if (valid and val > 0) else "",
                "supported": valid
            })

pp_csv_path = TABLES_DIR / "trackPairEfficiency_pp_Nominal.csv"
with open(pp_csv_path, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=list(pp_rows[0].keys()))
    writer.writeheader()
    writer.writerows(pp_rows)
print(f"Wrote full pp table ({len(pp_rows)} cells): {pp_csv_path}")

# 4. Copy and augment ROOT payloads
import shutil
shutil.copy(PP_FILE, TABLES_DIR / "trackPairEfficiencyCorrection_pp_Nominal.root")
shutil.copy(OO_FILE, TABLES_DIR / "trackPairEfficiencyCorrection_OO_Nominal.root")

# Augment OO ROOT file with 0-100% histogram
f_oo_target = ROOT.TFile.Open(str(TABLES_DIR / "trackPairEfficiencyCorrection_OO_Nominal.root"), "UPDATE")
h_oo_ref = f_oo_target.Get("trackPairEfficiencyCorrection_C0T3A1")
h_100 = h_oo_ref.Clone("trackPairEfficiencyCorrection_CIntegratedT3A1")
h_100.Reset()
h_100_valid = h_oo_ref.Clone("trackPairEfficiencyCorrection_CIntegratedT3A1_valid")
h_100_valid.Reset()

for b in range(1, h_100.GetNbinsX() + 1):
    val_100, supp_100 = oo_100_bins.get(b - 1, (0, 0))
    if supp_100:
        h_100.SetBinContent(b, val_100)
        h_100.SetBinError(b, 0.0)
        h_100_valid.SetBinContent(b, 1.0)
    else:
        h_100.SetBinContent(b, 0.0)
        h_100_valid.SetBinContent(b, 0.0)

f_oo_target.cd()
h_100.Write("trackPairEfficiencyCorrection_CIntegratedT3A1", ROOT.TObject.kOverwrite)
h_100_valid.Write("trackPairEfficiencyCorrection_CIntegratedT3A1_valid", ROOT.TObject.kOverwrite)
f_oo_target.Close()
print(f"Augmented OO Nominal ROOT table with CIntegratedT3A1 in {TABLES_DIR}")
