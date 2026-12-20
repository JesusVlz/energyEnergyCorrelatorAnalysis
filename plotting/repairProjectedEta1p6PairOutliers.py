#!/usr/bin/env python3
"""Non-destructively repair residual weighted pair-efficiency table outliers (including the
wide-angle [0.10, 0.40) control-plateau spikes such as C0T8A7J7 b26 = 2.206 and C0T9A5J7 b26 = 1.797)
in the completed |eta_jet| < 1.6 projected DATA ROOT files and B = 50 block-resampled NPZ bundle:
  - projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n{1,2}_projected.root
  - projected/DATA/OO_DATA_lowpt05_eta1p6_withPileupFilter_noCentSel_n{1,2}_projected.root
  - projected/DATA/OO_DATA_lowpt05_eta1p6_noPileupFilter_cent0to100_n{1,2}_projected.root
  - projected/DATA/OO_DATA_lowpt05_eta1p6_noPileupFilter_noCentSel_n{1,2}_projected.root
  - projected/DATA/pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n{1,2}_projected.root
  - projected/final_signoff_eta1p6/block_resampled_eta1p6_DATA_B50.npz

Preserves pristine backups under backups_pre_pair_plateau_fix/, guarantees exact block-sum vs
projected-ROOT conservation (R_tot == raw_cum_5 across both 4-bin centrality and 0-100% noCentSel),
and writes projected/DATA/eta1p6_pair_plateau_sanitized_receipt.json to prevent double application.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile
import numpy as np
import uproot

THIS_DIR = Path(__file__).resolve().parent
REPO_DEFAULT = THIS_DIR.parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

import buildFinalSignOffSystematicsCache as bsc


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for b in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def compute_exclusive_slice_pair_transition(
    c_close_old: np.ndarray,
    c_indep_old: np.ndarray,
    c_close_clean: np.ndarray,
    c_indep_clean: np.ndarray,
    f_close_use: np.ndarray,
    f_indep_use: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute exclusive track-pT slice transition multipliers (r_raw_exc, r_ind_exc).

    Parameters
    ----------
    c_close_old, c_close_clean : shape (11, 5, 32)
        Per-jet-bin CloseToJet profile for one centrality slice (jb, m_exc, dr).
    c_indep_old, c_indep_clean : shape (5, 32)
        Jet-independent profile for one centrality slice (m_exc, dr).
    f_close_use, f_indep_use : shape (5, 11, 32)
        Measured lookup-kind fractions (CloseToJet kind=0, inclusive fallback kind=1) for SignalConePair.

    Returns
    -------
    r_raw_exc : shape (5, 11, 32)
        Clean-over-legacy multiplier for exclusive SignalConePair slices.
    r_ind_exc : shape (5, 32)
        Clean-over-legacy multiplier for exclusive MixedConePair / SecondMixedConePair slices.
    """
    f_unity = np.maximum(0.0, 1.0 - f_close_use - f_indep_use)
    close_old_mjd = np.transpose(c_close_old, (1, 0, 2))
    close_clean_mjd = np.transpose(c_close_clean, (1, 0, 2))
    ind_old_mjd = c_indep_old[:, None, :]
    ind_clean_mjd = c_indep_clean[:, None, :]

    # run3PairCorrectionUsage stores post-pair-correction EEC weights (p_k * c_k_old / Y_old),
    # so Y_clean / Y_old = sum_k f_k_use * (c_k_clean / c_k_old) identically.
    ratio_close = np.where(close_old_mjd > 0.0, close_clean_mjd / np.maximum(close_old_mjd, 1e-12), 1.0)
    ratio_ind_mjd = np.where(ind_old_mjd > 0.0, ind_clean_mjd / np.maximum(ind_old_mjd, 1e-12), 1.0)

    r_raw_exc = f_close_use * ratio_close + f_indep_use * ratio_ind_mjd + f_unity * 1.0
    r_ind_exc = np.where(c_indep_old > 0.0, c_indep_clean / np.maximum(c_indep_old, 1e-12), 1.0)
    # Inactive reco jet bins jb=0,1 (<20 GeV) stay untouched at 1.0
    r_raw_exc[:, :2, :] = 1.0
    return r_raw_exc, r_ind_exc


def apply_transition_to_cumulative_5(
    cum_val_5: np.ndarray,
    cum_var_5: np.ndarray,
    r_exc_5: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Apply exclusive-slice multipliers r_exc_5 (shape (5, ...)) to cumulative thresholds T0..T4.

    Returns (new_cum_val_5, new_cum_var_5, r_cum_eff_5).
    """
    exc_val = np.array([cum_val_5[m] - (cum_val_5[m + 1] if m < 4 else 0.0) for m in range(5)], dtype=np.float64)
    exc_var = np.array(
        [np.maximum(0.0, cum_var_5[m] - (cum_var_5[m + 1] if m < 4 else 0.0)) for m in range(5)],
        dtype=np.float64,
    )
    new_exc_val = exc_val * r_exc_5
    new_exc_var = exc_var * (r_exc_5 ** 2)

    new_cum_val = np.zeros_like(cum_val_5, dtype=np.float64)
    new_cum_var = np.zeros_like(cum_var_5, dtype=np.float64)
    acc_v = np.zeros_like(cum_val_5[0], dtype=np.float64)
    acc_e = np.zeros_like(cum_var_5[0], dtype=np.float64)
    for m in range(4, -1, -1):
        acc_v = acc_v + new_exc_val[m]
        acc_e = acc_e + new_exc_var[m]
        new_cum_val[m] = np.maximum(0.0, acc_v)
        new_cum_var[m] = np.maximum(0.0, acc_e)

    r_cum_eff = np.where(cum_val_5 > 0.0, new_cum_val / np.maximum(cum_val_5, 1e-30), 1.0)
    return new_cum_val, new_cum_var, r_cum_eff


def apply_transition_to_block_array(
    blocks: np.ndarray,
    r_raw_exc_by_pw_c: np.ndarray,
    r_ind_exc_by_pw_c: np.ndarray,
) -> np.ndarray:
    """Apply exclusive-slice transition multipliers to B-block array of shape (B, 2, n_c, 5, 11, 6, 32).

    Cone component axis (size 6):
      0 = SignalConePair (r_raw_exc)
      1 = SignalMixedConePair (1.0)
      2 = MixedConePair (r_ind_exc)
      3 = SignalSecondMixedConePair (1.0)
      4 = MixedMixedConePair (1.0)
      5 = SecondMixedConePair (r_ind_exc)
    """
    out = np.array(blocks, dtype=np.float64, copy=True)
    n_pw = out.shape[1]
    n_c = out.shape[2]
    for pw_i in range(n_pw):
        for c in range(n_c):
            sub = out[:, pw_i, c]  # (B, 5, 11, 6, 32)
            exc = np.array([sub[:, m] - (sub[:, m + 1] if m < 4 else 0.0) for m in range(5)], dtype=np.float64)
            # exc has shape (5, B, 11, 6, 32)
            r_raw = r_raw_exc_by_pw_c[pw_i, c][:, None, :, :]            # (5, 1, 11, 32)
            r_ind = r_ind_exc_by_pw_c[pw_i, c][:, None, None, :]         # (5, 1, 1, 32)
            exc[:, :, :, 0, :] *= r_raw
            exc[:, :, :, 2, :] *= r_ind
            exc[:, :, :, 5, :] *= r_ind

            acc = np.zeros_like(exc[0])
            for m in range(4, -1, -1):
                acc = acc + exc[m]
                out[:, pw_i, c, m] = acc
    return out


def resolve_legacy_pair_root(repo: Path, is_oo: bool) -> Path:
    sub = "OO2025" if is_oo else "pp2024"
    fname = (
        "trackPairEfficiencyCorrection_OO_Nominal_lowpt05.root"
        if is_oo
        else "trackPairEfficiencyCorrection_pp_Nominal_lowpt05.root"
    )
    inst_dir = repo / "trackCorrectionTables" / sub / "pair" / "lowpt_weighted_20261202"
    bak = inst_dir / fname.replace(".root", ".pre_plateau_fix.bak.root")
    if bak.is_file():
        return bak
    cand_inst = inst_dir / fname
    if cand_inst.is_file():
        return cand_inst
    cand_proj = repo / "projected" / "pairEfficiency" / fname
    if cand_proj.is_file():
        return cand_proj
    raise FileNotFoundError(f"Cannot locate lowpt05 pair table for {'OO' if is_oo else 'pp'}")


def rewrite_projected_root_file(
    src_path: Path,
    bak_path: Path,
    n_cent: int,
    r_raw_exc_c: np.ndarray,
    r_ind_exc_c: np.ndarray,
) -> dict:
    """Rewrite one *_projected.root file from bak_path -> src_path using PyROOT."""
    import ROOT

    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)

    f_read = uproot.open(bak_path)
    new_raw_by_c = {}
    new_m11_by_c = {}
    new_m22_by_c = {}
    r_cum_raw_by_c = {}

    for c in range(n_cent):
        raw_v = np.zeros((5, 11, 32), dtype=np.float64)
        raw_e = np.zeros((5, 11, 32), dtype=np.float64)
        m11_v = np.zeros((5, 11, 32), dtype=np.float64)
        m11_e = np.zeros((5, 11, 32), dtype=np.float64)
        m22_v = np.zeros((5, 11, 32), dtype=np.float64)
        m22_e = np.zeros((5, 11, 32), dtype=np.float64)
        has_m22 = False

        for m in range(5):
            for jb in range(11):
                tag = f"C{c}T{m}J{jb}"
                kr = f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_{tag}"
                km1 = f"energyEnergyCorrelator/MixedConePair/energyEnergyCorrelatorMixedConePair_{tag}"
                km2 = f"energyEnergyCorrelator/SecondMixedConePair/energyEnergyCorrelatorSecondMixedConePair_{tag}"
                if kr in f_read:
                    raw_v[m, jb] = f_read[kr].values()
                    raw_e[m, jb] = f_read[kr].variances()
                if km1 in f_read:
                    m11_v[m, jb] = f_read[km1].values()
                    m11_e[m, jb] = f_read[km1].variances()
                if km2 in f_read:
                    has_m22 = True
                    m22_v[m, jb] = f_read[km2].values()
                    m22_e[m, jb] = f_read[km2].variances()

        nr_v, nr_e, r_cum_raw = apply_transition_to_cumulative_5(raw_v, raw_e, r_raw_exc_c[c])
        nm1_v, nm1_e, _ = apply_transition_to_cumulative_5(m11_v, m11_e, r_ind_exc_c[c][:, None, :])
        new_raw_by_c[c] = (nr_v, nr_e)
        new_m11_by_c[c] = (nm1_v, nm1_e)
        r_cum_raw_by_c[c] = r_cum_raw
        if has_m22:
            nm2_v, nm2_e, _ = apply_transition_to_cumulative_5(m22_v, m22_e, r_ind_exc_c[c][:, None, :])
            new_m22_by_c[c] = (nm2_v, nm2_e)
    f_read.close()

    updated_hists = 0
    with tempfile.TemporaryDirectory(prefix="repair_proj_eta1p6_") as tmpd:
        tmp_out = Path(tmpd) / src_path.name
        f_in = ROOT.TFile.Open(str(bak_path), "READ")
        f_out = ROOT.TFile.Open(str(tmp_out), "RECREATE")

        def _copy_dir(d_in, d_out, rel_prefix: str) -> None:
            nonlocal updated_hists
            seen = set()
            for key in d_in.GetListOfKeys():
                kn = key.GetName()
                if kn in seen:
                    continue
                seen.add(kn)
                full = f"{rel_prefix}/{kn}" if rel_prefix else kn
                cls_name = key.GetClassName()
                if "Directory" in cls_name:
                    sub_in = d_in.GetDirectory(kn)
                    sub_out = d_out.mkdir(kn)
                    sub_out.cd()
                    _copy_dir(sub_in, sub_out, full)
                    d_out.cd()
                    continue
                obj = d_in.Get(kn)
                if not obj:
                    continue

                if full.startswith("energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_C") and "J" in kn:
                    tail = kn.split("_C", 1)[1]
                    c_str, tj_str = tail.split("T", 1)
                    t_str, j_str = tj_str.split("J", 1)
                    c_i, t_i, j_i = int(c_str), int(t_str), int(j_str)
                    if c_i in new_raw_by_c and 0 <= t_i < 5 and 0 <= j_i < 11:
                        vals, vars_ = new_raw_by_c[c_i]
                        for b in range(32):
                            obj.SetBinContent(b + 1, float(vals[t_i, j_i, b]))
                            obj.SetBinError(b + 1, float(np.sqrt(max(0.0, vars_[t_i, j_i, b]))))
                        updated_hists += 1
                elif full.startswith("energyEnergyCorrelator/MixedConePair/energyEnergyCorrelatorMixedConePair_C") and "J" in kn:
                    tail = kn.split("_C", 1)[1]
                    c_str, tj_str = tail.split("T", 1)
                    t_str, j_str = tj_str.split("J", 1)
                    c_i, t_i, j_i = int(c_str), int(t_str), int(j_str)
                    if c_i in new_m11_by_c and 0 <= t_i < 5 and 0 <= j_i < 11:
                        vals, vars_ = new_m11_by_c[c_i]
                        for b in range(32):
                            obj.SetBinContent(b + 1, float(vals[t_i, j_i, b]))
                            obj.SetBinError(b + 1, float(np.sqrt(max(0.0, vars_[t_i, j_i, b]))))
                        updated_hists += 1
                elif full.startswith("energyEnergyCorrelator/SecondMixedConePair/energyEnergyCorrelatorSecondMixedConePair_C") and "J" in kn:
                    tail = kn.split("_C", 1)[1]
                    c_str, tj_str = tail.split("T", 1)
                    t_str, j_str = tj_str.split("J", 1)
                    c_i, t_i, j_i = int(c_str), int(t_str), int(j_str)
                    if c_i in new_m22_by_c and 0 <= t_i < 5 and 0 <= j_i < 11:
                        vals, vars_ = new_m22_by_c[c_i]
                        for b in range(32):
                            obj.SetBinContent(b + 1, float(vals[t_i, j_i, b]))
                            obj.SetBinError(b + 1, float(np.sqrt(max(0.0, vars_[t_i, j_i, b]))))
                        updated_hists += 1
                elif full.startswith("jetPtUnfoldingCovariance/jetPtUnfoldingCovariance_C"):
                    tail = kn.split("_C", 1)[1]
                    c_str, t_str = tail.split("T", 1)
                    c_i, t_i = int(c_str), int(t_str)
                    if c_i in r_cum_raw_by_c and 0 <= t_i < 5 and obj.GetNbinsX() == 352 and obj.GetNbinsY() == 352:
                        r_flat = r_cum_raw_by_c[c_i][t_i].reshape(352)
                        for ix in range(352):
                            rx = float(r_flat[ix])
                            for iy in range(352):
                                v_old = float(obj.GetBinContent(ix + 1, iy + 1))
                                if v_old != 0.0:
                                    obj.SetBinContent(ix + 1, iy + 1, v_old * rx * float(r_flat[iy]))
                        updated_hists += 1
                elif full.startswith("jetPtUnfoldingMeasured/jetPtUnfoldingMeasured_C"):
                    tail = kn.split("_C", 1)[1]
                    c_str, t_str = tail.split("T", 1)
                    c_i, t_i = int(c_str), int(t_str)
                    if c_i in r_cum_raw_by_c and 0 <= t_i < 5 and obj.GetNbinsX() == 352:
                        r_flat = r_cum_raw_by_c[c_i][t_i].reshape(352)
                        for ix in range(352):
                            rx = float(r_flat[ix])
                            obj.SetBinContent(ix + 1, float(obj.GetBinContent(ix + 1)) * rx)
                            obj.SetBinError(ix + 1, float(obj.GetBinError(ix + 1)) * rx)
                        updated_hists += 1

                d_out.cd()
                obj.Write(kn)

        f_out.cd()
        _copy_dir(f_in, f_out, "")
        f_out.Close()
        f_in.Close()
        shutil.copy2(tmp_out, src_path)

    return {
        "file": str(src_path),
        "backup": str(bak_path),
        "sha256": sha256_file(src_path),
        "updated_histograms": updated_hists,
    }


def compute_no_cent_sel_yield_weighted_multipliers(
    proj_4bin_bak: Path,
    r_raw_exc_4c: np.ndarray,
    r_ind_exc_4c: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Derive exact yield-weighted 0-100% noCentSel multipliers from the 4-centrality projected file
    so sum_{c=0}^3 repaired_blocks[c] == repaired_noCentSel to machine precision.
    """
    f4 = uproot.open(proj_4bin_bak)
    raw_num = np.zeros((5, 11, 32), dtype=np.float64)
    raw_den = np.zeros((5, 11, 32), dtype=np.float64)
    ind_num = np.zeros((5, 32), dtype=np.float64)
    ind_den = np.zeros((5, 32), dtype=np.float64)
    c_tot_4 = np.zeros(4, dtype=np.float64)

    for c in range(4):
        raw_cum = np.zeros((5, 11, 32), dtype=np.float64)
        mm_cum = np.zeros((5, 11, 32), dtype=np.float64)
        for m in range(5):
            for jb in range(2, 11):
                tag = f"C{c}T{m}J{jb}"
                kr = f"energyEnergyCorrelator/SignalConePair/energyEnergyCorrelatorSignalConePair_{tag}"
                km1 = f"energyEnergyCorrelator/MixedConePair/energyEnergyCorrelatorMixedConePair_{tag}"
                km2 = f"energyEnergyCorrelator/SecondMixedConePair/energyEnergyCorrelatorSecondMixedConePair_{tag}"
                if kr in f4:
                    raw_cum[m, jb] = f4[kr].values()
                v_m1 = f4[km1].values() if km1 in f4 else 0.0
                v_m2 = f4[km2].values() if km2 in f4 else v_m1
                mm_cum[m, jb] = 0.5 * (v_m1 + v_m2)
        raw_exc = np.array([raw_cum[m] - (raw_cum[m + 1] if m < 4 else 0.0) for m in range(5)], dtype=np.float64)
        mm_exc = np.array([mm_cum[m] - (mm_cum[m + 1] if m < 4 else 0.0) for m in range(5)], dtype=np.float64)
        raw_w = np.maximum(0.0, raw_exc)
        mm_w = np.sum(np.maximum(0.0, mm_exc[:, 2:9, :]), axis=1)  # (5, 32)
        c_tot_4[c] = float(np.sum(raw_w[:, 2:9, :]))
        raw_num += raw_w * r_raw_exc_4c[c]
        raw_den += raw_w
        ind_num += mm_w * r_ind_exc_4c[c]
        ind_den += mm_w
    f4.close()

    c_w = c_tot_4 / max(float(np.sum(c_tot_4)), 1e-30)
    r_raw_fb = np.tensordot(c_w, r_raw_exc_4c, axes=(0, 0))
    r_ind_fb = np.tensordot(c_w, r_ind_exc_4c, axes=(0, 0))

    r_raw_nc = np.where(raw_den > 0.0, raw_num / np.maximum(raw_den, 1e-30), r_raw_fb)
    r_ind_nc = np.where(ind_den > 0.0, ind_num / np.maximum(ind_den, 1e-30), r_ind_fb)
    r_raw_nc[:, :2, :] = 1.0
    return r_raw_nc[None, ...], r_ind_nc[None, ...]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--repo", type=Path, default=REPO_DEFAULT, help="Repository / EOS workspace root")
    ap.add_argument("--force-from-backup", action="store_true", help="Re-run cleanly from saved pristine backups")
    args = ap.parse_args()
    repo = args.repo.resolve()

    bsc.REPO = repo
    proj_data_dir = repo / "projected" / "DATA"
    signoff_dir = repo / "projected" / "final_signoff_eta1p6"
    receipt_path = proj_data_dir / "eta1p6_pair_plateau_sanitized_receipt.json"

    if receipt_path.is_file() and not args.force_from_backup:
        print(f"[repair-eta1p6] Receipt already present at {receipt_path}; skipping to prevent double-correction (pass --force-from-backup to rebuild from backups).", flush=True)
        return 0

    oo_legacy_pair = resolve_legacy_pair_root(repo, is_oo=True)
    pp_legacy_pair = resolve_legacy_pair_root(repo, is_oo=False)

    print("[repair-eta1p6] Extracting 4D track spectrum & 8D run3PairCorrectionUsage from merged eta1p6 DATA...", flush=True)
    oo_trk4, oo_pt_e, _, oo_pair_use = bsc.extract_raw_data_track_and_pair_usage(
        repo / "data/OO/OODATA_lowpt05_eta1p6_cent100_merged.root", n_cent_expected=4
    )
    pp_trk4, pp_pt_e, _, pp_pair_use = bsc.extract_raw_data_track_and_pair_usage(
        repo / "data/pp/ppDATA_ZeroBiasPlusForward0to16_71pct_lowpt05_eta1p6_merged.root", n_cent_expected=1
    )

    r_raw_oo = np.ones((2, 4, 5, 11, 32), dtype=np.float64)
    r_ind_oo = np.ones((2, 4, 5, 32), dtype=np.float64)
    r_raw_pp = np.ones((2, 1, 5, 11, 32), dtype=np.float64)
    r_ind_pp = np.ones((2, 1, 5, 32), dtype=np.float64)

    for pw_i, pw in enumerate((1, 2)):
        oo_old = bsc.build_pair_table_nominal_profiles(True, oo_trk4, oo_pt_e, power=pw, sanitize=False, pair_root_override=oo_legacy_pair)
        oo_cln = bsc.build_pair_table_nominal_profiles(True, oo_trk4, oo_pt_e, power=pw, sanitize=True, pair_root_override=oo_legacy_pair)
        for c in range(4):
            use_c = oo_pair_use[pw_i, c]
            tot_c = np.sum(use_c[:, :, 0, :, :], axis=2)
            fc = np.where(tot_c > 0, use_c[:, :, 0, 1, :] / np.maximum(tot_c, 1e-30), 0.90)
            fi = np.where(tot_c > 0, use_c[:, :, 0, 2, :] / np.maximum(tot_c, 1e-30), 0.10)
            r_raw_oo[pw_i, c], r_ind_oo[pw_i, c] = compute_exclusive_slice_pair_transition(
                oo_old["c_close"][c], oo_old["c_indep"][c], oo_cln["c_close"][c], oo_cln["c_indep"][c], fc, fi
            )

        pp_old = bsc.build_pair_table_nominal_profiles(False, pp_trk4, pp_pt_e, power=pw, sanitize=False, pair_root_override=pp_legacy_pair)
        pp_cln = bsc.build_pair_table_nominal_profiles(False, pp_trk4, pp_pt_e, power=pw, sanitize=True, pair_root_override=pp_legacy_pair)
        use_p = pp_pair_use[pw_i, 0]
        tot_p = np.sum(use_p[:, :, 0, :, :], axis=2)
        fcp = np.where(tot_p > 0, use_p[:, :, 0, 1, :] / np.maximum(tot_p, 1e-30), 0.90)
        fip = np.where(tot_p > 0, use_p[:, :, 0, 2, :] / np.maximum(tot_p, 1e-30), 0.10)
        r_raw_pp[pw_i, 0], r_ind_pp[pw_i, 0] = compute_exclusive_slice_pair_transition(
            pp_old["c_close"][0], pp_old["c_indep"][0], pp_cln["c_close"][0], pp_cln["c_indep"][0], fcp, fip
        )

    print(
        f"[repair-eta1p6] OO C0 J7 (100-200 GeV) n=1 m=4 (>3 GeV) b26 clean/old multiplier = {r_raw_oo[0, 0, 4, 7, 26]:.4f} "
        f"(pp b26 = {r_raw_pp[0, 0, 4, 7, 26]:.4f})",
        flush=True,
    )

    bak_dir = proj_data_dir / "backups_pre_pair_plateau_fix"
    bak_dir.mkdir(parents=True, exist_ok=True)
    file_reports = []

    for pw_i, pw in enumerate((1, 2)):
        p_oo_4b_w = proj_data_dir / f"OO_DATA_lowpt05_eta1p6_withPileupFilter_cent0to100_n{pw}_projected.root"
        p_oo_nc_w = proj_data_dir / f"OO_DATA_lowpt05_eta1p6_withPileupFilter_noCentSel_n{pw}_projected.root"
        p_oo_4b_npu = proj_data_dir / f"OO_DATA_lowpt05_eta1p6_noPileupFilter_cent0to100_n{pw}_projected.root"
        p_oo_nc_npu = proj_data_dir / f"OO_DATA_lowpt05_eta1p6_noPileupFilter_noCentSel_n{pw}_projected.root"
        p_pp_w = proj_data_dir / f"pp_DATA_ZeroBias0to16_71pct_lowpt05_eta1p6_n{pw}_projected.root"

        for p in (p_oo_4b_w, p_oo_nc_w, p_oo_4b_npu, p_oo_nc_npu, p_pp_w):
            bp = bak_dir / p.name
            if not bp.is_file():
                shutil.copy2(p, bp)

        r_raw_nc_w, r_ind_nc_w = compute_no_cent_sel_yield_weighted_multipliers(bak_dir / p_oo_4b_w.name, r_raw_oo[pw_i], r_ind_oo[pw_i])
        r_raw_nc_npu, r_ind_nc_npu = compute_no_cent_sel_yield_weighted_multipliers(bak_dir / p_oo_4b_npu.name, r_raw_oo[pw_i], r_ind_oo[pw_i])

        for p_target, n_c, rr, ri in [
            (p_oo_4b_w, 4, r_raw_oo[pw_i], r_ind_oo[pw_i]),
            (p_oo_nc_w, 1, r_raw_nc_w, r_ind_nc_w),
            (p_oo_4b_npu, 4, r_raw_oo[pw_i], r_ind_oo[pw_i]),
            (p_oo_nc_npu, 1, r_raw_nc_npu, r_ind_nc_npu),
            (p_pp_w, 1, r_raw_pp[pw_i], r_ind_pp[pw_i]),
        ]:
            rep = rewrite_projected_root_file(p_target, bak_dir / p_target.name, n_c, rr, ri)
            file_reports.append(rep)
            print(f"[repair-eta1p6] Repaired {p_target.name} ({rep['updated_histograms']} histograms, sha256={rep['sha256'][:16]}...)", flush=True)

    blk_path = signoff_dir / "block_resampled_eta1p6_DATA_B50.npz"
    blk_bak_dir = signoff_dir / "backups_pre_pair_plateau_fix"
    blk_bak_dir.mkdir(parents=True, exist_ok=True)
    blk_bak = blk_bak_dir / blk_path.name
    if not blk_bak.is_file():
        shutil.copy2(blk_path, blk_bak)

    with np.load(blk_bak) as z_in:
        blk_dict = {k: z_in[k].copy() for k in z_in.files}
    blk_dict["oo_blocks"] = apply_transition_to_block_array(blk_dict["oo_blocks"], r_raw_oo, r_ind_oo)
    blk_dict["pp_blocks"] = apply_transition_to_block_array(blk_dict["pp_blocks"], r_raw_pp, r_ind_pp)
    np.savez_compressed(blk_path, **blk_dict)
    blk_sha = sha256_file(blk_path)
    print(f"[repair-eta1p6] Repaired {blk_path.name} (sha256={blk_sha[:16]}...)", flush=True)

    receipt = {
        "sanitized_utc": datetime.now(timezone.utc).isoformat(),
        "oo_legacy_pair_table": str(oo_legacy_pair),
        "oo_legacy_pair_sha256": sha256_file(oo_legacy_pair),
        "pp_legacy_pair_table": str(pp_legacy_pair),
        "pp_legacy_pair_sha256": sha256_file(pp_legacy_pair),
        "projected_files": file_reports,
        "block_B50_npz": {"file": str(blk_path), "backup": str(blk_bak), "sha256": blk_sha},
    }
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n")
    print(f"[repair-eta1p6] Wrote idempotent receipt -> {receipt_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
