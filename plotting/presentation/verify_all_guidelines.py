#!/usr/bin/env python3
"""Programmatically verify all 6 new user guidelines across both
figures/presentation_individual/ and figures/presentation_update/.
"""
from __future__ import annotations

from collections import Counter
from pathlib import Path
import subprocess
import sys

PRES_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(PRES_DIR))
import cms_internal_style as cis  # noqa: E402

REPO = cis.resolve_repo_root()
DIRS = [
    REPO / "figures" / "presentation_individual",
    REPO / "figures" / "presentation_update",
]


def check_dir(d: Path) -> None:
    assert d.is_dir(), f"Missing directory: {d}"
    files = sorted(f for f in d.iterdir() if not f.name.startswith(".sys."))
    assert files, f"Empty directory: {d}"
    non_pdf = [f.name for f in files if not f.is_file() or f.suffix != ".pdf"]
    assert not non_pdf, f"Non-PDF files found in {d}: {non_pdf}"

    def is_dedicated_pileup_crosscheck(fname: str) -> bool:
        return (
            "PileupFilterEffect" in fname
            or "ppZeroBias_HighVsLowPileupActivity_NoPileupFilter" in fname
            or fname == "26_S5_Uncertainties_Backup_PWG_TrackSlopeTilt_CoherentCentShift_and_ppPileupActivity.pdf"
        )

    bad_names = [
        f.name
        for f in files
        if "ppRef" in f.name
        or "MixingLookupTable" in f.name
        or (not is_dedicated_pileup_crosscheck(f.name) and ("noPileupFilter" in f.name or "noPU" in f.name))
    ]
    assert not bad_names, f"Forbidden string in filenames in {d}: {bad_names}"

    small = [f.name for f in files if f.stat().st_size < 3000]
    assert not small, f"Suspiciously small PDFs in {d}: {small}"

    # Check extracted text via pdftotext if available
    bad_text = []
    for f in files:
        res = subprocess.run(["pdftotext", str(f), "-"], capture_output=True, text=True, check=False)
        if res.returncode == 0:
            txt = res.stdout
            if "ppRef" in txt:
                bad_text.append((f.name, "ppRef"))
            if "MixingLookupTable" in txt:
                bad_text.append((f.name, "MixingLookupTable"))
            if "(0%)" in txt:
                bad_text.append((f.name, "(0%)"))
            if "Signal-to-bg" in txt:
                bad_text.append((f.name, "Signal-to-bg"))
            if not is_dedicated_pileup_crosscheck(f.name):
                for tok in ("no pileup filter", "no PU filter", "No pileup filter", "No PU filter"):
                    if tok in txt:
                        bad_text.append((f.name, tok))
    assert not bad_text, f"Forbidden text inside PDFs in {d}: {bad_text}"

    stage_counts = Counter()
    for f in files:
        for st in ("S1", "S2", "S3", "S4", "S5", "S6"):
            if f"_{st}_" in f.name or f.name.startswith(f"{st}_"):
                stage_counts[st] += 1
                break
    print(f"[VERIFIED] {d.name}: {len(files)} PDFs, 0 non-PDFs, 0 ppRef, 0 MixingLookupTable | by stage: {dict(sorted(stage_counts.items()))}")


if __name__ == "__main__":
    for target in DIRS:
        check_dir(target)
    print("[ALL GUIDELINES VERIFIED SUCCESSFULLY]")
