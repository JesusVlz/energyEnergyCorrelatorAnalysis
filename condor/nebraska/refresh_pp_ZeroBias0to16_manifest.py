#!/usr/bin/env python3
"""Refresh CRAB-finished + T2_US_Nebraska SE-size-verified filelists for PPRefZeroBiasPlusForward0..16."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time

XROOTD_HOST = "xrootd-local.unl.edu:1094"
XROOTD_PREFIX = f"root://{XROOTD_HOST}/"
CRAB_BASE = Path(
    "/eos/user/j/jvelazqu/Foresting/CMSSW_15_0_11/src/HeavyIonsAnalysis/Configuration/crab_projects/ppref2024_DATA_Nebraska"
)
EEC_REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
AFS_DATA_DIR = Path("/afs/cern.ch/user/j/jvelazqu/EEC_Nebraska_condor/DATA")
PROXY = os.environ.get("X509_USER_PROXY", f"/tmp/x509up_u{os.getuid()}")
MIN_VALID_BYTES = 65536

STREAM_VERSIONS = {
    0: "Nebraska_v4",
    12: "Nebraska_v3",
}


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def atomic_write(path: Path, data: bytes) -> dict:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_bytes(data)
    tmp.replace(path)
    lines = data.count(b"\n")
    return {
        "path": str(path),
        "lines": lines,
        "bytes": len(data),
        "sha256": sha256_bytes(data),
    }


def query_one_stream(idx: int) -> dict:
    stream = f"PPRefZeroBiasPlusForward{idx}"
    ver = STREAM_VERSIONS.get(idx, "Nebraska_v2")
    proj_dir = CRAB_BASE / f"crab_HiForest_ppref2024_DATA_{stream}_{ver}"
    env_cmd = (
        f"export X509_USER_PROXY={PROXY} && "
        "source /cvmfs/cms.cern.ch/cmsset_default.sh >/dev/null 2>&1 && "
        "cd /cvmfs/cms.cern.ch/el9_amd64_gcc12/cms/cmssw/CMSSW_15_0_11/src && "
        "eval $(scramv1 runtime -sh) && "
        "source /cvmfs/cms.cern.ch/common/crab-setup.sh >/dev/null 2>&1"
    )
    proc = subprocess.run(
        ["bash", "-lc", f"{env_cmd} && crab status --json --proxy={PROXY} -d {proj_dir}"],
        capture_output=True,
        text=True,
        timeout=180,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"crab status --json failed for {stream}: {proc.stderr or proc.stdout}")

    # Find task name & statuses + JSON dict block in stdout
    out = proc.stdout
    m_task = re.search(r"Task name:\s+(\d+_\d+):(\S+)", out)
    if not m_task:
        raise RuntimeError(f"Could not parse Task name for {stream}:\n{out[:600]}")
    task_ts = m_task.group(1)
    m_srv = re.search(r"Status on the CRAB server:\s+(\S+)", out)
    m_sch = re.search(r"Status on the scheduler:\s+(\S+)", out)
    server_status = m_srv.group(1) if m_srv else "UNKNOWN"
    scheduler_status = m_sch.group(1) if m_sch else "UNKNOWN"

    # crab status --json prints a JSON dictionary (single- or multi-line) starting at '{"1":' or '{\n'
    dec = json.JSONDecoder()
    job_dict = None
    for m_brace in re.finditer(r"\{", out):
        try:
            cand, _ = dec.raw_decode(out[m_brace.start() :])
            if isinstance(cand, dict) and any(str(k).isdigit() for k in list(cand.keys())[:5]):
                job_dict = cand
                break
        except json.JSONDecodeError:
            continue
    if job_dict is None:
        raise RuntimeError(f"No JSON dict found in crab status --json for {stream}:\n{out[-800:]}")

    state_counts: dict[str, int] = {}
    finished_ids: set[int] = set()
    for jid_str, jinfo in job_dict.items():
        if not str(jid_str).isdigit():
            continue
        jid = int(jid_str)
        st = jinfo.get("State", "unknown")
        state_counts[st] = state_counts.get(st, 0) + 1
        if st == "finished":
            finished_ids.add(jid)

    total_jobs = sum(state_counts.values())
    base_lfn = (
        f"/store/user/jvelazqu/HiForest/ppref2024/DATA/{stream}/"
        f"HiForest_ppref2024_DATA_{stream}_{ver}/{task_ts}"
    )

    # List subdirectories 0000..0009 on T2_US_Nebraska via xrdfs ls -l
    env = os.environ.copy()
    env["X509_USER_PROXY"] = PROXY
    top_ls = subprocess.run(
        ["xrdfs", XROOTD_HOST, "ls", base_lfn],
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
    )
    if top_ls.returncode != 0:
        raise RuntimeError(f"xrdfs ls failed on {base_lfn}: {top_ls.stderr}")
    subdirs = sorted(
        ln.strip() for ln in top_ls.stdout.splitlines() if re.search(r"/\d{4}$", ln.strip())
    )

    se_files: dict[int, tuple[str, int]] = {}
    file_re = re.compile(r"HiForestMiniAOD_(\d+)\.root$")
    for sd in subdirs:
        ls_proc = subprocess.run(
            ["xrdfs", XROOTD_HOST, "ls", "-l", sd],
            env=env,
            capture_output=True,
            text=True,
            timeout=90,
        )
        if ls_proc.returncode != 0:
            raise RuntimeError(f"xrdfs ls -l failed on {sd}: {ls_proc.stderr}")
        for ln in ls_proc.stdout.splitlines():
            parts = ln.split()
            if len(parts) < 5:
                continue
            lfn = parts[-1]
            m_f = file_re.search(lfn)
            if not m_f:
                continue
            jid = int(m_f.group(1))
            size = int(parts[3])
            se_files[jid] = (lfn, size)

    verified_entries: list[tuple[int, str, int]] = []
    missing_on_se_ids: list[int] = []
    zero_or_tiny_on_se: list[list[int]] = []
    for jid in sorted(finished_ids):
        if jid not in se_files:
            missing_on_se_ids.append(jid)
            continue
        lfn, size = se_files[jid]
        if size < MIN_VALID_BYTES:
            zero_or_tiny_on_se.append([jid, size])
            continue
        verified_entries.append((jid, lfn, size))

    excluded_unconfirmed = sum(1 for jid in se_files if jid not in finished_ids)
    verified_bytes = sum(sz for _, _, sz in verified_entries)

    return {
        "meta": {
            "stream": stream,
            "stream_index": idx,
            "version": ver,
            "task_timestamp": task_ts,
            "base_lfn": base_lfn,
            "server_status": server_status,
            "scheduler_status": scheduler_status,
            "total_jobs": total_jobs,
            "crab_state_counts": dict(sorted(state_counts.items())),
            "crab_finished": len(finished_ids),
            "verified_files": len(verified_entries),
            "excluded_unconfirmed_se_files": excluded_unconfirmed,
            "missing_on_se_ids": missing_on_se_ids,
            "zero_or_tiny_on_se": zero_or_tiny_on_se,
            "verified_bytes": verified_bytes,
        },
        "lfns": [lfn for _, lfn, _ in verified_entries],
    }


def main() -> int:
    t0 = time.monotonic()
    with ThreadPoolExecutor(max_workers=9) as ex:
        results = list(ex.map(query_one_stream, range(17)))

    existing_fwd1_path = EEC_REPO / "signalFileList/pp_ZeroBiasPlusForward1_Nebraska.txt"
    existing_fwd1_urls = [
        ln.strip() for ln in existing_fwd1_path.read_text().splitlines() if ln.strip()
    ]
    new_fwd1_urls = [f"{XROOTD_PREFIX}{lfn}" for lfn in results[1]["lfns"]]
    fwd1_match = new_fwd1_urls == existing_fwd1_urls
    if not fwd1_match:
        raise RuntimeError(
            f"Forward1 verification mismatch vs existing list ({len(new_fwd1_urls)} vs {len(existing_fwd1_urls)})"
        )

    all_0to16_lfns: list[str] = []
    all_0_2to16_lfns: list[str] = []
    for idx, res in enumerate(results):
        lfns = res["lfns"]
        all_0to16_lfns.extend(lfns)
        if idx != 1:
            all_0_2to16_lfns.extend(lfns)
            urls_bytes = ("\n".join(f"{XROOTD_PREFIX}{lfn}" for lfn in lfns) + "\n").encode("utf-8")
            atomic_write(AFS_DATA_DIR / f"PPRefZeroBiasPlusForward{idx}.candidates.txt", urls_bytes)

    urls_0to16_bytes = ("\n".join(f"{XROOTD_PREFIX}{lfn}" for lfn in all_0to16_lfns) + "\n").encode("utf-8")
    urls_0_2to16_bytes = ("\n".join(f"{XROOTD_PREFIX}{lfn}" for lfn in all_0_2to16_lfns) + "\n").encode("utf-8")
    lfns_0to16_bytes = ("\n".join(all_0to16_lfns) + "\n").encode("utf-8")
    lfns_0_2to16_bytes = ("\n".join(all_0_2to16_lfns) + "\n").encode("utf-8")

    outputs = {
        "signal_0to16_urls": atomic_write(
            EEC_REPO / "signalFileList/pp_ZeroBiasPlusForward0to16_Nebraska.txt", urls_0to16_bytes
        ),
        "signal_0_2to16_urls": atomic_write(
            EEC_REPO / "signalFileList/pp_ZeroBiasPlusForward0_2to16_Nebraska.txt", urls_0_2to16_bytes
        ),
        "crab_0to16_lfns": atomic_write(
            EEC_REPO / "crab/ppData2024_ZeroBiasPlusForward0to16_ForestFiles.txt", lfns_0to16_bytes
        ),
        "crab_0_2to16_lfns": atomic_write(
            EEC_REPO / "crab/ppData2024_ZeroBiasPlusForward0_2to16_ForestFiles.txt", lfns_0_2to16_bytes
        ),
        "afs_0to16_urls": atomic_write(
            AFS_DATA_DIR / "PPRefZeroBiasPlusForward0to16.candidates.txt", urls_0to16_bytes
        ),
        "afs_0_2to16_urls": atomic_write(
            AFS_DATA_DIR / "PPRefZeroBiasPlusForward0_2to16.candidates.txt", urls_0_2to16_bytes
        ),
    }

    tot_jobs = sum(r["meta"]["total_jobs"] for r in results)
    tot_fin = sum(r["meta"]["crab_finished"] for r in results)
    tot_ver = len(all_0to16_lfns)
    tot_bytes = sum(r["meta"]["verified_bytes"] for r in results)
    elapsed = round(time.monotonic() - t0, 2)

    summary = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": elapsed,
        "xrootd_prefix": XROOTD_PREFIX,
        "total_streams": 17,
        "total_crab_jobs_0to16": tot_jobs,
        "total_crab_finished_0to16": tot_fin,
        "total_verified_files_0to16": tot_ver,
        "total_verified_files_0_2to16": len(all_0_2to16_lfns),
        "total_verified_bytes_0to16": tot_bytes,
        "total_verified_tb_0to16": round(tot_bytes / (1024 ** 4), 4),
        "forward1_exact_match_existing_signal_list": fwd1_match,
        "outputs": outputs,
        "streams": [r["meta"] for r in results],
    }
    summary_path = EEC_REPO / "signalFileList/pp_ZeroBiasPlusForward0to16_Nebraska.summary.json"
    atomic_write(summary_path, (json.dumps(summary, indent=2) + "\n").encode("utf-8"))

    print(
        f"DONE in {elapsed:.2f}s: CRAB finished={tot_fin:,}/{tot_jobs:,} ({100.0*tot_fin/tot_jobs:.2f}%), "
        f"Nebraska SE verified={tot_ver:,} files ({summary['total_verified_tb_0to16']:.4f} TiB)"
    )
    for m in summary["streams"]:
        print(
            f"  {m['stream']:26s} ({m['version']}): finished={m['crab_finished']:5d}/{m['total_jobs']:5d} "
            f"verified={m['verified_files']:5d} zero_or_tiny={m['zero_or_tiny_on_se']} missing={m['missing_on_se_ids']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
