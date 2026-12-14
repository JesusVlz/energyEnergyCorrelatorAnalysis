#!/bin/bash
# Post-completion merge & transfer script for the OO 2025 |eta_jet| < 1.6 campaigns:
#   - Merges nebraska_oo_lowpt05_eta1p6_cent100_20261208                -> OODATA_lowpt05_eta1p6_cent100_merged.root
#   - Merges nebraska_oo_noPileupFilter_lowpt05_eta1p6_cent100_20261208 -> OODATA_noPileupFilter_lowpt05_eta1p6_cent100_merged.root
#   - Copies both merged ROOT files + .summary.json sidecars back to CERN EOS
set -Eeuo pipefail

SSH_TARGET="${1:-cmsconnect}"
EOS_OO_DIR="/eos/cms/store/group/phys_heavyions/jvelazqu/OODATA"

if [[ -S "/tmp/cmsc-agent.sock" ]]; then
  CTRL_SOCK="/tmp/cmsc-agent.sock"
  OWN_MUX=0
  SSH_MUX=(-o "ControlPath=$CTRL_SOCK")
else
  CTRL_SOCK="/tmp/cmsc-merge-oo-eta1p6-${USER}-$$"
  OWN_MUX=1
  SSH_MUX=(-o ControlMaster=auto -o "ControlPath=$CTRL_SOCK" -o ControlPersist=10m)
fi
cleanup_mux() {
  if [[ "$OWN_MUX" -eq 1 ]]; then
    ssh -o "ControlPath=$CTRL_SOCK" -O exit "$SSH_TARGET" >/dev/null 2>&1 || true
    rm -f "$CTRL_SOCK"
  fi
}
trap cleanup_mux EXIT

ssh "${SSH_MUX[@]}" "$SSH_TARGET" 'bash -s' <<'MERGE_EOF'
set -Eeuo pipefail
echo "=== Removing held Condor jobs on CMS Connect ==="
condor_rm "$USER" -constraint 'JobStatus == 5' || true
condor_q "$USER" -batch || true

set +u
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc12
cd /cvmfs/cms.cern.ch/el9_amd64_gcc12/cms/cmssw/CMSSW_15_0_11
eval "$(scram runtime -sh)"
set -u

mkdir -p "$HOME/EECFW/merges/lowpt05_oo_eta1p6_cent100_20261208"
cd "$HOME/EECFW/merges/lowpt05_oo_eta1p6_cent100_20261208"

python3 -u - <<'PY'
from concurrent.futures import ThreadPoolExecutor
import hashlib, json, subprocess, tempfile, time
from pathlib import Path

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()

campaigns = [
    (Path.home() / "EECFW/campaigns/nebraska_oo_lowpt05_eta1p6_cent100_20261208", "OODATA_lowpt05_eta1p6_cent100_merged.root"),
    (Path.home() / "EECFW_noPileupFilter/campaigns/nebraska_oo_noPileupFilter_lowpt05_eta1p6_cent100_20261208", "OODATA_noPileupFilter_lowpt05_eta1p6_cent100_merged.root"),
]

def merge_one_campaign(item):
    cdir, out_name = item
    camp = cdir.name
    if not cdir.is_dir():
        print(f"Skipping {camp}: directory not present yet.", flush=True)
        return
    expected_groups = sum(1 for ln in (cdir / "group-indices.txt").read_text().splitlines() if ln.strip())

    def inspect_one(idx: int):
        sfile = cdir / f"results_{idx}" / f"group_{idx:05d}.summary.json"
        rfile = cdir / f"results_{idx}" / f"group_{idx:05d}.root"
        if not sfile.is_file():
            return ("NONE", None)
        s = json.loads(sfile.read_text())
        if s.get("status") == "VERIFIED_EMPTY_INPUT_COVERAGE":
            return ("EMPTY", None)
        if s.get("status") == "SUCCESS" and rfile.is_file() and rfile.stat().st_size > 0:
            qc = s.get("output_qc", {})
            return (
                "OK",
                (
                    str(rfile),
                    int(qc.get("raw_read_events", 0)),
                    int(qc.get("selected_events", 0)),
                    float(qc.get("selected_jet_entries", 0)),
                    float(qc.get("eec_entries", 0)),
                    int(qc.get("opened_files", 0)),
                ),
            )
        return ("OTHER", None)

    with ThreadPoolExecutor(max_workers=24) as ex:
        inspected = list(ex.map(inspect_one, range(expected_groups)))

    empty_groups = sum(1 for kind, _ in inspected if kind == "EMPTY")
    valid = [payload for kind, payload in inspected if kind == "OK"]
    roots = [x[0] for x in valid]
    read_events = sum(x[1] for x in valid)
    selected_events = sum(x[2] for x in valid)
    selected_jets = sum(x[3] for x in valid)
    eec_entries = sum(x[4] for x in valid)
    opened_files = sum(x[5] for x in valid)
    if not roots:
        print(f"Skipping {camp}: no completed ROOT outputs yet.", flush=True)
        return
    print(f"=== Merging {camp}: {len(roots)}/{expected_groups} ROOT shards -> {out_name} ===", flush=True)
    t0 = time.time()
    list_file = Path(f"{camp}.inputs.list")
    list_file.write_text("\n".join(roots) + "\n")
    with tempfile.TemporaryDirectory(prefix="eec-hadd-") as tmpd:
        tmp_out = Path(tmpd) / out_name
        rc = subprocess.run(["hadd", "-f", "-j", "8", str(tmp_out), f"@{list_file}"]).returncode
        if rc != 0:
            raise RuntimeError(f"hadd failed for {camp} (rc={rc})")
        subprocess.check_call(["cp", "-f", str(tmp_out), out_name])
    dt = round(time.time() - t0, 2)
    out_path = Path(out_name)
    summary = dict(
        status="PASS",
        campaign=camp,
        file_bytes=out_path.stat().st_size,
        sha256=sha256_file(out_path),
        expected_groups=expected_groups,
        merged_root_groups=len(roots),
        verified_empty_groups=empty_groups,
        accounted_groups=len(roots) + empty_groups,
        group_completion_fraction=round((len(roots) + empty_groups) / expected_groups, 6),
        merged_nonempty_forest_inputs=opened_files,
        read_events=read_events,
        selected_events=selected_events,
        selected_jet_entries=round(selected_jets),
        eec_entries=round(eec_entries),
        merge_seconds=dt,
    )
    Path(out_name.replace(".root", ".summary.json")).write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)

with ThreadPoolExecutor(max_workers=2) as camp_ex:
    list(camp_ex.map(merge_one_campaign, campaigns))
PY
MERGE_EOF

echo "=== Copying merged OO eta 1.6 outputs to CERN EOS ==="
rsync -avz --progress -e "ssh ${SSH_MUX[*]}" \
  "${SSH_TARGET}:EECFW/merges/lowpt05_oo_eta1p6_cent100_20261208/OODATA_*lowpt05_eta1p6_cent100_merged.*" \
  "$EOS_OO_DIR/"
ls -lh "$EOS_OO_DIR"/OODATA_*lowpt05_eta1p6_cent100_merged.*
