#!/bin/bash
# Post-completion merge & transfer script for the ppRef 2024 ZeroBiasPlusForward0..16 campaigns:
#   - Merges nebraska_ppZB0to16_lowpt05_eta2p0_20261208 -> ppDATA_ZeroBiasPlusForward0to16_71pct_lowpt05_eta2p0_merged.root
#   - Merges nebraska_ppZB0to16_lowpt05_eta1p6_20261208 -> ppDATA_ZeroBiasPlusForward0to16_71pct_lowpt05_eta1p6_merged.root
#   - Copies both merged ROOT files + .summary.json sidecars back to CERN EOS
set -Eeuo pipefail

SSH_TARGET="${1:-cmsconnect}"
EOS_PP_DIR="/eos/cms/store/group/phys_heavyions/jvelazqu/ppDATA"

if [[ -S "/tmp/cmsc-agent.sock" ]]; then
  CTRL_SOCK="/tmp/cmsc-agent.sock"
  OWN_MUX=0
  SSH_MUX=(-o "ControlPath=$CTRL_SOCK")
else
  CTRL_SOCK="/tmp/cmsc-merge-ppzb0to16-${USER}-$$"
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

mkdir -p "$HOME/EECFW/merges/lowpt05_ppZB0to16_20261208"
cd "$HOME/EECFW/merges/lowpt05_ppZB0to16_20261208"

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
    (Path.home() / "EECFW/campaigns/nebraska_ppZB0to16_lowpt05_eta2p0_20261208", "ppDATA_ZeroBiasPlusForward0to16_71pct_lowpt05_eta2p0_merged.root"),
    (Path.home() / "EECFW/campaigns/nebraska_ppZB0to16_lowpt05_eta1p6_20261208", "ppDATA_ZeroBiasPlusForward0to16_71pct_lowpt05_eta1p6_merged.root"),
]

for cdir, out_name in campaigns:
    camp = cdir.name
    if not cdir.is_dir():
        print(f"Skipping {camp}: directory not present yet.", flush=True)
        continue
    expected_groups = sum(1 for ln in (cdir / "group-indices.txt").read_text().splitlines() if ln.strip())

    def inspect_one(idx: int):
        sfile = cdir / f"results_{idx}" / f"group_{idx:05d}.summary.json"
        rfile = cdir / f"results_{idx}" / f"group_{idx:05d}.root"
        if not sfile.is_file() or not rfile.is_file() or rfile.stat().st_size == 0:
            return None
        s = json.loads(sfile.read_text())
        if s.get("status") != "SUCCESS":
            return None
        qc = s.get("output_qc", {})
        return (
            str(rfile),
            int(qc.get("raw_read_events", 0)),
            int(qc.get("selected_events", 0)),
            float(qc.get("selected_jet_entries", 0)),
            float(qc.get("eec_entries", 0)),
            int(qc.get("opened_files", 0)),
        )

    with ThreadPoolExecutor(max_workers=32) as ex:
        inspected = list(ex.map(inspect_one, range(expected_groups)))

    valid = [x for x in inspected if x is not None]
    roots = [x[0] for x in valid]
    read_events = sum(x[1] for x in valid)
    selected_events = sum(x[2] for x in valid)
    selected_jets = sum(x[3] for x in valid)
    eec_entries = sum(x[4] for x in valid)
    opened_files = sum(x[5] for x in valid)
    if not roots:
        print(f"Skipping {camp}: no completed ROOT outputs yet.", flush=True)
        continue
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
        group_completion_fraction=round(len(roots) / expected_groups, 6),
        merged_nonempty_forest_inputs=opened_files,
        read_events=read_events,
        selected_events=selected_events,
        selected_jet_entries=round(selected_jets),
        eec_entries=round(eec_entries),
        merge_seconds=dt,
    )
    Path(out_name.replace(".root", ".summary.json")).write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)
PY
MERGE_EOF

echo "=== Copying merged ppZB0to16 outputs to CERN EOS ==="
rsync -avz --progress -e "ssh ${SSH_MUX[*]}" \
  "${SSH_TARGET}:EECFW/merges/lowpt05_ppZB0to16_20261208/ppDATA_ZeroBiasPlusForward0to16_71pct_lowpt05_eta*" \
  "$EOS_PP_DIR/"
ls -lh "$EOS_PP_DIR"/ppDATA_ZeroBiasPlusForward0to16_71pct_lowpt05_eta*
