#!/usr/bin/env python3
"""Submit a validated pp MC continuation once, retaining acknowledgement evidence."""
import argparse
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('production', type=Path)
    args = parser.parse_args()
    base = args.production.resolve()
    for name, digest in json.loads((base / 'control_sha256.json').read_text()).items():
        if sha(base / name) != digest:
            raise ValueError('Frozen control differs: ' + name)
    plan = json.loads((base / 'continuation.json').read_text())
    validation = json.loads((base / 'validation/submission_validation.json').read_text())
    if validation.get('status') != 'PASS' or validation['jobs'] != len(plan['jobs']):
        raise ValueError('Submission dry run is missing or differs')
    manifest = json.loads((base / 'manifest.json').read_text())
    constraint = ('ClusterId == %d || EECFastPPMCParent == %d || EECFastPPMC == "%s" || '
                  '(EECNewPPMCSourceHash == "%s" && EECNewPPMCCatalogHash == "%s")') % (
                      plan['parent_cluster'], plan['parent_cluster'], plan['tag'],
                      manifest['source_list_sha256'], manifest['source_catalog_sha256'])
    query = subprocess.run(['condor_q', '-constraint', constraint, '-json'], capture_output=True, text=True, check=True)
    if json.loads(query.stdout.strip() or '[]'):
        raise ValueError('Parent or replacement jobs are already active')
    with (base / 'submission_intent.json').open('x') as stream:
        json.dump({'campaign': plan['tag'], 'jobs': len(plan['jobs']),
                   'requested_utc': dt.datetime.now(dt.timezone.utc).isoformat()}, stream, indent=2)
        stream.write('\n'); stream.flush(); os.fsync(stream.fileno())
    result = subprocess.run(['condor_submit', '-terse', 'jobs.sub'], cwd=base, capture_output=True, text=True)
    (base / 'submission.stdout').write_text(result.stdout)
    (base / 'submission.stderr').write_text(result.stderr)
    match = re.fullmatch(r'\s*(\d+)\.0\s*-\s*\1\.(\d+)\s*', result.stdout)
    receipt = dict(campaign=plan['tag'], returncode=result.returncode, stdout=result.stdout, stderr=result.stderr,
                   submitted_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                   cluster=int(match[1]) if match else None,
                   acknowledged_jobs=int(match[2]) + 1 if match else None)
    (base / 'submission_receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt, indent=2))
    if result.returncode or receipt['acknowledged_jobs'] != len(plan['jobs']):
        raise RuntimeError('Uncertain submission acknowledgement: inspect queue/history before any retry; retain intent')


if __name__ == '__main__':
    main()
