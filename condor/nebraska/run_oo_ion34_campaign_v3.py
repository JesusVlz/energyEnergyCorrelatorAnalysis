#!/usr/bin/env python3
"""Select up to ten frozen IonPhysics34 forests and delegate to the verified worker."""
import argparse
import copy
import hashlib
import importlib.util
import json
import math
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import sys
import tarfile
import traceback
from datetime import datetime, timezone

WORKER_SHA256 = '4e355e39996a8ff90d6e2c198fe24495c88ab908a5d5a03e81fbbe88f3dcc89f'
GROUP_SIZE = 10
MEMBERS = {'payload.tar.gz', 'campaign-inputs.txt', 'grouped-config.template.json',
           'grouped_oo_worker_v2.py', 'run_oo_ion34_campaign_v3.py'}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def atomic_json(path, value):
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def utc():
    return datetime.now(timezone.utc).isoformat()


def safe_path(name):
    relative = PurePosixPath(name)
    require(relative.parts and not relative.is_absolute() and '..' not in relative.parts
            and '\\' not in name, 'Unsafe relative path: ' + name)
    return relative


def checksum_rows(path):
    rows = []
    seen = set()
    for line in path.read_text().splitlines(keepends=True):
        match = re.fullmatch(r'([a-f0-9]{64})( [ *])(.+)', line.rstrip('\n'))
        require(match is not None, 'Malformed checksum manifest')
        expected, separator, name = match.groups()
        relative = safe_path(name)
        require(relative not in seen, 'Duplicate checksum manifest member')
        seen.add(relative)
        rows.append((expected, relative, line))
    require(rows, 'Empty checksum manifest')
    return rows


def verify_bundle(base, expected, executable):
    require(re.fullmatch(r'[a-f0-9]{64}', expected), 'Invalid bundle SHA256')
    require(digest(base / 'bundle.sha256') == expected, 'Bundle manifest SHA256 mismatch')
    rows = checksum_rows(base / 'bundle.sha256')
    require({str(name) for _, name, _ in rows} == MEMBERS, 'Unexpected bundle membership')
    for sha, name, _ in rows:
        path = executable if str(name) == 'run_oo_ion34_campaign_v3.py' else base / str(name)
        require(not path.is_symlink() and digest(path) == sha, 'Bundle checksum mismatch: ' + str(name))
    require(digest(base / 'grouped_oo_worker_v2.py') == WORKER_SHA256, 'Unvalidated grouped worker revision')


def validate_url(url):
    pattern = (r'root://xrootd-local\.unl\.edu:1094//store/user/[A-Za-z0-9_-]+/HiForest/'
               r'OO2025/DATA/IonPhysics34/[A-Za-z0-9_./-]+/'
               r'(?:L1_object_data|HiForestMiniAOD)_[0-9]+\.root')
    require(re.fullmatch(pattern, url) and not any(x in ('.', '..') for x in url.split('/')),
            'Unsafe or non-IonPhysics34 input URL')
    return url


def select_group(manifest, index):
    rows = manifest.read_text().splitlines()
    require(rows and len(rows) == len(set(rows)), 'Empty or duplicated campaign manifest')
    group_count = (len(rows) + GROUP_SIZE - 1) // GROUP_SIZE
    require(type(index) is int and 0 <= index < group_count, 'Group index outside frozen manifest')
    for url in rows:
        validate_url(url)
    start = GROUP_SIZE * index
    selected = rows[start:start + GROUP_SIZE]
    require(1 <= len(selected) <= GROUP_SIZE and
            (len(selected) == GROUP_SIZE or index == group_count - 1),
            'Only the final group may have fewer than ten inputs; no padding or omissions')
    return selected, start, len(rows)


def load_worker(path):
    spec = importlib.util.spec_from_file_location('eec_frozen_grouped_worker', path)
    require(spec and spec.loader, 'Cannot load verified grouped worker')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def derive_payload(base, child, selected, module):
    """Preserve archive membership and all bytes except inputs and its checksum."""
    analysis = module.safe_extract(base / 'payload.tar.gz', base / 'seed')
    module.verify_payload(analysis)
    before = {}
    with tarfile.open(base / 'payload.tar.gz', 'r:gz') as archive:
        for member in archive.getmembers():
            if member.isfile():
                relative = safe_path(member.name).relative_to('analysis')
                before[str(relative)] = digest(analysis / str(relative))
    require('inputs.txt' in before and 'SHA256SUMS' in before, 'Seed lacks input list/checksum manifest')
    input_bytes = ('\n'.join(selected) + '\n').encode()
    (analysis / 'inputs.txt').write_bytes(input_bytes)
    new_input_sha = hashlib.sha256(input_bytes).hexdigest()
    manifest = analysis / 'SHA256SUMS'
    updated = []
    inputs_found = 0
    for old, name, original in checksum_rows(manifest):
        if str(name) == 'inputs.txt':
            require(old == before['inputs.txt'], 'Seed input checksum mismatch')
            updated.append(new_input_sha + original[64:])
            inputs_found += 1
        else:
            require(digest(analysis / str(name)) == old, 'Unexpected physics/runtime file modification')
            updated.append(original)
    require(inputs_found == 1, 'Seed manifest must contain exactly one input-list entry')
    manifest.write_text(''.join(updated))
    after = {name: digest(analysis / name) for name in before}
    changed = sorted(name for name in before if before[name] != after[name])
    require(set(changed) <= {'inputs.txt', 'SHA256SUMS'}, 'Physics/runtime payload changed')
    module.verify_payload(analysis)
    # Reuse original member names, metadata and order, changing only file bytes/sizes.
    with tarfile.open(base / 'payload.tar.gz', 'r:gz') as original:
        with tarfile.open(child / 'payload.tar.gz', 'w:gz') as effective:
            for member in original.getmembers():
                info = copy.copy(member)
                if member.isfile():
                    relative = safe_path(member.name).relative_to('analysis')
                    path = analysis / str(relative)
                    info.size = path.stat().st_size
                    with path.open('rb') as stream:
                        effective.addfile(info, stream)
                else:
                    effective.addfile(info)
    return dict(seed_input_sha256=before['inputs.txt'], selected_inputs_sha256=new_input_sha,
                effective_payload_sha256=digest(child / 'payload.tar.gz'),
                changed_payload_files=changed, preserved_physics_runtime_files=len(before)-2,
                file_sha256_before=before, file_sha256_after=after), manifest


def support_window_qc(source, destination):
    """Reject unknown lookup weight in every native cell intersecting the window."""
    summary = dict(status='FAIL', source_qc=str(source),
                   scope='Jet40-200/C0-90 native cells intersecting DeltaR[0.008,0.4); complete boundary cells included',
                   physics_closure='NOT_ASSESSED', supported_inclusive_fallback='ALLOWED')
    try:
        qc = json.loads(source.read_text())
        summary['source_qc_sha256'] = digest(source)
        require(qc.get('status') == 'PASS', 'Worker output QC is not PASS')
        order = ['underflow_unknown', 'jet', 'inclusive_fallback',
                 'explicit_inclusive', 'overflow_unknown']
        require(qc.get('lookup_kind_order') == order, 'Unexpected lookup-kind ordering')

        def weights(key):
            values = qc.get(key)
            require(isinstance(values, list) and len(values) == 5, 'Expected five weights: ' + key)
            require(all(type(x) in (int, float) and math.isfinite(x) for x in values),
                    'Nonfinite or nonnumeric lookup weight: ' + key)
            return values

        inside = weights('lookup_kind_eec_weight_intersecting_dr_0p008_0p4')
        all_weights = weights('lookup_kind_eec_weight_all')
        summary.update(lookup_kind_order=order, intersecting_cell_weights=inside,
                       all_cell_weights=all_weights, unknown_intersecting_weights=[inside[0], inside[4]],
                       unknown_all_weights=[all_weights[0], all_weights[4]],
                       supported_inclusive_fallback_intersecting_weight=inside[2],
                       weight_scope='Aggregates n1+n2 and same-source cone pairings; not a signal-only EEC fraction')
        require(inside[0] == 0 and inside[4] == 0,
                'Unknown/unsupported lookup weight in cells intersecting the measurement window')
        summary['status'] = 'PASS'
    except Exception as error:
        summary['error'] = type(error).__name__ + ': ' + str(error)
        atomic_json(destination, summary)
        raise
    atomic_json(destination, summary)
    return summary


def verified_empty_coverage(results, state, campaign, attempt, config_sha, selected, module):
    """Accept zero-output completion only with complete, hash-bound empty proofs."""
    label = 'VERIFIED_EMPTY_INPUT_COVERAGE'
    count = len(selected)
    require(state.get('status') == state.get('stage') == label and state.get('exit_code') == 0
            and state.get('campaign') == campaign and state.get('attempt') == attempt
            and state.get('config_sha256') == config_sha
            and state.get('verified_empty_files') == count and state.get('total_forest_entries') == 0,
            'Invalid verified-empty worker completion')
    require(all(state.get(key) is False for key in
                ('analyzer_invoked', 'ordinary_eec_success', 'histogram_output'))
            and state.get('coverage_artifact') == 'empty-input-coverage.json',
            'Empty completion must explicitly exclude analysis and histogram output')
    require(not any(results.rglob('*.root')) and not any((results / name).exists() for name in
                ('analysis.txt', 'output-qc.json', 'mixing-qc.json')),
            'Verified-empty completion contains physics output or analysis evidence')
    manifest = json.loads((results / 'manifest.json').read_text())
    require(manifest.get('status') == state, 'Empty worker status/manifest differ')
    provenance = manifest.get('provenance', {})
    require(provenance.get('worker_sha256') == WORKER_SHA256
            and provenance.get('config_verified_sha256') == config_sha,
            'Empty proof is not from the pinned worker and config')
    artifacts = manifest.get('artifacts', {})
    required = {'status.json', 'empty-input-coverage.json', 'probe-summary.json',
                'signal_ids.tsv', 'inputs.txt', 'grouped-config.json', 'site-evidence.json'}
    required.update('probes/%02d/%s' % (i, name) for i in range(count)
                    for name in ('probe.txt', 'signal_ids.tsv'))
    require(isinstance(artifacts, dict) and required <= set(artifacts),
            'Incomplete empty-coverage artifact manifest')
    for name, record in artifacts.items():
        path = results / str(safe_path(name))
        require(path.is_file() and not path.is_symlink()
                and path.stat().st_size == record.get('bytes')
                and digest(path) == record.get('sha256'), 'Empty artifact changed: ' + name)
    coverage_path = results / 'empty-input-coverage.json'
    require(digest(coverage_path) == state.get('coverage_sha256'), 'Empty coverage sidecar changed')
    coverage = json.loads(coverage_path.read_text())
    config = json.loads((results / 'grouped-config.json').read_text())
    require(digest(results / 'grouped-config.json') == config_sha
            and config == provenance.get('config') and config.get('expected_files') == count,
            'Empty coverage config differs from selected group')
    require((results / 'inputs.txt').read_text().splitlines() == selected
            and coverage.get('inputs_sha256') == config.get('inputs_sha256') == digest(results / 'inputs.txt'),
            'Empty coverage inputs differ from frozen selection')
    expected = dict(status=label, campaign=campaign, attempt=attempt, expected_files=count,
                    verified_empty_files=count, total_entries=0, unique_physical_ids=0,
                    config_sha256=config_sha, pair_sha256=config['pair_sha256'],
                    worker_sha256=WORKER_SHA256)
    require(all(coverage.get(key) == value for key, value in expected.items())
            and all(coverage.get(key) is False for key in
                    ('analyzer_invoked', 'ordinary_eec_success', 'histogram_output')),
            'Incomplete or mismatched empty coverage sidecar')
    site = json.loads((results / 'site-evidence.json').read_text())
    require(coverage.get('site_evidence') == site and site.get('site') == 'T2_US_Nebraska',
            'Empty coverage lacks matching Nebraska site evidence')
    probe_path = results / 'probe-summary.json'
    probe = json.loads(probe_path.read_text())
    require(coverage.get('probe_summary_sha256') == digest(probe_path)
            and probe.get('status') == 'PASS' and probe.get('completed_files') == count
            and probe.get('total_entries') == probe.get('unique_physical_ids') == 0
            and coverage.get('files') == probe.get('files')
            and len(probe.get('files', [])) == count, 'Incomplete empty probe coverage')
    for i, record in enumerate(probe['files']):
        directory = results / 'probes' / ('%02d' % i)
        parsed = module.parse_forest_probe((directory / 'probe.txt').read_text())
        require(record.get('index') == i and record.get('url') == selected[i]
                and record.get('forest_entries') == 0 and record.get('empty_schema_verified') is True
                and record.get('probe_classification') == 'SYNCHRONIZED_EMPTY_SCHEMA_VERIFIED'
                and parsed.get('empty_schema_verified') is True and parsed.get('entries') == 0
                and digest(directory / 'probe.txt') == record.get('probe_log_sha256')
                and digest(directory / 'signal_ids.tsv') == record.get('signal_ids_sha256'),
                'Missing or invalid per-file empty schema proof')
        require(not any(line.strip() and not line.startswith('#')
                        for line in (directory / 'signal_ids.tsv').read_text().splitlines()),
                'Empty input contains physical event identities')
    require(not any(line.strip() and not line.startswith('#')
                    for line in (results / 'signal_ids.tsv').read_text().splitlines()),
            'Empty group contains physical event identities')
    return coverage


def execute(base, campaign, attempt, index, expected_bundle, executable=None):
    require(re.fullmatch(r'[A-Za-z0-9_-]+', campaign) and re.fullmatch(r'\d+\.\d+', attempt),
            'Invalid campaign/attempt identity')
    require(type(index) is int and index >= 0, 'Invalid group index')
    result = base / ('results_' + str(index))
    require(not result.exists(), 'Refusing to overwrite existing indexed results')
    result.mkdir()
    report = dict(status='STARTING', campaign=campaign, attempt=attempt, group_index=index,
                  index_base=0, group_size=GROUP_SIZE, bundle_sha256=expected_bundle,
                  started_utc=utc())
    child = base / 'grouped-run'
    code = 1
    try:
        verify_bundle(base, expected_bundle, executable or Path(__file__).resolve())
        module = load_worker(base / 'grouped_oo_worker_v2.py')
        report['site_evidence'] = module.site_gate(base)
        report['stage'] = 'BUNDLE_VERIFIED_SITE_CONFIRMED'
        template = json.loads((base / 'grouped-config.template.json').read_text())
        require(template.get('schema_version') == 1 and template.get('campaign') == campaign,
                'Config template campaign/schema mismatch')
        require(template.get('payload_file') == 'payload.tar.gz', 'Unexpected template payload filename')
        require(template.get('payload_sha256') == digest(base / 'payload.tar.gz'),
                'Config template is not bound to frozen seed payload')
        selected, start, full_count = select_group(base / 'campaign-inputs.txt', index)
        report.update(group_size=len(selected), group_max_size=GROUP_SIZE,
                      input_start_index=start, input_end_index_exclusive=start+len(selected),
                      input_indices=list(range(start, start+len(selected))), signal_inputs=selected,
                      full_dataset_files=full_count,
                      full_dataset_groups=(full_count+GROUP_SIZE-1)//GROUP_SIZE,
                      input_manifest_sha256=digest(base / 'campaign-inputs.txt'),
                      template_sha256=digest(base / 'grouped-config.template.json'),
                      seed_payload_sha256=digest(base / 'payload.tar.gz'),
                      grouped_worker_sha256=WORKER_SHA256,
                      factory_wrapper_sha256=digest(executable or Path(__file__).resolve()))
        require(not child.exists(), 'Refusing to reuse grouped child directory')
        child.mkdir()
        derived, effective_manifest = derive_payload(base, child, selected, module)
        report.update(derived)
        (child / 'inputs.txt').write_text('\n'.join(selected) + '\n')
        config = dict(template)
        config.update(payload_sha256=derived['effective_payload_sha256'],
                      inputs_sha256=derived['selected_inputs_sha256'], expected_files=len(selected))
        atomic_json(child / 'grouped-config.json', config)
        effective_config_sha = digest(child / 'grouped-config.json')
        report['effective_config_sha256'] = effective_config_sha
        shutil.copyfile(child / 'inputs.txt', result / 'effective-inputs.txt')
        shutil.copyfile(child / 'grouped-config.json', result / 'effective-grouped-config.json')
        shutil.copyfile(effective_manifest, result / 'effective-payload-files.sha256')
        atomic_json(result / 'seed-provenance.json', report)
        report['stage'] = 'RUNNING_GROUPED_WORKER'
        atomic_json(result / 'factory-execution.json', report)
        with (result / 'grouped-worker.stdout.log').open('w') as log:
            code = subprocess.run([sys.executable, str(base / 'grouped_oo_worker_v2.py'),
                                   campaign, attempt, effective_config_sha],
                                  cwd=child, stdout=log, stderr=subprocess.STDOUT).returncode
        report['grouped_worker_exit_code'] = code
        require(code == 0, 'Grouped worker failed; retained diagnostics require review')
        state = json.loads((child / 'results/status.json').read_text())
        if state.get('status') == 'VERIFIED_EMPTY_INPUT_COVERAGE':
            verified_empty_coverage(child / 'results', state, campaign, attempt,
                                    effective_config_sha, selected, module)
            report.update(status='VERIFIED_EMPTY_INPUT_COVERAGE', stage='VERIFIED_EMPTY_INPUT_COVERAGE',
                          verified_empty_files=len(selected), total_forest_entries=0,
                          analyzer_invoked=False, ordinary_eec_success=False, histogram_output=False,
                          physics_output_expected=False, coverage_artifact='empty-input-coverage.json',
                          coverage_sha256=state['coverage_sha256'])
        else:
            require(state.get('status') == 'SUCCESS' and state.get('exit_code') == 0,
                    'Grouped worker did not publish successful completion status')
            require((child / 'results/histograms.root').is_file()
                    and (child / 'results/manifest.json').is_file(), 'Missing completed worker artifacts')
            report['stage'] = 'SUPPORT_WINDOW_QC'
            support = support_window_qc(child / 'results/output-qc.json', result / 'support-window-qc.json')
            report['support_window_qc'] = support['status']
            report.update(status='SUCCESS', stage='SUCCESS')
        code = 0
    except Exception as error:
        report.update(status='FAIL', error=type(error).__name__ + ': ' + str(error))
        (result / 'factory-error.txt').write_text(traceback.format_exc())
        code = code if 0 < code < 256 else 1
    finally:
        try:
            if (child / 'results').is_dir():
                for path in (child / 'results').iterdir():
                    destination = result / path.name
                    require(not destination.exists(), 'Indexed artifact collision: ' + path.name)
                    shutil.move(str(path), destination)
        except Exception as error:
            report.update(status='FAIL', transfer_error=type(error).__name__ + ': ' + str(error))
            code = 1
        report.update(exit_code=code, finished_utc=utc())
        artifacts = {}
        for path in sorted(result.rglob('*')):
            if path.is_file() and path.name != 'factory-execution.json':
                artifacts[str(path.relative_to(result))] = dict(bytes=path.stat().st_size, sha256=digest(path))
        report['artifacts'] = artifacts
        report['physics_closure'] = 'NOT_ASSESSED_BY_FACTORY_EXECUTION'
        atomic_json(result / 'factory-execution.json', report)
        print(json.dumps({key: value for key, value in report.items()
                          if key not in ('artifacts', 'file_sha256_before', 'file_sha256_after')}),
              flush=True)
    return code


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign')
    parser.add_argument('attempt')
    parser.add_argument('group_index', type=int)
    parser.add_argument('bundle_sha256')
    args = parser.parse_args()
    raise SystemExit(execute(Path.cwd().resolve(), args.campaign, args.attempt,
                             args.group_index, args.bundle_sha256))
