#!/usr/bin/env python3
"""Validate the small Run-3 pilot payload without opening a forest or scheduler."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import tempfile
from urllib.parse import urlsplit


def card_values(path):
    values = {}
    for line in Path(path).read_text().splitlines():
        fields = line.split('#', 1)[0].split()
        if not fields:
            continue
        if fields[0] in values:
            raise ValueError('Duplicate card key: ' + fields[0])
        values[fields[0]] = ' '.join(fields[1:])
    return values


def canonical(url):
    parsed = urlsplit(url)
    if parsed.scheme != 'root' or parsed.hostname != 'xrootd-local.unl.edu' or parsed.port not in (None, 1094) or parsed.query or parsed.fragment:
        raise ValueError('Expected complete Nebraska XRootD URL')
    path = '/' + parsed.path.lstrip('/')
    if not re.fullmatch(r'/store/[A-Za-z0-9_./-]+/(?:HiForestMiniAOD|L1_object_data)_[0-9]+\.root', path) or any(x in ('.', '..') for x in path.split('/')):
        raise ValueError('Unsafe forest path')
    return path


def urls(path):
    return [canonical(line.split('#', 1)[0].strip()) for line in Path(path).read_text().splitlines() if line.split('#', 1)[0].strip()]


def audit_lookup(path, card, donor_paths, signal_ids=None):
    """Stream only the explicitly supplied table; SQLite scratch stays local."""
    meta, files, counts = {}, [], []
    total = eligible = duplicates = overlap = 0
    signal = set()
    if signal_ids is not None:
        for line in Path(signal_ids).read_text().splitlines():
            if line.startswith('#') or not line.strip():
                continue
            key = tuple(int(x) for x in line.split())
            if len(key) != 3 or key in signal:
                raise ValueError('Missing or duplicate physical signal identity')
            signal.add(key)
    with tempfile.TemporaryDirectory(prefix='eec-lookup-audit-') as tmp:
        db = sqlite3.connect(str(Path(tmp) / 'ids.sqlite'))
        db.execute('CREATE TABLE ids (run INTEGER, lumi INTEGER, evt TEXT, PRIMARY KEY(run,lumi,evt)) WITHOUT ROWID')
        previous = (-1, -1)
        with Path(path).open() as stream:
            if stream.readline().strip() != '# EEC_MIXING_LOOKUP_V1':
                raise ValueError('Unknown lookup format')
            for line in stream:
                if line.startswith('# META '):
                    key, value = line[7:].strip().split('=', 1)
                    if key in meta:
                        raise ValueError('Duplicate lookup metadata: ' + key)
                    meta[key] = value
                elif line.startswith('# FILE '):
                    index, count, name = line[7:].split()
                    if int(index) != len(files) or int(count) <= 0:
                        raise ValueError('Invalid lookup file index/count')
                    files.append(name)
                    counts.append(int(count))
                elif line.startswith('#') or not line.strip():
                    continue
                else:
                    row = line.split()
                    if len(row) != 23:
                        raise ValueError('Malformed lookup row')
                    fi, entry, run, lumi, evt, physical = map(int, row[:6])
                    if not 0 <= fi < len(counts) or entry != (previous[1]+1 if fi == previous[0] else 0) or fi not in (previous[0], previous[0]+1) or entry >= counts[fi]:
                        raise ValueError('Out-of-order, duplicated or out-of-range lookup entry')
                    if previous[0] >= 0 and fi != previous[0] and previous[1]+1 != counts[previous[0]]:
                        raise ValueError('Missing lookup entries')
                    previous = fi, entry
                    if physical != 1 or run <= 0 or lumi <= 0:
                        raise ValueError('Run-3 donors require physical run/lumi/event IDs')
                    total += 1
                    if row[13] == '1' and row[14] == '1':
                        eligible += 1
                        try:
                            db.execute('INSERT INTO ids VALUES (?,?,?)', (run, lumi, str(evt)))
                        except sqlite3.IntegrityError:
                            duplicates += 1
                        overlap += (run, lumi, evt) in signal
        db.close()
    if files != donor_paths or len(set(files)) != len(files):
        raise ValueError('Lookup/list canonical file order differs or repeats')
    expected = dict(DataType=card['DataType'], MegaSkimMixing='0', ZVertexCut=card['ZVertexCut'],
                    DonorTriggerSelection='8', DonorPolicy='v2_oo_mb_pp_zb', ApplyJetVeto=card['ApplyJetVeto'],
                    JetVetoMapFile=card['JetVetoMapFile'], JetVetoMapHistogram=card['JetVetoMapHistogram'],
                    JetVetoPtConvention=card['JetVetoPtConvention'], Run3JetID=card['Run3JetID'], Run3JetIDTable=card['Run3JetIDTable'])
    if card['DataType'] == '9':
        expected['TriggerSelection'] = card['TriggerSelection']
    for key, value in expected.items():
        if meta.get(key) != value:
            raise ValueError('Stale lookup metadata: ' + key)
    if total != int(meta['NumEvents']) or len(files) != int(meta['NumFiles']) or sum(counts) != total:
        raise ValueError('Lookup body/header event counts differ')
    if eligible - duplicates < 2:
        raise ValueError('Fewer than two distinct eligible physical donors')
    return dict(files=len(files), rows=total, eligible_rows=eligible, duplicate_eligible_physical_ids=duplicates,
                distinct_eligible_physical_ids=eligible-duplicates, signal_ids_checked=len(signal),
                signal_donor_overlap_rows=overlap,
                overlap_status='BOUNDED_SIGNAL_IDS_CHECKED' if signal_ids is not None else 'PENDING_WORKER_SIGNAL_IDS',
                donor_policy=meta['DonorPolicy'])


def payload(repo, card_path):
    c = card_values(card_path)
    expected = dict(McCorrelationType='0', JetType='1', JetAxis='1', JetUncertainty='0', Run3JEC='1',
                    Run3TrackSelection='Nominal', ApplyJetVeto='1', SmearDeltaR='0', SmearEnergyWeight='0')
    if c.get('DataType') not in ('9', '11') or c.get('BackgroundMethods') not in ('0', '6'):
        raise ValueError('Only Run-3 OO/ppRef nominal data with BackgroundMethods 0/6 supported')
    for key, value in expected.items():
        if c.get(key) != value:
            raise ValueError('Unsupported card setting: ' + key)
    oxygen = c['DataType'] == '9'
    if not oxygen and c.get('Run3UsePpL1FastJet', '0') != '0':
        raise ValueError('L1FastJet requires a separate dependency/schema review')
    files = ['jetEnergyCorrections/CorrectionNotAppliedPF.txt']
    if oxygen:
        files += ['jetEnergyCorrections/OO2025/Prompt25HIOO_V1_MC_L2Relative_AK4PF.txt',
                  'trackCorrectionTables/OO2025/Eff_OO_2025_Hijing_MB_Centrality_fromHihfpf_NoPU_3D_Nominal_Official_18Nov2025.root']
    else:
        files += ['jetEnergyCorrections/pp2024/Prompt24HIpp_V2_MC_L2Relative_AK4PF.txt',
                  'jetEnergyCorrections/pp2024/Prompt24HIpp_V1_DATA_L2Residual_AK4PF.txt',
                  'trackCorrectionTables/pp2024/Eff_ppref_2024_Pythia_QCD_pThat15_NopU_2D_Nominal_Official.root']
    for key, prefix in (('JetVetoMapFile', 'jetVetoMaps'), ('Run3TrackPairCorrectionFile', 'trackCorrectionTables')):
        value = c.get(key, '')
        if not re.fullmatch(prefix + r'/[A-Za-z0-9_./-]+\.root', value) or '..' in value:
            raise ValueError('Unsafe payload path: ' + key)
        files.append(value)
    report = dict(data_type=int(c['DataType']), background_methods=int(c['BackgroundMethods']))
    if c['BackgroundMethods'] == '6':
        for key, value in dict(JetRadius='0.4', TriggerSelection='8', MegaSkimMixing='0', SkipCovarianceMatrix='0',
                               DisableTrackPairEfficiencyCorrection='0').items():
            if c.get(key) != value:
                raise ValueError('Preliminary mixing pilot requires ' + key + '=' + value)
        if c.get('MinPairTrackPt') not in ('0.5', '1', '1.0', '2', '2.0'):
            raise ValueError('Preliminary mixing pilot requires MinPairTrackPt in {0.5, 1, 2}')
        amplitude = float(c.get('TrackEfficiencyVariation', 'nan'))
        if not 0 <= amplitude < 1 or (amplitude > 0 and not c.get('Run3TrackEfficiencyUncertaintySource')):
            raise ValueError('Nonzero Run-3 tracking/pair input requires a supported amplitude and source provenance')
        report['weight_uncertainty_status'] = 'IMPLEMENTED_INPUT_SUPPLIED' if amplitude > 0 else 'NOT_EVALUATED_MISSING_INPUT'
        bound = int(c.get('MixingMaxWideningStep', '-1'))
        if bound < 0:
            raise ValueError('Preliminary pilot needs explicit bounded MixingMaxWideningStep')
        donor = c.get('MixingFileList', '')
        if not re.fullmatch(r'mixingFileList/[A-Za-z0-9_-]+\.txt', donor):
            raise ValueError('Explicit mixing list required')
        if c.get('MixingLookupTable', donor + '.lookup.tsv') != donor + '.lookup.tsv':
            raise ValueError('Pilot lookup must be the validated donor-list sidecar')
        files += [donor, donor + '.lookup.tsv']
        report['mixing'] = audit_lookup(repo / (donor + '.lookup.tsv'), c, urls(repo / donor))
        report['max_widening_step'] = bound
    hashes = {}
    for name in files:
        path = repo / name
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError('Missing active payload: ' + name)
        digest = hashlib.sha256()
        with path.open('rb') as stream:
            for block in iter(lambda: stream.read(1024*1024), b''):
                digest.update(block)
        hashes[name] = digest.hexdigest()
    report['sha256'] = hashes
    return files, report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('repo', type=Path)
    p.add_argument('card', type=Path)
    p.add_argument('--files-out', type=Path, required=True)
    p.add_argument('--report', type=Path, required=True)
    args = p.parse_args()
    files, report = payload(args.repo, args.card)
    args.files_out.write_text('\n'.join(files) + '\n')
    args.report.write_text(json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    main()
