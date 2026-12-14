#!/usr/bin/env python3
"""Check lookup use and bounded mixing; ROOT occupancy is checked separately."""
import argparse
import json
from pathlib import Path
import re

from payload_contract import audit_lookup, card_values, urls

LOAD_PREFIX = 'EECAnalyzer: Loaded prebuilt mixing lookup table '
LOAD = re.compile(re.escape(LOAD_PREFIX) +
                  r'(?P<path>\S+) \((?P<events>\d+) donor events across '
                  r'(?P<files>\d+) files; 0 donor ROOT files opened at startup\)\.')
SUMMARY_PREFIX = 'MixingLookup summary:'
SUMMARY = re.compile(re.escape(SUMMARY_PREFIX) +
    r' requests=(?P<requests>\d+) matched=(?P<matched>\d+)'
    r' widened=(?P<widened>\d+) maxWideningStep=(?P<maxWideningStep>\d+)'
    r' failed=(?P<failed>\d+) skippedUnmatchedJets=(?P<skippedUnmatchedJets>\d+)'
    r' duplicatePhysicalSkipped=(?P<duplicatePhysicalSkipped>\d+)')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique_match(lines, prefix, pattern):
    rows = [line for line in lines if line.startswith(prefix)]
    require(len(rows) == 1, 'Expected exactly one diagnostic: ' + prefix)
    match = pattern.fullmatch(rows[0])
    require(match is not None, 'Malformed diagnostic: ' + prefix)
    return match.groupdict()


def check(work, log, report):
    card = card_values(work / 'card.input')
    contract = json.loads((work / 'payload-contract.json').read_text())
    background = int(card['BackgroundMethods'])
    report.update(background_methods=background, data_type=int(card['DataType']))
    require(contract['background_methods'] == background and
            contract['data_type'] == int(card['DataType']), 'Card/contract mismatch')
    if background == 0:
        report['status'] = 'NOT_REQUESTED'
        return
    require(background == 6, 'Unsupported pilot mixing mode')
    text = log.read_text()
    require('falling back to single-handle metadata scan' not in text,
            'Fallback donor scan detected')
    lines = text.splitlines()
    loaded = unique_match(lines, LOAD_PREFIX, LOAD)
    counters = {k: int(v) for k, v in unique_match(lines, SUMMARY_PREFIX, SUMMARY).items()}
    report['counters'] = counters
    donor = card['MixingFileList']
    lookup = card['MixingLookupTable']
    require(lookup == donor + '.lookup.tsv' and loaded['path'] == lookup,
            'Loaded lookup differs from validated sidecar')
    require(not Path(donor).is_absolute() and '..' not in Path(donor).parts,
            'Donor list must be within payload')
    requests, matched, failed = (counters[k] for k in ('requests', 'matched', 'failed'))
    report['failure_ratio'] = failed / requests if requests else None
    require(requests > 0 and matched > 0, 'No successful mixing requests')
    require(requests == matched + failed, 'Inconsistent matching counters')
    require(counters['skippedUnmatchedJets'] == failed, 'Inconsistent skipped-jet count')
    require(counters['widened'] <= matched, 'Widened count exceeds matched count')
    bound = int(card['MixingMaxWideningStep'])
    require(bound >= 0 and counters['maxWideningStep'] <= bound,
            'Widening exceeded configured bound')
    audit = audit_lookup(work / lookup, card, urls(work / donor), work / 'signal_ids.tsv')
    report['lookup_audit'] = audit
    require(audit['signal_ids_checked'] > 0, 'No physical signal identities checked')
    require(audit['rows'] == int(loaded['events']) and audit['files'] == int(loaded['files']),
            'Loaded lookup counts differ from audited table')
    report['signal_donor_overlap_policy'] = (
        'Overlap reported; analyzer excludes physical self-matches. '
        'This audit does not independently record selected pair identities.')
    report['histogram_validation'] = 'REQUIRED_SEPARATELY'
    report['status'] = 'PASS'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('work', 'log', 'report'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    report = {'status': 'FAIL'}
    try:
        check(args.work, args.log, report)
    except Exception as error:
        report.update(status='FAIL', error=type(error).__name__ + ': ' + str(error))
    args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    print(json.dumps(report, allow_nan=False))
    return int(report['status'] == 'FAIL')


if __name__ == '__main__':
    raise SystemExit(main())
