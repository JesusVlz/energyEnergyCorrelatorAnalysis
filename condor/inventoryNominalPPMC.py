#!/usr/bin/env python3
"""Freeze nominal pp MC canonical receipts from an original/fast continuation.

Missing tasks remain explicitly PARTIAL. Only the immutable completion plan's
canonical choice is eligible; orphan attempts and nonnominal cards are excluded.
Each ROOT payload is fully hashed again by mergeNewOOMC when it is staged.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import datetime as dt
import json
from pathlib import Path
import shutil
import tarfile

import statusFastPPMC as status
from mergeNewOOMC import digest, save, totals


def inspect(args):
    row, manifest, manifest_sha, archive_sha, configs = args
    index, cid = status.key(row)
    receipt_path = status.local_url(row['receipt_url'])
    if not receipt_path.exists():
        attempt_dir = receipt_path.parent / ('job%05d' % index)
        roots = list(attempt_dir.glob('attempt_*/*.root')) if attempt_dir.exists() else []
        return dict(state='MISSING', index=index, card_id=cid,
                    receipt_path=str(receipt_path), orphan_root_paths=list(map(str, roots)))
    receipt = status.load(receipt_path)
    if row.get('receipt_sha256'):
        status.require(digest(receipt_path) == row['receipt_sha256'], 'Frozen receipt changed')
    artifacts = status.validate_receipt(receipt, configs[cid], index, manifest, manifest_sha, archive_sha)
    for artifact in artifacts:
        path = status.local_url(artifact['url'])
        status.require(path.is_file() and path.stat().st_size == artifact['size_bytes'],
                       'Canonical artifact missing/changed: ' + str(path))
    return dict(state='PASS', index=index, card_id=cid, receipt=receipt,
                receipt_path=str(receipt_path), receipt_sha256=digest(receipt_path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--production', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    production, output = args.production.resolve(), args.output.resolve()
    plan = status.load(production/'continuation.json')
    completion = status.load(production/'completion_plan.json')
    original = status.load(production/'original_manifest.json')
    manifest = status.load(production/'manifest.json')
    grouping = status.load(production/'original_grouping.json')
    status.require(digest(production/'manifest.json') == plan['analysis_manifest_sha256'], 'Manifest binding differs')
    status.require(digest(production/'original_manifest.json') == plan['original_manifest']['sha256'], 'Original binding differs')
    status.require(digest(production/'original_grouping.json') == plan['original_grouping']['sha256'], 'Grouping binding differs')
    status.require(manifest['inputs'] == original['inputs'], 'Continuation source list differs')
    configs = {c['id']:c for c in manifest['configurations']}
    old_configs = {c['id']:c for c in original['configurations']}
    for cid, config in configs.items():
        status.require(config['settings'] == old_configs[cid]['settings'] and
                       config['card_sha256'] == old_configs[cid]['card_sha256'], 'Physics card differs')
    nominal = {cid:c for cid,c in configs.items() if c['submit_enabled'] and c['settings']['Run3TrackSelection'] == ['Nominal']}
    allowed = {(i,cid) for i in range(len(manifest['inputs'])) for cid in nominal}
    rows = completion['original_products'] + completion['new_products']
    selected = [r for r in rows if r['card_id'] in nominal]
    status.require(len(selected) == len(allowed) and {status.key(r) for r in selected} == allowed, 'Duplicate/missing completion choices')
    old_keys = {status.key(r) for r in completion['original_products']}
    requests=[]
    for row in selected:
        index,cid=status.key(row)
        old_url=old_configs[cid]['output_url']+'/job%05d.run.json'%index
        new_url=configs[cid]['output_url']+'/job%05d.run.json'%index
        chosen_old=status.key(row) in old_keys or row['receipt_url']==old_url
        status.require(row['receipt_url']==(old_url if chosen_old else new_url), 'Noncanonical completion choice')
        other=status.local_url(new_url if chosen_old else old_url)
        status.require(not other.exists(), 'Unresolved duplicate original/continuation canonical: '+str(other))
        requests.append((row, original if chosen_old else manifest,
                         plan['original_manifest']['sha256'] if chosen_old else plan['analysis_manifest_sha256'],
                         grouping['archive_sha256'] if chosen_old else plan['archive_sha256'],
                         old_configs if chosen_old else configs))
    with ThreadPoolExecutor(max_workers=8) as pool:
        inspected=list(pool.map(inspect,requests))
    passed=[r for r in inspected if r['state']=='PASS']
    missing=[r for r in inspected if r['state']=='MISSING']
    provenance=output/'provenance'
    provenance.mkdir(parents=True,exist_ok=True)
    for name in ('manifest.json','original_manifest.json','original_grouping.json','continuation.json','completion_plan.json','reuse_audit.json'):
        shutil.copy2(production/name,provenance/name)
    cards=provenance/'cards';cards.mkdir(exist_ok=True)
    with tarfile.open(production/'analysis_payload.tar.gz') as archive:
        for cid,config in configs.items():
            if config['settings']['Run3TrackSelection'] != ['Nominal']: continue
            data=archive.extractfile('analysis/'+config['card']).read()
            target=cards/(cid+'.input');target.write_bytes(data)
            status.require(digest(target)==config['card_sha256'], 'Frozen card checksum differs')
    units=[]
    for cid,config in nominal.items():
        products=([('A.root',cid,'A'),('B.root',cid,'B')] if config['producer']=='folded' else
                  [('pairs.native__reco.root',cid,'raw'),('pairs.native__gen.root',config['paired_card'],'raw')]
                  if config['producer']=='pairs' else [('raw.root',cid,'raw')])
        selected_receipts=sorted((r for r in passed if r['card_id']==cid),key=lambda r:r['index'])
        indices=[r['index'] for r in selected_receipts]
        source_events=sum(manifest['inputs'][i]['entries'] for i in indices)
        complete=len(indices)==len(manifest['inputs'])
        for artifact_name,effective_cid,fold in products:
            records=[]
            for row in selected_receipts:
                receipt=row['receipt'];index=row['index']
                artifact=next(a for a in receipt['artifacts'] if a['name']==artifact_name)
                if config['producer']=='folded':
                    validation=next(v for v in receipt['validation'] if v['fold']==fold)
                elif config['producer']=='pairs':
                    validation=next(v for v in receipt['validation'] if v['card_id']==effective_cid)
                else: validation=receipt['validation'][0]
                coverage=validation['coverage']; entries=coverage['histogram_entries']
                records.append(dict(index=index,shard=index,artifact=artifact_name,path=str(status.local_url(artifact['url'])),
                    url=artifact['url'],size_bytes=artifact['size_bytes'],sha256=artifact['sha256'],
                    expected_totals=dict(all_events=coverage['processed_events'],inclusive_jet_entries=entries['inclusiveJet'],eec_entries=entries['energyEnergyCorrelator']),
                    source_input=manifest['inputs'][index],source_entries=coverage['source_entries'],
                    full_source_entries=manifest['inputs'][index]['entries'],processed_events=coverage['processed_events'],
                    receipt_path=row['receipt_path'],receipt_sha256=row['receipt_sha256'],job_sha256=receipt['job_sha256'],
                    producer_campaign=receipt['campaign'],producer_manifest_sha256=receipt['runtime_manifest_sha256'],
                    producer_archive_sha256=receipt['archive_sha256']))
            if not records: continue
            effective=configs[effective_cid]
            unit=dict(id=effective_cid+'__'+fold,card_id=effective_cid,producer_card_id=cid,producer=config['producer'],artifact=artifact_name,
                fold=fold,scope='complete' if complete else 'partial',sample='ppMC',status='COMPLETE' if complete else 'PARTIAL',
                complete=complete,partial=not complete,expected_source_files=len(manifest['inputs']),expected_full_source_events=manifest['source_entries'],
                indices=indices,covered_indices=indices,missing_indices=sorted(set(range(len(manifest['inputs'])))-set(indices)),
                source_file_count=len(indices),source_events=source_events,covered_source_events=source_events,
                processed_events=sum(r['processed_events'] for r in records),all_sources_uncapped=True,
                input_count=len(records),input_bytes=sum(r['size_bytes'] for r in records),bundle_bytes=0,
                expected_totals=totals(records),card=str(cards/(effective_cid+'.input')),card_sha256=effective['card_sha256'],
                settings=effective['settings'],records=records)
            units.append(unit)
    receipt_snapshot={r['receipt_path']:dict(sha256=r['receipt_sha256'],receipt=r['receipt']) for r in passed}
    save(provenance/'canonical_receipts.json',receipt_snapshot)
    summary=dict(status='PARTIAL' if missing else 'COMPLETE',checked_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        expected_nominal_tasks=len(allowed),canonical_nominal_tasks=len(passed),missing_nominal_tasks=len(missing),
        orphan_root_files=sum(len(r['orphan_root_paths']) for r in missing),units=len(units),
        input_root_bytes=sum(u['input_bytes'] for u in units),
        per_card=[dict(card_id=c,inputs=sum(r['card_id']==c for r in passed),expected_inputs=len(manifest['inputs'])) for c in nominal],
        missing=missing)
    save(provenance/'coverage.json',summary)
    inventory=dict(schema_version=1,created_utc=summary['checked_utc'],system='ppMC',selection='Run3TrackSelection Nominal',
        source_campaigns=[original['tag'],manifest['tag']],source_production=str(production),units=units,
        audit_summary={k:v for k,v in summary.items() if k not in ('missing','per_card')},
        limitations=['Only canonical PASS receipts selected; no orphan attempts merged.',
                    'PARTIAL categories have different forest coverage; compare only after accounting for the stored covered_indices and exposure.',
                    'This merge/projection does not qualify physics closure or a tracking correction table.'])
    save(provenance/'input_inventory.json',inventory)
    print(json.dumps({k:v for k,v in summary.items() if k not in ('missing','per_card')},indent=2),flush=True)


if __name__=='__main__': main()
