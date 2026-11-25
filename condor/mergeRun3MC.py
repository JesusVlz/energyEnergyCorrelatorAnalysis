#!/usr/bin/env python3
"""Merge frozen Run-3 MC shards per card, with receipt and ROOT-bin validation."""
import argparse
import concurrent.futures
import datetime as dt
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from urllib.parse import urlsplit


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    checksum = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            checksum.update(block)
    return checksum.hexdigest()


def write_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def eos_url(path):
    require(str(path).startswith('/eos/cms/'), 'Expected CMS EOS destination')
    return 'root://eoscms.cern.ch/' + str(path)


def receipt_entry(record, config, manifest, index):
    inputs = manifest['samples'][config['sample']]['shards'][index]
    identity = {'campaign': manifest['tag'], 'card_id': config['id'], 'shard': index,
                'archive_sha256': manifest['archive_sha256'],
                'card_sha256': config['card_sha256'], 'inputs': inputs,
                'output_url': config['output_url'] + '/job%05d.root' % index}
    require(record.get('status') == 'PASS', 'Unsuccessful production receipt')
    require(all(record.get(k) == v for k, v in identity.items()),
            'Receipt differs from frozen campaign/card/shard/input identity')
    expected_hash = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    require(record.get('job_sha256') == expected_hash, 'Receipt job identity checksum mismatch')
    require(type(record.get('output_size')) is int and record['output_size'] > 0,
            'Invalid production output size')
    require(re.fullmatch('[a-f0-9]{64}', record.get('output_sha256', '')),
            'Invalid production output checksum')
    validation = record['validation']
    entries = validation['source_entries']
    require(len(entries) == len(inputs) and all(type(n) is int and n > 0 for n in entries),
            'Invalid source entry counts')
    cap = int(config['settings']['MaxEventsPerFile'][0])
    events = sum(min(n, cap) if cap else n for n in entries)
    require(events == validation['expected_events'] == validation['processed_events'],
            'Production receipt event coverage mismatch')
    histograms = validation['histogram_entries']
    return {'shard': index, 'url': identity['output_url'],
            'path': '/' + urlsplit(identity['output_url']).path.lstrip('/'),
            'size_bytes': record['output_size'], 'sha256': record['output_sha256'],
            'job_sha256': expected_hash, 'input_urls': [i['url'] for i in inputs],
            'source_entries': entries, 'expected_totals': {
                'all_events': events, 'inclusive_jet_entries': histograms['inclusiveJet'],
                'eec_entries': histograms['energyEnergyCorrelator']}}


def normalize_v6_artifact(record, config, manifest, index, fold):
    """Normalize one canonical production receipt; never merge pilot artifacts."""
    require(config['settings']['MaxEventsPerFile']==['0'], 'Production card is capped')
    identity=dict(campaign=manifest['tag'],card_id=config['id'],phase='production',shard=index,
                  archive_sha256=manifest['archive_sha256'],card_sha256=config['card_sha256'],
                  inputs=manifest['samples'][config['sample']]['shards'][index])
    require(record.get('status')=='PASS' and all(record.get(k)==v for k,v in identity.items()), 'Wrong v6 production identity')
    job_hash=hashlib.sha256(json.dumps(identity,sort_keys=True).encode()).hexdigest()
    require(record.get('job_sha256')==job_hash, 'Wrong v6 job digest')
    reports=record['validation']; labels=[r.get('fold','raw') for r in reports]
    require(labels==['raw'] if fold=='raw' else len(labels)==2 and set(labels)=={'A','B'}, 'Wrong native/fold reports')
    coverage=reports[labels.index(fold)]['coverage'];entries=coverage['source_entries']
    require(len(entries)==len(identity['inputs']) and all(type(n) is int and n>=0 for n in entries), 'Invalid source/fold entries')
    events=sum(entries)
    require(events>0 and events==coverage['expected_events']==coverage['processed_events'], 'Incomplete production coverage')
    artifacts=record['artifacts'];names=[a['name'] for a in artifacts]
    require(len(names)==len(set(names)), 'Duplicate artifact names')
    def artifact(name):
        require(name in names, 'Missing artifact '+name)
        a=artifacts[names.index(name)];url=urlsplit(a['url']);path=Path('/'+url.path.lstrip('/'))
        prefix=Path(manifest['output_root'])/config['sample']/config['id']/'production'/('job%05d'%index)
        require(url.scheme=='root' and url.netloc=='eoscms.cern.ch' and not url.query and not url.fragment and
                '..' not in path.parts and path.parent.parent==prefix and re.fullmatch('attempt_[a-f0-9]{32}',path.parent.name) and path.name==name,
                'Artifact outside exact production attempt')
        require(type(a['size']) is int and a['size']>0 and re.fullmatch('[a-f0-9]{64}',a['sha256']), 'Invalid artifact size/digest')
        return dict(url=a['url'],path=str(path),size_bytes=a['size'],sha256=a['sha256'])
    raw=artifact('raw.root' if fold=='raw' else fold+'_raw.root');bundle=artifact('artifacts.tar.gz')
    require(Path(raw['path']).parent==Path(bundle['path']).parent,'Mixed attempts')
    hist=coverage['histogram_entries']
    totals=dict(all_events=events,inclusive_jet_entries=hist['inclusiveJet'],eec_entries=hist['energyEnergyCorrelator'])
    require(all(isinstance(n,(int,float)) and math.isfinite(n) and n>=0 for n in totals.values()),'Invalid histogram counts')
    return dict(shard=index,**raw,job_sha256=job_hash,input_urls=[x['url'] for x in identity['inputs']],
                source_entries=entries,expected_totals=totals,bundleartifact=bundle)


def audit_v6_ledgers(records, config, work):
    """Audit original namespaced physical identities across every frozen shard."""
    import csv,gzip,io,sqlite3,tarfile
    from pathlib import PurePosixPath
    repo=Path(__file__).resolve().parents[1]
    sys.path.insert(0,str(repo/'validation/run3Pairs'))
    from pair_counts import event_key
    system='OO' if config['sample']=='OOMC' else 'pp'
    totals=[0,0]
    with tempfile.TemporaryDirectory(prefix='eec-merge-identities-') as temporary:
        db=sqlite3.connect(str(Path(temporary)/'ids.sqlite'))
        db.execute('CREATE TABLE ids(namespace TEXT,run TEXT,lumi TEXT,event TEXT,PRIMARY KEY(namespace,run,lumi,event)) WITHOUT ROWID')
        try:
            for entry in records:
                bundle=entry['bundleartifact'];path=Path(bundle['path'])
                require(path.stat().st_size==bundle['size_bytes'] and digest(path)==bundle['sha256'],'Changed ledger archive')
                with tarfile.open(path,'r:gz') as archive:
                    members=archive.getmembers();names=[m.name for m in members]
                    require(len(names)==len(set(names)) and all(not PurePosixPath(m.name).is_absolute() and '..' not in PurePosixPath(m.name).parts and (m.isfile() or m.isdir()) for m in members),'Unsafe archive members')
                    for i,url in enumerate(entry['input_urls']):
                        skim=json.load(archive.extractfile('artifacts/fold%d.json'%i))
                        require(skim['input']==url or skim['input']==('/'+urlsplit(url).path.lstrip('/')), 'Fold provenance input differs')
                        require(skim['processed_entries']==skim['input_entries'],'Capped fold ledger in production')
                        payload=archive.extractfile('artifacts/event_identity%d.csv.gz'%i).read()
                        require(hashlib.sha256(payload).hexdigest()==skim['ledger_sha256'],'Changed identity ledger')
                        counts=[0,0]
                        with gzip.open(io.BytesIO(payload),'rt') as stream:
                            for n,row in enumerate(csv.DictReader(stream)):
                                ids=tuple(int(row[k]) for k in ('run','lumi','event'))
                                key=event_key(dict(sample=system,sample_namespace=skim['sample_namespace'],id=ids));which=key%2
                                require(int(row['source_entry'])==n and int(row['event_key'])==key and int(row['fold'])==which and int(row['fold_entry'])==counts[which], 'Incorrect fold ledger')
                                try:db.execute('INSERT INTO ids VALUES(?,?,?,?)',(skim['sample_namespace'],*map(str,ids)))
                                except sqlite3.IntegrityError as error:raise ValueError('Duplicated physical event across shards') from error
                                counts[which]+=1
                        require(counts==skim['fold_entries'] and sum(counts)==skim['processed_entries'],'Incomplete identity ledger')
                        totals=[a+b for a,b in zip(totals,counts)]
                db.commit()
        finally:db.close()
    return dict(status='EXACT_PHYSICAL_IDENTITY_AND_FOLD_AUDIT_PASS',events=totals,embedding_source_reuse='NOT_PROVEN',algorithm_source_sha256=digest(repo/'validation/run3Pairs/pair_counts.py'))


def prepare_v6(production, work, manifest, output_subdir):
    from manageRun3MC import v6_receipt
    output=Path(manifest['output_root'])/output_subdir;configs=[];blocked=[]
    for config in manifest['configurations']:
        if not config['submit_enabled'] or config['family'] in manifest.get('superseded_families',[]):continue
        if config['family']=='P0':
            blocked.append(dict(id=config['id'],status='PAIR_EXPORTS_USE_COUNT_MERGER_NOT_ROOT_HADD'));continue
        folder=Path(manifest['output_root'])/config['sample']/config['id']/'production'
        expected=set(range(config['job_count']))
        available={int(p.name[3:8]) for p in folder.glob('job*.run.json') if re.fullmatch(r'job[0-9]{5}\.run\.json',p.name)}
        require(not available-expected,'Unexpected production shard receipt')
        missing=sorted(expected-available)
        if missing:
            blocked.append(dict(id=config['id'],status='PENDING_COMPLETE_PRODUCTION',missing_shards=missing,available_receipts=len(available)));continue
        records={fold:[] for fold in (('A','B') if config['producer']=='folded' else ('raw',))}
        for index in sorted(expected):
            receipt=folder/('job%05d.run.json'%index);record=v6_receipt(production,manifest,config,'production',index)
            require(record is not None,'Missing canonical production receipt')
            for fold,rows in records.items():
                entry=normalize_v6_artifact(record,config,manifest,index,fold)
                entry.update(receipt_path=str(receipt),receipt_sha256=digest(receipt));rows.append(entry)
        urls=[url for row in next(iter(records.values())) for url in row['input_urls']]
        require(len(urls)==len(set(urls)),'Duplicate signal file across shards')
        audit=audit_v6_ledgers(records['A'],config,work) if 'A' in records else dict(status='UNIQUE_FROZEN_INPUT_FILES',physical_event_overlap='NO_NATIVE_IDENTITY_LEDGER')
        for fold,rows in records.items():
            identity=config['id']+('__'+fold if fold!='raw' else '');target=output/config['sample']/identity
            configs.append(dict(id=identity,source_config_id=config['id'],fold=fold,sample=config['sample'],status='COMPLETE',
                card=str(production/config['card']),card_sha256=config['card_sha256'],expected_shards=config['job_count'],
                included_shards=sorted(expected),missing_shards=[],unreceipted_shards=[],inputs=rows,identity_audit=audit,
                output_path=str(target/(identity+'.root')),report_path=str(target/(identity+'.merge.json')),
                expected_totals={k:math.fsum(row['expected_totals'][k] for row in rows) for k in ('all_events','inclusive_jet_entries','eec_entries')}))
    plan=dict(schema_version=2,profile='preapproval-v6',campaign=manifest['tag'],archive_sha256=manifest['archive_sha256'],
        production_root=str(production),production_manifest_sha256=digest(production/'manifest.json'),output_root=str(output),
        created_utc=dt.datetime.now(dt.timezone.utc).isoformat(),partial_outputs_authorized=False,configurations=configs,blocked=blocked,
        tool_sha256={name:digest(Path(__file__).parent/name) for name in ('mergeRun3MC.py','merge_root.py','merge_data_worker.py','run3_mc_worker.py','frozen_input.py')},
        limitations=manifest['limitations']+['A/B merges remain separate; require both before downstream closure. Canonical configured veto map is copied once.'])
    write_json(work/'plan.json',plan)
    print(json.dumps(dict(status='READY' if configs else 'PENDING_COMPLETE_PRODUCTION',complete_groups=len(configs),pending_groups=len(blocked))),flush=True)
    return plan


def prepare(production, work, allow_partial, output_subdir="merged"):
    from manageRun3MC import verify
    manifest = verify(production)
    if manifest.get('profile')=='preapproval-v6':
        require(not allow_partial, 'v6 production merges require complete frozen coverage')
        return prepare_v6(production,work,manifest,output_subdir)
    output = Path(manifest['output_root']) / output_subdir
    require(not (work / 'plan.json').exists(), 'Merge plan already exists')
    configs = []
    for config in manifest['configurations']:
        folder = Path(manifest['output_root']) / config['sample'] / config['id']
        expected = set(range(config['job_count']))
        roots = {int(p.stem[3:]) for p in folder.glob('job*.root')
                 if re.fullmatch('job[0-9]{5}', p.stem)}
        receipts = {int(p.name[3:8]) for p in folder.glob('job*.run.json')
                    if re.fullmatch('job[0-9]{5}\\.run\\.json', p.name)}
        require(not ((roots | receipts) - expected), 'Unexpected shard IDs: ' + config['id'])
        require(not (receipts - roots), 'Receipt without ROOT output: ' + config['id'])
        available = sorted(roots & receipts)
        missing = sorted(expected - set(available))
        require(available, 'No completed shards to merge: ' + config['id'])
        require(allow_partial or not missing, 'Incomplete card: ' + config['id'])
        records = []
        def read_receipt(index):
            receipt = folder / ('job%05d.run.json' % index)
            data = receipt.read_bytes()
            entry = receipt_entry(json.loads(data), config, manifest, index)
            require(Path(entry['path']).stat().st_size == entry['size_bytes'],
                    'ROOT size differs from receipt: ' + entry['path'])
            entry.update(receipt_path=str(receipt),
                         receipt_sha256=hashlib.sha256(data).hexdigest())
            return entry
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
            records = list(pool.map(read_receipt, available))
        urls = [url for r in records for url in r['input_urls']]
        require(len(urls) == len(set(urls)), 'Signal input overlap within card: ' + config['id'])
        status = 'PARTIAL' if missing else 'COMPLETE'
        basename = config['id'] + ('.PARTIAL' if missing else '')
        target = output / config['sample'] / config['id']
        configs.append({'id': config['id'], 'sample': config['sample'], 'status': status,
                        'card': str(production / config['card']), 'card_sha256': config['card_sha256'],
                        'expected_shards': config['job_count'], 'included_shards': available,
                        'missing_shards': missing, 'unreceipted_shards': sorted(roots - receipts),
                        'inputs': records, 'output_path': str(target / (basename + '.root')),
                        'report_path': str(target / (basename + '.merge.json')),
                        'expected_totals': {k: math.fsum(r['expected_totals'][k] for r in records)
                                            for k in ('all_events', 'inclusive_jet_entries', 'eec_entries')}})
    plan = {'schema_version': 1, 'campaign': manifest['tag'], 'archive_sha256': manifest['archive_sha256'],
            'production_root': str(production), 'production_manifest_sha256': digest(production / 'manifest.json'),
            'output_root': str(output), 'created_utc': dt.datetime.now(dt.timezone.utc).isoformat(),
            'partial_outputs_authorized': allow_partial, 'configurations': configs,
            'tool_sha256': {name: digest(Path(__file__).parent / name) for name in (
                'mergeRun3MC.py', 'merge_root.py', 'merge_data_worker.py', 'run3_mc_worker.py', 'frozen_input.py')},
            'limitations': manifest['limitations']}
    write_json(work / 'plan.json', plan)
    print(json.dumps({'cards': len(configs), 'complete': sum(c['status'] == 'COMPLETE' for c in configs),
                      'partial': sum(c['status'] == 'PARTIAL' for c in configs),
                      'included_shards': sum(len(c['inputs']) for c in configs),
                      'input_bytes': sum(r['size_bytes'] for c in configs for r in c['inputs']),
                      'output_root': str(output)}), flush=True)
    return plan


def transfer(source, destination):
    """Bounded XRootD transfer; local temporary targets may be retried."""
    for attempt in range(3):
        try:
            subprocess.run(['xrdcp', '--nopbar', '--cksum', 'adler32', '--posc',
                            str(source), str(destination)], check=True, timeout=600)
            return
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired):
            if not str(destination).startswith('root://'):
                Path(destination).unlink(missing_ok=True)
            if attempt == 2:
                raise


def stage_verified(entry, destination):
    receipt = destination.with_suffix('.run.json')
    transfer(eos_url(entry['receipt_path']), receipt)
    require(digest(receipt) == entry['receipt_sha256'], 'Receipt changed after planning')
    transfer(entry['url'], destination)
    require(destination.stat().st_size == entry['size_bytes'] and digest(destination) == entry['sha256'],
            'Production ROOT checksum/size mismatch: ' + entry['path'])
    return destination


def publish(local, remote_path):
    from run3_mc_worker import remote_exists
    url = eos_url(remote_path)
    if not remote_exists(url):
        subprocess.run(['xrdfs', 'root://eoscms.cern.ch', 'mkdir', '-p', str(Path(remote_path).parent)],
                       check=True, timeout=120)
        transfer(local, url)
    with tempfile.TemporaryDirectory(prefix='eec-publish-check-') as scratch:
        check = Path(scratch) / 'readback'
        transfer(url, check)
        require(digest(check) == digest(local), 'Published artifact readback checksum differs')


def merge_card(work, card_id):
    import merge_root
    from run3_mc_worker import validate_root
    plan_path = work / 'plan.json'
    plan = json.loads(plan_path.read_text())
    for name, checksum in plan['tool_sha256'].items():
        require(digest(Path(__file__).parent / name) == checksum, 'Merge code changed: ' + name)
    config = next(c for c in plan['configurations'] if c['id'] == card_id)
    require(digest(config['card']) == config['card_sha256'], 'Frozen card changed')
    target, receipt = Path(config['output_path']), Path(config['report_path'])
    from run3_mc_worker import remote_exists
    if remote_exists(eos_url(receipt)):
        with tempfile.TemporaryDirectory(prefix='eec-resume-', dir=work) as scratch_name:
            scratch = Path(scratch_name)
            transfer(eos_url(receipt), scratch / 'report.json')
            old = json.loads((scratch / 'report.json').read_text())
            require(old['plan_sha256'] == digest(plan_path) and old['validation_status'] == 'PASS',
                    'Existing merge is from a different plan')
            transfer(eos_url(target), scratch / 'result.root')
            require((scratch / 'result.root').stat().st_size == old['artifact']['size_bytes'] and
                    digest(scratch / 'result.root') == old['artifact']['sha256'],
                    'Existing merged ROOT checksum differs')
        print('ALREADY_MERGED', card_id, flush=True)
        return
    require(not remote_exists(eos_url(target)), 'Unreceipted existing merge requires review: ' + str(target))
    os.nice(10)
    with tempfile.TemporaryDirectory(prefix=card_id + '-', dir=work) as scratch_name:
        scratch = Path(scratch_name)
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
            paths = list(pool.map(lambda entry: stage_verified(entry, scratch / ('job%05d.root' % entry['shard'])),
                                  config['inputs']))
        print('STAGED', card_id, len(paths), flush=True)
        validate_root(paths[0], Path(config['card']).read_text(), config['inputs'][0]['source_entries'])
        promoted = config['expected_totals']['all_events'] >= 2**24
        if promoted:
            from merge_data_worker import _promote_event_counter
            for path in paths:
                _promote_event_counter(path)
        result_path = scratch / target.name
        result = merge_root.merge_root(paths, result_path, config['expected_totals'])
        provenance = {'schema_version': 1, 'campaign': plan['campaign'], 'card_id': card_id,
                      'sample': config['sample'], 'status': config['status'],
                      'archive_sha256': plan['archive_sha256'], 'card_sha256': config['card_sha256'],
                      'plan_sha256': digest(plan_path), 'expected_shards': config['expected_shards'],
                      'included_shards': config['included_shards'], 'missing_shards': config['missing_shards'],
                      'leaf_inputs': config['inputs'], 'root_merge': result['provenance'],
                      'identity_audit':config.get('identity_audit'), 'fold':config.get('fold'), 'source_config_id':config.get('source_config_id'),
                      'event_counter_promoted_to_TH1D': promoted}
        ROOT = merge_root._root()
        file = merge_root._open(result_path, 'UPDATE')
        try:
            file.Delete('MergeProvenance;*')
            file.cd()
            require(ROOT.TObjString(json.dumps(provenance, sort_keys=True, allow_nan=False)).Write(
                'MergeProvenance', ROOT.TObject.kOverwrite) > 0, 'Could not write final provenance')
        finally:
            file.Close()
        artifact = {'path': str(target), 'url': eos_url(target), 'size_bytes': result_path.stat().st_size,
                    'sha256': digest(result_path)}
        report = dict(provenance, validation_status='PASS',
                      completed_utc=dt.datetime.now(dt.timezone.utc).isoformat(), artifact=artifact,
                      expected_totals=config['expected_totals'], validation=result,
                      source_root_files_modified=False,
                      limitations=plan['limitations'])
        local_report = scratch / receipt.name
        write_json(local_report, report)
        publish(result_path, target)
        publish(local_report, receipt)
        write_json(work / (card_id + '.result.json'), report)
        print('MERGED', card_id, config['status'], len(paths), str(target), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--production-root', type=Path, default=Path('/afs/cern.ch/user/j/jvelazqu/condor/production'))
    parser.add_argument('--work-dir', type=Path, required=True)
    parser.add_argument('--allow-partial', action='store_true')
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--prepare-only', action='store_true')
    parser.add_argument('--card')
    args = parser.parse_args()
    require(1 <= args.workers <= 4, 'Use one to four concurrent card merges')
    work = args.work_dir.absolute()
    require(not str(work).startswith(('/afs/', '/eos/')), 'Merge scratch must be local storage')
    require(args.card or str(work).startswith('/tmp/'), 'Local orchestration uses /tmp storage')
    work.mkdir(parents=True, exist_ok=True)
    if args.card:
        merge_card(work, args.card)
        return
    plan = (json.loads((work / 'plan.json').read_text()) if (work / 'plan.json').exists()
            else prepare(args.production_root, work, args.allow_partial))
    if args.prepare_only:
        return
    require(args.allow_partial or not any(c['status'] == 'PARTIAL' for c in plan['configurations']),
            'Partial merges require --allow-partial')
    require(digest(args.production_root / 'manifest.json') == plan['production_manifest_sha256'],
            'Production manifest changed')
    lock = work / 'merge.lock'
    with lock.open('x') as stream:
        stream.write(str(os.getpid()) + '\n')
    def run(config):
        log_path = work / (config['id'] + '.log')
        with log_path.open('a') as log:
            command = [sys.executable, str(Path(__file__).resolve()), '--work-dir', str(work), '--card', config['id']]
            process = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
        print(('DONE' if process.returncode == 0 else 'FAILED'), config['id'], 'log=' + str(log_path), flush=True)
        return {'card': config['id'], 'returncode': process.returncode, 'log': str(log_path)}
    try:
        # Small cards finish early; each child runs one independent reduction.
        configs = sorted(plan['configurations'], key=lambda c: sum(e['size_bytes'] for e in c['inputs']))
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
            results = list(pool.map(run, configs))
        write_json(work / 'execution.json', results)
        require(all(r['returncode'] == 0 for r in results), 'Some card merges failed; inspect logs before retrying')
        output = Path(plan['output_root'])
        summary = {'status': 'PASS', 'campaign': plan['campaign'], 'plan_sha256': digest(work / 'plan.json'),
                   'completed_utc': dt.datetime.now(dt.timezone.utc).isoformat(),
                   'cards': [{'card': c['id'], 'sample': c['sample'], 'status': c['status'],
                              'included': len(c['included_shards']), 'expected': c['expected_shards'],
                              'missing_shards': c['missing_shards'], 'root': c['output_path'],
                              'report': c['report_path']} for c in plan['configurations']]}
        write_json(work / 'merge_summary.json', summary)
        publish(work / 'merge_summary.json', output / 'merge_summary.json')
        publish(work / 'plan.json', output / 'merge_plan.json')
        print('ALL_CARDS_MERGED', output, flush=True)
    finally:
        lock.unlink(missing_ok=True)


if __name__ == '__main__':
    main()
