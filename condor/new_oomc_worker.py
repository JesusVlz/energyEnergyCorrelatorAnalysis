#!/usr/bin/env python3
"""Run a frozen user-supplied OO card on one input; preserve folds and pair exports."""
import argparse
import csv
import datetime as dt
import gzip
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import uuid

from frozen_input import check_source_identity
from run3_mc_worker import (copy, remote_exists, root_entries, settings, sha256,
                            stage, validate_root, xrd_path)


def replace(text, key, value):
    result, count = re.subn(r'^' + re.escape(key) + r'\s+.*$', key + ' ' + str(value), text, flags=re.M)
    if count != 1:
        raise ValueError('Expected one card setting: ' + key)
    return result


def equivalent(left, right):
    if left == right:
        return True
    try:
        return len(left) == len(right) and all(math.isclose(float(a), float(b), rel_tol=1e-12, abs_tol=1e-12) for a,b in zip(left,right))
    except (TypeError, ValueError):
        return False


def verify_effective(frozen, actual, allowed=()):
    for key, values in settings(frozen).items():
        if key not in allowed and not equivalent(values, settings(actual).get(key)):
            raise ValueError('Effective card changed frozen setting: ' + key)


def validate_strict(path, text, source_entries, pool_entries):
    """Validate every parameter/histogram with explicit global-cap accounting."""
    values = settings(text)
    cap = int(values['OOClosureMaxSignalEvents'][0])
    per_file = int(values['MaxEventsPerFile'][0])
    globally_limited = min(source_entries, cap)
    expected = min(globally_limited, per_file or source_entries)
    # The analyzer records both donor-pool and signal truncation in inputStatus.
    marks = (int(pool_entries > int(values['OOClosureMaxPoolEvents'][0]))
             + int(source_entries > globally_limited)
             + int(bool(per_file) and globally_limited > per_file))
    report = validate_root(path, text, [source_entries], expected_total=expected,
                           expected_truncated=marks)
    report['strict_global_event_cap'] = cap
    report['expected_truncation_marks'] = marks
    report['signal_truncated'] = source_entries > expected
    return report


def validate_matched_response_values(text, closure_entries, inclusive_entries,
                                     dimensions, centrality_edges, *, require_nonempty=False):
    """Check the matched-only native response contract without importing ROOT."""
    values = settings(text)
    expected = {'MatchJets': ['1'], 'FilledHistograms': ['67'],
                'McCorrelationType': ['0'], 'BackgroundMethods': ['0']}
    for key, wanted in expected.items():
        if not equivalent(values.get(key), wanted):
            raise ValueError('Matched jet response requires ' + key + ' ' + wanted[0])
    if not equivalent(values.get('OOClosurePilot', ['0']), ['0']):
        raise ValueError('Matched jet response must not use strict mixing')
    edges = [float(value) for value in values.get('CentralityBinEdges', [])]
    if (len(edges) < 2 or not all(math.isfinite(value) for value in edges)
            or any(left >= right for left, right in zip(edges, edges[1:]))):
        raise ValueError('Invalid matched-response centrality card edges')
    actual_edges = [float(value) for value in centrality_edges]
    if dimensions != 7:
        raise ValueError('Matched jet response must have seven axes')
    if (len(actual_edges) != len(edges)
            or any(not math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-9)
                   for a, b in zip(actual_edges, edges))):
        raise ValueError('Matched jet response centrality axis differs from card')
    closure_entries, inclusive_entries = float(closure_entries), float(inclusive_entries)
    if any(not math.isfinite(value) or value < 0 or not value.is_integer()
           for value in (closure_entries, inclusive_entries)):
        raise ValueError('Invalid matched-response histogram entry count')
    # These frozen native cards fill both histograms exactly once after all
    # matched-jet cuts. Strict mixing is excluded because it can skip a jet
    # between these two fills. A full source file may legitimately select none.
    if closure_entries != inclusive_entries:
        raise ValueError('Matched jet response entries differ from selected matched jets')
    if require_nonempty and closure_entries == 0:
        raise ValueError('Matched jet response smoke sample selected no jets')
    return dict(status='PASS', closure_entries=int(closure_entries),
                inclusive_jet_entries=int(inclusive_entries), dimensions=dimensions,
                centrality_axis=3, centrality_edges=actual_edges,
                empty_selected_jets=closure_entries == 0,
                require_nonempty=bool(require_nonempty))


def validate_matched_jet_response(path, text, *, require_nonempty=False):
    import ROOT
    handle = ROOT.TFile.Open(str(path), 'READ')
    if not handle or handle.IsZombie() or handle.TestBit(ROOT.TFile.kRecovered):
        raise ValueError('Unreadable matched jet response: ' + str(path))
    try:
        closure, inclusive = handle.Get('jetPtClosure'), handle.Get('inclusiveJet')
        if not closure or not inclusive:
            raise ValueError('Missing matched jet response or selected-jet histogram')
        dimensions = int(closure.GetNdimensions())
        if dimensions != 7:
            raise ValueError('Matched jet response must have seven axes')
        axis = closure.GetAxis(3)
        edges = [float(axis.GetBinLowEdge(i)) for i in range(1, axis.GetNbins() + 2)]
        return validate_matched_response_values(
            text, closure.GetEntries(), inclusive.GetEntries(), dimensions, edges,
            require_nonempty=require_nonempty)
    finally:
        handle.Close()


def ledger_summary(prefix, expected_pool):
    pool_count = 0
    with Path(str(prefix)+'.pool.csv').open() as stream:
        for row in csv.DictReader(stream):
            if None in row or None in row.values():
                raise ValueError('Malformed pool ledger')
            pool_count += 1
    if pool_count != expected_pool:
        raise ValueError('Strict donor prefix incomplete')
    assignments = {}
    with Path(str(prefix)+'.partners.csv').open() as stream:
        for row in csv.DictReader(stream):
            if row['signal_key'] in assignments or row['status'] not in ('matched','failed'):
                raise ValueError('Repeated/invalid strict signal assignment')
            assignments[row['signal_key']] = row['status']
            if row['status'] == 'matched' and row['donor1_key'] == row['donor2_key']:
                raise ValueError('Strict donors are not distinct')
    jets = {}
    with Path(str(prefix)+'.jets.csv').open() as stream:
        for row in csv.DictReader(stream):
            key = (row['signal_key'],row['jet_index'])
            if key in jets or assignments.get(key[0]) != row['status']:
                raise ValueError('Strict jet exposure mismatch')
            jets[key] = row['status']
    contributions = 0
    with Path(str(prefix)+'.contributions.csv').open() as stream:
        for row in csv.DictReader(stream):
            if jets.get((row['signal_key'],row['jet_index'])) != 'matched' or not math.isfinite(float(row['value'])):
                raise ValueError('Strict contribution outside matched exposure')
            contributions += 1
    return dict(pool_entries=pool_count,selected_signals=len(assignments),matched_signals=sum(v=='matched' for v in assignments.values()),
                matched_jets=sum(v=='matched' for v in jets.values()),contribution_rows=contributions)


def run(args):
    base = Path.cwd()
    manifest = json.loads((base/'campaign.json').read_text())
    config = next(c for c in manifest['configurations'] if c['id'] == args.card_id)
    if not config['submit_enabled']:
        raise ValueError('This card is produced by a paired job or requires unresolved inputs')
    if config.get('require_matched_jet_response') and config['producer'] != 'native':
        raise ValueError('Matched jet response validation requires a native producer')
    item = manifest['inputs'][args.index]
    for relative, checksum in manifest['runtime_sha256'].items():
        if sha256(base/relative) != checksum:
            raise ValueError('Frozen runtime changed: '+relative)
    card = base/config['card']
    frozen = card.read_text()
    work = Path(args.work).absolute() if args.work else base.parent/'job'
    work.mkdir(parents=True, exist_ok=False)
    artifacts = work/'artifacts'; artifacts.mkdir()
    identity_fields = dict(campaign=manifest['tag'],card_id=args.card_id,index=args.index,
                           input=item,archive_sha256=args.archive_sha256,card_sha256=config['card_sha256'])
    import hashlib
    identity = hashlib.sha256(json.dumps(identity_fields,sort_keys=True).encode()).hexdigest()
    prefix_url = config['output_url']+'/job%05d'%args.index
    receipt_url = prefix_url+'.run.json'
    if not args.smoke and remote_exists(receipt_url):
        copy(receipt_url,work/'previous.json')
        previous = json.loads((work/'previous.json').read_text())
        if previous.get('status') != 'PASS' or previous.get('job_sha256') != identity:
            raise ValueError('Conflicting previous receipt')
        for i, entry in enumerate(previous['artifacts']):
            target = work/('verified%d'%i); copy(entry['url'],target)
            if target.stat().st_size != entry['size_bytes'] or sha256(target) != entry['sha256']:
                raise ValueError('Existing artifact differs from receipt')
            target.unlink()
        print('ALREADY_COMPLETE',receipt_url,flush=True)
        return

    def obtain(record, name):
        target = work/name
        if args.cache:
            if not args.smoke:
                raise ValueError('Shared cache is only for local smoke checks')
            cache = Path(args.cache); cache.mkdir(parents=True,exist_ok=True)
            key = hashlib.sha256(record['url'].encode()).hexdigest()
            cached = cache/(key+'.root'); proof = cache/(key+'.json')
            check_source_identity(record['url'],record)
            if cached.exists() and proof.exists():
                saved=json.loads(proof.read_text())
                if cached.stat().st_size != record['size_bytes'] or sha256(cached) != saved['sha256']:
                    raise ValueError('Smoke cache changed')
            else:
                stage(record,cached)
                proof.write_text(json.dumps({'sha256':sha256(cached),'input':record})+'\n')
            target.symlink_to(cached)
        else:
            stage(record,target)
        return target

    signal = obtain(item,'input.root')
    entries = root_entries(signal)
    if entries != item['entries']:
        raise ValueError('Input entry count changed')
    if config['donors']:
        donors = [obtain(d,'donor%d.root'%i) for i,d in enumerate(config['donors'])]
        (base/config['mixing_list']).write_text('\n'.join(map(str,donors))+'\n')
    text = frozen
    if args.smoke:
        text = replace(text,'MaxEventsPerFile',args.smoke)
        if config['producer'] == 'strict':
            text = replace(text,'OOClosureMaxSignalEvents',args.smoke)
            text = replace(text,'OOClosureMaxPoolEvents',min(2000,int(settings(text)['OOClosureMaxPoolEvents'][0])))
    cap = int(settings(text)['MaxEventsPerFile'][0])
    shutil.copy2(card,artifacts/'frozen.input')
    reports = []

    def native_run(input_paths, effective_text, name, counts):
        effective = artifacts/(name+'.input'); effective.write_text(effective_text)
        listing = work/(name+'.txt'); listing.write_text('\n'.join(map(str,input_paths))+'\n')
        output = artifacts/(name+'.root')
        with (artifacts/(name+'.log')).open('w') as log:
            subprocess.run([str(base/'eecAnalysis'),str(listing),str(effective),str(output),'1','true','0'],
                           cwd=base,stdout=log,stderr=subprocess.STDOUT,check=True)
        return output

    if config['producer'] == 'pairs':
        effective = artifacts/'export_base.input'; effective.write_text(text)
        export = artifacts/'pairs.jsonl'
        command=[sys.executable,str(base/'validation/run3Pairs/export_forest.py'),str(signal),str(export),
                 '--system','OO','--sample-namespace',manifest['sample_namespace'],'--max-events',str(cap),
                 '--card',str(effective),'--parity']
        with (artifacts/'export.log').open('w') as log:
            subprocess.run(command,cwd=base,stdout=log,stderr=subprocess.STDOUT,check=True)
        native_dir = artifacts/'pairs.native'
        for population, partner_id in [('reco',config['id']),('gen',config['paired_card'])]:
            partner = next(c for c in manifest['configurations'] if c['id']==partner_id)
            actual = (native_dir/(population+'.input')).read_text()
            verify_effective((base/partner['card']).read_text(),actual,('MaxEventsPerFile',) if args.smoke else ())
            reports.append({'card_id':partner_id,'coverage':validate_root(native_dir/(population+'.root'),actual,[entries])})
    elif config['producer'] == 'folded':
        sys.path.insert(0,str(base/'validation/run3Unfolding/batch'))
        from response_worker import skim
        provenance, forests = skim(signal,work/'folds','OO',manifest['sample_namespace'],cap,item['url'])
        shutil.copy2(work/'folds/event_identity.csv.gz',artifacts/'event_identity.csv.gz')
        (artifacts/'folds.json').write_text(json.dumps(provenance,indent=2)+'\n')
        effective = replace(text,'MaxEventsPerFile',0)
        for index,label in enumerate(('A','B')):
            count=provenance['fold_entries'][index]
            if count <= 0: raise ValueError('Empty physical-event fold')
            output=native_run([forests[index]],effective,label,[count])
            reports.append({'fold':label,'coverage':validate_root(output,effective,[count])})
    else:
        if config['producer'] == 'strict':
            text=replace(text,'OOClosureOutputPrefix',str(artifacts/'strict'))
        verify_effective(frozen,text,('OOClosureOutputPrefix','MaxEventsPerFile','OOClosureMaxSignalEvents','OOClosureMaxPoolEvents') if args.smoke else ('OOClosureOutputPrefix',))
        output=native_run([signal],text,'raw',[entries])
        if config['producer']=='strict':
            report=validate_strict(output,text,entries,sum(d['entries'] for d in config['donors']))
            report['ledgers']=ledger_summary(artifacts/'strict',int(settings(text)['OOClosureMaxPoolEvents'][0]))
            import ROOT
            handle=ROOT.TFile.Open(str(output),'READ')
            if int(handle.Get('inclusiveJet').GetEntries()) != report['ledgers']['matched_jets']:
                raise ValueError('Strict ROOT and ledger jet exposure differ')
            handle.Close()
        else:
            report=validate_root(output,text,[entries])
            if config.get('require_matched_jet_response'):
                report['matched_jet_response'] = validate_matched_jet_response(
                    output, text, require_nonempty=bool(args.smoke))
                print('MATCHED_JET_RESPONSE_VALIDATION',
                      json.dumps(report['matched_jet_response'], sort_keys=True), flush=True)
        reports.append({'coverage':report})
    result=dict(identity_fields,status='PASS',job_sha256=identity,source_entries=entries,
                validation=reports,smoke_events=args.smoke,runtime_manifest_sha256=sha256(base/'campaign.json'),
                completed_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                physics_qualification='NOT_ESTABLISHED',limitations=manifest['limitations'])
    (work/'local_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    if args.smoke:
        print(json.dumps({'status':'SMOKE_PASS','card_id':args.card_id,'work':str(work),'events':args.smoke}),flush=True)
        return
    # ROOT products are published individually. The bundle holds exports, cards,
    # logs and identity/closure ledgers, but never repeats ROOT files or forests.
    bundle=work/'artifacts.tar.gz'
    with tarfile.open(bundle,'w:gz',compresslevel=1) as archive:
        archive.add(artifacts,arcname='artifacts',filter=lambda info: None if info.name.endswith('.root') else info)
    upload=[bundle]+sorted(artifacts.rglob('*.root'))
    destination=prefix_url+'/attempt_'+uuid.uuid4().hex
    host,directory=xrd_path(destination)
    subprocess.run(['xrdfs',host,'mkdir','-p',directory],check=True)
    published=[]
    import zlib
    for path in upload:
        name='artifacts.tar.gz' if path==bundle else path.relative_to(artifacts).as_posix().replace('/','__')
        url=destination+'/'+name
        subprocess.run(['xrdcp','--retry','3','--cksum','adler32','--posc',str(path),url],check=True)
        checksum=1
        with path.open('rb') as stream:
            for block in iter(lambda:stream.read(8*1024*1024),b''): checksum=zlib.adler32(block,checksum)
        remote=subprocess.run(['xrdfs',host,'query','checksum',directory+'/'+name],capture_output=True,text=True,check=True)
        if remote.stdout.split()[-1].lower().lstrip('0') != ('%08x'%(checksum & 0xffffffff)).lstrip('0'):
            raise ValueError('Published Adler-32 differs')
        published.append(dict(name=name,url=url,size_bytes=path.stat().st_size,sha256=sha256(path)))
    result['artifacts']=published
    receipt=work/'result.run.json';receipt.write_text(json.dumps(result,indent=2)+'\n')
    subprocess.run(['xrdcp','--retry','3','--cksum','adler32','--posc',str(receipt),receipt_url],check=True)
    copy(receipt_url,work/'receipt_readback.json')
    if (work/'receipt_readback.json').read_bytes()!=receipt.read_bytes():raise ValueError('Receipt readback mismatch')
    print('NEW_OOMC_SUCCESS',receipt_url,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('card_id');parser.add_argument('index',type=int);parser.add_argument('archive_sha256')
    parser.add_argument('--smoke',type=int,default=0);parser.add_argument('--work');parser.add_argument('--cache')
    args=parser.parse_args()
    if args.index<0 or args.smoke<0 or not re.fullmatch('[a-f0-9]{64}',args.archive_sha256):parser.error('Invalid index/cap/checksum')
    try:run(args)
    except BaseException:
        work=Path(args.work) if args.work else Path.cwd().parent/'job'
        for log in sorted((work/'artifacts').rglob('*.log')):
            print('FAILED_WORKER_LOG',log,flush=True)
            print(''.join(log.read_text(errors='replace').splitlines(keepends=True)[-60:]),flush=True)
        raise

if __name__=='__main__':main()
