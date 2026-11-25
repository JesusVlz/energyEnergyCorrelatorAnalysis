#!/usr/bin/env python3
"""Run a frozen pp MC card on one input; preserve low-pT folds and pair exports."""
import argparse
import datetime as dt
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
                            stage, validate_root, validate_v6_product, xrd_path)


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


def validate_pp_config(manifest, config, text):
    """Keep the requested pp/no-mixing/low-pT selection explicit at execution."""
    if manifest.get('system') != 'pp' or manifest.get('profile') != 'preapproval-v6':
        raise ValueError('Expected the frozen pp preapproval-v6 campaign')
    if config.get('system', 'pp') != 'pp' or config.get('profile', 'preapproval-v6') != 'preapproval-v6':
        raise ValueError('Configuration system/profile differs from pp campaign')
    if config['producer'] not in ('native', 'folded', 'pairs'):
        raise ValueError('Unsupported pp producer')
    values = settings(text)
    expected = {
        'DataType': ['12'], 'JetRadius': ['0.4'], 'CentralityBinEdges': ['-1', '100'],
        'Run3UsePpL1FastJet': ['0'], 'MinJetPtCut': ['10'],
        'MinJetPtUnfoldingReco': ['10'], 'FirstUnfoldedJetPtBin': ['1'],
        'LastUnfoldedJetPtBin': ['6'], 'WeightExponent': ['1', '2'],
        'JetPtBinEdgesEEC': ['5', '10', '20', '30', '40', '80', '120', '160', '200', '300', '500', '5020'],
        'MaxEventsPerFile': ['0'],
    }
    for key, want in expected.items():
        if not equivalent(values.get(key), want):
            raise ValueError('Frozen pp selection mismatch: ' + key)
    if (config.get('donors') or config.get('mixing_list') or 'MixingFileList' in values
            or int(values['BackgroundMethods'][0]) not in (0, 1, 2, 3)
            or values.get('OOClosurePilot', ['0']) != ['0']):
        raise ValueError('pp MC campaign must not use mixed cones or OO strict mixing')


def validate_previous_receipt(previous, config, item, identity, manifest_sha256):
    """A completed checkpoint must contain every expected native product."""
    roots = ({'A.root', 'B.root'} if config['producer'] == 'folded' else
             {'pairs.native__reco.root', 'pairs.native__gen.root'} if config['producer'] == 'pairs' else
             {'raw.root'})
    artifacts = previous.get('artifacts', [])
    if (previous.get('status') != 'PASS' or previous.get('job_sha256') != identity
            or previous.get('smoke_events') != 0 or previous.get('source_entries') != item['entries']
            or previous.get('runtime_manifest_sha256') != manifest_sha256
            or len(artifacts) != len(roots) + 1
            or {a['name'] for a in artifacts} != roots | {'artifacts.tar.gz'}):
        raise ValueError('Incomplete or conflicting previous receipt')
    reports = previous.get('validation', [])
    if not reports or any(not r.get('coverage') or not r.get('contract') for r in reports):
        raise ValueError('Missing pp checkpoint validation')
    if config['producer'] == 'folded' and {r.get('fold') for r in reports} != {'A', 'B'}:
        raise ValueError('Missing folded checkpoint validation')
    if config['producer'] == 'pairs' and {r.get('card_id') for r in reports} != {config['id'], config['paired_card']}:
        raise ValueError('Missing paired checkpoint validation')


def run(args):
    base = Path.cwd()
    manifest = json.loads((base/'campaign.json').read_text())
    config = next(c for c in manifest['configurations'] if c['id'] == args.card_id)
    if not config['submit_enabled']:
        raise ValueError('This card is produced by a paired job or requires unresolved inputs')
    item = manifest['inputs'][args.index]
    for relative, checksum in manifest['runtime_sha256'].items():
        if sha256(base/relative) != checksum:
            raise ValueError('Frozen runtime changed: '+relative)
    card = base/config['card']
    if sha256(card) != config['card_sha256']:
        raise ValueError('Frozen card checksum changed')
    frozen = card.read_text()
    validate_pp_config(manifest, config, frozen)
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
        validate_previous_receipt(previous, config, item, identity, sha256(base/'campaign.json'))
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
    text = frozen
    if args.smoke:
        text = replace(text,'MaxEventsPerFile',args.smoke)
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
                 '--system','pp','--sample-namespace',manifest['sample_namespace'],'--max-events',str(cap),
                 '--card',str(effective),'--profile','preapproval-v6','--parity']
        with (artifacts/'export.log').open('w') as log:
            subprocess.run(command,cwd=base,stdout=log,stderr=subprocess.STDOUT,check=True)
        native_dir = artifacts/'pairs.native'
        for population, partner_id in [('reco',config['id']),('gen',config['paired_card'])]:
            partner = next(c for c in manifest['configurations'] if c['id']==partner_id)
            if sha256(base/partner['card']) != partner['card_sha256']:
                raise ValueError('Frozen paired card checksum changed')
            actual = (native_dir/(population+'.input')).read_text()
            verify_effective((base/partner['card']).read_text(),actual,('MaxEventsPerFile',) if args.smoke else ())
            reports.append({'card_id':partner_id,'coverage':validate_root(native_dir/(population+'.root'),actual,[entries]),
                            'contract':validate_v6_product(native_dir/(population+'.root'),actual)})
    elif config['producer'] == 'folded':
        sys.path.insert(0,str(base/'validation/run3Unfolding/batch'))
        from response_worker import skim
        provenance, forests = skim(signal,work/'folds','pp',manifest['sample_namespace'],cap,item['url'])
        shutil.copy2(work/'folds/event_identity.csv.gz',artifacts/'event_identity.csv.gz')
        (artifacts/'folds.json').write_text(json.dumps(provenance,indent=2)+'\n')
        effective = replace(text,'MaxEventsPerFile',0)
        verify_effective(frozen, effective, ('MaxEventsPerFile',))
        for index,label in enumerate(('A','B')):
            count=provenance['fold_entries'][index]
            if count <= 0: raise ValueError('Empty physical-event fold')
            output=native_run([forests[index]],effective,label,[count])
            reports.append({'fold':label,'coverage':validate_root(output,effective,[count]),
                            'contract':validate_v6_product(output,effective)})
    else:
        verify_effective(frozen,text,('MaxEventsPerFile',) if args.smoke else ())
        output=native_run([signal],text,'raw',[entries])
        reports.append({'coverage':validate_root(output,text,[entries]),
                        'contract':validate_v6_product(output,text)})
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
    validate_previous_receipt(result, config, item, identity, sha256(base/'campaign.json'))
    receipt=work/'result.run.json';receipt.write_text(json.dumps(result,indent=2)+'\n')
    subprocess.run(['xrdcp','--retry','3','--cksum','adler32','--posc',str(receipt),receipt_url],check=True)
    copy(receipt_url,work/'receipt_readback.json')
    if (work/'receipt_readback.json').read_bytes()!=receipt.read_bytes():raise ValueError('Receipt readback mismatch')
    print('NEW_PPMC_SUCCESS',receipt_url,flush=True)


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
