#!/usr/bin/env python3
"""Execute and validate a shard of the frozen CRAB-equivalent R4 MC campaign."""
import argparse
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
from urllib.parse import urlsplit

from frozen_input import stage_frozen_input


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def settings(text):
    result = {}
    for line in text.splitlines():
        fields = line.split('#', 1)[0].split()
        if fields:
            if fields[0] in result:
                raise ValueError('Duplicate card key: ' + fields[0])
            result[fields[0]] = fields[1:]
    return result


def expected_events(entries, cap):
    return sum(min(n, cap) if cap else n for n in entries)


def validate_root(path, card_text, entries, *, expected_total=None, expected_truncated=None):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    if not hasattr(ROOT, 'EECFiniteHistogram'):
        ROOT.gInterpreter.Declare(r"""
#include <TH1.h>
#include <THnBase.h>
#include <cmath>
bool EECFiniteHistogram(TObject* object) {
    if (auto* h = dynamic_cast<TH1*>(object)) {
        for (int i=0; i<h->GetNcells(); ++i)
            if (!std::isfinite(h->GetBinContent(i)) || !std::isfinite(h->GetBinError(i))) return false;
    } else if (auto* h = dynamic_cast<THnBase*>(object)) {
        for (Long64_t i=0; i<h->GetNbins(); ++i)
            if (!std::isfinite(h->GetBinContent(i)) || !std::isfinite(h->GetBinError(i))) return false;
    }
    return true;
}
""")
    f = ROOT.TFile.Open(str(path), 'READ')
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        raise ValueError('Unreadable/incomplete ROOT output: ' + str(path))
    card = settings(card_text)
    try:
        for key, tokens in card.items():
            vector = f.Get('JCard/' + key)
            if not vector or vector.GetNrows() != len(tokens):
                raise ValueError('Missing/mismatched saved card key: ' + key)
            try:
                numeric = [float(value) for value in tokens]
            except ValueError:
                suffix = 'Path' if key == 'MixingFileList' else 'String'
                saved = f.Get('JCard/' + key + suffix)
                if (not saved) or str(saved.GetString()) != tokens[0]:
                    raise ValueError('Saved string differs: ' + key)
                continue
            for i, value in enumerate(numeric):
                if not math.isclose(float(vector.GetMatrixArray()[i]), value,
                                    rel_tol=2e-6, abs_tol=1e-6):
                    raise ValueError('Saved card value differs: ' + key)
        hist = f.Get('nEvents')
        if not hist:
            raise ValueError('Missing nEvents')
        total = float(hist.GetBinContent(1))
        expected = expected_events(entries, int(card.get('MaxEventsPerFile', ['0'])[0]))
        if expected_total is not None:
            expected = expected_total
        if expected <= 0 or total != expected:
            raise ValueError('Incomplete event coverage: %s != %s' % (total, expected))
        status = f.Get('eventQA/inputStatus')
        if not status or status.GetBinContent(1) != len(entries):
            raise ValueError('Input file count differs')
        cap = int(card.get('MaxEventsPerFile', ['0'])[0])
        truncated = sum(1 for n in entries if cap and n > cap)
        if expected_truncated is not None:
            truncated = expected_truncated
        if status.GetBinContent(2) != truncated:
            raise ValueError('Per-file truncation count differs')
        required = ['inclusiveJet', 'energyEnergyCorrelator', 'jetPtClosure',
                    'jetPtUnfoldingResponse', 'particleDeltaRResponseMatrix',
                    'particlePtResponseMatrix']
        for key in required:
            if not f.Get(key):
                raise ValueError('Missing histogram: ' + key)
        counts = {}
        def walk(directory, prefix=''):
            for key in directory.GetListOfKeys():
                obj = key.ReadObj()
                name = prefix + key.GetName()
                if obj.InheritsFrom('TDirectory'):
                    walk(obj, name + '/')
                elif obj.InheritsFrom('TH1') or obj.InheritsFrom('THnBase'):
                    count = float(obj.GetEntries())
                    if not math.isfinite(count) or count < 0:
                        raise ValueError('Invalid histogram entries: ' + name)
                    counts[name] = count
                    if not ROOT.EECFiniteHistogram(obj):
                        raise ValueError('Nonfinite histogram bin: ' + name)
        walk(f)
        return {'source_entries': entries, 'processed_events': total,
                'expected_events': expected, 'histogram_entries': counts}
    finally:
        f.Close()


def root_entries(path):
    import ROOT
    f = ROOT.TFile.Open(str(path), 'READ')
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        raise ValueError('Unreadable input: ' + str(path))
    try:
        tree = f.Get('hiEvtAnalyzer/HiTree')
        if not tree:
            raise ValueError('Missing hiEvtAnalyzer/HiTree: ' + str(path))
        return int(tree.GetEntries())
    finally:
        f.Close()


def xrd_path(url):
    parsed = urlsplit(url)
    if parsed.scheme != 'root' or not parsed.netloc:
        raise ValueError('Expected XRootD URL')
    return 'root://' + parsed.netloc, '/' + parsed.path.lstrip('/')


def remote_exists(url):
    host, path = xrd_path(url)
    result = subprocess.run(['xrdfs', host, 'stat', path], capture_output=True, text=True)
    if result.returncode == 0:
        return True
    # Only a definite ENOENT means absent; auth or connection errors must fail.
    if '[3011]' in result.stderr or 'No such file' in result.stderr:
        return False
    raise RuntimeError('Cannot check remote output: ' + result.stderr.strip())


def copy(url, destination):
    subprocess.run(['xrdcp', '--retry', '3', '--cksum', 'adler32', url, str(destination)],
                   check=True)


def stage(item, destination):
    return stage_frozen_input(item['url'], destination, item,
                              lambda: copy(item['url'], destination))


def validate_v6_product(path, card_text, power=None):
    """Check actual native metadata/axes, not card filenames."""
    import ROOT
    card=settings(card_text)
    handle=ROOT.TFile.Open(str(path),'READ')
    if not handle or handle.IsZombie() or handle.TestBit(ROOT.TFile.kRecovered):
        raise ValueError('Unreadable v6 product')
    try:
        for key in ('DataType','McCorrelationType','MatchJets','BackgroundMethods','JetPtBinEdgesEEC','CentralityBinEdges','MinJetPtCut','MinJetPtUnfoldingReco','MinJetPtUnfoldingTruth','WeightExponent'):
            want=[float(x) for x in card[key]]
            if key=='WeightExponent' and power is not None:want=[float(power)]
            value=handle.Get('JCard/'+key)
            if not value or value.GetNrows()!=len(want) or any(not math.isclose(value.GetMatrixArray()[i],x,rel_tol=2e-6,abs_tol=1e-6) for i,x in enumerate(want)):
                raise ValueError('v6 metadata mismatch: '+key)
        if card['DataType']==['12']:
            flag=handle.Get('JCard/Run3UsePpL1FastJet')
            if not flag or flag.GetMatrixArray()[0]!=0:raise ValueError('pp L1FastJet must be explicitly off')
            if power is None:
                state=handle.Get('run3JetQA/PpL1FastJetState')
                if not state or str(state.GetTitle())!='DISABLED':raise ValueError('pp instantiated QA correction stage is not disabled')
        if power is None:
            sparse=handle.Get('energyEnergyCorrelator')
            edges=[sparse.GetAxis(1).GetBinLowEdge(i) for i in range(1,13)]
            if edges!=[5,10,20,30,40,80,120,160,200,300,500,5020]:raise ValueError('Wrong native sparse jet edges')
            for key in ('jetPtUnfoldingMeasured','jetPtUnfoldingTruth','jetPtUnfoldingResponse','jetPtUnfoldingCovariance'):
                h=handle.Get(key)
                if not h or h.GetAxis(0).GetNbins()!=352:raise ValueError('Wrong 352-bin native response/covariance: '+key)
                if key=='jetPtUnfoldingCovariance' and card.get('DoublePrecisionCovariance')==['1'] and not h.InheritsFrom('THnSparseT<TArrayD>'):raise ValueError('Covariance is not accumulated in double precision')
            exposure=handle.Get('eventQA/jetExposure')
            return {'mode':int(card['McCorrelationType'][0]),'jet_edges':edges,
                    'jet_exposure_counts':[exposure.GetBinContent(i) for i in range(1,12)] if exposure else None,
                    'qualification':'ENGINEERING_ONLY; low-pT support and physics review remain separate'}
        return {'mode':int(card['McCorrelationType'][0]),'projected_power':power,'status':'METADATA_VALIDATED'}
    finally:handle.Close()


def run_v6(args, base, manifest):
    import shutil
    import sys
    import tarfile
    config=next(c for c in manifest['configurations'] if c['id']==args.card_id)
    if not config.get('submit_enabled'):raise ValueError('This card is blocked or is a paired-export alias')
    if args.phase not in ('pilot','production'):raise ValueError('Explicit v6 phase required')
    shards=manifest['samples'][config['sample']]['shards']
    if not 0<=args.shard<len(shards):raise ValueError('Shard outside frozen coverage')
    if args.phase=='pilot' and args.shard!=0:raise ValueError('Pilot is the declared first shard only')
    for relative,checksum in manifest['runtime_sha256'].items():
        if sha256(base/relative)!=checksum:raise ValueError('Frozen runtime changed: '+relative)
    key='pilot_card' if args.phase=='pilot' else 'card'
    card=base/config[key];text=card.read_text()
    if sha256(card)!=config[key+'_sha256']:raise ValueError('Frozen card changed')
    cap=int(settings(text)['MaxEventsPerFile'][0])
    if cap!=(1000 if args.phase=='pilot' else 0):raise ValueError('Pilot/production cap mismatch')
    inputs=shards[args.shard]
    destination=config['output_url']+'/'+args.phase+'/job%05d'%args.shard
    receipt_url=destination+'.run.json'
    if not re.fullmatch('[a-f0-9]{32}',args.attempt):raise ValueError('Explicit unique v6 attempt required')
    destination+='/attempt_'+args.attempt
    job=dict(campaign=manifest['tag'],card_id=args.card_id,phase=args.phase,shard=args.shard,
             archive_sha256=args.archive_sha256,card_sha256=config[key+'_sha256'],inputs=inputs)
    identity=hashlib.sha256(json.dumps(job,sort_keys=True).encode()).hexdigest()
    work=base.parent/'job';work.mkdir();artifacts=work/'artifacts';artifacts.mkdir()
    if remote_exists(receipt_url):
        copy(receipt_url,work/'previous.json');prior=json.loads((work/'previous.json').read_text())
        if prior.get('status')!='PASS' or prior.get('job_sha256')!=identity:raise ValueError('Conflicting prior receipt')
        for index,item in enumerate(prior['artifacts']):
            existing=work/('existing_%d'%index)
            copy(item['url'],existing)
            if existing.stat().st_size!=item['size'] or sha256(existing)!=item['sha256']:
                raise ValueError('Prior artifact size/checksum mismatch')
        print('ALREADY_COMPLETE',receipt_url,flush=True);return
    paths=[];entries=[]
    for i,item in enumerate(inputs):
        local=work/('input%d.root'%i);stage(item,local);paths.append(local);entries.append(root_entries(local))
    if config['donors']:
        donor_paths=[]
        for i,item in enumerate(config['donors']):
            local=work/('donor%d.root'%i);stage(item,local);donor_paths.append(str(local))
        (base/config['mixing_list']).write_text('\n'.join(donor_paths)+'\n')
    shutil.copy2(card,artifacts/'frozen.input')
    outputs=[];reports=[]
    if config['producer']=='pair_export':
        for i,path in enumerate(paths):
            out=artifacts/('pairs%d.jsonl'%i)
            command=[sys.executable,str(base/'validation/run3Pairs/export_forest.py'),str(path),str(out),
                '--system',config['system'],'--sample-namespace',config['namespace'],'--max-events',str(cap),
                '--card',str(card),'--profile','preapproval-v6','--parity']
            with (artifacts/('pair_export%d.log'%i)).open('w') as log:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True,cwd=base)
            native=out.parent/(out.stem+'.native')
            for pop in ('reco','gen'):
                final=(native/(pop+'.input')).read_text()
                expected_id=config['id'] if pop=='reco' else config['id'].replace('_RecoReco','_RecoGen')
                partner=next(c for c in manifest['configurations'] if c['id']==expected_id)
                frozen=settings((base/partner[key]).read_text());actual=settings(final)
                for setting,want in frozen.items():
                    if setting=='PairExportFile':continue  # Scratch-resolved export destination only.
                    got=actual.get(setting)
                    if got==want:continue
                    try:equivalent=len(got)==len(want) and all(math.isclose(float(a),float(b),rel_tol=1e-12,abs_tol=1e-12) for a,b in zip(got,want))
                    except (TypeError,ValueError):equivalent=False
                    if not equivalent:raise ValueError('Exporter changed frozen '+expected_id+' '+setting)

                reports.append(dict(input_index=i,population=pop,coverage=validate_root(native/(pop+'.root'),final,[entries[i]]),contract=validate_v6_product(native/(pop+'.root'),final)))
                outputs.append((native/(pop+'.root'),final))
    elif config['producer']=='folded':
        sys.path.insert(0,str(base/'validation/run3Unfolding/batch'))
        from response_worker import skim
        folds=[[],[]];fold_entries=[[],[]]
        for i,path in enumerate(paths):
            folder=work/('fold%d'%i)
            provenance,forests=skim(path,folder,config['system'],config['namespace'],cap,inputs[i]['url'])
            shutil.copy2(folder/'event_identity.csv.gz',artifacts/('event_identity%d.csv.gz'%i))
            (artifacts/('fold%d.json'%i)).write_text(json.dumps(provenance,indent=2)+'\n')
            for f in (0,1):folds[f].append(forests[f]);fold_entries[f].append(provenance['fold_entries'][f])
        # The cap applies BEFORE partitioning. Native fold cards must read every
        # assigned entry, not cap each fold a second time.
        fold_text=re.sub(r'^MaxEventsPerFile\s+.*$','MaxEventsPerFile 0',text,flags=re.M)
        fold_card=artifacts/'fold.input';fold_card.write_text(fold_text)
        for f,label in enumerate(('A','B')):
            if any(n<=0 for n in fold_entries[f]):raise ValueError('Empty physical fold')
            listing=work/(label+'.txt');listing.write_text('\n'.join(map(str,folds[f]))+'\n')
            raw=artifacts/(label+'_raw.root')
            with (artifacts/(label+'.log')).open('w') as log:subprocess.run([str(base/'eecAnalysis'),str(listing),str(fold_card),str(raw),'1','true','0'],stdout=log,stderr=subprocess.STDOUT,check=True,cwd=base)
            reports.append(dict(fold=label,coverage=validate_root(raw,fold_text,fold_entries[f]),contract=validate_v6_product(raw,fold_text)))
            outputs.append((raw,fold_text))
    else:
        listing=work/'inputs.txt';listing.write_text('\n'.join(map(str,paths))+'\n')
        raw=artifacts/'raw.root'
        with (artifacts/'native.log').open('w') as log:subprocess.run([str(base/'eecAnalysis'),str(listing),str(card),str(raw),'1','true','0'],stdout=log,stderr=subprocess.STDOUT,check=True,cwd=base)
        reports.append(dict(coverage=validate_root(raw,text,entries),contract=validate_v6_product(raw,text)))
        outputs.append((raw,text))
    projections=[]
    if args.phase=='pilot' and config['family']!='Q0':
        for index,(raw,actual_text) in enumerate(outputs):
            bits=int(settings(actual_text)['FilledHistograms'][0]);mask=259
            if settings(actual_text)['SkipCovarianceMatrix']==['0']:mask+=65536
            if bits&128:mask+=8192+32768
            for power in (1,2):
                out=artifacts/('product%d_n%d.root'%(index,power))
                scratch=work/('projection%d_n%d'%(index,power))
                command=[sys.executable,str(base/'validation/run3Unfolding/project_response.py'),str(raw),str(out),'--power',str(power),'--mask',str(mask),'--scratch',str(scratch),'--library',str(base/'plotting/standardManager.so')]
                with (artifacts/('projection%d_n%d.log'%(index,power))).open('w') as log:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True,cwd=base)
                projection=validate_v6_product(out,actual_text,power)
                provenance=json.loads((scratch/'projection_receipt.json').read_text())
                projection.update({k:provenance[k] for k in ('input_sha256','output_sha256','library_sha256','macro_sha256')})
                projections.append(projection)
                shutil.copy2(scratch/'projection_receipt.json',artifacts/('projection%d_n%d.json'%(index,power)))
    # Retain native logs/cards/ledgers and pair exports; never package forests.
    bundle=work/'artifacts.tar.gz'
    with tarfile.open(bundle,'w:gz') as archive:archive.add(artifacts,arcname='artifacts')
    publish=[bundle]+[p for p in artifacts.rglob('*.root')]
    host,directory=xrd_path(destination);subprocess.run(['xrdfs',host,'mkdir','-p',directory],check=True)
    published=[]
    for path in publish:
        name='artifacts.tar.gz' if path==bundle else path.relative_to(artifacts).as_posix().replace('/','__')
        url=destination+'/'+name
        subprocess.run(['xrdcp','--retry','3','--cksum','adler32','--posc','--force',str(path),url],check=True)
        published.append(dict(name=name,url=url,sha256=sha256(path),size=path.stat().st_size))
    receipt=dict(job,status='PASS',job_sha256=identity,artifacts=published,validation=reports,
        projections=projections,source_entries=entries,processed_expected=expected_events(entries,cap),
        submitted_role=config['role'],qualification='NOT_PHYSICS_QUALIFIED',completed_utc=dt.datetime.now(dt.timezone.utc).isoformat())
    record=work/'result.run.json';record.write_text(json.dumps(receipt,indent=2)+'\n')
    subprocess.run(['xrdcp','--retry','3','--cksum','adler32','--posc',str(record),receipt_url],check=True)
    print('V6_SUCCESS',receipt_url,flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('card_id')
    parser.add_argument('shard', type=int)
    parser.add_argument('archive_sha256')
    parser.add_argument('phase', nargs='?', default='historical')
    parser.add_argument('attempt', nargs='?', default='legacy')
    args = parser.parse_args()
    if not re.fullmatch('[a-f0-9]{64}', args.archive_sha256):
        parser.error('Invalid archive checksum')
    base = Path.cwd()
    manifest = json.loads((base / 'campaign.json').read_text())
    if manifest.get('profile') == 'preapproval-v6':
        try:
            return run_v6(args,base,manifest)
        except BaseException:
            # Preserve native errors in durable scheduler stdout even before publication.
            for log in sorted((base.parent/'job'/'artifacts').rglob('*.log')):
                print('FAILED_WORKER_LOG',str(log),flush=True)
                print(''.join(log.read_text(errors='replace').splitlines(keepends=True)[-120:]),flush=True)
            raise
    config = next(c for c in manifest['configurations'] if c['id'] == args.card_id)
    shards = manifest['samples'][config['sample']]['shards']
    if args.shard < 0 or args.shard >= len(shards):
        parser.error('Invalid shard index')
    inputs = shards[args.shard]
    card = base / config['card']
    if sha256(card) != config['card_sha256']:
        raise ValueError('Frozen card checksum mismatch')
    for relative, checksum in manifest['runtime_sha256'].items():
        if sha256(base / relative) != checksum:
            raise ValueError('Runtime checksum mismatch: ' + relative)
    output_url = config['output_url'] + '/job%05d.root' % args.shard
    receipt_url = output_url[:-5] + '.run.json'
    job = {'campaign': manifest['tag'], 'card_id': args.card_id, 'shard': args.shard,
           'archive_sha256': args.archive_sha256, 'card_sha256': config['card_sha256'],
           'inputs': inputs, 'output_url': output_url}
    identity = hashlib.sha256(json.dumps(job, sort_keys=True).encode()).hexdigest()
    work = base.parent / 'job'
    work.mkdir()
    output = work / 'result.root'
    if remote_exists(receipt_url):
        copy(receipt_url, work / 'previous.json')
        previous = json.loads((work / 'previous.json').read_text())
        if previous.get('status') != 'PASS' or previous.get('job_sha256') != identity:
            raise ValueError('Existing receipt belongs to another job/payload')
        copy(output_url, output)
        if sha256(output) != previous['output_sha256']:
            raise ValueError('Existing output differs from its completion receipt')
        print('ALREADY_COMPLETE', output_url, flush=True)
        return
    paths, entries = [], []
    for i, item in enumerate(inputs):
        local = work / ('input%d.root' % i)
        stage(item, local)
        paths.append(str(local))
        entries.append(root_entries(local))
    if config['donors']:
        donor_paths = []
        for i, item in enumerate(config['donors']):
            local = work / ('donor%d.root' % i)
            stage(item, local)
            donor_paths.append(str(local))
        # Preserve the frozen card; only resolve its complete donor list to scratch.
        (base / config['mixing_list']).write_text('\n'.join(donor_paths) + '\n')
    input_list = work / 'inputs.txt'
    input_list.write_text('\n'.join(paths) + '\n')
    subprocess.run([str(base / 'eecAnalysis'), str(input_list), str(card),
                    str(output), '1', 'true', '0'], check=True)
    validation = validate_root(output, card.read_text(), entries)
    receipt = dict(job, status='PASS', job_sha256=identity,
                   completed_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                   output_sha256=sha256(output), output_size=output.stat().st_size,
                   validation=validation,
                   limits=manifest['limitations'])
    host, directory = xrd_path(config['output_url'])
    subprocess.run(['xrdfs', host, 'mkdir', '-p', directory], check=True)
    # Unique campaign/card/shard names; retry only unpublished shards.
    # POSC removes partial copies. A matching receipt is the completion authority.
    subprocess.run(['xrdcp', '--retry', '3', '--cksum', 'adler32', '--posc',
                    '--force', str(output), output_url], check=True)
    record = work / 'result.run.json'
    record.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    subprocess.run(['xrdcp', '--retry', '3', '--cksum', 'adler32', '--posc',
                    str(record), receipt_url], check=True)
    print('RUN3_MC_SUCCESS', output_url, flush=True)


if __name__ == '__main__':
    main()
