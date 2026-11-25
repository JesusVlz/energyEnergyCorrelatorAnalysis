from pathlib import Path
import json,tarfile,hashlib,shutil,subprocess,shlex
from urllib.parse import urlsplit
repo=Path('/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis');campaign=Path('/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_pairs_v5');root=campaign/'pair_count_pilot_02';root.mkdir();(root/'logs').mkdir();work=Path('/tmp/jvelazqu/v6_pair_count_payload_02');work.mkdir()
(work/'validation/run3Pairs').mkdir(parents=True);(work/'trackCorrectionTables').mkdir();(work/'manifests').mkdir()
for f in (repo/'validation/run3Pairs').glob('*.py'):shutil.copy2(f,work/'validation/run3Pairs'/f.name)
reference='trackCorrectionTables/trackPairEfficiencyCorrection_pp2017_32DeltaRBins_2023-07-11.root';shutil.copy2(repo/reference,work/reference)
m=json.loads((campaign/'manifest.json').read_text());commands=[];artifacts=[]
for system,sample in [('OO','OOMC'),('pp','ppMC')]:
 config=next(c for c in m['configurations'] if c['sample']==sample and c['family']=='P0' and c['working_point']=='Nominal')
 rpath=Path(m['output_root'])/sample/config['id']/'pilot/job00000.run.json';r=json.loads(rpath.read_text());bundle=next(a for a in r['artifacts'] if a['name']=='artifacts.tar.gz');path=Path('/'+urlsplit(bundle['url']).path.lstrip('/'))
 if hashlib.sha256(path.read_bytes()).hexdigest()!=bundle['sha256']:raise ValueError('Changed pair bundle')
 artifacts.append(bundle);tasks=[]
 commands.extend(['mkdir -p exports/'+system+' counts/'+system+' validation_outputs/'+system,'xrdcp --nopbar --cksum adler32 --posc '+shlex.quote(bundle['url'])+' '+system+'.tar.gz',"printf '%s  %s\\n' "+bundle['sha256']+' '+system+'.tar.gz | sha256sum -c -','tar -xzf '+system+'.tar.gz -C exports/'+system])
 with tarfile.open(path) as archive:
  members=archive.getmembers()
  if any(Path(x.name).is_absolute() or '..' in Path(x.name).parts or not(x.isfile() or x.isdir()) for x in members):raise ValueError('Unsafe pair bundle')
  for i,inp in enumerate(r['inputs']):
   names=dict(jsonl='artifacts/pairs%d.jsonl'%i,metadata='artifacts/pairs%d.jsonl.metadata.json'%i,raw_ledger='artifacts/pairs%d.native/reco.jsonl.events.jsonl'%i)
   hashes={k:hashlib.sha256(archive.extractfile(n).read()).hexdigest() for k,n in names.items()}
   tasks.append(dict(system=system,input=inp['path'],file_index=inp['index'],sample_namespace=config['namespace'],entry_limit=1000,input_identity=inp,preparation_version='preapproval-v6',native_export_sha256=hashes,scope='BOUNDED_PILOT_ONLY_NOT_PRODUCTION'))
   commands.append('python3 validation/run3Pairs/batch_worker.py --manifest manifests/'+system+'.json --task-index '+str(i)+' --output-dir counts/'+system+' --scratch scratch --export-jsonl exports/'+system+'/'+names['jsonl']+' --metadata exports/'+system+'/'+names['metadata']+' --raw-ledger exports/'+system+'/'+names['raw_ledger'])
 (work/'manifests'/(system+'.json')).write_text(json.dumps(dict(profile='preapproval-v6',tasks=tasks,scope='First two frozen inputs, first 1000 events each; candidate diagnostic only'),indent=2)+'\n')
 commands.append('python3 validation/run3Pairs/batch_pairs.py --profile preapproval-v6 merge-training manifests/'+system+'.json counts/'+system+' '+system+'_training.json.gz --system '+system+' --identity-db '+system+'_identities.sqlite')
 for task in tasks:
  prefix=system+'_%03d'%task['file_index'];commands.append('python3 validation/run3Pairs/batch_pairs.py --profile preapproval-v6 validate counts/'+system+'/'+prefix+'.holdout.jsonl.gz '+system+'_training.json.gz validation_outputs/'+system+'/'+prefix+'.validation.json.gz')
 commands.append('python3 validation/run3Pairs/batch_pairs.py --profile preapproval-v6 merge-validation '+system+'_training.json.gz validation_outputs/'+system+' '+system+'_candidate.json.gz')
# Reuse the successfully persisted OO sufficient counts and holdout reductions.
prior=Path(m['output_root'])/'review/pair_count_pilot_01'
prior_receipt=json.loads((prior/'count_receipt.json').read_text())
prior_bundle=prior/'count_results.tar.gz'
if hashlib.sha256(prior_bundle.read_bytes()).hexdigest()!=prior_receipt['artifact_sha256']:raise ValueError('Changed prior OO count bundle')
start=next(i for i,line in enumerate(commands) if line.startswith('mkdir -p exports/pp '))
commands=['xrdcp --nopbar --cksum adler32 --posc '+shlex.quote('root://eoscms.cern.ch/'+str(prior_bundle))+' prior_counts.tar.gz',
    "printf '%s  %s\\n' "+prior_receipt['artifact_sha256']+' prior_counts.tar.gz | sha256sum -c -',
    'tar -xzf prior_counts.tar.gz counts/OO validation_outputs/OO OO_training.json.gz',
    'python3 validation/run3Pairs/batch_pairs.py --profile preapproval-v6 merge-validation OO_training.json.gz validation_outputs/OO OO_candidate.json.gz']+commands[start:]
(work/'count.sh').write_text('#!/bin/bash\nset -euo pipefail\n'+'\n'.join(commands)+'\n')
with tarfile.open(root/'count_payload.tar.gz','w:gz') as t:t.add(work,arcname='analysis')
sha=hashlib.sha256((root/'count_payload.tar.gz').read_bytes()).hexdigest();(root/'count_payload.tar.gz.sha256').write_text(sha+'  count_payload.tar.gz\n')
base=m['output_root']+'/review/pair_count_pilot_02'
script='''#!/bin/bash
set -eo pipefail
sha256sum -c count_payload.tar.gz.sha256
tar -xzf count_payload.tar.gz
cd analysis
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh
set +e
bash count.sh > count.log 2>&1
eec_count_rc=$?
set -e
printf '%s\\n' "$eec_count_rc" > count_exit_code.txt
# Native export bundles are immutable inputs, not repeated in the result archive.
python3 - <<'MAKE'
import tarfile,pathlib,json,hashlib,datetime
with tarfile.open('count_results.tar.gz','w:gz') as t:
 for p in pathlib.Path('.').iterdir():
  if p.name in ('counts','validation_outputs','manifests','count.log','count_exit_code.txt') or p.name.endswith(('_candidate.json.gz','_training.json.gz')):t.add(p,arcname=p.name)
p=pathlib.Path('count_results.tar.gz');rc=int(pathlib.Path('count_exit_code.txt').read_text())
import gzip
shape={p.name:json.load(gzip.open(p,'rt')).get('shape_status') for p in pathlib.Path('.').glob('*_candidate.json.gz')}
r=dict(shape_status=shape,status='CANDIDATE_DIAGNOSTIC' if rc==0 else 'FAILED',exit_code=rc,artifact_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),artifact_bytes=p.stat().st_size,scope='Nominal OO and pp pilot only; 2x1000 events/system',qualification='NOT_QUALIFIED; no map application authorized by this receipt',utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
pathlib.Path('../count_receipt.json').write_text(json.dumps(r,indent=2)+'\\n')
MAKE
xrdfs root://eoscms.cern.ch mkdir -p '''+shlex.quote(base)+'''
xrdcp --nopbar --cksum adler32 --posc count_results.tar.gz '''+shlex.quote('root://eoscms.cern.ch/'+base+'/count_results.tar.gz')+'''
xrdcp --nopbar --cksum adler32 --posc ../count_receipt.json '''+shlex.quote('root://eoscms.cern.ch/'+base+'/count_receipt.json')+'''
'''
(root/'run_count.sh').write_text(script);(root/'run_count.sh').chmod(0o755)
(root/'count.sub').write_text(f'''universe = vanilla
initialdir = {root}
executable = {root}/run_count.sh
log = {root}/logs/count.$(ClusterId).log
output = {root}/logs/count.$(ClusterId).$(ProcId).out
error = {root}/logs/count.$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {root}/count_payload.tar.gz,{root}/count_payload.tar.gz.sha256
transfer_output_files = count_receipt.json
request_cpus = 1
request_memory = 8000MB
request_disk = 12000MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "workday"
+JobBatchName = "EEC_v6_pair_count_pilot_02"
+EECRun3Campaign = "{m['archive_sha256'][:16]}"
+EECV6LogicalJob = "pair_count_pilot_02:diagnostic:0"
max_retries = 0
queue 1
''')
(root/'manifest.json').write_text(json.dumps(dict(status='PREPARED',payload_sha256=sha,native_archive_sha256=m['archive_sha256'],artifacts=artifacts,profile='preapproval-v6',working_point='Nominal',systems=['OO','pp'],qualification='candidate only',output_root=base),indent=2)+'\n')
subprocess.run(['bash','-n',str(root/'run_count.sh')],check=True);subprocess.run(['bash','-n',str(work/'count.sh')],check=True)
subprocess.run(['condor_submit','-dry-run',str(root/'dryrun.ads'),str(root/'count.sub')],check=True)
print(root,sha)
