from pathlib import Path
import json,hashlib,shutil,tarfile,subprocess,shlex
repo=Path('/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis')
e=repo/'validation/preapproval/evidence_v6_20261115';root=Path('/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_v4/response_scan_pilot_01');root.mkdir();(root/'logs').mkdir()
work=Path('/tmp/jvelazqu/v6_scan_payload');work.mkdir();(work/'runtime').mkdir();(work/'ledgers').mkdir();(work/'evidence').mkdir()
for folder in ('plotting','src','validation/run3Unfolding'):
 target=work/folder;target.mkdir(parents=True,exist_ok=True)
 for p in (repo/folder).iterdir():
  if p.is_file() and p.suffix in ('.h','.py'):shutil.copy2(p,target/p.name)
shutil.copy2(e/'runtime/standardManager.so',work/'runtime/standardManager.so')
source=json.loads((e/'response_pilots/channels.json').read_text());staging={};hashrows=[]
for c in source['channels']:
 for key in ('train','validation'):
  path=Path(c[key]);sha=hashlib.sha256(path.read_bytes()).hexdigest();local='products/'+sha+'.root';staging[local]='root://eoscms.cern.ch/'+str(path);c[key]=local
 evidence=json.loads(Path(c['split_evidence']).read_text())
 for ledger in evidence['ledgers']:
  src=Path(ledger['path']);target=work/'ledgers'/(ledger['sha256']+'.csv.gz')
  if not target.exists():shutil.copy2(src,target)
  ledger['path']='../ledgers/'+target.name
 evidencepath=work/'evidence'/(c['id']+'.json');evidencepath.write_text(json.dumps(evidence,indent=2)+'\n');c['split_evidence']='evidence/'+evidencepath.name
(work/'channels.json').write_text(json.dumps(source,indent=2)+'\n')
for name,url in staging.items():hashrows.append(Path(name).stem+'  '+name)
(work/'products.sha256').write_text('\n'.join(hashrows)+'\n')
copylines=['xrdcp --nopbar --cksum adler32 --posc '+shlex.quote(url)+' '+shlex.quote(name) for name,url in staging.items()]
base='/eos/cms/store/group/phys_heavyions/condor_out/jvelazqu/PreapprovalV6_20261115_v4/review/response_scan_pilot_01'
script='''#!/bin/bash
set -eo pipefail
sha256sum -c scan_payload.tar.gz.sha256
tar -xzf scan_payload.tar.gz
cd analysis
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh
set -u
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir products
'''+ '\n'.join(copylines)+'''
sha256sum -c products.sha256
set +e
python3 validation/run3Unfolding/run3_study.py scan --manifest channels.json --output scan_results --drawing-library runtime/standardManager.so > scan.log 2>&1
eec_scan_rc=$?
set -e
printf '%s\\n' "$eec_scan_rc" > scan_exit_code.txt
# Persist failed support gates as well as any real solver output.
tar -czf scan_results.tar.gz scan_results scan.log scan_exit_code.txt channels.json products.sha256 evidence
sha256sum scan_results.tar.gz > scan_results.tar.gz.sha256
xrdfs root://eoscms.cern.ch mkdir -p '''+shlex.quote(base)+'''
xrdcp --nopbar --cksum adler32 --posc scan_results.tar.gz '''+shlex.quote('root://eoscms.cern.ch/'+base+'/scan_results.tar.gz')+'''
xrdcp --nopbar --cksum adler32 --posc scan_results.tar.gz.sha256 '''+shlex.quote('root://eoscms.cern.ch/'+base+'/scan_results.tar.gz.sha256')+'''
python3 - <<'DONE'
import json,hashlib,pathlib,datetime
p=pathlib.Path('scan_results.tar.gz')
r=dict(stage='RooUnfold pilot scan',status='EXECUTED' if pathlib.Path('scan_exit_code.txt').read_text().strip()=='0' else 'EXECUTED_WITH_BLOCKED_CHANNELS',exit_code=int(pathlib.Path('scan_exit_code.txt').read_text()),artifact_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),artifact_bytes=p.stat().st_size,channels=list(__import__('csv').DictReader(open('scan_results/channel_status.csv'))),qualification='NOT_PHYSICS_QUALIFIED',utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
pathlib.Path('../scan_receipt.json').write_text(json.dumps(r,indent=2)+'\\n')
DONE
xrdcp --nopbar --cksum adler32 --posc ../scan_receipt.json '''+shlex.quote('root://eoscms.cern.ch/'+base+'/scan_receipt.json')+'''
'''
(root/'run_scan.sh').write_text(script);(root/'run_scan.sh').chmod(0o755)
with tarfile.open(root/'scan_payload.tar.gz','w:gz') as t:t.add(work,arcname='analysis')
archive=hashlib.sha256((root/'scan_payload.tar.gz').read_bytes()).hexdigest();(root/'scan_payload.tar.gz.sha256').write_text(archive+'  scan_payload.tar.gz\n')
manifest=json.loads((root.parent/'manifest.json').read_text());tag=manifest['archive_sha256'][:16]
sub=f'''universe = vanilla
initialdir = {root}
executable = {root}/run_scan.sh
log = {root}/logs/scan.$(ClusterId).log
output = {root}/logs/scan.$(ClusterId).$(ProcId).out
error = {root}/logs/scan.$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {root}/scan_payload.tar.gz,{root}/scan_payload.tar.gz.sha256
transfer_output_files = scan_receipt.json
request_cpus = 1
request_memory = 8000MB
request_disk = 12000MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "workday"
+JobBatchName = "EEC_v6_response_scan_pilot_01"
+EECRun3Campaign = "{tag}"
+EECV6LogicalJob = "response_scan_pilot_01:diagnostic:0"
+EECV6Phase = "diagnostic"
max_retries = 0
queue 1
'''
(root/'scan.sub').write_text(sub)
(root/'manifest.json').write_text(json.dumps(dict(status='PREPARED_NOT_SUBMITTED',archive_sha256=archive,producer_archive_sha256=manifest['archive_sha256'],output_root=base,channels=10,fold_directions=['A_to_B','B_to_A'],iterations=list(range(1,21)),concurrency='counts against main campaign six slots; no extra slot beyond global twelve',source_sha256={str(p.relative_to(work)):hashlib.sha256(p.read_bytes()).hexdigest() for p in work.rglob('*') if p.is_file()}),indent=2)+'\n')
subprocess.run(['bash','-n',str(root/'run_scan.sh')],check=True)
subprocess.run(['condor_submit','-dry-run',str(root/'dryrun.ads'),str(root/'scan.sub')],check=True)
print(root,archive)
