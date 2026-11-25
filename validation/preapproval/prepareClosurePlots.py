#!/usr/bin/env python3
"""Freeze receipt-bound histogram-only scans and ROOT renderers into one batch job."""
import argparse,csv,gzip,hashlib,json,shutil,tarfile,shlex
from pathlib import Path
REPO=Path(__file__).resolve().parents[2]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,d):p.write_text(json.dumps(d,indent=2)+'\n')
def main():
 p=argparse.ArgumentParser();p.add_argument('--manifests',type=Path,nargs='+',required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--control',type=Path,required=True);p.add_argument('--destination',required=True);a=p.parse_args()
 a.output.mkdir(parents=True,exist_ok=False);root=a.output/'analysis';root.mkdir();(root/'products').mkdir();(root/'evidence').mkdir();runtime=REPO/'validation/preapproval/evidence_v6_20261115/runtime'
 for folder,pattern in [('plotting','*.h'),('src','*.h'),('validation/run3Unfolding','*.py')]:
  dest=root/folder;dest.mkdir(parents=True,exist_ok=True)
  for f in (REPO/folder).glob(pattern):shutil.copy2(f,dest/f.name)
 for name in ('studyRun3JetPtClosure.C','plotRun3JetQA.C','plotRun3IterationClosure.C','plotRun3EECIterationSpectra.C'):
  shutil.copy2(REPO/'plotting'/name,root/'plotting'/name)
 (root/'runtime').mkdir();shutil.copy2(runtime/'standardManager.so',root/'runtime/standardManager.so');shutil.copytree(runtime/'RooUnfold305_templates',root/'runtime/RooUnfold305_templates')
 channels=[];origins=[]
 for mp in a.manifests:
  for c in json.loads(mp.read_text())['channels']:
   c=dict(c);original=dict(c);ep=Path(c['split_evidence']);e=json.loads(ep.read_text());ed=root/'evidence'/c['id'];ed.mkdir();totals=[0,0]
   for item in e['ledgers']:
    f=Path(item['path']);assert sha(f)==item['sha256'];shutil.copy2(f,ed/f.name);item['path']=f.name
    with gzip.open(f,'rt') as z:
     for row in csv.DictReader(z):totals[int(row['fold'])]+=1
   assert all(totals)
   for key in ('train','validation'):
    f=Path(c[key]);digest=sha(f);assert digest==e['product_sha256'][key];dest=root/'products'/(digest+'.root')
    if not dest.exists():shutil.copy2(f,dest)
    c[key]='products/'+dest.name
   save(ed/'split.json',e);c['split_evidence']='evidence/'+c['id']+'/split.json';c['fake_scales']={'A_to_B':totals[1]/totals[0],'B_to_A':totals[0]/totals[1]};c['fake_exposure_definition']='Raw physical-event ledger counts, global for activity slices; fixed across iterations; not a fitted yield scaling.';c['raw_fold_events']=totals
   channels.append(c);origins.append({'channel':original,'original_manifest':str(mp.resolve()),'manifest_sha256':sha(mp),'fold_events':totals})
 save(root/'channels.json',{'schema_version':1,'profile':'preapproval-v6','delta_r_region':[.008,.39],'channels':channels});save(root/'input_origins.json',origins)
 commands=['#include "plotting/studyRun3JetPtClosure.C"','void runJetPt(){']
 for c in channels:
  if c['power']!=1:continue
  out='jet_pt/'+c['id'].removesuffix('_n1');commands+=['gSystem->mkdir('+json.dumps(out)+',true);','studyRun3JetPtClosure('+','.join([json.dumps(c['train']),json.dumps(c['validation']),json.dumps(out),str(c['activity'][0]),str(c['activity'][1]),str(c['fake_scales']['A_to_B']),str(c['fake_scales']['B_to_A'])])+');']
 commands+=['}'];(root/'runJetPt.C').write_text('\n'.join(commands)+'\n')
 (root/'render.py').write_text('''import json,subprocess,pathlib
channels=json.loads(pathlib.Path('channels.json').read_text())['channels']
commands=[]
for c in channels:
 source=pathlib.Path('scan_results')/c['id']/'unfolding_scan.root'
 if not source.exists():continue
 dest=pathlib.Path('closure_figures')/c['id'];dest.mkdir(parents=True)
 label=c['id'].replace('_',' ') + ('; Jet ID off' if c['system']=='pp' else '')
 for j,(lo,hi) in enumerate([(10,20),(20,30),(30,40),(40,80),(80,120),(120,160)],1):
  for macro,stem in [('plotRun3IterationClosure','ratios_chi2'),('plotRun3EECIterationSpectra','spectra')]:
   expr='plotting/'+macro+'.C('+','.join([json.dumps(str(source)),json.dumps(str(dest/(stem+'_'+str(lo)+'_'+str(hi)))),json.dumps(label),str(j),str(lo),str(hi)])+')'
   cmd=['root','-l','-b','-q','-e','gSystem->Load("runtime/standardManager.so");gSystem->Load("libRooUnfold");',expr]
   subprocess.run(cmd,check=True)
''')
 hashes={str(f.relative_to(root)):sha(f) for f in root.rglob('*') if f.is_file()};save(root/'payload_files.json',hashes)
 with tarfile.open(a.output/'closure_payload.tar.gz','w:gz') as t:t.add(root,arcname='analysis')
 digest=sha(a.output/'closure_payload.tar.gz');(a.output/'closure_payload.tar.gz.sha256').write_text(digest+'  closure_payload.tar.gz\n')
 destination='root://eoscms.cern.ch/'+a.destination
 script='''#!/bin/bash
set -eo pipefail
sha256sum -c closure_payload.tar.gz.sha256
tar -xzf closure_payload.tar.gz
cd analysis
source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh
export ROOT_INCLUDE_PATH="$PWD/runtime/RooUnfold305_templates:$ROOT_INCLUDE_PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
set -u
python3 - <<'VERIFY'
import hashlib,json,pathlib
for name,digest in json.loads(pathlib.Path('payload_files.json').read_text()).items():
 assert hashlib.sha256(pathlib.Path(name).read_bytes()).hexdigest()==digest,name
VERIFY
set +e
python3 validation/run3Unfolding/run3_study.py scan --manifest channels.json --output scan_results --drawing-library runtime/standardManager.so > scan.log 2>&1
scan_rc=$?
root -l -b -q -e 'gSystem->Load("runtime/standardManager.so");gSystem->Load("libRooUnfold");' runJetPt.C > jet_pt.log 2>&1
jet_rc=$?
python3 render.py > render.log 2>&1
render_rc=$?
set -e
printf '%s %s %s\\n' "$scan_rc" "$jet_rc" "$render_rc" > exit_codes.txt
mkdir -p jet_pt closure_figures
tar -czf closure_results.tar.gz scan_results jet_pt closure_figures scan.log jet_pt.log render.log exit_codes.txt channels.json input_origins.json payload_files.json evidence
python3 - <<'RECEIPT'
import pathlib,hashlib,json,datetime,csv
p=pathlib.Path('closure_results.tar.gz')
r=dict(status='EXECUTED_DIAGNOSTIC',exit_codes=list(map(int,pathlib.Path('exit_codes.txt').read_text().split())),artifact_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),artifact_bytes=p.stat().st_size,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),channels=list(csv.DictReader(open('scan_results/channel_status.csv'))),qualification='NOT_PHYSICS_QUALIFIED')
pathlib.Path('../review_receipt.json').write_text(json.dumps(r,indent=2)+'\\n')
RECEIPT
'''
 script+='xrdfs root://eoscms.cern.ch mkdir -p '+shlex.quote(a.destination)+'\n'
 for name in ('closure_results.tar.gz','../review_receipt.json'):script+='xrdcp --nopbar --cksum adler32 --posc '+shlex.quote(name)+' '+shlex.quote(destination+'/'+Path(name).name)+'\n'
 (a.output/'run_closure.sh').write_text(script);(a.output/'run_closure.sh').chmod(0o755);(a.output/'logs').mkdir()
 control=str(a.control);sub=f'''universe = vanilla
initialdir = {control}
executable = {control}/run_closure.sh
log = {control}/logs/closure.$(ClusterId).log
output = {control}/logs/closure.$(ClusterId).$(ProcId).out
error = {control}/logs/closure.$(ClusterId).$(ProcId).err
should_transfer_files = YES
when_to_transfer_output = ON_EXIT
transfer_input_files = {control}/closure_payload.tar.gz,{control}/closure_payload.tar.gz.sha256
transfer_output_files = review_receipt.json
request_cpus = 1
request_memory = 8000MB
request_disk = 12000MB
requirements = (OpSysAndVer =?= "AlmaLinux9") && (Arch =?= "X86_64")
+JobFlavour = "workday"
+JobBatchName = "EEC_{a.control.name}"
+EECRun3Campaign = "{digest[:16]}"
+EECV6LogicalJob = "{a.control.name}:diagnostic:0"
+EECV6Phase = "diagnostic"
max_retries = 0
queue 1
''';(a.output/'closure.sub').write_text(sub);save(a.output/'manifest.json',{'payload_sha256':digest,'output_root':a.destination,'control':control,'channels':len(channels),'forest_processing':False});print(json.dumps({'output':str(a.output),'payload_sha256':digest,'channels':len(channels)}))
if __name__=='__main__':main()
