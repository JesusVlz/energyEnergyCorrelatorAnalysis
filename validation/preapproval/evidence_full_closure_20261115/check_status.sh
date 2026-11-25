#!/bin/bash
# Read-only campaign status. Published receipt counts are not a fresh hash audit.
exec python3 - <<'CHECK'
import datetime,json,subprocess
from pathlib import Path
root=Path('/afs/cern.ch/user/j/jvelazqu/condor/production/FullClosure_20261115_v1')
state=json.loads((root/'v6_submissions.json').read_text())
manifest=json.loads((root/'manifest.json').read_text())
print('UTC:',datetime.datetime.now(datetime.timezone.utc).isoformat(),flush=True)
mirror=root/'parallel_v1/finalization/manual_live_status.json'
if mirror.exists():print('DURABLE MANUAL PROGRESS',mirror.read_text(),flush=True)
controllers=[state[k] for k in ('full_closure_parallel','full_closure_dag','pending_full_closure_recovery') if k in state]
for controller in controllers:
 print('CONTROLLER',json.dumps({k:v for k,v in controller.items() if k not in ('finalization_waiter','closure_jobs','manual_finalization')}),flush=True)
 target=Path(controller['path'])
 if 'parallel_id' in controller:
  index=json.loads((target/'parallel_index.json').read_text())
  print('VALIDATED AT SUBMISSION',len(index['validated']),'INDEPENDENT SHARDS',len(index['jobs']),flush=True)
  for cid,record in controller.get('closure_jobs',{}).items():
   print('CLOSURE',cid,record.get('status'),record.get('cluster'),flush=True)
  waiter=target/'finalization/wait_status.json'
  if controller.get('manual_finalization'):
   manual=controller['manual_finalization'];status=Path(manual['runtime']).parent/'manual_status.json'
   print('MANUAL FINALIZATION',status.read_text() if status.exists() else json.dumps(manual),flush=True)
   for name in ('pp_manual_status.json','review_status.json'):
    extra=status.parent/name
    if extra.exists():print(name,extra.read_text(),flush=True)
  elif waiter.exists():print('CLOSURE ADMISSION',waiter.read_text(),flush=True)
  elif 'finalization_waiter' in controller:print('CLOSURE ADMISSION: first audited attempt in progress',flush=True)
  for group in index['groups']:
   print('GROUP',json.dumps({k:group.get(k) for k in ('card_id','validated','pending','status','cluster')}),flush=True)
 else:
  for name in ('node_status.txt','handoff.json'):
   path=target/name
   if path.exists():print(name+'\n'+'\n'.join(path.read_text().splitlines()[:22]),flush=True)
for config in manifest['configurations']:
 path=Path(manifest['output_root'])/config['sample']/config['id']/'production'
 print('PUBLISHED RECEIPTS',config['id'],len(list(path.glob('job*.run.json'))),'/',config['job_count'],flush=True)
ids=[c.get('dag_cluster') for c in controllers if c.get('dag_cluster')]
constraint='Owner == "jvelazqu" && ('+' || '.join(['ClusterId == '+str(i) for i in ids]+['EECRun3Campaign == "'+manifest['archive_sha256'][:16]+'"'])+')'
try:
 result=subprocess.run(['condor_q','-name','bigbird28.cern.ch','-constraint',constraint],capture_output=True,text=True,timeout=30,check=True)
 if '-- Schedd: bigbird28.cern.ch' not in result.stdout:raise ValueError('Scheduler identity missing')
 print(result.stdout,flush=True)
except (subprocess.SubprocessError,OSError,ValueError) as error:
 print('QUEUE QUERY UNAVAILABLE:',error,'; durable status above is not a live queue snapshot')
CHECK
