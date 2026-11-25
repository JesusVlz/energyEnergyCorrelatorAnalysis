#!/usr/bin/env python3
"""Complete-only native QA merge and ROOT plotting; no forest event loop."""
import argparse
import json
import os
from pathlib import Path
import subprocess
from manageRun3MC import verify
from mergeRun3MC import prepare_v6, merge_card, digest, write_json

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('production',type=Path);p.add_argument('config');p.add_argument('work',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args();a.work.mkdir(parents=True,exist_ok=True);a.output.mkdir(parents=True,exist_ok=True)
    manifest=verify(a.production);selected=[c for c in manifest['configurations'] if c['id']==a.config]
    if len(selected)!=1 or selected[0]['family'] not in ('G0','Q0'):raise ValueError('Expected one native G0/Q0 configuration')
    config=selected[0];manifest['configurations']=selected
    if not (a.work/'plan.json').exists():prepare_v6(a.production,a.work,manifest,'merged_fullReview_20261116')
    plan=json.loads((a.work/'plan.json').read_text())
    if len(plan['configurations'])!=1:raise ValueError('Full frozen input coverage required')
    os.environ['EEC_MERGE_BACKEND']='hadd'
    os.environ['EEC_HADD_FILTER_TMPDIR']='/dev/shm/jvelazqu_eec_hadd_20261116'
    merge_card(a.work,a.config)
    merged=plan['configurations'][0];raw=Path(merged['output_path']);report=json.loads(Path(merged['report_path']).read_text())
    if report['validation_status']!='PASS' or digest(raw)!=report['artifact']['sha256']:raise ValueError('Merged readback validation failed')
    level='Gen' if config['family']=='G0' else 'Reco'
    activities=[('inclusive',-1,100)] if config['sample']=='ppMC' else ([('integrated',-1,100)] if 'integrated' in a.config else [('0_30',0,30),('30_50',30,50),('50_90',50,90)])
    commands=[]
    for name,lo,hi in activities:
        dest=a.output/name;dest.mkdir(exist_ok=True)
        macros=[('plotRun3JetKinematicsAllBins',f'{json.dumps(str(raw))},{json.dumps(str(dest/level))},{json.dumps(level)},{lo},{hi}')]
        if level=='Reco':macros.append(('plotRun3JetQA',f'{json.dumps(str(raw))},{json.dumps(str(dest/"jetQA"))},{lo},{hi}'))
        for macro,args in macros:
            cmd=['root','-l','-b','-q',f'plotting/{macro}.C({args})'];commands.append(cmd)
            with (dest/(macro+'.log')).open('w') as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    pngs=list(a.output.rglob('*.png'))
    if not pngs:raise ValueError('No QA plots produced')
    write_json(a.output/'receipt.json',dict(status='COMPLETE_FULL_FROZEN_SAMPLE_QA',config=a.config,merged=merged['output_path'],merge_receipt=merged['report_path'],merge_sha256=report['artifact']['sha256'],expected_shards=config['job_count'],png_count=len(pngs),commands=commands,physical_event_overlap='NO_NATIVE_IDENTITY_LEDGER; unique frozen source files verified'))
    print('FULL_QA_PUBLISHED',a.config,len(pngs),flush=True)

if __name__=='__main__':main()
