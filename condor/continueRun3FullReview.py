#!/usr/bin/env python3
"""Continue the authorized full MC review, with durable complete-only gates."""
import datetime,fcntl,json,os,shutil,subprocess,sys,time,traceback
from pathlib import Path
from mergeRun3MC import write_json
from manageRun3MC import v6_receipt
from parallelFullClosure import no_active,campaign_constraint
from parallelRun3Companions import prepare as prepare_parallel,submit as submit_parallel
from manageRun3PairCounts import tick as count_tick
from manageRun3PairFinalization import tick as final_tick
REPO=Path(__file__).resolve().parents[1]
AFS=Path('/afs/cern.ch/user/j/jvelazqu/condor/production')
WORK=Path('/tmp/jvelazqu/FullReview_20261116_v1')
OUT=REPO/'figures/OO_pp_MC_fullReview_20261116'
COUNT=AFS/'FullReview_pair_counts_20261116_v1'
FINAL=AFS/'FullReview_pair_finalization_20261116_v2'

def alive(pid):
    try:os.kill(pid,0);return True
    except ProcessLookupError:return False

def main():
    WORK.mkdir(exist_ok=True);lock=(WORK/'.controller.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    path=WORK/'status.json';state=json.loads(path.read_text()) if path.exists() else dict(qa={},pp_production={'status':'WAITING_FOR_PILOTS'})
    state.update(pid=os.getpid(),host=os.uname().nodename,status='RUNNING')
    processes={}
    if 'OO_integrated_Reco' not in state['qa']:
        state['qa']['OO_integrated_Reco']=dict(status='RUNNING',pid=2181204,source='Existing manual complete merge launched in this session')
    configurations=[]
    for tag,sample in [('PreapprovalV6_20261115_v4','OOMC'),('PreapprovalV6_ppNoID_20261115_v2','ppMC')]:
        root=AFS/tag;m=json.loads((root/'manifest.json').read_text())
        for c in m['configurations']:
            if c['sample']==sample and c['family'] in ('G0','Q0') and c['submit_enabled']:
                label=('OO_integrated' if 'integrated' in c['id'] else 'OO_split') if sample=='OOMC' else 'pp_inclusive'
                label+='_'+('Gen' if c['family']=='G0' else 'Reco');configurations.append((root,m,c,label))
    def save():
        state['updated_utc']=datetime.datetime.now(datetime.timezone.utc).isoformat();write_json(WORK/'status.tmp.json',state);(WORK/'status.tmp.json').replace(path)
        shutil.copy2(path,OUT/'status.json')
        for source,name in [(COUNT/'status.json','pair_counts_status.json'),(FINAL/'status.json','pair_finalization_status.json')]:
            if source.exists():shutil.copy2(source,OUT/name)
        subprocess.run([sys.executable,str(REPO/'plotting/buildRun3FullReviewIndex.py')],check=True,stdout=subprocess.DEVNULL)
    deadline=time.monotonic()+72*3600
    while time.monotonic()<deadline:
        try:
            pp=state['pp_production'];root=AFS/'PreapprovalV6_ppPairsNoID_20261116_v1';m=json.loads((root/'manifest.json').read_text());configs=[c for c in m['configurations'] if c['family']=='P0' and c['submit_enabled']]
            if pp['status']=='WAITING_FOR_PILOTS':
                paths=[Path(m['output_root'])/c['sample']/c['id']/'pilot/job00000.run.json' for c in configs]
                pp['available_pilots']=sum(p.exists() for p in paths)
                if all(p.exists() for p in paths):
                    no_active(campaign_constraint(m))
                    for c in configs:
                        if v6_receipt(root,m,c,'pilot',0) is None:raise ValueError('Missing verified pilot')
                    folder=prepare_parallel(root,[c['id'] for c in configs],True)
                    pp.update(status='SUBMISSION_INTENT',index=str(folder/'index.json'));save()
                    submit_parallel(root,folder);pp['status']='FULL_PRODUCTION_SUBMITTED'
        except Exception as error:state['pp_production']['last_error']=repr(error);traceback.print_exc()
        for root,m,c,label in configurations:
            current=state['qa'].get(label)
            receipt=OUT/'jetQA'/label/'receipt.json'
            if receipt.exists():
                state['qa'][label]=dict(status='PUBLISHED',receipt=str(receipt));continue
            if current and current['status']=='RUNNING':
                process=processes.get(label);rc=process.poll() if process else (None if alive(current['pid']) else -1)
                if rc is not None:current.update(status='FAILED_REVIEW_REQUIRED',returncode=rc)
                continue
            if current and current['status']=='FAILED_REVIEW_REQUIRED':continue
            folder=Path(m['output_root'])/c['sample']/c['id']/'production';available=sum((folder/('job%05d.run.json'%i)).exists() for i in range(c['job_count']))
            state['qa'][label]=dict(status='WAITING_FOR_COMPLETE_PRODUCTION',available=available,expected=c['job_count'])
            if available!=c['job_count'] or sum(j['status']=='RUNNING' for j in state['qa'].values())>=2:continue
            log=WORK/(label+'.log');stream=log.open('a');process=subprocess.Popen([sys.executable,str(REPO/'condor/finalizeRun3NativeQA.py'),str(root),c['id'],str(WORK/label),str(OUT/'jetQA'/label)],cwd=REPO,stdout=stream,stderr=subprocess.STDOUT,start_new_session=True);stream.close();processes[label]=process
            state['qa'][label].update(status='RUNNING',pid=process.pid,log=str(log))
        for name,action in [('counts',lambda:count_tick(COUNT)),('pair_finalization',lambda:final_tick(FINAL))]:
            try:action();state[name]='MONITORED'
            except Exception as error:state[name]=repr(error);traceback.print_exc()
        save()
        fs=json.loads((FINAL/'state.json').read_text())
        if all(j['status']=='PUBLISHED' for j in state['qa'].values()) and len([j for j in fs['jobs'].values() if j['stage']=='finalize' and j['status']=='COMPLETE' and j.get('published')])==6:
            state['status']='QA_AND_PAIR_DIAGNOSTICS_PUBLISHED';save();return
        time.sleep(120)
    state['status']='CONTROLLER_DEADLINE_REVIEW_REQUIRED';save()
if __name__=='__main__':main()
