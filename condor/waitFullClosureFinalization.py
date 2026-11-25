#!/usr/bin/env python3
"""Bounded read-only scheduler retries before independent closure submission.

Never retries an existing submission intent. Authentication policy is unchanged.
"""
import argparse
import datetime as dt
import fcntl
import json
from pathlib import Path
import subprocess
import time

from mergeRun3MC import write_json
from submitFullClosureFinalization import submit


def may_defer(error, record_exists):
    if record_exists:
        return False
    if isinstance(error, subprocess.TimeoutExpired):
        return isinstance(error.cmd,list) and error.cmd and error.cmd[0]=='condor_q'
    return isinstance(error,ValueError) and str(error).startswith('Active jobs or unknown queue state:')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--production-root',type=Path,required=True)
    p.add_argument('--audit',type=Path,required=True)
    p.add_argument('--config',action='append',required=True)
    p.add_argument('--deadline-epoch',type=float,required=True)
    args=p.parse_args()
    owner=json.loads((args.production_root/'v6_submissions.json').read_text())['full_closure_parallel']
    folder=Path(owner['path'])/'finalization';folder.mkdir(exist_ok=True)
    with (folder/'waiter.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        state=dict(status='WAITING_FOR_SCHEDULER',started_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
            deadline_epoch=args.deadline_epoch,parallel_id=owner['parallel_id'],configurations=args.config,attempts=0)
        while time.time()<args.deadline_epoch:
            current=json.loads((args.production_root/'v6_submissions.json').read_text()).get('full_closure_parallel',{})
            if current.get('parallel_id')!=owner['parallel_id'] or current.get('path')!=owner['path'] or current.get('status')!='SUBMITTED':
                state['status']='STOPPED_OWNER_CHANGED'
                write_json(folder/'wait_status.json',state);return 4
            pending=[];submitted={}
            for cid in args.config:
                record=folder/(cid+'.json')
                if record.exists():
                    r=json.loads(record.read_text())
                    if r['status']!='SUBMITTED':
                        state.update(status='STOPPED_UNRESOLVED_INTENT',config=cid,record=str(record))
                        write_json(folder/'wait_status.json',state);return 2
                    submitted[cid]=r['cluster'];continue
                try:
                    submit(args.production_root,args.audit,[cid])
                    submitted[cid]=json.loads(record.read_text())['cluster']
                except Exception as error:
                    state['last_error']=repr(error)
                    if not may_defer(error,record.exists()):
                        state.update(status='STOPPED_ERROR',config=cid)
                        write_json(folder/'wait_status.json',state);raise
                    pending.append(cid)
                    print('DEFER',cid,repr(error),flush=True)
            state.update(attempts=state['attempts']+1,updated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),submitted=submitted,pending=pending)
            if not pending:
                state['status']='ALL_REQUESTED_CLOSURES_SUBMITTED'
                write_json(folder/'wait_status.json',state);return 0
            write_json(folder/'wait_status.json',state)
            time.sleep(min(60,max(0,args.deadline_epoch-time.time())))
        state['status']='DEADLINE_REACHED_NO_FURTHER_SUBMISSIONS'
        write_json(folder/'wait_status.json',state);return 3


if __name__=='__main__':raise SystemExit(main())
