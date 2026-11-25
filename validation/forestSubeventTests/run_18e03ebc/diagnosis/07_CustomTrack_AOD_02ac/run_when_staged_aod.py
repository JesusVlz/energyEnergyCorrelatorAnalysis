import datetime,json,pathlib,subprocess,time,gfal2
base=pathlib.Path(__file__).resolve().parent
request=json.loads((base/'recall_request.json').read_text())
ctx=gfal2.creat_context();ctx.set_opt_integer('HTTP PLUGIN','OPERATION_TIMEOUT',25)
state={'input':request['input'],'events_requested':500,'status':'WAITING_FOR_TAPE','workflow':'AODPAT plus HiForest in one cmsRun','gen_process':'SIM'}
def save(status,**kwargs):
    state.update(status=status,updated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),**kwargs)
    (base/'pipeline_status.json').write_text(json.dumps(state,indent=2)+'\n')
    print(state['updated_utc'],status,flush=True)
def run(stage,command,timeout):
    save(stage)
    with (base/(stage.lower()+'.log')).open('w') as out:
        p=subprocess.run(command,cwd=base,stdout=out,stderr=subprocess.STDOUT,timeout=timeout)
    if p.returncode:raise RuntimeError(stage+' failed with exit '+str(p.returncode))
try:
    deadline=datetime.datetime.fromisoformat(request['timestamp_utc']).timestamp()+3540
    while True:
        try:ready=ctx.bring_online_poll(request['pfn'],request['response'][1])
        except Exception as exc:
            save('WAITING_FOR_TAPE',last_poll_error=str(exc));ready=0
        if ready==1:break
        save('WAITING_FOR_TAPE')
        if time.time()>=deadline:
            save('STAGING_TIMEOUT');raise SystemExit(2)
        time.sleep(60)
    target=pathlib.Path('/tmp/jvelazqu/eec_aod_02ac/input_aod.root')
    if target.exists():raise RuntimeError('Refusing to overwrite pre-existing staged input: '+str(target))
    run('COPYING_INPUT',['gfal-copy','-t','1200','-T','1200','-K','ADLER32:dc608948',request['pfn'],target.as_uri()],1250)
    run('SCANNING_AOD_TRUTH',['bash',str(base/'scan_aod_truth.sh')],900)
    run('PRODUCING_FOREST',['bash',str(base/'run_aod_forest.sh')],1800)
    run('CHECKING_SUBEVENT_ACTIVITY',['bash',str(base/'check_aod_forest.sh')],300)
    save('COMPLETE',forest=str(base/'forest.root'),activity=str(base/'subevent_activity.json'))
except Exception as exc:
    save('FAILED',error=str(exc));raise
