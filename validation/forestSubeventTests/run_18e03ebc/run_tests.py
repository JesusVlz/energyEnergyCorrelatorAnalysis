import concurrent.futures, datetime, json, pathlib, subprocess, time
base=pathlib.Path(__file__).resolve().parent
manifest=json.loads((base/'manifest.json').read_text())
def run(job):
    start=time.monotonic()
    result=dict(job,status='RUNNING',started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    directory=pathlib.Path(job['directory'])
    status=directory/'status.json'
    status.write_text(json.dumps(result,indent=2)+'\n')
    print('START '+job['label'],flush=True)
    with (directory/'cmsRun.log').open('w') as log:
        try:
            proc=subprocess.run(['cmsRun','-j',str(directory/'FrameworkJobReport.xml'),job['config']],cwd=directory,stdout=log,stderr=subprocess.STDOUT,timeout=1800)
            result.update(exit_code=proc.returncode,status='COMPLETE' if proc.returncode==0 else 'FAILED')
        except subprocess.TimeoutExpired:
            result.update(exit_code=124,status='TIMEOUT')
    result['elapsed_seconds']=round(time.monotonic()-start,2)
    status.write_text(json.dumps(result,indent=2)+'\n')
    print('FINISH '+job['label']+' '+result['status']+' '+str(result['elapsed_seconds'])+'s',flush=True)
    return result
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as executor:
    results=list(executor.map(run,manifest['jobs']))
manifest['jobs']=results
(base/'run_results.json').write_text(json.dumps(manifest,indent=2)+'\n')
