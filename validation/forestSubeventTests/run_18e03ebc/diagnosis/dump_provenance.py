import concurrent.futures,json,pathlib,subprocess,time
base=pathlib.Path(__file__).resolve().parents[1]
jobs=json.loads((base/'manifest.json').read_text())['jobs']
def run(job):
    directory=base/'diagnosis'/job['label'];directory.mkdir(exist_ok=True)
    start=time.monotonic()
    with (directory/'provenance.txt').open('w') as out,(directory/'provenance_stderr.log').open('w') as err:
        p=subprocess.run(['edmProvDump','-a','-e','root://eoscms.cern.ch//eos/cms'+job['input']],stdout=out,stderr=err,timeout=240)
    row={'label':job['label'],'returncode':p.returncode,'seconds':round(time.monotonic()-start,2),'provenance':str(directory/'provenance.txt')}
    print(json.dumps(row),flush=True)
    return row
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
    results=list(pool.map(run,jobs))
(base/'diagnosis'/'provenance_status.json').write_text(json.dumps(results,indent=2)+'\n')
