import concurrent.futures,json,pathlib,subprocess
base=pathlib.Path(__file__).resolve().parents[1]
jobs=json.loads((base/'manifest.json').read_text())['jobs']
def run(job):
    d=base/'diagnosis'/job['label']
    with (d/'dependencies.txt').open('w') as out,(d/'dependencies_stderr.log').open('w') as err:
        p=subprocess.run(['edmProvDump','-d','-f','prunedGenParticles','root://eoscms.cern.ch//eos/cms'+job['input']],stdout=out,stderr=err,timeout=180)
    print(job['label'],p.returncode,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(run,jobs))
