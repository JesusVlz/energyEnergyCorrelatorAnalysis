import concurrent.futures,pathlib,subprocess,sys
base=pathlib.Path(__file__).resolve().parents[1]
import json
jobs=json.loads((base/'manifest.json').read_text())['jobs']
def run(i):
    directory=base/'diagnosis'/jobs[i]['label']
    with (directory/'input_event_scan.log').open('w') as log:
        p=subprocess.run([sys.executable,str(base/'diagnosis'/'scan_input_events.py'),str(i)],stdout=log,stderr=subprocess.STDOUT,timeout=240)
    print(jobs[i]['label'],p.returncode,flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(run,range(5)))
