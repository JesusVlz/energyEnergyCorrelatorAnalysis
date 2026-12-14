#!/usr/bin/env python3
"""Run isolated reciprocal-fold or DATA iteration controls; never freeze iterations.
Use the LCG107 offline_runtime.sh wrapper. Inputs and outputs are inside EECFW.
"""
from pathlib import Path
import argparse
import hashlib
import json
import subprocess


def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage",choices=["closure","data"],required=True)
    parser.add_argument("--maximum-iterations",type=int,default=20)
    parser.add_argument("--threshold",type=float,default=2.)
    parser.add_argument("--power",choices=["all","1","2"],default="all")
    parser.add_argument("--system",choices=["all","OO","pp"],default="all")
    args=parser.parse_args()
    if not 1 <= args.maximum_iterations <= 40:
        raise ValueError("Bounded diagnostic scan requires 1..40 maximum iterations")
    repo=Path(__file__).resolve().parents[1]
    artifacts=repo/"projected/DATA_decomposition_20261130"
    audit=json.loads((artifacts/"response_readiness.json").read_text())
    macro=repo/"plotting/unfoldRun3DataRectangular.C"
    if not macro.is_file():raise FileNotFoundError(macro)
    destination=artifacts/"unfolding_control"/args.stage
    destination.mkdir(parents=True,exist_ok=True)
    logs=destination/"logs";logs.mkdir(exist_ok=True)
    jobs=[]
    for system,low,high in [("OO",0,30),("OO",30,50),("OO",50,90),("pp",-1,100)]:
        if args.system not in ("all",system):continue
        for power in (1,2):
            if args.power not in ("all",str(power)):continue
            if system=="OO":
                folds={r["fold"]:Path(r["path"]) for r in audit["OO_full_MC_sources"] if r["power"]==power}
                full=artifacts/f"OO_full_response_n{power}.root"
            else:
                full=Path(audit["pp_responses"][f"n{power}"]["path"])
                folds={fold:full.parent.parent/fold/f"n{power}_processed.root" for fold in ("A","B")}
            configurations=[(folds["B"],folds["A"],"trainA_validateB"),(folds["A"],folds["B"],"trainB_validateA")] if args.stage=="closure" else [(artifacts/f"{system}_n{power}_projected_with_provenance.root",full,"DATA_full_response")]
            for measured,response,tag in configurations:
                for path in (measured,response):
                    if not path.is_file():raise FileNotFoundError(path)
                name=f"{system}_C{low:g}-{high:g}_n{power}_T{args.threshold:g}_{tag}_N1-{args.maximum_iterations}"
                output=destination/(name+".root")
                spec=[args.stage,str(measured),str(response),str(output),low,high,power,args.threshold,args.maximum_iterations,1]
                jobs.append(dict(name=name,arguments=spec,output=str(output),log=str(logs/(name+".log"))))
    manifest=dict(status="RUNNING",scope="Iteration-dependent controls; no frozen DATA choice or final measurement",stage=args.stage,maximum_iterations=args.maximum_iterations,threshold=args.threshold,power_selection=args.power,macro=str(macro),macro_sha256=sha(macro),jobs=jobs)
    report_path=destination/f"run_{args.system}_T{args.threshold:g}_N1-{args.maximum_iterations}.json"
    report_path.write_text(json.dumps(manifest,indent=2)+"\n")
    failures=[]
    for index,job in enumerate(jobs,1):
        output=Path(job["output"]);log=Path(job["log"]);receipt=log.with_suffix(".receipt.json")
        expected=dict(arguments=job["arguments"],macro_sha256=manifest["macro_sha256"])
        if receipt.is_file() and output.is_file():
            saved=json.loads(receipt.read_text())
            if all(saved.get(k)==v for k,v in expected.items()) and saved.get("output_sha256")==sha(output):
                print(f"REUSE {job['name']}",flush=True);job["status"]="COMPLETE";continue
        if output.exists():raise RuntimeError("Unreceipted existing output; preserve and use a new run directory: "+str(output))
        print(f"[{index}/{len(jobs)}] {job['name']}",flush=True)
        driver_log=log.with_suffix(".driver.log")
        command=["bash",str(repo/"validation/run3Workflow/runRootMacro.sh"),str(macro),"unfoldRun3DataRectangular",json.dumps(job["arguments"]),str(output),str(log),str(repo)]
        with driver_log.open("w") as stream:
            result=subprocess.run(command,cwd=repo,stdout=stream,stderr=subprocess.STDOUT)
        job["status"]="COMPLETE" if result.returncode==0 else "FAILED"
        job["returncode"]=result.returncode
        if result.returncode:
            failures.append(job["name"])
            print(driver_log.read_text()[-3000:],flush=True)
        else:
            expected["output_sha256"]=sha(output)
            receipt.write_text(json.dumps(expected,indent=2)+"\n")
            print(f"SAVED {output.name} ({output.stat().st_size} bytes)",flush=True)
        report_path.write_text(json.dumps(manifest,indent=2)+"\n")
    manifest["status"]="FAILED" if failures else "COMPLETE_DIAGNOSTIC_SCAN"
    manifest["failures"]=failures
    report_path.write_text(json.dumps(manifest,indent=2)+"\n")
    print("REPORT",report_path,flush=True)
    if failures:raise SystemExit(1)

if __name__=="__main__":main()
