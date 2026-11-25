import datetime,json,pathlib,gfal2
base=pathlib.Path(__file__).resolve().parent
site=json.loads((base/'das_sites.json').read_text())[0]['site'][0]
pfn=next(iter(site['pfns']))
ctx=gfal2.creat_context()
ctx.set_opt_integer('HTTP PLUGIN','OPERATION_TIMEOUT',30)
result={'input':json.loads((base/'input.json').read_text())['input'],'pfn':pfn,'requested_pin_seconds':3600,'timestamp_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
try:
    response=ctx.bring_online(pfn,3600,3600,True)
    result.update(status='REQUEST_RETURNED',response=list(response))
except Exception as exc:
    result.update(status='REQUEST_FAILED',error=str(exc))
(base/'recall_request.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
