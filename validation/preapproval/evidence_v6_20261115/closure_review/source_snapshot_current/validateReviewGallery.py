#!/usr/bin/env python3
"""Check local gallery links and its explicit QA/response coverage grid."""
import csv,hashlib,json
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote,urlsplit
from review_gallery import SCOPES,STORED_EDGES,REPORTING_BINS
E=Path(__file__).resolve().parent/'evidence_v6_20261115'
class Links(HTMLParser):
 def __init__(self):super().__init__();self.links=set()
 def handle_starttag(self,tag,attrs):
  for key,value in attrs:
   if key in ('href','src') and value:self.links.add(value)
def main():
 parser=Links();page=E/'review_index.html';parser.feed(page.read_text());missing=[];checked=0
 for value in parser.links:
  url=urlsplit(value)
  if url.scheme or not url.path:continue
  p=Path(unquote(url.path));p=p if p.is_absolute() else E/p
  checked+=1
  if not p.is_file():missing.append(str(p))
 rows=list(csv.DictReader((E/'review_gallery_coverage.csv').open()));keys=[(r['stage'],r['scope'],r['jet_level'],r['power'],int(r['jet_low']),int(r['jet_high']),r['observable']) for r in rows]
 assert len(keys)==len(set(keys)), 'Duplicate gallery coverage'
 expected=set()
 for scope in SCOPES:
  for lo,hi in zip(STORED_EDGES[:-1],STORED_EDGES[1:]):
   for level in ('Reco','Gen'):
    for label in ('pT','η','φ'):expected.add(('Jet QA',scope,level,'independent',lo,hi,level+' jet '+label))
   for power in ('1','2'):
    for label in ('Fixed reconstructed jet pT','Fixed generator jet pT'):expected.add(('Jet response slice',scope,'',power,lo,hi,label))
  for lo,hi in REPORTING_BINS:
   for power in ('1','2'):expected.add(('Pair diagnostics',scope,'',power,lo,hi,'EEC n='+power))
 assert set(keys)==expected, 'Missing or unexpected coverage combination'
 result=dict(status='PASS' if not missing else 'FAIL',coverage_cells=len(rows),counts_by_stage=dict(Counter(r['stage'] for r in rows)),counts_by_status=dict(Counter(r['status'] for r in rows)),unique_links_checked=checked,all_requested_combinations_present_once=True,missing_artifacts=len(missing),missing=missing,html_sha256=hashlib.sha256(page.read_bytes()).hexdigest(),physics_processing=False)
 (E/'review_gallery_validation.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result));assert not missing
if __name__=='__main__':main()
