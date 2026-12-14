#!/usr/bin/env python3
"""Compare stored OO ROOT/CSV identities and values; no correction derivation."""
import ROOT,csv,json,hashlib,argparse,subprocess
from pathlib import Path
parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("new_output",type=Path);args=parser.parse_args()
if args.new_output.exists():raise FileExistsError("Choose a new output file")
ROOT.gROOT.SetBatch(True)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def value(x):
 if not x:return None
 if hasattr(x,'GetString'):return str(x.GetString())
 if hasattr(x,'GetNoElements'):return [float(x.GetMatrixArray()[i]) for i in range(x.GetNoElements())]
 return x.GetTitle()
paths={'installed':Path('trackCorrectionTables/OO2025/pair/trackPairEfficiencyCorrection_OO_Nominal.root'),'figure_copy':Path('figures/pairEfficiency/tables/trackPairEfficiencyCorrection_OO_Nominal.root'),'export_script_source':Path('figures/OOMC/tracking_pair_efficiency/Nominal/tables/trackPairEfficiencyCorrection_OO_run3-an751-v6-32dr-lowpt.root')}
report={"schema":"run3-OO-figure-nominal-binding-v1","commit":subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),"ROOT_version":str(ROOT.gROOT.GetVersion())}
example=Path('figures/pairEfficiency/tables/trackPairEfficiency_example_pt6to8_pt3to4.csv');rows=list(csv.DictReader(example.open()))
for tag,p in paths.items():
 f=ROOT.TFile.Open(str(p))
 if not f or f.IsZombie():raise RuntimeError('Cannot read '+str(p))
 data={'path':str(p),'sha256':digest(p),'centrality_edges':value(f.Get('JCard/CentralityBinEdges')),'version':value(f.Get('Run3PairCorrectionVersion')),'provenance':json.loads(value(f.Get('Provenance')))}
 data['provenance'].pop('control',None)
 mismatches=[];checked=0
 for c,col in [(0,'OO_C0_30'),(1,'OO_C30_50'),(2,'OO_C50_90')]:
  h=f.Get(f'trackPairEfficiencyCorrection_C{c}T3A1');m=f.Get(h.GetName()+'_valid')
  for row in rows:
   b=int(row['dr_bin']);valid=int(m.GetBinContent(b)>0);stored=int(row[col+'_supported']);checked+=1
   if valid!=stored or (valid and h.GetBinContent(b)!=float(row[col+'_ratio'])):mismatches.append({'centrality_index':c,'bin':b,'CSV_supported':stored,'ROOT_supported':valid,'CSV':row[col+'_ratio'],'ROOT':h.GetBinContent(b)})
 data['example_slice_comparison']={'checked':checked,'mismatches':len(mismatches),'first_mismatches':mismatches[:3]}
 report[tag]=data;f.Close()
report['example_csv']={'path':str(example),'sha256':digest(example)}
report['selected_ROOT_identity']='PASS' if report['installed']['sha256']==report['figure_copy']['sha256'] else 'MISMATCH'
report['figure_CSV_status']='MATCHES_SELECTED_ROOT' if report['installed']['example_slice_comparison']['mismatches']==0 else 'STALE_DIFFERENT_TABLE'
args.new_output.write_text(json.dumps(report,indent=2)+'\n')
print('Selected ROOT identity:',report['selected_ROOT_identity'])
print('Installed centralities:',report['installed']['centrality_edges'])
print('Figure CSV:',report['figure_CSV_status'])
