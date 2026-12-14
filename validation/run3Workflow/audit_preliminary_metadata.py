#!/usr/bin/env python3
"""Read provenance/support metadata only; all EEC calculations stay in ROOT/C++."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import ROOT

REPO=Path(__file__).resolve().parents[2]
def digest(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as stream:
  for b in iter(lambda:stream.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def value(obj):
 if not obj:return None
 if hasattr(obj,'GetNoElements'):return [float(obj.GetMatrixArray()[i]) for i in range(obj.GetNoElements())]
 if hasattr(obj,'GetString'):return str(obj.GetString())
 return obj.GetTitle()
def audit(out,pairs_only=False):
 result={'commit':subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO,text=True).strip(),'responses':[],'pair_tables':[]}
 for system,card in [('OO','OO_MC_split_truthGuard5'),('pp','ppRef_MC_inclusive_truthGuard5')]:
  for fold in (() if pairs_only else ('all','A','B')):
   p=REPO/f'projected/{system}MC/exported_preliminary/{fold}/n1_processed.root';f=ROOT.TFile.Open(str(p))
   if not f or f.IsZombie():raise RuntimeError(str(p))
   keys=['DataType','McCorrelationType','JetType','JetAxis','JetRadius','Run3JEC','Run3JetID','Run3JetIDTableString','ApplyJetVeto','JetVetoMapFileString','JetVetoPtConventionString','MinMaxTrackPtFraction','MaxMaxTrackPtFraction','JetPtWeight','JetUncertainty','MinJetPtCut','MinJetPtUnfoldingReco','MinJetPtUnfoldingTruth','CentralityBinEdges','JetPtBinEdgesEEC','TrackPtBinEdgesEEC','WeightExponent','Run3TrackSelectionString']
   row={'path':str(p.relative_to(REPO)),'sha256':digest(p),'saved_JCard':{k:value(f.Get('JCard/'+k)) for k in keys},'merge_provenance':value(f.Get('MergeProvenance')),'export_provenance':value(f.Get('ExportProvenance'))}
   # Source receipts bind the artifacts to actual producer inputs/payloads.
   receipts=[]
   for part in (('A','B') if fold=='all' else (fold,)):
    rp=REPO/f'projected/{system}MC/partial/{card}/merged/{card}__{part}.merge.json';d=json.loads(rp.read_text())
    artifact=Path(d['artifact']['path']);artifact=artifact if artifact.is_absolute() else REPO/artifact
    if digest(artifact)!=d['artifact']['sha256']:raise RuntimeError('Changed merged response source: '+str(artifact))
    first=d['sources'][0]
    receipts.append({'receipt':str(rp.relative_to(REPO)),'receipt_sha256':digest(rp),'artifact_sha256_verified':True,'status':d['status'],'source_events':d['source_events'],'first_producer_source':first,'producer_source_count':len(d['sources'])})
   row['receipts']=receipts;result['responses'].append(row);f.Close()
  p=REPO/f'trackCorrectionTables/{"OO2025" if system=="OO" else "pp2024"}/pair/trackPairEfficiencyCorrection_{system}_Nominal.root';f=ROOT.TFile.Open(str(p))
  row={'path':str(p.relative_to(REPO)),'sha256':digest(p),'metadata':{k:value(f.Get(k)) for k in ['Run3PairCorrectionVersion','Run3TrackSelectionVersion','Run3TrackSelection','Run3PairCollisionSystem','Run3SingleTrackPayloadSHA256','SupportSummary','UncertaintyStatus']},'axes':{k:value(f.Get('JCard/'+k)) for k in ['CentralityBinEdges','TrackPairPtBinEdges','JetPtBinEdgesEEC']}}
  provenance=json.loads(value(f.Get('Provenance')));row['provenance']={k:v for k,v in provenance.items() if k!='control'};row['normalization_control']={k:v for k,v in provenance.get('control',{}).items() if k!='support'}
  tally={'map_histograms':0,'finite_positive_bins':0,'unsupported_bins':0,'ratio_above_unity_bins':0,'nonzero_error_bins':0,'mask_supported_bins':0,'finite_masked_bins':0,'inconsistent_supported_bins':0,'missing_support_masks':0}
  for key in f.GetListOfKeys():
   name=key.GetName()
   if not name.startswith('trackPairEfficiencyCorrection') or any(name.endswith(x) for x in ('_valid','_genPairs','_recoPairs','_controlSingleOverGen')):continue
   h=key.ReadObj()
   if not h.InheritsFrom('TH1'):continue
   tally['map_histograms']+=1;mask=f.Get(name+'_valid');tally['missing_support_masks']+=not bool(mask)
   for i in range(1,h.GetNbinsX()+1):
    import math
    x=h.GetBinContent(i);finite_positive=math.isfinite(x) and x>0;valid=mask.GetBinContent(i)==1 if mask else finite_positive
    supported=finite_positive and valid
    tally['finite_positive_bins']+=finite_positive;tally['unsupported_bins']+=not supported
    tally['mask_supported_bins']+=supported;tally['finite_masked_bins']+=finite_positive and not valid
    tally['inconsistent_supported_bins']+=valid and not finite_positive
    tally['ratio_above_unity_bins']+=supported and x>1;tally['nonzero_error_bins']+=h.GetBinError(i)!=0
  row['support_semantics']='finite positive AND stored _valid mask; NaN-only support allowed only for first v1 schema'
  row['support_audit']=tally;result['pair_tables'].append(row);f.Close()
 out.write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('output',type=Path);p.add_argument('--pairs-only',action='store_true');a=p.parse_args();audit(a.output,a.pairs_only)
