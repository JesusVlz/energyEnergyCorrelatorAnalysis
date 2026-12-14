from pathlib import Path
import json,hashlib,shutil,subprocess,os,ROOT
ROOT.gROOT.SetBatch(True)
base=Path('/eos/home-j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/projected/DATA_decomposition_20261130')
def digest(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 return h.hexdigest()
def hist_digest(file):
 h=hashlib.sha256();count=0
 def visit(directory,prefix=''):
  nonlocal count
  for name in sorted(set(k.GetName() for k in directory.GetListOfKeys())):
   obj=directory.Get(name);path=prefix+name
   if obj.InheritsFrom('TDirectory'):visit(obj,path+'/')
   elif obj.InheritsFrom('TH1'):
    count+=1;h.update(path.encode());h.update(obj.ClassName().encode())
    import struct
    for index in range(obj.GetNcells()):h.update(struct.pack('dd',obj.GetBinContent(index),obj.GetBinError(index)))
 visit(file)
 return dict(histograms=count,sha256_all_contents_and_errors=h.hexdigest())
report=[]
for system,dataset in [('OO','OODATA'),('pp','ppDATA')]:
 rawpath='root://eoscms.cern.ch//eos/cms/store/group/phys_heavyions/jvelazqu/'+dataset+'/'+dataset+'_merged.root'
 raw=ROOT.TFile.Open(rawpath,'READ');card=raw.GetDirectory('JCard')
 for required,expected in [('Run3JetID',1.),('Run3JEC',1.),('MinPairTrackPt',2.)]:
  values=[]
  for key in card.GetListOfKeys():
   if key.GetName()==required:
    obj=key.ReadObj();values.append(tuple(float(obj.GetMatrixArray()[i]) for i in range(obj.GetNrows())))
  if not values or any(v!=(expected,) for v in values):raise RuntimeError('Nonuniform or missing raw selection '+required+str(values))
 for power in [1,2]:
  source=base/f'{system}_n{power}_projected.root';target=base/f'{system}_n{power}_projected_with_provenance.root'
  local=Path('/tmp/eec_projection_metadata_20261130')/target.name
  local.parent.mkdir(parents=True,exist_ok=True)
  original=ROOT.TFile.Open(str(source),'READ');before=hist_digest(original);original_keys=set(k.GetName() for k in original.GetDirectory('JCard').GetListOfKeys());original.Close()
  shutil.copyfile(source,local)
  if digest(source)!=digest(local):raise RuntimeError("Local copy checksum mismatch")
  output=ROOT.TFile.Open(str(local),'UPDATE');outcard=output.GetDirectory('JCard');outcard.cd();copied=[]
  # Preserve every distinct surviving raw metadata cycle, in source cycle order.
  keys=sorted([key for key in card.GetListOfKeys() if key.GetName() not in original_keys],key=lambda k:(k.GetName(),k.GetCycle()))
  for key in keys:key.ReadObj().Write(key.GetName());copied.append([key.GetName(),key.GetCycle()])
  output.cd();ROOT.TNamed('ProjectionMetadataRestoredFrom',rawpath).Write();ROOT.TNamed('ProjectionHistogramSource',str(source)).Write();ROOT.TNamed('ProjectionMetadataRestoration','Append raw JCard entries omitted by EECCard serialization; preserve recognized projected entries including single selected energy weight; histogram contents/errors unchanged').Write();output.Close()
  check=ROOT.TFile.Open(str(local),'READ');after=hist_digest(check);check.Close()
  if before!=after:raise RuntimeError('Histogram change during metadata restoration')
  with local.open('rb') as stream:os.fsync(stream.fileno())
  remote='root://eoshome-j.cern.ch//eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis/projected/DATA_decomposition_20261130/'+target.name
  subprocess.run(['xrdcp','-f','--posc',str(local),remote],check=True,stdout=subprocess.DEVNULL)
  remotecheck=ROOT.TFile.Open(remote,'READ')
  if not remotecheck or remotecheck.IsZombie() or remotecheck.TestBit(ROOT.TFile.kRecovered):raise RuntimeError('Invalid remote output')
  if hist_digest(remotecheck)!=before:raise RuntimeError('Remote histogram mismatch')
  remotecheck.Close()
  row=dict(system=system,power=power,original=str(source),restored=str(target),source_raw=rawpath,copied_metadata_cycles=copied,histogram_validation=after,original_sha256=digest(source),restored_sha256=digest(local))
  report.append(row);print('RESTORED',target.name,'metadata cycles',len(copied),'unchanged histograms',before['histograms'],flush=True)
 raw.Close()
(base/'projection_metadata_restoration.json').write_text(json.dumps({'status':'PASS','scope':'new metadata-complete copies; original projections and raw merged files unchanged','outputs':report},indent=2)+'\n')
