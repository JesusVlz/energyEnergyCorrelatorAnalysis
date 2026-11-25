import json,pathlib,ROOT,sys
base=pathlib.Path(__file__).resolve().parent
lfn=json.loads((base/'input.json').read_text())['input']
url=(sys.argv[1] if len(sys.argv)>1 else 'root://eoscms.cern.ch//eos/cms')+lfn
f=ROOT.TFile.Open(url)
if not f or f.IsZombie(): raise RuntimeError('Cannot open AOD input at CERN EOS')
t=f.Get('Events');branches=[b.GetName() for b in t.GetListOfBranches()]
result={'input':lfn,'access_url':url,'events':int(t.GetEntries()),'relevant_branches':[b for b in branches if any(key in b for key in ('genParticles','GenParticles','HepMC','heavyIon','Pileup','hiCentrality','slimmed','packedPFCandidates'))],'all_branches':branches}
(base/'products.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='all_branches'},indent=2))
