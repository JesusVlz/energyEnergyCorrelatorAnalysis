import json,pathlib
import ROOT
ROOT.gROOT.SetBatch(True)
base=pathlib.Path(__file__).resolve().parent
manifest=json.loads((base/'manifest.json').read_text())
rows=[]
for job in manifest['jobs']:
    url='root://eoscms.cern.ch//eos/cms'+job['input']
    f=ROOT.TFile.Open(url)
    row={'label':job['label'],'input':job['input'],'readable':bool(f and not f.IsZombie())}
    if row['readable']:
        events=f.Get('Events')
        branches=[b.GetName() for b in events.GetListOfBranches()]
        row.update(total_input_events=int(events.GetEntries()),packed_gen_branches=[b for b in branches if 'packedGenParticles' in b],pruned_gen_branches=[b for b in branches if 'prunedGenParticles' in b],has_packedGenParticlesSignal_branch=any('_packedGenParticlesSignal_' in b for b in branches))
        f.Close()
    rows.append(row)
    (base/'input_products.json').write_text(json.dumps(rows,indent=2)+'\n')
    print(json.dumps(row),flush=True)
