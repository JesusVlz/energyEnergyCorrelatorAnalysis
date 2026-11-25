import collections,json,pathlib,ROOT
from DataFormats.FWLite import Events,Handle
base=pathlib.Path(__file__).resolve().parent
filename='/tmp/jvelazqu/eec_aod_02ac/input_aod.root'
f=ROOT.TFile.Open(filename)
branches=[b.GetName() for b in f.Get('Events').GetListOfBranches()]
processes=sorted({b.split('__',1)[1].rstrip('.') for b in branches if b.startswith('recoGenParticles_genParticles__')})
(base/'aod_products.json').write_text(json.dumps({'all_branches':branches,'genParticles_processes':processes},indent=2)+'\n');f.Close()
if not processes:raise RuntimeError('No reco::GenParticle collection in AOD')
handles={proc:Handle('std::vector<reco::GenParticle>') for proc in processes}
counts={proc:collections.Counter() for proc in processes};selected={proc:collections.Counter() for proc in processes};rows=[]
for i,event in enumerate(Events([filename])):
    if i>=500:break
    inventories={};row={'entry':i,'event':int(event.eventAuxiliary().event())}
    for proc,h in handles.items():
        event.getByLabel(('genParticles','',proc),h)
        if not h.isValid():raise RuntimeError('Missing genParticles::'+proc)
        allparticles=h.product();ids=collections.Counter(int(p.collisionId()) for p in allparticles);counts[proc].update(ids)
        selectedids=collections.Counter(int(p.collisionId()) for p in allparticles if p.status()==1 and p.charge()!=0 and p.pt()>=0.5 and abs(p.eta())<=2.5);selected[proc].update(selectedids)
        row[proc]={'particles':len(allparticles),'collisionId_counts':dict(ids),'selected_collisionId_counts':dict(selectedids)}
        inventories[proc]={}
        for p in allparticles:
            key=(int(p.pdgId()),int(p.status()),round(float(p.px()),8),round(float(p.py()),8),round(float(p.pz()),8),round(float(p.energy()),8))
            inventories[proc].setdefault(int(p.collisionId()),collections.Counter())[key]+=1
    if 'SIM' in inventories and 'HLT' in inventories:
        hlt=sum(inventories['HLT'].values(),collections.Counter());sim_signal=inventories['SIM'].get(0,collections.Counter())
        row['hlt_exactly_matches_sim_signal_inventory']=hlt==sim_signal
        row['hlt_particles_unmatched_to_sim_signal']=sum((hlt-sim_signal).values())
        row['sim_signal_particles_unmatched_to_hlt']=sum((sim_signal-hlt).values())
    rows.append(row)
result={'events':len(rows),'processes':processes,'collisionId_counts':{k:dict(v) for k,v in counts.items()},'selected_collisionId_counts':{k:dict(v) for k,v in selected.items()},'events_hlt_exactly_matches_sim_signal':sum(r.get('hlt_exactly_matches_sim_signal_inventory',False) for r in rows),'events_detail':rows}
(base/'aod_truth_scan.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='events_detail'},indent=2))
