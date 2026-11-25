import collections,json,pathlib,sys
import ROOT
from DataFormats.FWLite import Events,Handle
base=pathlib.Path(__file__).resolve().parents[1]
job=json.loads((base/'manifest.json').read_text())['jobs'][int(sys.argv[1])]
events=Events(['root://eoscms.cern.ch//eos/cms'+job['input']])
packed_h=Handle('std::vector<pat::PackedGenParticle>')
signal_h=Handle('pat::PackedGenParticleRefVector')
pruned_h=Handle('std::vector<reco::GenParticle>')
total=collections.Counter();collisions=collections.Counter();rows=[]
for index,event in enumerate(events):
    if index>=500:break
    for name,h in [('packedGenParticles',packed_h),('packedGenParticlesSignal',signal_h),('prunedGenParticles',pruned_h)]:
        event.getByLabel(name,h)
        if not h.isValid():raise RuntimeError('Missing '+name)
    packed=packed_h.product();refs=signal_h.product();pruned=pruned_h.product()
    keys=set();mismatch=0
    for ref in refs:
        key=int(ref.key());keys.add(key)
        if key>=len(packed) or ROOT.addressof(ref.get())!=ROOT.addressof(packed[key]):mismatch+=1
    ids=collections.Counter(int(p.collisionId()) for p in pruned)
    collisions.update(ids)
    selected=collections.Counter()
    for k,p in enumerate(packed):
        if p.status()==1 and p.charge()!=0 and p.pt()>=0.5 and abs(p.eta())<=2.5:
            selected['selected_signal' if k in keys else 'selected_background']+=1
    counts={'packed_particles':len(packed),'signal_refs':len(refs),'unique_signal_refs':len(keys),'non_signal_packed_particles':len(packed)-len(keys),'duplicate_signal_refs':len(refs)-len(keys),'signal_ref_target_mismatches':mismatch,'pruned_particles':len(pruned),'nonzero_pruned_collisionId':sum(v for k,v in ids.items() if k!=0),**selected}
    total.update(counts)
    aux=event.eventAuxiliary()
    rows.append({'entry':index,'run':int(aux.run()),'lumi':int(aux.luminosityBlock()),'event':int(aux.event()),**counts})
result={'label':job['label'],'input':job['input'],'events_scanned':len(rows),'totals':dict(total),'pruned_collisionId_counts':dict(sorted(collisions.items())),'events_with_non_signal_packed_particles':sum(r['non_signal_packed_particles']>0 for r in rows),'events':rows}
directory=base/'diagnosis'/job['label']
(directory/'input_event_scan.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ('events','pruned_collisionId_counts')}),flush=True)
