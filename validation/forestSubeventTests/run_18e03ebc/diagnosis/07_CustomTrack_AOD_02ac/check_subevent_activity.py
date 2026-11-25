import collections,csv,json,pathlib,ROOT
base=pathlib.Path(__file__).resolve().parent
f=ROOT.TFile.Open(str(base/'forest.root'))
if not f or f.IsZombie():raise RuntimeError('No readable forest')
t=f.Get('HiGenParticleAna/hi');evt=f.Get('hiEvtAnalyzer/HiTree')
if not t or not t.GetBranch('sube'):raise RuntimeError('No generator subevent branch')
counts=collections.Counter();rows=[];empty=0;bad=[]
for i,event in enumerate(t):
    sizes={name:len(getattr(event,name)) for name in ('pt','eta','phi','chg','sube')}
    if len(set(sizes.values()))!=1:bad.append({'entry':i,'sizes':sizes})
    bylabel=collections.Counter(int(x) for x in event.sube);counts.update(bylabel)
    signal_pt=sum(float(pt) for pt,label in zip(event.pt,event.sube) if label==0)
    background_pt=sum(float(pt) for pt,label in zip(event.pt,event.sube) if label>0)
    evt.GetEntry(i)
    rows.append({'entry':i,'run':int(evt.run),'lumi':int(evt.lumi),'event':int(evt.evt),'signal_particles':bylabel[0],'background_particles':sum(v for k,v in bylabel.items() if k>0),'unavailable_labels':sum(v for k,v in bylabel.items() if k<0),'signal_sum_pt_GeV':signal_pt,'background_sum_pt_GeV':background_pt})
summary={'events':len(rows),'particle_counts_by_sube':dict(sorted(counts.items())),'events_with_background':sum(r['background_particles']>0 for r in rows),'events_with_signal_and_background':sum(r['signal_particles']>0 and r['background_particles']>0 for r in rows),'signal_sum_pt_GeV':sum(r['signal_sum_pt_GeV'] for r in rows),'background_sum_pt_GeV':sum(r['background_sum_pt_GeV'] for r in rows),'vector_length_errors':bad,'selection':'status==1, charge!=0, pt>=0.5 GeV, abs(eta)<=2.5','input_conversion':'standard Run3_2025_OXY MiniAOD; generator sources not overridden'}
(base/'subevent_activity.json').write_text(json.dumps(summary,indent=2)+'\n')
with (base/'subevent_activity.csv').open('w') as out:
    writer=csv.DictWriter(out,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
print(json.dumps(summary,indent=2))
assert len(rows)==500 and not bad
