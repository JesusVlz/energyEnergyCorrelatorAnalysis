import collections, hashlib, json, pathlib, xml.etree.ElementTree as ET
import ROOT
ROOT.gROOT.SetBatch(True)
base=pathlib.Path(__file__).resolve().parent
manifest=json.loads((base/'manifest.json').read_text())
results=[]
for job in manifest['jobs']:
    directory=pathlib.Path(job['directory'])
    if not (directory/'status.json').exists():
        continue
    row=json.loads((directory/'status.json').read_text())
    if row['status']=='RUNNING':
        continue
    report=directory/'FrameworkJobReport.xml'
    if report.exists():
        xml=ET.parse(report).getroot()
        row['framework_errors']=[{'type':e.attrib.get('Type'),'code':e.attrib.get('ExitStatus')} for e in xml.findall('FrameworkError')]
        row['events_read']=sum(int(e.text) for e in xml.findall('InputFile/EventsRead'))
    root=pathlib.Path(job['output'])
    row['root_bytes']=root.stat().st_size if root.exists() else 0
    if root.exists() and row['status']=='COMPLETE':
        f=ROOT.TFile.Open(str(root))
        row['readable_root']=bool(f and not f.IsZombie())
        if row['readable_root']:
            t=f.Get('HiGenParticleAna/hi')
            row['has_gen_tree']=bool(t)
            if t:
                row['branches']=[b.GetName() for b in t.GetListOfBranches()]
                row['gen_tree_entries']=int(t.GetEntries())
                row['has_sube']='sube' in row['branches']
                if row['has_sube']:
                    total=collections.Counter();events=collections.Counter();invalid_lengths=[];mixed=0;empty=0
                    for i,event in enumerate(t):
                        counts=collections.Counter(int(x) for x in event.sube)
                        total.update(counts)
                        events.update(counts.keys())
                        mixed+=int(0 in counts and any(x>0 for x in counts))
                        empty+=int(not counts)
                        lengths={name:len(getattr(event,name)) for name in ('pt','eta','phi','chg','sube')}
                        if len(set(lengths.values()))!=1:
                            invalid_lengths.append({'entry':i,'lengths':lengths})
                    row.update(sube_particle_counts=dict(sorted(total.items())),events_containing_sube=dict(sorted(events.items())),events_with_signal_and_background=mixed,events_without_stored_particles=empty,vector_length_errors=invalid_lengths,stored_particles=sum(total.values()))
                    if not total:
                        conclusion='INCONCLUSIVE_NO_STORED_PARTICLES'
                    elif set(total)=={-999}:
                        conclusion='UNAVAILABLE_SIGNAL_PRODUCT_ALL_MINUS999'
                    elif any(x<0 for x in total):
                        conclusion='PARTLY_UNAVAILABLE_LABELS'
                    elif mixed:
                        conclusion='SIGNAL_AND_NON_SIGNAL_LABELS_OBSERVED'
                    elif set(total)=={0}:
                        conclusion='SIGNAL_ONLY_IN_TESTED_PARTICLES'
                    elif set(total)=={1}:
                        conclusion='NON_SIGNAL_ONLY_REQUIRES_SIGNAL_PRODUCT_CHECK'
                    else:
                        conclusion='REQUIRES_INSPECTION'
                    row['conclusion']=conclusion
            row['tree_entries']={name:int(f.Get(name).GetEntries()) if f.Get(name) else None for name in ('hiEvtAnalyzer/HiTree','PbPbTracks/trackTree','akCs4PFJetAnalyzer/t','akCs8PFJetAnalyzer/t','skimanalysis/HltTree')}
            f.Close()
    results.append(row)
source=pathlib.Path(manifest['source_config'])
summary={'source_config':str(source),'source_sha256':manifest['source_sha256'],'source_unchanged':hashlib.sha256(source.read_bytes()).hexdigest()==manifest['source_sha256'],'requested_events_per_input':manifest['events_per_input'],'selection':{'stable_only':True,'charged_only':True,'pt_min_GeV':0.5,'abs_eta_max':2.5},'sube_semantics':{'-999':'packedGenParticlesSignal view unavailable','0':'member of packedGenParticlesSignal','1':'not a member of valid packedGenParticlesSignal'},'results':results}
(base/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
for r in results:
    print(r['label'],r['status'],'events',r.get('events_read'),'sube',r.get('sube_particle_counts'),r.get('conclusion',''))
print('original_config_unchanged',summary['source_unchanged'])
