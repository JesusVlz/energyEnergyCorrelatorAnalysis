"""Compare a real AODSIM input with the EEC forest, event by event."""
import argparse
import collections
import json
import pathlib
import struct
import ROOT
from DataFormats.FWLite import Events, Handle

parser = argparse.ArgumentParser()
parser.add_argument('--input', required=True)
parser.add_argument('--forest', required=True)
parser.add_argument('--events', type=int, required=True)
parser.add_argument('--process', default='SIM')
parser.add_argument('--report', required=True)
args = parser.parse_args()
ROOT.gROOT.SetBatch(True)
f = ROOT.TFile.Open(args.forest)
assert f and not f.IsZombie(), 'Unreadable forest'
names = ('HiGenParticleAna/hi', 'hiEvtAnalyzer/HiTree', 'PbPbTracks/trackTree',
         'akCs4PFJetAnalyzer/t', 'akCs8PFJetAnalyzer/t', 'skimanalysis/HltTree',
         'ggHiNtuplizer/EventTree')
trees = {name: f.Get(name) for name in names}
entries = {name: int(tree.GetEntries()) if tree else None for name, tree in trees.items()}
assert all(n == args.events for n in entries.values()), entries
particles = trees['HiGenParticleAna/hi']
reco_event = trees['hiEvtAnalyzer/HiTree']
tracks = trees['PbPbTracks/trackTree']
gen_handle = Handle('std::vector<reco::GenParticle>')
null_mother = ROOT.reco.GenParticleRef()
counts = collections.Counter()
input_counts = collections.Counter()
packed_input_counts = collections.Counter()
boundary_migrations = []
def float32(value):
    return struct.unpack("f", struct.pack("f", value))[0]
rows = []
errors = []
track_count = 0
jet_counts = collections.Counter()
for i, event in enumerate(Events([args.input])):
    if i == args.events:
        break
    event.getByLabel(('genParticles', '', args.process), gen_handle)
    assert gen_handle.isValid(), 'Missing explicit AOD truth source'
    selected = [p for p in gen_handle.product()
                if p.status() == 1 and p.charge() != 0 and p.pt() >= 0.5 and abs(p.eta()) <= 2.5]
    raw_expected = collections.Counter(0 if p.collisionId() == 0 else 1 for p in selected)
    input_counts.update(raw_expected)
    expected = collections.Counter()
    expected_particles = collections.Counter()
    for particle in gen_handle.product():
        if particle.status() != 1 or particle.charge() == 0 or not (abs(particle.y()) < 6.0):
            continue
        # Apply the standard packer rapidity range and real CMSSW precision before forest cuts.
        # Mother-reference changes in pruning do not alter these kinematics.
        packed = ROOT.pat.PackedGenParticle(particle, null_mother)
        label = 0 if particle.collisionId() == 0 else 1
        before = particle.pt() >= 0.5 and abs(particle.eta()) <= 2.5
        after = packed.pt() >= 0.5 and abs(packed.eta()) <= 2.5
        if before != after:
            boundary_migrations.append({'entry': i, 'sube': label,
                'raw_pt': float(particle.pt()), 'packed_pt': float(packed.pt()),
                'raw_eta': float(particle.eta()), 'packed_eta': float(packed.eta()),
                'selected_before_packing': before, 'selected_after_packing': after})
        if after:
            expected[label] += 1
            expected_particles[(float32(packed.pt()), float32(packed.eta()),
                                float32(packed.phi()), int(packed.charge()), label)] += 1
    packed_input_counts.update(expected)
    particles.GetEntry(i)
    reco_event.GetEntry(i)
    tracks.GetEntry(i)
    actual = collections.Counter(int(x) for x in particles.sube)
    counts.update(actual)
    actual_particles = collections.Counter((float(pt), float(eta), float(phi), int(chg), int(sube))
        for pt, eta, phi, chg, sube in zip(particles.pt, particles.eta, particles.phi, particles.chg, particles.sube))
    event_id = (int(event.eventAuxiliary().run()), int(event.eventAuxiliary().luminosityBlock()),
                int(event.eventAuxiliary().event()))
    output_id = (int(reco_event.run), int(reco_event.lumi), int(reco_event.evt))
    sizes = {name: len(getattr(particles, name)) for name in ('pt', 'eta', 'phi', 'chg', 'sube')}
    if event_id != output_id or len(set(sizes.values())) != 1 or expected != actual or expected_particles != actual_particles:
        errors.append({'entry': i, 'input_event': event_id, 'output_event': output_id,
                       'input_counts': dict(expected), 'forest_counts': dict(actual), 'vector_sizes': sizes,
                       'unmatched_expected_particles': sum((expected_particles-actual_particles).values()),
                       'unmatched_forest_particles': sum((actual_particles-expected_particles).values())})
    track_count += int(tracks.nTrk)
    for radius in ('4', '8'):
        jets = trees['akCs' + radius + 'PFJetAnalyzer/t']
        jets.GetEntry(i)
        jet_counts[radius] += int(jets.nref)
    rows.append({'entry': i, 'event_id': event_id, 'input_counts': dict(expected), 'raw_input_counts': dict(raw_expected),
                 'forest_counts': dict(actual),
                 'signal_sum_pt_GeV': sum(float(pt) for pt, label in zip(particles.pt, particles.sube) if label == 0),
                 'background_sum_pt_GeV': sum(float(pt) for pt, label in zip(particles.pt, particles.sube) if label == 1)})
result = {'input': args.input, 'forest': args.forest, 'gen_process': args.process,
          'events_checked': len(rows), 'tree_entries': entries,
          'input_selected_particle_counts': dict(input_counts),
          'packed_input_selected_particle_counts': dict(packed_input_counts),
          'selection_boundary_migrations': boundary_migrations,
          'packer_preselection': 'status == 1 and abs(y) < 6 (also rejects NaN rapidity)',
          'particle_comparison': 'Exact float32 pt/eta/phi, charge, and binary collisionId after CMSSW PackedGenParticle construction',
          'forest_particle_counts': dict(counts),
          'events_with_background': sum(r['forest_counts'].get(1, 0) > 0 for r in rows),
          'stored_tracks': track_count, 'stored_jets_by_radius': dict(jet_counts),
          'event_or_truth_mismatches': errors, 'events': rows}
pathlib.Path(args.report).write_text(json.dumps(result, indent=2) + '\n')
print(json.dumps({k: v for k, v in result.items() if k != 'events'}, indent=2))
assert len(rows) == args.events and not errors, 'Forest/input comparison failed (see report)'
f.Close()
