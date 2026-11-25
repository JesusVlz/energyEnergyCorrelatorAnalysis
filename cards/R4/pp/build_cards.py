#!/usr/bin/env python3
"""Build/check the requested pp MC R4 10-160 GeV cards; never run or submit jobs."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO/'cards'))
from build_r4_catalog import base, parse, validate, TOKEN, VERTEX

PROFILE = 'pp-mc-lowpt'
EDGES = '5 10 20 30 40 80 120 160 200 300 500 5020'
REPORT = [[10,20],[20,30],[30,40],[40,80],[80,120],[120,160]]
SIGNAL = Path('/eos/user/j/jvelazqu/Foresting/ppMC/ppMC_QCD_pThat15to1200_PPrefProd_prod_v1.txt')
NAMESPACE = 'ppRef2024_QCD_pThat15to1200_PPrefProd_prod_v1'

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def make():
    files, records, sources = {}, [], {}
    root_source = 'cardEECpp5v36TeVMCR04.input'
    shared = base('pp', True, 'inclusive')
    shared.update({k:str(v) for k,v in dict(MinJetPtCut=10, MaxJetPtCut=5020,
        MinJetPtUnfoldingReco=10, MinJetPtUnfoldingTruth=5,
        JetPtBinEdgesEEC=EDGES, FirstUnfoldedJetPtBin=1, LastUnfoldedJetPtBin=6,
        DoublePrecisionCovariance=1).items()})

    def add(folder, name, role, changes=None, selection='Nominal', source=root_source,
            producer='native', notes='', requirements=()):
        c = dict(shared, Run3TrackSelection=selection, VertexMaxDistance=str(VERTEX[selection]))
        c.update({k:str(v) for k,v in (changes or {}).items()})
        validate(c, PROFILE)
        tokens = sorted(set(TOKEN.findall('\n'.join(c.values()))))
        suffix = '.input.in' if tokens else '.input'
        name = f'{folder}/{name}{suffix}'
        text = '# pp MC R4: '+role+'\n'
        text += '# Report 10-20,20-30,30-40,40-80,80-120,120-160 GeV; n=1,2.\n'
        text += '# Full-event configuration. Run from the repository root. No mixed cones.\n'
        if notes: text += '# '+notes.replace('\n','\n# ')+'\n'
        if tokens: text += '# TEMPLATE ONLY: resolve '+', '.join(tokens)+' before execution.\n'
        text += ''.join(k+' '+v+'\n' for k,v in c.items())
        if name in files: raise ValueError('Duplicate '+name)
        files[name] = text
        source_settings = parse((REPO/source).read_text())
        sources[source] = digest(REPO/source)
        records.append(dict(path=name, role=role, producer=producer,
            status='TEMPLATE_REQUIRES_PAYLOAD' if tokens else ('PRELIMINARY_TABLE_CLOSURE_ONLY' if 'preliminary' in name else 'CONFIGURED_NOT_PHYSICS_VALIDATED'),
            source=source, source_sha256=sources[source], sha256=hashlib.sha256(text.encode()).hexdigest(),
            overrides={k:v for k,v in c.items() if source_settings.get(k)!=v},
            removed_source_keys=sorted(set(source_settings)-set(c)), required_tokens=tokens,
            requirements=list(requirements), settings=c))

    add('jet-qa','ppRef_MC_inclusive_jetQA','Inclusive jet selection/calibration QA',
        dict(FilledHistograms=3,SkipCovarianceMatrix=1))
    add('jet-qa','ppRef_MC_inclusive_jetResponse_matchedJets','Matched reconstructed/generated jet-pT response',
        dict(FilledHistograms=67,MatchJets=1,SkipCovarianceMatrix=1),
        notes='jetPtClosure requires MatchJets=1. Native matching includes factor-two reco/gen pT compatibility; this is a matched sample.')

    for selection in VERTEX:
        add('measurement',f'ppRef_MC_inclusive_{selection}_RecoReco','Single-track-corrected inclusive EEC',selection=selection)
    for mode,value in [('RecoGen',1),('GenReco',2),('GenGen',3)]:
        add('mc-closure','ppRef_MC_inclusive_'+mode,mode+' EEC diagnostic',dict(McCorrelationType=value),
            notes='RecoGen keeps reconstructed jets; GenGen changes the selected jet population. Compare like populations for tracking closure.')
    for mode,value in [('RecoReco',0),('RecoGen',1)]:
        add('mc-closure','ppRef_MC_inclusive_'+mode+'_matchedJets','Matched-jet '+mode+' EEC diagnostic',dict(McCorrelationType=value,MatchJets=1))

    for selection in VERTEX:
        for mode,value in [('RecoReco',0),('RecoGen',1)]:
            pair_source=f'cards/R4/pairs/pp_{selection}_{mode}.input'
            add('pairs',f'pp_{selection}_{mode}','Residual pair-table derivation input',
                dict(McCorrelationType=value,FilledHistograms=23,SkipCovarianceMatrix=1),selection,pair_source,'pair_export',
                notes='Use export_forest.py --profile preapproval-v6 --max-events 0. One export runs RR and RG together; derive n=0 momentum pair counts.',
                requirements=['common reconstructed-jet RR/RG parity','physical-event training/holdout separation','global count merging before normalization'])
            add('tracking-closure',f'ppRef_MC_{selection}_{mode}_singleOnly','Single-track and EEC tracking closure in 10-160 GeV jets',
                dict(McCorrelationType=value,MaxJetPtCut=160),selection,pair_source,
                notes='Contains corrected/raw inclusive track QA and EEC. Compare same-selection RR/RG on identical events; pair correction OFF.')
        add('particle-response',f'ppRef_MC_{selection}_trackPairResolution','Matched track-pair angular/momentum response',
            dict(FilledHistograms=279),selection,
            source='cards/R4/particle-response/ppRef_MC_inclusive_trackPairResolution.input',
            notes='Broad track retention at 0.5 GeV; pair correction OFF. This does not create a single-track efficiency table.')
        old_source=f'cards/ppRef2024/R4/ppRef_MC_{selection}_pairOn.input'
        old=parse((REPO/old_source).read_text())
        add('tracking-closure',f'ppRef_MC_{selection}_RecoReco_preliminaryPairOn','Existing 20261116 pair-table closure in 10-160 GeV jets',
            dict(MaxJetPtCut=160,DisableTrackPairEfficiencyCorrection=0,
                 Run3TrackPairCorrectionFile=old['Run3TrackPairCorrectionFile']),selection,old_source,
            notes='PRELIMINARY: original table derived with Jet ID OFF; this Jet-ID-ON application is a closure test. Compare matching singleOnly RR/RG cards.',
            requirements=['installed original payload checksum check','sample/holdout independence audit','Jet-ID-ON support and closure'])
        for scope,maximum,bg in [('trackingClosure',160,0),('fullSpectrum',5020,0),('sameEventCones',5020,3)]:
            add('corrected-templates',f'ppRef_MC_{selection}_{scope}_pairOn','New qualified selection-specific residual pair application',
                dict(MaxJetPtCut=maximum,BackgroundMethods=bg,DisableTrackPairEfficiencyCorrection=0,
                     Run3TrackPairCorrectionFile='@PAIR_PAYLOAD@'),selection,
                notes='Use a map trained independently of this validation/application sample, with support over the entire filled jet/track domain.',
                requirements=['qualified pp selection-specific pair payload','matching single-track payload identity','full filled-domain coverage'])

    for guard in (5,10):
        add('response',f'ppRef_MC_inclusive_truthGuard{guard}','Jet-pT and EEC unfolding response with misses/fakes',
            dict(McCorrelationType=1,MinTrackPtCut=2,FilledHistograms=147,MinJetPtUnfoldingTruth=guard),
            producer='physical_event_folds',
            notes=('Nominal preapproval-v6 response; retain synchronized A/B physical-event folds.' if guard==5 else 'Truth-guard sensitivity diagnostic. Current preapproval-v6 unfolding runner requires truthGuard5.'),
            requirements=['synchronized physical-event folds','per-power projection and identity evidence'])
    for mode,value in [('RecoGen',1),('GenGen',3)]:
        add('unfolding-reference','ppRef_MC_inclusive_'+mode+'_trackPt2','Ordinary '+mode+' reference for unfolding closure',
            dict(McCorrelationType=value,MinTrackPtCut=2),producer='physical_event_folds',
            notes='MinTrackPtCut=2 is required by study_root.Product. Use exactly the response A/B event partition and namespace.')
    for mode,value in [('RecoReco',0),('RecoGen',1),('GenGen',3)]:
        add('background-closure','ppRef_MC_inclusive_'+mode+'_sameEventCones','Reflected/perpendicular EEC background components',
            dict(McCorrelationType=value,BackgroundMethods=3),
            notes='Same-event reflected and perpendicular components only. No subtraction in analyzer; pp nominal remains unsubtracted.')

    manifests=[]
    for definition in ('response_marginal','ordinary_GenGen'):
        path=HERE/'unfolding'/(definition+'.json.in')
        obj=json.loads(path.read_text())
        assert len(obj['channels'])==2
        for c in obj['channels']:
            assert c['system']=='pp' and c['profile']=='preapproval-v6'
        manifests.append(dict(path=str(path.relative_to(HERE)),sha256=digest(path),
            required_tokens=sorted(set(TOKEN.findall(path.read_text())))))
    payloads={}
    for selection in VERTEX:
        p=REPO/f'trackCorrectionTables/pp2024/Eff_ppref_2024_Pythia_QCD_pThat15_NopU_2D_{selection}_Official.root'
        payloads[str(p.relative_to(REPO))]=digest(p)
    for r in records:
        p=r['settings'].get('Run3TrackPairCorrectionFile')
        if p and not TOKEN.search(p): payloads[p]=digest(REPO/p)
    inventory=json.loads(SIGNAL.with_suffix('.summary.json').read_text())
    result=dict(schema_version=1,profile=PROFILE,export_and_unfolding_profile='preapproval-v6',
        scope='ppRef MC R4 WTA, inclusive, reported jet pT 10-160 GeV, both n=1 and n=2, no mixed cones',
        reporting_intervals=REPORT,signal_list=str(SIGNAL),signal_list_sha256=digest(SIGNAL),
        signal_file_count=len(SIGNAL.read_text().splitlines()),signal_events_snapshot=inventory['events'],
        signal_inventory_is_snapshot=True,sample_namespace=NAMESPACE,source_cards=sources,
        correction_payloads=payloads,cards=records,unfolding_templates=manifests,
        configured_cards=sum(not r['required_tokens'] for r in records),
        corrected_templates=sum(bool(r['required_tokens']) for r in records),
        single_track_component_table_update='Not implemented by analyzer cards; use external efficiency/fake/secondary/multiple derivation. These cards validate the installed single-track tables and prepare residual pair-table updates.',
        event_weight_policy='Preserves current native Run-3 generator factor unity and existing pp vz weighting; cross-section/event-weight applicability must be established before physics interpretation.',
        production_submitted=False,physics_closure='NOT_RUN')
    files['catalog.json']=json.dumps(result,indent=2)+'\n'
    return files,result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--write',action='store_true');mode.add_argument('--check',action='store_true')
    args=p.parse_args()
    files,catalog=make()
    for name,text in files.items():
        path=HERE/name
        if args.write:
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text)
        elif not path.is_file() or path.read_text()!=text:
            raise ValueError('Missing/stale pp MC card/catalog: '+name)
    expected={p for p in files if p.endswith(('.input','.input.in'))}
    actual={str(p.relative_to(HERE)) for p in HERE.glob('*/*.input*')}
    if actual!=expected: raise ValueError('Unexpected/missing cards: '+str(actual^expected))
    print(json.dumps(dict(status='CONFIGURATION_CHECK_ONLY',configured=catalog['configured_cards'],
        correction_templates=catalog['corrected_templates'],unfolding_templates=len(catalog['unfolding_templates']),
        report_GeV=[10,160],mixed_cones=False,submitted=False)))

if __name__=='__main__':main()
