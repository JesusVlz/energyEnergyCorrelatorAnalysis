"""Opt-in v6 expansion of the existing native card generator; no execution.

Historical cards are unchanged. Missing pair maps produce .input.in templates,
never runnable cards with guessed correction files.
"""
import json
from pathlib import Path
from build_r4_catalog import base, validate, sha, VERTEX

PROFILE = 'preapproval-v6'
EDGES = '5 10 20 30 40 80 120 160 200 300 500 5020'
REPORT = [[10,20],[20,30],[30,40],[40,80],[80,120],[120,160]]
NAMESPACES = {'OO': 'OO2025_PHOO_pythia_embedded_2GeV_constit_cut_260926',
              'pp': 'ppRef2024_Pythia_QCD_2GeV_constit_cut_260926'}


def expanded(baseline, pp_jet_id_off=False):
    old = json.loads(Path(baseline).read_text())
    mixing = next(c for c in old['configurations'] if c['id'] == 'OO_MC_integrated_allCones_HIJING_A')
    if not mixing['donors']: raise ValueError('Baseline HIJING_A has no resolved donors')
    records = []
    def add(family, system, activity, suffix, mode, mask, covariance, wp='Nominal', background=0, pair=False, producer='native'):
        channel = 'OO_MC_' + activity if system == 'OO' else 'ppRef_MC_inclusive'
        stem = ('OO_MC' if system == 'OO' else 'ppRef_MC') if family in ('P0','P1') else channel
        name = stem + '_' + suffix + ('_noJetID' if system == 'pp' and pp_jet_id_off else '')
        c = base(system, True, activity)
        c.update({k:str(v) for k,v in dict(MinJetPtCut=10, MinJetPtUnfoldingReco=10,
            MinJetPtUnfoldingTruth=5, JetPtBinEdgesEEC=EDGES, McCorrelationType=mode,
            FilledHistograms=mask, SkipCovarianceMatrix=0 if covariance else 1,
            DoublePrecisionCovariance=1,
            Run3TrackSelection=wp, VertexMaxDistance=VERTEX[wp], BackgroundMethods=background).items()})
        if system == 'pp' and pp_jet_id_off: c['Run3JetID'] = '0'
        edges = list(map(int, EDGES.split()))
        c['FirstUnfoldedJetPtBin'] = str(edges.index(REPORT[0][0]))
        c['LastUnfoldedJetPtBin'] = str(edges.index(REPORT[-1][1])-1)
        if background & 4:
            for key in ('EventMatchForMixing','BinnedMixing','MegaSkimMixing','HFEnergyShift',
                        'VzMixingBins','HiBinMixingBins','HFEnergyMixingBins','MultiplicityMixingBins'):
                if key in mixing['settings']: c[key] = ' '.join(mixing['settings'][key])
            c['MixingFileList'] = mixing['mixing_list']
        if family == 'U0': c['MinTrackPtCut'] = '2'
        if family in ('P0','P1'):
            c['CentralityBinEdges'] = '0 30 50 90 100' if system == 'OO' else '-1 100'
            c['PairExportFile'] = 'exports/' + name + '.jsonl'
            c['PairExportNamespace'] = NAMESPACES[system]
        if pair:
            c['DisableTrackPairEfficiencyCorrection'] = '0'
            c['Run3TrackPairCorrectionFile'] = '@QUALIFIED_' + system.upper() + '_' + wp.upper() + '_TRAIN_FOLD_MAP@'
        validate(c, PROFILE)
        text = '# '+PROFILE+' '+family+'; native R4 configuration.\n'
        text += '# OO activity is a storage axis; physical source hiBin is retained.\n'
        if system == 'pp' and pp_jet_id_off: text += '# USER-REQUESTED pp MC Jet ID OFF, including veto ID; pT/EM/map veto and TrackMax retained.\n'
        if pair: text += '# NOT RUNNABLE: resolve independent system/WP/fold map and qualification.\n'
        text += ''.join(k+' '+v+'\n' for k,v in c.items())
        pilot = dict(c, MaxEventsPerFile='1000')
        pilot_text = '# BOUNDED PILOT ONLY; production MaxEventsPerFile is 0.\n'+''.join(k+' '+v+'\n' for k,v in pilot.items())
        ending = '.input.in' if pair else '.input'
        gates = ['producer_tests', 'worker_pilot', 'raw_and_both_power_projection_validation']
        if producer == 'pair_export': gates += ['common_reco_jet_export_parity', 'physical_event_fold_provenance']
        if producer == 'folded': gates += ['physical_event_fold_provenance']
        if pair: gates += ['compatible_independent_pair_map', 'pair_map_qualification']
        records.append(dict(id=name, family=family, channel=channel, system=system,
            sample='OOMC' if system=='OO' else 'ppMC', working_point=wp,
            role='PRIMARY_GENGEN_EEC' if family=='G0' else family+'_COMPANION',
            producer=producer, fold='A/B' if producer=='folded' or pair else 'all',
            namespace=NAMESPACES[system], card='cards/'+name+ending,
            pilot_card='pilot_cards/'+name+ending, card_sha256=sha(text.encode()),
            pilot_card_sha256=sha(pilot_text.encode()), settings={k:v.split() for k,v in c.items()},
            pilot_settings={k:v.split() for k,v in pilot.items()},
            status='BLOCKED_PAIR_PAYLOAD' if pair else 'CONFIGURED_ONLY', dependencies=gates,
            reporting_intervals=REPORT, correction_state='generator factors unity' if mode==3 else ('single plus residual pair' if pair else 'no residual pair'),
            calibrated_objects='reconstructed jets only; MC L2Relative; no L1 or data residual',
            text=text, pilot_text=pilot_text))
    for system,activity in [('OO','integrated'),('OO','split'),('pp','inclusive')]:
        bg=7 if system=='OO' else 0
        add('G0',system,activity,'EEC_GenGen',3,31,True,background=bg)
        add('Q0',system,activity,'JetQA_RecoReco',0,3,False)
        add('U0',system,activity,'Response_RecoGen_truthGuard5',1,147,True,producer='folded')
        if system=='OO': add('B1',system,activity,'BackgroundBridge_RecoGen_allCones',1,31,True,background=7)
        for wp in VERTEX:
            for family,mode,tag in [('V0',0,'RecoReco_single'),('V1',1,'RecoGen_truth'),('V2',0,'RecoReco_pair')]:
                add(family,system,activity,'PairValidate_'+wp+'_'+tag,mode,23,False,wp,pair=family=='V2',producer='folded')
            for family,pair in [('F0',False),('F1',True)]:
                add(family,system,activity,'FullChain_'+wp+'_RecoReco_'+('pair' if pair else 'single'),0,31,True,wp,bg,pair)
    for system in ('OO','pp'):
        for wp in VERTEX:
            for family,mode,pop in [('P0',0,'RecoReco'),('P1',1,'RecoGen')]:
                add(family,system,'calibration','PairExport_'+wp+'_'+pop,mode,23,False,wp,producer='pair_export')
    assert len({c['id'] for c in records})==len(records)
    return old, records


def write_catalog(output, baseline, pp_jet_id_off=False):
    output=Path(output)
    if output.exists() and any(output.iterdir()): raise ValueError('Catalog destination must be new/empty')
    old, records=expanded(baseline, pp_jet_id_off)
    output.mkdir(parents=True,exist_ok=True)
    for c in records:
        for key,text_key in [('card','text'),('pilot_card','pilot_text')]:
            p=output/c[key]; p.parent.mkdir(exist_ok=True); p.write_text(c.pop(text_key))
    aliases=[dict(family='B0',channel=c['channel'],alias_of=c['id'],reason='G0 provides OO truth-background components; no duplicate loop')
             for c in records if c['family']=='G0' and c['system']=='OO']
    result=dict(profile=PROFILE,pp_jet_id_off=pp_jet_id_off,baseline_manifest=str(Path(baseline).resolve()),
                baseline_manifest_sha256=sha(Path(baseline).read_bytes()),
                inherited_input_tag=old['tag'],cards=records,aliases=aliases,
                qualification='NOT_QUALIFIED',submitted=False)
    (output/'card_catalog.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(cards=len(records),aliases=len(aliases),output=str(output),status='CONFIGURED_ONLY')))
    return result
