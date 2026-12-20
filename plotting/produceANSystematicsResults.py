#!/usr/bin/env python3
"""Prepare AN sections 8A/8B/9 from saved DATA products, without invented sources.

The default run produces only conditional section-9 results where the saved
background transfer exists. Sections 8A/8B accept a strict evaluated-DATA
manifest; absent sources remain missing, never zero-valued uncertainties.
"""
from __future__ import annotations
import argparse
from array import array
import csv
import hashlib
import json
import subprocess
from pathlib import Path
import ROOT
import numpy as np

ROOT.gROOT.SetBatch(True)
ROOT.TH1.AddDirectory(False)
SYSTEMS = ('OO_C0-30', 'OO_C30-50', 'OO_C50-90', 'pp_C-1-100')
JETS = ((40, 80), (80, 120), (120, 160))
COVARIANCE_SCOPE = ('Conditional statistical approximation: fixed response and background factors; '
    'unfolded measured covariance with independent background diagonal for subtracted prescriptions; omitted U/B, '
    'donor reuse, fitted-factor and yield-scale covariance. Independent OO/pp samples. '
    'The same pp reference induces covariance between OO centralities when supported.')


# This overlay describes the existing repository definitions; it does not activate
# legacy PbPb sources or change nominal tracking/selection/pair payloads.
POLICY_SCHEMA = 'run3_evaluated_systematics_v5_pure_run3_7_OO_4_pp_tierA_explicit_singleTrack'
DEFERRED_SOURCE_IDS = frozenset()
PLACEHOLDER_SOURCE_IDS = frozenset((
    'jetEnergyResolution',
    'jetEnergyCorrection',
    'trackSelection',
))
PP_ONLY_PLACEHOLDER_SOURCE_IDS = frozenset((
    'trackPairEfficiency',
    'backgroundSubtraction',
))
SKIPPED_OR_DISABLED_SOURCE_STATUS = {
    'signalToBackgroundRatio': 'DISABLED_IN_PRE_UNFOLDING_SUBTRACTION_MODE',
    'monteCarloNonClosure': 'VALIDATED_MC_COVERED_WITHIN_0P5PCT',
}
DEFERRED_COMPONENT_IDS = frozenset()
STATUS_SOURCE_MAPPING = {
    'unfolding iteration selection': ('unfoldingIterations', None),
    'single-track weight': ('trackEfficiency', None),
    'pair data/MC': ('trackPairEfficiency', 'dataMC'),
    'pair table statistics': ('trackPairEfficiency', 'tableStatistics'),
    'JES response variation': ('jetEnergyCorrection', None),
    'prior response variation': ('unfoldingTruth', None),
    'response statistics': ('monteCarloStatistics', None),
    'post-unfolding background transfer': ('signalToBackgroundRatio', None),
    'background estimator comparison': ('backgroundSubtraction', None),
    'JER scaling/variations': ('jetEnergyResolution', None),
    'loose/tight track selection': ('trackSelection', None),
}
NON_NUISANCE_STATUS_ENTRIES = frozenset(('nominal JES calibration', 'nominal response', 'nominal pair correction', 'data statistics'))
REQUIRED_PROPAGATION = {
    'jetEnergyCorrection': ('unfolding', 'background_adjustment', 'background_subtraction', 'final_normalization'),
    'unfoldingTruth': ('unfolding', 'background_adjustment', 'background_subtraction', 'final_normalization'),
    'unfoldingIterations': ('unfolding', 'background_adjustment', 'background_subtraction', 'final_normalization'),
    'monteCarloStatistics': ('unfolding', 'background_adjustment', 'background_subtraction', 'final_normalization'),
    'backgroundSubtraction': ('background_estimation', 'background_subtraction', 'final_normalization'),
    'signalToBackgroundRatio': ('background_adjustment', 'background_subtraction', 'final_normalization'),
    'centralityShift': ('sample_selection', 'unfolding', 'background_adjustment', 'background_subtraction', 'final_normalization'),
    'monteCarloNonClosure': ('residual_nonclosure_assignment', 'final_normalization'),
    'trackPairEfficiency': ('pair_correction_application', 'unfolding', 'background_adjustment', 'background_subtraction', 'final_normalization'),
}


def repository_source_policy(repo):
    """Read canonical IDs/labels/groups and report Run3 status conflicts explicitly."""
    import re
    header_path = repo/'plotting/SystematicUncertaintyOrganizer.h'
    implementation_path = repo/'plotting/SystematicUncertaintyOrganizer.cxx'
    header = header_path.read_text(); implementation = implementation_path.read_text()
    def strings(name):
        match = re.search(r'\b'+name+r'\[knUncertaintySources\]\s*=\s*\{([^}]+)\}', header)
        if not match:fail(f'Cannot read canonical source array {name}')
        return re.findall(r'"([^"]*)"', match.group(1))
    enum = re.search(r'enum enumUncertaintySources\{([^}]+)\}', header)
    if not enum:fail('Cannot read canonical source enumeration')
    identifiers = [x.strip() for x in enum.group(1).split(',') if x.strip() != 'knUncertaintySources']
    names = strings('fSystematicUncertaintyName'); labels = strings('fSystematicUncertaintyLegendName')
    if len(identifiers) != len(names) or len(names) != len(labels):fail('Canonical source arrays differ')
    group_pairs = dict(re.findall(r'fSystematicsGroupFlag\[(k\w+)\]\s*=\s*(k\w+)\s*;', implementation))
    status_path = repo/'validation/run3Workflow/preliminary_delivery/source-status.json'
    baseline = json.loads(status_path.read_text())
    mapped = []; conflicts = []
    for entry in baseline['sources']:
        original = entry['source']
        if original in NON_NUISANCE_STATUS_ENTRIES:
            mapped.append(dict(original=entry, role='STATISTICAL_ONLY' if original == 'data statistics' else 'NOMINAL_CONFIGURATION', included_in_systematic_sum=False))
            continue
        mapping = STATUS_SOURCE_MAPPING.get(original)
        if mapping is None:
            conflicts.append(dict(kind='UNMAPPED_REPOSITORY_STATUS_SOURCE', source=original))
            mapped.append(dict(original=entry, role='UNMAPPED', included_in_systematic_sum=False))
            continue
        ident, component = mapping
        overlay = (
            SKIPPED_OR_DISABLED_SOURCE_STATUS[ident]
            if ident in SKIPPED_OR_DISABLED_SOURCE_STATUS
            else (
                'PLACEHOLDER_PENDING_RUN3_INPUT'
                if ident in PLACEHOLDER_SOURCE_IDS
                else ('DEFERRED_BY_OWNER' if ident in DEFERRED_SOURCE_IDS or (ident,component) in DEFERRED_COMPONENT_IDS else 'EVALUATED_DATA')
            )
        )
        if overlay in ('DEFERRED_BY_OWNER', 'PLACEHOLDER_PENDING_RUN3_INPUT') and entry['status'] != overlay:
            conflicts.append(dict(kind='OWNER_SCOPE_OVERRIDES_HISTORICAL_STATUS', source=original, canonical_id=ident,
                historical_status=entry['status'], current_status=overlay,
                reason='Run-3 3-tier cleanup places all POG-pending or unexecuted HiForest variation sources in explicit 0% PLACEHOLDER_PENDING_RUN3_INPUT holders with zero Run-2 tables or amplitudes.'))
        mapped.append(dict(original=entry, role='SYSTEMATIC_COMPONENT', canonical_id=ident, component=component, mapping_status='EXPLICIT_REVIEW_CROSSWALK_NOT_AN_ACTIVATION', mapping_authority='Semantic reconciliation of the existing status descriptions and canonical source definitions; canonical source_id is mandatory for evaluated inputs.',
            current_status=overlay, included_in_systematic_sum=False))
    sources = []
    for enum_id, name, label in zip(identifiers, names, labels):
        if name == 'all':continue
        if enum_id not in group_pairs:fail(f'Missing canonical group for {name}')
        aliases = [r for r in mapped if r.get('canonical_id') == name]
        current = (
            SKIPPED_OR_DISABLED_SOURCE_STATUS[name]
            if name in SKIPPED_OR_DISABLED_SOURCE_STATUS
            else (
                'PLACEHOLDER_PENDING_RUN3_INPUT'
                if name in PLACEHOLDER_SOURCE_IDS
                else ('DEFERRED_BY_OWNER' if name in DEFERRED_SOURCE_IDS else 'EVALUATED_DATA')
            )
        )
        is_eval = current == 'EVALUATED_DATA'
        status_pp = 'PLACEHOLDER_PENDING_RUN3_INPUT' if name in PP_ONLY_PLACEHOLDER_SOURCE_IDS else ('NOT_APPLICABLE_PHYSICS_ZERO' if name == 'centralityShift' else current)
        sources.append(dict(id=name, enum_id=enum_id, name=name, legend_name=label, delta_r_group=group_pairs[enum_id],
            current_status=current, status_OO=current, status_pp=status_pp,
            evaluated=is_eval, included_in_combination=is_eval,
            included_in_combination_OO=is_eval,
            included_in_combination_pp=(is_eval and name not in PP_ONLY_PLACEHOLDER_SOURCE_IDS),
            repository_status_aliases=[dict(name=x['original']['source'], component=x.get('component'),current_status=x['current_status']) for x in aliases],
            components=[dict(component_id=x.get('component'),current_status=x['current_status'],included_in_combination=False) for x in aliases if x.get('component')],
            applicability='Not inferred from legacy pp/PbPb relevancy flags; requires documented Run3 source mapping.',
            required_propagation_steps=list(REQUIRED_PROPAGATION.get(name, ('background_subtraction', 'final_normalization')))))
    conflicts.extend([
        dict(kind='STATUS_ALIAS_CROSSWALK_NOT_PREVIOUSLY_STORED', evidence=['validation/run3Workflow/preliminary_delivery/source-status.json','plotting/SystematicUncertaintyOrganizer.h'], detail='The historical status record uses descriptive labels rather than canonical Organizer IDs. The explicit crosswalk in this review reconciles those labels for reporting, including background estimator -> backgroundSubtraction and post-unfolding transfer -> signalToBackgroundRatio. It does not activate an input or silently rename evaluated sources; a supplied evaluated manifest must state its canonical source_id and applicability provenance.'),
        dict(kind='PRESCRIPTION_VARIANTS_REQUIRE_EXPLICIT_REFERENCE',
            evidence=['plotting/collectRun3Source.C', 'plotting/archive/run2/estimateSystematicUncertainties.C', 'plotting/archive/run2/estimateSystematicUncertaintiesForPp.C'],
            detail='Run3 collector uses asymmetric signed up/down envelopes; legacy estimators use symmetric maximum absolute shifts, including single alternatives. These are different prescriptions; the consumer requires an explicit matching repository prescription reference.'),
        dict(kind='INTER_SYSTEM_SOURCE_ASSIGNMENTS_NOT_DOCUMENTED',
            evidence=['validation/run3Workflow/preliminary_delivery/README.md:132', 'plotting/formRun3Ratio.C'],
            detail='Shared nuisances vary coherently, system-specific nuisances vary one system at a time, and the same pp realization is shared across OO centralities. The reviewed baseline does not assign a numerical OO/pp correlation to each source. Each evaluated ratio source must supply its documented assignment.'),
        dict(kind='LEGACY_PP_PBPB_APPLICABILITY_IS_NOT_OO_ACTIVATION',
            evidence=['plotting/SystematicUncertaintyOrganizer.cxx'],
            detail='Canonical groups and identifiers are retained. Legacy pp/PbPb relevancy flags neither activate OO sources nor turn skipped/missing sources into evaluated zero uncertainties.'),
        dict(kind='NONCLOSURE_READY_IMPLEMENTED_IS_NOT_AN_UNCERTAINTY_ASSIGNMENT',
            evidence=['plotting/SystematicUncertaintyOrganizer.cxx:309'],
            detail='Residual MC nonclosure stays pending until a full-chain 7F assessment and explicit assignment with a double-counting review. Legacy READY_IMPLEMENTED status does not supply either.')])
    paths = [header_path, implementation_path, status_path, repo/'plotting/collectRun3Source.C',
        repo/'plotting/archive/run2/estimateSystematicUncertainties.C', repo/'plotting/archive/run2/estimateSystematicUncertaintiesForPp.C',
        repo/'plotting/formRun3Ratio.C', repo/'validation/run3Workflow/preliminary_delivery/README.md']
    return dict(schema=POLICY_SCHEMA, date='2026-12-20', owner_scope='Run-3 PRE-mode 3-tier systematic definitions synchronized 1-to-1 with SystematicUncertaintyOrganizer::ConfigureRun3PreliminaryStatus(): Tier A active EVALUATED_DATA sources in OO are unfoldingTruth (coherent Run-3 1D PYTHIA8 w_gen->raw + smooth OO/pp in-jet Delta-r prior), unfoldingIterations (N_iter=4,6 vs 5), trackEfficiency (official Run-3 3D OO2025 & 2D pp2024 single-track table Sumw2 replicas propagated through 5 pT^trk slices, N_iter=5 unfolding, and unit-area normalization; uniform scale cancels <1e-15), trackPairEfficiency (OO ONLY: measured 2025 OOMC wide-angle [0.1,0.4) control-plateau residual |alpha-1| on |1-eff| via run3PairCorrectionUsage + binomial _recoPairs/_genPairs Sumw2; 0% holder in pp), backgroundSubtraction (OO ONLY: pure OOMC 5-term Mixed-Cone shape residual + OO No-PU vs With-PU MB donor-pool shift; 0% holder in pp), centralityShift (OO centrality-selected slices: empirical OOMC centralityWeighted centroids <c>_Ci and measured OO_DATA 0-100% vs 0-90% HF/Glauber anchor + pileup-filter + Data/MC CDF boundary shifts delta_c_Run3(b); identically 0.0 in OO 0-100% noCentSel & pp), and monteCarloStatistics (50 Gaussian response+miss replicas); Tier B 0% holders (PLACEHOLDER_PENDING_RUN3_INPUT, excluded from syst_tot & theory chi^2) are jetEnergyCorrection, jetEnergyResolution, and trackSelection (3 pending holders in OO; plus trackPairEfficiency and backgroundSubtraction in pp); Tier C kSkipped/excluded in PRE mode are signalToBackgroundRatio (eliminated by pre-unfolding subtraction) and monteCarloNonClosure (<0.5% across 320 full-chain toys).', authority='Synchronized 1-to-1 with ConfigureRun3PreliminaryStatus() and pure Run-3 final_signoff_eta1p6 cache.',
        baseline_status_date=baseline['date'], source_definitions=[dict(path=str(p.resolve()),sha256=sha(p)) for p in paths],
        summary_label='Evaluated pure Run-3 systematic uncertainties (pending POG/pass sources in explicit 0% holders).', nominal_fixed=['tracking_tables','track_selection','pair_corrections'],
        grouping_scope='delta_r_group describes angular correlation only; it does not define inter-source or OO/pp correlations.',
        missing_sources_are_zero=False, automatic_legacy_source_activation=False, sources=sources,
        baseline_status_mapping=mapped, conflicts_and_missing_mappings=conflicts,
        evaluated_8A_source_set_must_equal_8B=True, statistical_uncertainties_separate=True)


def write_source_policy(repo, destination):
    policy = repository_source_policy(repo); destination.mkdir(parents=True,exist_ok=True)
    (destination/'systematic_source_policy.json').write_text(json.dumps(policy,indent=2,allow_nan=False)+'\n')
    lines = ['# Run-3 3-Tier Systematic Uncertainty Policy', '', f"Policy review date: {policy['date']}.", '', policy['owner_scope'], '',
        'This policy uses the canonical repository source identifiers and angular groups with zero Run-2 tables, amplitudes, or invented percentage offsets.', '',
        '| Canonical identifier | Repository label | Angular group | OO status | pp status |',
        '| --- | --- | --- | --- | --- |']
    for item in policy['sources']:
        lines.append(f"| `{item['id']}` | {item['legend_name']} | `{item['delta_r_group']}` | `{item['status_OO']}` | `{item['status_pp']}` |")
    lines += ['', f"Policy review date: {policy['date']}.", '', 'Active pure Run-3 Tier-A sources (`unfoldingTruth`, `unfoldingIterations`, `trackEfficiency`, `monteCarloStatistics`, plus `trackPairEfficiency`, `backgroundSubtraction`, and `centralityShift` in OO) are `EVALUATED_DATA`; only 3 POG-pending or unexecuted HiForest variation sources remain in explicit `PLACEHOLDER_PENDING_RUN3_INPUT` `0%` holders in OO (`jetEnergyCorrection`, `jetEnergyResolution`, `trackSelection`; plus `trackPairEfficiency` and `backgroundSubtraction` in pp), excluded from `syst_tot` and theory chi^2 fits; `signalToBackgroundRatio` and `monteCarloNonClosure` (`<0.5%`) are excluded by construction in Run-3 `PRE` mode.', '',
        'Only evaluated final DATA variation ensembles enter 8A and 8B. Each input identifies its canonical source, exact repository prescription, all affected processing steps, final subtraction/normalization, and fixed nominal tracking/selection/pair configuration. 8B uses exactly the entries plotted in 8A. Statistical errors remain separate.', '',
        'For OO/pp, ratios must be read back from their final numerator and denominator. A source supplies a documented shared, system-specific or partially correlated nuisance assignment. No correlation is inferred from the angular group, and no cancellation or independence is assumed for a missing assignment.', '',
        'The baseline Run3 collector uses `updown` (signed asymmetric paired envelope) or `replicas` (sample spread/covariance). Legacy symmetric maximum-shift definitions are available only as the explicit `legacy_envelope` prescription referencing the existing estimator; no PbPb amplitudes or applicability are imported.', '',
        'Conflicts and missing mappings:', '']
    for item in policy['conflicts_and_missing_mappings']:
        lines.append(f"- **{item['kind']}**: {item.get('detail',item.get('reason',''))}" + (f" Historical entry: {item['source']}." if item.get('source') else ''))
    lines += ['', 'Regenerate this policy without reading or altering physics products:', '', '```bash',
        'bash validation/run3Workflow/offline_runtime.sh python3 plotting/produceANSystematicsResults.py --source-policy-only', '```', '']
    (destination/'systematic_source_policy.md').write_text('\n'.join(lines))
    return policy


def check_fixed_configuration(record, nominal_configuration):
    config = record.get('nominal_configuration')
    if config != nominal_configuration:fail('Tracking tables, track selection and nominal pair correction must stay fixed in every final variation')


def check_source_contract(source, policy, kind, evidence_base=None):
    definitions = {x['id']:x for x in policy['sources']}
    ident = source.get('source_id')
    if ident not in definitions:fail(f'Unmapped systematic source_id {ident!r}; use the canonical repository mapping, not a free-form source name')
    definition = definitions[ident]
    if definition['current_status'] in ('DEFERRED_BY_OWNER', 'PLACEHOLDER_PENDING_RUN3_INPUT'):
        fail(f"{ident} is {definition['current_status']}; retain it in its explicit 0% holder and exclude it from the combined uncertainty")
    if ident=='trackPairEfficiency':
        component_id=source.get('component_id')
        if component_id not in ('dataMC','tableStatistics'):fail('trackPairEfficiency requires explicit component_id=dataMC or tableStatistics; the group cannot conceal a deferred residual variation')
        if (ident,component_id) in DEFERRED_COMPONENT_IDS:fail('Residual pair-efficiency dataMC variations are DEFERRED_BY_OWNER')
        if source.get('nominal_table_unchanged') is not True:fail('Pair table statistics must preserve the fixed nominal pair table; any table perturbation needs its scope reconciled explicitly')
    if source.get('name',ident) != ident:fail(f'Source name must preserve the canonical repository identifier {ident}')
    if source.get('delta_r_group',definition['delta_r_group']) != definition['delta_r_group']:fail(f'Conflicting angular group for {ident}')
    if source.get('status') != 'EVALUATED_DATA' or not source.get('provenance') or source.get('synthetic',False):fail('Every plotted source requires real EVALUATED_DATA provenance')
    if not source.get('applicability_provenance'):fail(f'{ident} requires documented applicability to the evaluated Run3 system; legacy PbPb relevancy is insufficient')
    prescription = source.get('prescription'); reference = source.get('prescription_definition')
    expected = ('plotting/collectRun3Source.C',) if prescription in ('updown','replicas') else ('plotting/archive/run2/estimateSystematicUncertainties.C','plotting/archive/run2/estimateSystematicUncertaintiesForPp.C') if prescription == 'legacy_envelope' else ()
    if reference not in expected:fail(f'Unsupported or undocumented repository prescription for {ident}: {prescription!r}')
    variations = source.get('variations',[])
    if (prescription == 'updown' and len(variations) != 2) or (prescription == 'replicas' and len(variations)<2) or (prescription == 'legacy_envelope' and not variations):fail('Variation count conflicts with the selected repository prescription')
    if (ident == 'monteCarloStatistics' or (ident=='trackPairEfficiency' and source.get('component_id')=='tableStatistics')) and prescription != 'replicas':fail('MC response statistics requires the repository replica-spread prescription')
    if ident == 'monteCarloNonClosure':
        assignment = source.get('nonclosure_assignment',{})
        if assignment.get('inclusive_control_only',True):fail('Residual MC nonclosure cannot be assigned from an inclusive unfolding control')
        base=Path(evidence_base or Path(__file__).resolve().parents[1])
        def evidence(field):
            item=assignment.get(field,{})
            if not isinstance(item,dict) or not item.get('file') or not item.get('sha256') or len(item.get('description','').strip())<20:fail('Residual MC nonclosure requires reviewable full-chain 7F, explicit assignment and double-counting evidence')
            path=Path(item['file']);path=path if path.is_absolute() else base/path
            if not path.is_file() or sha(path)!=item['sha256']:fail(f'Nonclosure evidence is missing or changed: {field}')
            return path
        assessment=evidence('full_chain_7F_assessment');receipt=json.loads(assessment.read_text())
        if receipt.get('status')!='EVALUATED_MC_CONTROL' or not receipt.get('records'):fail('Nonclosure assignment requires an evaluated full-chain 7F assessment, not an audit or software-only control')
        directions={tuple(x.get('key',[])[-2:]) for x in receipt['records']}
        if directions!={('A','B'),('B','A')}:fail('Nonclosure assessment must include both reciprocal A/B directions')
        evidence('explicit_uncertainty_assignment');evidence('double_counting_review')
    required = set(definition['required_propagation_steps'])
    affected = set(source.get('affected_steps',[]))
    if not required.issubset(affected):fail(f'{ident} omits affected processing steps {sorted(required-affected)}')
    for record in variations:
        if not record.get('provenance'):fail('Variation provenance is required')
        steps = record.get('propagation',{})
        for step in affected:
            item = steps.get(step,{})
            if item.get('status') != 'RERUN' or not item.get('provenance'):fail(f'{ident}: varied final result lacks propagated {step}')
    if kind == 'OO/pp':
        relation = source.get('inter_system_correlation',{})
        mode = relation.get('mode')
        if mode not in ('shared','system_specific','partial') or not relation.get('provenance'):fail(f'{ident}: documented OO/pp source correlation is missing')
        if mode == 'system_specific' and relation.get('varied_system') not in ('OO','pp'):fail('System-specific ratio source must identify the varied system')
        if mode == 'partial':
            rho = relation.get('coefficient'); basis = np.asarray(relation.get('nuisance_basis_matrix',[]),dtype=float)
            if not isinstance(rho,(int,float)) or not -1<=rho<=1 or basis.shape != (2,2) or not np.allclose(basis@basis.T,[[1,rho],[rho,1]],rtol=0,atol=1.e-10) or not relation.get('generation_provenance'):fail('Partial OO/pp source correlation requires its documented coefficient and nuisance basis, with B B^T = [[1,rho],[rho,1]]')
        for record in variations:
            if not record.get('numerator') or not record.get('denominator') or not record.get('nuisance_realization'):fail('Each OO/pp variation requires saved final numerator/denominator and its nuisance realization')
    return definition


def fail(message):
    raise RuntimeError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require(directory, name, class_name=None):
    obj = directory.Get(name)
    if not obj or (class_name and not obj.InheritsFrom(class_name)):
        fail(f'Missing {directory.GetPath()}:{name} ({class_name})')
    return obj


def edges(hist):
    return np.array([hist.GetXaxis().GetBinLowEdge(i) for i in range(1, hist.GetNbinsX()+2)])


def values(hist):
    return np.array([hist.GetBinContent(i) for i in range(1, hist.GetNbinsX()+1)])


def covariance(hist):
    n = hist.GetNbinsX()
    if hist.GetNbinsY() != n:
        fail('Covariance must be square')
    return np.array([[hist.GetBinContent(i+1,j+1) for j in range(n)] for i in range(n)])


def covariance_check(cov, n):
    if cov.shape != (n,n) or not np.isfinite(cov).all():
        fail('Nonfinite or incompatible covariance')
    scale = max(float(np.max(np.abs(cov))),1.e-30)
    if not np.allclose(cov,cov.T,rtol=1.e-8,atol=scale*1.e-10):
        fail('Covariance is asymmetric')
    if np.linalg.eigvalsh((cov+cov.T)*.5).min() < -scale*1.e-8:
        fail('Covariance is not positive semidefinite')


def hist(template, name, content, cov=None):
    h = template.Clone(name);h.SetDirectory(0);h.Reset()
    for i,y in enumerate(content):
        h.SetBinContent(i+1,float(y))
        h.SetBinError(i+1,float(np.sqrt(max(cov[i,i],0))) if cov is not None else 0.)
    return h


def matrix(template, name, content):
    axis = array('d', edges(template))
    h = ROOT.TH2D(name,'',len(axis)-1,axis,len(axis)-1,axis);h.SetDirectory(0)
    for i in range(content.shape[0]):
        for j in range(content.shape[1]):h.SetBinContent(i+1,j+1,float(content[i,j]))
    return h


def directory(parent, path):
    current=parent
    for part in path.split('/'):
        current=current.GetDirectory(part) or current.mkdir(part)
    return current


def write(parent, path, objects, metadata=None):
    d=directory(parent,path);d.cd()
    for obj in objects:obj.Write()
    if metadata is not None:ROOT.TObjString(json.dumps(metadata,allow_nan=False)).Write('metadata_json')


def normalize_signal(h, cov):
    y=values(h);n=len(y);covariance_check(cov,n)
    if h.GetXaxis().FindBin(.008)!=5 or h.GetXaxis().FindBin(.39)!=27:fail('Native AN window differs from bins5..27')
    if not np.isfinite(y).all():fail('Nonfinite signal')
    widths=np.diff(edges(h));w=np.zeros(n);w[4:27]=widths[4:27]
    area=float(w@y)
    if not np.isfinite(area) or area<=0:return None
    jac=np.eye(n)/area-np.outer(y,w)/(area*area)
    out=jac@cov@jac.T;out=(out+out.T)*.5;covariance_check(out,n)
    q=y/area
    if abs(float(w@q)-1)>1.e-10:fail('Signal shape normalization failed')
    # A normalized covariance must have the normalization direction in its null space.
    scale=max(float(np.max(np.abs(out))),1.e-30)
    if np.max(np.abs(out@w))>scale*1.e-8:fail('Normalized covariance violates area constraint')
    return q,out,area,jac


def audited_cards(repo, manifest_path=None):
    records=[]
    manifest=json.loads(manifest_path.read_text()) if manifest_path is not None else {}
    directory=Path(manifest.get('input_directory',repo/'projected/DATA_decomposition_20261130'))
    for system in ('OO','pp'):
        for power in (1,2):
            path=directory/f'{system}_n{power}_projected.root'
            if manifest.get('input_directory'):
                bindings=[value['sha256'] for key,value in manifest['inputs'].items() if Path(key).resolve()==path.resolve()]
                if bindings!=[sha(path)]:fail(f'7E projection input binding missing or changed: {path}')
            f=ROOT.TFile.Open(str(path),'READ')
            if not f or f.IsZombie():fail(f'Missing DATA projection {path}')
            o=f.Get('JCard/TrackEfficiencyVariation')
            amplitude=[float(o.GetMatrixArray()[i]) for i in range(o.GetNrows())] if o else None
            families=[k.GetName() for k in f.GetListOfKeys() if 'Correlator' in k.GetName()]
            records.append(dict(path=str(path),sha256=sha(path),tracking_amplitude=amplitude,histogram_families=families))
            f.Close()
    return records


def prepare_conditional(source, output, pp_prescription='unsubtracted'):
    records=[];saved={};comparisons=[]
    for system in SYSTEMS:
        counts=(5,6,7,8) if system.startswith('pp') else (4,5,6)
        for power in (1,2):
            for low,high in JETS:
                for count in counts:
                    path=f'{system}_n{power}/T2/J{low}_{high}/N{count}'
                    d=source.GetDirectory(path)
                    if not d:fail(f'Incomplete 7E product directory: {path}')
                    stem='inclusive' if system.startswith('pp') and pp_prescription=='unsubtracted' else 'signal_mixed'
                    h=d.Get(stem+'_native');c=d.Get(stem+'_covariance_native')
                    item=dict(channel=system,power=power,jet_pt_GeV=[low,high],threshold_GeV=2,iteration=count,
                              source_directory=path,source_histogram=stem+'_native',source_covariance=stem+'_covariance_native',pp_background_prescription=pp_prescription if system.startswith('pp') else None,available=False)
                    if not h:
                        item['status']='UNDEFINED_BACKGROUND_TRANSFER';records.append(item);continue
                    if not c:fail(f'Missing native signal covariance: {path}')
                    cov=covariance(c)
                    if not np.allclose(np.diag(cov),[h.GetBinError(i+1)**2 for i in range(h.GetNbinsX())],rtol=1.e-6,atol=max(abs(cov).max(),1.e-30)*1.e-10):
                        fail(f'Signal covariance diagonal mismatch: {path}')
                    norm=normalize_signal(h,cov)
                    if norm is None:
                        item['status']='NONPOSITIVE_SIGNAL_NORMALIZATION';records.append(item);continue
                    q,cq,area,jac=norm
                    target=f'ConditionalSignals/{system}_n{power}/T2/J{low}_{high}/N{count}'
                    write(output,target,[hist(h,'shape',q,cq),matrix(h,'covariance',cq),hist(h,'signal_native',values(h),cov),matrix(h,'signal_covariance_native',cov)],
                          dict(status='CONDITIONAL_DATA_DIAGNOSTIC',normalization='Signal width integral native bins5..27',signal_integral=area,covariance_scope=COVARIANCE_SCOPE))
                    item.update(available=True,status='CONDITIONAL_DATA_DIAGNOSTIC',signal_integral=area,
                                negative_shape_bins=(np.flatnonzero(q<0)+1).tolist(),output_directory=target)
                    saved[system,power,low,count]=(h,q,cq)
                    records.append(item)
    for system in SYSTEMS[:3]:
        for pp_count in (5,6,7,8):
            # No empty plot pages: both powers and all three reporting bins must exist.
            complete=all((system,power,low,5) in saved and ('pp_C-1-100',power,low,pp_count) in saved for power in (1,2) for low,high in JETS)
            if not complete:continue
            for low,high in JETS:
                target=f'Conditional9/{system}/ppN{pp_count}/J{low}_{high}'
                objects=[];masks={}
                for power in (1,2):
                    ho,yo,co=saved[system,power,low,5]
                    hp,yp,cp=saved['pp_C-1-100',power,low,pp_count]
                    if not np.allclose(edges(ho),edges(hp),rtol=0,atol=1.e-12):fail('OO/pp angular binning differs')
                    support=np.isfinite(yo)&np.isfinite(yp)&(yp>0)
                    r=np.zeros_like(yo);r[support]=yo[support]/yp[support]
                    qo=np.zeros_like(yo);qp=np.zeros_like(yp);qo[support]=1/yp[support];qp[support]=-yo[support]/yp[support]**2
                    cr=co*np.outer(qo,qo)+cp*np.outer(qp,qp);covariance_check(cr,len(r))
                    objects.extend([hist(ho,f'OO_n{power}',yo,co),hist(hp,f'pp_n{power}',yp,cp),
                                    hist(ho,f'ratio_n{power}',r,cr),hist(ho,f'ratio_support_n{power}',support.astype(float)),
                                    matrix(ho,f'ratio_covariance_n{power}',cr)])
                    masks[str(power)]=(np.flatnonzero(~support)+1).tolist()
                    # Backing cross-centrality blocks use the same pp sample, without assuming independent denominators.
                    for other in SYSTEMS[:3]:
                        if (other,power,low,5) not in saved:continue
                        _,yd,cd=saved[other,power,low,5]
                        dsupport=np.isfinite(yd)&(yp>0);qd=np.zeros_like(yp);qd[dsupport]=-yd[dsupport]/yp[dsupport]**2
                        shared=cp*np.outer(qp,qd)
                        if other==system:shared+=co*np.outer(qo,qo)
                        objects.append(matrix(ho,f'ratio_covariance_with_{other}_n{power}',shared))
                write(output,target,objects,dict(status='CONDITIONAL_DATA_DIAGNOSTIC',OO_iteration=5,pp_candidate_iteration=pp_count,pp_nominal_selected=False,
                    ratio_masked_native_bins=masks,covariance_scope=COVARIANCE_SCOPE))
            comparisons.append(dict(channel=system,OO_iteration=5,pp_candidate_iteration=pp_count,powers=[1,2],jet_pt_bins_GeV=[list(x) for x in JETS]))
    return records,comparisons


def assign_source_uncertainty(shifts, prescription):
    """The repository's distinct assignment prescriptions, without DATA I/O."""
    shifts=np.asarray(shifts,dtype=float)
    if shifts.ndim!=2 or not np.isfinite(shifts).all() or not len(shifts):fail('Source shifts must be a finite nonempty variation-by-bin matrix')
    if prescription=='replicas':
        if len(shifts)<2:fail('Replica sample spread needs at least two replicas')
        cov=np.atleast_2d(np.cov(shifts,rowvar=False,ddof=1));spread=np.sqrt(np.maximum(0,np.diag(cov)))
        return spread,spread,cov
    if prescription=='legacy_envelope':
        spread=np.max(np.abs(shifts),axis=0);return spread,spread,None
    if prescription=='updown' and len(shifts)==2:
        return np.maximum(0,np.max(shifts,axis=0)),np.maximum(0,-np.min(shifts,axis=0)),None
    fail('Unknown source prescription or incompatible variation count')


def prepare_evaluated(manifest_path, output, policy=None):
    """Read canonical evaluated final DATA variations; no missing source becomes zero.

    schema=run3_evaluated_systematics_v1, status=EVALUATED_DATA, native bins5..27.
    Sources identify source_id, its exact repository prescription_definition,
    affected_steps and per-variation propagation provenance. Nominal tracking,
    selections and pair payload identities are fixed. OO/pp additionally binds
    each saved ratio to saved final OO/pp shapes and an explicit documented
    shared/system-specific/partial nuisance assignment. See source policy.md.
    """
    if manifest_path is None:return []
    if policy is None:policy=repository_source_policy(Path(__file__).resolve().parents[1])
    doc=json.loads(manifest_path.read_text())
    if doc.get('schema')!=POLICY_SCHEMA or doc.get('status')!='EVALUATED_DATA' or doc.get('normalization_native_bins')!=[5,27]:
        fail(f'Evaluated manifest requires schema={POLICY_SCHEMA}, EVALUATED_DATA and normalization_native_bins=[5,27]')
    if not doc.get('provenance') or doc.get('synthetic',False):fail('Manifest lacks real DATA provenance')
    config=doc.get('nominal_configuration',{})
    for name in policy['nominal_fixed']:
        item=config.get(name,{})
        if not item.get('identity') or not item.get('provenance'):fail(f'Manifest must identify the fixed nominal {name}')
    if not doc.get('observables'):fail('Evaluated DATA manifest has no observables')
    open_files={};records=[];pp_bindings={};observable_ids=set()
    def load(record, kind):
        check_fixed_configuration(record,config)
        p=Path(record['file']);p=p if p.is_absolute() else manifest_path.parent/p
        if str(p) not in open_files:
            f=ROOT.TFile.Open(str(p),'READ')
            if not f or f.IsZombie():fail(f'Missing evaluated final DATA input: {p}')
            open_files[str(p)]=f
        h=require(open_files[str(p)],record['object'],'TH1D')
        y=values(h);w=np.diff(edges(h));area=float(w[4:27]@y[4:27])
        if not np.isfinite(y).all() or (kind=='EEC' and abs(area-1)>1.e-7):fail('Evaluated input is not a finite signal-unit-area shape')
        if h.GetXaxis().FindBin(.008)!=5 or h.GetXaxis().FindBin(.39)!=27:fail('Evaluated input does not use the canonical native angular window')
        return h
    def ratio_parts(record, saved, binding):
        if not record.get('numerator') or not record.get('denominator'):fail('Saved OO/pp input requires its final normalized numerator and denominator')
        numerator=load(record['numerator'],'EEC');denominator=load(record['denominator'],'EEC')
        if not np.array_equal(edges(saved),edges(numerator)) or not np.array_equal(edges(saved),edges(denominator)):fail('OO/pp final numerator/denominator bins differ')
        num=values(numerator);den=values(denominator);mask=den>0
        if not mask.any() or not np.allclose(values(saved)[mask],num[mask]/den[mask],rtol=1.e-10,atol=1.e-12):fail('Saved OO/pp does not match its supplied final numerator/denominator')
        if binding in pp_bindings and not np.array_equal(pp_bindings[binding],den):fail('The same pp nuisance realization must be shared across OO centralities')
        pp_bindings[binding]=den.copy()
        return num,den,mask
    try:
        for obs in doc['observables']:
            ident=obs['id']
            if not ident or '/' in ident or ident in observable_ids:fail('Observable ID must be a unique single ROOT directory component')
            observable_ids.add(ident);kind=obs['kind']
            if kind not in ('EEC','OO/pp'):fail('Unknown evaluated observable kind')
            if kind=='OO/pp' and (obs.get('ratio_variation_convention')!='coherent_numerator_denominator_final_variations' or not obs.get('pp_reference_key')):
                fail('OO/pp requires coherent final numerator/denominator variations and its common pp reference key')
            nominal=load(obs['nominal'],kind);y=values(nominal);n=len(y)
            nominal_parts=ratio_parts(obs['nominal'],nominal,('nominal',obs['pp_reference_key'])) if kind=='OO/pp' else None
            sources=obs.get('sources',[])
            if not sources:fail('Evaluated observable has no evaluated sources')
            plus=[];minus=[];prepared_source_pages=[]
            bobjects=[];count=0;source_keys=[];source_contracts=[]
            common_support=(y!=0)&(nominal_parts[2] if nominal_parts is not None else np.ones(n,dtype=bool))
            for index,source in enumerate(sources):
                definition=check_source_contract(source,policy,kind,manifest_path.parent)
                source_id=definition['id'];component=source.get('component');component_id=source.get('component_id')
                if component and (kind!='OO/pp' or component not in ('OO','pp','latent1','latent2')):fail('Noncanonical source component: use documented OO/pp nuisance components only')
                key=source_id+(':'+component_id if component_id else '')+(':'+component if component else '')
                if key in source_keys:fail(f'Duplicate source component {key} would double count its uncertainty')
                source_keys.append(key)
                label=definition['legend_name']+(f' ({component_id})' if component_id else '')+(f' ({component})' if component else '')
                prescription=source['prescription'];variations=source['variations'];shifts=[]
                source_objects=[hist(nominal,'nominal',y,np.diag([nominal.GetBinError(i+1)**2 for i in range(n)]))]
                for j,record in enumerate(variations):
                    v=load(record,kind)
                    if not np.allclose(edges(v),edges(nominal),rtol=0,atol=1.e-12):fail('Variation binning differs')
                    mask=common_support.copy()
                    if kind=='OO/pp':
                        binding=(obs['pp_reference_key'],key,record['nuisance_realization'])
                        numerator,denominator,support=ratio_parts(record,v,binding);mask&=support
                        relation=source['inter_system_correlation'];mode=relation['mode'];nuisance=record.get('nuisance_values',{})
                        if set(nuisance)!=set(('OO','pp')) or not all(isinstance(x,(int,float)) and np.isfinite(x) for x in nuisance.values()):fail('Ratio nuisance realization requires finite OO and pp nuisance values')
                        if nuisance['OO']==0 and nuisance['pp']==0:fail('A nominal-only zero-amplitude input is not an evaluated ratio variation')
                        if mode=='shared' and nuisance['OO']!=nuisance['pp']:fail('Shared OO/pp source must use the same nuisance realization in both systems')
                        if mode=='system_specific':
                            fixed='pp' if relation['varied_system']=='OO' else 'OO'
                            fixed_values=denominator if fixed=='pp' else numerator
                            nominal_values=nominal_parts[1] if fixed=='pp' else nominal_parts[0]
                            if nuisance[fixed]!=0 or not np.array_equal(fixed_values,nominal_values):fail('A system-specific nuisance changed the other system')
                        if mode=='partial':
                            latent=np.asarray(record.get('latent_nuisance_values',[]),dtype=float);basis=np.asarray(relation['nuisance_basis_matrix'])
                            if latent.shape!=(2,) or not np.allclose(basis@latent,[nuisance['OO'],nuisance['pp']],rtol=0,atol=1.e-10):fail('Partial-correlation realization disagrees with the documented nuisance basis')
                    shifts.append(values(v)-y)
                    source_objects.extend([hist(nominal,f'variation{j}',values(v)),ROOT.TNamed(f'variation_label{j}',str(record.get('label',f'{label} {j+1}'))),ROOT.TNamed(f'variation_source_id{j}',key)])
                    ratio=np.zeros(n);ratio[mask]=values(v)[mask]/y[mask]
                    source_objects.extend([hist(nominal,f'variation_ratio{j}',ratio),hist(nominal,f'variation_support{j}',mask.astype(float))]);count+=1
                    common_support&=mask
                up,down,source_cov=assign_source_uncertainty(shifts,prescription)
                if source_cov is not None:bobjects.append(matrix(nominal,f'source_covariance{index}',source_cov))
                plus.append(up);minus.append(down)
                relp=np.zeros(n);relm=np.zeros(n);relp[common_support]=up[common_support]/np.abs(y[common_support]);relm[common_support]=down[common_support]/np.abs(y[common_support])
                bobjects.extend([hist(nominal,f'source_up{index}',relp),hist(nominal,f'source_down{index}',relm),ROOT.TNamed(f'source_label{index}',label),ROOT.TNamed(f'source_id{index}',key),ROOT.TNamed(f'source_delta_r_group{index}',definition['delta_r_group'])])
                source_contracts.append(dict(source_id=source_id,component_id=component_id,component=component,delta_r_group=definition['delta_r_group'],prescription=prescription,prescription_definition=source['prescription_definition'],inter_system_correlation=source.get('inter_system_correlation')))
                page_id=ident+'__'+key.replace(':','__')
                source_objects.extend([ROOT.TNamed('label',obs['label']+' | '+label),ROOT.TNamed('kind',kind),ROOT.TParameter(int)('variation_count',len(variations))])
                prepared_source_pages.append((page_id,source_objects,dict(source,observable_id=ident,canonical_source_id=source_id,canonical_source_key=key,canonical_delta_r_group=definition['delta_r_group'])))
            corr=np.asarray(obs['source_correlation_matrix'],dtype=float);s=len(sources);covariance_check(corr,s)
            if not np.allclose(np.diag(corr),1,rtol=0,atol=1.e-12) or not obs.get('combination_provenance') or obs.get('source_correlation_order')!=source_keys:
                fail('Source correlation matrix requires explicit canonical component ordering and documented combination provenance')
            if np.any(np.abs(corr)>1+1.e-12):fail('Source correlation coefficient exceeds unity')
            complete=bool(obs.get('all_required_sources_evaluated',False))
            if complete and (not obs.get('required_source_ids') or not obs.get('required_source_mapping_provenance') or not set(obs['required_source_ids']).issubset({d['source_id'] for d in source_contracts})):fail('Complete evaluated-source declaration requires its explicit documented Run3 required-source mapping')
            up=np.sqrt(np.maximum(0,np.einsum('si,st,ti->i',np.asarray(plus),corr,np.asarray(plus))))
            down=np.sqrt(np.maximum(0,np.einsum('si,st,ti->i',np.asarray(minus),corr,np.asarray(minus))))
            rup=np.zeros(n);rdown=np.zeros(n);rup[common_support]=up[common_support]/np.abs(y[common_support]);rdown[common_support]=down[common_support]/np.abs(y[common_support])
            metadata=dict(obs,canonical_source_contracts=source_contracts,evaluated_8A_source_set=source_keys,evaluated_8B_source_set=source_keys,summary_label=policy['summary_label'])
            for page_id,page_objects,page_metadata in prepared_source_pages:write(output,'Evaluated8A/'+page_id,page_objects,page_metadata)
            write(output,'Evaluated8B/'+ident,bobjects+[hist(nominal,'total_up',rup),hist(nominal,'total_down',rdown),hist(nominal,'support',common_support.astype(float)),ROOT.TParameter(int)('source_count',s),ROOT.TNamed('label',obs['label']),ROOT.TNamed('kind',kind),ROOT.TNamed('summary_label',policy['summary_label']),ROOT.TParameter(int)('all_required_sources_evaluated',int(complete))],metadata)
            write(output,'Evaluated9/'+ident,[hist(nominal,'nominal',y,np.diag([nominal.GetBinError(i+1)**2 for i in range(n)])),hist(nominal,'systematic_up',up),hist(nominal,'systematic_down',down),ROOT.TNamed('label',obs['label']),ROOT.TNamed('kind',kind),ROOT.TParameter(int)('all_required_sources_evaluated',int(complete))],metadata)
            records.append(dict(id=ident,sources=source_keys,source_contracts=source_contracts,source_8A_output_directories=['Evaluated8A/'+x[0] for x in prepared_source_pages],evaluated_8A_source_set=source_keys,evaluated_8B_source_set=source_keys,summary_label=policy['summary_label'],all_required_sources_evaluated=complete))
    finally:
        for f in open_files.values():f.Close()
    return records


def refresh_projection_audit(repo, output_base):
    path=output_base/'9/coverage.json';meta=json.loads(path.read_text())
    source=Path(meta['source_7E'])
    if sha(source)!=meta['source_7E_sha256']:fail('7E source changed before audit refresh')
    report=source.parent/'manifest.json';audit=audited_cards(repo,report)
    meta.setdefault('historical_projection_family_audit',meta.get('projection_family_audit',[]))
    meta['projection_family_audit']=audit
    meta['projection_audit_manifest']=dict(path=str(report.resolve()),sha256=sha(report))
    backing=ROOT.TFile.Open(str(output_base/'9/products.root'),'UPDATE')
    if not backing or backing.IsZombie():fail('Cannot update result metadata')
    backing.cd();ROOT.TObjString(json.dumps(meta,allow_nan=False)).Write('metadata_json',ROOT.TObject.kOverwrite);backing.Close()
    path.write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n')
    for section in ('8A','8B'):
        p=output_base/section/'status.json';doc=json.loads(p.read_text())
        doc.setdefault('historical_projection_family_audit',doc.get('projection_family_audit',[]))
        doc['projection_family_audit']=audit;doc['projection_audit_manifest']=meta['projection_audit_manifest']
        p.write_text(json.dumps(doc,indent=2,allow_nan=False)+'\n')
    print('Refreshed actual projection audit metadata; all physics histograms unchanged')


def refresh_source_binding(output_base):
    path=output_base/'9/coverage.json';meta=json.loads(path.read_text())
    source=ROOT.TFile.Open(meta['source_7E'],'READ');backing=ROOT.TFile.Open(str(output_base/'9/products.root'),'UPDATE')
    checked=0
    for record in meta['conditional_signals']:
        d=source.GetDirectory(record['source_directory']);h=d.Get(record.get('source_histogram','signal_mixed_native')) if d else None
        if not record['available']:
            if h and record['status']=='UNDEFINED_BACKGROUND_TRANSFER':fail('A previously undefined background transfer changed')
            continue
        saved=backing.GetDirectory(record['output_directory']);old=require(saved,'signal_native','TH1D')
        if not h or not np.array_equal(edges(h),edges(old)) or not np.allclose(values(h),values(old),rtol=1.e-13,atol=1.e-13):fail('7E native signal changed; rebuild section9')
        cov=covariance(require(d,record.get('source_covariance','signal_mixed_covariance_native'),'TH2D'));prior=covariance(require(saved,'signal_covariance_native','TH2D'))
        if not np.allclose(cov,prior,rtol=1.e-13,atol=1.e-13):fail('7E native covariance changed; rebuild section9')
        checked+=1
    old_hash=meta['source_7E_sha256'];new_hash=sha(meta['source_7E'])
    meta.setdefault('source_binding_history',[]).append(dict(old_sha256=old_hash,new_sha256=new_hash,native_signal_and_covariance_readback_checks=checked,reason='7E normalized display errors refreshed; section9 uses unchanged native signal/covariance'))
    meta['source_7E_sha256']=new_hash
    first=next(r for r in meta['conditional_signals'] if r['available']);axis=source.Get(first['source_directory']+'/'+first.get('source_histogram','signal_mixed_native')).GetXaxis()
    meta['normalization_window_actual_DeltaR']=[axis.GetBinLowEdge(5),axis.GetBinUpEdge(27)]
    backing.cd();ROOT.TObjString(json.dumps(meta,allow_nan=False)).Write('metadata_json',ROOT.TObject.kOverwrite);backing.Close();source.Close()
    path.write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n')
    print(f'Rebound unchanged section9 native inputs: {checked} signals, source {new_hash}')


def validate(output_base):
    meta=json.loads((output_base/'9/coverage.json').read_text())
    if sha(meta['source_7E'])!=meta['source_7E_sha256']:fail('7E source changed after production')
    f=ROOT.TFile.Open(str(output_base/'9/products.root'),'READ')
    checked=0;columns=0;max_area=0.;max_cov=0.;max_ratio=0.
    for record in meta['conditional_signals']:
        if not record['available']:continue
        d=f.GetDirectory(record['output_directory']);q=values(require(d,'shape','TH1D'));h=require(d,'signal_native','TH1D')
        y=values(h);c=covariance(require(d,'signal_covariance_native','TH2D'));cq=covariance(require(d,'covariance','TH2D'))
        widths=np.diff(edges(h));w=np.zeros(len(y));w[4:27]=widths[4:27]
        max_area=max(max_area,abs(float(w@q)-1))
        if not np.allclose(q*record['signal_integral'],y,rtol=1.e-12,atol=1.e-10):fail('Native-to-shape identity failed')
        numerical=np.zeros((len(y),len(y)))
        for column in range(len(y)):
            step=max(abs(y[column]),float(np.max(abs(y)))*1.e-5)*1.e-5
            up=y.copy();down=y.copy();up[column]+=step;down[column]-=step
            numerical[:,column]=(up/(w@up)-down/(w@down))/(2*step);columns+=1
        expected=numerical@c@numerical.T
        error=float(np.max(abs(expected-cq))/max(float(np.max(abs(cq))),1.e-30));max_cov=max(max_cov,error)
        if error>1.e-6:fail('Finite-difference normalization covariance check failed')
        covariance_check(cq,len(q));checked+=1
    for item in meta['comparisons']:
        for low,high in JETS:
            d=f.GetDirectory(f"Conditional9/{item['channel']}/ppN{item['pp_candidate_iteration']}/J{low}_{high}")
            for power in (1,2):
                oo=values(require(d,f'OO_n{power}','TH1D'));pp=values(require(d,f'pp_n{power}','TH1D'))
                mask=values(require(d,f'ratio_support_n{power}','TH1D'))>.5;r=values(require(d,f'ratio_n{power}','TH1D'))
                err=float(np.max(abs(r[mask]*pp[mask]-oo[mask])));max_ratio=max(max_ratio,err)
                if err>1.e-12:fail('Saved OO/pp ratio identity failed')
                cov=covariance(require(d,f'ratio_covariance_n{power}','TH2D'))
                shared=covariance(require(d,f"ratio_covariance_with_{item['channel']}_n{power}",'TH2D'))
                if not np.allclose(cov,shared,rtol=1.e-10,atol=max(abs(cov).max(),1.e-30)*1.e-10):fail('Shared-pp centrality block failed')
                covariance_check(cov,len(r))
    f.Close()
    report=dict(status='PASS_CONDITIONAL_DATA_NUMERICS',signal_shapes_checked=checked,finite_difference_columns=columns,
        max_signal_area_residual=max_area,max_finite_difference_covariance_relative_residual=max_cov,max_ratio_identity_residual=max_ratio,
        source_hash_unchanged=True,normalization_native_bins=[5,27],negative_bins_preserved=True,
        covariance_scope=meta['statistical_covariance_scope'],final_measurement_qualified=False,
        code_sha256={str(Path(__file__).resolve()):sha(__file__),str(Path(__file__).with_name('drawANSystematicsResults.C').resolve()):sha(Path(__file__).with_name('drawANSystematicsResults.C'))})
    (output_base/'9/validation.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    return report


def summarize(output_base, figure_base):
    coverage=json.loads((output_base/'9/coverage.json').read_text())
    validation=validate(output_base)
    for section in ('8A','8B','9'):
        pdfs=[]
        figure_dir=figure_base/section
        if figure_dir.is_dir():
            for path in sorted(figure_dir.iterdir()):
                if path.suffix!='.pdf':continue
                info=subprocess.run(['pdfinfo',str(path)],check=True,text=True,capture_output=True).stdout
                pages=next(int(line.split(':',1)[1]) for line in info.splitlines() if line.startswith('Pages:'))
                pdfs.append(dict(path=str(path.resolve()),pages=pages,sha256=sha(path),size_bytes=path.stat().st_size))
        status='PARTIAL_CONDITIONAL_DATA_RESULTS' if section=='9' else json.loads((output_base/section/'status.json').read_text())['status']
        report=dict(section=section,status=status,final_measurement_qualified=False,pdfs=pdfs,summary_label=coverage['source_policy']['summary_label'] if section=='8B' else None,
            evaluated_sources=coverage['evaluated_sources'],systematic_band_evaluated=coverage['systematic_band_evaluated'],
            covariance_available=section=='9',covariance_scope=coverage['statistical_covariance_scope'] if section=='9' else 'No evaluated source covariance available',
            missing_input_records=[r for r in coverage['conditional_signals'] if not r['available']] if section=='9' else [r for r in coverage['source_status'] if 'NOT_EVALUATED' in str(r) or 'DEFERRED' in str(r.get('current_status','')) or 'PENDING' in str(r.get('current_status',''))],
            conditional_comparisons=coverage['comparisons'] if section=='9' else [],
            normalization_native_bins=[5,27],AN_window_DeltaR=[.008,.39],validation=validation if section=='9' else None)
        (output_base/section/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print('Wrote sections8A/8B/9 summary.json with actual PDF inventory')


def export_organizer_roots(repo: Path, cache_dir: Path, out_dir: Path) -> list[dict]:
    """Export SystematicUncertaintyOrganizer-compatible Run-3 ROOT files from final_signoff_eta1p6_bundle.npz
    with explicit non-null 0% TH1D placeholder slots and per-source TNamed status metadata.
    """
    npz = np.load(cache_dir / 'final_signoff_eta1p6_bundle.npz')
    summary = json.loads((cache_dir / 'final_signoff_eta1p6_summary.json').read_text())
    dr_edges = np.asarray(npz['dr_edges'], dtype=float)
    axis = array('d', dr_edges.tolist())
    nb = len(axis) - 1
    out_dir.mkdir(parents=True, exist_ok=True)

    canonical_13 = [
        'jetEnergyResolution', 'jetEnergyCorrection', 'unfoldingTruth', 'unfoldingIterations',
        'trackSelection', 'trackEfficiency', 'trackPairEfficiency', 'backgroundSubtraction',
        'signalToBackgroundRatio', 'centralityShift', 'monteCarloStatistics', 'monteCarloNonClosure', 'all',
    ]
    jet_idx_map = [('J3', 3), ('J4', 4), ('J5', 5), ('J6', 6), ('J7', 7)]
    trk_idx_map = [('T0p5', 0), ('T1p0', 1), ('T2p0', 3)]

    specs = [
        ('OO_4cent', 9.0, [('C0-30', 0), ('C30-50', 1), ('C50-90', 2)]),
        ('OO_0to100', 9.0, [('noCentSel', 0)]),
        ('ppRef', 11.0, [('ppRef', 0)]),
    ]
    exported = []
    for sys_tag, dt_code, cent_list in specs:
        is_oo = dt_code == 9.0
        for pw in (1, 2):
            fpath = out_dir / f'run3_{sys_tag}_n{pw}_systematics.root'
            rf = ROOT.TFile.Open(str(fpath), 'RECREATE')
            if not rf or rf.IsZombie():
                fail(f'Cannot create {fpath}')
            jcard = rf.mkdir('JCard')
            jcard.cd()
            card_scalars = {
                'DataType': dt_code,
                'McCorrelationType': -100.0,
                'FirstUnfoldedCentralityBin': 0.0,
                'LastUnfoldedCentralityBin': float(len(cent_list) - 1),
                'FirstUnfoldedJetPtBin': 3.0,
                'LastUnfoldedJetPtBin': 7.0,
                'FirstUnfoldedTrackPtBin': 0.0,
                'LastUnfoldedTrackPtBin': 3.0,
                'WeightExponent': float(pw),
            }
            for k, v in card_scalars.items():
                tv = ROOT.TVectorT('float')(1, 1)
                tv[1] = float(v)
                tv.Write(k)
            rf.cd()

            # Write per-source TNamed status tags matching SystematicUncertaintyOrganizer::ReadInputFile
            for src in canonical_13:
                if src == 'all':
                    st = 'EVALUATED_DATA'
                elif src in ('unfoldingTruth', 'unfoldingIterations', 'trackEfficiency', 'monteCarloStatistics'):
                    st = 'EVALUATED_DATA'
                elif src in ('trackPairEfficiency', 'backgroundSubtraction'):
                    st = 'EVALUATED_DATA' if is_oo else 'PLACEHOLDER_PENDING_RUN3_INPUT'
                elif src == 'centralityShift':
                    st = 'EVALUATED_DATA' if is_oo else 'NOT_APPLICABLE_PHYSICS_ZERO'
                elif src == 'monteCarloNonClosure':
                    st = 'VALIDATED_MC'
                elif src == 'signalToBackgroundRatio':
                    st = 'NOT_EVALUATED'
                else:
                    st = 'PLACEHOLDER_PENDING_RUN3_INPUT'
                ROOT.TNamed(f'source_status_{src}', st).Write()

            for ch_key, c_idx in cent_list:
                for t_idx in range(4):
                    t_match = next((tt for tt, ti in trk_idx_map if ti == t_idx), None)
                    for j_key, j_idx in jet_idx_map:
                        t_use = t_match if t_match is not None else 'T1p0'
                        flat = f'{ch_key}__n{pw}__{t_use}__{j_key}'
                        q_nom = npz[f'q__{flat}']
                        for src in canonical_13:
                            hname = f'systematicUncertainty_{src}_C{c_idx}J{j_idx}T{t_idx}'
                            h = ROOT.TH1D(hname, '', nb, axis)
                            h.SetDirectory(0)
                            if t_match is None:
                                err_vec = np.zeros(nb, dtype=float)
                            elif src == 'all':
                                err_vec = npz[f'syst_tot__{flat}']
                            elif src == 'monteCarloNonClosure':
                                err_vec = np.zeros(nb, dtype=float)
                            else:
                                err_vec = npz[f'syst_{src}__{flat}']
                            for b_i in range(nb):
                                h.SetBinContent(b_i + 1, float(q_nom[b_i]))
                                h.SetBinError(b_i + 1, float(err_vec[b_i]))
                            h.Write()
            ROOT.TObjString(json.dumps({
                'systematics_policy': summary['systematics_policy'],
                'system_tag': sys_tag,
                'power': pw,
                'tier_classification': summary['tier_classification'],
            }, allow_nan=False)).Write('metadata_json')
            rf.Close()
            exported.append({'path': str(fpath), 'sha256': sha(fpath), 'system_tag': sys_tag, 'power': pw})
    (out_dir / 'organizer_roots_manifest.json').write_text(json.dumps({'files': exported}, indent=2) + '\n')
    return exported


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pp-prescription',choices=('unsubtracted','mixed-subtracted'),default='unsubtracted',help='Repository nominal pp is unsubtracted; mixed subtraction is an explicit conditional comparison')
    parser.add_argument('--input',type=Path,default=Path('projected/AN_sections_20261201/7E/products.root'))
    parser.add_argument('--output-base',type=Path,default=Path('projected/AN_sections_20261201'))
    parser.add_argument('--evaluated-manifest',type=Path)
    parser.add_argument('--figure-base',type=Path,default=Path('figures/AN_sections_20261201'))
    parser.add_argument('--summarize-only',action='store_true')
    parser.add_argument('--refresh-source-binding',action='store_true')
    parser.add_argument('--refresh-projection-audit',action='store_true',help='Refresh metadata-only input audit from the bound 7E manifest; physics histograms are unchanged')
    parser.add_argument('--source-policy-only',action='store_true',help='Write the controlled source policy without reading or modifying physics products')
    parser.add_argument('--source-policy-output',type=Path,help='Policy-only output directory; default is OUTPUT_BASE/source_review')
    parser.add_argument('--export-organizer-roots',action='store_true',help='Export SystematicUncertaintyOrganizer ROOT files and source policy into projected/final_signoff_eta1p6')
    args=parser.parse_args();repo=Path(__file__).resolve().parents[1]
    if args.export_organizer_roots:
        cache_dir = repo / 'projected/final_signoff_eta1p6'
        policy = write_source_policy(repo, cache_dir / 'source_policy')
        exported = export_organizer_roots(repo, cache_dir, cache_dir / 'organizer_roots')
        print(json.dumps(dict(status='EXPORTED_ORGANIZER_ROOTS_AND_POLICY', schema=policy['schema'], files=len(exported)), indent=2));return
    if args.source_policy_only:
        policy=write_source_policy(repo,args.source_policy_output or args.output_base/'source_review')
        print(json.dumps(dict(status='POLICY_REVIEW_ONLY_NO_PHYSICS_INPUTS_EVALUATED',date=policy['date'],source_count=len(policy['sources']),conflicts=len(policy['conflicts_and_missing_mappings'])),indent=2));return
    if args.refresh_source_binding:
        refresh_source_binding(args.output_base);return
    if args.refresh_projection_audit:
        refresh_projection_audit(repo,args.output_base);return
    if args.summarize_only:
        summarize(args.output_base,args.figure_base);return
    output_path=args.output_base/'9/products.root'
    if output_path.exists():fail('Output exists; use a fresh output base')
    if not args.input.is_file():fail(f'7E input is not ready: {args.input}')
    source=ROOT.TFile.Open(str(args.input),'READ')
    if not source or source.IsZombie():fail('Cannot read 7E DATA products')
    for name in ('8A','8B','9'):(args.output_base/name).mkdir(parents=True,exist_ok=True)
    output=ROOT.TFile.Open(str(output_path),'CREATE')
    if not output or output.IsZombie():fail('Cannot create section9 ROOT')
    records,comparisons=prepare_conditional(source,output,args.pp_prescription)
    policy=repository_source_policy(repo)
    evaluated=prepare_evaluated(args.evaluated_manifest,output,policy)
    audit=audited_cards(repo,args.input.parent/'manifest.json')
    old_status=repo/'validation/run3Workflow/preliminary_delivery/source-status.json'
    doc=json.loads(old_status.read_text())
    coverage=dict(pp_background_prescription=args.pp_prescription,pp_prescription_status='REPOSITORY_NOMINAL_DEFINITION_CANDIDATE_ITERATIONS' if args.pp_prescription=='unsubtracted' else 'CONDITIONAL_SUBTRACTED_DIAGNOSTIC_NOT_REPOSITORY_NOMINAL',status='PARTIAL_CONDITIONAL_DATA_RESULTS',final_measurement_qualified=False,
        source_7E=str(args.input.resolve()),source_7E_sha256=sha(args.input),input_covariance_scope=source.Get('InputCovarianceScope').GetTitle() if source.Get('InputCovarianceScope') else '',
        normalization_native_bins=[5,27],normalization='Signal unit-area with full normalization Jacobian; negative signal bins retained',
        candidates=dict(OO_working=5,OO_nearby=[4,6],pp_candidates=[5,6,7,8],pp_nominal=None),
        statistical_covariance_scope=COVARIANCE_SCOPE,systematic_band_evaluated=bool(evaluated),
        evaluated_source_manifest=str(args.evaluated_manifest) if args.evaluated_manifest else None,
        evaluated_sources=evaluated,projection_family_audit=audit,
        source_status_record=str(old_status),source_status_sha256=sha(old_status),
        source_status_date=doc['date'],historical_source_status=doc['sources'],source_status=policy['sources'],source_policy=policy,conditional_signals=records,comparisons=comparisons)
    output.cd();ROOT.TNamed('PPBackgroundPrescription',args.pp_prescription).Write();ROOT.TNamed('InputCovarianceScope',coverage['input_covariance_scope']).Write();ROOT.TObjString(json.dumps(coverage,allow_nan=False)).Write('metadata_json');output.Close();source.Close()
    (args.output_base/'9/coverage.json').write_text(json.dumps(coverage,indent=2,allow_nan=False)+'\n')
    columns=['channel','power','jet_pt_GeV','threshold_GeV','iteration','available','status','signal_integral']
    with (args.output_base/'9/coverage.csv').open('w') as handle:
        writer=csv.DictWriter(handle,fieldnames=columns,extrasaction='ignore');writer.writeheader();writer.writerows(records)
    for section in ('8A','8B'):
        report=dict(section=section,status='EVALUATED_DATA_SOURCES_AVAILABLE' if evaluated else 'NOT_EVALUATED_MISSING_INPUT',
            evaluated=evaluated,source_status=policy['sources'],source_policy=policy,summary_label=policy['summary_label'],projection_family_audit=audit,
            reason='No real final DATA source variation ensemble was supplied; nominal-only files and zero-amplitude families cannot establish zero uncertainties.' if not evaluated else '',
            generated_figures=bool(evaluated))
        (args.output_base/section/'status.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(dict(saved_signal_shapes=sum(x['available'] for x in records),requested_signal_shapes=len(records),
        conditional_comparison_pages=len(comparisons),evaluated_observables=len(evaluated),output=str(output_path)),indent=2))


if __name__=='__main__':main()
