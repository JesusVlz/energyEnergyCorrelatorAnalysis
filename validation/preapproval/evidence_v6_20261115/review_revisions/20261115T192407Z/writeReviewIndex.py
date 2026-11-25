#!/usr/bin/env python3
"""Render an evidence index from frozen manifests/receipts; no physics computation."""
import csv,datetime,hashlib,html,json,re,shutil,subprocess
from collections import Counter
from pathlib import Path
REPO=Path(__file__).resolve().parents[2]
E=REPO/'validation/preapproval/evidence_v6_20261115'
AFS=Path('/afs/cern.ch/user/j/jvelazqu/condor/production')
TAGS=('PreapprovalV6_20261115_v4','PreapprovalV6_20261115_pairs_v5')
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(name,value):(E/name).write_text(json.dumps(value,indent=2)+'\n')
def table(name,rows):
 with (E/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def main():
 now=datetime.datetime.now(datetime.timezone.utc).isoformat();campaigns=[];products=[];jobs=[];configs=[];auxiliary=[]
 for tag in TAGS:
  root=AFS/tag;m=json.loads((root/'manifest.json').read_text());state=json.loads((root/'v6_submissions.json').read_text());status=json.loads((root/'status_latest.json').read_text())
  receipt_counts=Counter();valid=set()
  for c in m['configurations']:
   records=[]
   for phase in ('pilot','production'):
    for rpath in (Path(m['output_root'])/c['sample']/c['id']/phase).glob('job*.run.json'):
     r=json.loads(rpath.read_text())
     if r.get('status')!='PASS':continue
     receipt_counts[phase]+=1;valid.add((c['id'],phase,r['shard']))
     record=dict(campaign=tag,config=c['id'],family=c['family'],phase=phase,shard=r['shard'],receipt=str(rpath),receipt_sha256=digest(rpath),processed_expected=r['processed_expected'],qualification='NOT_PHYSICS_QUALIFIED',artifacts=r['artifacts'])
     products.append(record);records.append(record)
   configs.append(dict(campaign=tag,config=c['id'],family=c['family'],sample=c['sample'],producer=c['producer'],submit_enabled=c['submit_enabled'] and c['family'] not in m.get('superseded_families',[]),production_jobs=c['job_count'],pilot_validated=any(r['phase']=='pilot' for r in records),production_validated=sum(r['phase']=='production' for r in records),production_block=m.get('production_blocks',{}).get(c['id'],''),configuration_status=c['status']))
  for logical,r in state['jobs'].items():
   current='OUTPUT_VALIDATED' if (r['card_id'],r['phase'],r['shard']) in valid else status['jobs'].get(logical,'SEE_SCHEDULER_LOG')
   if isinstance(current,dict):current=current['status']
   cluster=r.get('cluster');log=next(iter(root.glob('*/*/logs/jobs.%s.log'%cluster)),None)
   if log and current!='OUTPUT_VALIDATED':
    text=log.read_text();match=re.findall(r'Normal termination \(return value (\d+)\)',text)
    if match:current='FAILED' if int(match[-1]) else 'COMPLETED_WITHOUT_ACCEPTED_RECEIPT'
   jobs.append(dict(campaign=tag,logical=logical,cluster=cluster,proc=r.get('proc'),state=current,attempt=r['attempt'],prior_attempts=len(r.get('previous_attempts',[])),scheduler_log=str(log or '')))
   for previous in r.get('previous_attempts',[]):
    oldcluster=previous.get('cluster');oldlog=next(iter(root.glob('*/*/logs/jobs.%s.log'%oldcluster)),None)
    oldstate='SUPERSEDED_ATTEMPT'
    if oldlog:
     matches=re.findall(r'Normal termination \(return value (\d+)\)',oldlog.read_text())
     if matches:oldstate='FAILED' if int(matches[-1]) else 'COMPLETED_SUPERSEDED_ATTEMPT'
    jobs.append(dict(campaign=tag,logical=logical,cluster=oldcluster,proc=previous.get('proc'),state=oldstate,attempt=previous['attempt'],prior_attempts=0,scheduler_log=str(oldlog or '')))
  for aux in sorted(root.glob('*_pilot_*')):
   if not (aux/'submission.json').exists():continue
   submission=json.loads((aux/'submission.json').read_text());am=json.loads((aux/'manifest.json').read_text())
   match=re.search(r'(\d+)\.(\d+)',submission.get('stdout',''));kind='scan' if aux.name.startswith('response_scan') else 'count'
   receipt_path=Path(am['output_root'])/(kind+'_receipt.json');receipt=json.loads(receipt_path.read_text()) if receipt_path.exists() else None
   bundle=Path(am['output_root'])/('scan_results.tar.gz' if kind=='scan' else 'count_results.tar.gz')
   # Native scan publication uses a distinct fixed bundle basename.
   if kind=='scan':bundle=Path(am['output_root'])/'scan_results.tar.gz'
   if receipt and not bundle.exists():
    candidates=[x for x in Path(am['output_root']).glob('*.tar.gz') if x.stat().st_size==receipt['artifact_bytes']]
    if len(candidates)==1:bundle=candidates[0]
   verified=bool(receipt and bundle.exists() and bundle.stat().st_size==receipt['artifact_bytes'] and digest(bundle)==receipt['artifact_sha256'])
   if receipt and not verified:raise ValueError('Auxiliary result digest mismatch: '+str(aux))
   record=dict(campaign=tag,stage=aux.name,control_path=str(aux),payload_sha256=am.get('payload_sha256',am.get('archive_sha256')),submission=submission,receipt_path=str(receipt_path),receipt=receipt,artifact_path=str(bundle) if verified else None,artifact_verified=verified,qualification='NOT_PHYSICS_QUALIFIED')
   auxiliary.append(record)
   log=next(iter((aux/'logs').glob(kind+'.*.log')),None)
   jobs.append(dict(campaign=tag,logical=aux.name,cluster=int(match[1]) if match else None,proc=int(match[2]) if match else None,state=receipt['status'] if receipt else 'SUBMITTED_RESULT_PENDING',attempt=aux.name,prior_attempts=0,scheduler_log=str(log or '')))

  campaigns.append(dict(tag=tag,afs=str(root),output_root=m['output_root'],archive_sha256=m['archive_sha256'],manifest_sha256=digest(root/'manifest.json'),max_active_jobs=m['max_active_jobs'],source_head=m['git_commit'],requested_resources={'cpus':1,'memory_MB':8000,'disk_MB':24000,'flavour':'workday'},observed_initial_worker_allocation={'cpus':3,'memory_MB':9000,'disk_KiB':24576000},receipt_counts=dict(receipt_counts),controller_counts=dict(Counter(v if isinstance(v,str) else v['status'] for v in status['jobs'].values())),declared_files={k:len(v['inputs']) for k,v in m['samples'].items()},pilot_events_per_file=1000,production_events_per_file=0,control_revisions=m.get('control_revision_notes',[])))
 save('auxiliary_jobs.json',dict(as_of_utc=now,jobs=auxiliary));save('campaign_status.json',dict(as_of_utc=now,campaigns=campaigns,global_worker_budget=12,status_is_snapshot=True));save('product_manifest.json',dict(as_of_utc=now,products=products));table('jobs.csv',jobs);table('configuration_readiness.csv',configs)
 scopes=['OO_integrated','OO_0_30','OO_30_50','OO_50_90','pp_inclusive'];bins=[(10,20),(20,30),(30,40),(40,80),(80,120),(120,160)];coverage=[]
 for scope in scopes:
  for lo,hi in bins:
   qa=E/'qa_pilots'/(scope+'_jetEta_%d_%d.png'%(lo,hi))
   coverage.append(dict(stage='Jet QA eta',scope=scope,jet_low=lo,jet_high=hi,power='independent',status='PILOT_FIGURE' if qa.exists() else 'EMPTY_PILOT_BIN',artifact=str(qa.relative_to(E)) if qa.exists() else 'qa_pilots/'+scope+'_numerical.root',qualification='NOT_QUALIFIED'))
   for power in (1,2):
    for stage in ('Tracking/pair closure','OO background closure','Jet-pT unfolding','Full-chain closure'):
     state='BLOCKED_FULL_COVERAGE_AND_QUALIFICATION'
     if stage=='OO background closure' and scope.startswith('pp'):state='EXCLUDED_BY_SCOPE'
     elif stage=='Jet-pT unfolding':state='SCAN_PILOT_BLOCKED_TRAINING_SUPPORT'
     elif stage=='Full-chain closure':state='BLOCKED_PAIR_MAP_UNFOLDING_AND_CHAIN_VALIDATION'
     coverage.append(dict(stage=stage,scope=scope,jet_low=lo,jet_high=hi,power=power,status=state,artifact='scan_pilot_result/channel_status.csv' if stage=='Jet-pT unfolding' else '',qualification='NOT_QUALIFIED'))
 table('reporting_coverage.csv',coverage)
 systematics=[dict(source=s,configured=c,produced=p,uncertainty_ready='NO',remaining_gate=g) for s,c,p,g in [
  ('Tracking Nominal/Loose/Tight','YES','Native export/validation pilots','Complete matched-statistics closure and reviewed payload applicability'),
  ('Residual pair efficiency','v6 32-angle bins; track edge6; all11 jet bins','Nominal count/holdout diagnostic pilot is separately tracked','Independent correction qualification; finite-map uncertainty; supported low-pT calibration'),
  ('Jet ID and acceptance','System-specific ID plus TrackMax; whole-event veto','QA plots and explicit event denominators','pp complete forests require constituent counts; acceptance variation study pending'),
  ('JEC / JES / JER','MC L2Relative only; pp L1 OFF','Configured stages audited','Matched JES/JER campaign deferred; native migration is not JES/JER qualification'),
  ('OO background estimator','All-cones G0/B1, physical HIJING donor matching','Native pilots; no extracted-signal closure verdict','Complete compatible origin/cone statistics, subtraction adjustment and covariance'),
  ('Unfolding regularization/prior/statistics','Actual RooUnfold runtime and both fold directions; 1..20 scan','Scan driver executed; stopped at held-out support gate','Complete response statistics, six-bin support, iteration criterion, prior/refold/bottom-line/toy tests'),
  ('Lower truth guard / sample filtering','Truth5, reco10 baseline; upper support retained','Native11/352 and boundaries verified','Source filter/2GeV constituent retention audit; guard sufficiency and low-pT qualification'),
  ('Covariance','Native within-jet second moments; six reporting bins','352x352 serialization and inputs checked','Joint event/donor/training cross covariance and complete uncertainty propagation')]]
 table('systematic_readiness.csv',systematics)
 source_files=['src/EECAnalyzer.cxx','src/Run3JetQA.h','src/ConfigurationCard.cxx','cards/build_r4_catalog.py','cards/preapproval_v6.py','condor/prepareOOMC.py','condor/prepareRun3MC.py','condor/manageRun3MC.py','condor/runRun3MCJob.sh','condor/run3_mc_worker.py','condor/mergeRun3MC.py','condor/prepareRun3MCMerges.py','condor/merge_root.py','condor/test_merge_root.py','plotting/plotRun3JetQA.C','plotting/Run3ResponsePlotTools.h','validation/run3Pairs/export_forest.py','validation/run3Pairs/prepare_inputs.py','validation/run3Pairs/pair_counts.py','validation/run3Pairs/batch_pairs.py','validation/run3Pairs/batch_worker.py','validation/run3Pairs/batch_plot.py','validation/run3Pairs/plot_closure.py','validation/run3Pairs/test_batch_plot.py','validation/run3Unfolding/batch/response_worker.py','validation/run3Unfolding/project_response.py','validation/run3Unfolding/run3_study.py','validation/run3Unfolding/study_root.py','validation/run3Unfolding/study_math.py']
 source_files+= [str(p.relative_to(REPO)) for p in (REPO/'validation/preapproval').iterdir() if p.is_file()]
 save('current_source_identity.json',dict(as_of_utc=now,warning='Current downstream source includes changes after the immutable native archives; do not equate this with either producer payload.',files={name:digest(REPO/name) for name in sorted(set(source_files))}))
 report=f'''Preapproval v6 evidence snapshot: {now}

Files changed and next executable commands for each task are listed in task_files_and_commands.json; executed_commands.txt links exact commands and frozen logs. Jet QA is the first review item. Open review_index.html for plots and numerical files.
No result in this package is physics-qualified. No measured data were unfolded.

Task 1 / 1A / 1B: The existing checkout, local changes, AFS baseline, source capacity and available inputs were audited. The explicit catalog contains 68 card definitions plus two B0 aliases. There are 44 executable configurations, six P1 shared-export aliases and 18 map-blocked V2/F1 templates. The extended profile uses exact jet edges 5,10,20,30,40,80,120,160,200,300,500,5020; reco minimum10 and truth minimum5. Eleven native jet bins map to352 EEC bins; the legacy ten-bin320-bin fixture still passes. Old40GeV-reco products are historical and were not relabeled.

OO integrated is the native selected population with output activity axis[-1,100]. It is not certified physical0-100 or0-90. Physical source activity remains available for weighting, correction lookup and donor matching. Split reporting is0-30,30-50,50-90. pp uses its inclusive sentinel. In the first OO QA pilot the tested-event denominator is1990, including11 events outside the three reported split ranges; the numerical ROOT file retains the full physical-activity counters.

Task 2: Final-selected WTA jet eta/phi, independent and cumulative cut spectra, active calibration stages, detector occupancy before/after the whole-event veto, the actual veto map and event-denominator tables were produced for all five scopes. The74 PNG/PDF QA figures and five numerical ROOT files are pilot diagnostics. OO80-120 and120-160 are empty in these pilots and are recorded as empty. Full-input OO QA shards exist. pp full-input QA/response processing exposed indeterminate Jet ID because the input forest lacks jtPfCM/jtPfNM including HF constituents; the selection was preserved and affected production is blocked.

Task 3: All six system/WP common-reco/gen export pilots passed after adding the missing PairExportFile/Namespace string metadata. The original failed attempts are retained. OO full-input pair export proceeds. The existing n=0 count algorithm now has an opt-in v6 profile with the actual32-angle reference schema and6GeV track edge; old coarse counts are not interpolated. A separate receipt-bound reuse mode avoids rerunning the forests for counts. Count retry9718520 completed OO and pp Nominal diagnostics. Physical raw/train/holdout counts are2000/968/956 for OO (1924 selected), and2000/852/843 for pp (1695 selected). There are60 absolute-only PNG/PDF panels plus numerical closure ROOT files. Count/holdout pilot status is in the auxiliary job records; no qualified map exists. Normalized-shape closure is blocked because the required native32-angle grid contains neither exact0.008 nor0.4 normalization boundaries. The retry preserves absolute diagnostics from the existing algorithm and does not interpolate or change the interval. Candidate V2 may run only as a distinctly labeled bounded independent validation once a compatible candidate payload exists; large corrected V2 and F1 remain qualification-gated. Two candidate ROOT containers now preserve supported cells and NaN/masks elsewhere. In OO, zero jet-dependent cells pass the pilot support threshold (67 jet-independent cells do); pp has881 supported jet-dependent and673 supported jet-independent cells. These sparse maps are not qualified and were not applied in V2/F1. Pilot candidate tables cannot certify full coverage or train/application independence for the eventual full chain.

Task 4: G0 mode3 supplies generator-primary all-cone OO references, with B0 aliases. B1 mode1 remains a separate bridge. The native pilots and per-power products are indexed; complete raw coverage, verified embedded signal/origin composition, compatible cone/origin comparison, normalized background-estimator and extracted-signal closure remain pending. There is no pp mixing or background-subtraction campaign.

Task 5: U0 mode1, MatchJets0, mask147, pairOFF, MinTrack2 produces real deterministic physical-event A/B folds. Both n1/n2 products and exact driver keys are indexed in response_pilots/channels.json. The ten channels passed the existing driver preflight in LCG_107/ROOT6.34.02 with real RooUnfold. Condor9718498 ran the scan driver; every channel stopped before a solver result because held-out measured bins lacked training support. No candidate iteration, unfolded result or closure verdict was invented. The response-input plots distinguish ordinary11-bin jet migration from the352-bin EEC response. Complete OO response statistics are pending; pp complete production also needs compatible forest inputs. Embedding-source independence and lower-truth-guard sufficiency remain unproven.

Task 6: reporting_coverage.csv retains every requested activity/bin/power cell, systematic_readiness.csv distinguishes configuration from uncertainty readiness, and product_manifest.json binds actual artifact paths and hashes. Full-chain closure requires qualified maps, supported unfolding, OO background adjustment and normalization; it has not been established. Matched-jet JES/JER remains deferred. Stored native covariance represents within-jet second moments, not full event/donor/training covariance.

Operational identity: see campaign_status.json for both complete archive SHA256 values, control revisions, actual receipts, declared333OO/999pp files, resources and the shared12-worker budget (six slots per producer campaign, auxiliary jobs count inside those limits). Production MaxEventsPerFile=0; pilots explicitly use1000 per file. jobs.csv records actual scheduler IDs, including failed earlier attempts and auxiliary diagnostics. auxiliary_jobs.json binds scan/count payload hashes, receipts and verified result archives. Current source hashes are separate from producer archives. No Git reset, clean, stash, branch change, commit or push was performed.

Validation: historical137-card catalog check; native11/352 and historical10/320 booking/boundaries/covariance tests; final-selection eta/phi and event-veto counter fixtures; native export string round trip;8v6 admission tests;5ROOT merge tests (including invariant veto-map preservation);8Condor tests;9pair preparation tests;20pair-count tests;5batch-pair tests;40study-math tests; existing pair-plot batch/direct equivalence across104 histograms/graphs and new explicit shape-blocker rejection checks; successful native pilots, ROOT projections and actual driver preflight. The physical-ledger merge audit also passed on one real60000-event production shard, split30001/29999 between A/B; this does not establish whole-campaign coverage. Frozen build/test logs are in each AFS campaign; later regression logs and runtime identity are in this evidence directory. Tests establish software behavior, not physics closure.

References: the user-provided v6 plan/card definitions and available AN2023_081_v13.pdf were used. The named preapproval2023-06-29 PDF and review attachment package were not found; no claim is made to have read them. Preserve the initial audit files for the original dirty-state evidence.

Next executable steps are recorded in next_commands.sh. Its submit-ready commands refill bounded slots; they are not a background scheduler. No automatic controller was left running. Complete-only merge preparation returns PENDING until every frozen shard has an accepted receipt. Pair-count candidates and unfolding support gates require explicit review before later consumer preparation.
'''
 (E/'task_report.txt').write_text(report)
 commands='''#!/bin/bash
# Run from the existing checkout. Every submission remains gated and bounded.
set -euo pipefail
/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_v4/campaign.sh status
/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_pairs_v5/campaign.sh status
/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_v4/campaign.sh submit-ready
/afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_pairs_v5/campaign.sh submit-ready
# Once complete coverage exists, choose a fresh merge name:
# python3 condor/prepareRun3MCMerges.py --production-root /afs/cern.ch/user/j/jvelazqu/condor/production/PreapprovalV6_20261115_v4 --name complete_v6_02
# After checking current state, regenerate this read-only evidence index:
python3 validation/preapproval/writeReviewIndex.py
'''
 (E/'next_commands.sh').write_text(commands)
 parts=['<!doctype html><meta charset="utf-8"><title>Preapproval v6 evidence</title><style>body{font:16px sans-serif;max-width:1100px;margin:30px auto}table{border-collapse:collapse;width:100%}td,th{padding:8px;border:1px solid #ccc;text-align:left}img{width:46%;margin:1%}small{color:#444}</style>', '<h1>Preapproval v6 review</h1><p>Snapshot '+html.escape(now)+'. Pilot diagnostics; no physics qualification.</p>','<p><a href="task_report.txt">Task report</a> · <a href="campaign_status.json">Campaign identities/status</a> · <a href="jobs.csv">Actual job ledger</a> · <a href="auxiliary_jobs.json">Auxiliary scan/count receipts</a> · <a href="product_manifest.json">Product hashes</a> · <a href="reporting_coverage.csv">Every requested reporting cell</a> · <a href="systematic_readiness.csv">Systematic readiness</a> · <a href="task_files_and_commands.json">Files and next command per task</a> · <a href="executed_commands.txt">Executed commands</a> · <a href="derived_products.json">Derived artifact hashes</a> · <a href="next_commands.sh">Next commands</a></p>','<h2>Jet QA</h2><p>Weighted final-selected WTA eta. Empty bins remain in numerical files; detector-veto coordinates are separate.</p>']
 for scope in scopes:
  parts.append('<h3>'+scope+'</h3><p><a href="qa_pilots/'+scope+'_numerical.root">Numerical ROOT</a> · <a href="qa_pilots/'+scope+'_veto_events.csv">Veto event denominator</a></p>')
  for suffix in ('jetEta_10_20','selection_cumulative','veto_occupancy_before','applied_veto_map'):
   f='qa_pilots/'+scope+'_'+suffix+'.png'
   if (E/f).exists():parts.append('<a href="'+f+'"><img src="'+f+'" loading="lazy"></a>')
 parts+=['<h2>Tracking/pair correction</h2><p>Native exports exist; count/holdout pilot is separately recorded. A compatible candidate can enter bounded independent V2 diagnostics; corrected production and F1 require qualified applicable maps. Normalized-shape closure is blocked by absent exact normalization edges. No map has been promoted. <a href="pair_count_pilot_result/receipt.json">Count receipt</a> · <a href="pair_count_pilot_result/OO/support_and_closure.json">OO support and diagnostic plots</a> · <a href="pair_count_pilot_result/pp/support_and_closure.json">pp support and diagnostic plots</a> · <a href="pair_count_pilot_result/OO/closure.root">OO numerical ROOT</a> · <a href="pair_count_pilot_result/pp/closure.root">pp numerical ROOT</a></p>','<a href="pair_count_pilot_result/OO/OO_R04_4_1_MB.png"><img src="pair_count_pilot_result/OO/OO_R04_4_1_MB.png" loading="lazy"></a><a href="pair_count_pilot_result/pp/pp_R04_4_1_ppRef.png"><img src="pair_count_pilot_result/pp/pp_R04_4_1_ppRef.png" loading="lazy"></a><h2>OO background closure</h2><p>Generator-primary and bridge inputs are being produced. Extracted-signal closure remains pending. pp background studies are excluded.</p>','<h2>Jet-pT unfolding</h2><p><a href="response_pilots/channels.json">Ten channels, exact keys and both fold directions</a> · <a href="scan_pilot_result/receipt.json">Actual Condor scan result</a>. All pilot channels failed the held-out training-support gate before an unfolded result.</p>']
 for scope in scopes:
  f='response_pilots/figures/'+scope+'_n1/eecResponse.png';j='response_pilots/figures/'+scope+'_n1/nativeJetResponse.png'
  if (E/f).exists():parts.append('<h3>'+scope+' n=1 response inputs</h3><a href="'+j+'"><img src="'+j+'" loading="lazy"></a><a href="'+f+'"><img src="'+f+'" loading="lazy"></a>')
 parts+=['<h2>Full-chain readiness</h2><p>Qualified pair maps, supported unfolding and OO background adjustment are still required. Full shared-event and training covariance is unavailable. Every unqualified cell remains visible in the CSV tables.</p>']
 (E/'review_index.html').write_text('\n'.join(parts))
 print(json.dumps(dict(as_of_utc=now,products=len(products),current_jobs=len(jobs),coverage_cells=len(coverage),campaigns=[dict(tag=c['tag'],receipts=c['receipt_counts']) for c in campaigns])))
if __name__=='__main__':main()
