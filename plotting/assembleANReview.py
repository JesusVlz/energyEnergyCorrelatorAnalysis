#!/usr/bin/env python3
"""Assemble the available AN-section plots and an explicit physics-input audit.

This does not turn diagnostic factors, missing MC closure, or absent DATA
variations into a completed measurement. Run after the section producers.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess

REPO=Path(__file__).resolve().parents[1]
PRODUCT=REPO/'projected/AN_sections_20261201'
FIGURES=REPO/'figures/AN_sections_20261201'
SECTIONS=(
 ('7D','DATA refolding','projected/DATA_refolding_7D_20261201/validation.json'),
 ('7E','Background adjustment and signal extraction','projected/AN_sections_20261201/7E/summary.json'),
 ('7F','Full-analysis MC closure and OO/pp closure','projected/AN_sections_20261201/7F/status.json'),
 ('8A','Effects of systematic variations on DATA','projected/AN_sections_20261201/8A/summary.json'),
 ('8B','Evaluated systematic uncertainties.','projected/AN_sections_20261201/8B/summary.json'),
 ('9','Corrected DATA distributions and OO/pp','projected/AN_sections_20261201/9/summary.json'),
)


def need(ok,why):
 if not ok:raise RuntimeError(why)


def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as stream:
  for block in iter(lambda:stream.read(4*1024*1024),b''):h.update(block)
 return h.hexdigest()


def pdf_pages(path):
 info=subprocess.check_output(['pdfinfo',str(path)],text=True)
 return int(next(line.split(':',1)[1] for line in info.splitlines() if line.startswith('Pages:')))


def document(path):
 path=Path(path);need(path.is_file(),'Missing section report: '+str(path))
 return json.loads(path.read_text())


def collect(overrides):
 result=[];papers=[]
 for section,title,relative in SECTIONS:
  path=Path(overrides.get(section,REPO/relative));path=path if path.is_absolute() else REPO/path;doc=document(path)
  refs=[doc['combined_review']] if section=='7D' else doc.get('pdfs',[])
  validated=[]
  for item in refs:
   target=Path(item['path']);target=target if target.is_absolute() else REPO/target
   need(target.is_file(),'Missing recorded PDF: '+str(target))
   digest=sha(target);pages=pdf_pages(target)
   need(digest==item['sha256'],'PDF changed after validation: '+str(target))
   need(pages==item['pages'],'Recorded PDF page count differs: '+str(target))
   entry=dict(path=str(target),sha256=digest,pages=pages,section=section)
   validated.append(entry);papers.append(entry)
  result.append(dict(section=section,title=title,status=doc['status'],report=str(path),report_sha256=sha(path),pdfs=validated,
   final_measurement_qualified=doc.get('final_measurement_qualified',False),
   review_status_label=doc.get('review_status_label'),review_note=doc.get('review_note')))
 return result,papers


def cover(path,sections,page_count):
 import ROOT
 ROOT.gROOT.SetBatch(True)
 canvas=ROOT.TCanvas('AN_coverage','',1500,1050);canvas.SetMargin(0,0,0,0)
 keep=[]
 def label(x,y,text,size=.022,font=42,color=1):
  item=ROOT.TLatex();item.SetNDC();item.SetTextFont(font);item.SetTextSize(size);item.SetTextColor(color);item.DrawLatex(x,y,text);keep.append(item)
 label(.04,.952,'CMS',.032,62);label(.13,.952,'Work in progress',.024,52);label(.81,.952,'5.36 TeV',.025)
 label(.04,.893,'OO/pp EEC: AN-based section review',.036,62)
 label(.04,.850,'AN2023_081_v13 | n = 1, 2 | OO 0#font[122]{-}30%, 30#font[122]{-}50%, 50#font[122]{-}90% and pp',.023)
 label(.04,.808,f'{page_count} physics-plot pages follow. The collection contains conditional diagnostics.',.023,62,ROOT.kOrange+7)
 descriptions={
  '7D':('Produced: DATA refolding', 'OO: working N=5 (4,6); pp: candidate N=5#font[122]{-}8; full scan N=1#font[122]{-}20.'),
  '7E':('Partial: DATA evidence and supported signals', 'Numeric factors remain diagnostic; unsupported cells are explicit; full-chain adjustment validation pending.'),
  '7F':('Processing required: reconstructed-track OO A/B inputs found', 'OO: 817 files, 99.668M events; current merge state in audit. pp controls lack the matched nominal A/B chain.'),
  '8A':('Pending: evaluated final DATA variations', 'Repository source IDs retained; tracking and selection variations deferred under the agreed scope.'),
  '8B':('Pending: evaluated sources and combination', 'Same evaluated sources as 8A; no zero placeholders or assumed OO/pp source correlations.'),
  '9':('Conditional: supported OO and pp candidates', 'OO signal with unsubtracted pp baseline and separate mixed-subtraction comparison; no final total band.'),
 }
 y=.737
 for item in sections:
  section=item['section'];status,note=descriptions[section]
  status=item.get('review_status_label') or status;note=item.get('review_note') or note
  label(.04,y,section,.027,62);label(.115,y,item['title'],.026,62)
  label(.115,y-.035,status,.021,62,ROOT.kGreen+2 if section=='7D' else ROOT.kOrange+7)
  label(.115,y-.064,note,.018)
  y-=.108
 label(.04,.069,'Final OO/pp results require evaluated background factors, full-chain MC closure and systematic sources.',.021,62)
 label(.04,.034,'Result shapes: 0.00732 < #Deltar < 0.39765 (native AN bins). 7E decomposition uses its common inclusive normalization.',.018)
 canvas.Print(str(path))


def write_readme(report):
 lines=['# AN-based OO/pp EEC section review','',
  f"[Open the updated assembled review](../../figures/AN_sections_20261201/{Path(report['review_pdf']['path']).name}).",'',
  'The requested sequence is implemented as plotting consumers and the supported plots are produced. '
  'The physics collection is **partial**: missing background support, unqualified full-chain MC closure, missing matched pp full-chain MC and evaluated DATA variations prevent a final measurement.','',
  '| Section | Current status | Validated plot pages | Detail |','| --- | --- | ---: | --- |']
 for item in report['sections']:
  relative=os.path.relpath(item['report'],PRODUCT)
  lines.append(f"| {item['section']} — {item['title']} | {item['status']} | {sum(p['pages'] for p in item['pdfs'])} | [Report]({relative}) |")
 lines += ['',
  '7D retains OO working N=5 with 4/6 and pp candidates 5–8; counts apply to all jet-pT bins of a response. '
  'The new 7E and conditional9 plots use track threshold 2 GeV. Section9 separates the repository unsubtracted pp definition from mixed-subtraction diagnostics. Higher-threshold post-unfolding background transfers have not been derived.', '',
  '7E shows measured background-shape dependence, total/background fits, peak matching and inferred momentum shifts, '
  'conditional factor values, the three requested curves, and mixed/perpendicular signal comparisons where both factors exist. '
  'Undefined factors remain absent. Numeric WARNING factors are not promoted to evaluated corrections.', '',
  '7F requires genuine A/B reconstructed-track MC with the nominal single-track/pair corrections and '
  'matching same-validation-fold particle-level references after the applicable unfolding, subtraction and normalization. '
  'The reviewed OO A/B reconstructed-track samples and matched GenGen references cover 817 files (99.668M raw events). '
  'The selective nominal merger preserves all native EEC/background pairings, inclusive covariance and provenance. '
  'The current processing state, exact fold exposures and recovery receipt are pinned in the 7F audit. Where available, the full-statistics conditional MC adjustment tests appear in 7E, with independent numerical readback and separate MC-derived versus DATA-transferred factors. These tests do not establish final closure or an uncertainty assignment. '
  'Matched reconstructed-track, response and particle-level populations are required in each direction. '
  'The repository nominal pp result is unsubtracted, so pp closure needs a compatible reconstructed-track leg and an inclusive generator reference. '
  'Mixed/perpendicular backgrounds are required for the OO signal and for any separately labeled pp subtraction comparison. '
  'The supplied pp campaign includes partial folded response/reference coverage; its reviewed pair-on RecoReco control is unsplit and capped at160 GeV. '
  'A new current-source pp reconstructed-track qualification is recorded in the pp production plan; one complete source is a software/resource control before matched multi-source processing. Its GenGen subevent labels lie in underflow; OO regular-S0 selection must not be copied to pp. '
  'Generator-track migration scans and unsplit GenGen background comparisons cannot replace full-chain closure. '
  '[The 7F schema and audit](7F/README.md) specify the missing constituents.', '',
  '8A/8B need real final varied DATA EECs and coherent OO/pp variations, their source prescriptions, and the documented source correlations. '
  'The earlier eec-outputs/OODATA and ppDATA directories are empty. The authoritative merged DATA are the supplied eoscms files, whose URLs are the original projection origins. '
  'Their variation-family status is explicitly NOT_EVALUATED; zero tracking amplitude does not establish an evaluated zero uncertainty. '
  'Use the repository canonical source identifiers, grouping and prescriptions. Single-track efficiency, track selection and residual pair-efficiency variations remain deferred. '
  'Residual MC nonclosure requires a completed 7F assessment and an explicit assignment. '
  'Missing sources are not zero uncertainties. Owner-deferred sources retain that status.', '',
  '9 contains supported conditional central-OO/pp comparisons using both the repository unsubtracted pp definition and a separately labeled mixed-subtraction diagnostic, with limited statistical covariance. '
  'It cannot supply all three OO centralities or the requested evaluated systematic band. '
  'Raw backgrounds, common normalization, conditional factors and iteration choices remain traceable.', '',
  'The original November30 products were preserved. The removed 160 Jussi remakes remain removed; '
  'fresh DATA diagnostics use an explicit threshold-resolved covariance convention and preserve the historical projections and plots.', '',
  'The [new input review](source_review/mc_inputs.json), [DATA inventory](source_review/data_outputs_inventory.json), '
  '[latest merged DATA](source_review/latest_data_inputs.json), [pp MC audit](source_review/pp_mc_inputs.json), '
  '[systematic-source policy](source_review/systematic_source_policy.md) and [selective-merge proof](source_review/selective_nominal_merge_plan.json) record the current evidence. '
  'Native inclusive covariance cannot replace background joint covariance or S0 truth covariance. '
  'The OO MC frozen binary confirms that each stored threshold slice is already cumulative; the legacy manager sums these slices again. '
  'Fresh diagnostics select a single threshold slice explicitly. DATA producer lineage remains unverified, so this is a documented conditional covariance convention. '
  'The current nominal DATA EEC contents/errors/axes are directly compared against historical projections before reuse.', '',
  'Source entry points:', '',
  '- [7D preparation](../../plotting/produceDataRefoldingAN.py) and [ROOT macro](../../plotting/drawDataRefoldingAN.C).',
  '- [7E preparation](../../plotting/produceANBackgroundSignal.py) and [ROOT macro](../../plotting/drawANBackgroundSignal.C).',
  '- [7F consumer](../../plotting/produceANFullClosure.py) and [ROOT macro](../../plotting/drawANFullClosure.C).',
  '- [Nominal MC reducer](../../condor/mergeANFullchainNominal.py), [projector driver](../../plotting/prepareANFullchainMC.py) and [inclusive MC unfolding adapter](../../plotting/unfoldANFullchainMC.C).',
  '- [MC peak-factor derivation](../../plotting/deriveANMCBackgroundFactors.py) and [conditional MC adjustment assessment](../../plotting/produceANMCBackgroundValidation.py).',
  '- [8A/8B/9 consumer](../../plotting/produceANSystematicsResults.py) and [ROOT macro](../../plotting/drawANSystematicsResults.C).',
  '- [Independent MC arithmetic and covariance validator](../../validation/run3Workflow/validateANMCBackgroundControlsIndependent.py).',
 '- [Gated full-statistics review extension](../../plotting/extendANReviewWithFullMC.py) and [review assembler](../../plotting/assembleANReview.py).', '',
  f"The exact PDF inventory, source hashes, section reports and missing-input status are in [{report['manifest_name']}]({report['manifest_name']}).", '']
 mc_section=next(x for x in report['sections']if x['section']=='7E')
 mc_document=document(mc_section['report'])
 if mc_document.get('N5_descriptive_RMS'):
  rms=document(mc_document['N5_descriptive_RMS']['path'])['mc-derived']
  by_method={x['method']:x for x in rms['method_groups']}
  mixed=by_method['mixed'];perp=by_method['perpendicular']
  context=('The full-statistics OO controls depend strongly on the background method. At N=5, '
   f"mixed-cone RMS increases in {mixed['increased_RMS']} of {mixed['paired_RMS_available']} comparable cases; "
   f"perpendicular-cone RMS decreases in {perp['reduced_RMS']} of {perp['paired_RMS_available']}. "
   'These are central-value distances, without a significance or uncertainty assignment. '
   'Low-jet-pT n=2 controls include nonpositive signal normalizations and large ratio excursions. '
   'Generator weighting, missing joint covariance and matched pp closure still limit qualification.')
  lines += ['',context,'']
 (PRODUCT/'README.md').write_text('\n'.join(lines))


def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--audit-only',action='store_true')
 parser.add_argument('--section-reports',type=Path,help='JSON mapping section IDs to fresh validated reports')
 parser.add_argument('--review-stem',default='AN_review',help='Fresh PDF basename; earlier reviews are preserved')
 args=parser.parse_args()
 need(args.review_stem and all(c.isalnum() or c in '_-' for c in args.review_stem),'Unsafe review basename')
 PRODUCT.mkdir(parents=True,exist_ok=True);FIGURES.mkdir(parents=True,exist_ok=True)
 overrides=json.loads(args.section_reports.read_text()) if args.section_reports else {}
 need(set(overrides).issubset({x[0]for x in SECTIONS}),'Unknown section override')
 sections,papers=collect(overrides)
 report=dict(status='PARTIAL_PHYSICS_INPUTS_REQUIRED',final_measurement_qualified=False,
  reference_pdf='/eos/user/j/jvelazqu/HIN/Plan/AN2023_081_v13.pdf',
  sections=sections,pdf_inventory=papers,physics_plot_pages=sum(p['pages'] for p in papers),
  policy={'OO_working_iteration':5,'OO_nearby':[4,6],'pp_candidates':[5,6,7,8],'pp_nominal':None,
   'one_iteration_per_response_across_jet_bins':True,'final_result_systematic_band_evaluated':False},
  code_sha256={str(REPO/'plotting'/name):sha(REPO/'plotting'/name) for name in ['assembleANReview.py','produceANBackgroundSignal.py','drawANBackgroundSignal.C','produceANFullClosure.py','drawANFullClosure.C','produceANSystematicsResults.py','drawANSystematicsResults.C','prepareANLatestData.py','prepareANFullchainUnfolding.py','prepareANFullchainMC.py','projectANFullchainMC.C','unfoldANFullchainMC.C','produceANMCBackgroundValidation.py','drawANMCBackgroundValidation.C','deriveANMCBackgroundFactors.py','extendANReviewWithFullMC.py'] if (REPO/'plotting'/name).is_file()})
 report['code_sha256'][str(REPO/'condor/mergeANFullchainNominal.py')]=sha(REPO/'condor/mergeANFullchainNominal.py')
 validator=REPO/'validation/run3Workflow/validateANMCBackgroundControlsIndependent.py'
 if validator.is_file():report['code_sha256'][str(validator)]=sha(validator)
 evidence_names=('mc_inputs.json','data_outputs_inventory.json','systematic_source_policy.json','systematic_policy_software_checks.json','systematic_status_binding_validation.json','selective_nominal_merge_plan.json','nominal_merge_smoke_independent_projection_validation.json','projection_native_reference.json','projection_smoke.json','projection_s0_covariance.json','projection_reduced_compatibility.json','covariance_threshold_review.json','mc_unfolding_adapter_smoke.json','mc_unfolding_guard_checks.json','OO_response_fold_manifest.json','latest_data_result_validation.json','memory_lifetime_v2/memory_stress.json','latest_data_inputs.json','pp_mc_inputs.json','pp_fullchain_requirements.json','pp_production_plan_20261201.json','background_factor_support_review_20261201.json','mc_factor_derivation_smoke.json','mc_background_validation_smoke.json','mc_background_control_smoke_independent_readback.json','full_statistics_readiness_guard.json','latest_data_pair_usage_20261201.json','mc_background_full_statistics_independent_readback.json','mc_background_covariance_cancellation_diagnostic.json','mc_background_shared_covariance_software_checks.json','mc_background_covariance_reassessment_value_continuity.json','full_statistics_processing_evidence_20261201_v2.json','pp_full_source_smoke_20261201_v2/submission_receipt.json','pp_full_source_smoke_20261201_v2/collection_execution.json')
 report['source_review_evidence']={name:{'path':str(PRODUCT/'source_review'/name),'sha256':sha(PRODUCT/'source_review'/name)} for name in evidence_names if (PRODUCT/'source_review'/name).is_file()}
 report['manifest_name']='review_manifest.json' if args.review_stem=='AN_review' else args.review_stem+'.manifest.json'
 if not args.audit_only:
  target=FIGURES/(args.review_stem+'.pdf');index=FIGURES/(args.review_stem+'_index.pdf')
  need(not target.exists() and not index.exists(),'Choose fresh review outputs; existing review is preserved')
  cover(index,sections,report['physics_plot_pages'])
  subprocess.run(['pdfunite',str(index),*[p['path'] for p in papers],str(target)],check=True)
  count=pdf_pages(target);need(count==report['physics_plot_pages']+1,'Combined review page mismatch')
  report['review_pdf']=dict(path=str(target),pages=count,sha256=sha(target))
 report_path=PRODUCT/('review_audit.json' if args.audit_only else report['manifest_name'])
 report_path.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
 if not args.audit_only:
  write_readme(report)
  (PRODUCT/'current_review.json').write_text(json.dumps({'manifest':str(report_path),'manifest_sha256':sha(report_path),'review_pdf':report['review_pdf']},indent=2)+'\n')
 print(json.dumps({'status':report['status'],'physics_plot_pages':report['physics_plot_pages'],'review':report.get('review_pdf')},indent=2))


if __name__=='__main__':main()
