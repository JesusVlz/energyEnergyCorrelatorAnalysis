#!/usr/bin/env python3
"""Gated, publish-once review extension. No physics production, audit or job actions.

Run ONLY after root approves the complete execution and an independent PASS proof.
The proof is supplied with its reviewed SHA256. --assemble additionally invokes
only the existing assembler after creating validated fresh section overrides.
"""
import argparse,collections,hashlib,json,subprocess,tempfile
from pathlib import Path

DEFAULT_REPO=Path('/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis')
ROLES=('collect','project','unfold_T2','unfold_T2.5','unfold_T3','derive_MC_K','assess_data-transfer','assess_mc-derived')


def need(ok,message):
    if not ok:raise ValueError(message)


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb')as f:
        for b in iter(lambda:f.read(4*1024**2),b''):h.update(b)
    return h.hexdigest()


def load(path):return json.loads(Path(path).read_text())
def ref(path):return dict(path=str(Path(path).resolve()),sha256=sha(path))
def save(path,data):
    need(not Path(path).exists(),'Fresh JSON target required: '+str(path))
    Path(path).write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


def pages(path):
    text=subprocess.check_output(['pdfinfo',str(path)],text=True)
    return int(next(s.split(':',1)[1]for s in text.splitlines()if s.startswith('Pages:')))


def resolve(repo,path):
    p=Path(path)
    return p if p.is_absolute()else repo/p


def pdfcheck(repo,row,want=None):
    p=resolve(repo,row['path']);n=pages(p)
    need(sha(p)==row['sha256']and(want is None or n==want),'PDF identity/page mismatch: '+str(p))
    if 'pages'in row:need(n==row['pages'],'Recorded PDF page count differs')
    return dict(path=str(p),sha256=row['sha256'],pages=n)


def descriptive(report):
    groups={};details=[]
    for r in report['records']:
        if r['iteration']!=5:continue
        need(r['source_files']==817,'Partial MC record in full review')
        key=(report['factor_scope'],tuple(r['centrality']),r['training_fold'],r['validation_fold'])
        g=groups.setdefault(key,dict(factor_scope=key[0],factor_origin=report['factor_origin'],centrality=list(key[1]),
            training_fold=key[2],validation_fold=key[3],records=0,numeric_K=0,undefined_K=0,
            before_RMS_available=0,after_RMS_available=0,paired_RMS_available=0,reduced_RMS=0,increased_RMS=0,unchanged_RMS=0,
            numeric_K_without_after_shape=0))
        g['records']+=1;numeric=r['K']is not None;g['numeric_K'if numeric else'undefined_K']+=1
        metric=r['shape_distance_diagnostic'];before=metric.get('before',{}).get('rms_ratio_residual');after=metric.get('after',{}).get('rms_ratio_residual')
        g['before_RMS_available']+=before is not None;g['after_RMS_available']+=after is not None
        g['numeric_K_without_after_shape']+=numeric and not r['after_shape_available']
        if before is not None and after is not None:
            g['paired_RMS_available']+=1;g['reduced_RMS'if after<before else'increased_RMS'if after>before else'unchanged_RMS']+=1
        details.append(dict(centrality=r['centrality'],power=r['power'],training_fold=r['training_fold'],validation_fold=r['validation_fold'],
            method=r['method'],jet=r['jet'],K=r['K'],K_status=r['K_status'],before_RMS=before,after_RMS=after,
            delta_RMS=None if before is None or after is None else after-before))
    need(len(details)==72 and len(groups)==6,'Expected72 N5 records in six centrality/fold groups')
    methods=[]
    for method in ('mixed','perpendicular'):
        rows=[r for r in details if r['method']==method]
        paired=[r for r in rows if r['before_RMS']is not None and r['after_RMS']is not None]
        factors=[r['K']for r in rows if r['K']is not None]
        methods.append(dict(method=method,records=len(rows),numeric_K=len(factors),undefined_K=len(rows)-len(factors),
            paired_RMS_available=len(paired),reduced_RMS=sum(r['after_RMS']<r['before_RMS']for r in paired),
            increased_RMS=sum(r['after_RMS']>r['before_RMS']for r in paired),
            K_range=[min(factors),max(factors)]if factors else None,
            before_RMS_range_among_paired_cases=[min(r['before_RMS']for r in paired),max(r['before_RMS']for r in paired)]if paired else None,
            after_RMS_range_among_paired_cases=[min(r['after_RMS']for r in paired),max(r['after_RMS']for r in paired)]if paired else None))
    return dict(scope='Descriptive central-value RMS only; no significance or uncertainty assignment',
                groups=list(groups.values()),method_groups=methods,records=details)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--repo',type=Path,default=DEFAULT_REPO)
    p.add_argument('--independent-proof',type=Path,required=True);p.add_argument('--independent-proof-sha256',required=True)
    p.add_argument('--assemble',action='store_true');p.add_argument('--plan',type=Path);p.add_argument('--execution',type=Path)
    a=p.parse_args();repo=a.repo.resolve();product=repo/'projected/AN_sections_20261201'
    planpath=resolve(repo,a.plan)if a.plan else product/'7F/full_statistics_processing_plan_20261201_v3.json'
    executionpath=resolve(repo,a.execution)if a.execution else product/'7F/processing_execution_20261201_v6.json'
    plan=load(planpath);execution=load(executionpath)
    need(execution['status']=='COMPLETED_CONDITIONAL_MC_ASSESSMENTS','Full execution is not complete; no review outputs created')
    need(execution['plan']['sha256']==sha(planpath),'Execution plan binding differs')
    need([s['role']for s in plan['steps']]==list(ROLES),'Unexpected full-stage plan')
    stages=execution['stages'];need(len(stages)==8,'Require all eight executed stages')
    for s,want in zip(stages,plan['steps']):
        need(s['role']==want['role']and s['command']==want['command']and s['status']=='COMPLETE'and s['exit_code']==0,'Incomplete/mismatched full stage')
    need(sha(a.independent_proof)==a.independent_proof_sha256,'Independent proof changed')
    proof=load(a.independent_proof)
    need(str(proof.get('status','')).startswith('PASS'),'Independent full proof has not passed')
    need(proof.get('full_statistics') is True and proof.get('plan_sha256')==sha(planpath) and proof.get('execution_sha256')==sha(executionpath),
         'Independent proof must bind this full-statistics plan and completed execution')
    # Root supplies the exact independently reviewed proof/hash; it remains a separate artifact.
    bindings={};docs={}
    for s in plan['steps']:
        cmd=s['command'];folder=resolve(repo,cmd[cmd.index('--output')+1]);role=s['role']
        report=folder if role=='collect'else folder/('projection_report.json'if role=='project'else'unfolding_report.json'if role.startswith('unfold_')else'factors.json'if role=='derive_MC_K'else'report.json')
        docs[role]=load(report);bindings[role]=ref(report)
    need(proof.get('report_sha256')=={role:item['sha256']for role,item in bindings.items()},'Independent proof must bind all eight exact full report hashes')
    need(docs['collect']['scope']=='FULL_STATISTICS_RAW_MC'and len(docs['collect']['records'])==4 and all(r['source_files']==817 for r in docs['collect']['records']),'Not full817 source products')
    need(docs['project']['status']=='COMPLETE_NATIVE_MC_PROJECTION_CORRECTIONS_PENDING'and len(docs['project']['products'])==8,'Native projection incomplete')
    for role in('unfold_T2','unfold_T2.5','unfold_T3'):
        d=docs[role];need(d['status']=='COMPLETE_RECEIPT_BOUND_INCLUSIVE_MC_UNFOLDING'and d['scope']=='FULL_STATISTICS_INCLUSIVE_UNFOLDING_ONLY'and len(d['jobs'])==12,'Unfolding full coverage incomplete')
    need(docs['derive_MC_K']['status']=='CONDITIONAL_MC_DERIVED_ADJUSTMENT_FACTORS'and docs['derive_MC_K']['full_statistics'],'Full MC factors missing')
    for role,scope in(('assess_data-transfer','data-transfer'),('assess_mc-derived','mc-derived')):
        d=docs[role];need(d['factor_scope']==scope and d['full_statistics']and not d['final_full_chain_qualified']and len(d['records'])==216,'Assessment scope/coverage differs')
        need(d['rendering']['status']=='COMPLETE_CONDITIONAL_DIAGNOSTIC_RENDERING'and d['iterations']==[4,5,6]and d['working_iteration']==5,'Conditional MC rendering/iteration order incomplete')
    mappingpath=product/'latest_DATA/section_reports.json';mapping=load(mappingpath);oldpath=resolve(repo,mapping['7E']);old=load(oldpath)
    oldpdfs=[pdfcheck(repo,r)for r in old['pdfs']];need(sum(r['pages']for r in oldpdfs)==36,'Expected36 previous 7E pages')
    mc=docs['assess_mc-derived'];sources=sorted(mc['rendering']['PDFs'],key=lambda r:r['path']);need(len(sources)==12,'Expected12 MC-derived PDFs')
    need(len({r['path']for r in sources})==12,'Repeated MC-derived PDF')
    expected={f'MCDerivedK_BackgroundAdjustment_OO_C{c[0]}-{c[1]}_n{w}_train{t}_validate{v}.pdf'for c in((0,30),(30,50),(50,90))for w in(1,2)for t,v in(('A','B'),('B','A'))}
    need({Path(r['path']).name for r in sources}==expected,'MC-derived PDF physical channel coverage differs')
    checked=[pdfcheck(repo,r,6)for r in sources]
    transfer=[pdfcheck(repo,r,6)for r in docs['assess_data-transfer']['rendering']['PDFs']]
    need(len(transfer)==12 and sum(r['pages']for r in transfer)==72,'Expected72 separate DATA-transfer supplement pages')
    outdir=product/'latest_DATA_MC_controls_20261201_v3';figure=repo/'figures/AN_sections_20261201/MC_controls_20261201_v3/MC_derived_background_N5_review.pdf'
    need(not outdir.exists()and not figure.exists(),'Fresh review-extension targets required')
    stem='AN_review_latest_DATA_MC_controls'
    need(all(not(repo/'figures/AN_sections_20261201'/name).exists()for name in(f'{stem}.pdf',f'{stem}_index.pdf')) and not(product/f'{stem}.manifest.json').exists(),'Fresh assembled-review stem required')
    # All prerequisite gates and source PDF checks finish before publication begins.
    outdir.mkdir();figure.parent.mkdir(parents=True,exist_ok=True);selected=[]
    with tempfile.TemporaryDirectory(prefix='AN_MC_N5_review_')as tmp:
        pieces=[]
        for i,row in enumerate(checked):
            pattern=str(Path(tmp)/f'source{i:02}_page%d.pdf')
            subprocess.run(['pdfseparate','-f','3','-l','4',row['path'],pattern],check=True)
            for page in(3,4):
                pieces.append(str(Path(tmp)/f'source{i:02}_page{page}.pdf'))
                selected.append(dict(output_page_1based=len(pieces),source_path=row['path'],source_sha256=row['sha256'],source_page_1based=page,source_page_index_0based=page-1,iteration=5))
        subprocess.run(['pdfunite',*pieces,str(figure)],check=True)
    need(pages(figure)==24,'Combined MC N5 review must have24 pages')
    selection=dict(status='CONDITIONAL_FULL_STATISTICS_MC_DERIVED_N5_PAGES',pdf=dict(**ref(figure),pages=24),source_pages=selected,
        plan=ref(planpath),execution=ref(executionpath),independent_proof=ref(a.independent_proof),full_reports=bindings,final_measurement_qualified=False)
    save(outdir/'MC_N5_page_selection.json',selection)
    rms={scope:descriptive(docs['assess_'+scope])for scope in('mc-derived','data-transfer')};save(outdir/'N5_descriptive_RMS.json',rms)
    pending=['Final full-chain7F and OO/pp closure qualification remain false; matched pp closure production is separate.',
        'Conditional MC method test does not qualify a DATA correction or assign residual nonclosure uncertainty.',
        'Frozen MC generator-weight policy remains unresolved; final weighted-spectrum qualification is false.',
        'n1-derived shifts shared withn2, background-shape assumption and missing joint/response covariances require evaluation.',
        'Unsupported factors remain undefined; evaluated DATA systematic inputs remain pending.']
    summary=dict(old);summary.update(status='PARTIAL_DATA_AND_FULL_STATISTICS_CONDITIONAL_OO_MC_METHOD_CONTROLS',pages=60,pdfs=oldpdfs+[dict(**ref(figure),pages=24,scope='CONDITIONAL_MC_METHOD_TEST_N5')],
        final_measurement_qualified=False,review_status_label='Partial: DATA diagnostics and full-statistics OO MC controls',
        review_note='36 DATA/generator-control pages +24 MC-derived N=5 pages; conditional method test, final closure and uncertainties pending.',
        original_summary=ref(oldpath),full_MC_processing_reports=bindings,MC_N5_page_manifest=ref(outdir/'MC_N5_page_selection.json'),
        N5_descriptive_RMS=ref(outdir/'N5_descriptive_RMS.json'),previous_MC_adjustment_validation=old.get('MC_adjustment_validation'),
        MC_adjustment_validation=dict(available=True,scope='Conditional full-statistics OO MC-derived before/after method test',report=bindings['assess_mc-derived'],final_full_chain_qualified=False,residual_nonclosure_assigned=False),
        missing_MC_inputs=pending,pending=pending,DATA_transfer_supplement=dict(pdfs=transfer,pages=72,report=bindings['assess_data-transfer'],included_in_master=False))
    save(outdir/'7E_summary.json',summary)
    statuspath=resolve(repo,mapping['7F']);status=dict(load(statuspath));status.update(status='FULL_STATISTICS_OO_CONDITIONAL_MC_CONTROLS_FULL_CLOSURE_PENDING',pdfs=[],
        final_measurement_qualified=False,review_status_label='OO full statistics processed; conditional MC method controls produced',
        review_note='817 files,99.668M events; reciprocal OO controls available. Final full-chain and matched pp closure remain unqualified.',
        original_status=ref(statuspath),full_processing_reports=bindings,execution=ref(executionpath),independent_full_proof=ref(a.independent_proof),pending=pending)
    save(outdir/'7F_summary.json',status)
    mapping['7E']=str(outdir/'7E_summary.json');mapping['7F']=str(outdir/'7F_summary.json');save(outdir/'section_reports.json',mapping)
    command=['bash','validation/run3Workflow/offline_runtime.sh','python3','plotting/assembleANReview.py','--section-reports',str(outdir/'section_reports.json'),'--review-stem',stem]
    save(outdir/'extension_manifest.json',dict(status='PREPARED_CONDITIONAL_REVIEW_EXTENSION',helper=ref(__file__),section_reports=ref(outdir/'section_reports.json'),
        source_section_reports=ref(mappingpath),plan=ref(planpath),execution=ref(executionpath),independent_proof=ref(a.independent_proof),full_processing_reports=bindings,
        expected_master_pages=93,page_accounting=dict(cover=1,section7D=24,section7E=60,sections8A8B9=8,section7F=0),assembler_command=command,pending=pending,final_measurement_qualified=False))
    if a.assemble:
        subprocess.run(command,cwd=repo,check=True);need(pages(repo/'figures/AN_sections_20261201'/f'{stem}.pdf')==93,'Expected93-page final review')
    print(json.dumps(dict(status='ASSEMBLED'if a.assemble else'PREPARED',section_reports=str(outdir/'section_reports.json'),master_expected_pages=93,MC_N5_pdf=str(figure),assembler_command=command)))


if __name__=='__main__':main()
