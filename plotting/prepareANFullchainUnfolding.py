#!/usr/bin/env python3
"""Strict opposite-fold inclusive MC unfolding; background and S0 closure are downstream.

Build the receipt-indexed known OO response manifest with
--write-known-response-manifest PATH. Run with --projection-report,
--response-manifest, --output and an explicit --covariance-mode.
--smoke accepts only PARTIAL_SMOKE projections and runs B,n1,C0--30,T2,N5.
No source files or folds are discovered by scanning output trees.
"""
import argparse
import functools
import hashlib
import json
from pathlib import Path
import subprocess

REPO = Path(__file__).resolve().parents[1]
NAMESPACE = 'OO2025_QCD_dijet_pThat15_event_weighted_OO4cProd_prod_v1'


def need(ok, why):
    if not ok:
        raise ValueError(why)


def load(p):
    return json.loads(Path(p).read_text())


def save(p, x):
    Path(p).write_text(json.dumps(x, indent=2, allow_nan=False) + '\n')


@functools.lru_cache(maxsize=512)
def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as stream:
        for b in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(b)
    return h.hexdigest()


def same_path(a, b):
    return Path(a).resolve() == Path(b).resolve()


def pinned(file, digest):
    need(sha(str(file)) == digest, 'Pinned input hash differs: ' + str(file))
    return load(file)


def known_manifest(path):
    base = REPO / 'projected/OOMC/full_truthGuard5_20261128'
    unitbase = base / 'complete/OO_MC_split_truthGuard5'
    raw = REPO / 'output/OO_MC_fullchain_merge_20261130_v1/inventory_work/merge_inventory.json'
    review = REPO / 'output/OO_MC_fullchain_9823786_review_20261130/review.json'
    inventory = base / 'inventory.json'
    result = dict(schema_version=1, scope='RECEIPT_BOUND_OO_RECOGEN_RESPONSE_FOLDS', records=[], raw_input_manifests={'OO':{'file':str(raw),'sha256':sha(str(raw))}}, fold_identity_reviews={'OO':{'file':str(review),'sha256':sha(str(review))}}, sample_namespaces={'OO':NAMESPACE})
    for fold in ('A', 'B'):
        projection = unitbase / 'projections' / fold / 'projection.json'
        merge = unitbase / 'merged' / f'OO_MC_split_truthGuard5__{fold}.merge.json'
        for product in load(projection)['products']:
            result['records'].append(dict(system='OO', fold=fold, power=product['power'], file=product['path'], sha256=product['sha256'], projection_receipt=str(projection), projection_receipt_sha256=sha(str(projection)), merge_receipt=str(merge), merge_receipt_sha256=sha(str(merge)), inventory_file=str(inventory), inventory_sha256=sha(str(inventory)), unit_id=load(merge)['unit_id']))
    verify_responses(result)
    need(not path.exists(), 'Use a fresh response manifest path')
    path.parent.mkdir(parents=True, exist_ok=True)
    save(path, result)
    print('PINNED_RESPONSE_MANIFEST', path, flush=True)


def verify_responses(manifest):
    need(manifest.get('schema_version') == 1, 'Unsupported response manifest')
    records = {}
    for r in manifest['records']:
        key = (r['system'], r['fold'], r['power'])
        need(key not in records and r['fold'] in ('A','B'), 'Repeated or undefined response fold')
        pinned_root = sha(r['file'])
        need(pinned_root == r['sha256'], 'Response ROOT hash differs')
        p = pinned(r['projection_receipt'], r['projection_receipt_sha256'])
        m = pinned(r['merge_receipt'], r['merge_receipt_sha256'])
        i = pinned(r['inventory_file'], r['inventory_sha256'])
        need(p['status'] == m['status'] == 'PASS', 'Response projection or merge has not passed')
        products = [x for x in p['products'] if same_path(x['path'], r['file']) and x['power'] == r['power']]
        need(len(products) == 1 and products[0]['sha256'] == r['sha256'], 'Projection receipt does not bind response')
        need(p['input_sha256'] == m['artifact']['sha256'] and same_path(p['input'], m['artifact']['path']), 'Response projection-to-merge chain differs')
        need(m['inventory_sha256'] == r['inventory_sha256'], 'Response merge inventory differs')
        units = [u for u in i['units'] if u['id'] == r['unit_id'] == m['unit_id']]
        need(len(units) == 1 and units[0]['fold'] == r['fold'], 'Authoritative response inventory fold differs')
        unit = units[0]
        need(unit['scope'] == 'complete' and unit['records'] == m['sources'], 'Response source population differs')
        need(len(unit['records']) == 817 and [x['index'] for x in unit['records']] == list(range(817)), 'Incomplete response source index')
        # Verify the merged artifact as well as its final projected derivative.
        need(sha(str(Path(m['artifact']['path']).resolve())) == m['artifact']['sha256'], 'Response merged artifact hash differs')
        records[key] = dict(record=r, unit=unit)
    for system in {r[0] for r in records}:
        review_entry = manifest['fold_identity_reviews'][system]
        review = pinned(review_entry['file'], review_entry['sha256'])
        need(system == 'OO', 'No reviewed pp fold-identity schema is available; pp remains pending')
        alignment = review['responses_fold_alignment']
        need(alignment['all817_input_records_identical'] and alignment['fold_function_and_skimmer_byte_identical_between_payloads'] and alignment['sample_namespace_matches'], 'Physical event-fold identity evidence is incomplete')
        need(review['folds']['sample_namespace'] == manifest['sample_namespaces'][system] == NAMESPACE, 'Physical sample namespace differs')
    return records


def projection_inputs(report_path, response_manifest, allow_partial):
    report = load(report_path)
    need(report['status'] == 'COMPLETE_NATIVE_MC_PROJECTION_CORRECTIONS_PENDING', 'Native projection did not complete')
    source_path = report_path.parent / 'source_manifest.json'
    source = pinned(str(source_path), report['source_manifest_sha256'])
    partial = source['scope'].startswith('PARTIAL_SMOKE')
    need(not partial or allow_partial, 'Partial projections require explicit --smoke or --allow-partial')
    result = []
    for product in report['products']:
        if product['kind'] != 'RecoReco':
            continue
        need(sha(product['file']) == product['sha256'], 'Measured projection hash differs')
        rows = [x for x in source['records'] if x['kind'] == 'RecoReco' and x['fold'] == product['fold']]
        need(len(rows) == 1, 'Missing raw nominal source record')
        row = rows[0]
        proof = pinned(row['evidence_file'], row['evidence_sha256'])
        need(proof['artifact_sha256'] == row['sha256'] == sha(row['file']), 'Raw nominal merge hash differs')
        need(proof['kind'] == 'RecoReco' and proof['fold'] == product['fold'], 'Raw nominal source kind/fold differs')
        need(product['raw_events'] == row['raw_events'] == proof['raw_events'] and product['source_files'] == row['source_files'] == proof['source_files'], 'Measured source exposure differs')
        need(proof['status'] == ('SMOKE_PASS_NO_PUBLICATION' if partial else 'PASS_SELECTED_NOMINAL'), 'Raw merge proof status differs')
        system = 'OO'  # Current producer is OO-only; pp requires a reviewed producer and fold schema.
        raw_entry = response_manifest['raw_input_manifests'][system]
        raw = pinned(raw_entry['file'], raw_entry['sha256'])
        need(proof['inventory_sha256'] == row['source_inventory_sha256'] == raw_entry['sha256'], 'Nominal raw inventory differs')
        cards = [c for c in raw['cards'] if c['card_id'] == proof['card_id']]
        need(len(cards) == 1, 'Missing nominal raw source card')
        card = cards[0]
        for x in proof['provenance']['sources']:
            expected = card['folds'][product['fold']][x['index']]
            need(x['fold'] == product['fold'] and x['source_sha256'] == expected['sha256'] and x['source_receipt_sha256'] == expected['receipt_sha256'] and x['expected_raw_events'] == expected['expected_raw_events'], 'Raw source provenance differs from indexed physical fold')
        need(len(proof['provenance']['sources']) == product['source_files'], 'Raw source proof count differs')
        result.append(dict(product=product, source_record=row, raw_proof=proof, raw_card=card, system=system, source_scope=source['scope']))
    need(result, 'No reconstructed-track measured projection found')
    return report, source_path, result


def write_verified_receipt(ROOT, path, fields):
    f = ROOT.TFile(str(path), 'CREATE')
    for key, value in fields.items():
        ROOT.TNamed(key, str(value)).Write()
    f.Close()
    save(path.with_suffix('.json'), fields)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write-known-response-manifest', type=Path)
    p.add_argument('--projection-report', type=Path)
    p.add_argument('--response-manifest', type=Path)
    p.add_argument('--output', type=Path)
    p.add_argument('--covariance-mode', choices=['threshold-resolved','native-legacy'])
    p.add_argument('--smoke', action='store_true')
    p.add_argument('--allow-partial', action='store_true')
    p.add_argument('--system', choices=['all','OO','pp'], default='all')
    p.add_argument('--power', choices=['all','1','2'], default='all')
    p.add_argument('--threshold', type=float, choices=[2.,2.5,3.], default=2.)
    p.add_argument('--minimum-iteration', type=int, default=4)
    p.add_argument('--maximum-iteration', type=int, default=6)
    args = p.parse_args()
    if args.write_known_response_manifest:
        known_manifest(args.write_known_response_manifest)
        return
    need(args.projection_report and args.response_manifest and args.output and args.covariance_mode, 'Projection report, response manifest, output and covariance mode are required')
    need(not args.output.exists(), 'Use a fresh unfolding output directory')
    responses_manifest = load(args.response_manifest)
    responses = verify_responses(responses_manifest)
    report, source_manifest_path, measured = projection_inputs(args.projection_report, responses_manifest, args.smoke or args.allow_partial)
    if not args.smoke:
        requested_powers = (1,2) if args.power == 'all' else (int(args.power),)
        selected_systems = {m['system'] for m in measured} if args.system == 'all' else {args.system}
        for system in selected_systems:
            available = {(m['product']['fold'],m['product']['power']) for m in measured if m['system']==system}
            need(all((fold,power) in available for fold in ('A','B') for power in requested_powers), 'Missing reciprocal measured projection coverage for '+system)
    import ROOT
    ROOT.gROOT.SetBatch(True)
    macro = REPO / 'plotting/unfoldANFullchainMC.C'
    args.output.mkdir(parents=True)
    (args.output/'logs').mkdir()
    jobs = []
    for m in measured:
        product = m['product'];system = m['system'];fold = product['fold'];power = product['power'];training = 'B' if fold == 'A' else 'A'
        if args.system not in ('all',system) or args.power not in ('all',str(power)):
            continue
        if args.smoke and (fold != 'B' or power != 1):
            continue
        r = responses[(system,training,power)]
        # Compare actual physical source identities and the indexed training/validation partitions.
        by_index = {x['index']:x for x in r['unit']['records']}
        for raw in m['raw_card']['folds'][fold]:
            response_raw = by_index[raw['index']]
            opposite = m['raw_card']['folds'][training][raw['index']]
            need(raw['source_input'] == response_raw['source_input'], 'Response and measured MC physical input identities differ')
            need(response_raw['expected_totals']['all_events'] == opposite['expected_raw_events'], 'Opposite physical fold raw counts differ')
            need(raw['expected_raw_events'] + opposite['expected_raw_events'] == raw['source_input']['entries'], 'Physical A/B partition is not complementary')
        f = ROOT.TFile.Open(product['file'])
        need(f.Get('PhysicalEventFold').GetTitle() == fold and f.Get('ProjectionScope').GetTitle() == m['source_scope'], 'Measured ROOT physical fold/scope differs')
        need(f.Get('RawSourceEvents').GetVal() == product['raw_events'], 'Measured ROOT exposure differs')
        pair = str(f.Get('JCard/Run3TrackPairCorrectionFileString').GetString())
        f.Close()
        for low,high in ([(0,30)] if args.smoke else [(0,30),(30,50),(50,90)]):
            first,last = (5,5) if args.smoke else (args.minimum_iteration,args.maximum_iteration)
            name=f'{system}_C{low}-{high}_n{power}_T{args.threshold:g}_train{training}_validate{fold}_N{first}-{last}'
            output=(args.output/(name+'.root')).resolve();proof=(args.output/'logs'/(name+'.verified.root')).resolve()
            fields=dict(ReceiptType='VERIFIED_NATIVE_MC_UNFOLDING_INPUTS_V1',MeasuredPath=str(Path(product['file']).resolve()),ResponsePath=str(Path(r['record']['file']).resolve()),MeasuredSHA256=product['sha256'],ResponseSHA256=r['record']['sha256'],MeasuredFold=fold,ResponseFold=training,ProjectionScope=m['source_scope'],NominalPairCorrectionFile=pair,ProjectionReportSHA256=sha(str(args.projection_report)),ProjectionSourceManifestSHA256=sha(str(source_manifest_path)),ResponseManifestSHA256=sha(str(args.response_manifest)),ResponseProjectionReceiptSHA256=r['record']['projection_receipt_sha256'],ResponseMergeReceiptSHA256=r['record']['merge_receipt_sha256'],ResponseInventorySHA256=r['record']['inventory_sha256'],RawMCInventorySHA256=responses_manifest['raw_input_manifests'][system]['sha256'],FoldIdentityReviewSHA256=responses_manifest['fold_identity_reviews'][system]['sha256'],SampleNamespace=responses_manifest['sample_namespaces'][system])
            write_verified_receipt(ROOT,proof,fields)
            call=['mc-measured',fields['MeasuredPath'],fields['ResponsePath'],str(output),low,high,power,args.threshold,last,first,args.covariance_mode,training,str(proof),sha(str(proof))]
            log=(args.output/'logs'/(name+'.log')).resolve()
            cmd=['bash',str(REPO/'validation/run3Workflow/runRootMacro.sh'),str(macro),'unfoldANFullchainMC',json.dumps(call),str(output),str(log),str(REPO)]
            with log.with_suffix('.driver.log').open('w') as stream:
                done=subprocess.run(cmd,cwd=REPO,stdout=stream,stderr=subprocess.STDOUT)
            need(done.returncode == 0,'MC unfolding failed: '+str(log))
            jobs.append(dict(system=system,centrality=[low,high],power=power,threshold=args.threshold,training_fold=training,validation_fold=fold,iterations=[first,last],output=str(output),sha256=sha(str(output)),verified_receipt=str(proof),verified_receipt_sha256=sha(str(proof)),arguments=call))
            print('UNFOLDED',name,flush=True)
    need(jobs,'No requested evaluated MC channel found; missing systems remain pending')
    save(args.output/'unfolding_report.json',dict(status='COMPLETE_RECEIPT_BOUND_INCLUSIVE_MC_UNFOLDING',scope='PARTIAL_SMOKE' if args.smoke or any(m['source_scope'].startswith('PARTIAL_SMOKE') for m in measured) else 'FULL_STATISTICS_INCLUSIVE_UNFOLDING_ONLY',covariance_mode=args.covariance_mode,macro_sha256=sha(str(macro)),driver_sha256=sha(str(Path(__file__))),projection_report_sha256=sha(str(args.projection_report)),response_manifest_sha256=sha(str(args.response_manifest)),jobs=jobs,evaluated_systems=sorted({j['system'] for j in jobs}),pending_systems=sorted({'OO','pp'}-{j['system'] for j in jobs}),final_signal_closure_evaluated=False,limitations=['Background adjustment/subtraction and same-fold GenGen S0 signal comparison are downstream.','Fixed response statistics and missing joint event/background/S0 covariance are not included.','No residual MC nonclosure systematic has been assigned.']))


if __name__ == '__main__':
    main()
