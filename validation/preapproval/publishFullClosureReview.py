#!/usr/bin/env python3
"""Copy completed closure figures into an indexed review directory."""
import argparse
import hashlib
import html
import json
from pathlib import Path
import shutil
import sys
import tarfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--analysis', type=Path, required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--figures-root', type=Path, required=True)
    args = parser.parse_args()
    analysis, work = args.analysis.resolve(), args.work.resolve()
    receipt = json.loads((work/'closure_receipt.json').read_text())
    manifest = json.loads((analysis/'full_manifest.json').read_text())
    destination = args.figures_root.resolve()/receipt['config']
    destination.mkdir(parents=True, exist_ok=False)
    for name in ('response_figures', 'jet_pt', 'closure_figures', 'all_bin_figures'):
        if (work/name).exists():
            shutil.copytree(work/name, destination/name)
    for name in ('closure_status.json', 'closure_receipt.json', 'channels.json'):
        shutil.copy2(work/name, destination/name)
    coverage = json.loads((destination/'all_bin_figures/coverage.json').read_text())
    esc = html.escape
    header = '<!doctype html><meta charset="utf-8"><style>body{font:16px sans-serif;max-width:1500px;margin:2em auto;padding:1em}table{border-collapse:collapse}td,th{border:1px solid #bbb;padding:.4em}img{max-width:100%;height:auto}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(420px,1fr));gap:1em}figure{margin:0}code{overflow-wrap:anywhere}</style>'
    parts = [header, '<h1>'+esc(receipt['config'])+'</h1>',
        '<p>Complete production: '+str(receipt['full_file_count'])+' forest files; '+
        str(sum(receipt['identity_audit']['events']))+' events. Independent A/B folds. '+
        'OO integrated and split selections share these events.</p>',
        '<p><b>'+esc(receipt['status'])+'</b>. These are unfolding diagnostics against '+
        'response-marginal truth. Joint closure covariance, response uncertainty, '+
        'and full-chain qualification remain separate. No iteration is frozen.</p>']
    rootdir = Path(manifest['output_root'])/'closure_full'/receipt['config']
    parts.append('<h2>ROOT products</h2><ul>')
    for name in ('A_n1.root', 'A_n2.root', 'B_n1.root', 'B_n2.root'):
        path = rootdir/'projected'/name
        parts.append('<li><a href="'+esc(str(path))+'">'+esc(name)+'</a>: <code>'+esc(str(path))+'</code></li>')
    parts.append('</ul><p>Full numerical scan and provenance archive: <code>'+esc(str(rootdir/'closure_results.tar.gz'))+'</code>.</p>')
    parts.append('<h2>EEC coverage</h2><table><tr><th>Channel</th><th>Jet pT</th><th>Role</th><th>Status / reason</th></tr>')
    for row in coverage['bins']:
        parts.append('<tr><td>'+esc(row['channel'])+'</td><td>'+str(row['jet_low'])+'–'+str(row['jet_high'])+'</td><td>'+row['role']+'</td><td>'+esc(row['status']+' '+row['reason'])+'</td></tr>')
    parts.append('</table><h2>Jet-pT closure</h2><table><tr><th>Channel</th><th>Split</th><th>Status / reason</th></tr>')
    for row in receipt['jet_pt_status']:
        parts.append('<tr><td>'+esc(row['channel'])+'</td><td>'+str(row['split'])+'</td><td>'+esc(row['status']+' '+row['reason'])+'</td></tr>')
    parts.append('</table><p>Full-statistics ordinary Gen/Reco jet η/φ QA is not supplied by this native response production. Earlier pilot QA remains a separate sample.</p>')
    for family in ('response_figures', 'jet_pt', 'all_bin_figures'):
        parts.append('<h2>'+esc(family)+'</h2><div class="grid">')
        for path in sorted((destination/family).rglob('*.png')):
            relative = path.relative_to(destination).as_posix()
            links = ' '.join('<a href="'+esc(p.relative_to(destination).as_posix())+'">'+p.suffix[1:]+'</a>' for p in (path, path.with_suffix('.pdf'), path.with_suffix('.root')) if p.exists())
            parts.append('<figure><a href="'+esc(relative)+'"><img loading="lazy" src="'+esc(relative)+'"></a><figcaption>'+esc(relative)+' '+links+'</figcaption></figure>')
        parts.append('</div>')
    (destination/'index.html').write_text('\n'.join(parts))
    checksums = {str(p.relative_to(destination)): hashlib.sha256(p.read_bytes()).hexdigest()
                 for p in destination.rglob('*') if p.is_file()}
    (destination/'artifact_sha256.json').write_text(json.dumps(checksums, indent=2)+'\n')
    # Additional displays are published separately from the frozen workflow archive.
    sys.path.insert(0, str(analysis/'condor'))
    from mergeRun3MC import publish, digest, write_json, eos_url
    archive = work/'all_bin_figures.tar.gz'
    with tarfile.open(archive, 'w:gz') as bundle:
        bundle.add(work/'all_bin_figures', arcname='all_bin_figures')
    target = rootdir/'all_bin_figures.tar.gz'
    publish(archive, target)
    record = dict(config=receipt['config'], source_receipt_sha256=digest(work/'closure_receipt.json'),
        artifact=dict(url=eos_url(target), sha256=digest(archive), size_bytes=archive.stat().st_size),
        review_directory=str(destination), qualification='DIAGNOSTIC_ONLY')
    write_json(work/'all_bin_figures.receipt.json', record)
    publish(work/'all_bin_figures.receipt.json', rootdir/'all_bin_figures.receipt.json')
    links = [header, '<h1>FullClosure_20261115_v1</h1>',
        '<p>Complete configurations are listed below. pp production/finalization may still be running; absence from this list is pending, not a closure result.</p><ul>']
    for path in sorted(args.figures_root.glob('*/index.html')):
        links.append('<li><a href="'+esc(str(path.relative_to(args.figures_root)))+'">'+esc(path.parent.name)+'</a></li>')
    links.append('</ul>')
    (args.figures_root/'index.html').write_text('\n'.join(links))
    print(json.dumps(record))


if __name__ == '__main__':
    main()
