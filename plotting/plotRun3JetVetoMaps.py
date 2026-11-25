#!/usr/bin/env python3
"""Draw the configured OO 2025 and pp 2024 jet-veto payloads.

Run with figures/OO_ppRef_background_20261108/run_in_cmssw.sh python3
plotting/plotRun3JetVetoMaps.py. Inputs are the original calibration files;
no event histogram, normalization, or merged snapshot is used.
"""
import argparse
from collections import Counter
from datetime import datetime, timezone
import json
import math
from pathlib import Path

from plotOOJetVetoMap import edges, map_digest, sha256, values

REPO = Path(__file__).resolve().parents[1]
PAYLOADS = (
    ('OO2025', 'OO', 2025, 'Summer24Prompt25_RunCDEFG'),
    ('pp2024', 'pp', 2024, 'Summer24Prompt24_RunBCDEFGHI'),
)


def load_payload(ROOT, era, system, year, stem):
    metadata_path = REPO / 'jetVetoMaps' / era / (stem + '.metadata.json')
    metadata = json.loads(metadata_path.read_text())
    path = metadata_path.with_name(metadata['filename'])
    digest = sha256(path)
    if digest != metadata['sha256'] or metadata['era'] != era:
        raise RuntimeError(f'Payload identity differs from metadata: {path}')
    key = metadata['histogram_key']
    if key != 'jetvetomap_all':
        raise RuntimeError(f'Unexpected configured veto key: {key}')
    source = ROOT.TFile.Open(str(path), 'READ')
    if not source or source.IsZombie():
        raise RuntimeError(f'Cannot open {path}')
    original = source.Get(key)
    if not original or not original.InheritsFrom('TH2'):
        raise RuntimeError(f'Missing TH2 {key} in {path}')
    hist = original.Clone(era + '_jetvetomap_all')
    hist.SetDirectory(0)
    source.Close()
    content = values(hist)
    if any(not math.isfinite(v) for v in content):
        raise RuntimeError(f'Nonfinite map value: {path}')
    regular = [hist.GetBinContent(x, y)
               for x in range(1, hist.GetNbinsX() + 1)
               for y in range(1, hist.GetNbinsY() + 1)]
    info = {
        'system': system, 'year': year, 'energy_TeV': 5.36,
        'path': str(path), 'key': key, 'sha256': digest,
        'metadata_path': str(metadata_path),
        'histogram_sha256': map_digest(hist),
        'bins_eta_phi': [hist.GetNbinsX(), hist.GetNbinsY()],
        'eta_range': [hist.GetXaxis().GetXmin(), hist.GetXaxis().GetXmax()],
        'phi_range_rad': [hist.GetYaxis().GetXmin(), hist.GetYaxis().GetXmax()],
        'regular_value_counts': dict(Counter(regular)),
        'vetoed_regular_bins': sum(v != 0 for v in regular),
    }
    return hist, info


def draw_map(ROOT, pad, source, info, name):
    pad.cd()
    pad.SetLeftMargin(.13)
    pad.SetRightMargin(.19)
    pad.SetTopMargin(.045)
    pad.SetBottomMargin(.13)
    pad.SetTicks(1, 1)
    pad.SetFrameLineWidth(2)
    hist = source.Clone(name)
    hist.SetDirectory(0)
    hist.SetTitle('')
    hist.SetStats(False)
    # Match the reference figure's symmetric scale, keeping the payload's
    # original 0/100 codes. Negative colours are unused by these two maps.
    hist.SetMinimum(-100)
    hist.SetMaximum(100)
    hist.SetContour(255)
    for axis in (hist.GetXaxis(), hist.GetYaxis(), hist.GetZaxis()):
        axis.SetTitleFont(42)
        axis.SetLabelFont(42)
        axis.SetTitleSize(.048)
        axis.SetLabelSize(.037)
        axis.SetLabelOffset(.009)
        axis.CenterTitle(True)
    hist.GetXaxis().SetTitle('Jet #eta')
    hist.GetYaxis().SetTitle('Jet #phi (rad)')
    hist.GetZaxis().SetTitle('Veto-map value')
    hist.GetXaxis().SetTitleOffset(1.12)
    hist.GetYaxis().SetTitleOffset(1.20)
    hist.GetZaxis().SetTitleOffset(1.28)
    hist.GetXaxis().SetNdivisions(510)
    hist.GetYaxis().SetNdivisions(510)
    hist.GetZaxis().SetNdivisions(505)
    hist.Draw('COLZ')
    pad.Update()
    palette = hist.GetListOfFunctions().FindObject('palette')
    if not palette:
        raise RuntimeError('ROOT did not create the colour scale')
    palette.SetX1NDC(.825)
    palette.SetX2NDC(.855)
    palette.SetY1NDC(.13)
    palette.SetY2NDC(.955)
    labels = ROOT.TLatex()
    labels.SetNDC(True)
    labels.SetTextFont(62)
    labels.SetTextAlign(31)
    labels.SetTextSize(.033)
    labels.DrawLatex(.785, .904, f"{info['system']} 5.36 TeV")
    labels.DrawLatex(.785, .852, str(info['year']))
    pad.RedrawAxis()
    pad.Modified()
    pad.Update()
    return hist, labels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=REPO / 'figures/jetVetoMaps')
    args = parser.parse_args()
    import ROOT
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetPalette(ROOT.kBird)
    ROOT.gStyle.SetNumberContours(255)
    ROOT.gStyle.SetPaperSize(20, 20)
    ROOT.gStyle.SetCanvasColor(ROOT.kWhite)
    ROOT.gStyle.SetPadColor(ROOT.kWhite)
    output = args.output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    payloads = {era: load_payload(ROOT, era, system, year, stem)
                for era, system, year, stem in PAYLOADS}
    # Keep the same full detector coordinates in the comparison panels.
    first, second = [hist for hist, _ in payloads.values()]
    if edges(first.GetXaxis()) != edges(second.GetXaxis()) or edges(first.GetYaxis()) != edges(second.GetYaxis()):
        raise RuntimeError('OO and pp payload axes differ')
    if any(abs(v) > 100 for hist, _ in payloads.values() for v in values(hist)):
        raise RuntimeError('Payload value lies outside the selected colour scale')

    root_path = output / 'jet_veto_maps.root'
    saved = ROOT.TFile.Open(str(root_path), 'RECREATE')
    rendered, canvases, figures = [], [], []
    for era, (hist, info) in payloads.items():
        canvas = ROOT.TCanvas(era + '_canvas', era + ' jet veto map', 850, 800)
        canvas.SetCanvasSize(850, 800)
        rendered.append(draw_map(ROOT, canvas, hist, info, era + '_display'))
        for ext in ('pdf', 'png'):
            path = output / f'{era}_jet_veto_map.{ext}'
            canvas.SaveAs(str(path))
            figures.append(path)
        folder = saved.mkdir(era)
        folder.cd()
        hist.Write('jetvetomap_all')
        ROOT.TNamed('source_file', info['path']).Write()
        ROOT.TNamed('source_sha256', info['sha256']).Write()
        canvas.Write('canvas')
        canvases.append(canvas)

    combined = ROOT.TCanvas('OO_pp_jet_veto_maps_canvas', 'OO and pp jet veto maps', 1700, 800)
    combined.SetCanvasSize(1700, 800)
    pads = []
    for index, (era, (hist, info)) in enumerate(payloads.items()):
        combined.cd()
        pad = ROOT.TPad(era + '_panel', '', index / 2., 0., (index + 1) / 2., 1.)
        pad.Draw()
        pads.append(pad)
        rendered.append(draw_map(ROOT, pad, hist, info, era + '_combined_display'))
    for ext in ('pdf', 'png'):
        path = output / f'OO_pp_jet_veto_maps.{ext}'
        combined.SaveAs(str(path))
        figures.append(path)
    saved.cd()
    combined.Write('comparison_canvas')
    saved.Close()

    readback = ROOT.TFile.Open(str(root_path), 'READ')
    checked = 0
    for era, (hist, info) in payloads.items():
        persisted = readback.Get(era + '/jetvetomap_all')
        if not persisted or map_digest(persisted) != map_digest(hist):
            raise RuntimeError(f'Saved {era} values or axes differ from the original payload')
        for b in range(hist.GetNcells()):
            if persisted.GetBinError(b) != hist.GetBinError(b):
                raise RuntimeError(f'Saved {era} errors differ from original payload')
        checked += hist.GetNcells()
    readback.Close()
    for canvas in [*canvases, combined]:
        canvas.Close()
    report = {
        'status': 'COMPLETE', 'created_utc': datetime.now(timezone.utc).isoformat(),
        'script': str(Path(__file__).resolve()), 'script_sha256': sha256(__file__),
        'inputs': {era: info for era, (_, info) in payloads.items()},
        'display': {'palette': 'ROOT kBird', 'range': [-100, 100],
                    'normalization': 'None; original jetvetomap_all values.',
                    'labels': 'Collision system, energy, and year inside the upper right of each map.',
                    'definition': '0 means not vetoed; any nonzero value means vetoed. These payloads use 100 for vetoed bins.'},
        'checks': {'file_hashes_match_metadata': True, 'shared_axes_exact': True,
                   'saved_values_axes_errors_match_originals': True,
                   'bins_checked_including_flow': checked},
        'outputs': {p.name: {'path': str(p), 'sha256': sha256(p)} for p in [*figures, root_path]},
    }
    (output / 'provenance.json').write_text(json.dumps(report, indent=2) + '\n')
    (output / 'REPORT.txt').write_text(
        'Jet veto maps: OO 2025 and pp 2024, both at 5.36 TeV\n\n'
        'OO_pp_jet_veto_maps.pdf/png: side-by-side comparison (OO left, pp right).\n'
        'OO2025_jet_veto_map.pdf/png and pp2024_jet_veto_map.pdf/png: individual maps.\n'
        'Original jetVetoMaps payloads, key jetvetomap_all; no scaling or normalization.\n'
        'Map values: 0 = not vetoed, 100 = vetoed; common display range -100 to 100.\n'
        'Coordinates are detector jet eta and phi in radians.\n'
        'jet_veto_maps.root stores the source histograms and styled canvases.\n'
        f'Exact saved axes/content/error validation: {checked} bins including flow.\n\n'
        'Reproduce: figures/OO_ppRef_background_20261108/run_in_cmssw.sh python3 plotting/plotRun3JetVetoMaps.py\n')
    print(f'PASS: 2 maps and side-by-side comparison; {checked} bins checked; {output}', flush=True)


if __name__ == '__main__':
    main()
