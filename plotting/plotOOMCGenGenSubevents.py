#!/usr/bin/env python3
"""Plot OO GenGen same-jet EEC subevents from one or more projected ROOT files.

Example (from the repository root, in a PyROOT environment)::

    python3 plotting/plotOOMCGenGenSubevents.py \
      --input projected/OO_MC_GenGen_n1_processed.root \
      --input projected/OO_MC_GenGen_n2_processed.root \
      --output figures/OO_MC_GenGen_subevents

All components share the total's full regular-bin width integral, matching
EECDrawer::DrawEnergyEnergyCorrelationHistograms. Stored Sumw2 errors are
scaled by the same fixed factor; no normalization covariance is introduced.
Projected S1 already combines both ordered mixed pairs; S2 is checked as a
duplicate and is never added to S1. No selections or event weights are refit.
"""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess

import ROOT

REPOSITORY = Path(__file__).resolve().parents[1]
NORMALIZATION = ('Common total EEC width integral over all regular bins (1..N), '
                 'matching plotEEChistograms/EECDrawer. Underflow and overflow '
                 'are excluded from the area; stored errors are scaled with '
                 'the same fixed normalization, without normalization covariance.')
COMPONENTS = (
    ('total', '', 'All combinations', ROOT.kBlack, ROOT.kFullSquare),
    ('PP', 'S0', 'Pythia#minusPythia', ROOT.kAzure + 2, ROOT.kFullCircle),
    ('PH', 'S1', 'Pythia#minusHijing', ROOT.kOrange + 7, ROOT.kFullDiamond),
    ('HH', 'S3', 'Hijing#minusHijing', ROOT.kMagenta + 2, ROOT.kFullCross),
)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def opened(path, mode='READ'):
    handle = ROOT.TFile.Open(str(path), mode)
    require(handle and not handle.IsZombie() and not handle.TestBit(ROOT.TFile.kRecovered),
            f'Cannot open intact ROOT file: {path}')
    return handle


def card_vector(source, name):
    obj = source.Get('JCard/' + name)
    require(obj and obj.InheritsFrom('TVectorT<float>'), 'Missing card vector: ' + name)
    return [float(obj.GetMatrixArray()[i]) for i in range(obj.GetNrows())]


def clone(histogram, name):
    result = histogram.Clone(name)
    result.SetDirectory(0)
    result.GetXaxis().SetRange(0, 0)
    return result


def compatible(first, second):
    return (first.GetNbinsX() == second.GetNbinsX()
            and all(math.isclose(first.GetBinLowEdge(b), second.GetBinLowEdge(b),
                                 rel_tol=0., abs_tol=1.e-12)
                    for b in range(1, first.GetNbinsX() + 2)))


def close(first, second):
    return math.isclose(first, second, rel_tol=1.e-7, abs_tol=1.e-10)


def load_channel(source, metadata, cent, jet, track, checks):
    base = ('energyEnergyCorrelator/SignalConePair/'
            f'energyEnergyCorrelatorSignalConePair_C{cent}T{track}J{jet}')
    tag = f'n{metadata["weight_exponent"]:g}_C{cent}_J{jet}_T{track}'
    result = dict(name=tag, input=metadata['path'], weight_exponent=metadata['weight_exponent'],
                  centrality_percent=metadata['centrality_edges'][cent:cent+2],
                  jet_pt_GeV=metadata['jet_edges'][jet:jet+2],
                  track_pt_min_GeV=metadata['track_pt_min_GeV'], source_histogram_base=base,
                  missing_components=[], empty_components=[], closure='unavailable',
                  mixed_duplicate_check='unavailable', status='pending')
    raw = {}
    for name, suffix, *_ in COMPONENTS:
        histogram = source.Get(base + suffix)
        if not histogram:
            result['missing_components'].append(name)
            continue
        require(histogram.InheritsFrom('TH1D'), f'Unexpected histogram type: {base + suffix}')
        raw[name] = clone(histogram, tag + '_' + name + '_raw')
        require(all(math.isfinite(histogram.GetBinContent(b))
                    and math.isfinite(histogram.GetBinError(b))
                    for b in range(histogram.GetNcells())), f'Nonfinite contents/errors: {base + suffix}')
        if not any(histogram.GetBinContent(b) != 0. or histogram.GetBinError(b) != 0.
                   for b in range(1, histogram.GetNbinsX() + 1)):
            result['empty_components'].append(name)
    if 'total' not in raw:
        result['status'] = 'skipped_missing_total'
        return result, raw, {}
    total = raw['total']
    for histogram in raw.values():
        require(compatible(total, histogram), f'Incompatible binning: {tag}')
    duplicate = source.Get(base + 'S2')
    if duplicate and 'PH' in raw:
        require(compatible(total, duplicate), f'Incompatible S2 binning: {tag}')
        for b in range(total.GetNcells()):
            require(close(duplicate.GetBinContent(b), raw['PH'].GetBinContent(b))
                    and close(duplicate.GetBinError(b), raw['PH'].GetBinError(b)),
                    f'S2 is not the expected S1 duplicate: {tag} bin {b}')
            checks['mixed_duplicate'] += 2
        result['mixed_duplicate_check'] = 'passed'
    if all(name in raw for name in ('PP', 'PH', 'HH')):
        for b in range(total.GetNcells()):
            require(close(total.GetBinContent(b), sum(raw[name].GetBinContent(b) for name in ('PP', 'PH', 'HH'))),
                    f'Subevent content closure failed: {tag} bin {b}')
            require(close(total.GetBinError(b)**2, sum(raw[name].GetBinError(b)**2 for name in ('PP', 'PH', 'HH'))),
                    f'Subevent Sumw2 closure failed: {tag} bin {b}')
            checks['component_closure'] += 2
        result['closure'] = 'passed'
    area = total.Integral(1, total.GetNbinsX(), 'width')
    result['raw_total_width_integral'] = area
    result['normalization_delta_r_range'] = [total.GetBinLowEdge(1), total.GetXaxis().GetBinUpEdge(total.GetNbinsX())]
    if not math.isfinite(area) or area <= 0.:
        result['status'] = 'skipped_empty_total' if area == 0. else 'skipped_nonpositive_total'
        return result, raw, {}
    normalized = {}
    for name, histogram in raw.items():
        normalized[name] = clone(histogram, tag + '_' + name + '_normalized')
        normalized[name].Scale(1. / area)
    require(close(normalized['total'].Integral(1, total.GetNbinsX(), 'width'), 1.),
            f'Unit total-area normalization failed: {tag}')
    checks['unit_area'] += 1
    result['component_fractions'] = {name: histogram.Integral(1, histogram.GetNbinsX(), 'width')
                                     for name, histogram in normalized.items()}
    result['status'] = 'ready'
    return result, raw, normalized


def style_drawer():
    drawer = ROOT.JDrawer()
    drawer.SetMargins(.20, .045, .055, .145)
    drawer.SetTitleSizeX(.052)
    drawer.SetTitleSizeY(.052)
    drawer.SetLabelSizeX(.040)
    drawer.SetLabelSizeY(.040)
    drawer.SetTitleOffsetX(1.12)
    drawer.SetTitleOffsetY(1.75)
    drawer.SetFont(42)
    drawer.SetNDivisionsX(505)
    drawer.SetNDivisionsY(505)
    return drawer


def draw_channel(channel, pad, drawer, small=False):
    info, histograms = channel['info'], channel['normalized']
    pad.cd()
    pad.SetLeftMargin(.20)
    pad.SetRightMargin(.045)
    pad.SetBottomMargin(.145)
    pad.SetTopMargin(.055)
    pad.SetTicks(1, 1)
    pad.SetLogx(True)
    pad.SetLogy(True)
    xlow, xhigh = info['display_delta_r_range']
    xhigh = min(xhigh, histograms['total'].GetXaxis().GetXmax())
    info['display_delta_r_range'] = [xlow, xhigh]
    first = histograms['total'].FindFixBin(xlow + 1.e-9)
    last = histograms['total'].FindFixBin(xhigh - 1.e-9)
    available = [(component, histograms[component[0]]) for component in COMPONENTS
                 if component[0] in histograms and component[0] not in info['empty_components']]
    positive, upper = [], []
    for _, histogram in available:
        for b in range(first, last + 1):
            value, error = histogram.GetBinContent(b), histogram.GetBinError(b)
            if value > 0.:
                positive.append(max(value - error, value * .1))
                upper.append(value + error)
    if not positive:
        return None
    cent, jet = info['centrality_percent'], info['jet_pt_GeV']
    legend_entries = [
        ('Pythia+Hijing, OO', False),
        (f'Cent: {cent[0]:g}#minus{cent[1]:g}%', False),
        (f'{jet[0]:g} < jet p_{{T}} < {jet[1]:g} GeV', False),
        (f'p_{{T}}^{{ch}} > {info["track_pt_min_GeV"]:g} GeV, n = {info["weight_exponent"]:g}', False),
        *[(component[2], True) for component, _ in available],
    ]
    absent = info['missing_components'] + info['empty_components']
    if absent:
        legend_entries.append(('Not populated: ' + ', '.join(absent), False))
    text_extents = []
    for label, has_marker in legend_entries:
        measure = ROOT.TLatex(0., 0., label)
        measure.SetNDC(True)
        measure.SetTextFont(62)
        measure.SetTextSize(.024)
        text_extents.append((measure.GetXsize(), measure.GetYsize(), has_marker))
    yminimum = min(positive) * .4
    # A compact eight-entry legend keeps the established single-legend style.
    # Test complete vertical/horizontal error bars, with space for their caps.
    bottoms = sorted([.165 + i * .01 for i in range(56)], key=lambda b: abs(b - .50))
    lefts = [.22 + i * .01 for i in range(35)]
    candidates = [(left, bottom, left + .39, bottom + .22)
                  for bottom in bottoms for left in lefts]
    best_layout = None
    for factor in (4., 8., 16., 32., 64., 128., 512., 2048., 8192., 32768.):
        ymaximum = max(upper) * factor
        def x_ndc(value):
            return .20 + .755 * math.log(max(value, xlow) / xlow) / math.log(xhigh / xlow)
        def y_ndc(value):
            return .145 + .80 * math.log(max(value, yminimum) / yminimum) / math.log(ymaximum / yminimum)
        positions = []
        for _, histogram in available:
            for b in range(first, last + 1):
                value, error = histogram.GetBinContent(b), histogram.GetBinError(b)
                if value <= 0.:
                    continue
                positions.append((x_ndc(histogram.GetBinCenter(b)),
                                  x_ndc(histogram.GetBinLowEdge(b)),
                                  x_ndc(min(histogram.GetXaxis().GetBinUpEdge(b), xhigh)),
                                  y_ndc(value), y_ndc(value - error), y_ndc(value + error)))
        def collisions(box):
            left, bottom, right, top = box
            row_height = (top - bottom) / len(text_extents)
            rectangles = []
            for row, (width, height, has_marker) in enumerate(text_extents):
                center = top - (row + .5) * row_height
                xtext = left + .12 * (right - left)
                rectangles.append((xtext - .004, center - height / 2. - .004,
                                   xtext + width + .004, center + height / 2. + .004))
                if has_marker:
                    xmarker = left + .06 * (right - left)
                    rectangles.append((xmarker - .009, center - .009, xmarker + .009, center + .009))
            return sum(any((a <= x <= c and high >= b and low <= d)
                           or (b <= y <= d and xhi >= a and xlo <= c)
                           for a, b, c, d in rectangles)
                       for x, xlo, xhi, y, low, high in positions)
        box, minimum_overlap = candidates[0], float('inf')
        for candidate in candidates:
            candidate_overlap = collisions(candidate)
            if candidate_overlap < minimum_overlap:
                box, minimum_overlap = candidate, candidate_overlap
            if minimum_overlap == 0:
                break
        overlap = collisions(box)
        layout = (overlap, factor, box, ymaximum)
        if best_layout is None or overlap < best_layout[0]:
            best_layout = layout
        if overlap == 0:
            break
    overlap, factor, legend_bounds, ymaximum = best_layout
    frame = clone(histograms['total'], info['name'] + ('_overview_frame' if small else '_frame'))
    frame.Reset('ICES')
    frame.SetTitle('')
    frame.GetXaxis().SetRangeUser(xlow, xhigh)
    frame.SetMinimum(yminimum)
    frame.SetMaximum(ymaximum)
    drawer.ApplyStyleSettings(frame, '#Deltar', 'EEC')
    frame.GetXaxis().CenterTitle(True)
    frame.GetYaxis().CenterTitle(True)
    frame.Draw('AXIS')
    retained = [frame]
    for (_, _, _, color, marker), original in available:
        histogram = clone(original, original.GetName() + ('_overview_draw' if small else '_draw'))
        histogram.SetLineColor(color)
        histogram.SetMarkerColor(color)
        histogram.SetMarkerStyle(marker)
        histogram.SetMarkerSize(.72 if small else .88)
        histogram.SetLineWidth(1)
        histogram.Draw('E1 SAME')
        retained.append(histogram)
    if not small:
        info['legend_bounds_NDC'] = list(legend_bounds)
        info['legend_overlapping_errorbar_count'] = overlap
        info['upper_headroom_factor'] = factor
        info['legend_collision_model'] = 'ROOT-measured text extents and marker boxes against complete error bars'
    legend = ROOT.TLegend(*legend_bounds)
    legend.SetFillStyle(0)
    legend.SetBorderSize(0)
    legend.SetTextFont(62)
    legend.SetTextSize(.024)
    legend.SetMargin(.12)
    marker_index = 1
    for label, has_marker in legend_entries:
        legend.AddEntry(retained[marker_index] if has_marker else ROOT.nullptr, label, 'p' if has_marker else '')
        marker_index += int(has_marker)
    legend.Draw()
    retained.append(legend)
    pad.RedrawAxis()
    pad.Modified()
    pad.Update()
    return retained


def merge_pdfs(paths, output):
    if paths:
        subprocess.run(['pdfunite', *map(str, paths), str(output)], check=True)


def validate_saved(path, channels):
    checks = 0
    source = opened(path)
    for channel in channels:
        name = channel['info']['name']
        for category in ('raw', 'normalized'):
            for component, original in channel[category].items():
                saved = source.Get(f'{name}/{category}/{component}')
                require(saved and compatible(original, saved), f'Missing saved histogram: {name}/{category}/{component}')
                for b in range(original.GetNcells()):
                    require(saved.GetBinContent(b) == original.GetBinContent(b)
                            and saved.GetBinError(b) == original.GetBinError(b),
                            f'Saved histogram differs: {name}/{category}/{component} bin {b}')
                    checks += 2
    source.Close()
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--input', type=Path, action='append', required=True, help='Projected OO GenGen ROOT file; repeat for n=1 and n=2.')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--track-pt', type=float, default=2.)
    args = parser.parse_args()
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetEndErrorSize(2)
    require(ROOT.gInterpreter.Declare('#include ' + json.dumps(str(REPOSITORY / 'plotting/JDrawer.h'))), 'Cannot load JDrawer')
    destination = args.output.resolve()
    destination.mkdir(parents=True, exist_ok=True)
    (destination / 'individual').mkdir(exist_ok=True)
    checks = dict(component_closure=0, mixed_duplicate=0, unit_area=0)
    inputs, channels, seen_exponents = [], [], set()
    for input_path in args.input:
        input_path = input_path.resolve()
        source = opened(input_path)
        require(card_vector(source, 'DataType') == [10.], 'Expected OO MC DataType=10')
        require(card_vector(source, 'McCorrelationType') == [3.], 'Expected GenGen McCorrelationType=3')
        exponents = card_vector(source, 'WeightExponent')
        require(len(exponents) == 1, 'Projected input must contain exactly one weight exponent')
        exponent = exponents[0]
        require(exponent not in seen_exponents, f'Duplicate exponent input: {exponent}')
        seen_exponents.add(exponent)
        thresholds = card_vector(source, 'TrackPtBinEdgesEEC')
        indices = [i for i, cut in enumerate(thresholds[:-1]) if math.isclose(cut, args.track_pt, abs_tol=1.e-6)]
        require(len(indices) == 1, f'Requested track threshold unavailable: {args.track_pt}')
        track = indices[0]
        radius = card_vector(source, 'JetRadius')[0]
        metadata = dict(path=str(input_path), sha256=sha256(input_path), weight_exponent=exponent,
                        centrality_edges=card_vector(source, 'CentralityBinEdges'),
                        jet_edges=card_vector(source, 'JetPtBinEdgesEEC'),
                        track_edges=thresholds, track_pt_min_GeV=args.track_pt, track_bin=track,
                        jet_radius=radius)
        inputs.append(metadata)
        for cent in range(len(metadata['centrality_edges']) - 1):
            for jet in range(len(metadata['jet_edges']) - 1):
                info, raw, normalized = load_channel(source, metadata, cent, jet, track, checks)
                info['display_delta_r_range'] = [.008, 2. * radius]
                channels.append(dict(info=info, raw=raw, normalized=normalized))
        source.Close()
    numerical_path = destination / 'numerical_histograms.root'
    numerical = opened(numerical_path, 'RECREATE')
    ROOT.TNamed('normalization', NORMALIZATION).Write()
    ROOT.TNamed('subevent_definition', 'total = S0 + S1 + S3; S1 contains both mixed orders, S2 is the same mixed component and is excluded').Write()
    ROOT.TNamed('input_provenance', json.dumps(inputs)).Write()
    pdfs, ready = [], []
    drawer = style_drawer()
    with (destination / 'histogram_bins.csv').open('w', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(['channel', 'weight_exponent', 'centrality_low', 'centrality_high', 'jet_pt_low', 'jet_pt_high',
                         'track_pt_min', 'component', 'bin', 'delta_r_low', 'delta_r_high', 'raw', 'raw_error', 'normalized', 'normalized_error'])
        for channel in channels:
            info = channel['info']
            folder = numerical.mkdir(info['name'])
            folder.cd()
            ROOT.TNamed('selection', json.dumps(info)).Write()
            for category in ('raw', 'normalized'):
                subfolder = folder.mkdir(category)
                subfolder.cd()
                for component, histogram in channel[category].items():
                    histogram.Write(component)
            for component, raw in channel['raw'].items():
                normalized = channel['normalized'].get(component)
                for b in range(raw.GetNcells()):
                    writer.writerow([info['name'], info['weight_exponent'], *info['centrality_percent'], *info['jet_pt_GeV'],
                                     info['track_pt_min_GeV'], component, b, raw.GetBinLowEdge(b), raw.GetXaxis().GetBinUpEdge(b),
                                     raw.GetBinContent(b), raw.GetBinError(b),
                                     normalized.GetBinContent(b) if normalized else '',
                                     normalized.GetBinError(b) if normalized else ''])
            if info['status'] != 'ready':
                continue
            canvas = ROOT.TCanvas(info['name'], info['name'], 850, 800)
            canvas.SetCanvasSize(850, 800)
            retained = draw_channel(channel, canvas, drawer)
            if retained is None:
                info['status'] = 'skipped_empty_display_range'
                canvas.Close()
                continue
            info['status'] = 'plotted'
            stem = destination / 'individual' / ('OO_GenGen_subevents_' + info['name'])
            for extension in ('pdf', 'png'):
                canvas.SaveAs(str(stem) + '.' + extension)
            folder.cd()
            canvas.Write('canvas')
            ROOT.TNamed('selection', json.dumps(info)).Write()
            pdfs.append(Path(str(stem) + '.pdf'))
            ready.append(channel)
            canvas.Close()
    require(ready, 'No populated subevent EEC channels to plot')
    overview_pdfs = []
    for exponent in sorted(seen_exponents):
        group = [channel for channel in ready if channel['info']['weight_exponent'] == exponent]
        for start in range(0, len(group), 6):
            subset = group[start:start + 6]
            rows = math.ceil(len(subset) / 3)
            canvas = ROOT.TCanvas(f'overview_n{exponent:g}_{start//6+1}', 'OO GenGen subevents', 2100, rows * 700)
            canvas.SetCanvasSize(2100, rows * 700)
            canvas.Divide(3, rows, .001, .001)
            retained = []
            for index, channel in enumerate(subset):
                retained.append(draw_channel(channel, canvas.cd(index + 1), drawer, small=True))
            stem = destination / f'OO_GenGen_subevents_n{exponent:g}_overview_{start//6+1}'
            for extension in ('pdf', 'png'):
                canvas.SaveAs(str(stem) + '.' + extension)
            numerical.cd()
            canvas.Write()
            overview_pdfs.append(Path(str(stem) + '.pdf'))
            canvas.Close()
        merge_pdfs([path for channel, path in zip(ready, pdfs) if channel['info']['weight_exponent'] == exponent],
                   destination / f'OO_GenGen_subevents_n{exponent:g}.pdf')
    numerical.Close()
    checks['saved_histogram_values_and_errors'] = validate_saved(numerical_path, channels)
    merge_pdfs(pdfs, destination / 'OO_GenGen_subevents_all.pdf')
    merge_pdfs(overview_pdfs, destination / 'OO_GenGen_subevents_overview.pdf')
    snapshot = destination / 'source_snapshot'
    snapshot.mkdir(exist_ok=True)
    sources = {}
    for path in (Path(__file__).resolve(), REPOSITORY / 'plotting/JDrawer.h'):
        shutil.copy2(path, snapshot / path.name)
        sources[str(path)] = sha256(path)
    for metadata in inputs:
        require(sha256(metadata['path']) == metadata['sha256'], f'Input changed during plotting: {metadata["path"]}')
    provenance = dict(status='COMPLETE', created_utc=datetime.now(timezone.utc).isoformat(), inputs=inputs,
                      sources=sources, root_version=ROOT.gROOT.GetVersion(), normalization=NORMALIZATION,
                      subevents='total=S0+S1+S3; S2 checked as duplicate of S1, never counted twice',
                      histogram_checks=checks, selected_channels=len(channels), plotted_channels=len(ready),
                      skipped_channels=sum(channel['info']['status'] != 'plotted' for channel in channels),
                      channels=[channel['info'] for channel in channels],
                      figure_files=[str(path.relative_to(destination)) for path in pdfs],
                      overview_files=[str(path.relative_to(destination)) for path in overview_pdfs],
                      command=['python3', str(Path(__file__).resolve()), *sum([['--input', item['path']] for item in inputs], []),
                               '--output', str(destination), '--track-pt', str(args.track_pt)])
    (destination / 'provenance.json').write_text(json.dumps(provenance, indent=2) + '\n')
    (destination / 'README.txt').write_text(
        'OO GenGen same-jet EEC subevent decomposition\n\n'
        'Start with OO_GenGen_subevents_overview.pdf; OO_GenGen_subevents_all.pdf contains individual pages.\n'
        f'{len(ready)} populated channels, {len(channels) - len(ready)} skipped channels. See provenance.json for each selection.\n'
        f'Particle pT > {args.track_pt:g} GeV. All explicit stored centrality and jet-pT bins; no extra integrated jet bin.\n'
        'Pythia+Hijing total, Pythia-Pythia, Pythia-Hijing, and Hijing-Hijing. S1 includes both mixed orders; S2 is not added.\n'
        + NORMALIZATION + '\n'
        'Display: delta r 0.008 to twice the card jet radius, logarithmic x and y axes.\n'
        'Zero or missing subevent components are omitted from curves and recorded, never replaced by invented zero histograms.\n'
        'Errors are the input stored Sumw2; component contents and variances are checked against the total wherever all components exist.\n'
        'Style: repository JDrawer axis settings and EECDrawer marker symbols, marker-only legend, explicit Pythia+Hijing, no collision-energy label.\n'
        'Inputs, source snapshots, exact CLI arguments, and file hashes are in provenance.json.\n')
    print(f'PASS: {len(ready)} subevent figures; {sum(checks.values())} numerical checks; {destination}', flush=True)


if __name__ == '__main__':
    main()
