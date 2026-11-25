#!/usr/bin/env python3
"""Compare perpendicular and unscaled reflected cones in projected OO/pp data.

Uses the repository JDrawer style. Each sample's components share its same-jet
width integral; OO/pp signal shapes instead have separate unit signal areas.
The reflected estimate is JR, without the unsupported legacy MC scale table.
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
LOW, HIGH, EPS = .008, .39, .0001
PAIRS = {'T': 'SignalConePair', 'JR': 'SignalReflectedConePair',
         'RR': 'ReflectedConePair', 'JP1': 'SignalPerpendicularConePair',
         'JP2': 'SignalSecondPerpendicularConePair', 'P1P1': 'PerpendicularConePair',
         'P2P2': 'SecondPerpendicularConePair', 'P1P2': 'PerpendicularPerpendicularConePair'}
PERP = {'JP1': .5, 'JP2': .5, 'P1P1': .5, 'P2P2': .5, 'P1P2': -1.}
FORMULAS = {'Bperp': PERP, 'Bref': {'JR': 1.},
            'Sperp': {'T': 1., **{k: -v for k, v in PERP.items()}},
            'Sref': {'T': 1., 'JR': -1.}}
METHODS = [('perp', 'Perpendicular cone', ROOT.kBlue, ROOT.kOpenCross),
           ('ref', 'Reflected cone (unscaled)', ROOT.kRed, ROOT.kOpenSquare)]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def opened(path, mode='READ'):
    source = ROOT.TFile.Open(str(path), mode)
    require(source and not source.IsZombie() and not source.TestBit(ROOT.TFile.kRecovered),
            'Cannot open intact ROOT file: ' + str(path))
    return source


def card(source):
    result = {}
    for key in source.Get('JCard').GetListOfKeys():
        obj = key.ReadObj()
        if obj.InheritsFrom('TVectorT<float>'):
            result[key.GetName()] = [float(obj.GetMatrixArray()[i]) for i in range(obj.GetNrows())]
        elif obj.InheritsFrom('TObjString'):
            result[key.GetName()] = str(obj.GetString())
    return result


def clone(hist, name, scale=1.):
    result = hist.Clone(name)
    result.SetDirectory(0)
    result.GetXaxis().SetRange(0, 0)
    result.Scale(scale)
    return result


def bounds(hist):
    return hist.FindBin(LOW + EPS), hist.FindBin(HIGH - EPS)


def area(hist):
    return hist.Integral(*bounds(hist), 'width')


def compatible(a, b):
    require(a.GetNbinsX() == b.GetNbinsX(), 'Different histogram bin counts')
    require(all(abs(a.GetBinLowEdge(i) - b.GetBinLowEdge(i)) < 1.e-12
                for i in range(1, a.GetNbinsX() + 2)), 'Different histogram edges')


def load(source, metadata, sample, cent, jet, track, input_path):
    raw, paths = {}, {}
    for name, pair in PAIRS.items():
        path = f'energyEnergyCorrelator/{pair}/energyEnergyCorrelator{pair}_C{cent}T{track}J{jet}'
        h = source.Get(path)
        require(h and h.InheritsFrom('TH1D'), 'Missing histogram: ' + path)
        require(all(math.isfinite(h.GetBinContent(i)) and math.isfinite(h.GetBinError(i))
                    for i in range(h.GetNcells())), 'Nonfinite input: ' + path)
        paths[name] = path
        raw[name] = clone(h, name)
        compatible(raw['T'], raw[name])
    for name, terms in FORMULAS.items():
        raw[name] = clone(raw['T'], name, 0.)
        for term, coefficient in terms.items():
            raw[name].Add(raw[term], coefficient)
    total_area = area(raw['T'])
    require(total_area > 0., f'Empty selection: {sample} C{cent} J{jet}')
    common = {name: clone(hist, name, 1. / total_area) for name, hist in raw.items()}
    shapes = {}
    for name in ('T', 'Sperp', 'Sref'):
        require(area(raw[name]) > 0., f'Nonpositive signal area: {sample} {name}')
        shapes[name] = clone(raw[name], name, 1. / area(raw[name]))
    jets, cents = metadata['JetPtBinEdgesEEC'], metadata['CentralityBinEdges']
    return dict(sample=sample, cent=cent, jet=jet, track=track,
                centrality=cents[cent:cent+2] if sample == 'OO' else None,
                jet_pt=jets[jet:jet+2], raw=raw, common=common, shapes=shapes,
                paths=paths, total_area=total_area,
                input_file=str(input_path.resolve()))


def ratio(a, b, name, color, marker, background=None):
    compatible(a, b)
    if background is not None:
        compatible(a, background)
    graph = ROOT.TGraphErrors()
    graph.SetName(name)
    graph.SetLineColor(color)
    graph.SetMarkerColor(color)
    graph.SetMarkerStyle(marker)
    graph.SetMarkerSize(.85)
    graph.SetLineWidth(2)
    rows = []
    for i in range(1, a.GetNbinsX() + 1):
        x, y, d = a.GetBinCenter(i), a.GetBinContent(i), b.GetBinContent(i)
        row = dict(bin=i, x=x, numerator=y, denominator=d, value=None, error=None,
                   error_model='signal_over_raw_shared_total' if background is not None else 'independent')
        if d > 0.:
            value = y / d
            if background is None:
                error = math.sqrt((a.GetBinError(i) / d)**2 + (y * b.GetBinError(i) / d**2)**2)
            else:
                # S/RAW = 1-B/T: retain the shared T exactly under the existing
                # diagonal primitive approximation; unknown Cov(B,T) is omitted.
                error = math.sqrt((background.GetBinError(i) / d)**2 +
                                  (background.GetBinContent(i) * b.GetBinError(i) / d**2)**2)
            point = graph.GetN()
            graph.SetPoint(point, x, value)
            graph.SetPointError(point, .5 * a.GetBinWidth(i), error)
            row.update(value=value, error=error)
        rows.append(row)
    return graph, rows


def draw(output, directory, name, heading, selection, jet_pt, curves, ratios, ylabel, ratio_label):
    directory.mkdir(parents=True, exist_ok=True)
    drawer = ROOT.JDrawer()
    # JDrawer owns both canvas and pads; its destructor would delete pads twice.
    # Match the reference macro: release the helper and close the canvas explicitly.
    ROOT.SetOwnership(drawer, False)
    drawer.SetDefaultAppearanceSplitCanvas()
    drawer.SetCanvasSize(800, 800)
    drawer.SetSplitRatio(.36)
    drawer.SetLeftMargin(.16)
    drawer.SetRightMargin(.04)
    drawer.SetTopMargin(.045)
    drawer.SetBottomMargin(.10)
    drawer.SetTitleOffsetY(1.7)
    drawer.SetTitleOffsetX(1.)
    drawer.SetTickX(True)
    drawer.SetTickY(True)
    drawer.SetLogX(True)
    drawer.SetGridX(False)
    drawer.SetGridY(False)
    drawer.CreateSplitCanvas()
    canvas = drawer.GetUpperPad().GetCanvas()
    canvas.SetName(name)
    first, last = bounds(curves[0][0])
    shown = range(first, last + 1)
    points = [(h.GetBinContent(i), h.GetBinError(i)) for h, *_ in curves for i in shown]
    positive = [y for y, _ in points if y > 0.]
    log_y = bool(positive) and not any(y < 0. for y, _ in points)
    lower_y = min([0.] + [y-e for y, e in points])
    upper_y = max(y+e for y, e in points)
    frame = clone(curves[0][0], name + '_frame')
    frame.Reset('ICES')
    frame.SetStats(False)
    frame.GetXaxis().SetRangeUser(LOW, HIGH)
    background = 'Background' in ylabel
    if log_y:
        frame.GetYaxis().SetRangeUser(min(positive)/(40. if background else 4.), upper_y*2.5)
    else:
        span = max(upper_y-lower_y, 1.e-12)
        frame.GetYaxis().SetRangeUser(lower_y-.1*span, upper_y+.8*span)
    # Keep the reference legend positions, reserving a header only for sparse
    # error bars that span the legend region on a logarithmic axis.
    legend_left = .60 if background and len(curves) <= 2 else .32
    top_legend = any(y > 0. and y-e <= 0. and
        .16+.8*math.log(h.GetBinCenter(i)/LOW)/math.log(HIGH/LOW) >= legend_left
        for h, *_ in curves for i in shown
        for y, e in [(h.GetBinContent(i), h.GetBinError(i))])
    if top_legend:
        drawer.GetUpperPad().SetTopMargin(.38)
    drawer.SetLogY(log_y)
    drawer.DrawHistogramToUpperPad(frame, '#Deltar', ylabel, ' ', 'AXIS')
    for h, label, color, marker in curves:
        h.SetStats(False)
        h.SetLineColor(color)
        h.SetMarkerColor(color)
        h.SetLineStyle(1)
        h.SetLineWidth(2)
        h.SetMarkerStyle(marker)
        h.SetMarkerSize(.85)
        h.DrawCopy('E1 SAME')
    legend = ROOT.TLegend(legend_left, .64 if top_legend else .045, .96,
                          .98 if top_legend else (.40 if background and len(curves) <= 2 else .47))
    legend.SetBorderSize(0)
    legend.SetFillStyle(0)
    legend.SetTextFont(62)
    legend.SetTextSize(.028 if background and len(curves) <= 2 else .031)
    legend.SetMargin(.10)
    for text in (heading, selection, f'{jet_pt[0]:g} < jet p_{{T}} < {jet_pt[1]:g} GeV',
                 'track p_{T} > 2 GeV, n = 1'):
        legend.AddEntry(ROOT.nullptr, text, '')
    for h, label, *_ in curves:
        legend.AddEntry(h, label, 'lp')
    legend.Draw()
    graphs, ratio_rows = [], []
    ymin, ymax = .9, 1.1
    for specification in ratios:
        a, b, rname, color, marker, label, *extra = specification
        graph, rows = ratio(a, b, rname, color, marker, extra[0] if extra else None)
        graphs.append((graph, label))
        for row in rows:
            ratio_rows.append(dict(figure=name, ratio=rname, **row))
            if LOW <= row['x'] <= HIGH and row['value'] is not None:
                ymin = min(ymin, row['value']-row['error'])
                ymax = max(ymax, row['value']+row['error'])
    lower = clone(frame, name + '_ratio_frame')
    lower.GetXaxis().SetRangeUser(LOW, HIGH)
    span = ymax-ymin
    lower.GetYaxis().SetRangeUser(ymin-.06*span, ymax+(.32 if len(graphs)>1 else .06)*span)
    drawer.SetLogY(False)
    drawer.SetGridY(True)
    drawer.DrawHistogramToLowerPad(lower, '#Deltar', ratio_label, ' ', 'AXIS')
    lines = []
    rough_step = (lower.GetMaximum()-lower.GetMinimum()) / 5.
    decade = 10.**math.floor(math.log10(rough_step))
    mantissa = rough_step / decade
    step = decade * next(n for n in (1., 2., 5., 10.) if mantissa <= n)
    tick = math.ceil(lower.GetMinimum()/step)*step
    while tick < lower.GetMaximum():
        line = ROOT.TLine(LOW, tick, HIGH, tick)
        line.SetLineStyle(3)
        line.SetLineColor(ROOT.kGray+1)
        line.Draw()
        lines.append(line)
        tick += step
    unity = ROOT.TLine(LOW, 1., HIGH, 1.)
    unity.SetLineColor(ROOT.kGray+1)
    unity.Draw()
    for graph, _ in graphs:
        graph.Draw('P E1 SAME')
    ratio_legend = ROOT.TLegend(.20, .77, .94, .98)
    if len(graphs) > 1:
        ratio_legend.SetNColumns(2)
        ratio_legend.SetBorderSize(0)
        ratio_legend.SetFillStyle(0)
        ratio_legend.SetTextFont(42)
        ratio_legend.SetTextSize(.043)
        for graph, label in graphs:
            ratio_legend.AddEntry(graph, label, 'lp')
        ratio_legend.Draw()
    masked = sum(LOW <= row['x'] <= HIGH and row['value'] is None for row in ratio_rows)
    note = ROOT.TLatex()
    if masked:
        note.SetNDC()
        note.SetTextSize(.042)
        note.DrawLatex(.20, .70, f'{masked} undefined ratio points omitted')
    drawer.GetUpperPad().RedrawAxis()
    drawer.GetLowerPad().RedrawAxis()
    canvas.Modified()
    canvas.Update()
    pdf = directory / (name + '.pdf')
    canvas.SaveAs(str(pdf))
    root_dir = output.GetDirectory('canvases')
    root_dir.cd()
    canvas.Write(name)
    root_dir = output.GetDirectory('ratios').mkdir(name)
    root_dir.cd()
    for graph, _ in graphs:
        graph.Write()
    output.cd()
    canvas.Close()
    return pdf, ratio_rows, dict(figure=name, upper_log_y=log_y, masked_ratio_bins=masked)


def save_sample(output, channel, summary):
    key = f"{channel['sample']}_C{channel['cent']}_J{channel['jet']}"
    target = output.mkdir(key)
    target.cd()
    ROOT.TNamed('input_file', channel['input_file']).Write()
    ROOT.TNamed('source_paths', json.dumps(channel['paths'], sort_keys=True)).Write()
    for level in ('raw', 'common', 'shapes'):
        folder = target.mkdir(level)
        folder.cd()
        for name, hist in channel[level].items():
            hist.Write(name)
    t = channel['raw']['T']
    first, last = bounds(t)
    row = {k: channel[k] for k in ('sample', 'cent', 'jet', 'track', 'centrality', 'jet_pt', 'total_area')}
    row.update(root_directory=key, actual_normalization_range=[t.GetBinLowEdge(first), t.GetBinLowEdge(last+1)])
    for method, *_ in METHODS:
        row['background_fraction_' + method] = area(channel['raw']['B'+method])/channel['total_area']
        row['nonpositive_visible_signal_bins_' + method] = sum(
            channel['raw']['S'+method].GetBinContent(i) <= 0. for i in range(first, last+1))
    summary.append(row)


def validate_saved(path, channels):
    """Independently reconstruct saved bin values/errors from input histograms."""
    saved = opened(path)
    checks = 0
    for channel in channels:
        source = opened(channel['input_file'])
        raw = {name: source.Get(p) for name, p in channel['paths'].items()}
        expected = {}
        for name in list(PAIRS) + list(FORMULAS):
            terms = FORMULAS.get(name, {name: 1.})
            expected[name] = [(sum(c*raw[k].GetBinContent(i) for k, c in terms.items()),
                               sum(c*c*raw[k].GetBinError(i)**2 for k, c in terms.items()))
                              for i in range(raw['T'].GetNcells())]
        first, last = bounds(raw['T'])
        integrals = {name: sum(values[i][0]*raw['T'].GetBinWidth(i) for i in range(first, last+1))
                     for name, values in expected.items()}
        key = f"{channel['sample']}_C{channel['cent']}_J{channel['jet']}"
        for level in ('raw', 'common', 'shapes'):
            for name in channel[level]:
                h = saved.Get(f'{key}/{level}/{name}')
                norm = 1. if level == 'raw' else integrals[name if level == 'shapes' else 'T']
                for i, (value, variance) in enumerate(expected[name]):
                    for actual, target in ((h.GetBinContent(i), value/norm),
                                           (h.GetBinError(i), math.sqrt(variance)/norm)):
                        require(math.isclose(actual, target, rel_tol=2.e-10, abs_tol=1.e-12),
                                f'Validation failed: {key}/{level}/{name} bin {i}')
                        checks += 1
        source.Close()
    saved.Close()
    return checks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--oo', type=Path, default=REPOSITORY/'projected/merged_eecOO2025_processed_121026.root')
    parser.add_argument('--pp', type=Path, default=REPOSITORY/'projected/merged_eecpp2024_run3_v7_processed.root')
    parser.add_argument('--output-dir', type=Path, default=REPOSITORY/'figures/OO_pp_cones_methods')
    args = parser.parse_args()
    destination = args.output_dir.resolve()
    destination.mkdir(parents=True, exist_ok=True)
    require(not any(destination.glob('*.pdf')) and not (destination/'numerical_histograms.root').exists(),
            'Choose an output directory without existing plot products')
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetPadGridX(0)
    ROOT.gStyle.SetPadGridY(0)
    ROOT.gStyle.SetGridStyle(3)
    ROOT.gStyle.SetGridColor(ROOT.kGray+1)
    ROOT.gStyle.SetEndErrorSize(2)
    ROOT.gStyle.SetErrorX(.5)
    require(ROOT.gInterpreter.Declare('#include ' + json.dumps(str(REPOSITORY/'plotting/JDrawer.h'))),
            'Cannot load JDrawer style')
    channels, inputs = [], {}
    for sample, path, data_type in (('OO', args.oo, 9.), ('pp', args.pp, 11.)):
        source = opened(path)
        metadata = card(source)
        require(metadata['DataType'] == [data_type], 'Unexpected data type')
        require(metadata['WeightExponent'] == [1.], 'Expected n=1 projection')
        require(abs(metadata['JetRadius'][0]-.4) < 1.e-6 and metadata['JetAxis'] == [1.], 'Expected R=.4 WTA')
        require(int(metadata['BackgroundMethods'][0]) & 3 == 3, 'Both cone methods required')
        track = metadata['TrackPtBinEdgesEEC'].index(2.)
        jets = metadata['JetPtBinEdgesEEC']
        centralities = range(len(metadata['CentralityBinEdges'])-1) if sample == 'OO' else [0]
        for cent in centralities:
            for low, high in ((40., 80.), (80., 120.), (120., 160.), (160., 200.)):
                jet = jets.index(low)
                require(jets[jet+1] == high, 'Missing exact jet bin')
                channels.append(load(source, metadata, sample, cent, jet, track, path))
        inputs[sample] = dict(path=str(path.resolve()), bytes=path.stat().st_size,
            sha256=hashlib.sha256(path.read_bytes()).hexdigest(), card=metadata)
        source.Close()
    numerical = destination/'numerical_histograms.root'
    output = opened(numerical, 'RECREATE')
    output.mkdir('canvases')
    output.mkdir('ratios')
    output.cd()
    ROOT.TNamed('formulas', 'Bperp=.5*(JP1+JP2+P1P1+P2P2)-P1P2; Bref=JR (unscaled); S=T-B').Write()
    ROOT.TNamed('errors', 'Stored diagonal statistical errors; primitive terms independent; signal/RAW errors propagate 1-B/T with shared T; other ratios independent; unknown raw-background and shared-event covariance and normalization uncertainty omitted').Write()
    ROOT.TNamed('signal_panel_ratios', 'Sperp/RAW and Sref/RAW; RAW is the unsubtracted signal-cone total T').Write()
    ROOT.TNamed('normalization', 'Common total width area for components/backgrounds; separate unit signal areas for OO/pp signal shapes; FindBin(.0081)..FindBin(.3899)').Write()
    pages, background_pages, signal_pages, cross_pages, summaries, figure_info, ratio_rows = [], [], [], [], [], [], []
    for channel in channels:
        save_sample(output, channel, summaries)
        sample, cent, jet = (channel[k] for k in ('sample', 'cent', 'jet'))
        selection = f"Cent: {channel['centrality'][0]:g}#minus{channel['centrality'][1]:g}%" if sample == 'OO' else 'Inclusive pp reference'
        folder = destination / (f"OO_C{channel['centrality'][0]:g}to{channel['centrality'][1]:g}" if sample == 'OO' else 'pp_inclusive')
        folder /= f"jet{channel['jet_pt'][0]:g}to{channel['jet_pt'][1]:g}"
        for kind, prefix in (('background_methods', 'B'), ('signal_extraction', 'S')):
            curves = [(channel['common'][prefix+m], label if prefix == 'B' else label.replace(' cone', '')+' subtracted', color, marker)
                      for m, label, color, marker in METHODS]
            if prefix == 'S':
                curves.insert(0, (channel['common']['T'], 'Unsubtracted', ROOT.kBlack, ROOT.kFullCircle))
                specs = [(channel['common']['S'+m], channel['common']['T'],
                          'S'+m+'_over_RAW', color, marker, label, channel['common']['B'+m])
                         for m, label, color, marker in METHODS]
                ratio_label = '#frac{Method}{RAW}'
            else:
                specs = [(channel['common']['Bperp'], channel['common']['Bref'],
                          'Bperp_over_Bref', ROOT.kBlue, ROOT.kOpenCross, '')]
                ratio_label = '#frac{Perpendicular}{Reflected}'
            pdf, rows, info = draw(output, folder, f'{sample}_C{cent}_J{jet}_{kind}',
                sample+' data 5.36 TeV', selection, channel['jet_pt'], curves, specs,
                'EEC Background' if prefix == 'B' else 'EEC Signal', ratio_label)
            pages.append(pdf)
            (background_pages if prefix == 'B' else signal_pages).append(pdf)
            ratio_rows.extend(rows)
            figure_info.append(info)
    pp_channels = {c['jet']: c for c in channels if c['sample'] == 'pp'}
    for oo in (c for c in channels if c['sample'] == 'OO'):
        pp = pp_channels[oo['jet']]
        folder = destination/'OO_over_pp'/f"centrality{oo['centrality'][0]:g}to{oo['centrality'][1]:g}"/f"jet{oo['jet_pt'][0]:g}to{oo['jet_pt'][1]:g}"
        for kind, prefix, level in (('background_methods', 'B', 'common'), ('signal_shapes', 'S', 'shapes')):
            curves, specs = [], []
            for m, label, color, marker in METHODS:
                curves.extend([(oo[level][prefix+m], 'OO: '+label, color, marker),
                               (pp[level][prefix+m], 'pp: '+label, color, ROOT.kFullCross if m == 'perp' else ROOT.kFullSquare)])
                specs.append((oo[level][prefix+m], pp[level][prefix+m], 'OO_over_pp_'+m, color, marker, label))
            pdf, rows, info = draw(output, folder, f"OO_C{oo['cent']}_J{oo['jet']}_over_pp_{kind}",
                'OO / pp data 5.36 TeV', f"OO {oo['centrality'][0]:g}#minus{oo['centrality'][1]:g}%; pp inclusive",
                oo['jet_pt'], curves, specs, 'EEC Background' if prefix == 'B' else 'EEC Signal (unit area)', '#frac{OO}{pp}')
            pages.append(pdf)
            cross_pages.append(pdf)
            ratio_rows.extend(rows)
            figure_info.append(info)
    output.Close()
    checks = validate_saved(numerical, channels)
    for name, group in (('all_comparisons', pages), ('background_methods', background_pages),
                        ('signal_subtracted', signal_pages), ('OO_over_pp_comparisons', cross_pages)):
        subprocess.run(['pdfunite', *map(str, group), str(destination/(name+'.pdf'))], check=True)
    with (destination/'ratio_bins.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=['figure', 'ratio', 'bin', 'x', 'numerator', 'denominator', 'value', 'error', 'error_model'])
        writer.writeheader()
        writer.writerows(ratio_rows)
    snapshot = destination/'source_snapshot'
    snapshot.mkdir(exist_ok=True)
    for path in (Path(__file__).resolve(), REPOSITORY/'plotting/JDrawer.h'):
        shutil.copy2(path, snapshot/path.name)
    source_hashes = {str(p.relative_to(REPOSITORY)): hashlib.sha256(p.read_bytes()).hexdigest()
                     for p in (Path(__file__).resolve(), REPOSITORY/'plotting/JDrawer.h')}
    provenance = dict(created_utc=datetime.now(timezone.utc).isoformat(), status='COMPLETE',
        inputs=inputs, sources=source_hashes, root_version=ROOT.gROOT.GetVersion(), selections=summaries,
        numerical_checks=checks, figures=figure_info, pdfs=[str(p.relative_to(destination)) for p in pages])
    (destination/'provenance.json').write_text(json.dumps(provenance, indent=2)+'\n')
    (destination/'README.txt').write_text(f'''OO and pp DATA: perpendicular vs reflected cones

Start here: all_comparisons.pdf ({len(pages)} pages).
background_methods.pdf: {len(background_pages)} sample-by-sample background comparisons.
signal_subtracted.pdf: {len(signal_pages)} sample-by-sample signal extraction comparisons.
OO_over_pp_comparisons.pdf: {len(cross_pages)} background and unit-area signal shape comparisons.
Individual PDFs are grouped by sample, OO centrality and jet pT.

Inputs:
OO: {args.oo.resolve()}
pp: {args.pp.resolve()}

Selections: OO 0-30%, 30-50%, 50-90%; pp inclusive (stored C0).
Jets: 40-80, 80-120, 120-160, 160-200 GeV. Track pT >2 GeV; n=1; R=.4; WTA.
No OO 0-100% sample is inferred from the three available centrality bins.

Bperp = .5*(JP1+JP2+P1P1+P2P2)-P1P2.
Bref = JR (SignalReflectedConePair), unscaled. S = T-B.
RR is preserved for diagnostics but is not subtracted from the reflected estimator.
No MC reflected correction is applied: the legacy Pythia+Hydjet scale table
has no entries for these jet bins and is not an OO-specific calibration.

Style: repository JDrawer, following figures/OO_ppRef_background_20261108/jussi_style.
Blue open crosses: perpendicular. Red open squares: reflected.
Black filled circles: unsubtracted signal-cone total. In OO/pp panels,
open markers denote OO and filled markers denote pp.

Background and within-sample signal panels share the raw total width integral.
Signal lower panels show Sperp/RAW and Sref/RAW, where RAW is the unsubtracted T.
Background lower panels show Bperp/Bref; cross-system panels show OO/pp.
OO/pp signal shapes are independently normalized to unit width integral.
Requested normalization interval .008-.39; actual whole-bin edges are stored
in provenance.json. Visible x range .008-.39. No background area matching.
Detector-level data comparisons; no unfolding is applied.

Uncertainties: saved diagonal statistical errors; primitive linear terms are
treated as independent and normalization factors as fixed. Signal/RAW ratios
propagate 1-B/T, accounting for the shared raw total exactly under this model:
variance = Var(B)/T^2 + B^2*Var(T)/T^4. Unknown Cov(B,T) is omitted. Other ratios
use independent propagation; unknown shared-event covariances are omitted.
Signed bins retained; ratios with nonpositive denominators are omitted.
The MC style's assumed rho=1 is not used for these data comparisons.

Validation: {checks} independent saved-bin value/error checks passed.
Numerical histograms and canvases: numerical_histograms.root.
Input cards, source hashes, selections and background fractions: provenance.json.
All ratio values and masked bins: ratio_bins.csv.

Reproduce from repository root into a fresh output directory:
python3 plotting/plotOOppConeMethods.py --oo {args.oo.resolve()} --pp {args.pp.resolve()} --output-dir /path/to/new/output
''')
    print(f'PASS: {len(pages)} plots; {checks} numerical checks; {destination}')


if __name__ == '__main__':
    main()
