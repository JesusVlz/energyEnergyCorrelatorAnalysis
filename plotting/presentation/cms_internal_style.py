#!/usr/bin/env python3
"""Shared CMS Internal (5.36 TeV) thin non-bold plotting style helper
matching the user's attached reference example (media_1797102964100_304246aa.png):
  - Header: 'CMS' (bold 62) + 'Internal' (italic 52) + system/energy (regular 42)
  - All legends, selection labels, axis titles, and tick labels: regular Helvetica (font 42, NOT bold 62)
  - Thin lines & frames: LineWidth = 1 everywhere (no bold lines), ticks on all 4 sides
  - Horizontal bin-width bars + vertical stat error bars (EndErrorSize = 0) + crisp distinct markers
  - Soft translucent systematic rectangles (LineWidth = 0) + gray 'Syst. uncert.' legend swatch
  - Strictly 'pp' everywhere (never 'ppRef')
"""
from __future__ import annotations

from array import array
import math
import os
from pathlib import Path
try:
    import ROOT
except ImportError:  # pragma: no cover - allows pure-Python contract tests without PyROOT
    ROOT = None  # type: ignore[assignment]

LOCAL_CODE_ROOT = Path(__file__).resolve().parents[2]
EOS_DEFAULT_REPO = Path("/eos/user/j/jvelazqu/HIN/CMSSW_15_0_11/src/energyEnergyCorrelatorAnalysis")
Y_AXIS_EXPONENT_OFFSET = (-0.068, 0.005)


def resolve_repo_root() -> Path:
    """Resolve the active data/figure workspace root consistently across AFS checkouts and EOS."""
    env_repo = os.environ.get("EEC_REPO_DIR")
    if env_repo:
        return Path(env_repo).resolve()
    if (LOCAL_CODE_ROOT / "projected").is_dir() or not EOS_DEFAULT_REPO.is_dir():
        return LOCAL_CODE_ROOT
    return EOS_DEFAULT_REPO


DELTA_R_EDGES = [
    0.0, 0.0014720269, 0.0031607401, 0.0050980365, 0.0073205081,
    0.0098701335, 0.0127950706, 0.0161505664, 0.0200000001, 0.0244160809,
    0.0294822206, 0.0352941097, 0.0419615245, 0.0496104007, 0.0583852121,
    0.0684516994, 0.0800000007, 0.0932482429, 0.1084466621, 0.1258823296,
    0.1458845741, 0.1688312029, 0.1951556372, 0.2253550991, 0.2600000030,
    0.2997447300, 0.3453399877, 0.3976469902, 0.4576537241, 0.5264936107,
    0.6054669139, 0.6960652998, 0.8000000119,
]
N_DR = 32
WIN = slice(4, 27)
DR_MIN, DR_MAX = 0.008, 0.39


def init_cms_internal_style() -> None:
    ROOT.gROOT.SetBatch(True)
    ROOT.TH1.AddDirectory(False)
    ROOT.gStyle.SetOptStat(0)
    ROOT.gStyle.SetOptTitle(0)
    ROOT.gStyle.SetLineWidth(1)
    ROOT.gStyle.SetFrameLineWidth(1)
    ROOT.gStyle.SetEndErrorSize(0)
    ROOT.gStyle.SetErrorX(0.5)
    ROOT.gStyle.SetPadTickX(1)
    ROOT.gStyle.SetPadTickY(1)
    ROOT.gStyle.SetTextFont(42)
    ROOT.gStyle.SetLabelFont(42, "XYZ")
    ROOT.gStyle.SetTitleFont(42, "XYZ")
    # Place y-axis scientific multipliers (e.g. x10^3 on Backup B3 track eta/phi) left of x0=0.15
    # above the y-axis tick labels so they never overlap the top-left 'CMS Internal' header.
    ROOT.TGaxis.SetExponentOffset(Y_AXIS_EXPONENT_OFFSET[0], Y_AXIS_EXPONENT_OFFSET[1], "y")


def save_pdf(canvas: ROOT.TCanvas, out_dir: Path, filename: str) -> None:
    assert filename.endswith(".pdf"), f"Strictly PDF only: {filename}"
    assert "ppRef" not in filename, f"Filename must use pp, not ppRef: {filename}"
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / filename
    canvas.Modified()
    canvas.Update()
    canvas.SaveAs(str(out))
    if not out.is_file() or out.stat().st_size < 1000:
        raise RuntimeError(f"Failed to write valid PDF: {out}")


def make_single_canvas(name: str, logx: bool = True, logy: bool = False, logz: bool = False,
                       w: int = 660, h: int = 620, left: float = 0.15, right: float = 0.05,
                       top: float = 0.09, bottom: float = 0.14) -> ROOT.TCanvas:
    c = ROOT.TCanvas(name, "", w, h)
    c.SetFillColor(0)
    c.SetLeftMargin(left)
    c.SetRightMargin(right)
    c.SetTopMargin(top)
    c.SetBottomMargin(bottom)
    c.SetTicks(1, 1)
    c.SetLogx(logx)
    c.SetLogy(logy)
    c.SetLogz(logz)
    return c


def make_split_canvas(name: str, logx: bool = True, logy_top: bool = True,
                      w: int = 660, h: int = 700, split: float = 0.32,
                      left: float = 0.15, right: float = 0.05,
                      top: float = 0.11, bottom: float = 0.30) -> tuple[ROOT.TCanvas, ROOT.TPad, ROOT.TPad]:
    c = ROOT.TCanvas(name, "", w, h)
    c.SetFillColor(0)
    c.SetMargin(0, 0, 0, 0)

    p_up = ROOT.TPad(f"{name}_up", "", 0.0, split, 1.0, 1.0)
    p_up.SetFillColor(0)
    p_up.SetLeftMargin(left)
    p_up.SetRightMargin(right)
    p_up.SetTopMargin(top)
    p_up.SetBottomMargin(0.002)
    p_up.SetTicks(1, 1)
    p_up.SetLogx(logx)
    p_up.SetLogy(logy_top)
    p_up.Draw()

    p_dn = ROOT.TPad(f"{name}_dn", "", 0.0, 0.0, 1.0, split)
    p_dn.SetFillColor(0)
    p_dn.SetLeftMargin(left)
    p_dn.SetRightMargin(right)
    p_dn.SetTopMargin(0.002)
    p_dn.SetBottomMargin(bottom)
    p_dn.SetTicks(1, 1)
    p_dn.SetLogx(logx)
    p_dn.SetLogy(False)
    p_dn.Draw()
    return c, p_up, p_dn


def draw_cms_header(pad: ROOT.TVirtualPad, system_text: str, subtag: str = "Internal",
                    is_split_top: bool = False, x0: float = 0.15, x_right: float = 0.95) -> ROOT.TLatex:
    assert "ppRef" not in system_text, f"Header must use pp, not ppRef: {system_text}"
    assert "MixingLookupTable" not in system_text
    pad.cd()
    y = 0.912 if is_split_top else 0.928
    s_txt = 0.046 if is_split_top else 0.039

    lat = ROOT.TLatex()
    lat.SetNDC()
    lat.SetTextFont(42)
    lat.SetTextSize(s_txt)
    if len(system_text) <= 20:
        lat.SetTextAlign(11)
        lat.DrawLatex(x0, y, f"#scale[1.15]{{#font[62]{{CMS}}}}  #font[52]{{{subtag}}} {system_text}")
    else:
        lat.SetTextAlign(11)
        lat.DrawLatex(x0, y, f"#scale[1.15]{{#font[62]{{CMS}}}}  #font[52]{{{subtag}}}")
        lat.SetTextAlign(31)
        lat.DrawLatex(x_right, y, system_text)
    return lat


def style_frame(h: ROOT.TH1, xtitle: str, ytitle: str, is_split_top: bool = False, is_split_bot: bool = False) -> None:
    assert "ppRef" not in xtitle and "ppRef" not in ytitle
    h.SetStats(False)
    h.SetTitle("")
    h.SetLineWidth(1)
    ax, ay = h.GetXaxis(), h.GetYaxis()
    ax.SetTitle(xtitle)
    ay.SetTitle(ytitle)
    ax.SetTitleFont(42); ay.SetTitleFont(42)
    ax.SetLabelFont(42); ay.SetLabelFont(42)
    ax.CenterTitle(False)
    ay.CenterTitle(is_split_bot)
    ax.SetNdivisions(505); ay.SetNdivisions(505)

    if is_split_top:
        ax.SetTitleSize(0.0); ax.SetLabelSize(0.0)
        ay.SetTitleSize(0.060); ay.SetLabelSize(0.050); ay.SetTitleOffset(1.18)
    elif is_split_bot:
        ax.SetTitleSize(0.125); ax.SetLabelSize(0.105); ax.SetTitleOffset(1.05)
        ay.SetTitleSize(0.110); ay.SetLabelSize(0.096); ay.SetTitleOffset(0.58)
        ay.SetNdivisions(504)
    else:
        ax.SetTitleSize(0.048); ax.SetLabelSize(0.042); ax.SetTitleOffset(1.15)
        ay.SetTitleSize(0.048); ay.SetLabelSize(0.042); ay.SetTitleOffset(1.38)


def make_legend(x1: float, y1: float, x2: float, y2: float, tsize: float = 0.036, ncols: int = 1) -> ROOT.TLegend:
    leg = ROOT.TLegend(x1, y1, x2, y2)
    leg.SetBorderSize(0)
    leg.SetFillStyle(0)
    leg.SetTextFont(42)  # Regular Helvetica, NOT bold!
    leg.SetTextSize(tsize)
    if ncols > 1:
        leg.SetNColumns(ncols)
    return leg


def make_syst_swatch() -> ROOT.TH1D:
    sw = ROOT.TH1D(f"sw_{ROOT.gRandom.Integer(10000000)}", "", 1, 0.0, 1.0)
    sw.SetFillColorAlpha(ROOT.kGray + 1, 0.38)
    sw.SetLineColorAlpha(ROOT.kGray + 1, 0.0)
    sw.SetLineWidth(0)
    return sw


def draw_label(x: float, y: float, text: str, size: float = 0.036, color: int | None = None) -> ROOT.TLatex:
    assert "ppRef" not in text, f"Label must use pp, not ppRef: {text}"
    assert "MixingLookupTable" not in text, f"Do not include MixingLookupTable in labels: {text}"
    lat = ROOT.TLatex()
    lat.SetNDC()
    lat.SetTextFont(42)  # Regular Helvetica, NOT bold!
    lat.SetTextSize(size)
    lat.SetTextColor(ROOT.kBlack if color is None else color)
    lat.DrawLatex(x, y, text)
    return lat


def draw_unity_and_grid(xmin: float, xmax: float, ymin: float, ymax: float, step: float | None = None, draw_unity: bool = True) -> list[ROOT.TLine]:
    lines = []
    if draw_unity and ymin <= 1.0 <= ymax:
        u = ROOT.TLine(xmin, 1.0, xmax, 1.0)
        u.SetLineStyle(2)
        u.SetLineColor(ROOT.kGray + 2)
        u.SetLineWidth(1)
        u.Draw()
        lines.append(u)
    return lines


def build_cms_histogram_curve(edges_w, y, stat, syst_tot, color: int, marker: int = 20,
                              msize: float = 0.85, draw_syst: bool = True):
    """Build exact CMS Internal style histogram points matching media_1797102964100_304246aa.png:
      - g_syst: soft translucent bin rectangles (LineWidth=0, alpha=0.24)
      - g_pts:  TGraphAsymmErrors with exact horizontal bin-width bars [x_low, x_high],
                vertical stat error bars, thin LineWidth=1, and crisp marker!
    """
    n = len(y)
    g_syst = ROOT.TGraphAsymmErrors(n) if draw_syst else None
    g_pts = ROOT.TGraphAsymmErrors(n)

    for i in range(n):
        xlo, xhi = float(edges_w[i]), float(edges_w[i + 1])
        xc = math.sqrt(xlo * xhi)
        yv = float(y[i])
        st = float(stat[i])
        sy = float(syst_tot[i]) if syst_tot is not None else 0.0

        if g_syst is not None:
            g_syst.SetPoint(i, xc, yv)
            g_syst.SetPointError(i, xc - xlo, xhi - xc, sy, sy)

        g_pts.SetPoint(i, xc, yv)
        g_pts.SetPointError(i, xc - xlo, xhi - xc, st, st)

    if g_syst is not None:
        g_syst.SetFillColorAlpha(color, 0.24)
        g_syst.SetLineColorAlpha(color, 0.0)
        g_syst.SetLineWidth(0)

    g_pts.SetLineColor(color)
    g_pts.SetLineWidth(1)  # Thin non-bold line!
    g_pts.SetMarkerColor(color)
    g_pts.SetMarkerStyle(marker)
    g_pts.SetMarkerSize(msize)
    return g_syst, g_pts
