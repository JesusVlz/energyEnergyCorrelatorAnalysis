"""Common same-jet area convention of the November 8 pp reference figures."""
import math
import os

DR_LOW = 0.008
DR_HIGH = 0.39
TRACK_INDEX = 3  # pT > 2 GeV


def same_jet_total(source, jet_index, name):
    key = ("energyEnergyCorrelator/SignalConePair/"
           f"energyEnergyCorrelatorSignalConePair_C0T{TRACK_INDEX}J{jet_index}")
    original = source.Get(key)
    if not original:
        raise RuntimeError(f"Missing same-jet total: {key}")
    total = original.Clone(name)
    total.SetDirectory(0)
    return total


def total_area(total):
    # Match the reference's whole bins: edges 0.0073205081 to 0.3976469902.
    first = total.GetXaxis().FindBin(DR_LOW + 0.0001)
    last = total.GetXaxis().FindBin(DR_HIGH - 0.0001)
    area = total.Integral(first, last, "width")
    if not math.isfinite(area) or area <= 0:
        raise RuntimeError(f"Invalid same-jet area for {total.GetName()}: {area}")
    return area


def save_plot(canvas, output_dir, name):
    for extension in ("pdf", "png"):
        canvas.SaveAs(os.path.join(output_dir, f"{name}.{extension}"))
    numeric_dir = os.environ.get("PPREF_PLOT_NUMERIC_DIR")
    if numeric_dir:
        os.makedirs(numeric_dir, exist_ok=True)
        canvas.SaveAs(os.path.join(numeric_dir, f"{name}.root"))
