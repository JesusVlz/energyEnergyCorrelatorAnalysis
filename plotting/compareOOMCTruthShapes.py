#!/usr/bin/env python3
"""Direct truth-shape check for the matched OO GenGen 40-80 GeV comparison."""
import csv
import hashlib
import json
from pathlib import Path
import compareOOMCBackgroundProductions as closure
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

REPO = closure.REPO
OUT = REPO / "figures/OOMC_20261120_background/comparison_20261108/truth_diagnostic"

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    data = {
        "old": closure.load(REPO / "figures/OO_ppRef_background_20261108/jussi_style/jet40to80"),
        "new": closure.load(REPO / "figures/OOMC_20261120_background/n1/closure_grid/centrality0to30/jet40to80/track2"),
    }
    rows, summary, inputs, outputs = [], {}, [], []
    for period, d in data.items():
        for filename in ["histogram_bins.csv", "ratio_bins.csv", "sample_manifest.csv"]:
            path = d["folder"] / filename
            inputs.append(dict(period=period, path=str(path), sha256=closure.sha(path)))
    atlas = OUT / "jet40to80_true_signal_and_background.pdf"
    with PdfPages(atlas) as combined:
        for name, label in [("PP", "True signal: PYTHIA-PYTHIA"), ("Btrue", "True background: PYTHIA-HIJING + HIJING-HIJING")]:
            old, new = [data[p]["hist"][name] for p in ["old", "new"]]
            bins = list(range(5, 28))
            edges = np.array([old[bins[0]]["low_edge"]] + [old[i]["high_edge"] for i in bins])
            x = (edges[1:] + edges[:-1]) / 2
            yold, ynew = [np.array([h[i]["content"] for i in bins]) for h in [old, new]]
            ao, an = [data[p]["areas"][name] for p in ["old", "new"]]
            ratio = np.divide(ynew, yold, out=np.full_like(ynew, np.nan), where=yold>0)
            shape_ratio = ratio * ao/an
            summary[name] = dict(old_common_total_area=ao, new_common_total_area=an,
                                 integral_new_over_old=an/ao, common_ratio_min=float(np.nanmin(ratio)),
                                 common_ratio_max=float(np.nanmax(ratio)),
                                 unit_shape_ratio_min=float(np.nanmin(shape_ratio)),
                                 unit_shape_ratio_max=float(np.nanmax(shape_ratio)))
            fig, axes = plt.subplots(2, 1, figsize=(8.5, 9), sharex=True, gridspec_kw={"height_ratios":[1.4, 1]})
            fig.subplots_adjust(left=.13, right=.97, top=.86, bottom=.18, hspace=.12)
            fig.suptitle(label + "\nOO GenGen, 0-30%, R4 WTA, jets 40-80 GeV, track pT > 2 GeV, n = 1", fontsize=13, y=.97)
            axes[0].stairs(yold, edges, label="Old production", color="#444444", linestyle="--", linewidth=1.8)
            axes[0].stairs(ynew, edges, label="New production", color="#b71c1c", linewidth=1.8)
            axes[0].set_ylabel("Truth EEC / total EEC area")
            axes[0].legend(loc="best")
            axes[0].text(.03, .97, f"Integral: old {ao:.6f}, new {an:.6f}", transform=axes[0].transAxes, va="top", fontsize=9)
            axes[1].plot(x, ratio, "o-", color="#1565c0", markersize=4, label="Common total-area normalization")
            axes[1].plot(x, shape_ratio, "s--", color="#ef6c00", markersize=3, label="Each truth curve normalized to unit area")
            axes[1].axhline(1, color="black", linewidth=.8)
            axes[1].set_ylabel("New / old truth")
            axes[1].set_xlabel(r"$\Delta r$")
            axes[1].legend(fontsize=8, loc="best")
            for ax in axes:
                ax.set_xscale("log")
                ax.set_xlim(.007320508107552437, .3976469901508295)
                ax.grid(alpha=.2)
            fig.text(.13, .045, "Central values; CSV retains the original stored bin errors.\n"
                     "Same Delta-r bins 5-27. Different production ensembles and matching acceptance.\n"
                     "These are direct truth distributions, independent of the subtraction estimator.", fontsize=8.4)
            pdf = OUT / f"jet40to80_{name}_old_vs_new.pdf"
            fig.savefig(pdf)
            combined.savefig(fig)
            plt.close(fig)
            outputs.append(pdf)
            for k, i in enumerate(bins):
                rows.append(dict(histogram=name, bin=i, low_edge=edges[k], high_edge=edges[k+1],
                    old_common=old[i]["content"], old_stored_error=old[i]["error"],
                    new_common=new[i]["content"], new_stored_error=new[i]["error"],
                    common_new_over_old=ratio[k], unit_shape_new_over_old=shape_ratio[k]))
    with (OUT/"truth_bins.csv").open("w") as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    outputs += [atlas, OUT/"truth_bins.csv"]
    result=dict(status="PASS", selection=dict(centrality=[0,30], jet_pt=[40,80], track_pt_min=2, n=1),
        inputs=inputs, metrics=summary, validation_checks=closure.CHECKS,
        outputs=[dict(path=p.name,sha256=closure.sha(p)) for p in outputs],
        script_sha256=closure.sha(Path(__file__)),
        interpretation="Direct PP shape differs beyond common-normalization scaling. This comparison does not isolate its cause. Stored errors have no fitted cross-production covariance.")
    (OUT/"truth_diagnostic.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(dict(status=result["status"],metrics=summary,checks=closure.CHECKS),indent=2))

if __name__ == "__main__":
    main()
