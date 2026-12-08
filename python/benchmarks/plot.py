"""README figure: accuracy and speed of MinEl_PPG against MSPTDfast and pyPPG.

    python python/benchmarks/plot.py OUT        # redraw from OUT/summary.csv
"""
import csv
import os
import sys

import numpy as np

COLORS = {"MinEl_PPG": "#2a6fdb", "MSPTD_PB": "#3d3d3d", "MSPTDfast": "#9a9a9a", "pyPPG": "#d9822b"}
LABELS = {
    "mimic_large_test": "MIMIC Large\nTesting\n(held out)",
    "mimic_test": "MIMIC\nTesting",
    "mimic_train": "MIMIC\nTraining",
    "mimic_af": "MIMIC\nAF",
    "bidmc": "BIDMC",
    "capnobase": "CapnoBase",
    "dalia": "PPG-DaLiA",
}
NAMES = {"MinEl_PPG": "MinEl_PPG", "MSPTD_PB": "MSPTDfast (ppg-beats chain)",
         "MSPTDfast": "MSPTDfast (no pre-filter)", "pyPPG": "pyPPG (PPGdet)"}


def plot(summ, detectors, databases, total, workers, repeats, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlesize": 9, "legend.frameon": False})
    get = {(s["detector"], s["database"]): s for s in summ}
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.2, 6.4), gridspec_kw={"height_ratios": [1.15, 1]})

    # (a) median F1 with IQR
    nd = len(detectors)
    width = 0.8 / nd
    x = np.arange(len(databases))
    for k, det in enumerate(detectors):
        med = np.array([float(get[(det, db)]["F1_median"]) for db in databases])
        q1 = np.array([float(get[(det, db)]["F1_q1"]) for db in databases])
        q3 = np.array([float(get[(det, db)]["F1_q3"]) for db in databases])
        xs = x - 0.4 + width * (k + 0.5)
        ax1.errorbar(xs, med, yerr=[med - q1, q3 - med], fmt="o", ms=5, color=COLORS[det],
                     elinewidth=1.2, capsize=0, label=NAMES[det], zorder=3 if det == "MinEl_PPG" else 2)
    ax1.set_xticks(x)
    ax1.set_xticklabels([LABELS[db] for db in databases])
    ax1.set_ylabel("F1 (median, IQR)")
    lo = max(0.0, np.floor(min(float(get[(d, db)]["F1_q1"]) for d in detectors for db in databases) * 20) / 20)
    ax1.set_ylim(lo, 1.0 + 0.04 * (1.0 - lo))        # headroom so points at ~1.0 are not clipped
    step = 0.1 if 1.0 - lo > 0.3 else 0.05
    ax1.set_yticks(np.round(np.arange(1.0, lo - 1e-9, -step)[::-1], 2))
    ax1.spines["left"].set_bounds(lo, 1.0)
    ax1.grid(axis="y", color="#e6e6e6", lw=0.8, zorder=0)
    ax1.legend(ncol=4, loc="lower left", bbox_to_anchor=(0, 1.01), fontsize=7.5, handletextpad=0.2, columnspacing=1.0)
    ax1.text(-0.08, 1.10, "a", transform=ax1.transAxes, fontsize=12, fontweight="bold")

    # (b) speed-up of MinEl_PPG over each other detector (wall clock)
    others = [d for d in detectors if d != "MinEl_PPG"]
    groups = databases + ["all"]
    x2 = np.arange(len(groups))
    width2 = 0.8 / max(1, len(others))
    for k, det in enumerate(others):
        sp = [float(get[(det, db)]["wall_s"]) / float(get[("MinEl_PPG", db)]["wall_s"]) for db in databases]
        sp.append(total[det] / total["MinEl_PPG"])
        xs = x2 - 0.4 + width2 * (k + 0.5)
        ax2.bar(xs, sp, width2 * 0.92, color=COLORS[det], label=f"vs {NAMES[det]}", zorder=2)
        for xi, v in zip(xs, sp):
            ax2.text(xi, max(v, 1.0) * 1.08, f"{v:.0f}" if v >= 10 else f"{v:.1f}",
                     ha="center", va="bottom", fontsize=6.5)
    ax2.set_yscale("log")
    ax2.axhline(1, color="#888", lw=0.8)
    ax2.set_xticks(x2)
    ax2.set_xticklabels([LABELS[g] for g in databases] + ["All\ndatabases"])
    ax2.set_ylabel("MinEl_PPG speed-up (x, wall clock)")
    ax2.grid(axis="y", color="#e6e6e6", lw=0.8, zorder=0)
    ax2.set_ylim(0.8, ax2.get_ylim()[1] * 1.6)
    ax2.legend(ncol=3, loc="lower left", bbox_to_anchor=(0, 1.01), fontsize=7.5, handletextpad=0.4)
    ax2.text(-0.08, 1.10, "b", transform=ax2.transAxes, fontsize=12, fontweight="bold")

    fig.tight_layout(h_pad=1.6)
    fig.savefig(path + ".png", dpi=200)
    fig.savefig(path + ".pdf")
    plt.close(fig)


def main(out):
    with open(os.path.join(out, "summary.csv")) as f:
        summ = list(csv.DictReader(f))
    detectors = list(dict.fromkeys(s["detector"] for s in summ))
    databases = list(dict.fromkeys(s["database"] for s in summ))
    total = {d: sum(float(s["wall_s"]) for s in summ if s["detector"] == d) for d in detectors}
    plot(summ, detectors, databases, total, None, None, os.path.join(out, "benchmark"))


if __name__ == "__main__":
    main(sys.argv[1])
