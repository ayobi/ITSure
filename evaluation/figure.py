#!/usr/bin/env python3
"""Draw the result of an ageing test.

  python3 evaluation/figure.py FOLDER ageing.png

FOLDER is what ageing.py wrote. Needs matplotlib. The name of the picture sets its format (.png, .pdf, .svg).

Top row: the share of wrong decisions at every error rate asked for. Bottom row: the share of sequences that
get their right name, against the share of wrong ones among all names given.
"""

import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                                           # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from itsure.decide import BOTH, FLOOR, Limits                                             # noqa: E402

RANKS = ("species", "genus", "family")
BELOW = {"genus": "species", "family": "genus"}
COLOUR = {"ITSure": "#257de0", "SINTAX": "#f47230", "best match": "#00b894"}
LIGHT, INK, GREY, HAIR = "#84b9f3", "#191919", "#666666", "#e4e4e4"
SHOWN = {"ITSure": (0.01, 0.40), "SINTAX": (0.50, 1.00), "best match": (0.85, 1.00)}      # range of settings to draw
MARKED = {"ITSure": (0.05, 0.10, 0.20), "SINTAX": (0.80, 0.95), "best match": (0.97,)}
TEXT = {"ITSure": "{:.0%}", "SINTAX": "{:.2f}", "best match": "{:.0%}"}
END = {"species": 60, "genus": 13, "family": 4}                                           # of the x axis, bottom row


def read(folder, name):
    with open(os.path.join(folder, name), newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def wrong_decisions(rows, limits):
    """Share of these sequences that is declared absent or gets a list without its own taxon."""
    wrong = 0
    for best, own in rows:
        absent = limits.absent_to is not None and best <= limits.absent_to
        wrong += absent or (limits.width is not None and not limits.near(best, FLOOR) and not limits.near(best, own))
    return 100 * wrong / len(rows)


def main(folder, out):
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                         "font.size": 7.5, "axes.edgecolor": "#b5b5b5", "axes.linewidth": 0.6, "text.color": INK,
                         "axes.labelcolor": GREY, "xtick.color": GREY, "ytick.color": GREY, "xtick.major.size": 0,
                         "ytick.major.size": 0, "pdf.fonttype": 42, "lines.solid_capstyle": "round", "lines.solid_joinstyle": "round"})
    calibration, test, names = (read(folder, f"{x}.tsv") for x in ("calibration", "test", "names"))
    missing = {rank: {r["id"] for r in test if r["rank"] == rank and r["in_reference"] == "0"} for rank in RANKS}
    fig, axes = plt.subplots(2, 3, figsize=(7.0, 5.5))
    fig.subplots_adjust(left=0.07, right=0.985, top=0.868, bottom=0.075, wspace=0.24, hspace=0.72)
    for k, ax in enumerate(axes.flat):
        ax.grid(color=HAIR, linewidth=0.6)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_title(f"{RANKS[k % 3].capitalize()} rank", fontsize=8, fontweight="bold", pad=5)
    rates = [k / 100 for k in range(1, 31)]

    for ax, rank in zip(axes[0], RANKS):
        rows = [(BOTH, int(r["best"]), int(r["own"]), float(r["weight"])) for r in calibration if r["rank"] == rank]
        limits = [Limits(rows, rate) for rate in rates]
        known = [(r["id"], (int(r["best"]), int(r["own"]))) for r in test if r["rank"] == rank and r["in_reference"] == "1"]
        ax.plot((0, 30), (0, 30), color=GREY, linewidth=1, dashes=(5, 3.5), label="the rate asked for")
        groups = [([x for _, x in known], COLOUR["ITSure"], "all sequences")]
        if rank in BELOW:
            groups.append(([x for i, x in known if i in missing[BELOW[rank]]], LIGHT, "only new species or new genera"))
        for some, colour, text in groups:
            if some:
                ax.plot([100 * r for r in rates], [wrong_decisions(some, x) for x in limits], color=colour, linewidth=1.8, label=text)
        ax.set(xlim=(0, 30), ylim=(0, 30), xticks=(0, 10, 20, 30), yticks=(0, 10, 20, 30))
        ax.set_xlabel("error rate asked for (%)")

    for ax, rank in zip(axes[1], RANKS):
        for method in ("best match", "SINTAX", "ITSure"):
            low, high = SHOWN[method]
            line = []
            for r in names:
                if r["rank"] == rank and r["method"] == method and low - 1e-9 <= float(r["setting"]) <= high + 1e-9:
                    right, bad = int(r["right"]), int(r["wrong"]) + int(r["missing_named_anyway"])
                    if right + bad >= 100:                # a share of fewer names says little
                        line.append((float(r["setting"]), 100 * bad / (right + bad), 100 * right / int(r["in_reference"])))
            ax.plot([x for _, x, _ in line], [y for *_, y in line], color=COLOUR[method], linewidth=1.8, label=method, clip_on=True)
            for setting, x, y in line:
                if any(abs(setting - m) < 1e-9 for m in MARKED[method]) and x <= END[rank]:
                    ax.plot(x, y, "o", color=COLOUR[method], markersize=5.6, markeredgecolor="white", markeredgewidth=1.1, zorder=5)
                    above = method == "SINTAX" or (method == "ITSure" and rank == "species")        # where there is room
                    ax.annotate(TEXT[method].format(setting), (x, y), textcoords="offset points", xytext=(-4, 2.5) if above else (5, -3.5),
                                ha="right" if above else "left", va="bottom" if above else "top")
        ax.set(xlim=(0, END[rank]), ylim=(0, 100), yticks=(0, 25, 50, 75, 100))
        ax.set_xlabel("wrong among all names given (%)")
    axes[0][0].set_ylabel("wrong decisions (%)")
    axes[1][0].set_ylabel("right names (%)")

    same = {x: x for x in ("all sequences", "only new species or new genera", "the rate asked for")}
    by = {"ITSure": "ITSure, by error rate", "SINTAX": "SINTAX, by support", "best match": "best match, by identity"}
    for top, letter, text, row, legend in (
            (0.988, "a", "How often ITSure is wrong, against the error rate it was asked for", 0, same),
            (0.482, "b", "Right names against wrong names, at different settings", 1, by)):
        fig.text(0.012, top, letter, fontsize=10, fontweight="bold", va="top")
        fig.text(0.04, top - 0.002, text, fontsize=8.5, va="top")
        lines = {label: line for ax in axes[row] for line, label in zip(*ax.get_legend_handles_labels())}
        shown = [x for x in legend if x in lines]
        fig.legend([lines[x] for x in shown], [legend[x] for x in shown], loc="upper left", ncols=3, bbox_to_anchor=(0.036, top - 0.036),
                   frameon=False, handlelength=2, columnspacing=1.8, borderpad=0, borderaxespad=0)
    fig.savefig(out, dpi=300, facecolor="white")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
