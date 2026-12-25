#!/usr/bin/env python3
"""Does the error rate hold for new sequences that are just like the calibration sequences?

  python3 evaluation/halves.py ageing/calibration.tsv [--draws 200]

calibration.tsv is written by ageing.py. It holds the reference sequences whose own species (their own genus,
for family rank) was left out before they were matched. This script draws half of the genera at random (half
of the families, for family rank), sets the limits with their sequences, decides on the sequences of the other
half, and does all that again and again.

Every sequence counts with its weight, in the calibration and in the result. So the result is how often ITSure
is wrong when one species of every genus goes missing at random (one genus of every family, for family rank).
The interval is the range of the middle 95% of the draws.
"""

import argparse
import csv
import os
import sys
from collections import defaultdict

import numpy

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from itsure.decide import BOTH, FLOOR, HALF, Limits                                       # noqa: E402

RATES = (0.05, 0.10, 0.20)


def wrong(limits, best, own):
    """Which of these sequences are declared absent, or get a list without their own taxon?"""
    absent = best <= (-1 if limits.absent_to is None else limits.absent_to)
    if limits.width is None:
        return absent
    near = lambda s: (best - s <= limits.width) & ((1000 - s + HALF) / (1000 - best + HALF) <= limits.times)
    return absent | ~(near(FLOOR) | near(numpy.maximum(own, FLOOR)))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("calibration")
    p.add_argument("--draws", type=int, default=200)
    a = p.parse_args()
    rows, genus = defaultdict(list), {}
    with open(a.calibration, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows[r["rank"]].append((r["id"], r["taxon"], int(r["best"]), int(r["own"]), float(r["weight"])))
            if r["rank"] == "genus":
                genus[r["id"]] = r["taxon"]

    print(f"{a.draws} draws. Wrong decisions among the sequences of the other half, and the middle 95% of the draws\n")
    print(f"{'error rate asked for':24}" + "".join(f"{r:>22.0%}" for r in RATES))
    for rank in ("species", "genus", "family"):
        ids, taxa, best, own, weight = zip(*rows[rank])
        group = numpy.array([genus[i] for i in ids] if rank == "species" else taxa)
        best, own, weight = numpy.array(best), numpy.array(own), numpy.array(weight)
        groups, rng, found = numpy.unique(group), numpy.random.default_rng(1), []
        for _ in range(a.draws):
            first = numpy.isin(group, rng.choice(groups, len(groups) // 2, replace=False))
            calibration = [(BOTH, *x) for x in zip(best[first].tolist(), own[first].tolist(), weight[first].tolist())]
            other = ~first
            found.append([numpy.average(wrong(Limits(calibration, r), best[other], own[other]), weights=weight[other]) for r in RATES])
        found = numpy.array(found)
        low, high = numpy.percentile(found, [2.5, 97.5], axis=0)
        print(f"{rank:8}{len(groups):6,} {'families' if rank == 'family' else 'genera':9}"
              + "".join(f"{f'{m:.1%} ({x:.1%}-{y:.1%})':>22}" for m, x, y in zip(found.mean(0), low, high)), flush=True)


if __name__ == "__main__":
    main()
