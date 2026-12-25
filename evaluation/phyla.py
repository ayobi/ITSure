#!/usr/bin/env python3
"""How often is ITSure wrong in every phylum?

  python3 evaluation/phyla.py FOLDER [--level class] [--at-least 100]

FOLDER is what ageing.py wrote. Counts the same decisions as part 1 of its summary, apart for every phylum
(or class, or order) with at least 100 test sequences whose species, genus or family is in the reference.
"""

import argparse
import csv
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ageing import CALIBRATED, PLURAL, RATES, WRONG, interval, percent                     # noqa: E402
from itsure.unite import RANKS, is_name                                                   # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("folder")
    p.add_argument("--level", choices=RANKS[1:4], default="phylum")
    p.add_argument("--at-least", type=int, default=100, metavar="N")
    a = p.parse_args()
    groups = {rank: defaultdict(list) for rank in CALIBRATED}
    with open(os.path.join(a.folder, "test.tsv"), newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            name = r["lineage"].split(";")[RANKS.index(a.level)]
            if r["in_reference"] == "1":
                groups[r["rank"]][name if is_name(name) else f"no {a.level} name"].append(r)

    print("Wrong decisions of ITSure, with a 95% interval from drawing whole species, genera or families")
    for rank in CALIBRATED:
        print(f"\n{f'{rank} rank':24}{'sequences':>10}{PLURAL[rank]:>10}" + "".join(f"{percent(r):>22}" for r in RATES))
        rest = []
        for name, rows in sorted(groups[rank].items(), key=lambda x: -len(x[1])):
            if len(rows) < a.at_least:
                rest += rows
            else:
                line(name, rows)
        if rest:
            line("all others", rest)


def line(name, rows):
    cells = []
    for rate in RATES:
        wrong = [r[f"itsure_{percent(rate)}"] in WRONG for r in rows]
        low, high = interval([r["truth"] for r in rows], wrong)
        cells.append(f"{sum(wrong) / len(rows):.1%} ({low:.1%}-{high:.1%})")
    print(f"  {name:22}{len(rows):10,}{len({r['truth'] for r in rows}):10,}" + "".join(f"{c:>22}" for c in cells))


if __name__ == "__main__":
    main()
