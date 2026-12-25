#!/usr/bin/env python3
"""How much do the results depend on the random choice behind a reference?

  python3 tools/draws.py UNITE_ITS2.fasta MY_ITS2.fasta [--draws 10] [--error-rate 0.10] [--threads 32]

The paper, and itsure build --as-paper, hold out one random species of every genus and split those
sequences into two random halves. This script makes that choice again and again at genus rank, with
the seeds of the paper and then with 0, 1, 2 and so on, and decides on the same sequences each time.
Your sequences are searched only once.
"""

import argparse
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from itsure import Problem                                                       # noqa: E402
from itsure.decide import Limits                                                 # noqa: E402
from itsure.identify import OUTCOMES, read_sequences                             # noqa: E402
from itsure.reference import calibrate_as_paper, read_unite                      # noqa: E402
from itsure.search import SHORTEST, best_matches, default_threads                # noqa: E402
from itsure.unite import GENUS, PAPER_SEEDS                                      # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("unite")
    p.add_argument("sequences")
    p.add_argument("--draws", type=int, default=10)
    p.add_argument("--error-rate", type=float, default=0.10)
    p.add_argument("--threads", type=int, default=default_threads())
    a = p.parse_args()

    records, sequence_of = read_unite(a.unite, {})
    ids = sorted(records)
    sequences = [s for s in read_sequences(a.sequences)[1] if len(s) >= SHORTEST]
    matches = [{} for _ in sequences]
    for q, m, _ in best_matches(sequences, [sequence_of[i] for i in ids], [records[i][GENUS] for i in ids], a.threads):
        matches[q] = m

    print(f"{len(sequences):,} sequences, genus rank, error rate {a.error_rate:g}\n")
    print("choice      held out  absent to  width   " + "".join(f"{o:>12}" for o in OUTCOMES))
    runs = []
    for label, seeds in [("paper", PAPER_SEEDS)] + [(f"seed {k}", dict.fromkeys(PAPER_SEEDS, k)) for k in range(a.draws)]:
        rows = calibrate_as_paper(records, sequence_of, "genus", seeds, a.threads)
        x = Limits([(use, best, own, weight) for _, use, _, _, best, own, weight in rows], a.error_rate,
                   as_paper=True)
        runs.append([x.decide(m)[0] for m in matches])
        c, tenth = Counter(runs[-1]), lambda v: "never" if v is None else f"{v / 10:.1f}"
        print(f"{label:10}{len(rows):10,}{tenth(x.absent_to):>11}{tenth(x.width):>7}   "
              + "".join(f"{c[o] / len(sequences):12.1%}" for o in OUTCOMES), flush=True)

    differ = lambda x, y: sum(i != j for i, j in zip(x, y)) / len(sequences)
    pairs = [differ(x, y) for k, x in enumerate(runs) for y in runs[:k]]
    moved = sum(len(set(column)) > 1 for column in zip(*runs)) / len(sequences)
    if pairs:
        print(f"\nTwo choices disagree on {sum(pairs) / len(pairs):.1%} of the sequences on average (most: {max(pairs):.1%}).")
        print(f"{moved:.1%} of the sequences do not get the same outcome with all {len(runs)}.")


if __name__ == "__main__":
    try:
        main()
    except Problem as e:
        sys.exit(f"draws: {e}")
