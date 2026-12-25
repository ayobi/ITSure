#!/usr/bin/env python3
"""Compare an ITSure table with one from the paper's scripts (its-novelty v0.3.1).

  python3 tools/compare_v031.py my_asvs.tsv soil_itsx_a0.10_apply_a0.1.tsv

The second file is what conformal_tiers.py writes with --apply-best. Both must be made from the
same sequences and reference, at the same rank and error rate, and with the same random choices.
ITSure makes those of the paper unless it is told otherwise: prep_split.py --mode lso --seed 42 at
genus rank, and seed 0 for the other splits. Differences to expect then:

- Candidates that sit exactly on the edge. The scripts worked with decimals, and rounding
  sometimes dropped them. ITSure counts in whole tenths of a percent and keeps them.
- Sequences under 32 bases. vsearch does not search them. The scripts declared them absent;
  ITSure marks them as skipped.
"""

import csv
import sys


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(new_path, old_path):
    new = {r["sequence"]: r for r in read(new_path)}
    old = {r["query_id"]: r for r in read(old_path)}
    if set(new) != set(old):
        sys.exit(f"The tables hold different sequences: {len(set(new) - set(old))} only in {new_path}, "
                 f"{len(set(old) - set(new))} only in {old_path}")
    skipped = [i for i, r in new.items() if r["outcome"] == "skipped"]
    both = [i for i in new if new[i]["outcome"] != "skipped"]
    outcome = [i for i in both if new[i]["outcome"] != old[i]["tier"]]
    size = lambda i: -1 if new[i]["n_candidates"] == "NA" else int(new[i]["n_candidates"])
    lists = [i for i in both if size(i) != int(old[i]["set_size"])]
    longer = [i for i in lists if size(i) == -1 or size(i) > int(old[i]["set_size"]) >= 0]
    best = [i for i in both if abs(float(new[i]["best_identity"] or 0) - float(old[i]["best_identity"])) > 0.001]
    p = max((abs(float(new[i]["absence_p"]) - float(old[i]["absence_p_single"])) for i in both), default=0)
    print(f"{len(both):,} sequences compared" + (f", {len(skipped)} skipped as too short" if skipped else ""))
    print(f"  different outcome:         {len(outcome)}")
    print(f"  different candidate list:  {len(lists)}" + (f" (longer in ITSure: {len(longer)})" if lists else ""))
    print(f"  different best identity:   {len(best)}")
    print(f"  largest gap in absence_p:  {p:.2g}"
          + (" (so the calibration sequences are not the same)" if p > 0.0001 else ""))
    for i in outcome[:10]:
        print(f"    {i}: {old[i]['tier']} -> {new[i]['outcome']}; candidates {old[i]['candidates'][:60]} -> "
              f"{new[i]['candidates'][:60]}")
    return len(outcome), len(lists), len(longer), len(best)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
