#!/usr/bin/env python3
"""The ageing test: does the error rate hold for sequences that UNITE added later?

  python3 evaluation/ageing.py OLD_ITS2.fasta NEW_ITS2.fasta -o FOLDER [--threads 32]

Both files are UNITE general releases for Fungi, cut to ITS2. The old release is the reference.
The test sequences are those with a genus name in the new release that the reference does not
hold. ITSure decides on them at genus rank, and the names in the new release are the answers.

Genera get renamed between releases. So that a new name does not count as a mistake, the reference
is given the names of the new release. One line of the results shows the same sequences with the
names as they were released, where every renamed genus counts as wrong.

Three calibrations are compared:
  paper    the one ITSure uses: one random species of every genus and two random halves, with the
           seeds of the paper. Ten other seeds show how much the random choice matters.
  every    every species is held out once, against all other sequences of the reference. There is no
           random choice and there are no halves. A genus with n species counts 1/n for each of
           its sequences, which is their weight in the paper's design on average.
  named    the same, but only with reference sequences that have a species name, as in the paper

The README in this folder says what was decided before the first run.
"""

import argparse
import csv
import os
import sys
import time
from collections import Counter, defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from itsure import Problem, __version__                                                   # noqa: E402
from itsure.decide import FLOOR, Limits, shared_name                                      # noqa: E402
from itsure.reference import calibrate, read_unite                                        # noqa: E402
from itsure.search import SHORTEST, best_matches, default_threads, find_vsearch           # noqa: E402
from itsure.unite import FAMILY, GENUS, PAPER_SEEDS, RANKS, SPECIES, is_name, is_species_name  # noqa: E402

RATES = (0.05, 0.10, 0.20)
CUTOFFS = (970, 950, 900)
WRONG = ("other", "missed", "absent")


class Weighted(Limits):
    """The limits when every calibration sequence serves both steps, each with its own weight."""

    def __init__(self, rows, error_rate):
        share, rows = 0.5 * error_rate, sorted(rows)
        total, below, k = 1 + sum(w for _, _, w in rows), 1.0, 0
        self.absent_to = None
        for identity in range(1001):
            while k < len(rows) and rows[k][0] <= identity:
                below += rows[k][2]
                k += 1
            if below / total > share:
                break
            self.absent_to = identity
        passed = sorted((best - (own or FLOOR), w) for best, own, w in rows
                        if self.absent_to is None or best > self.absent_to)
        need, so_far = (1 - share) * (1 + sum(w for _, w in passed)), 0.0
        self.width = None
        for gap, w in passed:
            so_far += w
            if so_far >= need:
                self.width = gap
                break


def new_names(old, new):
    """The old reference under the names of the new release.

    Sequences that are gone from the new release follow the others of their species. If there are
    none and their genus name is gone too, they follow the others of their genus.
    """
    species, genus = defaultdict(Counter), defaultdict(Counter)
    for i, names in old.items():
        if i in new:
            species[names[SPECIES]][tuple(new[i])] += 1
            genus[names[GENUS]][tuple(new[i][:SPECIES])] += 1
    current = {names[GENUS] for names in new.values()}
    out = {}
    for i, names in old.items():
        if i in new:
            out[i] = new[i]
        elif is_species_name(names[SPECIES]) and names[SPECIES] in species:
            out[i] = list(species[names[SPECIES]].most_common(1)[0][0])
        elif names[GENUS] not in current and names[GENUS] in genus:
            out[i] = list(genus[names[GENUS]].most_common(1)[0][0]) + [names[SPECIES]]
        else:
            out[i] = names
    return out


def every_species(records, sequence_of, threads):
    """Rows (id, weight, best, own, best among named, own among named), each species held out once."""
    ids = sorted(records)
    label = [(records[i][GENUS], records[i][SPECIES] if is_species_name(records[i][SPECIES]) else "") for i in ids]
    species_in = Counter(g for g, s in set(label) if s)
    queries = [k for k, (g, s) in enumerate(label) if s and species_in[g] > 1]
    found = [(0, 0, 0, 0)] * len(queries)
    for q, matches, _ in best_matches([sequence_of[ids[k]] for k in queries], [sequence_of[i] for i in ids], label, threads):
        me = label[queries[q]]
        x = [0, 0, 0, 0]
        for other, identity in matches.items():
            if other != me:
                same = other[0] == me[0]
                x[0] = max(x[0], identity)
                x[1] = max(x[1], identity) if same else x[1]
                if other[1]:
                    x[2] = max(x[2], identity)
                    x[3] = max(x[3], identity) if same else x[3]
        found[q] = tuple(x)
    return [(ids[k], 1 / species_in[label[k][0]]) + x for k, x in zip(queries, found)]


def lineages(records):
    seen = defaultdict(set)
    for names in records.values():
        seen[names[GENUS]].add(tuple(x if is_name(x) else "" for x in names[:SPECIES]))
    return {g: tuple(x[0] if len(set(x)) == 1 else "" for x in zip(*rows)) for g, rows in seen.items()}


def judge(limits, matches, truth):
    """(what happened, candidates). truth is None if the genus is not in the reference."""
    outcome, candidates = limits.decide(matches)
    if outcome == "absent":
        return "absent", []
    listed = truth is not None and (candidates is None or truth in candidates)
    if outcome == "identified":
        return ("right" if listed else "other"), candidates
    return ("listed" if listed or truth is None else "missed"), candidates


def interval(genus_of, wrong, times=2000, seed=1):
    """95% interval of the share of wrong decisions, drawing whole genera."""
    import numpy
    count, bad = Counter(genus_of), Counter(g for g, w in zip(genus_of, wrong) if w)
    names = sorted(count)
    n, b = numpy.array([count[g] for g in names], float), numpy.array([bad[g] for g in names], float)
    pick = numpy.random.default_rng(seed).integers(0, len(names), (times, len(names)))
    return numpy.percentile(b[pick].sum(1) / n[pick].sum(1), [2.5, 97.5])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("old", help="the older release, cut to ITS2")
    p.add_argument("new", help="the newer release, cut to ITS2")
    p.add_argument("-o", "--output", required=True, metavar="FOLDER")
    p.add_argument("--draws", type=int, default=10, help="how many other seeds to try (default: 10)")
    p.add_argument("--threads", type=int, default=default_threads())
    a = p.parse_args()
    os.makedirs(a.output, exist_ok=True)
    start, lines = time.time(), []

    def tell(text):
        print(f"[{(time.time() - start) / 60:5.1f} min] {text}", file=sys.stderr, flush=True)

    def say(text=""):
        print(text)
        lines.append(text)

    tell("reading the two releases")
    old, old_sequence = read_unite(a.old, {})
    new, new_sequence = read_unite(a.new, {})
    now = new_names(old, new)
    test = sorted(i for i in new if i not in old and len(new_sequence[i]) >= SHORTEST)
    if not test:
        raise Problem("the new release holds no named sequence that the old one lacks.")
    genera = {n[GENUS] for n in now.values()}
    species = {n[SPECIES] for n in now.values() if is_species_name(n[SPECIES])}
    known = [new[i][GENUS] in genera for i in test]
    kind = ["no species name" if not is_species_name(new[i][SPECIES]) else
            "species in the reference" if new[i][SPECIES] in species else "new species" for i in test]

    # calibration
    limits, sizes = {}, {}
    tell("calibration of the paper")
    rows = calibrate(now, old_sequence, "genus", PAPER_SEEDS, a.threads)
    halves = lambda some: [(half, best, own) for _, half, _, _, best, own in some]
    sizes["paper"] = len(rows)
    limits.update({("paper", r): Limits(halves(rows), r) for r in RATES})
    rows = calibrate(old, old_sequence, "genus", PAPER_SEEDS, a.threads)
    limits.update({("paper, old names", r): Limits(halves(rows), r) for r in RATES})
    for k in range(a.draws):
        tell(f"the same with seed {k}")
        rows = calibrate(now, old_sequence, "genus", dict.fromkeys(PAPER_SEEDS, k), a.threads)
        limits.update({(f"seed {k}", r): Limits(halves(rows), r) for r in RATES})
    tell("every species in turn (the longest step)")
    every = every_species(now, old_sequence, a.threads)
    sizes["every"] = len(every)
    limits.update({("every", r): Weighted([(x[2], x[3], x[1]) for x in every], r) for r in RATES})
    limits.update({("named", r): Weighted([(x[4], x[5], x[1]) for x in every], r) for r in RATES})
    with open(os.path.join(a.output, "every_species.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(("id", "genus", "species", "weight", "best", "own", "best_named", "own_named"))
        w.writerows((x[0], now[x[0]][GENUS], now[x[0]][SPECIES], f"{x[1]:.6g}") + x[2:] for x in every)

    # decisions
    tell(f"searching {len(test):,} test sequences")
    ids = sorted(old)
    label = [(now[i][GENUS], old[i][GENUS]) for i in ids]
    results = [None] * len(test)
    above = lineages(now)

    def look(q, found, closest):
        by_now, by_old = {}, {}
        for (g, h), identity in found.items():
            by_now[g] = max(identity, by_now.get(g, 0))
            by_old[h] = max(identity, by_old.get(h, 0))
        truth = new[test[q]][GENUS]
        happened, shared = {}, {}
        for (name, rate), x in limits.items():
            if name == "paper, old names":
                happened[name, rate] = judge(x, by_old, truth if known[q] else None)[0]
                continue
            what, candidates = judge(x, by_now, truth if known[q] else None)
            happened[name, rate] = what
            if name in ("every", "paper") and what in ("listed", "missed") and candidates:
                rank, common, _ = shared_name(above[c] for c in candidates)
                if common and rank != "kingdom":
                    shared[name, rate] = rank, new[test[q]][RANKS.index(rank)] == common
        order = sorted(by_now.values(), reverse=True) + [0, 0]
        top = now[ids[closest]][GENUS] if closest is not None else ""
        results[q] = dict(best=order[0], second=order[1], own=by_now.get(truth, 0), top=top, happened=happened, shared=shared)

    for q, found, closest in best_matches([new_sequence[i] for i in test], [old_sequence[i] for i in ids], label, a.threads):
        look(q, found, closest)
    for q, r in enumerate(results):
        if r is None:
            look(q, {}, None)
    tell("done")

    # results
    genus_of = [new[i][GENUS] for i in test]
    yes = [q for q in range(len(test)) if known[q]]
    no = [q for q in range(len(test)) if not known[q]]
    share = lambda some, of: f"{len(some) / len(of):.1%}" if of else "-"
    happened = lambda some, name, rate, *what: [q for q in some if results[q]["happened"][name, rate] in what]
    percent = lambda r: f"{r:.0%}"
    vs = find_vsearch()[1]
    say(f"AGEING TEST, genus rank. ITSure {__version__}, vsearch {vs}")
    say(f"Reference: {os.path.basename(a.old)}, {len(old):,} sequences, {len(genera):,} genera")
    say(f"  {sum(old[i][GENUS] != now[i][GENUS] for i in old):,} of them have another genus name in {os.path.basename(a.new)}")
    say(f"Test: {len(test):,} sequences with a genus name in {os.path.basename(a.new)} that are not in the reference")
    say(f"  {sum(i in old_sequence for i in test):,} were in the old release, but without a usable name")
    say(f"  genus in the reference: {len(yes):,} (" + "; ".join(f"{k}: {n:,}" for k, n in sorted(Counter(kind[q] for q in yes).items())) + ")")
    say(f"  genus missing from it:  {len(no):,}, of {len({genus_of[q] for q in no}):,} genera")
    say()
    say("1. GENUS IN THE REFERENCE. Wrong decisions, with a 95% interval from drawing whole genera")
    say(f"{'error rate asked for':28}" + "".join(f"{percent(r):>22}" for r in RATES))

    def wrong_line(name, some):
        cells = []
        for r in RATES:
            wrong = [results[q]["happened"][name, r] in WRONG for q in some]
            low, high = interval([genus_of[q] for q in some], wrong)
            cells.append(f"{sum(wrong) / len(some):.1%} ({low:.1%}-{high:.1%})")
        say(f"  {name:26}" + "".join(f"{c:>22}" for c in cells))

    say(f" all {len(yes):,}")
    for name in ("paper", "every", "named"):
        wrong_line(name, yes)
    if a.draws:
        cells = []
        for r in RATES:
            x = [len(happened(yes, f"seed {k}", r, *WRONG)) / len(yes) for k in range(a.draws)]
            cells.append(f"{min(x):.1%} to {max(x):.1%}")
        say(f"  {f'paper, {a.draws} other seeds':26}" + "".join(f"{c:>22}" for c in cells))
    say(f"  {'paper, names as released':26}" + "".join(f"{share(happened(yes, 'paper, old names', r, *WRONG), yes):>22}" for r in RATES))
    for k in ("new species", "species in the reference", "no species name"):
        some = [q for q in yes if kind[q] == k]
        if some:
            say(f" {len(some):,}, {k}")
            for name in ("paper", "every"):
                wrong_line(name, some)
    per = defaultdict(list)
    for q in yes:
        per[genus_of[q]].append(q)
    say(f" every one of the {len(per):,} genera counted once")
    for name in ("paper", "every"):
        say(f"  {name:26}" + "".join(
            f"{sum(len(happened(x, name, r, *WRONG)) / len(x) for x in per.values()) / len(per):>22.1%}" for r in RATES))
    say()
    say("2. WHAT HAPPENED TO THEM")
    say(f"{'':14}{'right genus':>13}{'wrong genus':>13}{'list with it':>14}{'list without':>14}{'absent':>9}   absent to  width")
    tenths = lambda v: "never" if v is None else f"{v / 10:.1f}"
    for name in ("paper", "every", "named"):
        for r in RATES:
            x = limits[name, r]
            say(f"  {name:7}{percent(r):>5}" + "".join(f"{share(happened(yes, name, r, what), yes):>{n}}" for what, n in
                (("right", 13), ("other", 13), ("listed", 14), ("missed", 14), ("absent", 9)))
                + f"{tenths(x.absent_to):>12}{tenths(x.width):>7}")
    say()
    say("3. GENUS MISSING FROM THE REFERENCE (nothing is promised here)")
    say(f"{'':14}{'absent':>13}{'unresolved':>13}{'wrong genus':>14}")
    for name in ("paper", "every"):
        for r in RATES:
            say(f"  {name:7}{percent(r):>5}" + "".join(f"{share(happened(no, name, r, what), no):>{n}}" for what, n in
                (("absent", 13), ("listed", 13), ("other", 14))))
    say()
    say("4. NAMES SHARED BY ALL CANDIDATES, for unresolved sequences ('every', 10%)")
    say(f"{'':14}{'genus in the reference':>28}{'genus missing':>28}")
    say(f"{'':14}{'given':>14}{'right':>14}{'given':>14}{'right':>14}")
    for rank in ("family", "order", "class", "phylum"):
        cells = []
        for some in (yes, no):
            given = [results[q]["shared"]["every", 0.10] for q in some if ("every", 0.10) in results[q]["shared"]]
            given = [ok for x, ok in given if x == rank]
            cells += [f"{len(given):,}", share([1 for ok in given if ok], given)]
        say(f"  {rank:12}" + "".join(f"{c:>14}" for c in cells))
    say()
    say("5. AGAINST A FIXED CUTOFF: the genus of the best match, if it is close enough")
    say(f"{'':14}{'genus in the reference':>26}{'genus missing':>16}{'wrong among all':>18}")
    say(f"{'':14}{'right':>13}{'wrong':>13}{'named anyway':>16}{'genus names given':>18}")
    for c in CUTOFFS:
        named = lambda some: [q for q in some if results[q]["best"] >= c]
        good = [q for q in named(yes) if results[q]["top"] == genus_of[q]]
        bad = len(named(yes)) - len(good) + len(named(no))
        say(f"  best >= {c / 10:.0f}%{share(good, yes):>12}{(len(named(yes)) - len(good)) / len(yes):>13.1%}{share(named(no), no):>16}"
            f"{bad / max(1, bad + len(good)):>18.1%}")
    for name in ("paper", "every"):
        for r in RATES:
            good, bad = happened(yes, name, r, "right"), happened(yes, name, r, "other")
            wrong = len(bad) + len(happened(no, name, r, "other"))
            say(f"  {name:7}{percent(r):>5}{share(good, yes):>12}{share(bad, yes):>13}{share(happened(no, name, r, 'other'), no):>16}"
                f"{wrong / max(1, wrong + len(good)):>18.1%}")
    say()
    say(f"Calibration sequences: every {sizes['every']:,}, paper {sizes['paper']:,}. Time: {(time.time() - start) / 60:.0f} min")

    with open(os.path.join(a.output, "test.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        shown = [(n, r) for n in ("every", "named", "paper") for r in RATES]
        w.writerow(["id", "in_old_release", "family", "genus", "species", "genus_in_reference", "species_is", "best", "second", "own",
                    "closest_genus"] + [f"{n}_{percent(r)}" for n, r in shown])
        for q, i in enumerate(test):
            r = results[q]
            w.writerow([i, int(i in old_sequence), new[i][FAMILY], new[i][GENUS], new[i][SPECIES], int(known[q]), kind[q],
                        r["best"], r["second"], r["own"], r["top"]] + [r["happened"][x] for x in shown])
    with open(os.path.join(a.output, "summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\nTables: {a.output}/test.tsv and {a.output}/every_species.tsv", file=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except Problem as e:
        sys.exit(f"ageing: {e}")
