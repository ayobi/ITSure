#!/usr/bin/env python3
"""The ageing test: does the error rate hold for sequences that UNITE added later?

  python3 evaluation/ageing.py OLD_ITS2.fasta NEW_ITS2.fasta -o FOLDER [--threads 32]

Both files are UNITE general releases for Fungi, cut to ITS2. The old release is the reference.
The test sequences are those that are named in the new release and that the reference does not hold.
ITSure decides on them at species, genus and family rank, and the names in the new release are the
answers.

Taxa get renamed between releases. So that a new name does not count as a mistake, the reference is
given the names of the new release. One line of the results shows the same sequences with the names
as they were released, where every renamed taxon counts as wrong.

Two ways to draw the list of candidates are compared:
  ITSure      a limit on how many points a candidate is behind the best match, and one on how many
              times as far from the sequence it is
  one limit   only the first one, as in the paper and in ITSure 0.3.0

Two common ways to name sequences are run on the same data: the name of the best match if it is
close enough, and SINTAX in vsearch if its bootstrap support is high enough.

The README in this folder says what was decided before the first runs, and what came out.
"""

import argparse
import csv
import os
import re
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from itsure import Problem, __version__                                                   # noqa: E402
from itsure.decide import Limits, shared_name                                             # noqa: E402
from itsure.reference import CALIBRATED, calibrate, read_unite                            # noqa: E402
from itsure.search import SHORTEST, best_matches, default_threads, find_vsearch           # noqa: E402
from itsure.unite import GENUS, LETTERS, RANKS, SPECIES, is_name, is_species_name         # noqa: E402

COLUMN = {rank: RANKS.index(rank) for rank in CALIBRATED}
PLURAL = {"species": "species", "genus": "genera", "family": "families"}
BELOW = {"genus": "species", "family": "genus"}
RATES = (0.05, 0.10, 0.20)
MORE_RATES = (0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50)
FINE_RATES = tuple(k / 100 for k in range(1, 51))
LISTS = ("ITSure", "one limit")
OLD_NAMES = "names as released"
CUTOFFS = {"species": (1000, 990, 980, 970), "genus": (970, 950, 930, 900), "family": (900, 870, 850, 800)}
SUPPORT = (1.00, 0.95, 0.80, 0.50)
WRONG = ("other", "missed", "absent")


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


def taxon(names, rank):
    """The name at a rank, "" if it is not a real one."""
    name = names[COLUMN[rank]]
    return name if rank != "species" or is_species_name(name) else ""


def lineages(records, rank):
    """{taxon: names down to it}, blank where a name is not real or not the same for all."""
    seen = defaultdict(set)
    for names in records.values():
        if taxon(names, rank):
            seen[taxon(names, rank)].add(tuple(x if is_name(x) else "" for x in names[:COLUMN[rank] + 1]))
    return {t: tuple(x[0] if len(set(x)) == 1 else "" for x in zip(*rows)) for t, rows in seen.items()}


def judge(limits, matches, truth):
    """(what happened, candidates). truth is None if the taxon is not in the reference."""
    outcome, candidates = limits.decide(matches)
    if outcome == "absent":
        return "absent", []
    listed = truth is not None and (candidates is None or truth in candidates)
    if outcome == "identified":
        return ("right" if listed else "other"), candidates
    return ("listed" if listed or truth is None else "missed"), candidates


def sintax(sequences, references, names, threads):
    """{sequence number: {rank: (name, support)}} from SINTAX in vsearch."""
    code, back = {}, []                                   # names as plain codes, so no character can confuse it
    with tempfile.TemporaryDirectory(prefix="itsure_") as tmp:
        db, queries, out = (os.path.join(tmp, x) for x in ("db.fasta", "queries.fasta", "out.tsv"))
        with open(db, "w") as fh:
            for i, sequence in enumerate(references):
                tax = []
                for letter, name in zip(LETTERS, names[i]):
                    if letter != "s" or is_species_name(name):
                        key = letter, name
                        if key not in code:
                            code[key] = len(back)
                            back.append(name)
                        tax.append(f"{letter}:n{code[key]}")
                fh.write(f">{i};tax={','.join(tax)};\n{sequence}\n")
        with open(queries, "w") as fh:
            fh.writelines(f">{i}\n{s}\n" for i, s in enumerate(sequences))
        subprocess.run([find_vsearch()[0], "--sintax", queries, "--db", db, "--tabbedout", out, "--randseed", "1",
                        "--threads", str(threads), "--quiet"], check=True, stderr=subprocess.DEVNULL)
        found = {}
        with open(out) as fh:
            for line in fh:
                query, *rest = line.rstrip("\n").split("\t")
                hits = {a: (back[int(n)], float(p)) for a, n, p in re.findall(r"([a-z]):n(\d+)\(([\d.]+)\)", rest[0] if rest else "")}
                found[int(query)] = {rank: hits[rank[0]] for rank in CALIBRATED if rank[0] in hits}
    return found


def interval(groups, wrong, times=2000, seed=1):
    """95% interval of the share of wrong decisions, drawing whole taxa."""
    import numpy
    count, bad = Counter(groups), Counter(g for g, w in zip(groups, wrong) if w)
    names = sorted(count)
    n, b = numpy.array([count[g] for g in names], float), numpy.array([bad[g] for g in names], float)
    pick = numpy.random.default_rng(seed).integers(0, len(names), (times, len(names)))
    return numpy.percentile(b[pick].sum(1) / n[pick].sum(1), [2.5, 97.5])


def percent(rate):
    return f"{rate:.0%}"


def share(some, of):
    return f"{len(some) / len(of):.1%}" if of else "-"


def tenths(value):
    return "never" if value is None else f"{value / 10:.1f}"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("old", help="the older release, cut to ITS2")
    p.add_argument("new", help="the newer release, cut to ITS2")
    p.add_argument("-o", "--output", required=True, metavar="FOLDER")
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
    ids, test = sorted(old), sorted(i for i in new if i not in old and len(new_sequence[i]) >= SHORTEST)
    if not test:
        raise Problem("the new release holds no named sequence that the old one lacks.")

    # calibration
    limits, fine = {rank: {} for rank in CALIBRATED}, {}
    as_limits = lambda rows, rate, name: Limits([(use, best, own, weight) for _, use, _, _, best, own, weight in rows], rate,
                                                as_paper=name == "one limit")
    tell("calibration (the longest step)")
    every = calibrate(now, old_sequence, a.threads)
    tell("the same with the names as released")
    released = calibrate(old, old_sequence, a.threads)
    for rank in CALIBRATED:
        fine[rank] = {(name, r): as_limits(every[rank], r, name) for name in LISTS for r in FINE_RATES}
        limits[rank].update({("ITSure", r): fine[rank]["ITSure", r] for r in MORE_RATES})
        limits[rank].update({("one limit", r): fine[rank]["one limit", r] for r in RATES})
        limits[rank].update({(OLD_NAMES, r): as_limits(released[rank], r, OLD_NAMES) for r in RATES})
    with open(os.path.join(a.output, "calibration.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(("rank", "id", "taxon", "best", "own", "weight"))
        w.writerows((r, i, t, best, own, f"{weight:.6g}") for rank in CALIBRATED for r, _, i, t, best, own, weight in every[rank])

    # decisions
    tell(f"searching {len(test):,} test sequences")
    held = {rank: {taxon(n, rank) for n in now.values()} - {""} for rank in CALIBRATED}
    above = {rank: lineages(now, rank) for rank in CALIBRATED}
    reach = {rank: max(x.width or 0 for x in limits[rank].values()) for rank in CALIBRATED}
    label = [tuple(taxon(n[i], rank) for n in (now, old) for rank in CALIBRATED) for i in ids]
    results = {rank: [None] * len(test) for rank in CALIBRATED}

    def look(q, found, closest):
        by = [{} for _ in range(2 * len(CALIBRATED))]
        for names, identity in found.items():
            for x, t in zip(by, names):
                if t and identity > x.get(t, 0):
                    x[t] = identity
        for k, rank in enumerate(CALIBRATED):
            truth = taxon(new[test[q]], rank)
            if not truth:
                continue
            known, happened, shared = truth in held[rank], {}, {}
            order = sorted(by[k].values(), reverse=True)[:2] + [0, 0]
            near = [{t: v for t, v in x.items() if v >= max(x.values()) - reach[rank]} if x else x for x in (by[k], by[k + len(CALIBRATED)])]
            for (name, rate), x in limits[rank].items():
                what, candidates = judge(x, near[name == OLD_NAMES], truth if known else None)
                happened[name, rate] = what
                if name in LISTS and rate == 0.10 and what in ("listed", "missed") and candidates:
                    at, common, _ = shared_name(above[rank][c] for c in candidates)
                    if common and at != "kingdom":
                        shared[name] = at, new[test[q]][RANKS.index(at)] == common
            top = taxon(now[ids[closest]], rank) if closest is not None else ""
            results[rank][q] = dict(truth=truth, known=known, best=order[0], second=order[1], own=by[k].get(truth, 0),
                                    top=top, top_best=order[0], happened=happened, shared=shared)

    seen = set()
    for q, found, closest in best_matches([new_sequence[i] for i in test], [old_sequence[i] for i in ids], label, a.threads):
        look(q, found, closest)
        seen.add(q)
    for q in set(range(len(test))) - seen:
        look(q, {}, None)
    tell("SINTAX")
    guess = sintax([new_sequence[i] for i in test], [old_sequence[i] for i in ids], [now[i] for i in ids], a.threads)
    tell("done")

    # results
    say(f"AGEING TEST. ITSure {__version__}, vsearch {find_vsearch()[1]}")
    say(f"Reference: {os.path.basename(a.old)}, {len(old):,} sequences")
    say(f"Test: {len(test):,} sequences that are named in {os.path.basename(a.new)} and not in the reference")
    say(f"  {sum(i in old_sequence for i in test):,} of them were in the old release, but without a usable name")
    curves = []
    for rank in CALIBRATED:
        report(rank, results[rank], limits[rank], fine[rank], len(every[rank]), new, now, old, test, guess, curves, say)
    say()
    say(f"Time: {(time.time() - start) / 60:.0f} min with {a.threads} threads")

    with open(os.path.join(a.output, "test.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        shown = [(n, r) for n in LISTS for r in RATES]
        w.writerow(["rank", "id", "in_old_release", "lineage", "truth", "in_reference", "best", "second", "own", "closest", "sintax",
                    "support"] + [f"{n.replace(' ', '_')}_{percent(r)}".lower() for n, r in shown])
        for rank in CALIBRATED:
            for q, i in enumerate(test):
                r = results[rank][q]
                if r:
                    w.writerow([rank, i, int(i in old_sequence), ";".join(new[i]), r["truth"], int(r["known"]), r["best"], r["second"],
                                r["own"], r["top"], *guess.get(q, {}).get(rank, ("", 0))] + [r["happened"][x] for x in shown])
    with open(os.path.join(a.output, "names.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(("rank", "method", "setting", "right", "wrong", "missing_named_anyway", "in_reference", "missing"))
        w.writerows(curves)
    with open(os.path.join(a.output, "summary.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\nTables: test.tsv, calibration.tsv and names.tsv in {a.output}", file=sys.stderr)


def report(rank, results, limits, fine, calibration, new, now, old, test, guess, curves, say):
    """The results at one rank. Adds to curves how many names every method gives at every setting."""
    many, c = PLURAL[rank], COLUMN[rank]
    some = [q for q, r in enumerate(results) if r]
    yes, no = [q for q in some if results[q]["known"]], [q for q in some if not results[q]["known"]]
    truth = lambda q: results[q]["truth"]
    happened = lambda group, name, rate, *what: [q for q in group if results[q]["happened"][name, rate] in what]
    say(f"\n\n{'=' * 20} {rank.upper()} RANK {'=' * 20}")
    say(f"{len(some):,} test sequences have a {rank} name. In the reference: {len(yes):,}. Missing from it: {len(no):,}, "
        f"of {len({truth(q) for q in no}):,} {many}")
    say(f"{sum(taxon(old[i], rank) != taxon(now[i], rank) for i in old):,} reference sequences have another {rank} name now")
    if not yes:
        return

    say(f"\n1. {rank.upper()} IN THE REFERENCE: wrong decisions, with a 95% interval from drawing whole {many}")
    say(f"{'error rate asked for':28}" + "".join(f"{percent(r):>22}" for r in RATES))

    def wrong_line(name, group):
        cells = []
        for r in RATES:
            wrong = [results[q]["happened"][name, r] in WRONG for q in group]
            low, high = interval([truth(q) for q in group], wrong)
            cells.append(f"{sum(wrong) / len(group):.1%} ({low:.1%}-{high:.1%})")
        say(f"  {name:26}" + "".join(f"{x:>22}" for x in cells))

    say(f" all {len(yes):,}")
    for name in LISTS + (OLD_NAMES,):
        wrong_line(name, yes)
    if rank in BELOW:
        below = BELOW[rank]
        there = {taxon(n, below) for n in now.values()} - {""}
        kinds = {f"their {below} not in the reference": lambda t: t and t not in there,
                 f"their {below} in the reference": lambda t: t in there, f"no {below} name": lambda t: not t}
        for kind, fits in kinds.items():
            group = [q for q in yes if fits(taxon(new[test[q]], below))]
            if group:
                say(f" {len(group):,} with {kind}")
                for name in LISTS:
                    wrong_line(name, group)
    per = defaultdict(list)
    for q in yes:
        per[truth(q)].append(q)
    say(f" each of the {len(per):,} {many} counted once")
    for name in LISTS:
        say(f"  {name:26}" + "".join(f"{sum(len(happened(x, name, r, *WRONG)) / len(x) for x in per.values()) / len(per):>22.1%}" for r in RATES))

    say("\n2. WHAT HAPPENED TO THEM")
    say(f"{'':17}{f'right {rank}':>14}{f'wrong {rank}':>14}{'list with it':>14}{'list without':>14}{'absent':>9}   absent to  points  times")
    for name in LISTS:
        for r in RATES:
            x = limits[name, r]
            say(f"  {name:10}{percent(r):>5}" + "".join(f"{share(happened(yes, name, r, what), yes):>{n}}" for what, n in
                (("right", 14), ("other", 14), ("listed", 14), ("missed", 14), ("absent", 9)))
                + f"{tenths(x.absent_to):>12}{tenths(x.width):>8}" + (f"{x.times:>7.1f}" if x.times else f"{'-':>7}"))

    if no:
        say(f"\n3. {rank.upper()} MISSING FROM THE REFERENCE (nothing is promised here)")
        say(f"{'':17}{'absent':>14}{'unresolved':>14}{f'wrong {rank}':>14}")
        for name in LISTS:
            for r in RATES:
                say(f"  {name:10}{percent(r):>5}" + "".join(f"{share(happened(no, name, r, what), no):>14}" for what in ("absent", "listed", "other")))

    say("\n4. NAMES SHARED BY ALL CANDIDATES at 10%: how many unresolved sequences got one, and how many of those names are right")
    say(f"{'':14}{f'{rank} in the reference':>40}{f'{rank} missing':>40}")
    say(f"{'':14}" + "".join(f"{name:>20}" for name in LISTS) * 2)
    for at in RANKS[c - 1:0:-1]:
        cells = []
        for group in (yes, no):
            for name in LISTS:
                given = [results[q]["shared"][name][1] for q in group if results[q]["shared"].get(name, ("",))[0] == at]
                cells.append(f"{len(given):,}" + (f" ({share([1 for ok in given if ok], given)})" if given else ""))
        say(f"  {at:12}" + "".join(f"{x:>20}" for x in cells))

    # names given, by every method at every setting
    name_of = {q: guess.get(q, {}).get(rank, ("", 0)) for q in some}
    lines = {name: [] for name in LISTS + ("best match", "SINTAX")}

    def count(method, setting, one, ok):
        """one: does this sequence get a name? ok: is it the right one?"""
        named = [q for q in some if one(q)]
        right = sum(ok(q) for q in named if results[q]["known"])
        known = sum(results[q]["known"] for q in named)
        lines[method].append((setting, right, known - right, len(named) - known))
        curves.append((rank, method, f"{setting:g}") + lines[method][-1][1:] + (len(yes), len(no)))

    pairs = {q: (results[q]["best"], results[q]["second"]) for q in some}
    for name in LISTS:
        for r in FINE_RATES:
            x = fine[name, r]
            one = {pair: x.decide({1: pair[0], 2: pair[1]} if pair[0] else {})[0] == "identified" for pair in set(pairs.values())}
            count(name, r, lambda q: one[pairs[q]], lambda q: results[q]["own"] == results[q]["best"])
    for cut in range(1000, 495, -5):
        count("best match", cut / 1000, lambda q: results[q]["best"] >= cut and results[q]["top"], lambda q: results[q]["top"] == truth(q))
    for k in range(100, 0, -1):
        count("SINTAX", k / 100, lambda q: name_of[q][1] >= k / 100 - 1e-9, lambda q: name_of[q][0] == truth(q))

    bad = lambda x: (x[2] + x[3]) / max(1, sum(x[1:]))
    say(f"\n5. {rank.upper()} NAMES GIVEN, against two common ways to name sequences")
    say(f"{'':24}{f'{rank} in the reference':>26}{f'{rank} missing':>17}{'wrong among all':>18}")
    say(f"{'':24}{'right':>13}{'wrong':>13}{'named anyway':>17}{'names given':>18}")
    of = lambda n, group: f"{n / len(group):.1%}" if group else "-"
    for method, settings, text in ([(LISTS[0], MORE_RATES, "ITSure {:.0%}"), (LISTS[1], RATES, "one limit {:.0%}"),
                                    ("best match", [x / 1000 for x in CUTOFFS[rank]], "best match >= {:.0%}"), ("SINTAX", SUPPORT, "SINTAX >= {:.2f}")]):
        for setting in settings:
            x = next(x for x in lines[method] if abs(x[0] - setting) < 1e-9)
            say(f"  {text.format(setting):22}{of(x[1], yes):>13}{of(x[2], yes):>13}{of(x[3], no):>17}{bad(x):>18.1%}")

    say("\n6. RIGHT NAMES AT THE SAME SHARE OF WRONG NAMES. Each method at its best setting that gives no larger share of wrong names")
    say(f"{'at most this wrong':24}" + "".join(f"{name:>13}" for name in ("SINTAX", "ITSure", "one limit", "best match")))
    for setting in (1.00, 0.99, 0.95, 0.90, 0.80, 0.70, 0.50):
        most = bad(next(x for x in lines["SINTAX"] if abs(x[0] - setting) < 1e-9))
        best = lambda method: of(max((x[1] for x in lines[method] if bad(x) <= most), default=0), yes)
        say(f"  {most:6.1%} (SINTAX {setting:.2f}) " + "".join(f"{best(method):>13}" for method in ("SINTAX", "ITSure", "one limit", "best match")))
    say(f"\nCalibration sequences: {calibration:,}")


if __name__ == "__main__":
    try:
        main()
    except Problem as e:
        sys.exit(f"ageing: {e}")
