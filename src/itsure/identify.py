"""Decisions for a file of sequences: one table row each, and a record of the run."""

import json
import os
from collections import Counter
from datetime import datetime

from . import Problem, __version__
from .decide import FLOOR, Limits, shared_name
from .fasta import NOT_DNA, looks_uncut, read_fasta, sha256
from .reference import UNCUT_LIMIT, Reference, percent
from .search import SHORTEST, best_matches, find_vsearch
from .unite import RANKS

COLUMNS = ("sequence", "outcome", "rank", "name", "best_identity", "n_candidates", "candidates",
           "absence_p", "closest_reference", "lineage", "note")
OUTCOMES = ("identified", "unresolved", "absent")
UNCUT = "still has 5.8S or LSU"
TOO_SHORT = f"too short to search (under {SHORTEST} bases)"
NO_MATCH = f"no match at {FLOOR // 10}% identity or more"
NO_MATCH_LIMIT = 0.20


def read_sequences(path):
    ids, sequences, seen = [], [], set()
    for header, sequence in read_fasta(path):
        i = header.split()[0] if header else ""
        if not i:
            raise Problem(f"sequence {len(ids) + 1} in {path} has no name")
        if i in seen:
            raise Problem(f"{path} has more than one sequence called {i}")
        odd = NOT_DNA.search(sequence)
        if odd:
            raise Problem(f"sequence {i} contains '{odd.group()}', which is not a DNA letter."
                          + (" Remove the gaps first." if odd.group() in "-." else ""))
        seen.add(i)
        ids.append(i)
        sequences.append(sequence)
    return ids, sequences


def identify(fasta, folder, out, rank="genus", error_rate=0.10, most=10, threads=1, force=False,
             say=print):
    """Write the table to out, and a record of the run next to it. Returns the record."""
    _, vsearch = find_vsearch()
    reference = Reference(folder)
    limits = Limits(reference.calibration(rank), error_rate, as_paper=reference.as_paper)
    ids, sequences = read_sequences(fasta)
    uncut = [looks_uncut(s) for s in sequences]
    if sum(uncut) > UNCUT_LIMIT * len(ids) and not force:
        raise Problem(f"{sum(uncut) / len(ids):.0%} of these sequences still contain 5.8S or LSU, so the error rate\n"
                      "would not hold. Cut them to ITS2 first, with ITSxRust or ITSx.\n"
                      "(--force runs them anyway.)")

    searched = [k for k, s in enumerate(sequences) if len(s) >= SHORTEST]
    say(f"Searching {len(searched):,} sequences against {reference.name}")
    found = {}
    for q, matches, closest in best_matches([sequences[k] for k in searched], reference.sequences,
                                            reference.taxa(rank), threads):
        outcome, candidates = limits.decide(matches)
        listed = (candidates or [])[:most or None]
        found[searched[q]] = (outcome, candidates, max(matches.values()), reference.ids[closest],
                              ",".join(f"{t}:{percent(matches[t])}" for t in listed))

    lineages = reference.lineages(rank)
    any_taxon = shared_name(lineages.values())
    rows = []
    for k, i in enumerate(ids):
        row = dict.fromkeys(COLUMNS, "")
        row["sequence"], notes = i, [UNCUT] if uncut[k] else []
        rows.append(row)
        if len(sequences[k]) < SHORTEST:
            row["outcome"] = "skipped"
            row["note"] = "; ".join(notes + [TOO_SHORT])
            continue
        if k in found:
            outcome, candidates, best, row["closest_reference"], row["candidates"] = found[k]
            row["best_identity"] = percent(best)
        else:
            (outcome, candidates), best = limits.decide({}), 0
            notes.append(NO_MATCH)
        row["outcome"] = outcome
        row["absence_p"] = f"{limits.absence_p(best):.5g}"
        if candidates is None:
            row["n_candidates"], row["candidates"] = "NA", "any"
            row["rank"], row["name"], row["lineage"] = any_taxon
        else:
            row["n_candidates"] = str(len(candidates))
            if candidates:
                row["rank"], row["name"], row["lineage"] = shared_name(lineages[t] for t in candidates)
        row["note"] = "; ".join(notes)

    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        fh.writelines("\t".join(row[c] for c in COLUMNS) + "\n" for row in rows)

    outcomes = Counter(row["outcome"] for row in rows)
    shared = Counter(row["rank"] for row in rows if row["outcome"] == "unresolved")
    record = {
        "itsure": __version__, "vsearch": vsearch, "run": datetime.now().isoformat(timespec="seconds"),
        "sequences": {"file": os.path.basename(fasta), "sha256": sha256(fasta), "number": len(ids)},
        "reference": {"name": reference.name, "sequences": len(reference.ids), "taxa": len(lineages),
                      **{x: reference.about[x] for x in ("built", "source", "sha256")}},
        "rank": rank, "error_rate": error_rate,
        "calibration": {**reference.about["calibration"], "sequences": reference.about["calibration_sequences"][rank]},
        "absent_at_or_below": None if limits.absent_to is None else limits.absent_to / 10,
        "points_behind": None if limits.width is None else limits.width / 10,
        "times_as_far": None if limits.times is None else round(limits.times, 3),
        "outcomes": {o: outcomes[o] for o in OUTCOMES + ("skipped",)},
        "unresolved_by_shared_rank": {r or "none": shared[r] for r in RANKS[::-1] + ("",) if shared[r]},
        "notes": {n: sum(n in row["note"] for row in rows) for n in (UNCUT, NO_MATCH)},
        "table": os.path.basename(out),
    }
    if limits.absent_to is None:
        record["nothing_absent_because"] = (
            "the reference has too few calibration sequences for this error rate" if limits.too_few else
            "too many calibration sequences match nothing themselves")
    with open(record_path(out), "w") as fh:
        json.dump(record, fh, indent=2)
        fh.write("\n")
    return record


def record_path(out):
    return (out[:-4] if out.endswith((".tsv", ".txt")) else out) + ".run.json"


def summary(record):
    """What the run found, as text for the screen."""
    searched = sum(record["outcomes"][o] for o in OUTCOMES) or 1
    rate = f"{100 * record['error_rate']:g}%"
    line = lambda name, n: f"  {name:11}{n:9,} {n / searched:7.1%}"
    text = [f"{record['rank'].capitalize()} rank, error rate {rate}, against {record['reference']['name']}", ""]
    text += [line(o, record["outcomes"][o]) for o in OUTCOMES]
    if record["outcomes"]["skipped"]:
        text.append(f"  {'skipped':11}{record['outcomes']['skipped']:9,}  ({TOO_SHORT})")
    if record["unresolved_by_shared_rank"]:
        text += ["", "Lowest rank shared by all candidates of the unresolved sequences:"]
        text += [line(r, n) for r, n in record["unresolved_by_shared_rank"].items()]
    text.append("")
    absent, points, times = (record[x] for x in ("absent_at_or_below", "points_behind", "times_as_far"))
    text.append(f"Absent: never at {rate}, because {record['nothing_absent_because']}." if absent is None else
                f"Absent: best match of {absent:.1f}% or lower.")
    text.append(f"Candidates: no limit at {rate}, because the reference has too few calibration sequences for it."
                if points is None else f"Candidates: at most {points:.1f} points behind the best match"
                + ("." if times is None else f", and at most {times:.1f} times as far."))
    if record["notes"][NO_MATCH] > NO_MATCH_LIMIT * searched:
        text += ["", f"CHECK: {record['notes'][NO_MATCH] / searched:.0%} of the sequences match nothing in the reference. "
                     "Are they fungal ITS2,\nand in the forward direction?"]
    return "\n".join(text)
