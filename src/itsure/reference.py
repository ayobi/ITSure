"""References: the sequences to search, their names, and the calibration that belongs to them.

A reference is a folder:

  reference.fasta.gz   ITS2 sequences
  taxonomy.tsv.gz      their names, kingdom to species (blank where UNITE gives no real name)
  calibration.tsv.gz   one row per calibration sequence and rank
  itsure.json          where it came from, how it was made, and checksums of the other three

The calibration only holds for the sequences it was made with, so the checksums are checked
every time a reference is used.
"""

import gzip
import hashlib
import json
import os
import shutil
import tempfile
import time
from collections import Counter, defaultdict
from datetime import date

from . import Problem, __version__
from .decide import ABSENCE, BOTH, WIDTH
from .fasta import read_fasta, sha256, share_uncut
from .search import best_matches, find_vsearch
from .unite import (FAMILY, GENUS, HOLD_OUT, PAPER_SEEDS, RANKS, SPECIES, clean_species, is_name,
                    is_species_name, parse_header)

FORMAT = 2
UNCUT_LIMIT = 0.20
FEW = 100           # weight of the calibration sequences below which the error rate gets coarse
FILES = {"reference.fasta": "reference.fasta.gz", "taxonomy.tsv": "taxonomy.tsv.gz",
         "calibration.tsv": "calibration.tsv.gz"}
CALIBRATED = ("species", "genus", "family")
AS_PAPER, IN_TURN = "as in the paper", "every taxon held out in turn"


def tenths(text):
    return int(text.replace(".", ""))


def percent(score):
    return f"{score / 10:.1f}"


# ---------- building ----------

def read_unite(path, counts):
    """{id: names} and {id: sequence} for the sequences with a real genus and family."""
    names_of, sequence_of = {}, {}
    counts.update(read=0, repeated_ids=0, names_cleaned=0)
    for header, sequence in read_fasta(path):
        i, names = parse_header(header)
        species = clean_species(names[SPECIES])
        counts["read"] += 1
        counts["repeated_ids"] += i in names_of
        counts["names_cleaned"] += species != names[SPECIES]
        names[SPECIES] = species
        names_of[i], sequence_of[i] = names, sequence      # as in the paper, the last one stays
    kept = {i: n for i, n in names_of.items() if is_name(n[GENUS]) and is_name(n[FAMILY])}
    if not kept:
        raise Problem(f"no sequence in {path} has a genus and a family. ITSure needs UNITE headers,\n"
                      "such as >Name|Accession|SH|refs|k__Fungi;p__...;f__Family;g__Genus;s__Genus_species")
    counts.update(kept=len(kept), with_species=sum(is_species_name(n[SPECIES]) for n in kept.values()))
    return kept, sequence_of


# Both kinds of calibration give rows of (rank, use, id, taxon, best, own, weight): how well a
# sequence matches the rest of the reference, over all taxa and for its own taxon.

def calibrate(records, sequence_of, threads):
    """Hold out every taxon in turn. Rows for all three ranks.

    Every sequence is matched against all the others. For genus rank the matches to its own
    species are left out, and for family rank those to its own genus, as if they were missing
    from the reference. For species rank only the sequence itself is left out.

    The paper made a random choice instead: one species of every genus, one genus of every
    family, one sequence of every genus. The weights are the chances of each sequence in that
    choice, so on average nothing changes, but there is no luck in it.
    """
    ids = sorted(records)
    label = [(records[i][FAMILY], records[i][GENUS],
              records[i][SPECIES] if is_species_name(records[i][SPECIES]) else "") for i in ids]
    genera, species, size = defaultdict(set), defaultdict(set), Counter()
    for family, genus, name in label:
        genera[family].add(genus)
        if name:
            species[genus].add(name)
            size[genus, name] += 1
    several = Counter(genus for (genus, _), n in size.items() if n > 1)     # species with two sequences or more

    sequences = [sequence_of[i] for i in ids]
    found = [(0,) * 6] * len(ids)
    for q, matches, _ in best_matches(sequences, sequences, label, threads, not_itself=True):
        family, genus, name = label[q]
        s_best = s_own = g_best = g_own = f_best = f_own = 0
        for (other_family, other_genus, other_name), identity in matches.items():
            if other_name:
                s_best = max(s_best, identity)
                if other_name == name:
                    s_own = max(s_own, identity)
            if other_genus != genus:
                g_best = max(g_best, identity)
                f_best = max(f_best, identity)
                if other_family == family:
                    f_own = max(f_own, identity)
            elif other_name != name:
                g_best = max(g_best, identity)
                g_own = max(g_own, identity)
        found[q] = s_best, s_own, g_best, g_own, f_best, f_own

    rows = {rank: [] for rank in CALIBRATED}
    for i, (family, genus, name), best_own in zip(ids, label, found):
        if name and len(species[genus]) > 1:
            if size[genus, name] > 1:
                rows["species"].append(("species", BOTH, i, name) + best_own[:2]
                                       + (1 / several[genus] / size[genus, name],))
            rows["genus"].append(("genus", BOTH, i, genus) + best_own[2:4] + (1 / len(species[genus]),))
        if len(genera[family]) > 1:
            rows["family"].append(("family", BOTH, i, family) + best_own[4:] + (1 / len(genera[family]),))
    return rows


def calibrate_as_paper(records, sequence_of, rank, seeds, threads):
    """Hold out one random taxon each, and split those sequences into two random halves.

    The first half serves the absence test and the second the width. seeds: the random seeds for
    this rank and for the halves, as in PAPER_SEEDS.
    """
    import numpy

    hold_out, need_species = HOLD_OUT[rank]
    column = RANKS.index(rank)
    if need_species:
        records = {i: n for i, n in records.items() if is_species_name(n[SPECIES])}
    held = hold_out(records, seeds[rank])
    left = sorted(i for i in records if i not in held)
    held = sorted(held)
    best_own = [(0, 0)] * len(held)
    if held:
        for q, best, _ in best_matches([sequence_of[i] for i in held], [sequence_of[i] for i in left],
                                       [records[i][column] for i in left], threads):
            best_own[q] = max(best.values()), best.get(records[held[q]][column], 0)
    order = numpy.random.default_rng(seeds["halves"]).permutation(len(held))
    first = set(order[:len(held) // 2].tolist())
    return [(rank, ABSENCE if q in first else WIDTH, i, records[i][column]) + best_own[q] + (1,)
            for q, i in enumerate(held)]


def build(fasta, out, name=None, as_paper=False, seed=None, threads=1, force=False, say=print):
    """Make a reference folder from a UNITE FASTA file already cut to ITS2.

    as_paper: calibrate as in the paper, with its random seeds or with seed.
    """
    if os.path.exists(out) and not force:
        raise Problem(f"{out} already exists. Choose another name, or add --force to replace it.")
    if seed is not None and not as_paper:
        raise Problem("--seed only goes with --as-paper. Otherwise nothing is random.")
    _, vsearch = find_vsearch()
    start, counts = time.time(), {}
    say(f"Reading {fasta}")
    records, sequence_of = read_unite(fasta, counts)
    uncut = share_uncut([sequence_of[i] for i in records])
    if uncut > UNCUT_LIMIT:
        raise Problem(f"{uncut:.0%} of these sequences still contain 5.8S or LSU. Cut them to ITS2 first,\n"
                      "for example with ITSx (the README has the command).")
    say(f"  {counts['kept']:,} of {counts['read']:,} sequences have a genus and a family")
    if counts["names_cleaned"]:
        say(f"  {counts['names_cleaned']:,} species names had a stray _sp at the end, now removed")

    if as_paper:
        seeds = dict(PAPER_SEEDS) if seed is None else dict.fromkeys(PAPER_SEEDS, seed)
        method = {"method": AS_PAPER, "seeds": seeds}
        found = {rank: calibrate_as_paper(records, sequence_of, rank, seeds, threads) for rank in CALIBRATED}
    else:
        method = {"method": IN_TURN}
        say(f"Matching all of them against each other, with {threads} threads. This is the slow part.")
        found = calibrate(records, sequence_of, threads)
    for rank in CALIBRATED:
        weight = sum(row[-1] for row in found[rank]) / (2 if as_paper else 1)         # for each of the two limits
        say(f"  {rank}: {len(found[rank]):,} calibration sequences" + (
            "" if weight >= FEW else ", too few for a fine error rate" if found[rank] else ", so no decisions at this rank"))
    rows = [row for rank in CALIBRATED for row in found[rank]]
    if not rows:
        raise Problem("there is nothing to calibrate with: no genus here has two species, and no\n"
                      "family has two genera.")

    ids = sorted(records)
    named = lambda n: [x if (is_species_name(x) if k == SPECIES else is_name(x)) else ""
                       for k, x in enumerate(n)]
    text = {
        "reference.fasta": "".join(f">{i}\n{sequence_of[i]}\n" for i in ids),
        "taxonomy.tsv": "\t".join(("id",) + RANKS) + "\n"
                        + "".join("\t".join([i] + named(records[i])) + "\n" for i in ids),
        "calibration.tsv": "rank\tuse\tid\ttaxon\tbest_identity\town_identity\tweight\n"
                           + "".join(f"{r}\t{u}\t{i}\t{t}\t{percent(b)}\t{percent(o)}\t{w:.6g}\n"
                                     for r, u, i, t, b, o, w in rows),
    }
    about = {
        "format": FORMAT,
        "name": name or os.path.basename(os.path.normpath(out)),
        "built": {"with": f"ITSure {__version__}", "vsearch": vsearch, "on": date.today().isoformat(),
                  "minutes": round((time.time() - start) / 60, 1), "threads": threads},
        "calibration": method,
        "source": {"file": os.path.basename(fasta), "sha256": sha256(fasta)},
        "sequences": counts,
        "calibration_sequences": {rank: len(found[rank]) for rank in CALIBRATED},
        "sha256": {k: hashlib.sha256(v.encode()).hexdigest() for k, v in text.items()},
    }
    parent = os.path.dirname(os.path.abspath(out))
    os.makedirs(parent, exist_ok=True)
    tmp = tempfile.mkdtemp(prefix=".itsure_", dir=parent)      # so a stopped run leaves no half reference
    try:
        for key, filename in FILES.items():
            data = text[key].encode()
            with open(os.path.join(tmp, filename), "wb") as fh:
                fh.write(gzip.compress(data, mtime=0) if filename.endswith(".gz") else data)
        with open(os.path.join(tmp, "itsure.json"), "w") as fh:
            json.dump(about, fh, indent=2)
            fh.write("\n")
        os.chmod(tmp, 0o755)
        if os.path.exists(out):
            if not os.path.isfile(os.path.join(out, "itsure.json")):
                raise Problem(f"{out} is not an ITSure reference, so it was left alone.")
            shutil.rmtree(out)
        os.rename(tmp, out)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return about


# ---------- using ----------

class Reference:
    """A reference folder, checked against its own checksums."""

    def __init__(self, folder):
        try:
            with open(os.path.join(folder, "itsure.json")) as fh:
                self.about = json.load(fh)
            if self.about.get("format") != FORMAT:
                raise Problem(f"{folder} was made with another version of ITSure. Build it again.")
            text = {}
            for key, filename in FILES.items():
                with open(os.path.join(folder, filename), "rb") as fh:
                    data = fh.read()
                text[key] = gzip.decompress(data) if filename.endswith(".gz") else data
        except FileNotFoundError as e:
            raise Problem(f"{folder} is not an ITSure reference: {os.path.basename(e.filename)} is missing.\n"
                          "Make one with: itsure build")
        except (ValueError, EOFError, OSError) as e:
            raise Problem(f"the reference in {folder} cannot be read: {e}")
        for key, data in text.items():
            if hashlib.sha256(data).hexdigest() != self.about["sha256"][key]:
                raise Problem(f"{FILES[key]} in {folder} has changed since the reference was built, so its\n"
                              "calibration no longer holds. Build or download the reference again.")
        lines = text["reference.fasta"].decode().split("\n")
        self.ids = [x[1:] for x in lines[0:-1:2]]
        self.sequences = lines[1::2]
        self._names = [x.split("\t")[1:] for x in text["taxonomy.tsv"].decode().split("\n")[1:-1]]
        self._calibration = [x.split("\t") for x in text["calibration.tsv"].decode().split("\n")[1:-1]]
        self.name = self.about["name"]
        self.as_paper = self.about["calibration"]["method"] == AS_PAPER

    def taxa(self, rank):
        """The taxon of each sequence at this rank, "" where it has no name."""
        column = RANKS.index(rank)
        return [n[column] for n in self._names]

    def calibration(self, rank):
        """(use, best, own, weight) for each calibration sequence at this rank."""
        rows = [(use, tenths(best), tenths(own), float(weight))
                for r, use, _, _, best, own, weight in self._calibration if r == rank]
        if not rows:
            raise Problem(f"this reference has no calibration sequences at {rank} rank.")
        return rows

    def lineages(self, rank):
        """{taxon: names from kingdom down to the taxon}.

        A name is blank where the reference has none, or where it files the taxon under two
        names. A blank is never reported as shared, so a disputed family is passed over.
        """
        column = RANKS.index(rank)
        seen = {}
        for names in self._names:
            if names[column]:
                seen.setdefault(names[column], set()).add(tuple(names[:column + 1]))
        return {taxon: tuple(x[0] if len(set(x)) == 1 else "" for x in zip(*rows))
                for taxon, rows in seen.items()}
