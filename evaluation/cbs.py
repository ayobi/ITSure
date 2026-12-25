#!/usr/bin/env python3
"""Make two "releases" from the CBS sequences of dnabarcoder, to try the ageing test on.

  git clone https://github.com/vuthuyduong/dnabarcoder
  python3 evaluation/cbs.py dnabarcoder/data cbs
  python3 evaluation/ageing.py cbs/old.fasta cbs/new.fasta -o cbs/ageing

The second limit of ITSure 0.4.0 was worked out on these files, before anything was run on UNITE.

The sequences and names are real (ITS2 of strains in the CBS collection, Vu et al. 2019). What happened to
them between the two releases is made up. 8% of the genera, 15% of the species of the other genera and 20%
of the remaining sequences are only in the new one. Some genera get a new name, and in some half of the
species move to a new genus. A few sequences have no name yet in the old release, and some are gone from the
new one. The random choices are fixed.
"""

import os
import random
import sys
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from itsure.fasta import read_fasta                                                       # noqa: E402
from itsure.unite import FAMILY, GENUS, LETTERS, RANKS, SPECIES, is_name, is_species_name  # noqa: E402


def read(folder):
    """[(sequence id, [kingdom, ..., species], sequence)], in the order of the file."""
    with open(os.path.join(folder, "CBSITS.current.classification"), encoding="utf-8", errors="replace") as fh:
        head, *rows = [line.rstrip("\n").split("\t") for line in fh]
    names_of = {row[0]: dict(zip(head, row)) for row in rows}
    out = {}
    for header, sequence in read_fasta(os.path.join(folder, "CBSITS2.fasta")):
        i = header.split()[0]
        if i in names_of and i not in out:
            out[i] = i, [names_of[i][rank].strip().replace(" ", "_") or "unidentified" for rank in RANKS], sequence
    return list(out.values())


def main(folder, out):
    rng = random.Random(11)
    records = read(folder)
    species_of = defaultdict(set)
    named = [n for _, n, _ in records if is_name(n[GENUS]) and is_name(n[FAMILY])]
    for n in named:
        if is_species_name(n[SPECIES]):
            species_of[n[GENUS]].add(n[SPECIES])

    genera = sorted({n[GENUS] for n in named})
    rng.shuffle(genera)
    late_genera, others = set(genera[:int(.08 * len(genera))]), genera[int(.08 * len(genera)):]
    new_name = {g: "New" + g.lower() for g in others if len(species_of[g]) >= 3 and rng.random() < .03}
    moved = {}                                            # half of the species of these genera go to a new one
    for g in others:
        if g not in new_name and len(species_of[g]) >= 6 and rng.random() < .05:
            some = sorted(species_of[g])
            rng.shuffle(some)
            moved.update(dict.fromkeys(some[:len(some) // 2], "Split" + g.lower()))
    species = sorted({s for g in others for s in species_of[g]})
    rng.shuffle(species)
    late_species = set(species[:int(.15 * len(species))])

    old, new = [], []
    entry = lambda i, n, s: f">{n[SPECIES]}|{i}|SH0000001.10FU|reps|{';'.join(f'{a}__{b}' for a, b in zip(LETTERS, n))}\n{s}\n"
    for i, names, sequence in records:
        genus, name = names[GENUS], names[SPECIES]
        if not (genus in late_genera or name in late_species or rng.random() < .20):
            then = list(names)
            if rng.random() < .03:
                then[GENUS], then[SPECIES] = "unidentified", "unidentified"
            old.append(entry(i, then, sequence))
            if rng.random() < .10:                        # gone from the new release
                continue
        now, to = list(names), new_name.get(genus) or moved.get(name)
        if to:
            now[GENUS], now[SPECIES] = to, name.replace(genus, to) if is_species_name(name) else name
        new.append(entry(i, now, sequence))
    rng.shuffle(new)

    os.makedirs(out, exist_ok=True)
    for release, entries in (("old", old), ("new", new)):
        with open(os.path.join(out, release + ".fasta"), "w") as fh:
            fh.writelines(entries)
        print(f"{out}/{release}.fasta: {len(entries):,} sequences")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
