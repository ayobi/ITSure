"""UNITE headers, which names count as names, and the sequences held out for calibration.

The rules are those of prep_split.py in its-novelty v0.3.1, the code of the paper. The same file
and seed hold out the same sequences.
"""

import random
import re
from collections import defaultdict

RANKS = ("kingdom", "phylum", "class", "order", "family", "genus", "species")
LETTERS = "kpcofgs"
FAMILY, GENUS, SPECIES = 4, 5, 6

ACCESSION = re.compile(r"(UDB\d+|[A-Z]{1,3}\d{5,8}(\.\d+)?)")
HYPOTHESIS = re.compile(r"SH\d+\.\d+\w*")
NOT_NAMES = {"", "unidentified", "incertae_sedis", "environmental", "unclassified", "sp", "sp."}

# UNITE 10.2 writes some species as Genus_epithet_sp. The _sp is dropped there, but Genus_sp
# still means "species not known".
TRAILING_SP = re.compile(r"([A-Z][A-Za-z-]+_([a-z][a-z-]+))_sp")
NOT_EPITHETS = {"sp", "cf", "aff", "nr", "var", "f", "subsp", "gen", "fam", "ord", "cls", "phy"}


def parse_header(header):
    """(sequence id, [kingdom, ..., species]) from a UNITE header."""
    parts = [p.strip() for p in header.split("|")]
    lineage = next((p for p in parts if "__" in p and ";" in p), "")
    names = [""] * len(RANKS)
    for field in lineage.split(";"):
        letter, found, name = field.strip().partition("__")
        if found and letter in LETTERS and len(letter) == 1:
            names[LETTERS.index(letter)] = name.strip()
    for pattern in (ACCESSION, HYPOTHESIS):
        for p in parts:
            if pattern.fullmatch(p):
                return p, names
    return next((p for p in parts if p and p != lineage), header.split()[0] if header else ""), names


def clean_species(name):
    """Genus_epithet_sp becomes Genus_epithet."""
    m = TRAILING_SP.fullmatch(name)
    return m.group(1) if m and m.group(2) not in NOT_EPITHETS else name


def is_name(name):
    """False for blanks and stand-ins such as unidentified or Incertae sedis."""
    n = name.strip().lower().replace(" ", "_")
    return n not in NOT_NAMES and "incertae" not in n


def is_species_name(name):
    n = name.strip().lower().replace(" ", "_")
    return n not in NOT_NAMES and not n.endswith(("_sp", "_sp."))


# ---------- sequences held out for calibration ----------
#
# records: {sequence id: [kingdom, ..., species]}, in the order of the file.

def hold_out_sequences(records, seed):
    """One sequence per genus, from a species with others left. Its species stays in."""
    rng = random.Random(seed)
    members, species_of = defaultdict(list), defaultdict(set)
    for i, names in records.items():
        members[names[GENUS], names[SPECIES]].append(i)
        species_of[names[GENUS]].add(names[SPECIES])
    held = set()
    for genus in sorted(species_of):
        if len(species_of[genus]) < 2:
            continue
        several = sorted(s for s in species_of[genus] if len(members[genus, s]) >= 2)
        if several:
            held.add(rng.choice(sorted(members[genus, rng.choice(several)])))
    return held


def hold_out_species(records, seed):
    """One species from every genus with two or more. Its genus stays in."""
    rng = random.Random(seed)
    species_of = defaultdict(set)
    for names in records.values():
        species_of[names[GENUS]].add(names[SPECIES])
    held = {(g, rng.choice(sorted(s))) for g, s in species_of.items() if len(s) >= 2}
    return {i for i, names in records.items() if (names[GENUS], names[SPECIES]) in held}


def hold_out_genera(records, seed):
    """One genus from every family with two or more. Its family stays in."""
    rng = random.Random(seed)
    genera_of = defaultdict(set)
    for names in records.values():
        genera_of[names[FAMILY]].add(names[GENUS])
    held = {rng.choice(sorted(g)) for g in genera_of.values() if len(g) >= 2}
    return {i for i, names in records.items() if names[GENUS] in held}


# The random seeds of the paper: which sequences are held out for each rank, and how they are
# then split into halves
PAPER_SEEDS = {"species": 0, "genus": 42, "family": 0, "halves": 0}

# rank the decisions are made at: (what is held out, only sequences with a species name?)
HOLD_OUT = {
    "species": (hold_out_sequences, True),
    "genus": (hold_out_species, True),
    "family": (hold_out_genera, False),
}
