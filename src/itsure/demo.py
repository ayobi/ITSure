"""A small made-up example, to see ITSure work and to check an installation.

The names and sequences are invented. Genera come in families of four, and in every family
two genera are near-copies of each other, so that some sequences cannot be resolved.
"""

import os
import random

from . import Problem
from .identify import identify, summary
from .reference import build

BASES = "ACGT"


def mutate(sequence, rate, rng):
    out = []
    for base in sequence:
        r = rng.random()
        if r < 0.85 * rate:
            out.append(rng.choice([b for b in BASES if b != base]))
        elif r < 0.92 * rate:
            continue
        elif r < rate:
            out.append(base + rng.choice(BASES))
        else:
            out.append(base)
    return "".join(out)


def make_example(folder, seed=1):
    """Write reference.fasta and sequences.fasta. The answers are in the sequence names."""
    rng = random.Random(seed)
    os.makedirs(folder, exist_ok=True)
    reference, new_species, new_genera, number = [], [], [], 0
    root = "".join(rng.choice(BASES) for _ in range(240))
    for p in range(2):
        phylum = mutate(root, 0.20, rng)
        for c in range(2):
            klass = mutate(phylum, 0.10, rng)
            for o in range(2):
                order = mutate(klass, 0.07, rng)
                for f in range(3):
                    family = mutate(order, 0.06, rng)
                    code = f"{p + 1}{c + 1}{o + 1}{f + 1}"
                    twin = None
                    for g in range(5):
                        genus = mutate(twin, 0.004, rng) if g == 1 else mutate(family, 0.05, rng)
                        twin = genus if g == 0 else twin
                        name = f"Madeupgenus{code}{g + 1}"
                        if g == 4:                       # never goes into the reference
                            new_genera.append((name, mutate(genus, 0.03, rng)))
                            continue
                        lineage = (f"k__Fungi;p__Madeupphylum{p + 1};c__Madeupclass{p + 1}{c + 1};"
                                   f"o__Madeuporder{p + 1}{c + 1}{o + 1};f__Madeupfamily{code};g__{name}")
                        for s in range(3):
                            species = mutate(genus, 0.025, rng)
                            for _ in range(3):
                                number += 1
                                reference.append(
                                    f">{name}_species{s + 1}|UDB{number:07d}|SH{number:07d}.01FU|reps|{lineage};"
                                    f"s__{name}_species{s + 1}\n{mutate(species, 0.006, rng)}\n")
                        new_species.append((name, mutate(genus, 0.03, rng)))
    rng.shuffle(new_species)
    rng.shuffle(new_genera)
    queries = [(f"new_species_of_{n}", s) for n, s in new_species[:60]]
    queries += [(f"new_genus_{n}", s) for n, s in new_genera[:15]]
    queries += [(f"random_{k + 1}", "".join(rng.choice(BASES) for _ in range(200))) for k in range(5)]
    paths = os.path.join(folder, "reference.fasta"), os.path.join(folder, "sequences.fasta")
    with open(paths[0], "w") as fh:
        fh.writelines(reference)
    with open(paths[1], "w") as fh:
        fh.writelines(f">{i}\n{s}\n" for i, s in queries)
    return paths


def run(folder, threads=1, say=print):
    reference, sequences = make_example(folder)
    out = os.path.join(folder, "results.tsv")
    built = os.path.join(folder, "made_up_reference")
    build(reference, built, name="a made-up reference", threads=threads, force=True, say=say)
    record = identify(sequences, built, out, threads=threads, say=say)
    with open(out) as fh:
        head, *rows = [line.rstrip("\n").split("\t") for line in fh]
    rows = [dict(zip(head, r)) for r in rows]
    known = [r for r in rows if r["sequence"].startswith("new_species_of_")]
    wrong = sum(r["outcome"] == "absent" or (r["outcome"] == "identified"
                                             and not r["sequence"].endswith(r["name"])) for r in known)
    # 60 sequences at an error rate of 10%: more than 14 wrong happens about once in 1,000 tries
    if wrong > 14 or not all(record["outcomes"][o] for o in ("identified", "unresolved", "absent")):
        raise Problem("the example ran, but its results are not what they should be. Please open an issue at\n"
                      "https://github.com/ayobi/ITSure/issues with this output:\n" + summary(record))
    examples = [next(r for r in rows if r["outcome"] == o) for o in ("identified", "unresolved", "absent")]
    return record, examples
