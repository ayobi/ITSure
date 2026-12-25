#!/usr/bin/env python3
"""How the files in this folder were made. Only needed to make them again.

  python3 make_test_data.py ITS_NOVELTY_FOLDER

ITS_NOVELTY_FOLDER is a clone of https://github.com/ayobi/its-novelty at tag v0.3.1, the code of
the paper. The sequences are made up (itsure demo), with some of the odd names UNITE has. The
tables in v031/ are what the paper's scripts say about them, following the steps in its README.
"""

import gzip
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
from itsure.demo import make_example, mutate                  # noqa: E402
from itsure.fasta import read_fasta                           # noqa: E402
from itsure.unite import PAPER_SEEDS                          # noqa: E402

SPLIT = {"species": "loo", "genus": "lso", "family": "lgo"}
RATES = ("0.05", "0.1", "0.2")


def odd_names(records, rng):
    """Sequences with no species name, no real family, no genus, or a genus filed in two families."""
    out = []
    for k, (header, sequence) in enumerate(rng.sample(records, 60)):
        f = header.split("|")
        f[1] = f"UDB9{k:06d}"
        lineage = dict(x.split("__") for x in f[4].split(";"))
        if k < 40:
            lineage["s"] = lineage["g"] + "_sp"
        elif k < 48:
            lineage["f"] = "Madeuporder_fam_Incertae_sedis"
        elif k < 56:
            lineage["g"], lineage["s"] = "unidentified", "unidentified"
        else:
            lineage["f"] = "Madeupfamily9999"
        f[0], f[4] = lineage["s"], ";".join(f"{a}__{b}" for a, b in lineage.items())
        out.append(("|".join(f), mutate(sequence, 0.02, rng)))
    return out


def main(novelty):
    code = os.path.join(novelty, "code")
    rng = random.Random(7)
    with tempfile.TemporaryDirectory() as tmp:
        reference, sequences = make_example(tmp, seed=3)
        records = list(read_fasta(reference))
        records += odd_names(records, rng)
        rng.shuffle(records)
        queries = list(read_fasta(sequences))
        queries += [(f"changed_{k + 1}", mutate(rng.choice(records)[1], rng.choice((0.03, 0.08, 0.15)), rng))
                    for k in range(120)]
        for name, rows in (("reference.fasta", records), ("sequences.fasta", queries)):
            text = "".join(f">{h}\n{s}\n" for h, s in rows)
            with open(os.path.join(tmp, name), "w") as fh:
                fh.write(text)
            with open(os.path.join(HERE, name + ".gz"), "wb") as fh:
                fh.write(gzip.compress(text.encode(), mtime=0))
        run = lambda cmd: subprocess.run(cmd, shell=True, check=True, cwd=tmp, executable="/bin/bash",
                                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        search = ("set -o pipefail; vsearch --usearch_global {q} --db {db} --id 0.5 --maxaccepts 0 --maxrejects 0 --quiet "
                  "--userfields query+target+id+qcov+tcov+ql+tl --userout /dev/stdout | "
                  f"python3 {code}/tiers/best_per_taxon.py " "--taxonomy {tax} --rank {r} --queries {q} --out {out}")
        for rank, split in SPLIT.items():
            run(f"python3 {code}/prep_split.py --input reference.fasta --out {split} --mode {split} "
                f"--seed {PAPER_SEEDS[rank]}")
        for rank, split in SPLIT.items():
            r, full = rank[0], "loo" if rank == "species" else "lgo"
            run(search.format(q=f"{split}/queries.fasta", db=f"{split}/refs.fasta", tax=f"{split}/taxonomy.tsv",
                              r=r, out=f"known_{r}.tsv"))
            run(f"cat {full}/refs.fasta {full}/queries.fasta > all_{r}.fasta")
            run(search.format(q="sequences.fasta", db=f"all_{r}.fasta", tax=f"{full}/taxonomy.tsv", r=r,
                              out=f"new_{r}.tsv"))
            for rate in RATES:
                run(f"python3 {code}/tiers/conformal_tiers.py --rank {r} --known-best known_{r}.tsv --known-taxonomy "
                    f"{split}/taxonomy.tsv --apply-best new_{r}.tsv --apply-alpha {rate} --splits 1 --out-prefix x")
                os.replace(os.path.join(tmp, f"x_apply_a{rate}.tsv"), os.path.join(HERE, "v031", f"{rank}_{rate}.tsv"))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(os.path.abspath(sys.argv[1]))
