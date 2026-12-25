"""Reading FASTA files, plain or gzipped."""

import gzip
import hashlib
import re

from . import Problem

# The end of the 5.8S gene and the start of the LSU gene, on either side of ITS2. A sequence
# that contains one of them has not been cut to ITS2. In the paper's soil data these patterns
# are in 91% of the amplicons before cutting and in none of them after it.
FLANKS = re.compile(r"AACGCA[ACGT]{0,2}TTG[CT]|GACCT[CG][AG][AG]ATCA")
NOT_DNA = re.compile(r"[^ACGTURYSWKMBDHVN]")


def open_text(path):
    try:
        with open(path, "rb") as fh:
            zipped = fh.read(2) == b"\x1f\x8b"
        return (gzip.open if zipped else open)(path, "rt", encoding="utf-8", errors="replace")
    except OSError as e:
        raise Problem(f"cannot read {path}: {e.strerror}")


def read_fasta(path):
    """Yield (header, sequence): the header without its >, the sequence in capitals."""
    header, parts = None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(parts)
                header, parts = line[1:].strip(), []
            elif line:
                if header is None:
                    raise Problem(f"{path} does not look like a FASTA file: its first line has no >")
                parts.append(line.upper())
    if header is None:
        raise Problem(f"{path} is empty")
    yield header, "".join(parts)


def looks_uncut(sequence):
    return FLANKS.search(sequence) is not None


def share_uncut(sequences):
    return sum(map(looks_uncut, sequences)) / max(1, len(sequences))


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()
