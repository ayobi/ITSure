"""Exhaustive vsearch searches, read one query at a time so that memory stays low."""

import os
import re
import shutil
import subprocess
import tempfile

from . import Problem

MIN_COVER = 80.0    # percent of the shorter sequence that an alignment must cover
SHORTEST = 32       # vsearch leaves out sequences shorter than this
FIELDS = "query+target+id+qcov+tcov+ql+tl"


def find_vsearch():
    """(path, version) of vsearch."""
    path = shutil.which("vsearch")
    if path is None:
        raise Problem("vsearch was not found. Install it with\n"
                      "  conda install -c conda-forge -c bioconda vsearch")
    done = subprocess.run([path, "--version"], capture_output=True, text=True)
    found = re.search(r"vsearch v([\d.]+)", done.stdout + done.stderr)
    return path, found.group(1) if found else "unknown"


def default_threads():
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:                      # not on macOS
        return os.cpu_count() or 1


def best_matches(queries, references, taxa, threads, not_itself=False):
    """For each query, its best identity to every taxon it matches at 50% or more.

    queries and references are lists of sequences; taxa gives the taxon of each reference,
    with "" for references to ignore. Yields (query number, {taxon: identity}, number of the
    closest reference), with identities in tenths of a percent. Queries that match nothing are
    not reported. With not_itself, both lists are the same and no sequence matches itself.

    vsearch looks at every reference (no limit on hits), because stopping early misses taxa
    and makes the lists of candidates too short. Its identity ignores unaligned ends, so
    matches that cover less than 80% of the shorter sequence are dropped.
    """
    vsearch, _ = find_vsearch()
    with tempfile.TemporaryDirectory(prefix="itsure_") as tmp:
        files = []
        for name, sequences in (("queries", queries), ("references", references)):
            files.append(os.path.join(tmp, name + ".fasta"))
            with open(files[-1], "w") as fh:
                fh.writelines(f">{i}\n{s}\n" for i, s in enumerate(sequences))
        with open(os.path.join(tmp, "log"), "w+") as log:
            run = subprocess.Popen(
                [vsearch, "--usearch_global", files[0], "--db", files[1], "--id", "0.5",
                 "--maxaccepts", "0", "--maxrejects", "0", "--threads", str(threads), "--quiet",
                 "--userfields", FIELDS, "--userout", "-"], stdout=subprocess.PIPE, stderr=log)
            try:
                yield from _by_query(run.stdout, taxa, not_itself)
                failed = run.wait() != 0
            finally:
                run.stdout.close()
                if run.poll() is None:
                    run.kill()
                    run.wait()
            if failed:
                log.seek(0)
                raise Problem("vsearch stopped with an error:\n" + log.read().strip()[-1000:])


def _by_query(lines, taxa, not_itself=False):
    current, best, top, closest = None, {}, -1, None
    seen = set()
    for line in lines:
        query, target, identity, qcov, tcov, ql, tl = line.split(b"\t")
        if query != current:
            if best:
                yield int(current), best, closest
            if query in seen:
                raise RuntimeError("vsearch did not keep the matches of one sequence together")
            seen.add(query)
            current, best, top, closest = query, {}, -1, None
        if not_itself and query == target:
            continue
        number = int(target)
        taxon = taxa[number]
        score = int(identity.replace(b".", b""))          # 97.3 -> 973
        if not taxon or score <= best.get(taxon, -1):
            continue
        if float(tcov if int(tl) <= int(ql) else qcov) < MIN_COVER:
            continue
        best[taxon] = score
        if score > top:
            top, closest = score, number
    if best:
        yield int(current), best, closest
