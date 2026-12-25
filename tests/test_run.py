"""Whole runs, with vsearch."""

import csv
import gzip
import json
import os
import shutil

import pytest

from itsure import Problem
from itsure.cli import main
from itsure.identify import NO_MATCH, TOO_SHORT, identify, read_sequences
from itsure.reference import Reference, build

DATA = os.path.join(os.path.dirname(__file__), "data")
UNITE, SEQUENCES = os.path.join(DATA, "reference.fasta.gz"), os.path.join(DATA, "sequences.fasta.gz")
pytestmark = pytest.mark.skipif(not shutil.which("vsearch"), reason="vsearch is not installed")


def quiet(text):
    pass


def table(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


@pytest.fixture(scope="session")
def reference(tmp_path_factory):
    folder = str(tmp_path_factory.mktemp("made") / "reference")
    build(UNITE, folder, name="test reference", say=quiet)
    return folder


@pytest.mark.parametrize("rank", ["species", "genus", "family"])
@pytest.mark.parametrize("rate", ["0.05", "0.1", "0.2"])
def test_same_decisions_as_the_paper(reference, tmp_path, rank, rate):
    """tests/data/v031 holds what its-novelty v0.3.1 says about the same sequences."""
    record = identify(SEQUENCES, reference, str(tmp_path / "x.tsv"), rank=rank, error_rate=float(rate), most=0,
                      say=quiet)
    new = {r["sequence"]: r for r in table(tmp_path / "x.tsv")}
    old = table(os.path.join(DATA, "v031", f"{rank}_{rate}.tsv"))
    assert len(old) == len(new) == 200
    for o in old:
        n = new[o["query_id"]]
        assert float(n["best_identity"] or 0) == float(o["best_identity"])
        assert float(n["absence_p"]) == pytest.approx(float(o["absence_p_single"]), rel=1e-4)
        pairs = lambda text: dict(x.rsplit(":", 1) for x in text.split(",") if ":" in x)
        a, b = pairs(o["candidates"]), pairs(n["candidates"])
        size = -1 if n["n_candidates"] == "NA" else int(n["n_candidates"])
        if (n["outcome"], size) == (o["tier"], int(o["set_size"])):
            assert size > 10 or a == b                    # the scripts listed ten at most
        else:                                             # only for candidates exactly on the edge
            extra = [float(s) for t, s in b.items() if t not in a]
            assert extra and all(round(float(n["best_identity"]) - s, 1) == record["width"] for s in extra)


def test_the_same_input_gives_the_same_reference(reference, tmp_path):
    again = build(UNITE, str(tmp_path / "again"), say=quiet)
    assert again["sha256"] == Reference(reference).about["sha256"]
    assert again["sequences"]["read"] == 924 and again["sequences"]["kept"] == 908
    assert again["built"]["seeds"] == {"species": 0, "genus": 42, "family": 0, "halves": 0}      # the paper's
    other = build(UNITE, str(tmp_path / "seed1"), seed=1, say=quiet)
    assert set(other["built"]["seeds"].values()) == {1} and other["sha256"] != again["sha256"]


def test_a_changed_reference_is_refused(reference, tmp_path):
    copy = str(tmp_path / "copy")
    shutil.copytree(reference, copy)
    path = os.path.join(copy, "reference.fasta.gz")
    data = gzip.decompress(open(path, "rb").read())
    with open(path, "wb") as fh:
        fh.write(gzip.compress(data))                     # packed again, same content
    Reference(copy)
    with open(path, "wb") as fh:
        fh.write(gzip.compress(data.replace(b"A", b"C", 1)))
    with pytest.raises(Problem, match="has changed since"):
        Reference(copy)
    with pytest.raises(Problem, match="not an ITSure reference"):
        Reference(str(tmp_path))


def test_nothing_is_replaced_without_asking(reference, tmp_path):
    folder = tmp_path / "mine"
    folder.mkdir()
    (folder / "notes.txt").write_text("keep me")
    for force in (False, True):                           # --force only replaces ITSure references
        with pytest.raises(Problem):
            build(UNITE, str(folder), force=force, say=quiet)
    assert (folder / "notes.txt").read_text() == "keep me" and os.listdir(tmp_path) == ["mine"]


def write(path, *records):
    path.write_text("".join(f">{i}\n{s}\n" for i, s in records))
    return str(path)


def test_unusual_sequences(reference, tmp_path):
    good = dict(zip(*read_sequences(SEQUENCES)))
    name = next(iter(good))
    out = str(tmp_path / "out" / "x.tsv")                 # the folder does not exist yet
    identify(write(tmp_path / "a.fasta", (name + " size=12", good[name].lower()), ("short", "ACGTACGT"),
                   ("nothing", "AC" * 60), ("empty", "")), reference, out, say=quiet)
    rows = {r["sequence"]: r for r in table(out)}
    assert rows[name]["outcome"] in ("identified", "unresolved")
    assert rows["short"]["outcome"] == rows["empty"]["outcome"] == "skipped" and rows["short"]["note"] == TOO_SHORT
    assert rows["nothing"]["outcome"] == "absent" and rows["nothing"]["note"] == NO_MATCH
    record = json.load(open(str(tmp_path / "out" / "x.run.json")))
    assert record["outcomes"]["skipped"] == 2 and record["sequences"]["number"] == 4


@pytest.mark.parametrize("records, message", [
    ((("a", "ACGT" * 20), ("a", "ACGT" * 20)), "more than one sequence called a"),
    ((("a", "ACGT-ACGT" * 10),), "Remove the gaps"),
    ((("a", "ACGE" * 20),), "not a DNA letter"),
    ((), "is empty"),
])
def test_input_problems_are_explained(reference, tmp_path, records, message):
    with pytest.raises(Problem, match=message):
        identify(write(tmp_path / "a.fasta", *records), reference, str(tmp_path / "x.tsv"), say=quiet)


def test_uncut_sequences_are_refused(reference, tmp_path):
    ids, sequences = read_sequences(SEQUENCES)
    end_of_58s, start_of_lsu = "GAATCATCGAATCTTTGAACGCACATTGCGCCC", "TTGACCTCGGATCAGGTAGGA"
    uncut = write(tmp_path / "uncut.fasta", *((i, end_of_58s + s + start_of_lsu) for i, s in zip(ids, sequences)))
    with pytest.raises(Problem, match="Cut them to ITS2 first"):
        identify(uncut, reference, str(tmp_path / "x.tsv"), say=quiet)
    assert not os.path.exists(tmp_path / "x.tsv")
    identify(uncut, reference, str(tmp_path / "x.tsv"), force=True, say=quiet)
    assert all("5.8S" in r["note"] for r in table(tmp_path / "x.tsv"))


def test_commands(reference, tmp_path, capsys):
    assert main(["demo", "--keep", str(tmp_path / "demo")]) == 0
    assert "ITSure works." in capsys.readouterr().out
    out = str(tmp_path / "x.tsv")
    assert main(["identify", SEQUENCES, "-r", reference, "-o", out, "--error-rate", "5%", "--rank", "family"]) == 0
    text = capsys.readouterr().out
    assert "Family rank, error rate 5%, against test reference" in text and out in text
    assert main(["identify", "missing.fasta", "-r", reference, "-o", out]) == 1
    assert "cannot read missing.fasta" in capsys.readouterr().err
    for bad in ("0", "60%", "ten"):
        with pytest.raises(SystemExit):
            main(["identify", SEQUENCES, "-r", reference, "-o", out, "--error-rate", bad])
    assert "not an error rate" in capsys.readouterr().err
