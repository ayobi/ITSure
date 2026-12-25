"""The ageing test in evaluation/, on made-up data."""

import csv
import importlib.util
import os
import shutil
import subprocess
import sys

import pytest

from itsure.fasta import read_fasta
from itsure.identify import identify
from itsure.reference import build
from itsure.unite import RANKS

HERE = os.path.dirname(os.path.abspath(__file__))
UNITE = os.path.join(HERE, "data", "reference.fasta.gz")
spec = importlib.util.spec_from_file_location("ageing", os.path.join(HERE, "..", "evaluation", "ageing.py"))
ageing = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ageing)


def quiet(text):
    pass


def test_old_sequences_get_the_new_names():
    names = lambda genus, species: ["Fungi", "p", "c", "o", "f", genus, species]
    old = {"a": names("Old", "Old_one"), "b": names("Old", "Old_one"), "c": names("Old", "Old_sp"),
           "d": names("Stays", "Stays_one"), "e": names("Stays", "Stays_two")}
    new = {"a": names("New", "New_one"), "d": names("Moved", "Moved_one"), "x": names("Stays", "Stays_three")}
    now = ageing.new_names(old, new)
    assert now["a"] == now["b"] == names("New", "New_one")       # b follows its species
    assert now["c"] == names("New", "Old_sp")                    # no species, and Old is gone: it follows its genus
    assert now["d"] == names("Moved", "Moved_one") and now["e"] == names("Stays", "Stays_two")      # Stays still exists


@pytest.mark.skipif(not shutil.which("vsearch"), reason="vsearch is not installed")
def test_same_decisions_as_itsure(tmp_path, monkeypatch, capsys):
    def table(path):
        with open(path, newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    records = list(read_fasta(UNITE))
    save = lambda name, some: (tmp_path / name).write_text("".join(f">{h}\n{s}\n" for h, s in some)) and str(tmp_path / name)
    old, new = save("old.fasta", [r for k, r in enumerate(records) if k % 4]), save("new.fasta", records)
    monkeypatch.setattr(sys, "argv", ["ageing.py", old, new, "-o", str(tmp_path / "out")])
    ageing.main()
    text = capsys.readouterr().out
    assert text.count("SINTAX >= 0.80") == 3 and text.strip() == (tmp_path / "out" / "summary.txt").read_text().strip()

    if importlib.util.find_spec("matplotlib"):            # the figure is optional
        picture = tmp_path / "figure.png"
        subprocess.run([sys.executable, os.path.join(HERE, "..", "evaluation", "figure.py"), str(tmp_path / "out"), str(picture)], check=True)
        assert picture.stat().st_size > 10_000

    test = {(r["rank"], r["id"]): r for r in table(tmp_path / "out" / "test.tsv")}
    late = save("late.fasta", [(h.split("|")[1], s) for h, s in records if ("family", h.split("|")[1]) in test])
    given = {(r["rank"], r["setting"]): r for r in table(tmp_path / "out" / "names.tsv") if r["method"] == "ITSure"}
    build(old, str(tmp_path / "ref"), say=quiet)
    for rank in ("species", "genus", "family"):
        identify(late, str(tmp_path / "ref"), str(tmp_path / "x.tsv"), rank=rank, most=0, say=quiet)
        rows = [r for r in table(tmp_path / "x.tsv") if (rank, r["sequence"]) in test]
        assert len(rows) > 150
        for r in rows:
            mine = test[rank, r["sequence"]]
            assert mine["truth"] == mine["lineage"].split(";")[RANKS.index(rank)]
            what = mine["itsure_10%"]
            if r["outcome"] == "identified":
                assert what == ("right" if r["name"] == mine["truth"] else "other")
            elif r["outcome"] == "absent":
                assert what == "absent"
            else:
                listed = r["candidates"] == "any" or mine["truth"] in [c.rsplit(":", 1)[0] for c in r["candidates"].split(",")]
                assert what == ("listed" if listed or mine["in_reference"] == "0" else "missed")
        for rate in ("0.05", "0.1", "0.2"):               # the table of names counts the same decisions
            mine = [(r["in_reference"], r[f"itsure_{float(rate):.0%}"]) for r in test.values() if r["rank"] == rank]
            assert [int(given[rank, rate][x]) for x in ("right", "wrong", "missing_named_anyway")] == [
                mine.count(x) for x in (("1", "right"), ("1", "other"), ("0", "other"))]
