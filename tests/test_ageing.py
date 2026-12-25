"""The ageing test in evaluation/, on made-up data."""

import csv
import importlib.util
import os
import random
import shutil
import sys

import pytest

from itsure.fasta import read_fasta
from itsure.identify import identify
from itsure.reference import build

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


@pytest.mark.parametrize("rate", [0.05, 0.2])
def test_the_error_rate_holds_without_halves(rate):
    rng = random.Random(4)

    def sequence():
        best = rng.randrange(700, 1000)
        return best, max(0, best - int(rng.expovariate(1 / 40))) if rng.random() < 0.97 else 0

    wrong = total = 0
    for _ in range(60):
        limits = ageing.Weighted([sequence() + (rng.choice((0.1, 0.5)),) for _ in range(800)], rate)
        for _ in range(300):
            best, own = sequence()
            matches = {"another": best, "own": own} if own != best else {"own": own}
            wrong += ageing.judge(limits, {t: s for t, s in matches.items() if s}, "own")[0] in ageing.WRONG
            total += 1
    assert 0.6 * rate < wrong / total < 1.1 * rate


@pytest.mark.skipif(not shutil.which("vsearch"), reason="vsearch is not installed")
def test_same_decisions_as_itsure(tmp_path, monkeypatch, capsys):
    records = list(read_fasta(UNITE))
    save = lambda name, some: (tmp_path / name).write_text("".join(f">{h}\n{s}\n" for h, s in some)) and str(tmp_path / name)
    old, new = save("old.fasta", [r for k, r in enumerate(records) if k % 4]), save("new.fasta", records)
    monkeypatch.setattr(sys, "argv", ["ageing.py", old, new, "-o", str(tmp_path / "out"), "--draws", "1"])
    ageing.main()
    text = capsys.readouterr().out
    assert "5. AGAINST A FIXED CUTOFF" in text and text.strip() == (tmp_path / "out" / "summary.txt").read_text().strip()
    with open(tmp_path / "out" / "test.tsv", newline="") as fh:
        test = {r["id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    late = save("late.fasta", [(h.split("|")[1], s) for h, s in records if h.split("|")[1] in test])
    build(old, str(tmp_path / "ref"), say=quiet)
    identify(late, str(tmp_path / "ref"), str(tmp_path / "x.tsv"), most=0, say=quiet)
    with open(tmp_path / "x.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == len(test) > 200
    for r in rows:
        mine = test[r["sequence"]]
        if r["outcome"] == "identified":
            assert mine["paper_10%"] == ("right" if r["name"] == mine["genus"] else "other")
        elif r["outcome"] == "absent":
            assert mine["paper_10%"] == "absent"
        else:
            listed = r["candidates"] == "any" or mine["genus"] in [c.rsplit(":", 1)[0] for c in r["candidates"].split(",")]
            assert mine["paper_10%"] == ("listed" if listed or mine["genus_in_reference"] == "0" else "missed")
