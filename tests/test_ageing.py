"""The ageing test in evaluation/, on made-up data."""

import csv
import importlib.util
import os
import shutil
import subprocess
import sys

import pytest

from itsure.decide import BOTH, Limits
from itsure.fasta import read_fasta
from itsure.identify import identify
from itsure.reference import build
from itsure.unite import RANKS

HERE = os.path.dirname(os.path.abspath(__file__))
UNITE = os.path.join(HERE, "data", "reference.fasta.gz")


def script(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, "..", "evaluation", name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


ageing, cbs, halves, phyla = (script(name) for name in ("ageing", "cbs", "halves", "phyla"))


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


def test_two_releases_from_the_cbs_files(tmp_path, capsys):
    rows = [f"S{g}.{s}.{k}\tFungi\tPh\tCl\tOr\tFam{g % 3}\tGenus{g}\tGenus{g} epithet{s}" for g in range(40) for s in range(7) for k in range(2)]
    rows.append("S99\tFungi\t\t\t\t\t\t")
    (tmp_path / "CBSITS.current.classification").write_text("id\t" + "\t".join(RANKS) + "\n" + "\n".join(rows) + "\n")
    (tmp_path / "CBSITS2.fasta").write_text("".join(f">{r.split(chr(9))[0]}\nACGT\n" for r in rows) + ">S1000\nACGT\n")
    cbs.main(str(tmp_path), str(tmp_path / "out"))
    old, new = ({h.split("|")[1]: h for h, _ in read_fasta(str(tmp_path / "out" / f"{x}.fasta"))} for x in ("old", "new"))
    assert set(old) | set(new) == {r.split("\t")[0] for r in rows} and "S1000" not in new          # no names, no entry
    assert 0 < len(set(old) - set(new)) < len(old) < len(new)
    assert "g__unidentified;s__unidentified" in new.get("S99", old.get("S99"))
    assert any("g__Newgenus" in h for h in new.values()) and not any("g__New" in h for h in old.values())


def test_halves_judges_like_itsure():
    import numpy
    rng = numpy.random.default_rng(3)
    best = rng.integers(500, 1001, 400)
    own = numpy.where(rng.random(400) < .1, 0, numpy.maximum(best - rng.geometric(.02, 400) + 1, 0))
    own[own < 500] = 0
    for rate in (.02, .1, .3):
        limits = Limits([(BOTH, int(b), int(o), 1.0) for b, o in zip(best, own)], rate)
        expected = []
        for b, o in zip(best.tolist(), own.tolist()):
            outcome, candidates = limits.decide({"own": o, "best": b} if o else {"best": b})
            expected.append(outcome == "absent" or (candidates is not None and "own" not in candidates))
        assert halves.wrong(limits, best, own).tolist() == expected
        assert 0 < sum(expected) <= rate * 401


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

    monkeypatch.setattr(sys, "argv", ["halves.py", str(tmp_path / "out" / "calibration.tsv"), "--draws", "3"])
    halves.main()
    assert capsys.readouterr().out.count("genera") == 2
    monkeypatch.setattr(sys, "argv", ["phyla.py", str(tmp_path / "out"), "--at-least", "20"])
    phyla.main()
    text = capsys.readouterr().out
    assert text.count(" rank ") == 3 and "Madeupphylum1" in text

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
