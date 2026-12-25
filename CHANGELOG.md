# Changelog

## 0.4.0

- **More sequences get a genus, at the same error rate.** The list of candidates now has two limits. A
  genus has to be close to the best match in points, as before, and it must not be too many times as far
  from the sequence. With the first limit alone, the list was as wide for a 99% match as for an 80% match,
  and many close matches stayed unresolved. In a test on sequences that UNITE added later, ITSure at 10%
  gave 43% of them their right genus instead of 35%, and the error rate held. See `evaluation/`.
- **`--as-paper` references keep the single limit of the paper** and give its results.
- **References made with 0.3.0 still work.** They do not have to be built again.
- **The run record** has `points_behind` and `times_as_far` instead of `width`.
- **More checks in `evaluation/`:** the error rate for every phylum, the error rate without any new sequences,
  and the files on which the second limit was worked out.

An earlier state of this version was released under the wrong number, v0.2.1. The program is the same.

## 0.3.0

- **Nothing is random any more.** ITSure now holds out every species in turn, instead of one random
  species of every genus and two random halves. The same UNITE file always gives the same decisions. In a
  test on sequences that UNITE added later, this kept the error rate (see `evaluation/`).
- **`itsure build --as-paper`** calibrates as in the paper and gives its results. `--seed` now only goes
  with it.
- **References made with 0.2.0 have to be built again.** The calibration file now has weights, and is
  compressed.
- **The ageing test** covers species and family rank too, and compares ITSure with SINTAX.

## 0.2.0

First public version. It packages the three-outcome identification of its-novelty v0.3.1, the code of
the paper, as one command. With its default settings it gives the results of the paper. What is
different from those scripts:

- **Names for unresolved sequences.** They get the lowest name that all their candidates share. The
  scripts only listed the candidates.
- **Candidates exactly on the edge are kept.** The scripts worked with decimals, and rounding sometimes
  dropped them. ITSure counts in whole tenths of a percent.
- **Sequences under 32 bases are skipped.** vsearch does not search them, and the scripts declared them
  absent.
- **UNITE 10.2 names.** Some species are written Genus_epithet_sp there. The stray _sp is removed, so
  they count as named species.
- **The paper's random choices are the default.** They are stored with the reference, so everyone who
  uses the same UNITE file gets the same decisions. `itsure build --seed` makes other choices, and
  `tools/draws.py` shows how much that matters.
- **Checks.** ITSure stops if sequences are not cut to ITS2, or if a reference has been changed.
