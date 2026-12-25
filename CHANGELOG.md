# Changelog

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
