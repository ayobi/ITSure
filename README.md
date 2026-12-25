# ITSure

Identify fungal ITS2 sequences at an error rate you choose.

You give ITSure your ITS2 sequences (ASVs, OTUs or barcodes) and say how often it may be wrong,
for example 10%. It compares them with a UNITE reference and gives each one of three outcomes:

| outcome | meaning | what you get |
|---|---|---|
| **identified** | one genus in the reference fits | that genus |
| **unresolved** | several genera fit | the candidates, and the lowest name they all share, such as their family |
| **absent** | no genus in the reference fits | the closest match, for a second look |

It works at genus rank by default, and also at species or family rank.

Absent does not mean new to science. The fungus may have a name but no reference sequence, it may
have no name yet, or the sequence may not be a good fungal ITS2 sequence. ITS2 alone cannot tell.

The method is from O'Brien, Marín and Parada, *Identified, absent or unresolved: error-controlled
identification of fungal ITS2 sequences against a reference database* (IMA Fungus, in press). The
code and data of the paper are in [its-novelty](https://github.com/ayobi/its-novelty).

## Install

```bash
conda create -n itsure -c conda-forge -c bioconda itsure
conda activate itsure
itsure demo
```

`itsure demo` runs a small made-up example in a second or two and ends with "ITSure works."

The scripts in `evaluation` and `tools` are not part of the package. To use them, clone this repository.

## Identify your sequences

Cut your sequences to ITS2 first. [ITSxRust](https://github.com/ayobi/ITSxRust) does that, and it
also sets aside sequences that are not fungal, or where it cannot find the ends of ITS2. Then run
ITSure with a reference ([see below](#make-a-reference)):

```bash
itsxrust extract -i asvs.fasta --hmm F.hmm --region its2 --plain-ids -o asvs_its2.fasta --write-skipped skipped.fasta
itsure identify asvs_its2.fasta --reference unite_10.2 --output asvs.tsv --error-rate 0.10
```

This writes `asvs.tsv`, with one row per sequence, and `asvs.run.json`, which records the versions,
settings and counts for your Methods section.

| column | |
|---|---|
| `sequence` | name of your sequence |
| `outcome` | identified, unresolved or absent; skipped if it is under 32 bases, too short to search |
| `rank`, `name` | the name to use, and its rank. For an unresolved sequence, this is the lowest name that all its candidates share |
| `best_identity` | identity to the closest reference sequence, in percent |
| `n_candidates`, `candidates` | how many taxa fit, and up to ten of them with their identity. `NA` and `any` mean that the list reaches below 50% identity, where the search stops, so it could be any taxon |
| `absence_p` | p-value of the absence test on its own, if you only want to know whether a sequence belongs to the reference: call it absent when this is at most your error rate |
| `closest_reference` | accession of the closest reference sequence |
| `lineage` | the name with everything above it. A rank is blank where the reference has no real name for it |
| `note` | anything odd, such as no match at all |

Other options are `--rank species` or `family`, `--candidates 0` to list every candidate, and `--threads`.

## How it decides

1. **Is it absent?** ITSure looks at how well the sequence matches the reference at all. If almost every
   sequence whose genus is in the reference would match better, it is called absent.
2. **Which genera fit?** Otherwise, every genus that is not much further away than the best match is a
   candidate. One candidate means identified, several mean unresolved.

"Not much further" has two limits, and a candidate has to be within both:

- how many points it is behind the best match
- how many times as far from the sequence it is

Say the best match is 98.0% identical and the closest sequence of another genus 92.0%. That genus is 6
points behind. It is 3.4 times as far: 8.0% away against 2.0%, with half a percent added to both. (Half a
percent is about one base. Without it, everything would be infinitely further than a perfect match.)

None of these limits is a fixed number. They come from your reference and the error rate you choose, and
`itsure identify` prints them.

## What the error rate covers

- **If the genus of a sequence is in the reference**, the chance of a wrong decision is at most the
  rate you chose, as long as your sequences are like those in the reference. Wrong means declared
  absent, given another genus, or given a list that leaves out the right one.
- **Names above genus are covered too.** If the right genus is on the list, whatever all the
  candidates share is right as well.
- **If its genus is not in the reference, nothing is promised.** It should come out absent, but it
  may stay unresolved, or now and then be identified as a relative. The paper measures how often.
- **It is an average over all fungi.** In [our test](#does-the-error-rate-hold) it held for Ascomycota and
  Basidiomycota, but not for arbuscular mycorrhizal fungi (Glomeromycota). At species rank and an error rate
  of 10%, 23% of the decisions on them were wrong. Nearly all of those were sequences declared absent although
  their species is in the reference.
- **It is a rate per sequence, not per list.** If most fungi in your samples are missing from the
  reference, a larger share of the identified ones will be wrong.
- **It assumes fungal ITS2, cut the same way as the reference.** ITSure stops if your sequences
  still contain 5.8S or LSU.
- **Names in the reference are taken as they are.** A mislabelled reference sequence stays mislabelled.

A lower error rate leaves more sequences unresolved. That is the price of being wrong less often.

## Make a reference

ITSure does not come with UNITE data. Download the general FASTA release for Fungi from
[UNITE](https://unite.ut.ee/repository.php), cut it to ITS2 with ITSx, and build:

```bash
ITSx -i sh_general_release_dynamic_20.11.2026.fasta -o unite -t F --preserve T --graphical F --save_regions ITS2 --cpu 16
itsure build unite.ITS2.fasta --output unite_10.2 --name "UNITE 10.2"
```

You only do this once per release, and it can take a while: a few minutes on a server with 32 threads,
and longer on a laptop. ITSure matches all sequences against each other. Then it asks for every species
in turn: if this species were missing, how well would its sequences still match their genus? From that
it learns where to draw its lines. For family rank it asks the same about every genus, and for species
rank about every single sequence. Nothing in this is random, so the same UNITE file always gives the
same decisions.

The folder it makes holds the sequences, their names and this calibration. The calibration only fits
the sequences it was made with, so ITSure refuses a folder whose files have been changed.

## Does the error rate hold?

We built a reference from UNITE 10.0 (February 2025) and tested ITSure on sequences that UNITE 10.2
(November 2026) names and that the reference did not hold. This is how often it was wrong about those
whose species, genus or family was in the reference:

| error rate asked for | 5% | 10% | 20% |
|---|---|---|---|
| species rank (2,471 sequences) | 4.9% | 9.4% | 16.9% |
| genus rank (10,264 sequences) | 2.1% | 5.3% | 11.7% |
| family rank (10,635 sequences) | 0.5% | 1.0% | 2.2% |

**ITSure or SINTAX?** If you only want as many names as possible, SINTAX gives more. At the same share of
wrong names, it gave the right genus to 70% of these sequences and ITSure to 60%, and the right family to
85% against 77%. At species rank they were about equal. What ITSure adds is an error rate you choose,
sequences declared absent, and a list of candidates for the rest. Both did much better than the name of the
best match above a fixed identity.

![Error rates and right names in the test](evaluation/results/2026-12-25_two_limits_itsure_0.4.0.png)

[evaluation](evaluation) explains the figure. It also says what was decided before the test was run.

## Repeat the paper

ITSure differs from the paper in two ways:

- **Nothing is random.** The paper held out one random species of every genus and split those sequences
  into two random halves. ITSure takes every species in turn.
- **There are two limits for the candidates.** The paper only had the first, the points behind the best
  match.

`itsure build --as-paper` makes a reference that does both as in the paper, with its seeds. It is also
faster.

With such a reference, ITSure gives the results of the paper. On its 4,605 soil sequences, against UNITE
10.0 at genus rank and a 10% error rate, every outcome and every list of candidates is the same as with
the paper's scripts (its-novelty v0.3.1): 1,095 sequences identified, 2,717 unresolved and 793 absent.
Without `--as-paper`, ITSure 0.4.0 identifies 2,081 of them, leaves 1,588 unresolved and declares 936 absent.

A wider comparison used the same soil sequences against 11,000 public ITS2 sequences of CBS strains (from
[dnabarcoder](https://github.com/vuthuyduong/dnabarcoder)), at three ranks and five error rates.

- 69,073 of 69,075 decisions were the same. In the other two, a candidate sat exactly on the edge of the
  list. The scripts worked with decimals, and rounding dropped it. ITSure counts in whole tenths of a
  percent and keeps it. This also makes 840 candidate lists longer.
- With the rounding fixed in the scripts, every row was the same.

The random choice does matter. Ten other seeds (`--as-paper --seed N`) identified between 20% and 26% of
the soil sequences, against 24% in the paper, and any two of them disagreed on about 3% of the sequences.
That luck is why ITSure now takes every species in turn. `tools/draws.py` repeats this test with your own
reference and sequences, and `tools/compare_v031.py` compares any table with one from the paper's scripts.

## Cite

Please cite the paper above, the UNITE release you used (its DOI is on the download page) and vsearch
(Rognes et al. 2016, doi:10.7717/peerj.2584). ITSure itself is archived at Zenodo,
[doi:10.5281/zenodo.25636221](https://doi.org/10.5281/zenodo.25636221). That DOI always leads to the newest
version, and every version also has its own.

## Licence

MIT, see [LICENSE](LICENSE).
