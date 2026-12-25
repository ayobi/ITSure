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
conda create -n itsure -c conda-forge -c bioconda "python>=3.9" pip numpy vsearch
conda activate itsure
git clone https://github.com/ayobi/ITSure
pip install ./ITSure
itsure demo
```

`itsure demo` runs a small made-up example in a second or two and ends with "ITSure works."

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

## What the error rate covers

- **If the genus of a sequence is in the reference**, the chance of a wrong decision is at most the
  rate you chose. Wrong means declared absent, given another genus, or given a list that leaves out
  the right one.
- **Names above genus are covered too.** If the right genus is on the list, whatever all the
  candidates share is right as well.
- **If its genus is not in the reference, nothing is promised.** It should come out absent, but it
  may stay unresolved, or now and then be identified as a relative. The paper measures how often.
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

You only do this once per release. ITSure sets some sequences aside, looks at how well they match
the rest, and learns from that where to draw its lines. The folder it makes holds the sequences,
their names and this calibration. The calibration only fits the sequences it was made with, so ITSure
refuses a folder whose files have been changed.

### The random choice behind a reference

Which sequences are set aside is a random choice. ITSure makes the choice of the paper, so everyone who
builds a reference from the same file gets the same decisions. Another choice (`--seed`) gives slightly
different ones. With UNITE 10.0 and the soil sequences of the paper, ten other choices identified between
20% and 26% of the sequences, against 24% with the paper's. Any two disagreed on about 3% of the
sequences on average, and on 7% at most. The error rate holds on average over such choices.

So use one reference for a whole study, and name it in your Methods. `tools/draws.py` repeats this test
with your own reference and sequences.

## Checked against the paper

ITSure gives the results of the paper. On its 4,605 soil sequences, against UNITE 10.0 (19.02.2025) at
genus rank and a 10% error rate, every outcome and every list of candidates is the same as with the
paper's scripts (its-novelty v0.3.1): 1,095 sequences identified, 2,717 unresolved and 793 absent.

A wider comparison used the same soil sequences against 11,000 public ITS2 sequences of CBS strains (from
[dnabarcoder](https://github.com/vuthuyduong/dnabarcoder)), at three ranks and five error rates.

- 69,073 of 69,075 decisions were the same. In the other two, a candidate sat exactly on the edge of the
  list. The scripts worked with decimals, and rounding dropped it. ITSure counts in whole tenths of a
  percent and keeps it. This also makes 840 candidate lists longer.
- With the rounding fixed in the scripts, every row was the same.

`tools/compare_v031.py` compares any pair of tables. The tests in `tests/` include a smaller
comparison of the same kind. [evaluation](evaluation) holds a test on sequences that UNITE added later.

## Cite

Please cite the paper above, the UNITE release you used (its DOI is on the download page) and vsearch
(Rognes et al. 2016, doi:10.7717/peerj.2584).

## Licence

MIT, see [LICENSE](LICENSE).
