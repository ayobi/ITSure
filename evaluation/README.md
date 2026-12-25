# Evaluation

## The ageing test

Does the error rate hold for sequences that UNITE added after the reference was made?

UNITE 10.0 (19.02.2025) is the reference. The test sequences are those that UNITE 10.2 (20.11.2026)
names and that the reference does not hold. ITSure decides on them, and the names in UNITE 10.2 are
the answers. The reference gets the names of UNITE 10.2 too, so that a renamed genus does not count as
a mistake.

```bash
python3 evaluation/ageing.py unite_10.0.ITS2.fasta unite_10.2.ITS2.fasta -o ageing --threads 32
python3 evaluation/figure.py ageing ageing.png
```

The first command prints a summary and writes it to `ageing/summary.txt`. The folder also gets three
tables: `test.tsv` with one row per test sequence and rank, `calibration.tsv` with one per calibration
sequence and rank, and `names.tsv` with the number of right and wrong names that every method gives at
every setting. The second command draws the figure below. It needs matplotlib.

The test has been run three times, and what would count as a pass was written down before each run. The
third run is the one of the current version. The script has changed along the way. To repeat an earlier
run, use the version named there.

Three more scripts belong to this folder. `phyla.py` counts the wrong decisions for every phylum, `halves.py`
tests the error rate without any new sequences, and `cbs.py` makes the files on which the second limit was
worked out. They are explained [at the end](#further-checks).

## First run: genus rank

25 December 2026, with ITSure 0.2.0. The full output is in
[results](results/2026-12-25_genus_itsure_0.2.0.txt).

It compared two calibrations. The one of the paper holds out one random species of every genus and
splits those sequences into two random halves (`paper` in the output). The other one holds out every
species in turn, so nothing is random (`every`).

**Decided before the run**

1. **Main result:** the share of wrong decisions among test sequences whose genus is in the reference,
   at error rates of 5%, 10% and 20%, with the calibration ITSure 0.2.0 uses (`paper`).
   Wrong means declared absent, given another genus, or given a list without the right one.
2. **The error rate holds** if that share is no higher than the rate asked for, at all three rates.
3. **The harder case** is the same share for species that the reference does not hold. The calibration
   imitates this case, so the share should be close to the rate asked for.
4. **A calibration without random choices** (`every`) will replace the paper's in ITSure if it passes
   points 2 and 3 as well. It gives everyone the same result, whatever the seed.
5. **Everything else is description:** genera missing from the reference, shared names, fixed cutoffs,
   the `named` calibration and the ten other seeds.

**What we found**

| wrong decisions at an error rate of | 5% | 10% | 20% |
|---|---|---|---|
| all 10,264 sequences whose genus is in the reference | | | |
| - calibration of the paper | 1.7% | 4.1% | 9.9% |
| - every species in turn | 2.2% | 5.1% | 12.0% |
| the 2,574 of them whose species is not in the reference | | | |
| - calibration of the paper | 2.7% | 6.7% | 15.2% |
| - every species in turn | 3.5% | 8.2% | 17.4% |

- **The error rate held**, for all sequences and in the harder case.
- **The calibration without random choices passed too.** It is the default from ITSure 0.3.0 on.
- **Against a fixed cutoff:** at an error rate of 10%, ITSure gave the right genus to 35% of the sequences
  whose genus is in the reference, and 3% of all the genus names it gave were wrong. The genus of the
  best match at 97% identity or more was right for 30% of them, and 7% of those names were wrong.
- **When the genus is missing from the reference** (435 sequences), ITSure declared about a quarter of
  them absent at 10%. It gave 7% a wrong genus and left the rest unresolved.

One thing to keep in mind: the answers are UNITE's names. For the 5,219 test sequences without a species
name, the genus may itself rest on similarity to older sequences. The 2,574 new species are the
cleaner test.

## Second run: species, genus and family rank

25 December 2026, with ITSure 0.3.0. The full output is in
[results](results/2026-12-25_all_ranks_itsure_0.3.0.txt).

**Decided before the run**

1. `every` is now the calibration of ITSure at all three ranks. At species and family rank, UNITE has not
   tested it yet.
2. It holds at a rank if the share of wrong decisions among test sequences whose species, genus or family
   is in the reference is no higher than the rate asked for, at 5%, 10% and 20%.
3. If it misses that at a rank, we say so here, and that rank goes back to the calibration of the paper
   if that one does hold.
4. SINTAX and the fixed cutoffs are there for comparison. They decide nothing.

**What we found**

| wrong decisions at an error rate of | 5% | 10% | 20% |
|---|---|---|---|
| species rank: 2,471 sequences whose species is in the reference | | | |
| - every species in turn | 4.5% | 9.3% | 16.6% |
| - calibration of the paper | 6.4% | 10.1% | 17.4% |
| genus rank: 10,264 sequences | | | |
| - every species in turn | 2.2% | 5.1% | 12.0% |
| - calibration of the paper | 1.7% | 4.1% | 9.9% |
| family rank: 10,635 sequences | | | |
| - every genus in turn | 0.4% | 0.9% | 2.0% |
| - calibration of the paper | 0.5% | 1.0% | 2.7% |

- **The error rate held at all three ranks**, so this calibration stays.
- **The paper's calibration went over it at species rank**, at 5% and slightly at 10%. That is in the
  range of its random choices: ten others gave 3.8% to 6.5% and 8.5% to 10.5%.
- **SINTAX named more genera at the same share of wrong names.** At a support of 0.95 it gave the right
  genus to 70% of the sequences whose genus is in the reference, and 5.5% of all the genus names it gave
  were wrong. ITSure at an error rate of 20% gave 59%, with 5.8% wrong. SINTAX was ahead at family rank
  too: 85% with 1.4% wrong, against 74% with 1.3% for ITSure at 30%. At species rank the two were about
  equal.

**What we changed**

The last point has a simple cause. ITSure 0.3.0 kept every genus on the list that was within a set number
of points of the best match: 13 points at an error rate of 10%. That number was the same for a close match
as for a distant one. A sequence that matched one genus at 99% and the next at 90% stayed unresolved.

ITSure 0.4.0 has a second limit: how many times as far from the sequence a genus is as the best match. In
that example, the second genus is 7 times as far (10% away against 1%, with half a percent added to both).
A genus that is past either limit is off the list. The two limits are set together on the calibration
sequences, so that the right genus is still off the list no more often than the error rate allows.

We worked this out on 11,000 ITS2 sequences of CBS strains ([how to repeat it](#the-cbs-sequences)), not on UNITE. With part of them as the
reference and 4,645 others as the test, ITSure at 10% gave the right genus to 17.3% of the sequences
instead of 6.1%. Wrong decisions were 4.3% instead of 4.2%. These sequences are much harder than those of
UNITE 10.2: 39% of them are from genera that the reference does not hold.

It has a price. The error rate that close matches now use up has to be saved somewhere else, so sequences
that are far from everything in the reference keep a longer list, and the name their candidates share is
more often a high one. Of the 4,605 soil sequences of the paper, matched against the same CBS reference,
161 got a family name instead of 196, and 80 a genus instead of 53.

## Third run: two limits for the list

25 December 2026, with ITSure 0.4.0. The full output is in
[results](results/2026-12-25_two_limits_itsure_0.4.0.txt), and so are
[the tables behind it](results/2026-12-25_two_limits_itsure_0.4.0_tables.zip). With them, the figure can be
drawn and every number checked without the UNITE files.

**Decided before the run**

1. **The error rate holds** at a rank if the share of wrong decisions among test sequences whose species,
   genus or family is in the reference is no higher than the rate asked for, at 5%, 10% and 20%.
2. **The second limit stays** if the error rate holds at all three ranks and if, at genus rank, ITSure
   gives more right names with it than without it at the same share of wrong names (part 6 of the output,
   in the line of SINTAX 0.95). If not, ITSure goes back to one limit.
3. **The rest is description:** the names shared by all candidates (part 4), the soil sequences, SINTAX and
   the fixed cutoffs. We report them whatever comes out.

This is the third look at the same test sequences. The second limit was not tuned on them, but the second
run is the reason that it exists.

**What we found**

| wrong decisions at an error rate of | 5% | 10% | 20% |
|---|---|---|---|
| species rank: 2,471 sequences whose species is in the reference | | | |
| - two limits | 4.9% | 9.4% | 16.9% |
| - one limit | 4.5% | 9.3% | 16.6% |
| genus rank: 10,264 sequences | | | |
| - two limits | 2.1% | 5.3% | 11.7% |
| - one limit | 2.2% | 5.1% | 12.0% |
| family rank: 10,635 sequences | | | |
| - two limits | 0.5% | 1.0% | 2.2% |
| - one limit | 0.4% | 0.9% | 2.0% |

- **The error rate held at all three ranks.** The figure shows every rate from 1% to 30%. Only species rank
  went over anywhere, and by very little: 4.2% at 4%, and 1.01% at 1%.
- **The second limit stays.** At the same share of wrong names (5.5%), ITSure gave the right genus to 60% of
  the sequences with it and to 56% without it. At an error rate of 10%, it gave the right genus to 43%
  instead of 35%, the right species to 20% instead of 11%, and the right family to 59% instead of 42%.
- **It costs little.** At 10%, 2,081 of the 4,605 soil sequences got a genus, instead of 1,297. Another 516
  got a family name, instead of 996. Together that is 2,597 instead of 2,293.
- **SINTAX is still ahead at genus and family rank.** At a support of 0.95 it gave the right genus to 70% of
  the sequences and the right family to 85%. At the same share of wrong names, ITSure gave 60% and 77%. At
  species rank the two were about equal (40% and 41%).

![Results of the third run](results/2026-12-25_two_limits_itsure_0.4.0.png)

**a**, the share of wrong decisions at every error rate from 1% to 30%, among sequences whose species, genus or
family is in the reference. The lighter line shows the harder case: at genus rank only the 2,574 sequences
whose species the reference does not hold, and at family rank only the 371 whose genus it does not hold.
**b**, the share of those sequences that get their right name, against the share of wrong ones among all names
given. The names given to sequences whose species, genus or family is missing from the reference count as
wrong. ITSure is drawn from an error rate of 1% to 40%, SINTAX from a support of 1.00 to 0.50, and the best
match from 100% to 85% identity, wherever a method gives at least 100 names.

## Further checks

The first two came after the third run, and nothing in ITSure was changed because of them. The last one came
before it: this is where the second limit was worked out.

### Phyla

```bash
python3 evaluation/phyla.py ageing
```

The rates above are averages over all fungi. For the phyla with at least 100 test sequences whose species or
genus is in the reference, they look like this ([full output](results/2026-12-25_by_phylum_itsure_0.4.0.txt)):

| wrong decisions at an error rate of | sequences | 5% | 10% | 20% |
|---|---|---|---|---|
| species rank: Ascomycota | 1,175 | 4.7% | 8.6% | 16.3% |
| - Basidiomycota | 1,123 | 3.4% | 8.4% | 15.7% |
| - Glomeromycota | 132 | 17.4% | 23.5% | 25.0% |
| genus rank: Ascomycota | 4,591 | 2.2% | 4.8% | 11.0% |
| - Basidiomycota | 5,248 | 1.7% | 5.2% | 11.6% |
| - Glomeromycota | 229 | 7.4% | 12.7% | 23.1% |
| - Mucoromycota | 151 | 7.9% | 11.3% | 19.9% |

The error rate held for the two large phyla and not for the arbuscular mycorrhizal fungi (Glomeromycota). Most
of the mistakes there are sequences declared absent although their species is in the reference: no named
species in it is more than 80.3% identical to them. At family rank the rate held in every phylum.

### Sequences just like the calibration sequences

```bash
python3 evaluation/halves.py ageing/calibration.tsv
```

The ageing test depends on what UNITE happened to add. This check does not. It takes the calibration sequences
themselves, sets the limits with those of half of the genera, picked at random, and decides on the others. It
does that 200 times ([full output](results/2026-12-25_halves_itsure_0.4.0.txt)):

| wrong decisions at an error rate of | 5% | 10% | 20% |
|---|---|---|---|
| species rank | 4.5% | 9.2% | 18.4% |
| genus rank | 4.8% | 9.5% | 18.8% |
| family rank | 3.1% | 10.0% | 19.6% |

On average the error rate holds. A single draw can be over it, above all at family rank: at 10%, the middle 95%
of the draws there run from 3.9% to 16.9%. There are far fewer families than genera, and a few large ones hold
much of the weight.

### The CBS sequences

```bash
git clone https://github.com/vuthuyduong/dnabarcoder
python3 evaluation/cbs.py dnabarcoder/data cbs
python3 evaluation/ageing.py cbs/old.fasta cbs/new.fasta -o cbs/ageing
```

This makes two "releases" from the ITS2 sequences of CBS strains and runs the ageing test on them, in a few
minutes on a laptop. The sequences and names are real, and what changes between the releases is made up. We used
the files of dnabarcoder commit 715994e. The output is in
[results](results/2026-12-25_cbs_itsure_0.4.0.txt).
