# Evaluation

## The ageing test

Does the error rate hold for sequences that UNITE added after the reference was made?

UNITE 10.0 (19.02.2025) is the reference. The test sequences are those that UNITE 10.2 (20.11.2026)
names and that the reference does not hold. ITSure decides on them, and the names in UNITE 10.2 are
the answers. The reference gets the names of UNITE 10.2 too, so that a renamed genus does not count as
a mistake.

```bash
python3 evaluation/ageing.py unite_10.0.ITS2.fasta unite_10.2.ITS2.fasta -o ageing --threads 32
```

It prints a summary and writes it to `ageing/summary.txt`. `ageing/test.tsv` has one row per test
sequence and rank, and `ageing/calibration.tsv` one per calibration sequence and rank.

Two calibrations are compared. `as paper` holds out one random species of every genus and splits those
sequences into two random halves. `every` holds out every species in turn, so nothing is random.

## First run: genus rank

25 December 2026, with ITSure 0.2.0. The full output is in
[results](results/2026-12-25_genus_itsure_0.2.0.txt).

**Decided before the run**

1. **Main result:** the share of wrong decisions among test sequences whose genus is in the reference,
   at error rates of 5%, 10% and 20%, with the calibration ITSure 0.2.0 uses (`paper` in the output).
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

**Decided before the run**, on 25 December 2026, after the first run at genus rank

1. `every` is now the calibration of ITSure at all three ranks. At species and family rank, UNITE has not
   tested it yet.
2. It holds at a rank if the share of wrong decisions among test sequences whose species, genus or family
   is in the reference is no higher than the rate asked for, at 5%, 10% and 20%.
3. If it misses that at a rank, we say so here, and that rank goes back to the calibration of the paper
   if that one does hold.
4. SINTAX and the fixed cutoffs are there for comparison. They decide nothing.
