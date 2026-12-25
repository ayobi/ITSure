# Evaluation

## The ageing test

Does the error rate hold for sequences that UNITE added after the reference was made?

UNITE 10.0 (19.02.2025) is the reference. The test sequences are those that UNITE 10.2 (20.11.2026)
gives a genus name and that the reference does not hold. ITSure decides on them at genus rank, and the
names in UNITE 10.2 are the answers. The reference gets the names of UNITE 10.2 too, so that a renamed
genus does not count as a mistake.

```bash
python3 evaluation/ageing.py unite_10.0.ITS2.fasta unite_10.2.ITS2.fasta -o ageing --threads 32
```

It prints a summary and writes it to `ageing/summary.txt`. `ageing/test.tsv` has one row per test
sequence, and `ageing/every_species.tsv` one per calibration sequence.

### Decided before the first run on UNITE

Written on 25 December 2026.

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

What we find is reported either way.
