"""The decisions: identified, unresolved or absent, at an error rate the user chooses.

This is the three-outcome identification of O'Brien, Marín and Parada (IMA Fungus, in press).
Half of the error rate is spent on the absence test and half on the list of candidates.

  absent       the best match is lower than almost all best matches of sequences whose taxon
               is known to be in the reference
  otherwise    the candidates are the taxa within a set distance (the width) of the best match:
               one candidate means identified, several mean unresolved

Both limits come from calibration sequences: sequences of the reference that were matched against
the rest as if their own species was missing (their own genus, for family rank). reference.py
says how they are chosen. Each one has a weight, and serves the absence test, the width or both.

Identities are whole tenths of a percent, as vsearch prints them: 97.3% is 973. The paper's
scripts used decimals, and rounding could drop a candidate that sat exactly on the edge.
"""

from itertools import accumulate

from .unite import RANKS

FLOOR = 500     # vsearch only reports matches of 50% identity or more
ABSENCE, WIDTH, BOTH = "absence", "width", "both"     # what a calibration sequence is used for


class Ranking:
    """Calibration sequences ranked by their best identity, to see where a new one falls."""

    def __init__(self, calibration):                  # (best identity, weight)
        at = [0] * 1001
        for best, weight in sorted(calibration):
            at[best] += weight
        self._up_to = list(accumulate(at))
        self.weight = self._up_to[-1]

    def p_value(self, best):
        """Share of the weight that matches no better, counting the new sequence itself as 1."""
        return (1 + self._up_to[best]) / (1 + self.weight)


def upper_limit(values, share):
    """The value that new ones exceed at most this share of the time, from (value, weight).

    None if there is too little weight for such a share.
    """
    values = sorted(values)
    need, so_far = (1 - share) * (1 + sum(weight for _, weight in values)), 0
    for value, weight in values:
        so_far += weight
        if so_far >= need:
            return value
    return None


class Limits:
    """What an error rate means for one reference and rank.

    calibration: (use, best, own, weight) for each calibration sequence: what it is used for, its
    best identity to any taxon, its best identity to its own taxon (0 if it did not match it),
    and its weight.
    """

    def __init__(self, calibration, error_rate):
        share = 0.5 * error_rate
        ranking = Ranking((best, weight) for use, best, _, weight in calibration if use != WIDTH)
        self.absent_to = max((b for b in range(1001) if ranking.p_value(b) <= share), default=None)
        self.width = upper_limit([(best - (own or FLOOR), weight) for use, best, own, weight in calibration
                                  if use != ABSENCE and ranking.p_value(best) > share], share)
        self.too_few = 1 / (1 + ranking.weight) > share      # to declare anything absent
        self._all = Ranking((best, weight) for _, best, _, weight in calibration)

    def absence_p(self, best):
        """p-value of the absence test on its own, which uses every calibration sequence."""
        return self._all.p_value(best)

    def decide(self, matches):
        """(outcome, candidates) from {taxon: identity}, the closest candidate first.

        candidates is None when the list reaches below the 50% limit of the search. Taxa down
        there were never seen, so the sequence could belong to any taxon.
        """
        best = max(matches.values(), default=0)
        if self.absent_to is not None and best <= self.absent_to:
            return "absent", []
        if self.width is None or best - self.width <= FLOOR:
            return "unresolved", None
        candidates = sorted((t for t, s in matches.items() if s >= best - self.width),
                            key=lambda t: (-matches[t], t))
        return ("identified" if len(candidates) == 1 else "unresolved"), candidates


def shared_name(lineages):
    """(rank, name, lineage) at the lowest rank where all these lineages have the same name.

    If the right taxon is among the candidates, the name they all share is right too. That is
    why a name above genus keeps the error rate of the list it comes from.
    """
    lineages = list(lineages)
    common = [names[0] if len(set(names)) == 1 else "" for names in zip(*lineages)]
    for i in range(len(common) - 1, -1, -1):
        if common[i]:
            text = ";".join(f"{r[0]}__{n}" for r, n in zip(RANKS, common[:i + 1]))
            return RANKS[i], common[i], text
    return "", "", ""
