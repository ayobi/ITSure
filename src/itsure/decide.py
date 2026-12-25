"""The decisions: identified, unresolved or absent, at an error rate the user chooses.

This is the three-outcome identification of O'Brien, Marín and Parada (IMA Fungus, in press).
Half of the error rate is spent on the absence test and half on the list of candidates.

  absent       the best match is lower than almost all best matches of sequences whose taxon
               is known to be in the reference
  otherwise    the candidates are the taxa that are not much further away than the best match:
               one candidate means identified, several mean unresolved

"Not much further" has two limits, and a taxon has to be within both: how many percentage points it
is behind the best match, and how many times as far from the sequence it is. The second one is new in
ITSure. The paper only had the first.

All limits come from calibration sequences: sequences of the reference that were matched against
the rest as if their own species was missing (their own genus, for family rank). reference.py
says how they are chosen. Each one has a weight, and serves the absence test, the list or both.

Identities are whole tenths of a percent, as vsearch prints them: 97.3% is 973. The paper's
scripts used decimals, and rounding could drop a candidate that sat exactly on the edge.
"""

from itertools import accumulate

from .unite import RANKS

FLOOR = 500     # vsearch only reports matches of 50% identity or more
HALF = 5        # half a percent, about one base in an ITS2 of 200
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


def times_as_far(best, other):
    """How many times as far from the sequence a taxon is as the best match.

    Half a percent is added to both distances. Without it, everything would be infinitely further
    than a perfect match.
    """
    return (1000 - other + HALF) / (1000 - best + HALF)


def both_limits(rows, share):
    """The two limits (points behind, times as far) from (best, own, weight).

    The right taxon goes past one of them, or both, at most this share of the time. The two are set
    equally strict: on its own, each would be passed equally often.
    """
    points, times = {}, {}                            # each value -> the weight at that value or beyond
    for beyond, value in ((points, lambda best, own: best - own), (times, times_as_far)):
        so_far = 0
        for v, weight in sorted(((value(best, own), weight) for best, own, weight in rows), reverse=True):
            so_far += weight
            beyond[v] = round(so_far, 9)
    rarity = [(-min(points[best - own], times[times_as_far(best, own)]), weight) for best, own, weight in rows]
    rarest = upper_limit(rarity, share)
    if rarest is None or -rarest <= 1:                # the new sequence itself counts as 1
        return None, None
    return tuple(max(v for v, weight in beyond.items() if 1 + weight >= -rarest) for beyond in (points, times))


class Limits:
    """What an error rate means for one reference and rank.

    calibration: (use, best, own, weight) for each calibration sequence: what it is used for, its
    best identity to any taxon, its best identity to its own taxon (0 if it did not match it),
    and its weight.
    as_paper: only limit how many points a candidate may be behind.
    """

    def __init__(self, calibration, error_rate, as_paper=False):
        share = 0.5 * error_rate
        ranking = Ranking((best, weight) for use, best, _, weight in calibration if use != WIDTH)
        self.absent_to = max((b for b in range(1001) if ranking.p_value(b) <= share), default=None)
        rows = [(best, own or FLOOR, weight) for use, best, own, weight in calibration
                if use != ABSENCE and ranking.p_value(best) > share]
        if as_paper:
            self.width, self.times = upper_limit([(best - own, weight) for best, own, weight in rows], share), None
        else:
            self.width, self.times = both_limits(rows, share)
        self.too_few = 1 / (1 + ranking.weight) > share      # to declare anything absent
        self._all = Ranking((best, weight) for _, best, _, weight in calibration)

    def absence_p(self, best):
        """p-value of the absence test on its own, which uses every calibration sequence."""
        return self._all.p_value(best)

    def near(self, best, identity):
        """Does a taxon with this identity belong on the list?"""
        return best - identity <= self.width and (self.times is None or times_as_far(best, identity) <= self.times)

    def decide(self, matches):
        """(outcome, candidates) from {taxon: identity}, the closest candidate first.

        candidates is None when the list reaches below the 50% limit of the search. Taxa down
        there were never seen, so the sequence could belong to any taxon.
        """
        best = max(matches.values(), default=0)
        if self.absent_to is not None and best <= self.absent_to:
            return "absent", []
        if self.width is None or self.near(best, FLOOR):
            return "unresolved", None
        candidates = sorted((t for t, s in matches.items() if self.near(best, s)), key=lambda t: (-matches[t], t))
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
