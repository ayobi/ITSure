"""The decisions: identified, unresolved or absent, at an error rate the user chooses.

This is the three-outcome identification of O'Brien, Marín and Parada (IMA Fungus, in press).
Half of the error rate is spent on the absence test and half on the list of candidates.

  absent       the best match is lower than almost all best matches of sequences whose taxon
               is known to be in the reference
  otherwise    the candidates are the taxa within a set distance (the width) of the best match:
               one candidate means identified, several mean unresolved

Both limits come from calibration sequences, split into two halves when the reference was
built. The first half sets the limit of the absence test and the second half sets the width.

Identities are whole tenths of a percent, as vsearch prints them: 97.3% is 973. The paper's
scripts used decimals, and rounding could drop a candidate that sat exactly on the edge.
"""

import math
from bisect import bisect_right

from .unite import RANKS

FLOOR = 500     # vsearch only reports matches of 50% identity or more


def p_value(calibration, best):
    """Share of calibration sequences that match no better, counting the sequence itself."""
    return (1 + bisect_right(calibration, best)) / (len(calibration) + 1)


def upper_limit(values, share):
    """The value that new values exceed at most this share of the time. None: too few values."""
    k = math.ceil((len(values) + 1) * (1 - share))
    return sorted(values)[k - 1] if values and k <= len(values) else None


class Limits:
    """What an error rate means for one reference and rank.

    calibration: (half, best, own) for each calibration sequence: its half (1 or 2), its best
    identity to any taxon, and its best identity to its own taxon (0 if it did not match it).
    """

    def __init__(self, calibration, error_rate):
        share = 0.5 * error_rate
        first = sorted(best for half, best, _ in calibration if half == 1)
        self.absent_to = max((b for b in range(1001) if p_value(first, b) <= share), default=None)
        self.width = upper_limit([best - (own or FLOOR) for half, best, own in calibration
                                  if half == 2 and p_value(first, best) > share], share)
        self.too_few = 1 / (len(first) + 1) > share          # to declare anything absent
        self._all = sorted(best for _, best, _ in calibration)

    def absence_p(self, best):
        """p-value of the absence test on its own, which uses every calibration sequence."""
        return p_value(self._all, best)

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
