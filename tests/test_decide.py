import random

import pytest

from itsure.decide import ABSENCE, BOTH, WIDTH, Limits, Ranking, both_limits, shared_name, times_as_far, upper_limit


def test_p_value_counts_sequences_that_match_no_better():
    rng = random.Random(1)
    for _ in range(50):
        known = [rng.randrange(500, 1001) for _ in range(rng.randrange(1, 60))]
        best = rng.randrange(480, 1001)
        assert Ranking((k, 1) for k in known).p_value(best) == (1 + sum(k <= best for k in known)) / (len(known) + 1)


def test_upper_limit():
    assert upper_limit([(v, 1) for v in range(1, 100)], 0.05) == 95
    assert upper_limit([(3, 1), (1, 1), (2, 1)], 0.05) is None            # three values cannot support 5%
    assert upper_limit([], 0.05) is None


def test_a_weight_counts_like_that_many_sequences():
    rng = random.Random(3)
    for _ in range(30):
        some = [(rng.choice((ABSENCE, WIDTH, BOTH)), best := rng.randrange(600, 1001), rng.choice((0, rng.randrange(500, best + 1))),
                 rng.randrange(1, 4)) for _ in range(rng.randrange(5, 200))]
        repeated = [(use, best, own, 1) for use, best, own, weight in some for _ in range(weight)]
        for rate in (0.05, 0.1, 0.3):
            for as_paper in (False, True):
                a, b = Limits(some, rate, as_paper), Limits(repeated, rate, as_paper)
                assert (a.absent_to, a.width, a.times, a.too_few) == (b.absent_to, b.width, b.times, b.too_few)
                assert a.absence_p(800) == b.absence_p(800)


def test_two_limits_against_their_definition():
    """A taxon is off the list if at most the share of the calibration is as far out as it is. How far
    out: the weight that is as many points behind or more, or as many times as far or more, whichever
    is less. The new sequence counts as 1."""
    rng = random.Random(4)
    for _ in range(60):
        rows = []
        for _ in range(rng.randrange(1, 80)):
            best = rng.randrange(600, 1001)
            rows.append((best, rng.choice((best, rng.randrange(500, best + 1))), rng.choice((1, 0.5, 0.2, 1 / 3))))
        total, share = 1 + sum(w for *_, w in rows), rng.choice((0.025, 0.05, 0.1, 0.3))

        def weight_beyond(best, own):
            return min(sum(w for b, o, w in rows if b - o >= best - own),
                       sum(w for b, o, w in rows if times_as_far(b, o) >= times_as_far(best, own)))

        out = [(weight_beyond(b, o), w) for b, o, w in rows]
        points, times = both_limits(rows, share)
        for _ in range(40):
            best = rng.randrange(600, 1001)
            other = rng.randrange(500, best + 1)
            mine = 1 + weight_beyond(best, other)
            p = (1 + sum(w for x, w in out if x <= mine + 1e-9)) / total
            listed = points is None or (best - other <= points and times_as_far(best, other) <= times)
            if abs(p - share) > 1e-9:                     # not decided by the last digit
                assert listed == (p > share)


def limits(width, absent_to=None, times=None):
    x = Limits([(BOTH, 900, 900, 1)], 0.1)
    x.width, x.times, x.absent_to = width, times, absent_to
    return x


def test_outcomes():
    x = limits(width=20, absent_to=700)
    assert x.decide({"A": 990, "B": 940}) == ("identified", ["A"])
    assert x.decide({"A": 990, "B": 975}) == ("unresolved", ["A", "B"])
    assert x.decide({"A": 700}) == ("absent", [])
    assert x.decide({}) == ("absent", [])


def test_candidates_are_within_both_limits():
    assert times_as_far(1000, 990) == 3 and times_as_far(900, 795) == 2        # half a percent added to both
    x = limits(width=100, times=3)
    assert x.decide({"A": 1000, "B": 990}) == ("unresolved", ["A", "B"])       # 1 point behind, 3 times as far
    assert x.decide({"A": 1000, "B": 989}) == ("identified", ["A"])            # more than 3 times
    assert x.decide({"A": 900, "B": 800}) == ("unresolved", ["A", "B"])        # 10 points, 2 times
    assert x.decide({"A": 900, "B": 799}) == ("identified", ["A"])             # more than 10 points


def test_a_candidate_exactly_on_the_edge_is_kept():
    # 84.7 - 72.8 is 11.900000000000006 in decimals, which used to drop B at a width of 11.9
    assert limits(width=119).decide({"A": 847, "B": 728}) == ("unresolved", ["A", "B"])


def test_lists_that_reach_below_the_search_limit_could_be_any_taxon():
    assert limits(width=100).decide({"A": 600}) == ("unresolved", None)
    assert limits(width=100).decide({"A": 601}) == ("identified", ["A"])
    assert limits(width=None).decide({"A": 1000}) == ("unresolved", None)
    assert limits(width=100).decide({}) == ("unresolved", None)


FUNGI = ("Fungi", "Asco", "Sordario", "Hypocreales", "Nectriaceae")


def test_shared_name():
    a, b = FUNGI + ("Fusarium",), FUNGI + ("Nectria",)
    assert shared_name([a]) == ("genus", "Fusarium", "k__Fungi;p__Asco;c__Sordario;o__Hypocreales;f__Nectriaceae;g__Fusarium")
    assert shared_name([a, b]) == ("family", "Nectriaceae", "k__Fungi;p__Asco;c__Sordario;o__Hypocreales;f__Nectriaceae")
    assert shared_name([a, ("Fungi", "Basidio", "x", "y", "z", "Boletus")])[:2] == ("kingdom", "Fungi")
    assert shared_name([a, ("Plantae",) + b[1:]]) == ("family", "Nectriaceae", "k__;p__Asco;c__Sordario;o__Hypocreales;f__Nectriaceae")
    assert shared_name([("A", "1"), ("B", "2")]) == ("", "", "")


def test_blank_names_are_passed_over():
    a, b = FUNGI[:4] + ("", "Genus1"), FUNGI[:4] + ("", "Genus2")
    assert shared_name([a, b])[:2] == ("order", "Hypocreales")


@pytest.mark.parametrize("as_paper", [False, True])
@pytest.mark.parametrize("rate", [0.05, 0.10, 0.20])
def test_the_error_rate_holds(rate, as_paper):
    """Sequences whose taxon is in the reference get a wrong decision, or a wrong shared name,
    no more often than the error rate. 300 rounds of made-up identities."""
    rng = random.Random(5)
    lineage = {f"g{k}": ("Fungi", f"f{k // 4}", f"g{k}") for k in range(12)}

    def sequence():
        own = rng.choice(list(lineage))
        level = min(1000, int(rng.gauss(900, 60)))
        close = {t: level - abs(int(rng.gauss(0, 30))) if t == own else level - abs(int(rng.gauss(60, 50)))
                 for t in lineage}
        return own, {t: s for t, s in close.items() if s >= 500}

    wrong = wrong_name = total = 0
    for _ in range(300):
        rows = []
        for k in range(200):
            own, m = sequence()
            rows.append(((ABSENCE, WIDTH)[k % 2] if as_paper else BOTH, max(m.values(), default=0), m.get(own, 0), 1))
        x = Limits(rows, rate, as_paper)
        for _ in range(20):
            own, m = sequence()
            outcome, candidates = x.decide(m)
            total += 1
            bad = outcome == "absent" or (candidates is not None and own not in candidates)
            wrong += bad
            name = shared_name(lineage[t] for t in candidates)[1] if candidates else "Fungi"
            wrong_name += outcome == "absent" or name not in lineage[own]
            assert bad or name in lineage[own]              # right list, right shared name
    assert wrong_name <= wrong
    assert wrong / total <= rate + 0.012                     # 6,000 decisions: 3 standard errors at most
    assert wrong / total >= rate / 2                         # and it is not needlessly strict


def test_never_over_the_error_rate_when_all_weights_are_equal():
    """In any set of sequences, at most the error rate are judged wrongly when each in turn is the new one."""
    rng = random.Random(8)
    for trial in range(90):
        rows = []
        for _ in range(rng.choice((8, 20, 41))):
            if trial % 3 == 0:
                best = rng.randrange(500, 1001)
                own = best - int(rng.expovariate(1 / 60))
            elif trial % 3 == 1:                             # many ties
                best = rng.choice((600, 700, 800, 900, 1000))
                own = best - rng.choice((0, 0, 50, 100))
            else:                                            # some match nothing, or not their own taxon
                best = rng.choice((0, 500, 650, 1000))
                own = rng.choice((0, best))
            rows.append((BOTH, best, own if own >= 500 else 0, 1))
        for rate in (0.1, 0.25, 0.5):
            wrong = 0
            for k, (_, best, own, _) in enumerate(rows):
                matches = {name: s for name, s in (("best", best), ("own", own)) if s and (name == "own" or s != own)}
                outcome, candidates = Limits(rows[:k] + rows[k + 1:], rate).decide(matches)
                wrong += outcome == "absent" or (candidates is not None and "own" not in candidates)
            assert wrong <= rate * len(rows)
