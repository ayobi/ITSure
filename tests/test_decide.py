import random

import pytest

from itsure.decide import Limits, p_value, shared_name, upper_limit


def test_p_value_counts_sequences_that_match_no_better():
    rng = random.Random(1)
    for _ in range(50):
        known = [rng.randrange(500, 1001) for _ in range(rng.randrange(1, 60))]
        best = rng.randrange(480, 1001)
        assert p_value(sorted(known), best) == (1 + sum(k <= best for k in known)) / (len(known) + 1)


def test_upper_limit():
    assert upper_limit(list(range(1, 100)), 0.05) == 95
    assert upper_limit([3, 1, 2], 0.05) is None            # three values cannot support 5%
    assert upper_limit([], 0.05) is None


def limits(width, absent_to=None):
    x = Limits([(1, 900, 900), (2, 900, 900)], 0.1)
    x.width, x.absent_to = width, absent_to
    return x


def test_outcomes():
    x = limits(width=20, absent_to=700)
    assert x.decide({"A": 990, "B": 940}) == ("identified", ["A"])
    assert x.decide({"A": 990, "B": 975}) == ("unresolved", ["A", "B"])
    assert x.decide({"A": 700}) == ("absent", [])
    assert x.decide({}) == ("absent", [])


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


@pytest.mark.parametrize("rate", [0.05, 0.10, 0.20])
def test_the_error_rate_holds(rate):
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
            rows.append((1 + k % 2, max(m.values(), default=0), m.get(own, 0)))
        x = Limits(rows, rate)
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
