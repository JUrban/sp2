"""Check both orientations of the 35 twelve-label representatives directly."""

import itertools
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")
from basis import W, span, q
from analyze_cases import match, signature


def impossible(T):
    # For each W solve by spanning the five-bit augmented equations.
    # Work in ambient coordinates, where d runs over W.
    pairs = [(x ^ y, q(x) ^ q(y)) for x, y in itertools.combinations(T, 2)]
    for w in W:
        eqs = [d + 256 * p for d, p in pairs if d in w]
        if 256 not in span(eqs):
            return False
    return True


def swap(x):
    return x ^ 17 if x & 17 in {1, 16} else x


def verify():
    T = [list(map(int, l.split())) for l in open("classes12.log").readlines()[2:]]
    counts = Counter()
    for i, t in enumerate(T):
        assert len(set(t)) == len(t) == 12 and t[0] == 0
        assert impossible(t) and impossible(list(map(swap, t)))
        assert all(signature(t) != signature(s) or not match(s, t) for s in T[:i])
        S = span(t)
        assert len(S) == 32
        counts[sum(map(q, S))] += 1
    assert counts == {8: 7, 12: 2, 16: 17, 20: 9}
    print("Blocked representatives by nonsingular count", sorted(counts.items()))


if __name__ == "__main__":
    verify()
