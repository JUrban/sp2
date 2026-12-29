"""Supplementary checks to slots.pdf. Python standard library only."""

from fractions import Fraction as Q
from itertools import product, combinations
from functools import reduce
from operator import xor


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    I = range(1, 16)
    lines = [t for t in combinations(I, 3) if reduce(xor, t) == 0]
    assert len(lines) == 35
    for i in I:
        pairs = [set(t) - {i} for t in lines if i in t]
        assert len(pairs) == 7 and set.union(*pairs) == set(I) - {i}
    for b in (Q(1, 3), Q(1, 2), Q(1)):
        upper = b * b + 7 * (b * b + (1 - 2 * b) ** 2 if b <= Q(1, 2) else (1 - b) ** 2)
        assert upper <= 2
    print("triple supports and projection endpoints pass")
    # sqrt(2)-sqrt(15/8)>1/25
    assert (2 - Q(15, 8) - Q(1, 25) ** 2) > 0
    assert (2 - Q(15, 8) - Q(1, 25) ** 2) ** 2 > 4 * Q(15, 8) * Q(1, 25) ** 2
    assert Q(15, 8) + 1 == Q(23, 8) < Q(73, 25)
    for u in (Q(1, 4), Q(15, 8)):
        assert 2 + u <= Q(73, 25) or (2 + u - Q(73, 25)) ** 2 <= 4 * (u - Q(1, 4)) / 7
    g = Q(1, 250)
    assert Q(31, 8) < (2 - g) ** 2
    assert (1 + 100 * g) ** 2 < 2 and (Q(4, 3) + 4 * g) ** 2 < 2
    assert 13 * g < 4
    assert (Q(1, 50) / g - 1) ** 2 > 13
    print("cover, second neighbor and movement bounds pass")
    # Rim of the edge from 0 to 2e_0, with its constant coordinate removed.
    T = []
    for t in lines:
        for signs in product([-1, 1], repeat=3):
            z = [0] * 15
            for i, a in zip(t, signs):
                z[i - 1] = a
            T.append(z)
    assert len(T) == 280
    for i in range(15):
        assert sum(z[i] for z in T) == 0
        for j in range(15):
            assert sum(z[i] * z[j] for z in T) == (56 if i == j else 0)
    r = Q(1, 24)
    assert 71 * r * r + 92 * r - 4 < 0
    assert 2 * Q(1, 50) + Q(1, 50) ** 2 < r
    print("rim moments and energy constants pass")


if __name__ == "__main__":
    check()
