"""Exact finite-frequency obstruction to a sharp polynomial using the signed cube."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import isqrt, comb
from pathlib import Path
import sys


@lru_cache(None)
def one(label):
    sig, fraction = label.split()
    r, s = map(int, sig[1:])
    n = 8 - r - s
    t = Q(fraction)
    assert 0 <= r <= 8 and 0 <= s <= 8 and n >= 0 and 0 < t <= 1
    assert sig[0] in ("+", "-") and (sig[0] == "+" or s == 0)
    # t is the squared cosine of half the missing coordinates' angles.
    X = [Q(1)] * r + [Q(-1)] * s + [2 * t - 1] * n
    w = Q(0) if s else t**n
    a = Q(isqrt(w.numerator), isqrt(w.denominator))
    assert a * a == w
    if sig[0] == "-":
        a = -a
    G = {(0, 0): Q(1)}
    H = {(-1, 0): a}
    for x in X:
        for (u, v), z in list(G.items()):
            G[u + 1, v] = G.get((u + 1, v), 0) + x * z
            G[u, v + 1] = G.get((u, v + 1), 0) + (2 * x * x - 1) * z
        for (_, v), z in list(H.items()):
            H[-1, v + 1] = H.get((-1, v + 1), 0) + (2 * x - 1) * z
    M = {d: z / comb(8, d[1]) for d, z in H.items()}
    for (u, v), z in G.items():
        M[u, v] = z / (comb(8, u) * comb(8 - u, v))
    assert len(M) == 54
    return M


def norm(d):
    u, v = d
    return 2 + 2 * v if u == -1 else u + 4 * v


def tests(support):
    Y = [(one(i), one(j)) for i, j in support]
    for a, b in combinations_with_replacement(one("+80 1"), 2):
        yield (a, b), [(x[a] * y[b] + x[b] * y[a]) / 2 for x, y in Y]


def replay(path):
    support = []
    mass = []
    for s in Path(path).read_text().splitlines():
        if s and not s.startswith("#"):
            a, b, c, d, p = s.split()
            support.append((a + " " + b, c + " " + d))
            mass.append(int(p))
    assert min(mass) > 0 and support[0] == ("+80 1", "+80 1")
    D = sum(mass)
    assert 64 * mass[0] > D
    zero = 0
    count = 0
    for (a, b), row in tests(support):
        count += 1
        z = sum(v * w for v, w in zip(row, mass))
        n = norm(a) + norm(b)
        if n == 0:
            assert z == D
        elif n < 4:
            assert z == 0
        else:
            assert z >= 0
        zero += z == 0
    assert count == 1485
    print("frequencies", len(mass), "tests", count, "zeros", zero)
    print("ratio in 1e-10, rounded down", 64 * mass[0] * 10**10 // D)
    print("score ceiling in 1e-10, rounded up", -(-D * 10**10 // mass[0]))
    return Q(mass[0], D)


if __name__ == "__main__":
    assert __debug__
    for path in sys.argv[1:] or ["support.txt"]:
        replay(path)
