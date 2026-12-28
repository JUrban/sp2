"""Exact enumeration of the two short shells in Section 10."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product

SIGNS = (
    "+--+-+--",
    "--++---+",
    "----++-+",
    "-+-++---",
    "+-+-+---",
    "++-----+",
    "-++--+--",
    "++++++-+",
)
C = [[1 if c == "+" else -1 for c in line] for line in SIGNS]
assert all(
    sum(a * b for a, b in zip(u, v)) == 8 * (i == j)
    for i, u in enumerate(C)
    for j, v in enumerate(C)
)


def tally(w):
    # u=w/sqrt(2), (a,b) even and odd coordinate positions of w
    a, b = w[0::2], w[1::2]
    s = sum(x * x for x in w) // 2
    assert sum(w) % 4 == 0
    q = sum(x * x for x in a) + sum(a[i] * b[j] * C[i][j] for i in range(8) for j in range(8))
    return s, q


def shell():
    for i, j in combinations(range(16), 2):
        for a, b in product([-2, 2], repeat=2):
            w = [0] * 16
            w[i], w[j] = a, b
            yield w
    for m in range(1, 16):
        for p in (0, 1):
            A = [j for j in range(16) if (m & j).bit_count() % 2 == p]
            for signs in product([-1, 1], repeat=8):
                w = [0] * 16
                for j, v in zip(A, signs):
                    w[j] = v
                if sum(signs) % 4 == 0:
                    yield w
                else:
                    for k in range(16):
                        if k not in A:
                            for t in (2, -2):
                                w[k] = t
                                yield w.copy()
                            w[k] = 0


tbl = Counter(tally(w) for w in shell())
assert tbl == {
    (4, 0): 2160,
    (4, 8): 2160,
    (6, -12): 240,
    (6, -4): 8640,
    (6, 4): 30240,
    (6, 12): 20160,
    (6, 20): 2160,
}
for (s, q), n in sorted(tbl.items()):
    print(s, Fraction(q, 16), n)


def mass(m):
    return sum(Fraction(max(0, q) * n, 16) for (s, q), n in tbl.items() if s == m)


assert mass(4) == 1080 and mass(6) == 25380
alpha = Fraction(16, 8 * 16380)
beta = Fraction(2, 8 * 16380)
margin = Fraction(1, 2) - alpha * mass(4) - beta * mass(6)
assert margin == -Fraction(1, 52)
print("alpha", alpha, "beta", beta, "difference", margin)
print(
    "fraction of beta allowed at this alpha", (Fraction(1, 2) - alpha * mass(4)) / (beta * mass(6))
)
print("PASS")
