"""Exact Gegenbauer and Bernstein checks for one open interval of chords."""

from fractions import Fraction as Q
from math import comb, prod

lo = Q("9.6")
hi = Q("12.25")

cases = [
    ("0", ".2925", ".115", 5152, 28),
    (".01", ".28", ".125", 5580, 29),
    (".025", ".28", ".11", 6370, 30),
]


def roots(e, a, b):
    return [-1, 1 - hi / (8 + 2 * e), 1 - lo / 8, 1 - 2 / (4 + e), a, a, b, b]


def gegen(A):
    v = [Q(1)]
    for x in A:
        z = [Q(0)] * (len(v) + 1)
        for j, h in enumerate(v):
            z[j] -= x * h
            z[j + 1] += (j + 14) * h / (2 * j + 14)
            if j:
                z[j - 1] += j * h / (2 * j + 14)
        v = z
    return v


def bern(A, x, y):
    # Coefficients in t^i (1-t)^(d-i) divided by binomial(d,i).
    v = [Q(1)]
    for a in A:
        l = [(x - a) * h for h in v] + [0]
        r = [0] + [(y - a) * h for h in v]
        v = [u + w for u, w in zip(l, r)]
    return max(w / comb(len(A), j) for j, w in enumerate(v))


def verify(e, a, b, D, K, n=32):
    A = roots(e, a, b)
    assert -1 < A[1] < A[2] < 0 < A[3] < 1
    v = gegen(A)
    assert all(c > 0 for c in v)
    u = prod(1 - h for h in A)
    assert sum(v) == u and u < D * v[0]
    print("excess", e, "constant", v[0], "Gegenbauer", [round(float(c / v[0]), 5) for c in v])
    # At most k0 common neighbors on a chord.
    k0 = 8 // (lo - 8 - 4 * e)
    worst = []
    for k in range(1, k0 + 1):
        x = max(A[1], -Q(1, k) - e / 2)
        y = A[2]
        assert x <= y
        step = (y - x) / n
        best = max(bern(A, x + j * step, x + (j + 1) * step) for j in range(n))
        worst.append(k * best / v[0])
    print("diagonal", float(u / v[0]), "costs", [round(float(z), 6) for z in worst])
    assert max(worst) < K


if __name__ == "__main__":
    assert __debug__
    for e, a, b, D, K in cases:
        verify(Q(e), Q(a), Q(b), D, K)
    print("PASS")
