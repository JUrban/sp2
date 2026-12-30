"""Verify the contact inequalities with integer arithmetic and fractions."""

from fractions import Fraction as Q
from itertools import combinations as pairs, product
from math import comb

EDGES = list(pairs(range(6), 2))
MATCHINGS = [m for m in pairs(EDGES, 3) if len(set(sum(m, ()))) == 6]
FLAGS = [(e, m) for m in MATCHINGS for e in m]
assert len(FLAGS) == 45


def relation(i, j):
    if i >= 45:
        if j < 45:
            return relation(j, i)
        p, q = MATCHINGS[i - 45], MATCHINGS[j - 45]
        if p == q:
            return 4
        return 8 if set(p) & set(q) else 13
    a, p = FLAGS[i]
    if j >= 45:
        q = MATCHINGS[j - 45]
        if p == q:
            return 9
        if a in q:
            return 10
        return 11 if set(p) & set(q) else 12
    b, q = FLAGS[j]
    if a == b:
        return 0 if p == q else 1
    if p == q:
        return 2
    if set(a) & set(b):
        return 6 if set(p) & set(q) else 7
    if a in q or b in p:
        return 3
    return 5


def psd(A):
    """Symmetric fraction-free elimination using positive pivots only."""
    n = len(A)
    assert all(A[i][j] == A[j][i] for i, j in product(range(n), repeat=2))
    denom = 1
    rank = 0
    for k in range(n):
        v = A[k][k]
        assert v >= 0
        if not v:
            assert all(x == 0 for x in A[k][k:])
            continue
        rank += 1
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                x = v * A[i][j] - A[i][k] * A[k][j]
                A[i][j], rem = divmod(x, denom)
                assert rem == 0
        denom = v
    return rank


def test(rows, n):
    for w in rows:

        def entry(i, j):
            x = w[relation(i, j)] * 30000
            assert int(x) == x
            return int(x)

        mat = [[entry(i, j) for j in range(n)] for i in range(n)]
        print("matrix", n, "rank", psd(mat))


def rational(*x):
    return [Q(v, 10000) for v in x]


def kernel(t, a, b):
    return t * ((t + a) * (t * t - 1) * (t * t - 4) + (b - a) * Q(25, 33) * (3 * t * t - 8))


def crossed(rows):
    for k in (6, 7):
        a, b = rows[0][k], rows[1][k]
        v = [kernel(t, a, b) for t in (Q(1, 2), Q(-3, 2))]
        assert max(v) < 0
        print("pair", k, *v)


def verify_integer():
    # ordered 0,...,13 as in the flag tables
    rows = [
        [Q(23, 6), 3, 3]
        + rational(18883, 30000, 11922, a, b, 26003, 26250, 21250, 19314, 16814, 24014)
        for a, b in ((10984, 8235), (19226, 15069))
    ]
    test(rows, 60)
    crossed(rows)
    a, b = Q(9, 8), Q(63, 32)
    assert all(kernel(t, a, b) == -Q(45, 1408) for t in (Q(1, 2), Q(-3, 2)))
    print("nine labels", kernel(Q(1, 2), a, b))


def verify_interval(a, b, l, r, sign):
    # sign times kernel/t must be strictly positive.
    # coefficients in t, then substitute t=(L+Rv)/(1+v) on each subinterval
    c = [4 * a - Q(200, 33) * (b - a), 4, -5 * a + Q(25, 11) * (b - a), -5, a, 1]
    sub = 8
    lower = []
    for i in range(sub):
        L = l + (r - l) * Q(i, sub)
        R = l + (r - l) * Q(i + 1, sub)
        z = [0] * 6
        for j, v in enumerate(c):
            for k, h in product(range(j + 1), range(6 - j)):
                z[k + h] += sign * v * comb(j, k) * L ** (j - k) * R**k * comb(5 - j, h)
        assert min(z) > 0
        lower.append(min(z))
        assert L * z[0] == sign * kernel(L, a, b)
        assert R * z[-1] == sign * kernel(R, a, b)
    print("interval", l, r, "minimum coefficient", min(lower))


def verify_real():
    rows = [
        [4, 3, 3, Q(21, 20), 0, -Q(2, 5), Q(a, 1000), Q(b, 1000)]
        for a, b in ((-415, -892), (-305, -805))
    ]
    test(rows, 45)
    for k in (6, 7):
        a, b = rows[0][k], rows[1][k]
        verify_interval(a, b, Q(0), Q(1), -1)
        verify_interval(a, b, Q(-2), -Q(21, 20), 1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    verify_integer()
    verify_real()
