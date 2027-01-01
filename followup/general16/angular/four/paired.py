"""Pure integer verification of the full pair-indexed PSD blocks in a degree range.

A product type may multiply an arbitrary polynomial, so its indicator
has no degree cost in this test. Require Gram feasibility on input as well.
"""

import sys
from collections import Counter
from math import lcm

from descent import exact, indices
from integral import read, schur


def moment_data(path):
    N, B, t, Q = read(path)
    C = [[Counter() for j in t] for i in t]

    def plus(i, j, a, b, c, d, w):
        if i > j:
            return
        x = a + b + c + d
        y = a - b + c - d
        z = a + b - c - d
        v = a - b - c + d
        # The second axis of either frame may be reversed.
        if y < 0:
            y = -y
            v = -v
        if z < 0:
            z = -z
            v = -v
        if y == 0 or z == 0:
            v = abs(v)
        C[i][j][x, y, z, v] += w

    for (i, j, k, l, o, s), w in Q.items():
        a, b, c, d, e, f = t[i], t[j], t[k], t[l], t[o], t[s]
        # Leading minors of the labelled Gram matrix, scaled by B.
        g = B * B - a * a
        u = g * B - B * (b * b + c * c) + 2 * a * b * c
        v = g * B - B * (d * d + e * e) + 2 * a * d * e
        h = g * f - B * (b * d + c * e) + a * (b * e + c * d)
        assert g > 0 and u > 0 and u * v > h * h
        plus(i, i, B, a, a, B, 2 * w)
        plus(i, j, B, b, a, c, 4 * (N - 2) * w)
        plus(i, s, b, d, c, e, (N - 2) * (N - 3) * w)
    return N, B, t, C


def negative(A):
    # Exhibit a negative leading principal minor, computing determinants
    # by fraction-free elimination.
    prev = 1
    n = len(A)
    for i in range(n):
        t = A[i][i]
        if t < 0:
            return i + 1
        assert t > 0
        for j in range(i + 1, n):
            for k in range(i + 1, j + 1):
                a, rem = divmod(t * A[j][k] - A[j][i] * A[k][i], prev)
                assert rem == 0
                A[j][k] = a
        prev = t
    raise AssertionError("all leading principal minors are positive")


def total_block(A, B, t, p, q, total):
    """Compress an integer matrix to endpoint polynomials of degree at most total.
    The orientation degree p+q is imposed separately.
    """
    d = p + q
    w = (total - d) // 2 + 1
    assert w > 0
    if w >= len(t):
        return A
    J = indices(p, q)
    r = len(J)
    maps = []
    for k, i in enumerate(J):
        e = (q + i) // 2
        # The frame coefficient is proportional to (B+t)^((p-i)/2)
        # times (B-t)^((q+i)/2). Undo the congruence in check().
        denom = [(B + u) ** e * (B - u) ** (d // 2 - e) for u in t]
        clear = lcm(*denom)
        for j in range(w):
            maps.append([(l * r + k, (clear // denom[l]) * u**j) for l, u in enumerate(t)])
    return [[sum(a * b * A[i][j] for i, a in U for j, b in V) for V in maps] for U in maps]


def check(path, D, reject=False, total=None, line_data=None):
    N, B, t, C = line_data if line_data is not None else moment_data(path)
    m = len(t)
    print("order", N, "types", m, "max degree", D, flush=True)
    moments = {}

    def mat(exp, d):
        a, b, c, h = exp
        assert (c + h) % 2 == (b + h) % 2 == 0 and (d - a - b - c - h) % 2 == 0
        if exp not in moments:
            moments[exp] = {
                (i, j): sum(w * x**a * y**b * z**c * v**h for (x, y, z, v), w in C[i][j].items())
                for i in range(m)
                for j in range(i, m)
            }
        R = moments[exp]
        # Clear factors in normalized frame coordinates by a common
        # congruence for the entire (p,q) block.
        X = [(B + u) ** ((d - a - b) // 2) * (B - u) ** ((d - d % 2 - c - h) // 2) for u in t]
        Y = [(B + u) ** ((d - a - c) // 2) * (B - u) ** ((d - d % 2 - b - h) // 2) for u in t]
        return {(i, j): (v * X[i] * Y[j]) << (d - sum(exp)) for (i, j), v in R.items()}

    for d in range(0, D + 1, 2 if line_data is not None else 1):
        nb = 0
        for q in range(d // 2 + 1):
            p = d - q
            pol = exact(p, q)
            r = len(pol)
            n = m * r
            if n == 0:
                continue
            entries = [[0] * n for _ in range(n)]
            common = lcm(*(c.denominator for line in pol for g in line for c in g.values()))
            powers = {a: mat(a, d) for a in {u for line in pol for g in line for u in g}}
            for k, line in enumerate(pol):
                for l, g in enumerate(line):
                    for exp, co in g.items():
                        val = co.numerator * (common // co.denominator)
                        for (i, j), w in powers[exp].items():
                            entries[i * r + k][j * r + l] += val * w
            for i in range(n):
                for j in range(i):
                    if i // r == j // r:
                        assert entries[i][j] == entries[j][i]
                    entries[i][j] = entries[j][i]
            if total is not None:
                entries = total_block(entries, B, t, p, q, total)
            if reject and d == D:
                print(
                    "Verified through",
                    D - 1,
                    "then negative leading minor at",
                    p,
                    q,
                    "of order",
                    negative(entries),
                )
                return
            try:
                # The Schur routine may lose one unit per rounded entry.
                # Apply a uniform binary shift so this loss is negligible.
                schur([[x << 100 for x in line] for line in entries])
            except AssertionError:
                print("failed at", p, q, flush=True)
                raise
            nb += 1
        print("degree", d, "blocks", nb, "powers to date", len(moments), flush=True)
    print("PASS", N, "through", D, *(("total", total) if total is not None else ()), flush=True)


if __name__ == "__main__":
    for path in sys.argv[2:]:
        check(path, int(sys.argv[1]))
