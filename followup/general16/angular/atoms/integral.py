"""Independent check by integrating powers. Requires python-flint."""

from collections import Counter
import json
from functools import lru_cache
from math import comb
from pathlib import Path
import sys
from flint import fmpq as Q

if not __debug__:
    raise RuntimeError("Enable assertions")
cut = 22


@lru_cache(None)
def kernels(n, u):
    # Polynomials in the squared cosine, after dividing odd ones by cosine.
    moments = [Q(1)]
    for j in range(1, cut // 2 + 1):
        moments.append(moments[-1] * (2 * j - 1) / (n + 2 * j - 3))

    def moment(j, s, parity):
        return sum(
            comb(j, parity * r) * u ** (j // parity - r) * (s * (1 - u)) ** r * moments[r]
            for r in range(j // parity + 1)
        )

    return [moment(j, -1, 2) for j in range(cut)], moment(cut // 2, 1, 1)


def pd(a):
    assert [list(t) for t in zip(*a)] == a
    for i in range(len(a)):
        assert a[i][i] > 0, i
        for j in range(i + 1, len(a)):
            q = a[j][i] / a[i][i]
            for k in range(i + 1, j + 1):
                a[j][k] -= q * a[k][i]


def test(n, r, d, sums):
    m = len(r)
    tail = [0] * m
    A = [
        [[d[i] * (r[i] if l % 2 else 1) if i == j else Q(0) for i in range(m)] for j in range(m)]
        for l in range(cut)
    ]
    for (i, j, h), weight in sums.items():
        assert weight > 0
        u = h * h / (r[i] * r[j])
        assert 0 <= u < 1
        g, b = kernels(n, u)
        for l, p in enumerate(g):
            A[l][i][j] += weight * p * (h if l % 2 else 1)
        tail[i] += ((weight * b) ** 2 * 10**24 / (d[i] * d[j])).floor().isqrt() + 1
    for deg, x in enumerate(A):
        try:
            pd(x)
        except AssertionError:
            print("degree", deg)
            raise
    print(n, "positive through", cut - 1, "tail per trillion", max(tail))
    assert max(tail) < 10**12


def run(name):
    x = json.loads(Path(name).read_text())
    N = x["size"]
    a, b = x["radius"]
    L = Q(a, b)
    C = x["base"]
    T = [Q(t, C) for t in x["cos"]]
    m = len(T)
    assert L >= 4 and N >= 3 and max(T) == 1 - 2 / L and min(T) > -1
    assert len(set(T)) == m
    r = [1 - t * t for t in T]
    Y = Counter()
    Z = Counter()
    for i, j, k, w in x["orbits"]:
        assert 0 <= i <= j <= k < m and w > 0
        for p, q, t in [(i, j, k), (j, k, i), (k, i, j)]:
            Y[q] += w
            h = T[t] - T[p] * T[q]
            Z[p, q, h] += Q((N - 2) * w, 2)
            Z[q, p, h] += Q((N - 2) * w, 2)
    d = [Q(Y[i]) for i in range(m)]
    assert min(d) > 0
    print(name, "size", N, "squared radius", L, "types", m)
    test(16, [Q(1)], [sum(d)], {(0, 0, t): (N - 1) * y for y, t in zip(d, T)})
    test(15, r, d, Z)


for path in sys.argv[1:]:
    run(path)
