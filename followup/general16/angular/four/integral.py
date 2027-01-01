"""All degrees of the marked-pair tests. Pure integer verification.

Run with one or more JSON paths. Each weight is per labelled tetrahedron,
not total orbit mass. Weights can have an arbitrary common factor.
"""

from collections import Counter
from functools import lru_cache
from itertools import permutations
import json
from math import comb, isqrt, prod
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")


def read(path):
    data = json.loads(Path(path).read_text())
    N, B, t = data["N"], data["den"], data["products"]
    assert isinstance(N, int) and N >= 4
    assert isinstance(B, int) and B > 0
    assert t == sorted(set(t), reverse=True)
    assert all(type(u) is int and -B < u and 2 * u <= B for u in t)
    Q = {}
    for *v, w in data["entries"]:
        assert len(v) == 6 and all(type(i) is int and 0 <= i < len(t) for i in v)
        assert type(w) is int and w > 0
        G = [[None] * 4 for _ in range(4)]
        for i in range(1, 4):
            for j in range(i):
                G[i][j] = G[j][i] = v[i * (i - 1) // 2 + j]
        orbit = {
            tuple(G[p[i]][p[j]] for i in range(4) for j in range(i)) for p in permutations(range(4))
        }
        assert tuple(v) == min(orbit)
        for key in orbit:
            assert key not in Q
            Q[key] = w
    assert Q
    return N, B, t, Q


def schur(A):
    """Lower approximations. A symmetric entry error below 1 is
    dominated by nI in dimension n."""
    n = len(A)
    assert all(A[i][j] == A[j][i] for i in range(n) for j in range(i))
    low = []
    for i in range(n):
        d = A[i][i]
        assert d > 0, (i, d)
        low.append(d)
        for k in range(i + 1, n):
            x = A[k][i]
            for j in range(i + 1, k + 1):
                A[k][j] += (-x * A[j][i]) // d
            A[k][k] -= n - i - 1
    return min(low)


def unit(n, h):
    return prod(range(n - 2, n - 2 + h))


@lru_cache(maxsize=None)
def coeff(n, D):
    # For moments of the first coordinate in dimension n-1.
    v = [
        comb(D, j) * prod(2 * h + 1 for h in range(j)) * prod(n - 1 + 2 * h for h in range(j, D))
        for j in range(D + 1)
    ]
    return v


def bound(n, D, u, v):
    # Upper bound in units 2^-80 for every degree >= 2D.
    a = u * u
    b = v - a
    assert b >= 0
    c = coeff(n, D)
    y = c[0]
    z = 1
    for j in range(1, D + 1):
        z *= b
        y = y * a + c[j] * z
    return -((-y << 80) // (c[0] * v**D))


def check(n, diag, radius, terms, factor, D):
    # Each entry receives a sum of contributions
    # w * P_h^n(u / sqrt(radius[i] radius[j])).
    assert n in (16, 15, 14)
    assert diag and factor > 0
    idx = sorted(diag)
    m = len(idx)
    ix = {x: i for i, x in enumerate(idx)}
    r = [radius[x] for x in idx]
    d = [diag[x] for x in idx]
    assert min(r) > 0 and min(d) > 0
    checks = Counter()
    comparison = [[(d[i] << 80) if i == j else 0 for j in range(m)] for i in range(m)]
    Acc = [[[0] * m for _ in range(m)] for _ in range(2 * D)]
    for (a, b, u), w in terms.items():
        i, j = ix[a], ix[b]
        assert w > 0 and w == terms[b, a, u]
        checks[a] += w
        z = r[i] * r[j]
        assert u * u < z
        comparison[i][j] -= factor * w * bound(n, D, u, z)
        if i < j:
            continue
        x, y = 0, 1
        for h, A in enumerate(Acc):
            A[i][j] += w * y
            x, y = y, (2 * h + n - 2) * u * y - h * (h + n - 3) * z * x
    assert checks == diag
    tail = schur(comparison)
    min_pivot = 1 << 200
    for h, A in enumerate(Acc):
        # Congruence by diag(r_i^(h/2)/floor(sqrt(r_i^h))).
        # Scale the matrix by 2^120 / sum d, round down each
        # entry, subtract mI for all rounding errors.
        s = [isqrt(x**h) for x in r]
        norm = unit(n, h)
        denom = norm * sum(d)
        for i in range(m):
            for j in range(i + 1):
                v = A[i][j] * factor
                if i == j:
                    v += norm * d[i] * r[i] ** h
                A[i][j] = A[j][i] = (v << 120) // (denom * s[i] * s[j])
            A[i][i] -= m
        min_pivot = min(min_pivot, schur(A))
    print(
        "dimension",
        n,
        "order",
        m,
        "degrees below",
        2 * D,
        "pivot >=",
        2 ** (min_pivot.bit_length() - 1),
        "tail pivot >=",
        2 ** (tail.bit_length() - 1),
        flush=True,
    )


def verify(path, D=18, marks=2, signed_data=None):
    N, B, t, Q = signed_data if signed_data is not None else read(path)
    print("N", N, "products", len(t), "labelled", len(Q), "total", sum(Q.values()), flush=True)
    P = Counter()
    T = Counter()
    for (i, j, k, l, o, s), w in Q.items():
        P[i] += w
        T[i, j, k] += w
    assert set(P) == set(range(len(t)))
    diag = Counter({0: sum(P.values())})
    check(16, diag, {0: B}, Counter({(0, 0, t[i]): w for i, w in P.items()}), N - 1, D)
    terms = Counter()
    for (i, j, k), w in T.items():
        terms[i, j, B * t[k] - t[i] * t[j]] += w
    check(15, P, {i: B * B - t[i] ** 2 for i in P}, terms, N - 2, D)
    if marks==1:
        print("PASS",N,"all degrees through one mark")
        return
    assert marks==2
    for i, t0 in enumerate(t):
        R = B * B - t0 * t0
        d = Counter()
        r = {}
        for (u, j, k), w in T.items():
            if u != i:
                continue
            d[j, k] = w
            a, b = t[j], t[k]
            r[j, k] = B * (R - a * a - b * b) + 2 * t0 * a * b
        e = Counter()
        for (u, j, k, l, o, h), w in Q.items():
            if u != i:
                continue
            a, b, c, f = t[j], t[k], t[l], t[o]
            value = R * t[h] - B * (a * c + b * f) + t0 * (a * f + b * c)
            e[(j, k), (l, o), value] += w
        check(14, d, r, e, N - 3, D)
    print("PASS", N, "all degrees", flush=True)


if __name__ == "__main__":
    for path in sys.argv[1:]:
        verify(path)
