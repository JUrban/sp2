"""Exact test of all zonal degrees, using integer polynomials and a tail estimate."""

from itertools import combinations, permutations
from math import isqrt
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

E = list(combinations(range(4), 2))
P = [tuple(E.index(tuple(sorted((q[i], q[j])))) for i, j in E) for q in permutations(range(4))]


def orbit(t):
    return {tuple(t[j] for j in p) for p in P}


def definite(a):
    # Leading principal minors by fraction-free elimination.
    assert list(map(list, zip(*a))) == a
    old = 1
    while a:
        d = a[0][0]
        if d <= 0:
            return False
        a = [
            [(d * y - x * z) // old for y, z in zip(row[1:], a[0][1:])]
            for row in a[1:]
            for x in row[:1]
        ]
        old = d
    return True


def check(name, n, r, D, terms, total, limit=28):
    # P_j(H/sqrt(R)) = B_j / (d_j * R**(j/2)).
    s = len(r)
    assert min(r) > 0 and min(D) > 0
    z = [(i, j, h, w, r[i] * r[j]) for i, j, h, w in terms]
    assert all(w > 0 and h * h < R for i, j, h, w, R in z)
    b = [1] * len(z)
    a = [0] * len(z)
    d = old = 1
    scale = 10**9
    for k in range(limit + 1):
        m = [[0] * s for _ in range(s)]
        for i in range(s):
            m[i][i] = D[i] * d * r[i] ** k
        for (i, j, h, w, R), u in zip(z, b):
            m[i][j] += w * u
        if not k and total:
            m = [[total] + D] + [[v] + row for v, row in zip(D, m)]
        assert definite(m), (name, k)
        if k == limit:
            cost = [0] * s
            for (i, j, h, w, R), p, q in zip(z, a, b):
                u = p * (d // old)
                num = q * q - 2 * h * q * u + R * u * u
                den = (R - h * h) * d * d * R ** (k - 1)
                cost[i] += isqrt((num * (w * scale) ** 2) // (den * D[i] * D[j])) + 1
            assert max(cost) < scale, (name, "tail", max(cost))
            print(
                name, "types", s, "terms", len(z), "PSD through", k, "tail per billion", max(cost)
            )
            return
        if k == 0:
            a, b = b, [h for i, j, h, w, R in z]
        else:
            a, b = (
                b,
                [
                    (2 * k + n - 2) * h * q - k * R * (d // old) * p
                    for (i, j, h, w, R), p, q in zip(z, a, b)
                ],
            )
            old, d = d, d * (k + n - 2)


def run(path, mode):
    o = json.loads(Path(path).read_text())
    base = o["base"]
    assert mode in (3, 4)
    X = dict(zip((4, 6), o["X"]))
    assert all(type(v) == int and v > 0 for v in [base, *X.values()])
    T = {}
    for *q, v in o["T"]:
        assert all(type(x) == int and x >= 4 for x in q)
        assert len(q) == 3 and type(v) == int and v > 0
        assert sum(t in X for t in q) >= 2
        for a, b, c in set(permutations(q)):
            assert (a, b, c) not in T and 4 * a * b > (a + b - c) ** 2
            T[a, b, c] = v
    quads = set()
    by = {}
    for *q, v in o["Q"]:
        assert all(type(x) == int and x >= 4 for x in q)
        assert len(q) == 6 and type(v) == int and v > 0
        span = orbit(q)
        assert min(span) not in quads
        quads.add(min(span))
        used = False
        for a, b, d, c, e, f in span:
            u = a + b - c
            w = a + d - e
            h = 2 * a * (b + d - f) - u * w
            r = 4 * a * b - u * u
            s = 4 * a * d - w * w
            assert r > 0 and s > 0 and h * h < r * s
            if sum(t in X for t in (a, b, c)) >= 2:
                assert (a, b, c) in T
            if keep(a, b, c, X, mode) and keep(a, d, e, X, mode):
                by.setdefault(a, []).append(((b, c), (d, e), h, v))
                used = True
        assert used
    print(
        "Mode",
        mode,
        "mass unit 1 /",
        base,
        "triangle orbits",
        len(o["T"]),
        "tetrahedron orbits",
        len(quads),
    )
    print("Shell numerators", *X.values())
    A = 41599 * X[4] + 1000 * X[6]
    B = base * (41599 * 4320 + 1000 * 61440)
    print("Weighted ratio", A, "/", B, "floor to ppm", 10**6 * A // B)
    indices = {x: i for i, x in enumerate(X)}
    terms = [
        (indices[a], indices[b], a + b - c, y) for (a, b, c), y in T.items() if a in X and b in X
    ]
    check("Center", 16, [2 * u for u in X], list(X.values()), terms, base)
    labels = sorted({a for a, b, c in T if keep(a, b, c, X, mode)})
    assert set(by) <= set(labels)
    for a in labels:
        L = sorted((b, c) for t, b, c in T if a == t and keep(a, b, c, X, mode))
        indices = {u: i for i, u in enumerate(L)}
        r = [4 * a * b - (a + b - c) ** 2 for b, c in L]
        D = [T[a, b, c] for b, c in L]
        terms = [(indices[u], indices[v], h, w) for u, v, h, w in by.get(a, [])]
        check("Edge " + str(a), 15, r, D, terms, X.get(a, 0))
    print("All degrees passed")
    return X, base, A, B


def keep(a, b, c, X, mode):
    return (
        (b in X and c in X)
        or (a == 4 and (b == 4 or c == 4))
        or (mode == 4 and a in X and (b in X or c in X))
    )


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]))
