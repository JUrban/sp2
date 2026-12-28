"""Second test. Integrate the zonal polynomial and bound the whole tail by its absolute moment."""

import json
from itertools import permutations, product
from functools import lru_cache
from math import comb
from pathlib import Path
from flint import fmpq as Q
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

K = 28


@lru_cache(None)
def kernel(n, u):
    # u is cosine squared. Return P_j divided by cosine for odd j.
    moments = [Q(1)]
    for i in range(1, K // 2 + 1):
        moments.append(moments[-1] * (2 * i - 1) / (n + 2 * i - 3))

    def moment(j, s, parity):
        return sum(
            comb(j, parity * r) * u ** (j // parity - r) * (s * (1 - u)) ** r * moments[r]
            for r in range(j // parity + 1)
        )

    v = [moment(j, -1, 2) for j in range(K)]
    return v, moment(K // 2, 1, 1)


def pd(A):
    B = [list(row) for row in A]
    assert all(B[i][j] == B[j][i] for i in range(len(B)) for j in range(i))
    for k in range(len(B)):
        assert B[k][k] > 0
        for i in range(k + 1, len(B)):
            l = B[i][k] / B[k][k]
            for j in range(k + 1, i + 1):
                B[i][j] -= l * B[j][k]


def rowbound(a, b):
    v = a * a / b * 10**24
    return v.floor().isqrt() + 1


def verify(file, mode):
    weights = json.loads(Path(file).read_text())
    S = weights["base"]
    D = {4: weights["X"][0], 6: weights["X"][1]}
    assert S > 0 and min(D.values()) > 0
    links = {}
    quads = {}
    for x, y, z, t in weights["T"]:
        assert min(x, y, z) >= 4 and t > 0 and (x, y, z) not in links
        assert (2 * x + 2 * y - z) * z > (x - y) ** 2
        for w in permutations((x, y, z)):
            links[w] = t
    for a, b, c, d, e, f, w in weights["Q"]:
        h = [[0, a, b, c], [a, 0, d, e], [b, d, 0, f], [c, e, f, 0]]
        assert w > 0 and min(a, b, c, d, e, f) >= 4
        assert (a, b, c, d, e, f) not in quads
        for i, j, k, l in permutations(range(4)):
            quads[h[i][j], h[i][k], h[i][l], h[j][k], h[j][l], h[k][l]] = w
    test((4, 6), [Q(4), Q(6)], list(D.values()), S, links, 16)

    def accept(a, b, c):
        if b in D and c in D:
            return True
        if mode == 3:
            return a == 4 and min(b, c) == 4
        return a in D and (b in D or c in D)

    for a, b, d, c, e, f in quads:
        if accept(a, b, c) and accept(a, d, e):
            assert (a, b, c) in links and (a, d, e) in links
    for a in sorted(set(k[0] for k in links)):
        cells = [(b, c) for t, b, c in links if t == a and accept(a, b, c)]

        def area(b, c):
            return b - Q((a + b - c) ** 2, 4 * a)

        if cells:
            test(
                cells,
                [area(*k) for k in cells],
                [links[a, b, c] for b, c in cells],
                D.get(a, None),
                quads,
                15,
                a,
            )
    print("Both shells per million", D[4] * 10**6 // (4320 * S), D[6] * 10**6 // (61440 * S))
    print(
        "Weighted per million",
        (41599 * D[4] + 1000 * D[6]) * 10**6 // (S * (41599 * 4320 + 1000 * 61440)),
    )
    print("CROSS PASS")


def test(cells, r, d, p, w, n, a=0):
    m = len(cells)
    A = [
        [[Q(d[i]) * (r[i] if k % 2 else 1) if i == j else Q(0) for j in range(m)] for i in range(m)]
        for k in range(K)
    ]
    B = [0] * m
    F = sorted(set(t[-1] for t in w))
    for i, j in product(range(m), repeat=2):
        for f in F:
            if a:
                b, c = cells[i]
                e, h = cells[j]
                u = w.get((a, b, e, c, h, f), 0)
                if not u:
                    continue
                g = Q(b + e - f, 2) - Q((a + b - c) * (a + e - h), 4 * a)
            else:
                u = w.get((cells[i], cells[j], f), 0)
                if not u:
                    continue
                g = (r[i] + r[j] - f) / 2
            q = g * g / (r[i] * r[j])
            assert 0 <= q < 1
            L, E = kernel(n, q)
            for k, v in enumerate(L):
                A[k][i][j] += v * u * (g if k % 2 else 1)
            B[i] += rowbound(E * u, d[i] * d[j])
    if p:
        for i, j in product(range(m), repeat=2):
            A[0][i][j] -= Q(d[i] * d[j], p)
    for H in A:
        pd(H)
    assert max(B) < 10**12
    print(a, m, "tail per trillion", max(B))


if __name__ == "__main__":
    assert sys.argv[2] in ("3", "4")
    verify(sys.argv[1], int(sys.argv[2]))
