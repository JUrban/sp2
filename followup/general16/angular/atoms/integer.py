"""Positive definiteness and an infinite tail, integer operations only."""

from itertools import permutations
from math import isqrt
from pathlib import Path
import json
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")


def positive(m):
    # Fraction-free Schur complements
    a = m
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


def check(n, r, D, entries, limit):
    t = len(r)
    assert min(D) > 0 and min(r) > 0 and limit >= 2
    z = [(i, j, h, w, r[i] * r[j]) for i, j, h, w in entries]
    assert all(w > 0 and h * h < R for i, j, h, w, R in z)
    last = [0] * len(z)
    now = [1] * len(z)
    d = old = 1
    for k in range(limit + 1):
        m = [[0] * t for _ in range(t)]
        diag = [0] * t
        for (i, j, h, w, R), u in zip(z, now):
            # Entry is u/(d*R^(k/2)), scaled up by w.
            # Truncation toward zero with error less than one.
            a = isqrt((w * u) ** 2 // (d * d * R**k))
            m[i][j] += a if u >= 0 else -a
            diag[i] += 1
        for i in range(t):
            m[i][i] += D[i] - diag[i]
        assert list(map(list, zip(*m))) == m
        assert positive(m), (n, k, "positivity")
        if k == limit:
            scale = 10**9
            cost = [0] * t
            for (i, j, h, w, R), p, q in zip(z, last, now):
                u = p * (d // old)
                num = q * q - 2 * h * q * u + R * u * u
                den = (R - h * h) * d * d * R ** (k - 1)
                cost[i] += isqrt((num * (w * scale) ** 2) // (den * D[i] * D[j])) + 1
            assert max(cost) < scale, (n, k, "tail", max(cost))
            print(n, "types", t, "through", k, "tail per billion", max(cost))
            return
        if not k:
            last, now = now, [h for i, j, h, w, R in z]
        else:
            last, now = (
                now,
                [
                    (2 * k + n - 2) * h * q - k * R * (d // old) * p
                    for (i, j, h, w, R), p, q in zip(z, last, now)
                ],
            )
            old, d = d, d * (k + n - 2)


def main(path, limit):
    a = json.loads(Path(path).read_text(), parse_float=lambda s: None)
    N, C, T = a["size"], a["base"], a["cos"]
    assert all(type(x) is int for x in [N, C] + T)
    assert N > 2 and C > 0 and T and T == sorted(set(T), reverse=True)
    A, B = a["radius"]
    assert type(A) is type(B) is int and A >= 4 * B > 0
    assert -C < min(T) and A * max(T) == C * (A - 2 * B)
    r = [C * C - t * t for t in T]
    D = [0] * len(T)
    edges = {}
    for i, j, k, mass in a["orbits"]:
        assert all(type(x) is int for x in (i, j, k, mass))
        assert 0 <= i <= j <= k < len(T) and mass > 0
        for key in permutations((i, j, k)):
            edges[key] = edges.get(key, 0) + mass
    L = []
    for (i, j, k), v in edges.items():
        D[i] += v
        L.append((i, j, C * T[k] - T[i] * T[j], (N - 2) * v))
    print(path, "size", N, "ordered triples of types", len(edges))
    check(16, [C], [sum(D)], [(0, 0, t, (N - 1) * v) for t, v in zip(T, D)], limit)
    check(15, r, D, L, limit)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 32)
