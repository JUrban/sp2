"""Exact check of the projection obstruction. No search program is imported."""

import json
from functools import lru_cache
from fractions import Fraction as Q
from pathlib import Path
from math import lcm, comb
from collections import defaultdict, Counter

from flint import fmpz_poly as Poly
import cover

if not __debug__:
    raise RuntimeError("Enable assertions")


def harmonic(n, j):
    # In variables a,b,D with D the ambient squared radius.
    p = {(0, 0, 0): 1}

    def recurrence(p, axis, k, twolam):
        prev = {}
        for i in range(1, k + 1):
            z = defaultdict(int)
            for (a, b, d), w in p.items():
                z[a + 1 - axis, b + axis, d] += (2 * i + twolam - 2) * w
            for (a, b, d), w in prev.items():
                factor = (i + twolam - 2) * (i - 1) * w
                z[a, b, d + 1] -= factor
                if axis:
                    z[a + 2, b, d] += factor
            prev, p = p, z
        return p

    p = recurrence(p, 0, n - j, 14 + 2 * j)
    p = recurrence(p, 1, j, 13)
    # Laplacian in sixteen real coordinates, checking harmonicity directly
    lap = defaultdict(int)
    for (a, b, d), w in p.items():
        assert a + b + 2 * d == n and min(a, b, d) >= 0
        lap[a - 2, b, d] += w * a * (a - 1)
        lap[a, b - 2, d] += w * b * (b - 1)
        lap[a, b, d - 1] += w * d * (32 + 4 * (a + b + d - 1))
    assert not any(lap.values())
    return p


def relations(n):
    if n in (2, 4, 6):
        return [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    return {
        8: [(16, 1, 0), (-88, 0, 1)],
        10: [(-8, 1, 0), (272, 0, 1)],
        12: [(-200, 8, 1)],
        14: [(160, -16, 1)],
    }[n]


@lru_cache(None)
def basis(J):
    result = []
    for n in range(2, 15, 2):
        for rel in relations(n):
            for j in range(min(n + 1, J)):
                result.append((rel, harmonic(n, j)))
    return result


def unpack(J, c):
    # Sum the three shell averages. Each harmonic gives a linear relation
    # on sums, hence the factor of the shell size below.
    assert len(c) == 2 + len(basis(J)) and all(type(x) is int for x in c)
    out = []
    for m, N in enumerate([4320, 61440, 522720], start=2):
        P = [[0] * (15 - j) for j in range(J)]
        P[0][0] = [-c[0] - c[1], c[0], c[1]][m - 2]
        for (rel, F), v in zip(basis(J), c[2:], strict=True):
            factor = N * rel[m - 2] * v
            for (i, j, d), w in F.items():
                P[j][i] += factor * w * (2 * m) ** d
        out.append(P)
    return out


@lru_cache(None)
def subdivide(k, bins):
    return [
        [(Poly([bins - h, bins - h - 1]) ** (k - j) * Poly([h, h + 1]) ** j) for j in range(k + 1)]
        for h in range(bins)
    ]


def bound(P, tile, bins):
    # Homogenize in two unit interval parameters by t/(1+t), z/(1+z).
    # Entries below are polynomials in t. The list index is degree in z.
    x, y, (a, b), (c, d) = tile
    assert 0 <= x <= y and a + b * x <= c + d * x and a + b * y <= c + d * y
    v = [x, y, a + b * x, a + b * y, c + d * x, c + d * y]
    scale = lcm(*(q.denominator for q in v))
    X, Y, L, R, U, V = [int(q * scale) for q in v]
    A = Poly([X, Y])
    B = Poly([scale, scale])
    ap = [A**h for h in range(15)]
    bp = [B**h for h in range(15)]
    k = len(P) - 1
    low = Poly([L, R])
    high = Poly([U, V])
    out = [Poly([]) for _ in P]
    for j, row in enumerate(P):
        line = sum((w * ap[i] * bp[14 - j - i] for i, w in enumerate(row) if w), Poly([]))
        for u in range(j + 1):
            f = line * low ** (j - u) * high**u * comb(j, u)
            for h in range(k - j + 1):
                out[u + h] += f * comb(k - j, h)
    # Replace the second coordinate by each of the bins, using positive
    # integer multiples of the Bernstein coefficients on the smaller tile.
    for block in subdivide(k, bins):
        for i in range(15):
            p = sum((col[i] * mult for col, mult in zip(out, block, strict=True)), Poly([]))
            assert p.degree() == k and all(w < 0 for w in p.coeffs()), (i, p, tile)


def load(path):
    rows = []
    area = Q(0)
    for line in Path(path).read_text().splitlines():
        coords, *data = json.loads(line)
        box = tuple(map(Q, coords))
        a, b, c, d = box
        assert 0 <= a < b <= Q(7, 4) and Q(-1, 192) <= c < d <= 1
        for (l, r, u, v), _ in rows:
            assert a >= r or b <= l or c >= v or d <= u
        rows.append((box, data))
        area += (b - a) * (d - c)
    assert area == Q(7, 4) * Q(193, 192)
    return rows


def check(path):
    rows = load(path)
    widths = Counter()
    outside = count = squares = 0
    for n, (box, data) in enumerate(rows):
        if data == ["outside"]:
            assert cover.skip(box)
            outside += 1
            continue
        J, step, div, c = data
        assert 2 <= J <= 15 and step >= 1 and div >= 1
        widths[J] += 1
        groups = unpack(J, c)
        for m, P in enumerate(groups, 2):
            pieces = list(cover.tiles(m, box, step))
            assert pieces
            for tile in pieces:
                try:
                    bound(P, tile, div)
                except Exception:
                    print("Failure at box", n, box, "shell", m)
                    raise
                count += 1
                squares += 15 * J * div
    print("Parameter regions", len(rows), "outside", outside, "using polynomials", dict(widths))
    print("Trapezoids", count, "strictly negative coefficients", squares)
    print("PASS")


if __name__ == "__main__":
    check(Path(__file__).with_name("data.jsonl"))
