"""Independent check on triangles in the two dimensional domain.
The ascending side for positive j has squared lengths A + j b + 4 j^2.
Use exact integers for the polynomial part and upward rounding for incoming terms.
"""

from functools import cache
from pathlib import Path
from math import comb, isqrt
from collections import Counter
import json, sys

root = Path(__file__).resolve().parent
p = root.parents[1] / "solo16/annulus"
sys.path.insert(0, str(p / "twelve"))
from scalar import F, H, B, up

g = json.loads((root / "angular.json").read_text())
assert g["n"] == 16 and g["denom"] == 10**17
table = g["rows"]
assert len(table) == 193 and all(len(r) == 4 for r in table)
record = json.loads((p / "coefficients.json").read_text())
w = record["W_10000"]
assert min(w) == w[0] == 0 and record["a_1000"] == 965
lam = 1 + F(1, 10**13)
assert lam * lam * F(55, 200) < F(275001, 10**6)
assert 3 * (lam - 1) * max(sum(abs(x) * 6**i for i, x in enumerate(row)) for row in table) < 40000
units = 10**20
count = Counter()


@cache
def factors(s):
    return isqrt((s.numerator * 10**32) // s.denominator), H(s)[1]


@cache
def incoming(r, u):
    # Units of 10^-20, before summation. Projection at most u/(2 sqrt r).
    d, h = factors(r)
    y = max(0, u * 10**16 / (2 * d) - F(965, 1000))
    if not y:
        return 0
    v = F(0)
    for c in reversed(w):
        v = v * y + c
    return up(275001 * v.numerator * h * units, 10**6 * 10000 * B * v.denominator)


def value(a, b, j, L):
    return a + j * b + 4 * j * j * L


def upper(pts, ids, L, table=table):
    # Expand the exact sum as p(delta_b) + delta_a q(delta_b).
    x0, y0 = pts[0]
    den = L * (8 * L) ** 6
    p = [0] * 8
    q = [0] * 7
    for j in ids:
        vals = [value(x, y, j, L) for x, y in pts]
        i = min(191, 16 * min(vals) // L - 160)
        assert 0 <= i < 192 and max(vals) * 16 <= (161 + i) * L
        db0 = y0 + 8 * j * L
        left = 16 * vals[0] - (160 + i) * L
        for k, (a, c) in enumerate(zip(table[i], table[i + 1])):
            h = 2 * k
            r = a * L + (c - a) * left
            v = 16 * (c - a)
            for t in range(h + 1):
                m = comb(h, t) * db0 ** (h - t) * (8 * L) ** (6 - h)
                p[t] += m * r
                p[t + 1] += m * v * j
                q[t] += m * v
    da = max(abs(x - x0) for x, y in pts)
    db = max(abs(y - y0) for x, y in pts)
    lead = p[0] + max((x - x0) * q[0] + (y - y0) * p[1] for x, y in pts)
    rem = sum(abs(p[k]) * db**k for k in range(2, 8)) + da * sum(
        abs(q[k]) * db**k for k in range(1, 7)
    )
    return up((lead + rem) * 1000, den)


def check(pts, first, mark, L=32, depth=0, ids=None, old=None):
    if ids is None:
        # Relatively open face. Flags are constant since grid diagonals are included.
        M = L * len(pts)
        s = {j: sum(value(x, y, j, L) for x, y in pts) for j in range(-4, 5)}
        for j in (-1, 0, 1):
            sizes = [value(x, y, j, L) for x, y in pts]
            assert min(sizes) * 16 // L + 1 >= up(max(sizes) * 16, L)
        if any(10 * M < r and 16 * r < first * M for r in s.values()):
            return
        if s[0] % (2 * M) == 0 and (s[-1] % (2 * M) == 0 or s[1] % (2 * M) == 0):
            return
        ids = [j for j in (-1, 0, 1) if s[j] < 22 * M and s[j] % (2 * M)]
        if not ids:
            return
        assert s[0] < 22 * M
        assert all(10 * M < s[j] < 22 * M for j in ids)
        old = [j for j in s if abs(j) >= 2 or s[j] >= 22 * M]
        assert all(4 * s[j] >= 79 * M for j in (-4, -3, -2, 2, 3, 4))
    price = mark if pts[0][0] == 8 * L else 0
    paid = 40000000 + upper(pts, ids, L)
    for j in old:
        low = min(value(x, y, j, L) for x, y in pts)
        assert 4 * low >= (88 if abs(j) == 1 else 79) * L
        high = max(abs(y + 8 * j * L) for x, y in pts)
        paid += incoming(F(low, L), F(high, L))
    if paid < price:
        count[len(pts), depth] += 1
        return
    assert len(pts) > 1 and depth < 20, (pts, L, ids, old, paid)
    # Subdivide along the longest edge.
    edges = [
        ((x - u) ** 2 + (y - v) ** 2, i, j)
        for i, (x, y) in enumerate(pts)
        for j, (u, v) in enumerate(pts)
    ]
    _, i, j = max(edges)
    for z in [i, j]:
        a = [(2 * x, 2 * y) for x, y in pts]
        a[z] = tuple(sum(v) for v in zip(pts[i], pts[j]))
        check(a, first, mark, 2 * L, depth + 1, ids, old)


def main(first=188, mark=34 * 10**14):
    assert first == 188
    edges = set()
    verts = set()
    for x in range(321, 704, 2):
        for y in range(1, 128, 2):
            c = [(x + u, y + v) for u, v in [(1, 1), (1, -1), (-1, -1), (-1, 1)]]
            for a, b in zip(c, c[1:] + c[:1]):
                check([(x, y), a, b], first, mark)
                edges.add(tuple(sorted((a, b))))
                edges.add(tuple(sorted(((x, y), a))))
    for y in range(64):
        edges.add(((256, y), (256, y + 1)))
    for edge in sorted(edges):
        verts.update(edge)
        check(edge, first, mark)
    for pt in sorted(verts):
        check([pt], first, mark)
    print(
        "Partition with",
        len(verts),
        "vertices,",
        len(edges),
        "edges and",
        192 * 64 * 4,
        "triangles",
    )
    print("Nonempty checks by (vertices, depth)", sorted(count.items()))
    print("Two-variable check passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
