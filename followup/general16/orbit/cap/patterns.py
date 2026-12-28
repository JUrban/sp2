"""Reduce the compatible near contacts to a finite list of signed subset pairs."""

from fractions import Fraction as Q
from itertools import product, combinations_with_replacement as multisets
from collections import Counter
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import outside

if not __debug__:
    raise RuntimeError("Enable assertions")

# All intervals here are in millionths. The order fixes the type labels 0,..,5.
U = 10**6
ranges = [
    (2467070, 2471830),
    (2610470, 2613400),
    (2665160, 2672010),
    (2798650, 2803230),
    (2807990, 2812020),
    (3112470, 3117410),
]
# 15 possible pairs of band indices, given by their multiplicities for each type.
lookup = [
    {(3, 6): 15},
    {(3, 7): 5, (4, 6): 10},
    {(1, 8): 1, (5, 6): 14},
    {(5, 7): 15},
    {(5, 7): 14, (6, 6): 1},
    {(5, 8): 2, (7, 7): 13},
]
sizes = [15, 5, 1, 15, 14, 2]
anchors = [4694071, 6110122, 6701606, 8009081, 8098206, 11150483]
H = list(map(Q, (".018", ".0095", ".033", ".018", ".018", ".036")))
bases = {1: Q("-.4"), 3: Q(".125"), 4: Q(".4"), 5: Q(".5")}
amplitude = [Q(a, 10**7) for a in anchors]
g = Q(".0024")
M = Q("1.415")
bands = [(Q(max(1000000, a + 1200), U), Q(b - 1200, U)) for a, b in outside.S]


def traits(i):
    # Positive entries in the template, common shift coefficient, individual error.
    L = []
    for a, b in lookup[i]:
        if a == b:
            L.append((Q(0), 0, Q(".0041" if a == 6 else ".0096")))
        else:
            tol = Q(".00161" if i == 1 else ".012" if a == 1 else ".002")
            L.append((amplitude[i] - bases[a] + Q(".00004"), 1, tol))
    if len(L) == 1:
        L = L * 2
    return L


def shapes():
    assert U == outside.UNIT
    # Cover every gap in the specified intervals, including endpoints.
    for l, r in zip([0] + [v for u, v in ranges], [u for u, v in ranges] + [3420000]):
        outside.visit(l, r, outside.S, 2 * U**2, 6 * U**2 // 1000)
    for i, (l, r) in enumerate(ranges):
        pairs = {}
        for a, b in multisets(range(9), 2):
            alo, ahi = outside.S[a]
            blo, bhi = outside.S[b]
            lo = max(0, l - ahi, blo - r)
            hi = min(r - alo, bhi - l)
            if lo <= hi:
                pairs[a, b] = (lo, hi)
        feasible = []
        for rec in multisets(pairs, 15):
            lower = (l - 2 * U) ** 2 + sum(pairs[x][0] ** 2 for x in rec)
            upper = (r - 2 * U) ** 2 + sum(pairs[x][1] ** 2 for x in rec)
            if lower <= 2006 * U**2 // 1000 and upper >= 1994 * U**2 // 1000:
                feasible.append(dict(Counter(rec)))
        assert feasible == [lookup[i]]
        assert sum(lookup[i].values()) == 15 and list(lookup[i].values())[0] == sizes[i]
        a = amplitude[i]
        M0 = a * a
        h = max(abs(Q(l, U) - 2 - a), abs(Q(r, U) - 2 - a)) ** 2
        for (pair, n), (v, w, d) in zip(lookup[i].items(), traits(i)):
            lo, hi = (Q(x, U) for x in pairs[pair])
            h += n * max(abs(lo - v), abs(hi - v)) ** 2
            M0 += n * v * v
            if w:
                u, z = bands[pair[0]]
                t = Q(".0108" if pair[0] == 1 else ".0008")
                assert max(abs(u - 2 - bases[pair[0]]), abs(z - 2 - bases[pair[0]])) == t
                if i != 1:
                    assert t + Q(".00004") + 2 * Q("1.00002") * Q(".00054") <= d
            else:
                assert hi <= d
            if i == 1:
                assert hi <= Q(".491" if pair[0] == 3 else ".216")
        assert abs(M0 - 2) < Q(".000001") and M0 < M**2
        assert h < (Q(".018") if i == 1 else H[i]) ** 2
        print("Type", i, lookup[i], "coordinate brackets", {k: pairs[k] for k in lookup[i]})
    assert Q(ranges[1][1], U) - 2 < Q(".614")
    assert Q(".6110122") + 5 * Q(".4860522") + 10 * Q(".2110522") > Q("5.15")


def geometric_cost():
    D = Q(".000081")
    h = Q(".000015")
    L = Q(".00131")
    c = Q(".000161")
    m = Q("1.414")
    r = Q("1.00002")
    # -D_edge <= .00008 whereas D_edge <= .000081.
    assert Q(".00008") + Q(".00008") + 2 * h * h < c * (1 - D - 2 * h * h)
    assert c + L * L / 4 < Q(".000162")
    assert 2 * c + L * L / 2 < Q(".000323")
    sf = Q(".000323") * (5 * Q(".491") + 9 * Q(".216")) / 2 + g * L * r / m
    eta = Q(".0008") + Q(".00004") + 2 * h * Q(".614") / m + D * Q(".491") + (1 + D) * sf
    assert eta < Q(".00161")
    assert 15 * Q(".00161") ** 2 < Q(".00624") ** 2
    assert Q(".006") + Q(".018") ** 2 + Q(".000001") < 2 * Q(".0032")
    assert 4 * (M * Q(".00624") + Q(".0032")) / Q("5.15") < H[1]
    assert 2 * r * r < M * M
    print("Geometric error estimates passed")


def remainder(i, j):
    return H[i] * H[j] + g * M * (H[i] + H[j]) + g**2 * M**2


def cells(i, j, k):
    return (k, sizes[i] - k, sizes[j] - k, 15 - sizes[i] - sizes[j] + k)


def templates(i, j, k, D):
    # Flip both signs on one coordinate so the first vector has positive sign.
    # Row contains multiplicity and two (anchor, shift, residual) triples.
    yield (1, amplitude[i], 1, 0, amplitude[j], 1, 0)
    for (p, s, e), (q, t, f), n, d in zip(
        *map(list, zip(*product(traits(i), traits(j)))), cells(i, j, k), D
    ):
        if n > d:
            yield n - d, p, s, e, q, t, f
        if d:
            yield d, p, s, e, -q, -t, f


def test(i, j, k, D):
    rows = list(templates(i, j, k, D))
    mu = sum(n * s * q for n, p, s, e, q, t, f in rows) / sum(
        n * s * p for n, p, s, e, q, t, f in rows
    )
    nu = sum(n * t * p for n, p, s, e, q, t, f in rows) / sum(
        n * t * q for n, p, s, e, q, t, f in rows
    )
    radius = remainder(i, j) + Q(".00008")
    radius += abs(mu) * (Q(".000081") + remainder(i, i)) / 2
    radius += abs(nu) * (Q(".000081") + remainder(j, j)) / 2
    radius += sum(n * (abs(q - mu * p) * e + abs(p - nu * q) * f) for n, p, s, e, q, t, f in rows)

    def term(x, y):
        a, b = x[1], x[4]
        c, d = y[1], y[4]
        return abs(a * d + b * c - mu * a * c - nu * b * d)

    radius += Q(".000081") * term(rows[0], rows[0]) / 2
    radius += Q(".000162") * sum(x[0] * y[0] * term(x, y) for x in rows[1:] for y in rows[1:]) / 2
    center = 2 - sum(n * p * q for n, p, s, e, q, t, f in rows)
    return any(lo <= center + radius and hi >= center - radius for lo, hi in bands)


def all_patterns():
    shapes()
    geometric_cost()
    out = []
    total = 0
    for i, j in multisets(range(6), 2):
        for k in range(max(0, sizes[i] + sizes[j] - 15), min(sizes[i], sizes[j]) + 1):
            for D in product(*(range(1 + x) for x in cells(i, j, k))):
                if i == j and D[1] > D[2]:
                    continue
                total += 1
                if test(i, j, k, D):
                    out.append((i, j, k, *D))
    print("Pairs retained", len(out), "of", total)
    return out


if __name__ == "__main__":
    print(Counter(x[:2] for x in all_patterns()))
