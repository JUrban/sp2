"""Independent check by power expansions and substitutions t=y/(1+y)."""

import sys, time, json
from math import comb, lcm, factorial as fac
from pathlib import Path
from fractions import Fraction
from itertools import combinations_with_replacement
from functools import lru_cache
import numpy as np
from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from partner_cross import Q, P, A, B, C, x, gram, basis, quad, univar, long_value, spherical, box
from even_check import need, positive_ray, polynomials


def integers(a):
    t = a.to_dict()
    d = lcm(*(int(v.denominator) for v in t.values()))
    return d, {k: int(v * d) for k, v in t.items()}


@lru_cache(None)
def map1(d, l, h, q):
    # Substitution of (l+h*y)/(q+q*y) with denominator cleared.
    return fmpz_mat(
        [
            [
                sum(
                    comb(j, k) * l ** (j - k) * h**k * comb(d - j, i - k)
                    for k in range(min(i, j) + 1)
                )
                * q ** (d - j)
                for j in range(d + 1)
            ]
            for i in range(d + 1)
        ]
    )


def image(v, maps):
    for j, M in enumerate(maps):
        if M is None:
            continue
        z = v.swapaxes(0, j)
        f = M * fmpz_mat(z.reshape((len(z), -1)).tolist())
        v = np.asarray(f.entries(), dtype=object).reshape(z.shape).swapaxes(0, j)
    return v


def cube(d, terms, unit):
    v = np.zeros((d + 1,) * 3, dtype=object)
    for (D, p), a in terms:
        need(unit % D == 0)
        t = (unit // D) * a
        for key, z in p.items():
            v[key] += t * z
    return v


@lru_cache(None)
def halves(d):
    # y -> y/(2+y) and y -> 1+2*y on the nonnegative ray.
    return [
        fmpz_mat(
            [
                [comb(d - j, i - j) * 2 ** (d - i) if i >= j else 0 for j in range(d + 1)]
                for i in range(d + 1)
            ]
        ),
        fmpz_mat(
            [[comb(j, i) * 2**i if j >= i else 0 for j in range(d + 1)] for i in range(d + 1)]
        ),
    ]


def children(v, d, k):
    for m in halves(d):
        a = [None] * 3
        a[k] = m
        yield image(v, a)


def visit(v, lo, hi, kind, cut=0, alt=None, depth=0):
    # For long pairs, ignore boxes outside the charge region.
    # For triangles alt is the polynomial with the charge included.
    if kind == "L":
        if (lo[0] + lo[1]) * (1 + lo[2]) >= 1:
            return 1
        checkcorners = (hi[0] + hi[1]) * (1 + hi[2]) <= 1
    else:
        if alt is not None:
            if 2 * (hi[0] + hi[1]) - lo[2] <= cut:
                v = alt
                alt = None
            elif 2 * (lo[0] + lo[1]) - hi[2] >= cut:
                alt = None
        checkcorners = alt is None
    if v.min() >= 0:
        return 1
    d = len(v) - 1
    if checkcorners:
        need(min(v[::d, ::d, ::d].flat) >= 0, "failed corner", lo, hi)
    need(depth < 95, "unresolved", lo, hi)
    k = depth % 3
    a, b = lo.copy(), hi.copy()
    a[k] = b[k] = (lo[k] + hi[k]) / 2
    other = (None, None) if alt is None else children(alt, d, k)
    return sum(
        visit(z, l, h, kind, cut, w, depth + 1)
        for z, w, (l, h) in zip(children(v, d, k), other, [(lo, b), (a, hi)])
    )


def run(doc, n=12):
    start = time.time()
    z, G, b = doc["z"], doc["G"], doc["b"]
    tau = Q(doc["tau"])
    e = doc["taper"]
    t = doc["tail"]
    need(0 < tau < Q(1, 2) and min(b) >= 0 and min(b[:3]) > 0)
    need(all(type(v) == int for v in z + b + [e, t]) and e >= 0 and t > 0)
    k = len(G[0]) - 1
    p = len(G) - 1
    for i, g in enumerate(G):
        need(
            len(g) == k + int(i == 0)
            and all(len(row) == len(g) and all(type(v) == int for v in row) for row in g)
        )
        gram(g)
    f, g = polynomials(z)
    scale = fac(len(z) + 6) // fac(7)
    need(g[0] > 0)
    ratio = Q(256, fac(8)) * (f[0] + scale * (b[0] + Q(G[0][0][0], 131070))) / g[0]
    need(0 < ratio < Q(str(Fraction(doc["claim"]))))
    print("Matrix checks", len(G), "upper ratio", ratio, flush=True)
    print(
        "Rays",
        positive_ray(g),
        positive_ray([-int(v) for v in P(f)(16 * (2 + tau) + x).numer().coeffs()]),
    )
    H = P(f)(16 * x) * Q(131070, scale)
    v = [(2 - x) ** e * r for r in basis(x, k, Q(1))]
    D = (sum(quad(g, v, v) for g in G[1:]) + quad(G[0], [1] + v, [1] + v) - G[0][0][0]) / 2
    E = P([Q(8**i, fac(i)) for i in range(110)])
    err = Q(20**110, fac(110)) / (1 - Q(20, 111))

    def rad(q, l, r):
        s = l + (r - l) * x
        u = q(s)
        return univar(u * E(s) - H(s) - err * sum(abs(a) for a in u.coeffs()))

    def w(s):
        u = (2 - s) / tau
        return sum(
            comb(len(b) - 4, i) * v * u ** (len(b) - 4 - i) * (1 - u) ** i
            for i, v in enumerate(b[3:])
        )

    m_max = max(b[1], max(b[3:])) // b[2] + 1
    total = rad(b[0] - D, 1, 2 - tau) + rad(b[1] * (1 - (x - 2) / tau) ** t, 2, 2 + tau)
    for m in range(1 + m_max):
        h = b[0] + comb(m, 2) * b[2]
        need(h >= m * b[1])
        total += rad(h - D - m * w(x), 2 - tau, 2)
    print("Radial tests", m_max, "cells", total, flush=True)
    K = spherical(G, k, Q(1))
    L = A + B
    raw = -K.compose(1 + A, 1 + B, 2 + L * (1 - C))
    print("All pairs", box(raw), flush=True)
    r = 1 + tau * A
    s = 1 + tau * B
    sub = (
        -K.compose(r, s, 2 + tau * L * (1 - C)) * ((2 - r) * (2 - s)) ** e
        - b[2] * (4 * r * s) ** p * ((1 - L * (1 - C)) * (1 - L * (1 + C))) ** t
    )
    d = max(map(int, sub.degrees()))
    a = integers(sub)
    v = image(cube(d, [(a, 1)], a[0]), [map1(d, 0, 1, 1)] * 3)
    print(
        "Charged pairs",
        visit(v, [Q(0)] * 3, [Q(1)] * 3, "L"),
        round(time.time() - start, 1),
        flush=True,
    )
    angular = -K * C**p * ((2 - A) * (2 - B)) ** e
    den = (4 * A * B * C) ** p
    S = integers(angular + angular.compose(B, C, A) + angular.compose(C, A, B))
    W = integers(den * w(C) * (1 - (2 * A + 2 * B - C - 2) / tau) ** t)

    @lru_cache(None)
    def radial(low, index):
        poly = long_value(H, Q(low, n), Q(low + 5, n))
        y = (n * (2 * (A + B) - C) - low) / 5
        R = integers(-den * sum(a * y**i for i, a in enumerate(poly.coeffs())))
        if index == 2:
            return R
        return R[0], {
            (k if index == 0 else i, k if index == 1 else j, i if index == 0 else j): v
            for (i, j, k), v in R[1].items()
        }

    cnt = 0
    for num, idx in enumerate(combinations_with_replacement(range(n, 2 * n), 3), 1):
        m = [2 * sum(idx) - 3 * i - 1 for i in idx]
        need(min(m[:2]) >= n * (2 + tau))
        data = [S] + [radial(m[i], i) for i in range(3)]
        charge = m[-1] < n * (2 + tau)
        more = data + [W] if charge else data
        unit = lcm(*(D for D, a in more))
        d = max(max(key) for D, a in more for key in a)
        maps = [map1(d, v, v + 1, n) for v in idx]

        def make(items):
            return image(cube(d, [(a, 1) for a in items], unit), maps)

        V = make(data)
        U = None if not charge else V + make([W])
        lo = [Q(i, n) for i in idx]
        hi = [Q(i + 1, n) for i in idx]
        cnt += visit(V, lo, hi, "T", 2 + tau, U)
        if num % 50 == 0:
            print("Progress", num, cnt, round(time.time() - start, 1), flush=True)
    print("Triangles", num, "cells", cnt, "density <", doc["claim"])


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("witness.json")
    run(json.loads(path.read_text()))
