"""Verify the contact comparison on the continuum, using exact rational arithmetic."""

from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, lcm
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Enable assertions")

ROOT = Path(__file__).resolve().parent
ZERO = (0, 0, 0)


def clean(p):
    return {i: x for i, x in p.items() if x}


def add(*polys):
    t = {}
    for p in polys:
        for i, v in p.items():
            t[i] = t.get(i, 0) + v
    return clean(t)


def scale(p, a):
    return {i: a * v for i, v in p.items() if a * v}


def mul(p, q):
    t = {}
    for (a, b, c), u in p.items():
        for (i, j, k), v in q.items():
            ind = (a + i, b + j, c + k)
            t[ind] = t.get(ind, 0) + u * v
    return clean(t)


ONE = {ZERO: Q(1)}
M = {(1, 0, 0): Q(1)}
T = {(0, 1, 0): Q(1)}
A = {(0, 0, 1): Q(1)}


@lru_cache(None)
def power(a, b, n):
    """Polynomial (a+b*m)^n."""
    return {(i, 0, 0): comb(n, i) * a ** (n - i) * b**i for i in range(n + 1) if a or i == n}


def cheb(z, n):
    t = [ONE, z]
    for _ in range(2, n):
        t.append(add(scale(mul(z, t[-1]), 2), scale(t[-2], -1)))
    return t[:n]


def positive(a):
    assert all(len(r) == len(a) for r in a)
    assert a == list(map(list, zip(*a)))
    assert all(type(u) is int for row in a for u in row)
    # Fraction-free Schur complements, Sylvester's criterion.
    prev = 1
    while a:
        d = a[0][0]
        assert d > 0
        nxt = []
        for row in a[1:]:
            b = []
            for j in range(1, len(a)):
                v = d * row[j] - row[0] * a[0][j]
                assert v % prev == 0
                b.append(v // prev)
            nxt.append(b)
        prev = d
        a = nxt


def build(blocks, R):
    """Return the kernel in m=(s+t)/2, z=(s-t)^2/4, a=d/4, and its one-site weight in m."""
    for b in blocks:
        positive(b)
    # Chebyshev polynomials are initially in m and the unsquared difference (s-t)/2.
    size = max(map(len, blocks))
    ps = cheb(add(scale(add(M, T), Q(2, R)), scale(ONE, -1)), size)
    pt = [{(i, j, k): v * (-1) ** j for (i, j, k), v in p.items()} for p in ps]
    # The normalized zonal factor in m,z,a.
    x = scale(add(M, scale(A, -2)), Q(1, R))
    y = scale(add(mul(M, M), scale(T, -1)), Q(1, R**2))
    zones = [ONE, x]
    for j in range(1, len(blocks) - 1):
        nextz = add(scale(mul(x, zones[-1]), 2 * j + 14), scale(mul(y, zones[-2]), -j))
        zones.append(scale(nextz, Q(1, j + 14)))
    out = {}
    for k, b in enumerate(blocks):
        v = {}
        start = int(k == 0)
        for i in range(start, len(b)):
            for j in range(start, len(b)):
                v = add(v, scale(mul(ps[i - start], pt[j - start]), b[i][j]))
        assert all(j % 2 == 0 for (i, j, l) in v)
        v = {(i, j // 2, l): w for (i, j, l), w in v.items()}
        out = add(out, mul(zones[k], v))
    # Two times the mark row, less the self term.
    h = scale({(i, 0, 0): u for (i, j, k), u in out.items() if j == k == 0}, -1)
    for i, w in enumerate(blocks[0][0][1:]):
        h = add(h, scale({(a, 0, 0): v for (a, j, k), v in ps[i].items() if j == 0}, 2 * w))
    return out, h


def at_q(p, q):
    t = {}
    for (i, j, k), v in p.items():
        key = (i, j, 0)
        t[key] = t.get(key, 0) + v * q**k
    return clean(t)


def mapped(p, higher, left, R):
    # z=R(m)^2*y, where R(m)=min(m,R-m). For the second ball use a=1+(m-1)*v.
    t = {}
    for (i, j, k), u in p.items():
        assert higher or k == 0
        z = power(0, 1, 2 * j) if left else power(R, -1, 2 * j)
        for h in range(k + 1):
            c = mul(z, power(-1, 1, h))
            for (r, _, _), v in c.items():
                key = (i + r, j, h)
                t[key] = t.get(key, 0) + v * comb(k, h) * u
    return clean(t)


@lru_cache(None)
def to_bern(n, lo, hi):
    """Integer matrix from powers to Bernstein coefficients, with common positive multiplier."""
    assert lo <= hi
    den = lcm(lo.denominator, hi.denominator)
    u, v = int(den * lo), int(den * hi)

    # For x^j, compute [y^i] (u+v*y)^j (1+y)^(n-j), then divide by binomial(n,i).
    def entry(i, j):
        a = sum(comb(j, k) * comb(n - j, i - k) * u ** (j - k) * v**k for k in range(min(i, j) + 1))
        return den ** (n - j) * factorial(i) * factorial(n - i) * a

    return [[entry(i, j) for j in range(n + 1)] for i in range(n + 1)]


def test(p, degs, limits, label):
    den = lcm(*(x.denominator for x in p.values()))
    v = {k: int(a * den) for k, a in p.items()}
    for n, (l, r) in zip(degs, limits, strict=True):
        assert all(0 <= idx[0] <= n for idx in v)
        mat = to_bern(n, l, r)
        t = {}
        for (i, j, k), a in v.items():
            for e in range(n + 1):
                key = (j, k, e)
                t[key] = t.get(key, 0) + mat[e][i] * a
        v = t
    assert min(v.values()) >= 0, ("bound failed", label, limits, min(v, key=v.get))
    return (degs[0] + 1) * (degs[1] + 1) * (degs[2] + 1)


def cuts(lo, hi, n):
    assert type(n) is int and n > 0
    return [(lo + (hi - lo) * Q(i, n), lo + (hi - lo) * Q(i + 1, n)) for i in range(n)]


def split(lo, R, n):
    mid = Q(R, 2)
    if lo < mid:
        yield True, cuts(lo, mid, n)
    yield False, cuts(max(mid, lo), R, n)


def main():
    data = json.loads((ROOT / "factors.json").read_text())
    n, z, den = data["n"], data["q"], data["den"]
    assert type(den) is int and den > 0 and den % 10**9 == 0
    f, h = build(data["f"], 4)
    g, w = build(data["g"], 3)
    print("matrix sizes", *[list(map(len, data[k])) for k in ["f", "g"]])
    assert data["g"][0][0][0] <= den
    assert (10 * data["lower"] - 2007) * den > 10 * data["f"][0][0][0]
    print("insertion cost exceeds 200.7")
    degF, degG = max(i + 2 * j + k for i, j, k in f), max(i + 2 * j + k for i, j, k in g)
    assert max(i for i, j, k in h) <= degF and max(i for i, j, k in w) <= degG
    deg = max(degF, degG)
    assert degF >= 7
    unit = (0, 1)
    nf = 0
    for i, c in enumerate(data["p"]):
        h = add(h, scale(power(4, -1, i), -c * (den // 10**9)))
    for l, r in cuts(0, 4, 2 * n):
        nf += test(h, (degF, 0, 0), [(l, r), unit, unit], "site")
    print("one-site coefficients", nf)
    shift = add(*(scale(power(-1, 1, i), v) for (i, j, k), v in w.items()))
    nd = 0
    for d in range(4, 17, 2):
        a = Q(d, 4)
        rhs = shift if d == 4 else {}
        row = add(rhs, scale(at_q(f, a), -1))
        for left, parts in split(a, 4, n):
            v = mapped(row, False, left, 4)
            for pair in parts:
                nd += test(v, (deg, degF // 2, 0), [pair, unit, unit], d)
    print("at insertions, coefficients for distinct conflicts", nd)
    ne = 0
    for left, parts in split(1, 3, n):
        v = mapped(scale(g, -1), True, left, 3)
        for pair in parts:
            for dist in cuts(0, 1, z):
                ne += test(v, (degG, degG // 2, len(data["g"]) - 1), [pair, unit, dist], "edge")
    print("at deleted contact midpoints", ne)
    print("verified")


if __name__ == "__main__":
    main()
