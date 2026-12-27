"""Directed endpoint tests by exact polynomial bounds and Arb."""

import sys, json
from pathlib import Path
from functools import lru_cache, cache
from math import isqrt
from flint import fmpq as Q, fmpq_poly as P, arb as A, ctx

home = Path(__file__).resolve().parent
ann = home.parents[1] / "solo16/annulus"
sys.path.insert(0, str(ann / "six"))
from verify import basis, sturm, x

sys.path.insert(0, str(ann / "wide"))
from ends import area

ctx.prec = 128
ends = json.loads((home / "ends.json").read_text())
prices = ends["prices"]
assert all(w > 0 and r >= 0 and all(type(y) is int for y in (k, r, w)) for k, r, w in prices)
q = Q(47, 4)
angular = json.loads((home / "angular.json").read_text())
n = angular["n"]
unit = angular["denom"]
assert unit == 10**17 and n == 16
e = Q(1, 10**13)


def auxiliary():
    # c is the shell majorant. d gives a second polynomial, in u = twice the product.
    ans = {}
    total = A(sum(w for l, r, w in prices)) / 100000
    for s in [4, 6, 8, 10]:
        c, d = ends["aux"][str(s)]
        assert len(c) == len(d) and min(c) >= 0
        assert c[0] == 10000 and all(a or not b for a, b in zip(c, d, strict=True))
        assert all(type(y) is int for y in c + d)
        B = basis(1, len(c) - 1)
        p = sum(a * z for a, z in zip(c, B))
        sturm(-p, -1, 1 - q / (2 * s))
        assert all(p(1 - Q(j, s)) < 0 for j in range(2, 6))
        M = Q(sum(c), 10000)
        if s == 8:
            assert M < 1115000 and M * Q(34, 10**6) < Q(9, 1000) * 4320
        # Square of the rescaling for odd degrees is 16s.
        norm = sum(
            Q(b * b * (16 * s if j % 2 else 1) * 10000, a * unit**2)
            for j, (a, b) in enumerate(zip(c, d))
            if a
        )
        charge = A(M) * (Q(d[0], unit) + A(norm).sqrt()) / (2 * 4320)
        total += charge
        poly = sum(
            b * sum(a * x**i / (16 * s) ** (i // 2) for i, a in enumerate(z)) for b, z in zip(d, B)
        )
        l = Q(isqrt(16 * s * 10**16) + 1, 10**8)
        assert l * l > 16 * s
        sturm(poly, -l, s + 4 - q)
        assert all(poly(s + 4 - j) > 0 for j in [4, 6, 8, 10])
        if s == 4:
            assert poly(8) > 0
        ans[s] = poly
        print("Shell", s, "bound", float(M), "cost", charge.str(6))
    print("Combined cost", total.str(9))
    assert total < Q(162, 1000)
    return ans


@cache
def knot(i, kind):
    # Evaluate E, O, E+O or 2E at a tabulation node as polynomials in the argument.
    p = (x / 8) ** 2
    even = P(angular["rows"][i])(p)
    odd = P(angular["odd"][i])(p) * x / 8
    return (even, odd, even + odd, 2 * even)[kind]


@lru_cache(maxsize=400000)
def span(i, k, l, h):
    return upper(knot(i, k), l, h)


def upper(p, l, h):
    z = p((h + l) / 2 + (h - l) / 2 * x)
    return z[0] + sum(abs(q) for q in z.coeffs()[1:])


def term(s, t, l, h, kind):
    # Allow either omission or activation at the even squares, including 22.
    s = max(s, q)
    if s > t or s > 22:
        return Q(0)
    alt = 0 if t >= 22 or (s / 2).ceil() <= (t / 2).floor() else None
    t = min(t, Q(22))
    i0 = (s - 10) * n
    i1 = (t - 10) * n
    left = int(i0.floor())
    right = int(i1.ceil())

    def evaluate(u):
        j = min(int(u.floor()), 12 * n - 1)
        return (j + 1 - u) * span(j, kind, l, h) + (u - j) * span(j + 1, kind, l, h)

    z = max(evaluate(i0), evaluate(i1))
    for j in range(left + 1, right):
        z = max(z, span(j, kind, l, h))
    return max(0, z) if alt == 0 else z


@lru_cache(maxsize=500000)
def cap(l, h, r):
    if not r:
        return A(max(0, 1 - h / 2)) * 4320 * unit / 100000
    if l <= 0:
        return A(0)
    return area(A(l).union(A(h)), Q(r, 4)) * 4320 * unit / 100000


def reversal(z):
    return z + e * abs(z)


def test(a, b, l, h, m, depth=0):
    global deepest
    deepest = max(depth, deepest)
    if h < a or (m and (l > b + 8 or 2 * b + 8 - l < q)):
        return 0
    if not m and l > b + 4 and (l - b - 4) ** 2 > 16 * b:
        return 0
    # Closest squared distance in [a,b]. Next squared distance in [l,h].
    u, v = a + 4 - h, b + 4 - l
    if not m:
        z = term(a, b, u, v, 2)
        z += reversal(max(term(l, h, 8 - v, 8 - u, 2), term(l, h, 8 - v, 8 - u, 3)))
    else:
        z = reversal(term(a, b, u, v, 0)) + reversal(term(l, h, 8 - v, 8 - u, 0))
        z += term(2 * a + 8 - h, 2 * b + 8 - l, 8 + u, 8 + v, 1)
    if z <= 0:
        return 1
    if not m and a < q:
        assert a == b
        z += upper(-aux[int(a)], u, v)
        if z <= 0:
            return 1
    total = A(0)
    for k, r, w in prices:
        shift = Q(k, 4) - m
        base = 4 * shift * (shift - 1)
        low = min((1 - shift) * a, (1 - shift) * b) + min(shift * l, shift * h) + base
        top = max((1 - shift) * a, (1 - shift) * b) + max(shift * l, shift * h) + base
        total += cap(low, top, r) * w
        if total > z:
            return 1
    assert depth < 42, (m, float(a), float(b), float(l), float(h), float(z), total)
    if b - a > h - l:
        x = (a + b) / 2
        return test(a, x, l, h, m, depth + 1) + test(x, b, l, h, m, depth + 1)
    x = (l + h) / 2
    return test(a, b, l, x, m, depth + 1) + test(a, b, x, h, m, depth + 1)


def run(m):
    global deepest
    deepest = 0
    k = 0
    for a in range(4 + 4 * m, 11, 2):
        for j in range(47, 88):
            k += test(Q(a), Q(a), Q(j, 4), Q(j + 1, 4), m)
    print("Isolated", m, k, deepest, flush=True)
    for i in range(47, 88):
        for j in range(i, 120 if m else 180):
            k += test(Q(i, 4), Q(i + 1, 4), Q(j, 4), Q(j + 1, 4), m)
    print("All", m, k, deepest, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    aux = auxiliary()
    for m in map(int, sys.argv[1:]) if sys.argv[1:] else [0, 1]:
        run(m)
