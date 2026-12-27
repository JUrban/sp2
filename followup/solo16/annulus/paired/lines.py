"""Exact comparison on each line. Convexity at fixed slope reduces to line segments."""

from flint import fmpq as Q, fmpq_poly as P, arb as A, ctx
from functools import cache
from itertools import product
from pathlib import Path
from math import comb
import json
import sys

root = Path(__file__).resolve().parent
wide = __name__ == "__main__" and sys.argv[1:] == ["--wide"]
if wide:
    root = root.parent / "wide"
r = json.loads((root / "lines.json").read_text())
N = r["n"]
data = r["rows"]
unit = r["denom"]
assert N == 16 and unit == 10**12 and len(data) == 6 * N + 1 and all(len(v) == 4 for v in data)
old = json.loads((root.parent / "coefficients.json").read_text())
assert old["a_1000"] == 965
W = [Q(i, 10000) for i in old["W_10000"]]
assert min(W) >= 0 and W[0] == 0
lam = 1 + Q(1, 10**13)
assert Q(275001, 1000000) > lam**2 * Q(275, 1000)
assert max(sum(abs(x) * 4**i for i, x in enumerate(r)) for r in data) < 4 * unit
assert 3 * 4 * unit * (lam - 1) < 2
ctx.prec = 120
X = P([0, 1])


def interp(s, u):
    mid = s(Q(1, 2))
    assert 10 <= mid <= 16
    i = min(6 * N - 1, ((mid - 10) * N).floor())
    assert (10 * N + i) <= min(s(0), s(1)) * N <= max(s(0), s(1)) * N <= (10 * N + i + 1)
    f = (s - 10) * N - i
    t = (u / 8) ** 2
    return sum(
        (a + (b - a) * f) * t**j for j, (a, b) in enumerate(zip(data[int(i)], data[int(i) + 1]))
    )


@cache
def high(s, u):
    # Upper bound in units of 10^-12 at lower squared length and upper absolute numerator.
    d = A(s).sqrt()
    val = A(u) / (2 * d) - A(".965")
    if val < 0:
        return A(0)
    z = val.max(0)
    p = A(0)
    for c in W[::-1]:
        p = p * z + c
    return p * A(275001) / 1000000 * unit * 2500000 * (-A("5.44") * d).exp() / (d**7 * d.sqrt())


def bound(f, t, m, l=Q(0), r=Q(1), depth=0):
    global deepest
    deepest = max(depth, deepest)
    assert depth < 19, (f, t, m, l, r)
    G = f(X * (r - l) + l)
    n = G.degree()
    upper = max(sum(G[i] * Q(comb(k, i), comb(n, i)) for i in range(k + 1)) for k in range(n + 1))
    v = A(upper) + 2
    for s, u in t:
        v += high(min(s(l), s(r)), max(abs(u(l)), abs(u(r))))
    if v < m:
        return 1
    z = (l + r) / 2
    return bound(f, t, m, l, z, depth + 1) + bound(f, t, m, z, r, depth + 1)


def verify(a, b, first, mark):
    half = Q(1, 2)
    if a(half) != 8 and not (10 <= a(half) <= 16):
        return 0
    if a(half) == 8:
        assert a == P([8]) and max(b(0), b(1)) <= 2
    else:
        assert min(a(0), a(1)) >= 10 and max(a(0), a(1)) <= 16
    T = {i: a + b * i + 4 * i * i for i in range(-3, 4)}
    high_terms = []
    for j in [-3, -2, -1, 1, 2, 3]:
        if T[j](half) >= 16:
            assert min(T[j](0), T[j](1)) >= 16
            high_terms.append((T[j], b + 8 * j))
        else:
            assert max(T[j](0), T[j](1)) <= 16

    def options(j):
        s = T[j]
        mid = s(half)
        if 16 * mid < first:
            if mid not in (8, 10):
                return []
            assert s.degree() <= 0
            return [0]
        if mid == 8:
            return [0]
        if mid > 16:
            return [-1]
        if (mid / 2).denom() == 1:
            assert s.degree() <= 0
            return [0, 1] if mid < 16 else [-1, 1]
        return [1]

    n = 0
    vals = {}
    for D in product(*(options(j) for j in [-1, 0, 1])):
        if not 1 in D or (D[1] == 0 and 0 in (D[0], D[2])):
            continue
        f = P([0])
        for j in range(-1, 2):
            if D[j + 1] != 1:
                continue
            if j not in vals:
                vals[j] = interp(T[j], b + 8 * j)
            f += vals[j]
        terms = high_terms
        if first > 160:
            # At a limit with s=16 choose the high or low side once.
            terms = [
                (s, u)
                for s, u in high_terms
                if not (s == 16 and any(D[j + 1] == 1 and b + 8 * j == u for j in [-1, 1]))
            ]
        m = mark if a(half) == 8 else 0
        try:
            n += bound(f, terms, m)
        except AssertionError:
            print("failed at", a, b, D, flush=True)
            raise
    return n


def main(first=160, mark=310000000):
    assert 160 <= first <= 192 and N == 16
    global deepest
    deepest = 0
    # Cover all segment interiors, then the end slopes separately.
    for width in [1, 0]:
        tally = 0
        for j in range(8 * N + 1 - width):
            b = (X * width + j) / (2 * N)
            if j + width <= 4 * N:
                tally += verify(P([8]), b, first, mark)
            seen = set()
            for step in (0, -1, 1):
                for i in range(10 * N + min(0, 4 * step * N), 16 * N + max(0, 4 * step * N) + 1):
                    a = Q(i, N) - step * b
                    if a(Q(1, 2)) < 10 or a(Q(1, 2)) > 16:
                        continue
                    key = tuple(a)
                    if key not in seen:
                        tally += verify(a, b, first, mark)
                        seen.add(key)
        print(
            "Width", Q(width, 2 * N), "total", tally, "maximum bisection depth", deepest, flush=True
        )
    print("All contact-line bounds passed")


if __name__ == "__main__":
    main()
