"""Endpoint checks by cubic ranges, Arb and exact polynomial signs."""

from pathlib import Path
import sys, json
from functools import cache
from flint import fmpq as Q, fmpq_poly as P, arb as A

home = Path(__file__).resolve().parent
sys.path.insert(0, str(home.parent / "wide"))
from ends import area, data, X

sys.path.insert(0, str(home.parent / "six"))
from verify import basis, sturm


def angular():
    t = X
    first = json.loads((home.parent / "segments/caps.json").read_text())[0]
    second = json.loads((home.parent / "paired/count.json").read_text())
    tab = json.loads((home / "caps.json").read_text())
    for a, c, row, top, level in [
        (6, first, tab[0], Q(5, 1000), Q(194, 1000)),
        (8, second, tab[1], Q(29, 100000), Q(127, 1000)),
    ]:
        assert len(row) == len(c) and c[0] == 10000
        assert min(c) >= 0 and all(d or not r for r, d in zip(row, c))
        f = P([0])
        b = Q(0)
        for h, (r, d, z) in enumerate(zip(row, c, basis(1, len(c) - 1))):
            if d:
                f += Q(r, 10**7) * sum(q * t**j / (4 * a) ** (j // 2) for j, q in enumerate(z))
                b += Q(r * r * (4 * a if h % 2 else 1), 10**10 * d)
        assert Q(sum(c), 10000) * A(top) * (A(Q(row[0], 10**7)) + A(b).sqrt()) < 4320 * A(level)
        lo = Q(489898, 100000) if a == 6 else Q(5656855, 1000000)
        assert lo * lo > 4 * a
        sturm(f, -lo, Q(a - 6, 2))
        for t0 in range(a // 2 - 2, a // 2 + 1):
            assert f(t0) > 0
        for i in range(96):
            s = 10 + Q(i, 16)
            u = (8 - 2 * t) ** 2 / 64
            r = f * top * 10**12 - sum(
                (l + 16 * (h - l) * (a + 4 - 2 * t - s)) * u**j
                for j, (l, h) in enumerate(zip(data[i], data[i + 1]))
            )
            lo = (a + 4 - s - Q(1, 16)) / 2
            hi = (a + 4 - s) / 2
            # Bernstein coefficients on the interval in t.
            from math import comb

            p = r(lo + (hi - lo) * X)
            d = p.degree()
            for k in range(d + 1):
                assert sum(p[j] * Q(comb(k, j), comb(d, j)) for j in range(k + 1)) > 0
        print("Angular comparison on every slab from shell", a, "passed")


@cache
def row(s):
    i = min(95, int(((s - 10) * 16).floor()))
    assert 0 <= i <= 95
    q = 16 * (s - 10) - i
    assert 0 <= q <= 1
    return P([a + q * (b - a) for a, b in zip(data[i], data[i + 1])])


def bound(a, b, l, h):
    assert a >= 10 and b <= 16 and 16 * b <= (16 * a).floor() + 1
    p = 0 if l <= 0 <= h else min(l * l, h * h)
    p = Q(p) / 64
    q = max(l * l, h * h) / 64

    def top(f):
        g = f.derivative()
        return max(f(p), f(q), f(p) + g(p) * (q - p) / 3, f(q) - g(q) * (q - p) / 3)

    return max(0, top(row(a)), top(row(b)))


@cache
def near(a, b):
    return 4320 * 116 * 10**9 * area(A(a).union(A(b)), "3.17")


@cache
def far(l, h):
    t = A(l).union(A(h))
    return 4320 * 10**9 * (9 * area(t, "1.35") + 350 * area(t, "2.2") + 26 * area(t, "2.78"))


def box(a, b, l, h, mode, dep=0):
    den = near(a, b)
    if mode == 0:
        q = bound(a, b, l, h)
    else:
        if mode == 1 and h < a:
            return 0
        if mode == 2 and (l > b or (a + 4 - h > 0 and (a + 4 - h) ** 2 > 16 * a)):
            return 0
        q = bound(a, b, a + 4 - h, b + 4 - l)
        if mode == 1:
            q += 2 * bound(l, h, l + 4 - b, h + 4 - a)
        else:
            den += far(l, h)
    if A(q) < den:
        return 1
    assert dep < 40, (a, b, l, h, mode, den, q)
    if dep % 2 == 0:
        m = (a + b) / 2
        return box(a, m, l, h, mode, dep + 1) + box(m, b, l, h, mode, dep + 1)
    m = (l + h) / 2
    return box(a, b, l, m, mode, dep + 1) + box(a, b, m, h, mode, dep + 1)


def verify():
    counts = [0, 0, 0]
    for i in range(160, 256):
        a, b = Q(i, 16), Q(i + 1, 16)
        counts[0] += sum(box(a, b, Q(t, 4), Q(t + 1, 4), 0) for t in range(16))
        counts[1] += sum(box(a, b, Q(j, 16), Q(j + 1, 16), 1) for j in range(i, 256))
        counts[2] += sum(
            box(a, b, max(Q(27, 20), Q(j, 4)), min(b, Q(j + 1, 4)), 2)
            for j in range(5, (i + 4) // 4)
        )
    print("Cubic range comparisons passed", counts)


if __name__ == "__main__":
    angular()
    verify()
