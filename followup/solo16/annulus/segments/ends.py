"""Exact comparison of the cost of broken progressions. Tensor Bernstein and Arb."""

from pathlib import Path
import sys
from math import comb
from flint import fmpq as Q, fmpq_poly as P, arb as A, ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "paired"))
from lines import X, data, lam

ctx.prec = 130


def area(s, r):
    d = A(s).sqrt()
    r = A(r)
    a = (2 - (d - r) ** 2) / (2 * r * d)
    p = A(13) / 2
    total = A(0)
    c = A(1)
    for i in range(4):
        total += c * a**i / ((p + 1 + i) * (p + 2 + i))
        c *= -(p - i) / (2 * (i + 1))
    value = 2**20 * A(2).sqrt() / (A.pi() * comb(14, 7)) * d * r * a**8 * a.sqrt() * total
    assert 0 < a < 1 and value > 0
    return value


def areas():
    for lo, hi, r, c in [(10, 12, "3.2", 18), (12, 16, "3.7", 2)]:
        for i in range(lo * 128, hi * 128):
            s = A(i).union(A(i + 1)) / 128
            assert area(s, r) > Q(c, 10**9)
        print("Cap mean on", lo, hi, ">", c, "billionths")


def tile(i, l, r):
    # Interpolate the columns in s=10+(i+X)/16. Expand in powers of Y=(m-l)/(r-l).
    a = 10 + (i + X) / 16 + 4 - l
    p = [P([0]) for _ in range(7)]
    for h, (v, w) in enumerate(zip(data[i], data[i + 1])):
        for j in range(2 * h + 1):
            p[j] += (
                (v + (w - v) * X) * a ** (2 * h - j) * comb(2 * h, j) * (l - r) ** j / 8 ** (2 * h)
            )
    q = [sum(p[j] * Q(comb(k, j), comb(6, j)) for j in range(k + 1)) for k in range(7)]
    return [
        [sum(f[j] * Q(comb(k, j), comb(7, j)) for j in range(k + 1)) for k in range(8)] for f in q
    ]


def split(a):
    l = []
    r = []
    for row in a:
        x = []
        y = []
        while row:
            x.append(row[0])
            y.append(row[-1])
            row = [(i + j) / 2 for i, j in zip(row, row[1:])]
        l.append(x)
        r.append(y[::-1])
    return l, r


def check(a, price, depth=0):
    if max(map(max, a)) < price:
        return 1
    assert depth < 40 and max(a[0][0], a[0][-1], a[-1][0], a[-1][-1]) < price
    if depth < 2 or depth % 2 == 0:
        l, r = split(zip(*a))
        return sum(check(list(zip(*w)), price, depth + 1) for w in [l, r])
    return sum(check(w, price, depth + 1) for w in split(a))


def ranges():
    for x, y, l, r, price in [
        (10, 16, 6, 6, 13000),
        (10, 16, 8, 8, 420),
        (10, 16, 10, 16, 20),
        (12, 16, 12, 16, 3),
    ]:
        n = sum(check(tile(i, l, r), price * 10**6) for i in range((x - 10) * 16, (y - 10) * 16))
        print("s on", x, y, "m on", l, r, "below", price, "millionths on", n, "tiles")


def totals():
    low = Q(13000 * 132000 + 2 * 420 * 1210000, 10**6) + Q(3 * 20 * 1000, 18) + Q(3 * 1000, 2)
    high = 8 * Q(55, 100) * Q(66, 10) * 41
    assert lam * (2 * low + high) < 4 * 4320
    print("Endpoint rate, millionths rounded up", (lam * (2 * low + high) * 10**6 / 4320).ceil())
    ell = Q(27, 100000)
    k = (480 * ell - 1) / 72
    single = (2048 - 2300) * k + 30 * (1 + 64 * k + 406 * ell)
    assert 0 < single < Q(132, 10)
    assert (lam - 1) * 4320 * (4320 * abs(k) + 132000 * ell) < Q(1, 100)
    vals = []
    for d in range(1, 4321):
        u = min(d, 4320 - d)
        L = (
            Q(132, 10)
            if d == 1
            else -Q(9, 10) * d + Q(3365, 100) + Q(6, 1000) * d * d + Q(265, 100) * u
        )
        charge = Q(31, 100000) * (20000 if d <= 30 else 1210000)
        cost = L + 4 * u + Q(783, 100) * (d + u) + charge + Q(1, 100) * d
        vals.append(Q(368, 9) + Q(71, 100) - cost / d)
    assert min(vals) > Q(2, 10)
    print("Minimum surplus per unit deficit", min(vals), "at", vals.index(min(vals)) + 1)


if __name__ == "__main__":
    areas()
    ranges()
    totals()
