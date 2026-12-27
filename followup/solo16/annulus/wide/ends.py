"""Exact comparison of the cost of broken progressions. Tensor Bernstein and Arb."""

from pathlib import Path
import json
from math import comb
from functools import cache
from flint import fmpq as Q, fmpq_poly as P, arb as A, ctx

X = P([0, 1])
record = json.loads(Path(__file__).with_name("lines.json").read_text())
data = record["rows"]
assert (
    record["denom"] == 10**12
    and record["n"] == 16
    and len(data) == 97
    and all(len(r) == 4 for r in data)
)

ctx.prec = 130


def area(s, r):
    d = A(s).sqrt()
    r = A(r)
    a = (2 - (d - r) ** 2) / (2 * r * d)
    if not a > 0:
        return A(0)
    p = A(13) / 2
    total = A(0)
    c = A(1)
    for i in range(4):
        total += c * a**i / ((p + 1 + i) * (p + 2 + i))
        c *= -(p - i) / (2 * (i + 1))
    value = 2**20 * A(2).sqrt() / (A.pi() * comb(14, 7)) * d * r * a**8 * a.sqrt() * total
    if not (0 < a < 1 and value > 0):
        return A(0)
    return value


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
    for m, price in [(4, 4200), (6, 5000), (8, 290)]:
        n = sum(check(tile(i, m, m), price * 10**6) for i in range(32 if m == 4 else 0, 96))
        print("Previous squared length", m, "below", price, "millionths on", n, "tiles")


def near():
    # Bound Q_a(u) by the larger of the two s endpoints, then loss at s'=a+4-u
    # by its largest Bernstein coefficient for s' in each possible slab.
    def segments(a):
        for p in split(a):
            for q in split(zip(*p)):
                yield q

    def max1(i, l, r):
        z = tile(i, l, r)
        # One split in each variable tightens the enclosure.
        return max(max(map(max, a)) for a in segments(z))

    high = A(0)

    def step(i, l, r, dep):
        nonlocal high
        f = Q(i, 16) + 10
        assert f <= l < r <= f + Q(1, 16)

        def row(s):
            t = (s - f) * 16
            return [(1 - t) * a + t * b for a, b in zip(data[i], data[i + 1])]

        def single(row):
            p = P([row[k // 2] if k % 2 == 0 else 0 for k in range(7)])
            return max(
                max(sum(u[j] * Q(comb(k, j), comb(6, j)) for j in range(k + 1)) for k in range(7))
                for u in (p((X + t) / 16) for t in range(8))
            )

        q0 = max(single(row(l)), single(row(r)), 0)
        q1 = max(0, max(max1(j, l, r) for j in range(i, 96)))
        den = 2160 * area(A(l).union(A(r)), "3.25") * 10**12
        if A(q0 + q1) < den * A(".215") and A(q0 + 2 * q1) < den * A(".50"):
            high = high.max((A(q0 + q1) / den).upper())
            return 1
        assert dep < 7, (i, l, r, q0, q1, den)
        h = (l + r) / 2
        return step(i, l, h, dep + 1) + step(i, h, r, dep + 1)

    count = sum(step(i, 10 + Q(i, 16), 10 + Q(i + 1, 16), 0) for i in range(96))
    print("Inside slope bound on", count, "slabs", high.str(6))


@cache
def off(l, r):
    t = A(l).union(A(r))
    return (
        2160
        * 10**12
        * (A(".011") * area(t, "1.35") + A(".41") * area(t, "2.1") + A(".38") * area(t, "2.35"))
    )


def far():
    # Use t to the absent step, t<=a. Tile parameter i describes the slab of a.
    def box(i, l, r, dep=0):
        b = 10 + Q(i + 1, 16)
        if l > b:
            return 0
        z = tile(i, l, r)
        price = off(l, r) + 2160 * 50 * 10**10 * area(A(b).union(A(b - Q(1, 16))), "3.25")
        if price > max(map(max, z)):
            return 1
        if dep >= 9:
            # At terminal boxes split both axes in the polynomial.
            try:
                return check(z, price)
            except AssertionError:
                print(i, l, r, price, max(map(max, z)))
                raise
        h = (l + r) / 2
        return box(i, l, h, dep + 1) + box(i, h, r, dep + 1)

    cnt = 0
    for i in range(96):
        for j in range(1, 16):
            l = max(Q(j), Q(27, 20))
            r = min(Q(j + 1), 10 + Q(i + 1, 16))
            if l < r:
                cnt += box(i, l, r)
    print("Outside slope check passed on", cnt, "tiles")


if __name__ == "__main__":
    ranges()
    near()
    far()
