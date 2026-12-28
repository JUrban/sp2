"""Independent finite calculations for the ambient lattices and the projected moment proof."""

from fractions import Fraction as Q
from math import comb
from itertools import product, combinations
from operator import xor
from functools import reduce
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")


def add(a, b):
    return tuple(i + j for i, j in zip(a, b, strict=True))


def inner(a, b):
    return sum(i * j for i, j in zip(a, b, strict=True))


def roots(n):
    v = [0] * n
    for i, j in combinations(range(n), 2):
        for v[i], v[j] in product((-2, 2), repeat=2):
            yield tuple(v)
        v[i] = v[j] = 0
    if n == 8:
        for x in product((-1, 1), repeat=8):
            if sum(x) % 4 == 0:
                yield x


def check_roots(n):
    r = set(roots(n))
    assert len(r) == (240 if n == 8 else 480)
    assert all(inner(x, x) == 8 for x in r)
    t = Counter(add(x, y) for x in r for y in r if inner(x, y) == 0)
    print("ambient root pairs, dimension", n, "counts", sorted(Counter(t.values()).items()))
    if n == 8:
        assert len(t) == 2160 and set(t.values()) == {14}
    else:
        assert len(t) == 32 + 16 * comb(16, 4)
        assert all(m == (30 if 4 in map(abs, x) else 6) for x, m in t.items())


def polynomial():
    # Normalized zonal recurrence in the unscaled product t, both radii two.
    p = [[Q(1)] + [Q(0)] * 6, [Q(0), Q(1, 4)] + [Q(0)] * 5]
    for k in range(1, 6):
        p.append(
            [
                ((2 * k + 14) * (p[k][j - 1] if j else Q(0)) / 4 - k * p[k - 1][j]) / (k + 14)
                for j in range(7)
            ]
        )
    v = [Q(4, 3), 16, Q(1020, 11), Q(4000, 11), Q(2720, 3), Q(19584, 11), Q(20672, 11)]
    assert [inner(v, x) for x in zip(*p)] == [0, 12, 4, -15, -5, 3, 1]
    assert sum(v) == 5040
    assert (sum(v) + 720) / v[0] == 4320
    # Half of the contact list at radius two
    m = [Q(2160)]
    for j in range(3):
        m.append(m[-1] * 4 * (2 * j + 1) / (16 + 2 * j))
    assert m == [2160, 540, 360, 360]
    nj = [2 * m[k] * 2 / ((1, 1, 3, 15)[k]) for k in [1, 2, 3]]
    counts = [nj[0] / 2 - 30 * 4, nj[1] / 2 - 4 * 4, nj[2] / 2]
    assert counts == [960, 224, 48]
    print(
        "integral contact polynomial, moments, one positive support direction",
        list(map(int, counts)),
    )


def wall():
    I = range(16)
    words = [u for n in range(0, 17, 2) for u in combinations(I, n) if reduce(xor, u, 0) == 0]
    assert (
        len(words) == 2048
        and sum(len(u) == 4 for u in words) == 140
        and min(map(len, words[1:])) == 4
    )
    # The vacancy e0+e1, in coordinates multiplied by two. Signs on root pairs are free.
    ph = []
    for b in combinations(I, 4):
        if reduce(xor, b, 0) != 1:
            continue
        for sign in product([-2, 2], repeat=4):
            w = [0] * 16
            for i, s in zip(b, sign):
                w[i] = s
            ph.append(tuple(w))
    ph.extend(tuple(-1 if i in u else 1 for i in I) for u in (set(w) ^ {0, 1} for w in words))
    assert len(set(ph)) == 3840 and set(ph) == {tuple(-a for a in w) for w in ph}
    # Coordinates in the normalized vacancy frame in units 1/sqrt(2).
    lines = [
        tuple((v[j] + s * v[j + 1]) // 2 for j in range(0, 16, 2) for s in [1, -1]) for v in ph
    ]
    assert all(sum(a * a for a in row) == 8 and max(map(abs, row)) == 1 for row in lines)
    sign = Counter(tuple(i for i in I if row[i]) for row in lines)
    assert len(sign) == 30 and set(sign.values()) == {128}
    for size, num in enumerate([3840, 1920, 896, 384]):
        assert all(
            sum(m for support, m in sign.items() if set(k) <= set(support)) == num
            for k in combinations(I, size)
        )
    assert {sum(a < 0 for a in w) % 2 for w in lines} == {1}
    for v in [tuple(1 + ((2 * i + 1) * j + i**3) % 13 for i in I) for j in I]:
        x = sum(a * a for a in v)
        y = sum(a**4 for a in v)
        assert [
            sum(inner(w, v) ** (2 * d) for w in lines) * Q(1, 2 ** (d + 1)) for d in range(4)
        ] == [1920, 480 * x, 336 * x**2 - 96 * y, 360 * x**3 - 240 * x * y]
    print("vacancy in Barnes-Wall, 3840 vectors and support and moment checks")


if __name__ == "__main__":
    check_roots(8)
    check_roots(16)
    polynomial()
    wall()
