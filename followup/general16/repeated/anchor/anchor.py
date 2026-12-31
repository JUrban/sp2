"""Exact checks for control of real points by a large even subset."""

from fractions import Fraction as Q
from math import comb, floor, isqrt
from itertools import product, combinations

F, gap = Q(78, 5), Q(2, 5)
assert F + gap == 16


def roots():
    # Normalized by making the coordinates of the roots integral.
    vectors = []
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            v = [0] * 8
            v[i], v[j] = a, b
            vectors.append(tuple(v))
    vectors.extend(v for v in product((-1, 1), repeat=8) if sum(v) % 4 == 0)
    assert len(vectors) == 240
    for part, expected in (
        ((2,), 60),
        ((4,), 36),
        ((2, 2), 72),
        ((6,), 30),
        ((4, 2), 90),
        ((2, 2, 2), 180),
    ):
        total = 0
        for v in vectors:
            n, c = sum(part), 1
            for b, x in zip(part, v):
                c *= comb(n, b) * x**b
                n -= b
            total += c
        assert total == 2 ** sum(part) * expected
    print("E8 moments", len(vectors), 60, 36, 30)


def positive(p, a, b, d):
    # Bernstein coefficients on [a,b] after power-basis substitution.
    c = [
        sum(u * comb(j, k) * a ** (j - k) * (b - a) ** k for j, u in enumerate(p) if j >= k)
        for k in range(d + 1)
    ]
    values = [sum(c[k] * Q(comb(i, k), comb(d, k)) for k in range(i + 1)) for i in range(d + 1)]
    assert min(values) > 0
    return min(values)


def runs():
    budget = 1536 * gap / F
    assert 4 * Q(22, 7) ** 2 * (Q(1, 8) ** 2 + Q(1, 16)) < 4
    price = (1 - gap / (F - 24 * gap)) / 2
    assert price == Q(7, 15)
    assert budget < 192 / Q(3)
    assert budget * Q(15, 14) < 45
    assert 3 * (Q(1, 3) - Q(1, 32)) > 2 * gap
    print("run and character bounds", budget, price, budget * Q(15, 14))
    # Bound t(1-t)(4-7t) with t=x^2. The only possible positive part
    # at x>=3/4 is contained in x<4/5.
    coeff = min(positive([price, -4, 11, -7], Q(i, 4), Q(i + 1, 4), 3) for i in range(4))
    assert Q(4, 5) ** 2 > Q(4, 7)
    assert (4 - 7 * Q(3, 4) ** 2) < Q(1, 5)
    assert budget / 2 < 20
    # Moment bound at and above 1/8.
    poly = [-20, 240, -396, 210]
    coeffs = [positive(poly, Q(1, 8), Q(1, 2), 3), positive(poly, Q(1, 2), Q(1), 3)]
    assert 20**2 < 3000 * Q(3, 8) ** 2
    assert 15**2 < 6000 * Q(1, 5) ** 2
    assert 15**2 * 36 < 6000 * 2
    print("polynomial margins", coeff, *coeffs)


def layers():
    g = Q(120, 256) ** 2
    ge = Q(120, 512)
    assert 8 * (ge / 2 - Q(1, 16)) > gap
    assert 8 * (2 * g / 3 - Q(1, 16)) > gap
    assert ge * (2 * Q(3, 4) + 5 * Q(1, 2)) - Q(8, 16) > gap
    value = g * (2 * Q(4, 5) + 5 * Q(1, 2)) - Q(8, 16)
    assert g < ge and value > gap
    for s in range(4, 10):
        assert floor(Q(3 * s, 5)) * 2 >= s
    assert Q(3, 5) - Q(1, 10) >= Q(1, 2)
    print("central layers", value, "above", gap)


def characters():
    d16 = {(a % 4, 4 * a * (16 - a)) for a in range(0, 17, 2)}
    d16.update({(0, 240), (2, 240)})
    e8 = {(0, 0), (0, 128), (2, 112)}
    ans = d16 | {((a + b) % 4, t + u) for a, t in e8 for b, u in e8}
    odd = sorted(t for a, t in ans if a == 2)
    even = sorted(t for a, t in ans if a == 0)
    assert odd[0] > 1536 * gap / F and odd[-1] == 240
    for t in even:
        if t in (0, 256):
            continue
        p = Q(t, 512)
        assert (1 - p) * F + min(0, Q(5, 2) * p - 1) * 2 * gap / p > 8
    for t in odd:
        p = Q(t, 512)
        assert (1 - p) * F + min(0, Q(9, 4) * p - 1) * 8 * gap > 8
    print("characters", even, odd)


def determinants():
    rows = []
    for D in range(1, 1 + floor((256 / F) ** 2)):
        if D % 4 not in (0, 1):
            continue
        k = 1 + isqrt(255 // D)
        if k * k * D * F**2 <= 256**2:
            rows.append(D)
    assert rows == [1, 4, 16, 29, 64, 65, 256, 257, 260, 261, 264, 265, 268, 269]
    assert (32 + 48) ** 2 * 29 < 255 * 32**2 and (32 + 30) ** 2 * 65 < 255 * 32**2
    choices = []
    for D in rows:
        if D <= 256:
            continue
        assert D * F**2 > 192**2
        for i in range(2, 1 + isqrt(D)):
            if D % (i * i) == 0 and (D // (i * i)) % 4 in (0, 1):
                choices.append((D, i, D // (i * i)))
    assert choices == [(260, 2, 65), (261, 3, 29)]
    print("even determinants", rows, "extensions", choices)


if __name__ == "__main__":
    roots()
    runs()
    layers()
    characters()
    determinants()
