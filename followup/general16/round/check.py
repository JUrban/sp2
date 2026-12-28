#!/usr/bin/env python3
"""Rational comparisons for Rounding a contact star in dimension sixteen."""

from fractions import Fraction as Q
from math import comb

assert __debug__
eps = Q(1, 100000)


def val(poly, t):
    return sum(v * t**i for i, v in enumerate(poly))


def mul(x, y):
    p = [Q(0)] * (len(x) + len(y) - 1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            p[i + j] += a * b
    return p


def zonal(poly):
    # Express poly(t) in the basis Z_j(t) on the unit sphere.
    zs = [[Q(1)], [0, Q(1)]]
    for j in range(1, len(poly) - 1):
        a = [0] + zs[-1]
        b = zs[-2] + [0, 0]
        zs.append([Q((2 * j + 14) * x - j * y, j + 14) for x, y in zip(a, b)])
    p = list(poly)
    out = [0] * len(p)
    for i in reversed(range(len(p))):
        out[i] = p[i] / zs[i][-1]
        for j, v in enumerate(zs[i]):
            p[j] -= out[i] * v
    assert not any(p)
    assert all(val(z, 1) == 1 for z in zs)
    return out


def slope(poly, t, radius, sign=0):
    # Taylor coefficients about t. Specify sign to prove monotonicity too.
    ds = [i * v for i, v in enumerate(poly) if i]
    rest = sum(
        abs(sum(ds[i] * comb(i, j) * t ** (i - j) for i in range(j, len(ds)))) * radius**j
        for j in range(1, len(ds))
    )
    if sign:
        assert sign * val(ds, t) > rest
    return abs(val(ds, t)) + rest


R = mul([Q(9, 4), Q(3, 4)], [0, 4, 0, -5, 0, 1])
P = [0 if i % 2 else x for i, x in enumerate(R)]
a = zonal([x * 4**i for i, x in enumerate(R)])
assert a == [1, 12, Q(765, 11), Q(3000, 11), 680, Q(14688, 11), Q(15504, 11)]
assert val(R, 4) == 3780 and val(R, -4) == 540
assert val(P, 4) == 2160 and val(P, 3) == 270
assert 4 * eps * (4 + eps) < (1 - 2 * eps) ** 2  # pair gives opposite rows
slope(R, -4, 2 * eps, -1)
for h, m in zip(range(-3, 3), (91, 19, 10, 10, 19, 91)):
    assert val(R, h) == 0
    sig = {-3: -1, 2: 1}.get(h, 0)
    assert slope(R, h, 2 * eps, sig) < m
    err = 1 if sig else 1 + Q(abs(h), 4)
    assert err * m <= 10 + 21 * max(0, abs(h) - 2 * eps) ** 2
assert slope(P, 3, 2 * eps, 1) < 710
assert slope(P, 2, 2 * eps, 1) < 37
assert slope(P, 1, 2 * eps) < Q("4.6")
assert 37 < Q("9.5") * (2 - 2 * eps) ** 2
assert Q("4.6") * Q(5, 4) < Q("9.5") * (1 - 2 * eps) ** 2
assert P[2] + abs(P[4]) * eps**2 + abs(P[6]) * eps**4 < 4
print("Zonal coefficients, opposite rows and bounds on the polynomials pass.")

for n in range(4319, 4322):
    e = eps / 2 if n == 4319 else eps
    D = (Q(4320, n) - 1 + 31 * e) / (1 - 21 * e * 15 / a[2])
    tm = Q("1.0002")
    assert D < Q("0.0006") and 1 + 15 * D / a[2] < tm
    lim = 13 if n == 4319 else 10
    assert n * (4320 - n) + n**2 * e * (10 + 21 * tm) < 540 * (lim + 1)
    for k in range(lim + 1):
        for edges in range(k * k // 4 + 1):
            loss = 2160 * k - 540 * edges
            err = n**2 * (Q("9.5") * e * tm + 4 * e * e) + 1420 * edges * e
            assert err < (5210 - 4319 if n == 4319 else 1780)
            if k > 0:
                assert loss >= (5265 if k >= 3 and n == 4319 else 2025)
            if k % 2 == n % 2 and loss <= n * (4320 - n) + err:
                assert n + k == 4320

n = 4320
z = Q("0.0098")
assert Q("9.5") * tm + 4 * eps < Q("9.51")
assert Q("9.51") * eps < z**2
print("At 4319 exactly one column is unpaired. At 4320 none. 4321 excluded.")


def factor2(b):
    return sum(b[j] ** 2 / a[j] for j in range(1, len(b)))


b = zonal(mul([-Q("0.81"), 0, 4], mul([-Q("0.1"), 0, 4], [-Q("0.1"), 0, 4])))
assert b[0] == Q(997, 30000) and factor2(b) < Q("1.06") ** 2 and b[0] > Q("1.06") * z
b = zonal([0, 0, 4])
assert b == [Q(1, 4), 0, Q(15, 4)]
assert factor2(b) < Q("0.46") ** 2 and b[0] - Q("0.46") * z > Q("0.24")

L = 24
assert 50**2 * eps < Q("0.16") ** 2
assert Q("0.16") ** 2 * (4 + eps) < (1 - 50 * eps) ** 2
assert Q("0.81") * (6 - L**2 * eps) > (2 + L * eps) ** 2

# Cross terms for insertion at squared length four
cross = Q("0.0018")
delta = Q("0.00073")  # bound on |4/(|w||v_i|) - 1|
assert 16 < (1 + delta) ** 2 * 4 * (4 - L**2 * eps)
assert 16 > (1 - delta) ** 2 * (4 + eps) * (4 + L**2 * eps)
assert L * eps + (2 + L * eps) * delta < cross
assert max(slope(P, i, cross) for i in range(3)) < 37
assert Q("9.51") * eps * n + 4 * 37 * cross < 1
print("Directional coverage, second moments, zero words and insertion pass.")

# Projection along a formal word of squared length two
lo, hi = Q("1.9942"), Q("2.0058")
assert L**2 * eps < hi - 2
assert hi * (4 + eps) < (3 - L * eps) ** 2
assert 26 * eps < Q("0.001")
F = [0, 0, Q(-1, 24), 0, Q(1, 24)]
assert [val(F, t) for t in range(3)] == [0, 0, Q(1, 2)]
assert slope(F, 0, 1) < Q("1.18")
# On [1, 2.001], F' = (2s^3-s)/12 is positive and increasing.
assert slope(F, Q("2.001"), 0) < Q("1.18")
for u in [Q(0), Q(1), Q(2), lo, hi]:
    # Identity in u of degree two, checked at three points and the endpoints.
    b = zonal([F[i] * (4 * u) ** (i // 2) for i in range(5)])
    assert b == [u * (2 * u - 3) / 288, 0, u * (6 * u - 5) / 32, 0, 17 * u * u / 36]
# b2 and b4 are positive and increasing here
assert (4 * hi - 3) / 288 < Q("0.018") and factor2(b) < Q("0.092") ** 2
count = n * (Q(1, 144) - Q("0.018") * (hi - 2) - Q("0.092") * z - Q("1.18") * 26 * eps)
assert count > 24
d = Q("0.007")
assert (2 + L * eps) ** 2 / lo - 2 + eps < d
assert 2 - (2 - L * eps) ** 2 / hi + eps < d
assert 24**2 * (2 - d) ** 2 / 15 > 152
assert 24 * ((2 + d) ** 2 + 2 + d + 23 * d * (1 + d)) < 149
print(
    "Root count >",
    count.numerator * 1000 // count.denominator,
    "/ 1000. Projection rank gap passes.",
)

# Operator, total length and displacements
mu = Q("0.24") - eps
assert 9 * mu > 1
assert 121 * (9 * eps**2 + eps) + Q(5 * 17, 4) < 22
assert all(2 * t - Q((t - 11) ** 2, 2) <= 24 for t in range(29))
assert eps / mu < 1 - Q("0.99997") ** 2
assert Q("2.09") * mu * (1 + Q("0.99997")) > 1
assert Q("2.05") ** 2 * mu > 1
assert (7 - Q("2.05")) ** 2 > Q("2.09") ** 2 * (4 + eps)
print("Balance, expected value, length and polar estimates pass.")


def angular_sum(l, b):
    # Sum of (t^2-l)(t^2-b)^2 over the full design, t = e dot y.
    return n * (Q(1, 6) - (l + 2 * b) / 6 + (b**2 + 2 * b * l) / 4 - l * b**2)


assert Q("2.07") / 2 + 8 * eps < Q("1.037")
assert angular_sum(Q("1.037") ** 2, Q(1, 8)) > 0
assert (Q("2.04") / 2 + 8 * eps) ** 2 < Q("1.041")
assert angular_sum(Q("1.041"), Q("0.12")) > 18
assert 2 * (Q("2.5") - Q("1.041")) * (Q("2.5") - Q("0.12")) ** 2 < 17
assert 4 * Q("0.79") ** 2 < Q("2.5")
assert n * (Q(8, 3) - 1) / 24 - (val(F, 4) + val(F, -4)) == 280

delta = Q("0.02008")
g = Q("0.44721")
assert g * g < Q(1, 5)
for c, h, next_c in [(Q(".79"), Q(".194"), Q(".98")), (Q(".98"), Q(".058"), Q(".998"))]:
    assert g > delta / h and (g - delta / h) ** 2 > (1 - c) / (1 + c)
    assert h * h + next_c * next_c < 1
assert (g - Q(".058") / Q("1.998")) * Q("2.4") > 1
assert Q("2.4") ** 2 * 2 < Q("2.41") ** 2 * Q("1.998")
assert 1 + Q("2.41") < 4 and 16 * Q("2.41") < 40
assert 4 * Q("0.04") + 40 * eps < 1
print("Link count, direction tests and vacancy displacement estimates pass.")
