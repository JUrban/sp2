"""Small exact checks for lift.tex. Only polynomial identities and counts."""

from math import comb
from fractions import Fraction as Q
import sympy as sp

t = sp.Symbol("t")


def zonal(d, r2, poly):
    # Recurrence for normalized Gegenbauer polynomials Z_j(t/r2).
    degree = sp.degree(poly, t)
    z = [sp.Integer(1), t / r2]
    for j in range(1, degree):
        z.append(
            sp.expand(((2 * j + d - 2) * (t / r2) * z[j] - j * z[j - 1]) / (j + d - 2))
        )
    rest = sp.expand(poly)
    c = [0] * (degree + 1)
    for j in reversed(range(degree + 1)):
        c[j] = rest.coeff(t, j) / z[j].coeff(t, j)
        rest = sp.expand(rest - c[j] * z[j])
    assert rest == 0 and all(a > 0 for a in c)
    return c


def check():
    R = sp.Rational(3, 172) * (t + 3) * (t + 40) * t * (t * t - 1) * (t * t - 4)
    coeff = zonal(16, 4, R)
    assert coeff[0] == 1
    assert all(R.subs(t, j) == 0 for j in range(-3, 3))
    assert R.subs(t, -4) > 0
    assert R.subs(t, 4) + R.subs(t, -4) == 4320
    print("contact coefficients", coeff)
    P = (t + 4) * (t + 2) ** 2 * t * t * (t - 2)
    c = zonal(8, 4, P)
    assert c[0] == sp.Rational(192, 5) and P.subs(t, 4) == 240 * c[0]
    assert all(P.subs(t, j) <= 0 for j in range(-4, 3))
    assert all(P.subs(t, j) < 0 for j in (-3, -1, 1))
    print("pure coefficients", c)
    for d in (7, 8):
        c = zonal(d, 2, t * (t + 2))
        assert c[0] * 2 * d == 8
    # r dot contact has absolute value 0,1 or 2 for a root r.
    m2 = 4320 * Q(2, 4)
    m4 = 4320 * Q(4, 6)
    assert (m4 - m2) / (2 * (16 - 4)) == 30
    assert Q(30 * 2, 15) == 4
    for n in (8, 16):
        blocks = comb(n, 3) * 2**3 * 2 // 4
        if n == 8:
            assert 2 * n + blocks == 240
        else:
            assert 2 * n + blocks + 2**15 // 16 == 4320
    assert 480 + 240 * 16 == 4320
    assert 32 + 32 + 1 + 1 + 17 <= 120
    assert 72 + 1 + 2 + 16 + 4 + 1 + 17 == 113
    assert 120 + 2 + 4 + 2 == 128
    print("root slice, D and E counts, mark budgets OK")


if __name__ == "__main__":
    check()
