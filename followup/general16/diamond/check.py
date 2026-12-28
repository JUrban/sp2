"""Independent test of (2) using integer inequalities and homogenized polynomials."""

from pathlib import Path
from math import factorial
from flint import fmpq as Q, fmpq_poly as Poly
import json

v = json.loads(Path(__file__).with_name("table.json").read_text())
assert len(v) == 1511 and v[0] == v[-1] == 0 and all(type(x) == int and x >= 0 for x in v)
X = Poly([0, 1])


def zonal(n):
    def rise(t, k):
        p = Q(1)
        for j in range(k):
            p *= t + j
        return p

    f = sum(
        (-1) ** i
        * rise(Q(13, 2), n - i)
        * (2 * X) ** (n - 2 * i)
        / (factorial(i) * factorial(n - 2 * i))
        for i in range(n // 2 + 1)
    )
    return f / f(1)


p = 1 + sum(a * zonal(i) / 1000 for i, a in enumerate((0, 0, 18844, 38306, 32065, 152835)))
assert p(1) == Q(4861, 20)
eps = Q(45, 10000)


def count(d):
    t = d - 4 * eps - 2
    if t > 8 * eps**2:
        for i in range(1, 16):
            if (i + 2) * t >= 2:
                return i
        return 15
    a = min(Q(1, 2), 1 / (4 - d))
    var = 2 * a * (1 - 2 * a) + d * a**2
    c = 1 - (1 - 5 * eps**2) / (2 * (1 + eps - var))
    assert 0 <= c < 1
    # Maximize the cubic ratio analytically to avoid the discrete search.
    b = (1 + c) / (1 + 14 * c)
    assert 2 * b >= c and b * b + Q(3, 16) >= 2 * b * c
    U = (X - c) * (X + b) ** 2
    bound = U(1) / (U[0] + U[2] / 14)
    assert bound >= 1
    return int(bound.floor())


def verify(j, m, a, b, cost):
    assert -1 <= a <= b < 1
    H = 1 + X
    f = sum(p[k] * (a + b * X) ** k * H ** (5 - k) for k in range(6))
    assert min((cost * H**5 - m * 100000 * f).coeffs()) >= 0, j


for j in range(len(v)):
    d = 1 + Q(j, 1000)
    hi = 1 - 2 * (d - eps**2) / (3 + 4 * eps)
    if j + 1 == len(v):
        verify(j, 1, -1, hi, 0)
    else:
        lo = 1 - 2 * (d + Q(1, 1000)) / (3 - eps)
        verify(j, count(d), lo, hi, min(v[j], v[j + 1]))
print("PASS", len(v) - 1, "bins and tail via homogeneous coefficients")
