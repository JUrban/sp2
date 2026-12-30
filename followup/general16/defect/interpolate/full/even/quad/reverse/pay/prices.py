"""Interval proof for the common contact cost. Requires python-flint. Run without -O."""

from flint import arb, acb, ctx
from fractions import Fraction as Q
import sys


def seeds(y, pi, direct):
    if direct:
        # The real parts of theta_3, theta_4 at height 2y. Here the nome is below 0.68.
        q = (-2 * pi * y).exp()
        assert q < arb(68) / 100
        x = q
        a = q**3
        b = q**2
        even = odd = arb(0)
        for k in range(12):
            odd += x
            x *= a
            a *= b
            even += x
            x *= a
            a *= b
        tail = arb(0, arb(10) ** -98)
        r = (1 + 2 * (even + odd) + tail) ** 4
        c = (1 + 2 * (even - odd) + tail) ** 4
        u = 2 * c - r
        t = (c / (r - c)).sqrt()
        alpha = 2 * t.atan()
        v = 2 * (c * (r - c)).sqrt() / r
    else:
        z = acb(0).modular_theta(acb(arb(1) / 2, y))[2] ** 4
        r = abs(z)
        u = z.real
        v = z.imag / r
        alpha = pi - z.arg()
    d = v + alpha * u / r
    k = 4 * d / (pi * v * v * r**3)
    j = 4096 * k * (1 / (2 * v * v) - v / (6 * d) - arb(1) / 5)
    assert k > 0 and j > 0
    return k, j


def run(n, direct):
    ctx.prec = 200 if direct else 250
    p = arb.pi()
    h = arb(1) / n
    x = arb(8179) / 25000
    s = 8 - 2 * x
    k8 = j8 = k16 = j16 = I = T = arb(0)
    e8 = (-p * 8 * h).exp()
    e16 = e8**2
    for i in range(n // 16, 2 * n + 1):
        y = i * h
        k, j = seeds(y, p, direct)
        if i == n // 16:
            k8 += k * y
            j16 += j * y
        a = (-p * 8 * y).exp()
        if i < 2 * n:
            b = (-p * s * (y + h)).exp()
            j8 += j * h * a * e8
            k16 += k * h * a * a * e16
            I += j * h * b
            T += j * h * b * (y + h)
        if i > n // 16:
            k8 += k * h * a / e8
            j16 += j * h * a * a / e16
    k8 += 7 * (-12 * p).exp() / (6 * p)
    j16 += 20000 * (-24 * p).exp() / (12 * p)
    assert j8 / k8 + arb(24576) / 5 > 5118
    assert j16 / k16 + arb(24576) / 5 < 4931
    si, co = (p * x).sin_cos()
    r = 5760 * I * si / (x * x * (1 - x * x) * (4 - x * x))
    d = 2 * p * T / I + p * co / si - 2 / x + 2 * x / (1 - x * x) + 2 * x / (4 - x * x)
    assert r > arb(10907) / 1000 and 0 < d < arb(6) / 10000
    print(("series" if direct else "theta"), n, "H(8)>5118 H(16)<4931")
    print("scaled ratio >10.907, log slope in (0,0.0006)")


if __name__ == "__main__":
    assert __debug__
    assert 2 * Q(68, 100) ** 625 / (1 - Q(68, 100) ** 51) < Q(1, 10**98)
    assert Q(10907, 1000) * (1 - Q(6, 10000) * Q(8179, 25000)) > Q(109, 10)
    assert Q(109, 10) * (5118 - 4931) / (5118 - Q(24576, 5)) > Q(201, 20)
    if "extended" in sys.argv:
        run(32768, False)
    else:
        run(16384, True)
    print("constants 10.9 10.05 passed")
