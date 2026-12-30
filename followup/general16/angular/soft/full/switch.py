"""Explicit budget on chords from 6 to 8. Uses the modular inputs in shared.pdf."""

from fractions import Fraction as Q
from pathlib import Path
import runpy
import sys
from flint import ctx, arb


def run(n, di):
    ref = (
        Path(__file__).resolve().parents[3]
        / "defect/interpolate/full/even/quad/reverse/pay/prices.py"
    )
    seeds = runpy.run_path(str(ref))["seeds"]
    ctx.prec = 250 if di else 310
    p = arb.pi()
    h = arb(1) / n
    z = arb(5) / 8
    s = 8 - 2 * z
    start = n // 16
    a = h * start
    k, j = seeds(a, p, di)

    def mass(s):
        return (-(-p * s * h).expm1()) / (p * s)

    w0, w1 = mass(8), mass(s)
    near = arb(0).union(a)
    k8, j8 = k * near, j * near
    kt, jt = k8, j8
    km, jm = kt * a, jt * a
    for i in range(start, 2 * n):
        b = a + h
        k1, j1 = seeds(b, p, di)
        K, J = k.union(k1), j.union(j1)
        w = w0 * (-p * 8 * a).exp()
        k8 += K * w
        j8 += J * w
        w = w1 * (-p * s * a).exp()
        kt += K * w
        jt += J * w
        w *= a.union(b)
        km += K * w
        jm += J * w
        a, k, j = b, k1, j1

    def tail(s, l, m, power=0):
        lam = p * (s - l)
        return arb(0).union(m * (-2 * lam).exp() / lam * (2 + 1 / lam) ** power)

    c = (j8 + tail(8, 4, 3)) / (k8 + tail(8, 2, 7))
    W = jt + tail(s, 4, 3) - c * (kt + tail(s, 2, 7))
    T = 2 * p * (jm + tail(s, 4, 3, 1) - c * (km + tail(s, 2, 7, 1)))
    r = arb(33) / 10
    f = 11520 * p * (-r * z).exp() * W / z
    slope = f * (T / W - 1 / z - r)
    print("series" if di else "theta", n)
    print("Gap and slope checks for the tangent")
    assert 204 < c < 205
    assert f + slope * (arb(0).union(1) - z) > arb(75) / 10
    print("Both endpoint bounds above 7.5")
    for x, m in [(55, 1), (75, 2), (100, 5)]:
        x = arb(x) / 100
        assert arb(75) / 10 * x * (r * x - 5 * x * x / 12).exp() / (4 + x) ** 2 > m
    print("Allowances 1, 2, 5 passed")


if __name__ == "__main__":
    assert __debug__ and 2 * Q(68, 100) ** 625 / (1 - Q(68, 100) ** 51) < Q(1, 10**98)
    use_series = "theta" not in sys.argv
    run(32768 if use_series else 40960, use_series)
