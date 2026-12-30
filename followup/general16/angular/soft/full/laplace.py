"""Dominate the modular contact cost by a simple rational function."""

from fractions import Fraction as Q
from pathlib import Path
import runpy
import sys
from flint import ctx, arb


def cdf(y):
    def lower_gamma(t):
        v = w = arb(1)
        for i in range(1, 6):
            w *= t / i
            v += w
        return 1 - (-t).exp() * v

    return lower_gamma(2 * y) - 64 * (-y).exp() * lower_gamma(y)


def run(n, di):
    ref = (
        Path(__file__).resolve().parents[3]
        / "defect/interpolate/full/even/quad/reverse/pay/prices.py"
    )
    seeds = runpy.run_path(str(ref))["seeds"]
    ctx.prec = 250 if di else 310
    p = arb.pi()
    h = 2 * p / n
    a = p / 2
    b = 4 * p
    start = p / 8
    first = -start * seeds(arb(1) / 16, p, di)[1] / 2
    low = arb(0)
    for i in range(n // 16, 2 * n):
        y = i * h
        value = seeds(arb(i + 1) / n, p, di)[1]
        U = value * (-2 * y).exp() / 2
        L = cdf(y)
        if i < n // 4:
            first += h * ((-a).exp() * L - U)
        else:
            low += h * (L - U)
            assert low > 0
    print("series" if di else "theta", n, "first interval above 1/800")
    assert first > arb(1) / 800
    assert low - 114 * (-b).exp() > arb(1) / 20
    print("All prefixes positive, final margin > 1/20")


if __name__ == "__main__":
    assert __debug__ and 2 * Q(68, 100) ** 625 / (1 - Q(68, 100) ** 51) < Q(1, 10**98)
    assert (1 + 2 * Q(1, 1000) / (1 - Q(1, 1000) ** 3)) ** 4 < Q(101, 100)
    di = "theta" not in sys.argv
    run(8192 if di else 10240, di)
