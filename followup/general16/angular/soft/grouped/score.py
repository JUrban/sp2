"""Step majorant for the contact score. Requires python-flint."""

from fractions import Fraction as R
from pathlib import Path
import runpy
from flint import ctx, arb
import sys


def need(f):
    if not f:
        raise ArithmeticError("failed comparison")


def compare(direct):
    ref = (
        Path(__file__).resolve().parents[3]
        / "defect/interpolate/full/even/quad/reverse/pay/prices.py"
    )
    seeds = runpy.run_path(str(ref))["seeds"]
    ctx.prec = 270
    if direct:
        need(2 * R(68, 100) ** 625 / (1 - R(68, 100) ** 51) < R(1, 10**98))
    # K(4.025) is bounded below using monotonicity on [1/16,2].
    n = 4096 if direct else 6656
    p = arb.pi()
    h = arb(1) / n
    s = arb(4025) / 1000
    total = arb(0)
    for i in range(n // 16, 2 * n):
        k = seeds(i * h, p, direct)[0]
        if direct:
            total += k * h * (-p * s * (i + 1) * h).exp()
        else:
            total += k * (-p * s * i * h).exp() * (-(-p * s * h).expm1()) / (p * s)
    K = R(373, 10**6)
    need(total > K.numerator / arb(K.denominator))
    print("series" if direct else "theta", "resolution", n, "K(4.025) >", K)
    need(R(314159, 100000) - R(22, 7) ** 3 * R(1, 80) ** 2 / 6 > R(314, 100))
    price = R(5320) - R(24576, 5)
    for z, b in zip([16384, 16370, 16357, 16345], [1000, 985, 971, 958]):
        x = R(2 * 16384**2, z**2) - 2
        W = (1 - x) * (1 - x / 2) / (1 + x / 2) ** 5
        a = W - x * (1 - x) / 800 - price * R(314, 100) * K * x
        need(a <= R(b, 1000))
        print("endpoint", z, "upper millionths", -(-a * 10**6 // 1), "allowance", b * 1000)
    need(4024 * 16335**2 <= 4000 * 16384**2 <= 4025 * 16335**2)


if __name__ == "__main__":
    need(__debug__)
    compare("theta" not in sys.argv)
