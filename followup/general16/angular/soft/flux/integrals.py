"""Thirteen upper bounds and a lower estimate for the later band."""

from pathlib import Path
from fractions import Fraction as R
import runpy
import sys
from flint import ctx, arb


ceilings = (514, 441, 380, 328, 284, 247, 215, 187, 164, 143, 126, 110, 97)


def run(n, di):
    load = (
        Path(__file__).resolve().parents[3]
        / "defect/interpolate/full/even/quad/reverse/pay/prices.py"
    )
    seeds = runpy.run_path(str(load))["seeds"]
    ctx.prec = 250 if di else 310
    p = arb.pi()
    step = arb(1) / n
    heights = [p * (84 + k) / 16 for k in range(13)]
    rate = [(-t * step).exp() for t in heights]
    a = arb(1) / 16
    mass = [(-t * a).exp() * (1 - r) / t for t, r in zip(heights, rate)]
    prev = seeds(a, p, di)[1]
    upper = [a * prev] * 13
    ratio = (-p * 8 * step).exp()
    mass8 = (-p * 8 * a).exp() * (1 - ratio) / (8 * p)
    val = mom = arb(0)
    for i in range(n // 16 + 1, n * 5 + 1):
        j = seeds(i * step, p, di)[1]
        val += mass8 * prev
        mom += 2 * p * step * (i - 1) * mass8 * prev
        mass8 *= ratio
        prev = j
        for k, r in enumerate(rate):
            upper[k] += mass[k] * j
            mass[k] *= r
    for k, t in enumerate(heights):
        u = t - 4 * p
        upper[k] += 20000 * (-5 * u).exp() / u
        assert 10000 * upper[k] < ceilings[k]
    print("series" if di else "theta", n, "checked upper bounds times 10000")
    print(*ceilings)
    assert 10**6 * val > 288 and mom > 3 * val
    print("truncated lower sum at 8 above .000288 with logarithmic slope above 3")


if __name__ == "__main__":
    assert __debug__ and 2 * R(68, 100) ** 625 / (1 - R(68, 100) ** 51) < R(1, 10**98)
    use_series = "theta" not in sys.argv
    run(8192 if use_series else 10240, use_series)
