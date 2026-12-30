"""Upper bounds for the Laplace integral at thirteen rational arguments."""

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
    upper = [a * seeds(a, p, di)[1]] * 13
    for i in range(n // 16 + 1, n * 5 + 1):
        j = seeds(i * step, p, di)[1]
        for k, r in enumerate(rate):
            upper[k] += mass[k] * j
            mass[k] *= r
    for k, t in enumerate(heights):
        u = t - 4 * p
        upper[k] += 20000 * (-5 * u).exp() / u
        assert 10000 * upper[k] < ceilings[k]
    print("series" if di else "theta", n, "checked upper bounds times 10000")
    print(*ceilings)


if __name__ == "__main__":
    assert __debug__ and 2 * R(68, 100) ** 625 / (1 - R(68, 100) ** 51) < R(1, 10**98)
    use_series = "theta" not in sys.argv
    run(8192 if use_series else 10240, use_series)
