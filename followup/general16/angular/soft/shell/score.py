"""Evaluate a constant shell against several modular costs. Run with python-flint."""

from flint import ctx, arb
from fractions import Fraction as Q
import sys
import runpy
from pathlib import Path


def run(width, upper, direct):
    ref = (
        Path(__file__).resolve().parents[3]
        / "defect/interpolate/full/even/quad/reverse/pay/prices.py"
    )
    seeds = runpy.run_path(str(ref))["seeds"]
    ctx.prec = 250 if direct else 310
    n = 8192 if direct else 10240
    p = arb.pi()
    h = arb(1) / n
    ex = arb(width) / 1000
    s = 4 + ex
    start = n // 16
    a = start * h
    w = -(-p * s * h).expm1() / (p * s)
    k, j = seeds(a, p, direct)
    J = a * j
    K = arb(0)
    for i in range(start, 2 * n):
        b = a + h
        k1, j1 = seeds(b, p, direct)
        wt = w * (-p * s * a).exp()
        J += wt * j1
        K += wt * k
        a, k, j = b, k1, j1
    # D(y) <= 1+50 exp(-y) from soft.pdf, Section 4, with y=2 pi t.
    for factor, rate in [(2, ex), (100, ex + 2)]:
        J += factor * (-2 * p * rate).exp() / (p * rate)
    c = arb(24576) / 5
    print("series" if direct else "theta", n, "s =", Q(4000 + width, 1000), "upper", upper)
    for cost in [c, 5300, 5320, 5500]:
        x = (p * ex / 2).sin() * (J - (cost - c) * K)
        assert x > 0
        bound = int((x * upper * 100).upper().ceil().unique_fmpz())
        assert x * upper * 100 < bound
        print(
            "coefficient", "C" if cost is c else cost, "score below", "%d.%02d" % divmod(bound, 100)
        )


if __name__ == "__main__":
    assert __debug__ and 2 * Q(68, 100) ** 625 / (1 - Q(68, 100) ** 51) < Q(1, 10**98)
    run(int(sys.argv[1]), int(sys.argv[2]), "theta" not in sys.argv)
