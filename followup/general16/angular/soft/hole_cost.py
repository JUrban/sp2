"""Enclose the contact costs at squared radius 16/3, using the monotone seeds of shared.pdf."""

from pathlib import Path
from fractions import Fraction as Q
import runpy
import sys
from flint import ctx, arb

source = (
    Path(__file__).resolve().parents[2] / "defect/interpolate/full/even/quad/reverse/pay/prices.py"
)
seeds = runpy.run_path(str(source))["seeds"]


def run(n, di):
    ctx.prec = 250 if di else 310
    p = arb.pi()
    c = arb(24576) / 5
    s = arb(16) / 3
    h = arb(1) / n
    Y = 5
    lower = [0, 0]
    upper = [0, 0]
    factor = -(-p * s * h).expm1() / (p * s)
    for i in range(n // 16, n * Y + 1):
        a = h * i
        v = seeds(a, p, di)
        mass = factor * (-s * p * a).exp()
        for j in range(2):
            if i == n // 16:
                upper[j] += v[j] * a
            else:
                upper[j] += v[j] * preceding
            if i < Y * n:
                lower[j] += v[j] * mass
        preceding = mass
    for j, k in enumerate([2, 4]):
        upper[j] += [7, 20000][j] * (-p * (s - k) * Y).exp() / (p * (s - k))
    assert 5892 < c + lower[1] / upper[0] and c + upper[1] / lower[0] < 5897
    print("series" if di else "theta", n, "5892 < H(16/3) < 5897")
    for b, m in ((c, 147), (5300, 89), (5500, 59), (5800, 13)):
        assert 4096 * arb(3).sqrt() / 2 * (lower[1] - (b - c) * upper[0]) > m
        print("additional cost exceeds", m)


if __name__ == "__main__":
    assert __debug__ and 2 * Q(68, 100) ** 625 / (1 - Q(68, 100) ** 51) < Q(1, 10**98)
    use_series = "theta" not in sys.argv
    run(8192 if use_series else 10240, use_series)
