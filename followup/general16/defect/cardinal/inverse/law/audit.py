"""Interval proof for the stochastic comparison in law.tex.
Uses only python-flint and standard Python, with assertions enabled.
"""

import sys
from flint import arb, ctx

fine = "--strict" in sys.argv
ctx.prec = 256 if fine else 180
pi = arb.pi()
m = 8000 if fine else 4000


def abc(t):
    small = t < 1
    w = 1 / t if small else t
    q = (-pi * w).exp()
    n = 13 if fine else 10
    a = (
        16
        * q
        * (
            sum(q ** (j * (j + 1)) for j in range(n))
            + arb(0, q ** (n * (n + 1)) / (1 - q))
        )
        ** 4
    )
    b = (
        1
        + 2 * sum(q ** (j * j) for j in range(1, n))
        + arb(0, 2 * q ** (n * n) / (1 - q))
    ) ** 4
    c = b - a
    if small:
        return c / t**2, b / t**2, a / t**2
    return a, b, c


def cdf(t):
    a, b, c = abc(2 * t)
    J = c / (a * b) ** 2
    psi = (-(a + b) * (a / b).log() - 2 * c) / (a * b * c**2)
    return 256 * (-4 * pi * t).exp() * (J - 6 * psi)


def L(t):
    a, b, c = abc(2 * t)
    x = c / b
    sn = 2 * (x * (1 - x)).sqrt()
    co = 1 - 2 * x
    ang = 2 * x.sqrt().asin()
    val = (sn - ang * co) / (b**3 * sn**2)
    assert val > 0
    return val


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    assert m % 40 == 0
    start = m // 10
    stop = 2 * m
    lower = arb(0)
    upper = L(arb(1) / 10) / 10
    last = L(arb(start) / m)
    pts = {}
    for j in range(start, stop):
        t = arb(j) / m
        if j % (m // 40) == 0:
            pts[j * 40 // m] = lower
        val = L(arb(j + 1) / m)
        assert val > last
        mass = (-4 * pi * t).exp() * (1 - (-4 * pi / m).exp()) / (4 * pi)
        lower += last * mass
        upper += val * mass
        last = val
    upper += (-4 * pi).exp() / 128
    print("prec", ctx.prec, "mesh", m)
    print("Z", lower.str(14), upper.str(14))
    print("c", (1 / (12288 * upper)).str(14), (1 / (12288 * lower)).str(14))
    assert lower > arb("0.0003075") and upper < arb("0.000309")
    assert 1 / (12288 * lower) < arb("0.265")
    for j in range(5, 40):
        A = pts[j] / upper
        B = cdf(arb(j + 1) / 40)
        assert A > B and B > 0
        print(j, "/ 40  lower F", A.str(8), "upper D", B.str(8))
    # Tail comparisons used in the paper
    assert 2**30 * 8 * (-8 * pi).exp() < 100
    assert 30 * lower > arb(1) / 128
    print("stochastic domination passed")


if __name__ == "__main__":
    main()
