"""Extra local costs and the one-vacancy rigidity test."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "six"))
from verify import Q, P, x, sturm, expansion, basis, reconstruct

R = Q(3, 172) * (x + 3) * (x + 40) * x * (x * x - 1) * (x * x - 4)
b = expansion(R, 4)
mu = R(-4)


def one():
    B = basis(16, 5)
    poly = B[5] - Q(38, 100) * B[3] + Q(34, 1000)
    sturm(poly, -Q(127, 40), -2)
    assert min(poly(i) for i in [-1, 0, 1, 2]) >= 0
    assert b[5] > 1324 and mu > 452
    t = Q(7, 40)
    assert 4 * R(-3 - t) < mu * t and 13 * 339 > 4319
    for u in range(5, 13):
        assert 339 * u + 1324 * u * (Q(62, 100) - (u - 1) * Q(34, 1000)) > 4319
    print("All unpaired counts from 5 through 12 excluded for n=4319")


def separation():
    lo = Q(1, 4)
    hi = Q(84, 100)
    j = x * (x + 2) * (x + 1) ** 2
    a = expansion(j, 2)
    n = 4090
    us = n * a[0] - 2 * j(lo)
    assert us > 0 and us**2 > n * 230 * sum(a[i] ** 2 / b[i] for i in range(1, len(a)))
    f = x * (x - 1) * (x - 2) * (x + Q(184, 100)) * (x + Q(3, 4)) ** 2
    assert Q(184, 100) ** 2 > 4 * hi
    c = [P([0]) for _ in range(7)]
    for j, t in enumerate(f):
        for i, z in enumerate(expansion(P([0] * j + [t]), 2)):
            c[i] += x**j * z

    def even(g):
        assert all(g[j] == 0 for j in range(1, len(g), 2))
        return P(list(g)[::2])

    d = n * even(c[0]) - 2 * f(x / 2)
    sturm(d, lo, hi)
    sturm(d * d - n * 230 * even(sum(c[j] ** 2 / b[j] for j in range(1, 7))), lo, hi)
    t = Q(58, 100)
    assert R(-3 - t) < Q(525, 1000) * mu * t
    assert Q(693, 100) ** 2 > 48
    assert 4320 < 19 * mu * (1 - Q(525, 1000) * Q(93, 100))
    assert 4090 <= 230 * 19
    print("U <= 19 delta")


def adjust():
    (f, g, h), (u, v, w) = reconstruct()
    beta = Q(275, 100000)
    r = Q(3, 4) * (x + 3) * x * (x * x - 1) * (x * x - 4)
    assert r(-4) == 540 and r(4) + r(-4) == 4320
    ff = f - beta * r
    p = ff(-4)
    assert p > 0
    a = expansion(ff, 4)
    assert a[0] == u - beta
    # Mixed coefficients in the parity-scaled basis
    B = basis(24, 22)
    d = g
    nv = [0] * 23
    for j in reversed(range(23)):
        nv[j] = d[j] / B[j][j]
        d -= nv[j] * B[j]
    assert not d
    h1 = expansion(h, 6)
    for j in range(1, 23):
        assert a[j] > 0 and a[j] * h1[j] > nv[j] ** 2 * (24 if j % 2 else 1)
    assert all(ff(j) == f(j) for j in range(-2, 3))
    poly, rem = divmod(-ff, -x - 2)
    assert not rem
    sturm(poly, -3, -2)
    sturm(p * (-3 - x) - ff, -Q(358, 100), -3)
    q = 2 * (4320 * u + 61440 * v) - f(4) - f(-4)
    s = 4320 * (f(4) + f(-4) - 4320 * u - 61440 * v) + 61440 * (h(6) - 4320 * v - 61440 * w)
    assert s > 0
    for j in [2, 3, 230]:
        cost = q + s / j - beta * (4320 - j)
        assert cost < Q(2465, 100) and (j == 2 or cost < Q(202, 10))
        print("delta", j, "shifted cost, millionths rounded up", (cost * 10**6).ceil())
    assert q + s / 230 < Q(224, 10)
    print("Unshifted cost at delta 230, millionths rounded up", ((q + s / 230) * 10**6).ceil())


if __name__ == "__main__":
    one()
    separation()
    adjust()
    print("Local refinements checked")
