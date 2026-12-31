"""Bessel bounds from the disjoint unit balls at the sites."""

from fractions import Fraction as Q
from math import comb

from common import Poly, R, ball, ctx, delta, factorial, q, r, volume, wide

Jmax = 149
Jphys = 14


def products(j):
    # Coefficient of Z_d in Z_j Z_i, d at most j+i
    a = {}
    b = {j: Q(1)}
    for i in range(Jphys + 1):
        assert min(b.values()) >= 0 and sum(b.values()) == 1
        yield b
        c = {d: -v * Q(i, i + 14) for d, v in a.items()}
        for k, f in b.items():
            f *= Q(2 * i + 14, i + 14) / Q(2 * k + 14)
            c[k + 1] = c.get(k + 1, 0) + (k + 14) * f
            if k:
                c[k - 1] = c.get(k - 1, 0) + k * f
        a, b = b, c


def moments(d, n=46):
    # sqrt(N_d) times Fourier coefficient, as a function of distance.
    # Average against the value at q on the same unit ball.
    z = ball(q).sqrt() * R.pi()
    y = ball(delta)
    c = [
        5040 * (-1) ** i * z ** (d + 2 * i) / factorial(i) / factorial(i + d + 7)
        for i in range(n + 1)
    ]
    tail = abs(c[-1]) * (1 + y) ** (d + 2 * n) * 2
    assert (z * (1 + y)) ** 2 / ((n + 1) * (n + d + 8)) < R(".5")
    dim = comb(d + 15, 15) - comb(d + 13, 15)
    assert tail < R("1e-40")
    rem = volume() * dim * tail * (2 + tail)
    g = []
    for i in range(n):
        g.extend([c[i] * sum(8 * c[j] / (8 + i + j + d) for j in range(n)), 0])
    h = (volume() * dim) * Poly([0] * d + g)(Poly([1, y]))
    v = h[0]
    dev = sum(abs(x) for x in h.coeffs()[1:])
    assert v - dev - rem > 0
    return v + rem, v - dev - rem


def bounds(report=False):
    ctx.prec = 405
    assert (1 - delta) ** 2 * q < q - wide < q + wide < (1 + delta) ** 2 * q
    h = [moments(i) for i in range(Jphys + 1)]
    sol = {}
    for j in range(Jmax + 1):
        data = list(products(j))
        for d in range(j, min(j + Jphys, Jmax) + 1):
            pairs = [(ball(a[d]), x) for a, x in zip(data, h) if a.get(d)]
            lo = sum(w * y for w, (x, y) in pairs)
            hi = sum(w * x for w, (x, y) in pairs)
            raw = hi / (ball(r) * lo**2)
            cap = int(raw.upper().ceil().unique_fmpz()) + 1
            assert raw < cap
            if d not in sol or sol[d][0] > cap:
                sol[d] = (cap, j)
    if report:
        print(
            "degree and (bound, shift)",
            [(j, sol[j]) for j in list(range(17)) + [22, 45, 63, 80, 100, 120, Jmax]],
        )
        print(
            "highest",
            max(sol.values()),
            "above degree four",
            max(v for j, v in sol.items() if j > 4),
        )
    return [sol[j][0] for j in range(Jmax + 1)]


if __name__ == "__main__":
    assert __debug__
    bounds(True)
