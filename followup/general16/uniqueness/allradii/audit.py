"""A second verification with python-flint. Does not import check.py.

Use the real part of (x1 + i x2)^l to compute the spherical eigenvalue.
The tail majorant uses its absolute value to the power 48. Fourier check
uses an absolute remainder at a second cutoff, then positive coefficients
after Mobius substitution on adjacent intervals.
"""

import sys
from math import comb, factorial
from pathlib import Path

from flint import arb, ctx, fmpq_poly, fmpz_poly
from flint import fmpq as Q

P = Path(__file__).parent
r = [Q(2), Q(13, 5)]
n = [8250, 270000]


def harmonic():
    table = {}
    for entry in (P / "angles.txt").read_text().splitlines():
        index, point, wt = entry.split()
        i, j = [(0, 0), (0, 1), (1, 1)][int(index)]
        t = Q(point)
        assert 0 <= int(index) <= 2 and int(wt) > 0 and -1 < t <= 1
        assert r[i] ** 2 + r[j] ** 2 - 2 * r[i] * r[j] * t >= 4
        table.setdefault((i, j), []).append((t, Q(int(wt), 10**9)))
    m = [Q(1)]
    for k in range(24):
        m.append(m[-1] * (2 * k + 1) / (2 * k + 15))
    for ell in range(49):

        def z(t, ell=ell):
            a = 1 - t * t
            if ell == 48:
                return sum(comb(24, h) * t ** (48 - 2 * h) * a**h * m[h] for h in range(25))
            return sum(
                comb(ell, 2 * h) * t ** (ell - 2 * h) * (-a) ** h * m[h]
                for h in range(ell // 2 + 1)
            )

        C = {
            (i, j): (n[j] - int(i == j)) * sum(w * z(t) for t, w in entries)
            for (i, j), entries in table.items()
        }
        a, b, d = C[0, 0], C[0, 1], C[1, 1]
        if ell == 0:
            assert (a, b, d) == (n[0] - 1, n[1], n[1] - 1)
        elif ell == 48:
            assert 0 <= a < 1 and (1 - a) * (1 - d) > b * b * n[0] / n[1]
        else:
            assert 1 + a > 0 and (1 + a) * (1 + d) > b * b * n[0] / n[1]
    print("Spherical check using harmonic monomials passed.")


def cover(g, lo, hi):
    # g(lo+(hi-lo)/(1+t))*(1+t)^degree for 0 <= t < infinity
    c = g(fmpz_poly([lo, hi - lo]))
    h = fmpz_poly(list(reversed(c.coeffs())))(fmpz_poly([1, 1]))
    assert h.degree() == g.degree()
    if all(t > 0 for t in h.coeffs()):
        return 1
    assert hi > lo + 1
    mid = (lo + hi) // 2
    return cover(g, lo, mid) + cover(g, mid, hi)


def radial():
    ctx.prec = 200
    V = arb.pi() ** 8 / factorial(8)
    first, *data = (P / "levels.txt").read_text().splitlines()
    p = Q(first)
    assert 0 < p < 1
    points = [(Q(0), Q(0))]
    for line in data:
        i, w = map(int, line.split())
        a, b = Q(i, 40), Q(w, 10**16)
        assert a > points[-1][0] and a >= 2 and b >= 0
        assert b / V < Q(17, 160) * (1 if a >= Q(23, 5) else 1 - p)
        points.append((a, b))
    assert points[-1][1] / V > Q(64, 1000)
    # Represent each finite annulus as a difference of balls and
    # the outer region as a constant with a ball removed.
    T, D = 44, 392
    poly = [Q(1)] + [Q(0)] * D
    err = Q(0)
    big = Q(0)

    def term(a, b, d):
        nonlocal err, big
        if not b:
            return
        big += abs(b) * factorial(d) * (Q(2) / (a * T)) ** d
        z = -((a * T / 2) ** 2)
        for j in range(D + 1):
            poly[j] += b
            b = b * z / ((j + 1) * (j + d + 1))
        assert -z * 2 < (D + 2) * (D + d + 2)
        err += 2 * abs(b)

    for i in range(2):
        term(r[i], p * n[i], 7)
    for j in range(1, len(points)):
        a, b = points[j]
        term(a, -b * a**16, 8)
        if j + 1 < len(points):
            t = points[j + 1][0]
            term(t, b * t**16, 8)
    eps = Q(1, 1000)
    assert big + eps < 1 and err < eps
    poly[0] -= eps + err
    scale = 2**16
    g = fmpq_poly([c / scale**i for i, c in enumerate(poly)]).numer()
    print("Radial check passed on", cover(g, 0, scale), "intervals and the tail.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run with assertions enabled")
    harmonic()
    radial()
