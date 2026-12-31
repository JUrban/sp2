"""Enclose four short-range integrals for the same pair witness."""

from math import comb

from check import (
    P,
    Q,
    Z,
    arb,
    ball,
    ctx,
    factors,
    finite,
    jacobi_row,
    powers,
    read,
    roots,
    tail,
    volumes,
)

n = 256


def coefficients(B, V, *, rho=Q("0.09484"), max_norm=63000000, mass=4 * 10**12):
    # Physical density as a polynomial in x = squared radius / 4.
    v = volumes()[1]
    t = powers(B, n)
    r = roots(P)
    for i, f in enumerate(factors(n)):
        continuous = sum(a * b for a, b in zip(V, jacobi_row(i, r)))
        yield (t[i] + v * continuous) * f + (0 if i else ball(rho))
    assert tail(n, ball(Z) * 3 / 2) * (mass + v * max_norm) < arb("1e-18")
    assert (arb("1e-18") + v * arb("1e-14")) * volumes()[0] ** 2 * (arb(3) / 2) ** 8 < arb("0.001")


def count(A, q, h, p):
    b = 1 + h / 4
    atoms = sum(w * ((b - x) / (b - 1)) ** p for x, w in A if 1 <= x < b)
    t = ball(b)
    value = sum(
        c
        * sum(
            (-1) ** j * comb(p, j) * t ** (p - j) * (t ** (i + 8 + j) - 1) / (i + 8 + j)
            for j in range(p + 1)
        )
        for i, c in enumerate(q)
    )
    return ball(atoms) + value * 8 * volumes()[0] ** 2 / (t - 1) ** p + arb(0, "0.001")


if __name__ == "__main__":
    assert __debug__
    A, B = read()
    assert sum(w for x, w in A if x == 1) == 6800
    _, V = finite(A, B)
    ctx.prec = 640
    q = list(coefficients(B, V))
    for h, p, lo in [(Q(1, 8), 1, 7009), (Q(3, 20), 1, 7018), (Q(1, 5), 1, 7031), (Q(2), 4, 7289)]:
        m = count(A, q, h, p)
        print(h, p, m.str(12))
        assert lo < m < lo + 1
