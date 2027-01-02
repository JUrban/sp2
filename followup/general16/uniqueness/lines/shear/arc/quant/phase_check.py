"""Auxiliary sign and constant checks for opposition.tex. No optimization."""

from fractions import Fraction as Q
import sympy as sp

a, b, c, x, t = sp.symbols("a b c x t")
# State q exp(pi i (a|w|^2+2b w_1+c)), dimension 16.
# A single direction suffices for checking the scalar Gaussian algebra.
state = (sp.Integer(1), a, b, c)


def reduce_gaussian(z):
    return tuple(map(sp.cancel, z))


def fourier(z, inverse=False):
    q, u, v, r = z
    return reduce_gaussian(
        (q / u**8, -1 / u, (-1 if inverse else 1) * v / u, r - v**2 / u)
    )


def chirp(z, alpha):
    q, u, v, r = z
    return q, u + alpha, v, r


def modulate(z, m):
    q, u, v, r = z
    return q, u, v + m, r


def move(z, sign=1):
    return fourier(chirp(fourier(z), 2 * sign), True)


def check():
    z = state
    for _ in range(2):
        z = chirp(move(z), 1)
    assert reduce_gaussian(z) == (1, a, -b, c)
    z = move(modulate(move(modulate(state, -x), -1), x))
    assert reduce_gaussian(z) == reduce_gaussian(
        (1, a, b + 2 * a * x, c + 4 * b * x + 4 * a * x**2 - 2 * x**2)
    )
    print("reflection and translation phase identities on symbolic Gaussians OK")
    alpha = Q(51, 50)
    n = Q(1, 8)
    mean = (
        Q(1, 6)
        - (2 * n + alpha**2) * Q(1, 6)
        + (n**2 + 2 * n * alpha**2) * Q(1, 4)
        - n**2 * alpha**2
    )
    assert mean == Q(171, 40000)
    assert (4 - alpha**2) * (4 - n) ** 2 < 45
    assert 4320 * mean > 18 and 45 / (4320 * mean - 1) < 3
    r = Q(22, 25)
    for u in (Q(1, 8), Q(9, 64)):
        assert r > 2 * u * alpha
        assert 1 - 4 * u * alpha + 4 * u**2 * Q(401, 100) < r**2
    assert (1 + 12 * 4321) * r**96 < 1
    print("angular average", mean, "contraction", float((1 + 12 * 4321) * r**96))


if __name__ == "__main__":
    check()
