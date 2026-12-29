"""Arithmetic of the uniform margin. Independent of lattice enumeration."""

from fractions import Fraction as Q
from math import prod


def moment(k, j=0):
    """E[Z^(2k) U^(2j)] for two orthogonal coordinates on the sphere of radius 2."""
    return Q(
        4 ** (k + j) * prod(range(1, 2 * k, 2)) * prod(range(1, 2 * j, 2)),
        prod(range(16, 16 + 2 * (k + j), 2)),
    )


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    S = 4320
    assert [moment(k) for k in range(1, 4)] == [Q(1, 4), Q(1, 6), Q(1, 6)]
    assert moment(1, 1) == Q(1, 18) and moment(2, 1) == Q(1, 30)
    assert moment(2) == 3 * moment(1, 1) and moment(3) == 5 * moment(2, 1)
    c = Q(1, 100)
    ratio = moment(2, 1) * (1 + 4 * c * c) / moment(1, 1) / (1 + 2 * c * c)
    assert ratio < Q(61, 100)
    assert moment(1, 1) * (1 - ratio) ** 2 / 16 > Q(1, 2000)

    gamma = Q(1, 10000)
    eps = Q(1, 100000)
    assert 8 * gamma + gamma**2 < 1
    assert (4 + gamma) ** 2 < 4 * 6 and (4 + gamma) < 3 * 2
    assert 2 * gamma < 1 and 1 + gamma / 2 < 2
    bad = 18 * eps
    assert max(gamma, 36 * gamma**2) <= bad
    price = Q(18, S)
    assert price == Q(1, 240)
    assert 2 * price < Q(1, 24)
    assert bad + price * (2 * c + gamma) < min(c / 24, Q(1, 2000))
    print("contact test", ratio, "small-angle slack", Q(1, 2000) - bad - price * (2 * c + gamma))

    r = Q(1, 10**6)
    delta = Q(1, 10**9)
    h = Q(1, 10**15)
    eta = Q(1, 10**16)
    assert r / 400 > delta > h > 2 * eta
    assert r < eps and gamma - r > delta and eps * delta / 4 > h
    assert min(2 * r / 100, 2 * (eps - r)) >= Q(2, 10**8)
    print("endpoint margins", r / 400, eps * delta / 4, "edge slack", h - 2 * eta)

    t = (S * (16 * moment(2) - 4 * moment(1)) - 2 * (4**4 - 4**2)) / (2 * (2**4 - 2**2))
    assert t == 280
    assert Q(3, 15) / 8 / S == Q(1, 172800) > 8 * delta
    print("rigidity", t, "neighbors at inner product two", Q(1, 172800))


if __name__ == "__main__":
    main()
