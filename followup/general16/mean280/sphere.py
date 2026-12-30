"""Exact coefficients of the one-sphere identities. Python standard library."""

from fractions import Fraction as Q
from math import comb


def values(t):
    v = [Q(1), t]
    for j in range(1, 7):
        v.append(((2 * j + 14) * t * v[-1] - j * v[-2]) / (14 + j))
    return v


def J(t):
    return t * (t + 1) * (4 * t * t - 1) * (16 * t * t - 1) / 90


def P(t):
    return 4 * t * (t + 1) * (2 * t + 1) * (16 * t * t - 1) * (15 * t - 8) / 9


def G(t):
    return 2 * t * (t + 1) * (2 * t + 1) * (16 * t * t - 1) * (16 * t - 9) / 9


def coeff(f):
    m = [[a for a in values(Q(j, 4))] + [f(Q(j, 4))] for j in range(-4, 4)]
    for j in range(8):
        m[j] = [a / m[j][j] for a in m[j]]
        for k in range(8):
            if k != j:
                b = m[k][j]
                m[k] = [x - b * y for x, y in zip(m[k], m[j])]
    return [row[-1] for row in m]


def main():
    j, p, g = [coeff(f) for f in (J, P, G)]
    for s, a in zip("JPG", (j, p, g)):
        print(s, *a)
    assert j[0] == Q(1, 4320) and p[0] == 0 and j[7] == p[7] == g[7] == g[1] == 0
    assert min(j[1:7]) > 0 and min(p[1:7]) > 0
    assert min(g[2:7]) > 0 and g == [a - 140 * b for a, b in zip(p, j)]
    assert [J(Q(1)), P(Q(1)), G(Q(1))] == [1, 280, 140]
    assert [J(Q(1, 2)), P(Q(1, 2)), G(Q(1, 2))] == [0, -1, -1]
    ratios = [p[i] / j[i] for i in range(1, 7)]
    print("ratios", *ratios)
    assert min(ratios) == 140 and max(ratios) == 300
    for x in map(Q, range(7)):
        t = (2 - x) / 4
        B = (1 - x) * (1 - x / 2) * (1 - x / 3) * (1 - x / 4) * (1 - x / 6)
        assert -G(t) == B * (1 + 4 * x)
        assert -P(t) == B * (1 + Q(15, 2) * x)
        assert -J(t) == x * B / 40
    print("values, differences and factorizations pass")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
