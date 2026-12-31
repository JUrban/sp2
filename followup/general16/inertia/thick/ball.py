"""Rational bounds for the two autocorrelations on a Fourier ball."""

from fractions import Fraction as Q
from math import comb

from data import spheres, sup, w
from sphere import root

pi0 = Q("3.14159265358979323846264338327950288")
pi1 = pi0 + Q(1, 10**35)


def beta(t, k):
    # Integral from 0 to t of u^(15/2+k)/sqrt(1-u).
    a = root(t)
    h = sum(Q(comb(2 * j, j), 4**j) * t**j * Q(2, 17 + 2 * k + 2 * j) for j in range(34))
    e = Q(2, 17 + 2 * k) * t**34 / (1 - t)
    return t ** (8 + k) * a * h, t ** (8 + k) * (a + Q(1, 10**14)) * (h + e)


def lens(s, r, gradient):
    b = s / (4 * r * r)
    t = 1 - b
    assert 0 < t < 1
    h, l = beta(t, 0)
    if gradient:
        # The negative of the dot product divided by the ball mean square.
        x, z = beta(t, 1)

        def first(u):
            return Q(4, 17) * t**8 * u

        h, l = (
            Q(9, 8) * (first(root(b * t)) - l + Q(2, 17) * x),
            Q(9, 8) * (first(root(b * t) + Q(1, 10**14)) - h + Q(2, 17) * z),
        )
    fac = Q(comb(16, 8), 4**8)
    return h / (pi1 * fac), l / (pi0 * fac)


def main():
    for g, rs in [(False, [".934", ".935"]), (True, [".904", ".907"])]:
        # Each pair of vectors straddles the ray through w.
        for j, r in enumerate(map(Q, rs)):
            assert 4 * r * r < Q("3.5")
            y = [lens(s, r, g) for s in spheres[:2]]
            if j == 0:
                assert y[0][0] * w[1] > y[1][1] * w[0]
            else:
                assert y[0][1] * w[1] < y[1][0] * w[0]
            k = w[0] / y[0][0]
            print("gradient" if g else "ball", float(r), "ray cost <=", float(k))
            assert k < sup[0 if g else 1]


if __name__ == "__main__":
    assert __debug__
    main()
