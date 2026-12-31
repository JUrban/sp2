"""Rational bounds for the two autocorrelations on a Fourier ball."""

from fractions import Fraction as Q
from math import comb

from data import left, mmax, q, right, sup
from sphere import cap, root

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


def derivatives(s1, s2, r, gradient):
    # Unnormalized positive bounds for -f' and f'' on [s1,s2].
    a = 1 / (4 * r * r)
    l, u = 1 - s2 * a, 1 - s1 * a
    assert 0 < l <= u < Q(1, 2)
    fac = Q(comb(16, 8), 4**8)

    def high(x):
        return root(x) + Q(1, 10**14)

    d = l**7 * root(l / (1 - l)) / (pi1 * fac)
    e = u**7 * high(u / (1 - u)) / (pi0 * fac)
    f = d * (Q(15, 2) / u + Q(1, 2) / (1 - l))
    g = e * (Q(15, 2) / l + Q(1, 2) / (1 - u))
    if gradient:
        f = Q(9, 8) * ((1 - 2 * u) * f - 2 * e)
        g = Q(9, 8) * ((1 - 2 * l) * g - 2 * d)
        d = Q(9, 8) * (1 - 2 * u) * d
        e = Q(9, 8) * (1 - 2 * l) * e
    return d * a, e * a, f * a * a, g * a * a


def main():
    for g, rs in [(False, [".934", ".935"]), (True, [".904", ".907"])]:
        # Normalize at q then interpolate logarithmic slopes.
        for j, r in enumerate(map(Q, rs)):
            assert 4 * r * r < Q("3.5")
            h, l = lens(q, r, g)
            assert h > 0
            d, e, _, _ = derivatives(q, q, r, g)
            if j == 0:
                assert d / l > Q("6.9")
            else:
                assert e / h < Q("6.9")
            _, _, f, k = derivatives(left, right, r, g)
            print(
                "gradient" if g else "ball",
                float(r),
                "cost <=",
                float(1 / h),
                "curvatures",
                float(f / l),
                float(k / h),
            )
            assert 1 / h < sup[0 if g else 1]
            assert 35 < f / l <= k / h < 45
    assert 4 * Q(".907") ** 2 * (1 - Q(".6") ** 2) < left
    assert cap(1, 600) > Q(1, 30)
    assert 30 * sup[0] < 5000000
    assert (5 * (right - q) ** 2) ** 2 * mmax < Q(".00011") ** 2


if __name__ == "__main__":
    assert __debug__
    main()
