"""Rational constants for the affine spectral inequality.

Run sphere.py, gauss.py and ball.py separately for the analytic inputs.
"""

from fractions import Fraction as Q


def check():
    a, b = Q("2.22409"), Q("2.224941")
    q = Q("2.22443812")
    z = Q(".000114")
    assert q * (1 - z) ** 2 < a < b < q * (1 + z) ** 2
    assert (b - a) ** 2 / (4 * a) + 4 * b * (1 - Q(".869") ** 2) < Q("2.19")
    assert 4 * Q(".907") ** 2 * (1 - Q(".6") ** 2) < Q("2.19")
    assert 4 * Q(".935") ** 2 < Q("3.5") and 4 * b < Q("8.91")

    # The squared frequency where the Gaussian budget takes over
    assert (Q("3.14159") ** 2 / 4) * Q("9.4") > 23
    assert Q("8.91") < Q("8.99") < Q("9.4")
    assert Q("3.51") < Q("3.5180129") - Q(".000001")
    Mlo, Mhi = 7320, 7448
    assert 7380 * Q(".996") ** 2 > Mlo and 7388 * Q("1.004") ** 2 < Mhi
    t = 7380
    # (2t sqrt(7364 M)-t^2)/M >= 7363.
    for M in Mlo, Mhi:
        assert (2 * t) ** 2 * 7364 * M > (t * t + 7363 * M) ** 2
    U, L, C = 4700, 260, 5000000
    h, l = 151000, 25000
    d0 = Q(".00011")
    assert 25 * (b - q) ** 4 * 7388 < d0**2
    alpha = Q(".11") / (U - L)
    assert h * 29 < C
    assert alpha * h < 4 and alpha * (l + 2 * 31 * h) < 240
    e, f = Q(".28"), Q(".2")
    D = Q("8.75")
    S = D + alpha * ((h + L) * e + (l + U) * f)
    E = S**2 / (4 * alpha)
    E1 = alpha * C**2 * d0 * f
    E2 = Q(3, 4) * (36 + 16 * e**2 + 240**2 * f**2)
    advantage = 7363 - 7178 - 6 - alpha * U * L
    gap = Mlo * advantage - E - E1 - E2
    print("square term <=", float(E))
    print("second envelope pair <=", float(E1))
    print("remaining penalty <=", float(E2))
    print("coefficient >=", float(advantage))
    print("affine separation >=", float(gap))
    assert gap > 74000


if __name__ == "__main__":
    assert __debug__
    check()
