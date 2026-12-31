"""A shorter test for the *particular* numerical spectrum.

This test uses only distance >= 2. Hence separation of the rounded
model alone cannot show independence from the radial pair conditions.
"""

from polynomial import target
from common import Poly, R, ball, ctx, comb, volume, factorial


def shortcut():
    a = [
        -1090142383,
        3235305227,
        -3923619266,
        2522588013,
        -929008286,
        195970429,
        -21909842,
        1000000,
    ]
    h = Poly([R(x) / 10**6 for x in a])
    x = Poly([0, 1])
    y = x**2 * (x - 1) * h**2
    P = Poly([])
    pi = R.pi()
    for j, c in enumerate(y.coeffs()):
        u = Poly(
            [R(comb(j, i)) * 5040 / factorial(i + 7) * (-(pi**2) / 2) ** i for i in range(j + 1)]
        )
        P += u * c * factorial(j + 7) * (pi / 2) ** 8 * (R(1) / 8) ** j * (R(1) / 5040)
    # P(s) exp(-pi^2 s/2) is the transform of exp(-8x) y(x)
    # for x = |z|^2/4, with s squared frequency.
    assert P.degree() == 17
    return P


if __name__ == "__main__":
    assert __debug__
    ctx.prec = 480
    p = shortcut()
    short, add = target(p)
    for t in (short, short + add):
        value = t + p(0)
        print("degree 17 Gaussian moment test", float(value))
        assert value < -R(".49")
    print("PASS")
