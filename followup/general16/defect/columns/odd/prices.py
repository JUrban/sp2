"""Short scalar checks for all remaining sizes, with integer weights and exact fractions."""

from fractions import Fraction as Q
from energy import harmonic, dot, extra, target, eta
from cross_binary import zonal
from energy_cross import angular, unit


def J(d):
    if not d:
        return 0
    n = 4320 - d
    if d > 1600:
        b = Q(n, 2)
    else:
        num = next(z for m, z in [(80, 6), (400, 12), (800, 30), (1200, 75), (1600, 142)] if d <= m)
        b = num + 2160 * (Q(2501, n) - Q(566, 1000))
    return Q(31 * 1210000, 10**5 * 2160) * b


def bounds():
    for d in range(4321):
        m = Q(4, 5) * J(d) + Q(2, 100) * eta * 4320 * d
        assert m <= Q(144 * d, 1000) + (5 if d < 80 else 0)
    print("All 4321 marked-line prices passed")
    weights = [150, 7155, 0, 85799, 62550, 242895, 192176, 3713553]
    assert 3047 * weights[0] + sum(weights[1:]) < 4762000
    a = [-weights[0]] + weights[1:]
    small = [19399, -133013, -454608, -1047568]
    large = [16731, -92319, -258290, -390345]
    for k in [3, 5, 6, 7]:
        x = Q(k, 2)
        assert angular(-k) == unit * target(x)
        i = [3, 5, 6, 7].index(k)
        assert target(x) * 10000 + small[i] - large[i] < [15000, 0, 0, 150000][i]
    for k in [-4, -2, 0, 2, 3, 4, 5, 6, 7]:
        v = dot(harmonic(-Q(k, 8), 1, 16, 7), a)
        assert v == sum(w * zonal(16, j, -Q(k, 8)) for j, w in enumerate(a))
        assert target(Q(k, 2)) * 10000 + v < 0
    print("Four small-case prices and nine degree-seven tests passed")
    assert Q("41.098") < Q(368, 9) + Q(".21")
    # Keep the factor of 100 only in energy.py and energy_cross.py.
    assert extra / 100 < -Q("1.544")
    assert extra / 100 + Q("2.6") - Q(".404") < Q(".652")
    for d in range(2, 4321):
        n = 4320 - d
        base = Q(".674") - Q("41.098") + Q(".006") * d + Q("6.62") * n / 4320
        assert base + Q("1.931") + Q(".007366") * n < 0
        if d >= 420:
            assert 125 + (Q("4.762") - Q("1.544")) * 3048 + (base + Q("1.931")) * d < 0
        if d >= 5:
            assert 39 + Q("1.50") * 79 + (base - Q(".9")) * d < 0
        else:
            assert 39 + Q("1.072") * 12 * d + (base - Q(".9")) * d < 0
    assert Q("13.2") + Q(".53") + 5 + Q(".144") * 2 + Q(".68") + eta * 4320 + Q("6.62") < Q(
        "41.098"
    )
    assert Q(125, 128) * (Q(4316, 4) - Q(135 * 79, 256)) ** 2 > 1000000
    assert 4320 * 4 + 79 * (853 + 78 * 56) < 1000000
    for d in (2, 3, 4):
        assert (12 * d + 1) * (Q("631.8") - Q("3.274") * 46 - 8 * Q("15.3")) > d * (4320 - d)
    print("All deficit and remaining price tests passed")


if __name__ == "__main__":
    assert __debug__
    bounds()
