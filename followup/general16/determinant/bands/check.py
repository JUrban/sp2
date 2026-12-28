"""Rational verification for the shell projection and logarithmic determinant estimate."""

from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")


def projection():
    a, b = Q("6.42"), Q("6.46")
    e = Q(".004")
    assert e**2 / (4 * a) < Q(".000001")
    assert e**2 / a < Q(".000003")
    assert ((e + Q(".000001")) / 3) ** 2 < Q(".000002")
    lo = 4 - b / 4 - Q(".000001")
    hi = 4 - a / 4 + e
    assert lo > Q("1.5") ** 2
    assert lo == Q("2.384999") and hi == Q("2.399")
    bands = [(4, Q("4.004"), ".16", ".167"), (a, b, "-.355", "-.337")]
    for left, right, u, v in bands:
        assert 1 - right / (2 * lo) > Q(u)
        assert 1 - (left - Q(".000005")) / (2 * hi) < Q(v)
    assert 1 - (Q("8.4") - Q(".000005")) / (2 * hi) < Q("-.75")
    print("projection passed")


def angular():
    for l, r, value in [("-1", "-.75", -2), ("-.355", "-.337", -1), (".16", ".167", 0)]:
        for t in (Q(l), Q(r)):
            f = Q("1.978") * t - Q(".323")
            P = (17 * t**3 - 3 * t) / 14
            gap = -Q(".00093") - Q(".0099") * t - Q(".0882") * P - (f - value) ** 2
            assert gap > Q(".00002")
    assert 6 * Q(".0882") * 17 / 14 < 2 * Q("1.978") ** 2
    print("six endpoints and concavity passed")


def logupper(x, N=120):
    u = (x - 1) / (x + 1)
    assert abs(u) < 1
    v = 2 * sum(u ** (2 * j + 1) / (2 * j + 1) for j in range(N))
    return v + 2 * abs(u) ** (2 * N + 1) / ((2 * N + 1) * (1 - u**2))


def spectral():
    x = Q(".45")
    b = Q(".113")
    c = x - b / (2 * x)
    a = 2 - Q("1.978") + Q(".323")
    assert c == Q(73, 225) and a == Q(".345")
    for t, u in [(x, "-.798"), (11, "2.398"), (26, "3.259")]:
        assert logupper(Q(t)) < Q(u)
    assert b * (1 + Q(".798")) > x**2

    def pay(t, h, bound):
        return (c + b / (2 * t)) ** 2 - b * (1 - Q(bound)) + b * h / t

    n = 78
    P = pay(11, n * Q("1.978") / 15, "2.398")
    N = pay(26, n * Q(".323"), "3.259")
    assert P > 0 and N > c**2
    base = c**2 - (c - a) ** 2
    low = base - (15 * P + N) / n
    top = Q(".0099") + Q(".0882") - (n - 1) * Q(".00093")
    print("lower and upper", low, top)
    print("excess * 10^9 rounded down", int((low - top) / (n - 1) * 10**9))
    assert low > Q(".02720") and top == Q(".02649")
    assert low - top > (n - 1) * Q(1, 120000)


if __name__ == "__main__":
    projection()
    angular()
    spectral()
    print("verified")
