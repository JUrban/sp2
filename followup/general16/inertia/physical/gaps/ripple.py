"""An upper bound for a signed sum of normalized sphere transforms at every radius."""

from gaps import Q, R, ctx, ball, pair, q, wide
from waves import Poly

points = {
    "2": 198173448,
    "2.1": -724368113,
    "2.4": -697451545,
    "2.6": 234428048,
    "3.5180129": -15008190,
    "4.3786697": 5089983,
    "5.5101994": -864262,
}
low, high = Q(".5972"), Q(".5979")


def coefficients(x):
    y = {Q(s): Q(c, 10**9) for s, c in points.items()}
    y[Q("2.2241172")] = x
    y[Q("2.2249155")] = 1 - x
    return y


limit = Q("7.5e-7")


def costs(coef):
    a, b = pair()
    masses = {x * Q("9.5"): m for x, m in b}
    assert len(masses) == len(b) and all(0 < s < 6 and masses[s] > 0 for s in coef)
    band = [(s, m) for s, m in masses.items() if abs(s - q) <= wide]
    assert len(band) == 2 and sum(coef[s] for s, m in band) == 1
    assert Q("696.76") < sum(m for s, m in band) < Q("696.77")
    cost = sum(c**2 / masses[s] for s, c in coef.items())
    print("squared dual norm", float(cost), "peak mass", float(sum(m for s, m in band)))
    assert cost < 1
    return band, cost


def bound(coef, n=240):
    ctx.prec = 720
    # y = squared physical radius
    p = Poly([0])
    er = R(0)
    tail = R(0)
    for s, c in coef.items():
        f = R.pi() ** 2 * ball(s)
        a = [ball(c)]
        for i in range(1, n + 1):
            a.append(-a[-1] * f / (i * (i + 7)))
        assert f * 64 / ((n + 1) * (n + 8)) < R(".5")
        p += Poly(a[:-1])
        er += 2 * abs(a[-1]) * 64**n
        tail += abs(ball(c)) * 5040 / (8 * f.sqrt()) ** 7
    assert er < R("1e-50") and tail < ball(limit)
    print("series tail", float(er), "outside radius eight", float(tail))

    def cells(x, d, depth=0):
        m = x + d / 2
        t = p(Poly([m, d / 2]))
        a = sum(map(abs, t.coeffs())) + er
        if a < ball(limit):
            return 1, a
        assert depth < 22, (m, a)
        l, u = cells(x, d / 2, depth + 1)
        k, v = cells(m, d / 2, depth + 1)
        return l + k, u.max(v)

    n, worst = cells(R(0), R(64))
    print("intervals", n, "upper", float(worst.upper()))


if __name__ == "__main__":
    assert __debug__
    for x in (low, high):
        h = coefficients(x)
        costs(h)
        bound(h)
    print("PASS")
