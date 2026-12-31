"""Verify the Laguerre envelopes, the band errors and the infinite tail."""

from fractions import Fraction as Q
from math import comb, factorial

from ball import pi0, pi1
from data import (
    errors,
    hi,
    left,
    levels,
    lo,
    lower,
    mmax,
    mmin,
    q,
    rho,
    right,
    spheres,
    upper,
)
from sphere import lin


def laguerre(c, physical=False):
    # Polynomial in t, with argument 2t in the normalized Laguerre polynomials.
    d = []
    for j in range(len(c)):
        s = sum(c[i] * comb(i, j) * (-1 if physical and i % 2 else 1) for i in range(j, len(c)))
        d.append(s * Q((-2) ** j * factorial(7), factorial(7 + j)))
    return d


def shift(p, a):
    return [
        sum(c * comb(i, j) * a ** (i - j) for i, c in enumerate(p) if i >= j) for j in range(len(p))
    ]


def positive(p, a, b=None, depth=0):
    # Map [a,b] to the nonnegative axis by t=a+(b-a)*x/(1+x).
    g = shift(p, a)
    if b is not None:
        n = len(p) - 1
        g = [
            sum(g[i] * (b - a) ** i * comb(n - i, j - i) for i in range(j + 1))
            for j in range(n + 1)
        ]
    if min(g) >= 0:
        return 1
    assert depth < 30 and g[0] > 0, (float(a), float(b or -1), float(g[0]))
    m = (a + b) / 2 if b is not None else max(a + 1, 2 * a)
    return positive(p, a, m, depth + 1) + positive(p, m, b, depth + 1)


def physical():
    a = laguerre(hi, True)
    b = laguerre(lo, True)
    print("nonnegative filter, pieces", positive(b, Q(0)))
    print("nonpositive past one, pieces", positive([-t for t in a], Q(4)))
    exp = [305 * (pi0 / 4) ** 8 / factorial(j) for j in range(19)]
    print("maximum at most 305, pieces", positive(lin(19, [(1, exp), (-1, a)]), Q(0), Q(4)))
    assert 305 / rho - sum(hi) < levels[0]
    assert sum(lo) < levels[1]


def expneg(x, n=56):
    # Both bounds. Avoid excessively long denominators by rounding out.
    assert 0 <= x < n

    def series(t):
        v = Q(1)
        for j in range(n, 0, -1):
            v = 1 + t * v / j
        return v

    d = 10**14
    u = Q(int(x * d), d)
    t = u + Q(1, d)
    return 1 / (series(t) + t ** (n + 1) / factorial(n + 1) / (1 - t / (n + 2))), 1 / series(u)


def gauss():
    # Bound sum of m exp(-1.2(s-9.5)) for s >= 9.5.
    r = Q("1.2")
    z = Q("9.5")
    assert pi0**2 / r > 8
    assert 2 * 4**16 * expneg(Q(32))[1] < Q(".00011")
    assert Q(5, 4) ** 16 * expneg(Q(40))[1] < Q(1, 1000)
    # First term times 1.002 suffices, to use 1.0001 in the main estimate.
    assert Q("1.002") * 4**16 * expneg(Q(32))[1] < Q(".0001")
    best = (pi1 / r) ** 8 * Q("1.0001") / rho - 1
    best -= expneg(r * right)[0] * mmin
    for i, (s, m) in enumerate(zip(spheres, lower)):
        if i < 2:
            continue
        best -= expneg(r * (s + (Q("0.000001") if i >= 2 else 0)))[0] * m
    bound = best / expneg(r * z)[0]
    print("tail budget <=", float(bound))
    assert bound < 350000000


def range_exp(p, s, t):
    a = pi0**2 / 4 * s
    b = pi1**2 / 4 * t
    g = shift(p, (a + b) / 2)
    d = sum(abs(u) * ((b - a) / 2) ** j for j, u in enumerate(g) if j)
    v = [x * y for x in [g[0] - d, g[0] + d] for y in [expneg(b)[0], expneg(a)[1]]]
    return min(v), max(v)


def radial(p):
    # Compare value and first derivative at q and throughout the first interval.
    atq = max(abs(u - 1) for u in range_exp(p, q, q))
    diff = lin(len(p), [(1, [j * u for j, u in enumerate(p)][1:]), (-1, p)])
    first = max(
        abs(u * pi**2 / 4 + Q("6.9")) for u in range_exp(diff, left, right) for pi in [pi0, pi1]
    )
    d = max(q - left, right - q)
    err = atq + d * first + 25 * d * d
    cost = mmax * err**2
    print("first band cost <=", float(cost))
    for i, (s, m) in enumerate(zip(spheres, upper)):
        if i < 2:
            continue
        d = Q(1, 10**6)
        a, b = pi0**2 / 4 * (s - d), pi1**2 / 4 * (s + d)
        mid = (a + b) / 2
        g = shift(p, mid)
        dev = sum(abs(v) * ((b - a) / 2) ** j for j, v in enumerate(g) if j)
        target = 0
        x = expneg(b)[0]
        y = expneg(a)[1]
        h = max(abs(u * v - target) for u in [x, y] for v in [g[0] - dev, g[0] + dev])
        cost += h * h * m
    return cost


def spectral():
    # For t = pi^2 s/4 >= 9.5 pi^2/4, require
    # |p(t)| <= d exp((1-2.4/pi^2)t+5.7).
    r = Q(".7568")
    assert r < 1 - Q("2.4") / pi0**2
    for c, e, d in zip([hi, lo], errors, [Q(7, 10**6), Q(3, 10**6)]):
        p = laguerre(c)
        # Keep the exponential polynomial small by translating to t=23.
        assert pi0**2 * Q("9.5") / 4 > 23
        q = shift(p, Q(23))
        x = d / expneg(23 * r + Q("5.7"))[1]
        n = 27
        h = [x * r**j / factorial(j) for j in range(n + 1)]
        for sign in [1, -1]:
            print("tail sign", sign, "pieces", positive(lin(n + 1, [(1, h), (sign, q)]), Q(0)))
        val = radial(p)
        cost = val + 350000000 * d * d
        print("squared band error <=", float(val), "total <=", float(cost), "<", float(e**2))
        assert cost < e**2


if __name__ == "__main__":
    assert __debug__
    physical()
    gauss()
    spectral()
