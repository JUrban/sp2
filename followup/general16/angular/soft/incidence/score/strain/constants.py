"""Exact arithmetic in the compression and local triangle bounds. No dependencies."""

from fractions import Fraction as Q
from math import comb, prod

if not __debug__:
    raise RuntimeError("Enable assertions")


def moment(s, j):
    return Q((4 * s) ** j * prod(range(1, 2 * j, 2)), prod(range(16, 16 + 2 * j, 2)))


def sphere():
    # Normalized zonal expansion of (t+1)(t-501/1000) times three squares.
    p = [Q(1)]
    for z in [-1, Q(501, 1000), *([Q(-49, 100), Q(-4, 25), Q(7, 40)] * 2)]:
        a = [Q(0)] * (len(p) + 1)
        for j, c in enumerate(p):
            a[j + 1] += c * Q(j + 14, 2 * j + 14)
            if j:
                a[j - 1] += c * Q(j, 2 * j + 14)
            a[j] -= c * z
        p = a
    assert min(p) > 0 and sum(p) / p[0] < 9000
    assert Q(2001, 4001) < Q(501, 1000)
    print("Zonal coefficients", *p)
    print("First neighborhood", sum(p) / p[0], "< 9000")


def chord():
    # Contact design. Dot products with a contact and with a six-vector.
    for s, k in [(4, [1710, 1024, 280, 0, 1]), (6, [1260, 1080, 378, 72])]:
        for j in range(4):
            assert sum(a * t ** (2 * j) * (1 + (t > 0)) for t, a in enumerate(k)) == 4320 * moment(
                s, j
            )
    a = [moment(6, j) for j in range(4)]
    w = a[2] - 13 * a[1] + 36
    b = a[3] - 13 * a[2] + 36 * a[1]
    q = b / (24 * w)
    assert w > 0 and q == Q(1, 45)
    cap = 16 * (1 - q) / (1 - 16 * q)
    assert cap == Q(704, 29) < Q(49, 2)
    print("Six-vector weighted cap", w, b, q, cap)
    # First three normalized moments. V is the variance.
    skew2 = Q(8 * (16 - 2) ** 2 * 18, 16 * 15 * 20**2) * 16
    assert skew2 == Q(588, 125)
    R = Q(189, 25)
    V = R - 1
    assert V > 1 and (V - 1) ** 2 > skew2 * V
    print("Skew squared", skew2, "second moment below", R)
    for L, t, limit, star in [
        (Q(49, 2), Q(21, 10), Q(303, 20), 1091),
        (Q(16), Q(2), Q(1351, 100), 973),
    ]:
        b = t + 2 * t * t / L
        K = t / ((t + b) ** 2 * (L + t))
        # Verify K(z+b)^2(L+z)-z = K(z-t)^2(z+L+2b+2t).
        u = L + 2 * b + 2 * t
        assert [K * b * b * L, K * (b * b + 2 * b * L) - 1, K * (L + 2 * b), K] == [
            K * t * t * u,
            K * (t * t - 2 * t * u),
            K * (u - 2 * t),
            K,
        ]
        assert L + 2 * b > 2 * R
        f = K * (-(R**2) + (L + 2 * b) * R - 2 * L * b + (L - 1) * b * b)
        assert Q(64, 3) * f < limit and 1536 * f < star
        print("Upper endpoint", L, "double root", t, "shift", b, "factor", K)
        print("Mean negative", f, "ratio", Q(64, 3) * f, "chord bound", 1536 * f)


def boundary():
    # First three moments on the 280 contacts of a contact.
    for x in [1, 2]:
        m = Q(x, 2)
        v = Q(3, 15) * (4 - Q(x * x, 4))
        vals = [1, m, m * m + v, m**3 + 3 * m * v]
        print("Contacts at product", x, *vals)
        if x == 1:
            assert vals[3] > 1
        else:
            assert v == Q(3, 5)
            for a, b, c, d in [(1, 0, 75, 75), (0, 4, 69, 74)]:
                populations = [a, b, c, 279 - a - b - c - d, d, 1]
                for j, u in enumerate(vals):
                    assert (
                        sum(t**j * n for n, t in zip(populations, [-2, -1, 0, 1, 2, 4])) == 280 * u
                    )
    assert 75 > Q(2, 125) * 4320


def local():
    a = Q(1, 1000)
    b = Q(1, 100000)
    n = 9000
    r = Q(69, 20)
    assert (r - 1) ** 2 > 6
    m = r**16
    assert m < 410000000
    m = 410000000
    c = (1 + b**2 / 4) / 4
    g = c * c + c * b**3 / 8
    # AAA, AAB, ABB, BBB per-site factors
    p = 1 - 2 * a
    q = 2 - 2 * a
    F = 2 * c + b**3 / 16
    H = n * b * g
    late = m * b * b * g
    assert m * (c * b) ** 2 < 280
    assert 280 * 2 * a + (F + H) * b * (n - 1) + late < 1
    assert Q(2, 125) * p > (F + H) * b * 1024 + late
    assert p * q * 280 > 1100 * (F + H)
    print("Per-site margins, each greater than", end="")
    for x, y in [
        (1 - 280 * 2 * a - (F + H) * b * (n - 1) - late, Q(39, 100)),
        (Q(2, 125) * p - (F + H) * b * 1024 - late, Q(1, 200)),
        (p * q * 280 - 1100 * (F + H), Q(2)),
    ]:
        assert x > y
        print("", y, end="")
    print()
    # Full pole. Metric errors use the observed mean stretch.
    assert 1091 * (1 + Q(41, 10 * 2000)) + 1024 * Q(5, 1000) < 1100
    assert (Q(41, 10) - 2) ** 2 > 4 + a and (Q(5, 2) - a) ** 2 > 6
    assert 4 + 2 * a < (Q(21, 10)) ** 2 and (Q(21, 10)) ** 2 < 6 - b
    assert (4 + a + 6 - (6 - b)) / 2 + (r - 1) / 100 < Q(21, 10)
    assert moment(6 - b, 3) / moment(6 - b, 2) == 6 - b
    print("Approximation and incidence checks passed")


def affine():
    for t, h in [(Q(1, 600), Q(303, 20)), (Q(1, 120), Q(1351, 100))]:
        c = 1 + 9 * t * t
        loss = 560 * (1 - 8 * t) * (1 - 2 * t) * (1 - Q(3, 2) * t)
        m = 4320 + 61440 * Q(3, 2) * t * c
        extra = 36 * c + Q(378 * 3, 8) * t * c * c + (6 * t) ** 3 * (m - 280) / 16
        assert 8 * (1 - t) > 6 and 4 * (1 + t) < 6
        assert loss - h * extra > Q(1, 4)
        print("Global affine strain", t, "margin", loss - h * extra)


if __name__ == "__main__":
    sphere()
    chord()
    boundary()
    local()
    affine()
