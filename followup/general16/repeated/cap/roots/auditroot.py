"""Second check by enumerating multisets of excess components. No input files."""

assert __debug__
from fractions import Fraction as F
from math import comb


def harmonic(dim, s, deg, poly):
    # Solve the interpolation system at consecutive integer arguments.
    T = []
    for j in range(deg + 1):
        row = [F(1), F(j, s)]
        for r in range(1, deg):
            row.append(((2 * r + dim - 2) * row[1] * row[r] - r * row[r - 1]) / (r + dim - 2))
        T.append(row + [poly(F(j))])
    for i, r in enumerate(T):
        a = r[i]
        assert a
        r[:] = [x / a for x in r]
        for j, q in enumerate(T):
            if j != i:
                q[:] = [x - q[i] * y for x, y in zip(q, r, strict=True)]
    ans = [r[-1] for r in T]
    assert min(ans) >= 0 and ans[0] > 0
    return ans


def polynomials():
    J = lambda t: t * (t * t - 1) * (t * t - 4)
    f = lambda t: J(t) * (t + 3) / 5040
    r = lambda t: J(t) * (t + 3) * (39 * t - 103) / 267120
    for p, h, c0, c2, m, b in [
        (f, 6, F(1, 3780), F(17, 924), F(1, 7), F(1, 1024)),
        (r, 7, F(1, 14310), F(17, 3498), -F(37, 53), -F(167, 108544)),
    ]:
        a = harmonic(16, 4, h, p)
        assert a[0] == c0 and a[2] == c2 and sum(a) == 1
        assert p(F(-4)) == m and p(F(1, 2)) == b
        assert all(p(F(i)) == 0 for i in range(-3, 3))
    a = harmonic(15, 3, 4, lambda t: t * (t * t - 1) * (t + 2))
    assert a[0] == F(6, 17) and sum(a) == 120 and sum(a[::2]) - sum(a[1::2]) == 24
    for g in range(3, 9):
        a = harmonic(g, 1, 4, lambda t: t * t * (t * t - F(1, 4)))
        assert a[0] == F(10 - g, 4 * g * (g + 2)) and sum(a) == F(3, 4)
    print("PASS normalized spherical expansions")


def charges(g, t):
    # Use the cleared eigenvalue inequality and enumerate every e.
    for m in range(3, g + 2):
        for k in range(m + 1, 3 * m * (m + 2) // (10 - m) + 1):
            C = []
            for e in range(k - 1, comb(k, 2) + 1):
                if (4 * k + 2 * e) * m < 4 * k * k:
                    continue
                if m <= g:
                    if not C:
                        # Keep only the first cost for a completely internal component.
                        yield m, k, m, 5 * e * 1000000 + 12 * k * t * 1000000
                C.append(e)
            costs = []
            for e in C:
                # k^2 times the variance inequality for the largest eigenvalue.
                if (m - 1) * k * k * ((4 * k + 2 * e) * m - 4 * k * k) < 4 * (
                    m * (k + e) - k * k
                ) ** 2:
                    continue
                costs.append(
                    (5 * e + 12 * t * (k - 1)) * 1000000 - (12 * e * t * 1000000 + k - 1) // k
                )
            if costs:
                yield m, k, m - 1, min(costs)


def mixtures(g, t):
    C = sorted(charges(g, t))

    def visit(h, n, k, used, score):
        for extra in range(max(0, 1 - n), 17 - n):
            yield n + extra, k + extra, score
        if used + 2 > g:
            return
        for i in range(h, len(C)):
            m, s, v, c = C[i]
            if v + used <= g and n + m <= 16:
                yield from visit(i, n + m, k + s, v + used, score + c)

    yield from visit(0, 0, 0, 0, 0)


def unrestricted():
    for m in range(1, 17):
        for k in range(m, 4321):
            a = (-2 * k * k) // m
            e = -a - 2 * k
            neg = min(e, (k + e - (k * k + 63) // 64) // 2)
            yield m, k, (6 * e - neg) * 1000000


def test(sign, R, g, t, a, num, v, W, B, Z, P, D, H):
    w = 256 if sign == 1 else 128
    M = [3424, 2372, 1716, 1211, 803, 496, 316, 203, 120, 73] + [60] * 6
    # The six prices are in hundredths and the minimum in thousandths.
    v *= 3000

    def unit(k, b):
        return 30000 * W // (w * k + 2 * b) + 30000 * B // (w * k + 1300)

    assert 4 * t * 3000000 + 30000 * Z + unit(2 * R, 0) > v
    n = 0
    for m, k, value in mixtures(g, t) if g < 16 else unrestricted():
        p = (m >= 9) * P + (m >= 10) * D + (m >= 11) * H
        assert value + 30000 * p + k * unit(k, M[m - 1]) >= k * v
        n += 1
    total = 4320 * v - (W + Z * 2 * R + P * 127 + (23 if sign == 1 else 16) * D + 15 * H) * 30000
    total -= F(3000000 * B, 109) + 4320 * t * F(a, num) * 3000000
    assert total > 680 * R * 3000000
    print("sign", sign, "R", R, "g", g, "tested", n, "excess at least", total // 3000000 - 680 * R)


if __name__ == "__main__":
    polynomials()
    test(1, 21, 5, 2, 5, 3, 23034, 3383100, 3100000, 933, 1670, 1900, 13100)
    test(-1, 63, 7, 10, 11, 5, 66546, 4074700, 9542900, 1860, 0, 5740, 38000)
    test(1, 14, 16, 0, 4, 1, 9780, 1948900, 1100300, 640, 800, 960, 7100)
    test(-1, 45, 16, 0, 4, 1, 20948, 2854200, 2407200, 1660, 2500, 3150, 22900)
    print("PASS integer bounds")
