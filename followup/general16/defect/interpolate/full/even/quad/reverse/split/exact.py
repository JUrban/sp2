"""Exact angular, cap and tangent arithmetic for split.pdf, with Python 3.10+."""

from fractions import Fraction as Q


a, c = Q(11, 80), Q(5, 3)
b = a * Q(103, 13)
D = c + b


def J(t):
    return t * (t * t - 1) * (t * t - 4)


def P(t):
    return (a * t * t + t + c) * J(t)


def U(t):
    return P(t) - D * J(t)


def check_zonal():
    Z = [[Q(int(i == 0)) for i in range(8)]]
    Z.append([Q(int(i == 1), 4) for i in range(8)])
    for j in range(1, 7):
        Z.append([(Q(2 * j + 14, 4) * Z[-1][i - 1] - j * Z[-2][i]) / (j + 14) for i in range(8)])

    def expand(v):
        y = [0] * 8
        for j in reversed(range(8)):
            y[j] = v[j] / Z[j][j]
            v = [u - y[j] * f for u, f in zip(v, Z[j], strict=True)]
        assert not any(v) and min(y) >= 0
        return y

    j = [0, 4, 0, -5, 0, 1, 0, 0]
    h = [0, 0] + j[:-2]
    h1 = [0] + j[:-1]
    jz = expand(j)
    hz = expand(h)
    print("J", *jz)
    print("t^2 J", *hz)
    assert min(hz[i] / jz[i] for i in [1, 3, 5]) == Q(103, 13)
    yz = expand([a * r + s - b * v for r, s, v in zip(h, h1, j, strict=True)])
    print("U", *yz)
    assert yz[0] * 4320 == P(4) + P(-4) == 5760
    assert P(-4) == 96 and P(-3) == Q(23, 2)
    assert U(4) == sum(yz)
    assert Q(91, 92) == Q(9, 8) - Q(25, 8 * 23) < Q(103, 104)
    assert Q(25, 8) - Q(9, 8) == 2
    assert min(expand([Q(r, 8) + s - Q(91, 92) * v for r, s, v in zip(h, h1, j, strict=True)])) > 0


def upper(fn):
    lo, hi = Q(0), Q(1)
    assert fn(lo) <= 0 <= fn(hi)
    for _ in range(32):
        x = (lo + hi) / 2
        if fn(x) < 0:
            lo = x
        else:
            hi = x
    return hi


def check_cap():
    v = [2760, 11342, 12723, 2363, -3510, -2152, -453, -33]
    print("240 P(-3-s)", *v)
    for i in range(8):
        assert 240 * P(-3 - i) == sum(t * i**j for j, t in enumerate(v))
    assert min(v[1], sum(i * f for i, f in enumerate(v))) > 240 * 47
    # Lower bound derivative by v1 plus all other contributions times s^2.
    assert v[2] + Q(v[3] ** 2, -4 * v[4]) < 240 * 55
    for m in range(2, 9):
        x = upper(lambda t: m * t * t + 6 * t + m - 8)
        y = upper(lambda t: (3 * m + t) ** 2 - 8 * m * (m + 1))
        mx = max(m * P(-3) + Q(v[1], 240) * z + 55 * z * z / k for z, k in [(x, 1), (y, m)])
        print(m, "cap < ", Q(int(mx * 100) + 1, 100))
        assert mx < 95


def check_prices():
    # Projected shared contacts in dimension 15.
    for alpha in (Q(0), Q(1, 5)):
        assert Q(9, 100) - Q(3, 5) * alpha + Q(3, 17) > 0 and Q(3, 5) > alpha
        constant = (Q(3, 5) - alpha) / 15 - Q(9, 100) * alpha
        assert constant == (12 - 47 * alpha) / 300 > 0
    for t in (Q(-2), Q(-1)):
        assert a * t * t + t - b + D * (Q(1, 2) - t / 5) < 0
    for lo, hi, c0, c1 in [
        (0, Q(13, 20), 10, 0),
        (Q(13, 20), Q(9, 10), Q(107, 5), Q(21, 10)),
        (Q(9, 10), 1, Q(107, 5), 2),
    ]:

        def slack(x):
            gamma = Q(1, 24) + Q(7, 20) * (1 - x)
            R = c0 * (1 + c1 * (x - Q(9, 10)))
            return x * R * (48 - 35 * x) - 2028 * (x + a * x * x - b + D * gamma)

        def second(x):
            return 2 * c0 * ((48 - 105 * x) * c1 - 35 * (1 - c1 * Q(9, 10))) - 4056 * a

        # Central second difference is exact on cubics.
        assert second(lo) == slack(lo - 1) - 2 * slack(lo) + slack(lo + 1) < 0
        assert second(hi) == slack(hi - 1) - 2 * slack(hi) + slack(hi + 1) < 0
        print("slack", lo, hi, slack(lo), slack(hi))
        assert min(slack(lo), slack(hi)) > 3


if __name__ == "__main__":
    assert __debug__
    check_zonal()
    check_cap()
    check_prices()
