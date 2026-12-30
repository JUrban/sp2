"""Verify the even spherical inequality with exact rational arithmetic."""

from fractions import Fraction as Q


def zonal(t):
    x = t / 4
    z = [Q(1), x]
    for j in range(1, 6):
        z.append(((2 * j + 14) * x * z[-1] - j * z[-2]) / (j + 14))
    return z


def P(t):
    return t**2 * (t**2 - 1) * (t**2 - 4)


def run():
    # Degree <=6 in each identity.
    b = [Q(4, 3), 0, Q(1020, 11), 0, Q(2720, 3), 0, Q(20672, 11)]
    assert b[0] * 4320 == 5760 and P(4) == 2880
    coeff = [360, 942, 949, 480, 130, 18, 1]
    for x in range(7):
        assert P(x) == sum(c * w for c, w in zip(b, zonal(Q(x)), strict=True))
        assert P(3 + x) == sum(c * x**j for j, c in enumerate(coeff))
    assert sum(coeff[2:]) == 1578
    for m in range(1, 9):
        # a, b are the two switches in the first cap argument.
        def first(x):
            return m * x * x + 6 * x + m - 8

        def second(x):
            return (3 * m + x) ** 2 - 8 * m * (m + 1)

        def upper(fn):
            l, r = Q(0), Q(1)
            assert fn(l) <= 0 <= fn(r)
            for _ in range(32):
                y = (l + r) / 2
                if fn(y) < 0:
                    l = y
                else:
                    r = y
            return r

        a, v = upper(first), upper(second)
        bound = max(360 * m + 942 * a + 1578 * a * a, 360 * m + 942 * v + 1578 * v * v / m)
        assert bound < 2687 if 2 <= m <= 7 else bound <= 2880 + Q(1, 100000)
        if m == 8:
            assert first(0) == second(0) == 0 and 8 * P(3) == P(4)
        print(m, "bound rounded down", int(bound))
    assert Q(2) * Q(22, 7) ** 2 / 6 - 2 - Q(1, 4) - Q(1, 9) < 1
    print("even polynomial, cap contributions and log convexity passed")


if __name__ == "__main__":
    run()
