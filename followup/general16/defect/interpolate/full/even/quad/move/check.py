"""Exact coefficient and constant checks for contact motions. Standard library."""

from fractions import Fraction as F


def add(*a):
    return [sum(r) for r in zip(*a, strict=True)]


def scale(a, x):
    return [r * x for r in a]


def times_t(a):
    assert not a[-1]
    return [F(0)] + a[:-1]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def run():
    one = [F(1)] + [F(0)] * 7
    z = [one, scale(times_t(one), F(1, 4))]
    for j in range(1, 7):
        z.append(
            scale(add(scale(times_t(z[-1]), F(2 * j + 14, 4)), scale(z[-2], -j)), F(1, j + 14))
        )
    x = scale(one, F(3, 172))
    for root in [-3, -40, 0, 1, -1, 2, -2]:
        x = add(times_t(x), scale(x, -root))
    expected = [
        F(r)
        for r in (
            "1",
            "5664/473",
            "765/11",
            "128160/473",
            "680",
            "8142048/6149",
            "15504/11",
            "620160/6149",
        )
    ]
    assert add(*(scale(a, b) for a, b in zip(z, expected, strict=True))) == x
    rp, rn = [dot(x, [r**j for j in range(8)]) for r in [4, -4]]
    assert rp + rn == 4320 and rn > 0
    print("zonal expansion positive, value at opposite", rn)
    for i in [1, 2, 3]:
        v = F(1)
        for k in range(i):
            v *= F(4 * (2 * k + 1), 16 + 2 * k)
        assert v == [None, F(1, 4), F(1, 6), F(1, 6)][i]
    k = F(41, 216)
    a = lambda d: 2 * d - d * d / 2
    cp = lambda d: F(4, 9) - d - F(7, 12) * a(d)
    cn = lambda d: cp(d) - 3 * d * d
    cm = lambda d: k - d - F(3, 4) * d * d
    lo, hi = F(1685164, 10**7), F(1685165, 10**7)
    assert cm(lo) > 0 > cm(hi)
    assert cp(k) > 0 and cn(hi) > 0
    print("periodic comparison slack", cp(k))
    print("nonperiodic cutoff in", lo, hi, "comparison slack at upper end", cn(hi))
    # (9-6(1-s^2))(3+s)-4(1+s)^3 = 5-9s+6s^2+2s^3.
    assert 4 * 5 * 6 > 9**2
    for s in map(F, range(4)):
        assert (9 - 6 * (1 - s * s)) * (3 + s) - 4 * (
            1 + s
        ) ** 3 == 5 - 9 * s + 6 * s * s + 2 * s**3
    print("checked the cubic and its lower quadratic")


if __name__ == "__main__":
    run()
