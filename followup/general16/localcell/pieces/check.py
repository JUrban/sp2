"""Pure rational inequalities for arbitrary Barnes-Wall pieces at squared gap 34/5."""

from fractions import Fraction as F
from math import comb, factorial, isqrt, prod
from collections import defaultdict

if not __debug__:
    raise RuntimeError("Enable assertions")

D, H, step = F(34, 5), F(249, 125), F(9, 500)
scale = 10**30
p0 = F(3141592653589793238462643383279, scale)
p1 = p0 + F(1, scale)


def mach(a):
    s = sum(F((-1) ** k, (2 * k + 1) * a ** (2 * k + 1)) for k in range(40))
    return s, s + F(1, 81 * a**81)


def pi_check():
    a, b = mach(5)
    c, d = mach(239)
    assert p0 < 16 * a - 4 * d < 16 * b - 4 * c < p1


def root_up(x):
    return F(1 + isqrt(x.numerator * scale**2 // x.denominator), scale)


def shells():
    # Numerators in units of 1/sqrt(2), keeping their coordinate sum mod four.
    result = defaultdict(int)
    for k, n in [(0, 1), (8, 30), (16, 1)]:
        row = {(0, 0): n}
        for i in range(16):
            vals = [a for a in range(-4, 5) if a % 2 == int(i < k)]
            more = defaultdict(int)
            for (s, m), mult in row.items():
                for a in vals:
                    if s + a * a <= 20:
                        more[(s + a * a, (m + a) % 4)] += mult
            row = more
        for (s, m), mult in row.items():
            if m == 0 and s:
                assert s % 4 == 0
                result[s // 2] += mult
    assert result == {4: 4320, 6: 61440, 8: 522720, 10: 2211840}
    return result


# The normalized cap on the 16-ball is expressed through the volume of
# a 15-dimensional central section. Use an upper bound throughout.
def lens(u, s):
    x = 1 - s / (4 * u)
    if x <= 0:
        return F(0)
    assert x <= F(2, 3)
    k = 96
    # Polynomial evaluated by Horner, coefficient at k bounds the tail.
    a = 1 / ((2 * k + 17) * (1 - x))
    for j in reversed(range(k)):
        a = a * x + F(comb(2 * j, j), 4**j * (2 * j + 17))
    V = F(2**8, prod(range(1, 16, 2))) * p1**7
    return 2 * V * u**8 * x**8 * root_up(x) * a


def down(x):
    return F(x * scale // 1, scale)


def up(x):
    return -down(-x)


def moments(u, ns):
    m0 = down(p0**8 * u**8 / (16 * factorial(8)))
    t = {s: up(n * lens(u, s) / 16) for s, n in ns.items()}
    return m0, sum(t.values()), t[6]


def cost(u):
    r = root_up(u)
    h = r - (D - 4) / (4 * r)
    a = 2 / root_up(F(3))
    c = D * (3 + u) / (3 * (D - 3 - u))
    if a > h:
        c = min(c, (2 - h) / (a - h))
    return F(-((-1000 * c) // 1), 1000)


def main():
    pi_check()
    ns = shells()
    print("shells", sorted(ns.items()))
    assert 3 * H < D and 2 * H < D and 4 * H * (H - 1) < (D - 2 * H) ** 2
    assert D > 6 and H < 2
    # A<=41/100 implies the derivative for the contact cap estimate is negative.
    A = F(41, 100)
    assert 3 * H * A * A >= 1 and 2 * A + (D - 4) * A * A / 4 < 1
    Y = [H + i * step for i in range(57)]
    assert Y[-1] == 3
    c = [cost(y) for y in Y]
    assert c == sorted(c)
    # q(0)=-c[1], q(1)<=-c[0]/2, q(2)<=0, q(3)<=1/2.
    for j, limit in enumerate([-c[1], -c[0] / 2, 0, F(1, 2)]):
        assert 1 - (1 + c[1]) * F((j - 4) * (j - 5), 20) <= limit
    m, f, t = moments(H, ns)
    cover = 16 * (1 - (1 + c[1]) * (20 - 8 * m + f) / 20)
    extra = 4 * t
    print("initial costs", c[:2])
    print("first moment lower", m)
    print("second factorial moment upper", f)
    print("first term lower", down(cover))
    print("second-shell charge upper", extra)
    assert cover > F(713, 100) and extra < F(134, 100)
    tail = 0
    print("index radius_squared cost integer_bound empty_volume_upper")
    for j in range(1, 56):
        u = Y[j]
        m, f, _ = moments(u, ns)
        w, k = min((16 * (1 + (f - 2 * i * m) / (i * (i + 1))), i) for i in range(1, 151))
        assert w > 0
        # Round upwards to make the output enough to sum this part directly.
        w = F(-((-(10**6) * w) // 1), 10**6)
        tail += w * (c[j + 1] - c[j])
        print(j, u, c[j], k, w)
    print("end", Y[-1], c[-1])
    print("remaining charge upper", tail)
    gain = cover - extra - tail
    print("surplus lower", down(gain))
    assert tail < F(521, 100) and gain > F(59, 100)


if __name__ == "__main__":
    main()
