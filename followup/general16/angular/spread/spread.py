"""Lower bounds from a bordered determinant.  Python standard library only."""

from fractions import Fraction as Q
from math import comb
from functools import lru_cache


@lru_cache(None)
def root(m, d, h):
    # product bound for the k remaining nonzero eigenvalues
    k = m - 1 - d - h
    assert k > 0
    a = comb(h + 5, 5)
    y = Q(a * a, m * m) * Q(4 * d, m * (m + 24)) ** d
    u, v = 0, 1 << 29
    z = 1 << 28
    assert y < 2 ** (2 * k)
    while v - u > 1:
        w = (u + v) // 2
        if w ** (2 * k) * y.denominator <= y.numerator * z ** (2 * k):
            u = w
        else:
            v = w
    assert Q(u, z) ** (2 * k) <= y
    return Q(u, z)


def lower(m, d, h, start, end):
    # Squared distances 4 and 4+b, start <= b <= end.
    assert 2 <= start <= end <= 4 and d < m - 1
    k = m - 1 - d - h
    if not k:
        return h * (2 * start - 4) ** 2
    v = 2 - root(m, d, h)
    # h*(2b-4)^2+k*max(0,4-v*b)^2
    trial = [start, end, 4 / v, (8 * h + 4 * k * v) / (4 * h + k * v * v)]
    return min(
        h * (2 * b - 4) ** 2 + k * max(0, 4 - v * b) ** 2 for b in trial if start <= b <= end
    )


def bound(m, start, end):
    return min((lower(m, 16, h, start, end), h) for h in range(m - 16))


def check(m, start, end, goal):
    lo, h = bound(m, start, end)
    assert lo > goal, (m, start, end, lo, goal)
    return int(10**7 * (lo - goal)), h


def run():
    assert __debug__
    for m, L, U, threshold in [(90, 236, 236, 520), (110, 240, 240, 548), (100, 235, 240, 500)]:
        required = Q(threshold, 10000) ** 2 * m * (m - 1)
        gap, h = check(m, Q(L, 100), Q(U, 100), required)
        print("rms", m, L, U, threshold, "units of .0001. gap units of 1e-7", gap, "h", h)
    b = Q(64, 27)
    assert (Q(129, 20) - Q(81, 20)) * Q(80, 81) == b
    u, h = check(87, b, b, Q(4, 81) ** 2 * 87 * 86)
    print("two intervals, 87 sites. gap units of 1e-7", u, "h", h)
    for L, U, m0, m1, A, T in [
        (235, 240, 63, 100, Q(3, 5), Q(1, 20)),
        (236, 236, 59, 90, Q(31, 50), Q(52, 1000)),
    ]:
        gaps = []
        for m in range(m0 + 1, m1):
            gap, h = check(m, Q(L, 100), Q(U, 100), A * (m - m0))
            gaps.append((gap, m, h))
        # T^2 m(m-1) - A(m-m0) > 0
        assert (T * T + A) ** 2 < 4 * T * T * A * m0
        print("linear", A, m0, L, U, "min finite gap units of 1e-7, m,h", min(gaps))
    print("passed")


if __name__ == "__main__":
    run()
