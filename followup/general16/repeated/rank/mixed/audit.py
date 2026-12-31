"""Independent arithmetic for the mixed theorem. No imports from other drafts.

Use a cosine polynomial, a Lipschitz bound and direct shifted grids.
Subdivide the F-range adaptively with an alternative bound when both
neighbor directions occur. All comparisons use exact rational numbers.
"""

from fractions import Fraction as R
from functools import lru_cache


@lru_cache(None)
def cos_bound(u):
    # cos(pi*(1/2-u)) for u in [0,1/2], evaluated below by a degree 14
    # truncation at x >= pi*(1/2-u) and x <= 11/7.
    assert 0 <= u <= R(1, 2)
    x = R(22, 7) * (R(1, 2) - u)
    z = R(1)
    for k in range(14, 1, -2):
        z = 1 - z * x * x / (k * (k - 1))
    return max(R(0), z)


def half_sine(u):
    return cos_bound(abs((u + R(1, 2)) % 1 - R(1, 2)))


def prices():
    for t, target in [(R(1), R(377, 100)), (R(3, 2), R(477, 100))]:

        def lower(k, shift):
            s = 0
            for j in range(k):
                u = R(j, k) + shift
                s += min(half_sine(2 * u) / 2, (t + half_sine(3 * u)) / 4, t / 3)
            return s * 16 / k

        # Lipschitz pi. Use a mesh of width 1/k centered at grid points.
        # The integral differs from the mean by at most pi/(4k).
        integral_min = lower(90, R(0))
        assert integral_min - R(4 * 22, 7 * 60) > target
        print("price", t, "16 times integral >", int(integral_min * 10000), "/10000")
        rows = []
        for k in range(5, 60):
            shifts = [R(j, 6) for j in (0, 2, 3, 4)]
            if k == 6:
                shifts = [R(j, 36) for j in range(1, 6)]
            for a in shifts:
                rows.append((lower(k, a), k, a))
        b, k, shift = min(rows)
        print(len(rows), "sums. minimum >", int(10000 * b), "/10000 at", k, shift)
        assert b > target
    assert half_sine(R(1, 9)) > R(1, 3)


def low_root(t):
    # Newton from above, ending with a quotient below.
    z = R(1) + t
    q = 1 + t * t
    for _ in range(3):
        z = (z + q / z) / 2
    assert z > 0 and z * z >= q
    return q / z


def audit_interval(l, u, case):
    assert l < u
    t = max(R(0), l - R(40, 3))
    e = 1 / (2 * (low_root(t) + t))
    if case == 0:
        B = R(1, 2) + 1 / (2 * (l - R(32, 3))) + 1 / l
    elif case == 1:
        B = e + 1 / (2 * (l - R(32, 3)))
    elif case == 2:
        # Keep e on one choice, use (A1+A2)/2 on the larger odd mass.
        B = e + 1 / (2 * (l - R(64, 7)))
    elif case == 3:
        B = e
    else:
        B = R(0)

    available = R(15999, 1000) - u - B
    if available <= 0:
        return False

    f = l
    s = 0
    if u <= R(149, 10):
        s = max(f - R(1223, 100), (150 * f - 1923) / 100)
    if f >= R(74, 5):
        d = 62 * f - 912
        assert d > 0
        s = max(s, f * (67 * f - 992) / (2 * d))
    if s <= 0:
        return False
    # a=715/729 and b=125/729 in (5.1).
    lhs = (840 + 1458 * s * s / u) * available - 1458
    for q in (
        3 / (2 * f - 19),
        3 / (3 * f - 32),
        30 / (25 * f - 256),
    ):
        if lhs <= 965 * q:
            return False
    return True


def cover(l, u, i, depth=0):
    if audit_interval(l, u, i):
        return 1, depth
    assert depth < 22, (l, u, i)
    m = (l + u) / 2
    a, d = cover(l, m, i, depth + 1)
    b, e = cover(m, u, i, depth + 1)
    return a + b, max(d, e)


def final():
    endpoints = [R(319, 25), R(40, 3), R(128, 9), R(512, 35), R(136, 9), R(78, 5)]
    for i, (l, u) in enumerate(zip(endpoints, endpoints[1:])):
        n, d = cover(l, u, i)
        print(l, u, n, "intervals at depth <=", d)
    print("verified with the weaker two-direction estimate")


if __name__ == "__main__":
    prices()
    final()
