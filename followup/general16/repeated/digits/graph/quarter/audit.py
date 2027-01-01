"""Independent, rational audit of the two tables and the final layers.

No imports from the generating script. We check the printed lower bounds
as a static certificate. Each allowed extension and every new order are
covered, also checking the small singular-quotient counts separately.
"""

from fractions import Fraction as R
from math import gcd, isqrt


def table1():
    # Key is a determinant. Values in hundredths of one mass unit.
    t = {n: 3200 for n in range(1, 65) if n % 4 < 2}
    for v, lst in [
        (2894, [4, 20, 32, 48, 52, 68]),
        (2859, [9, 45, 72]),
        (2756, [25]),
        (2664, [49]),
        (2588, [16]),
        (2565, [80]),
        (2546, [36]),
        (2511, [81]),
        (2430, [100]),
        (2262, [64]),
    ]:
        for d in lst:
            t[d] = v
    return t


def table2():
    t = {n: 5300 for n in range(1, 24) if n % 4 < 2}
    t.update({4: 4849, 20: 4849, 9: 4791, 25: 4605, 16: 4371})
    return t


def coeff(d):
    # Deletion budget in units sqrt(d), obtained by testing possible
    # determinants of the extended lattice rather than orders.
    ans = R(0)
    for n in range(1, d):
        k = isqrt(d // n)
        if k * k * n != d or n % 4 >= 2:
            continue
        assert k <= 10
        assert 4 * sum(gcd(i, k) for i in range(1, k)) <= k * k
        ans = max(ans, R(1, 2) + coeff(n) / k)
    return ans


def sin_bound(k):
    if k == 2:
        return R(1)
    if k == 3:
        return R(866, 1000)
    if k == 4:
        return R(707, 1000)
    if k == 5:
        return R(587, 1000)
    return R(3, k)


def constants():
    assert 4 * sin_bound(3) ** 2 < 3
    assert 2 * sin_bound(4) ** 2 < 1
    assert (5 - 8 * sin_bound(5) ** 2) ** 2 > 5 and 5 - 8 * sin_bound(5) ** 2 > 0
    assert R(14, 5) ** 2 < 8
    for start, f in [(32, table1), (53, table2)]:
        t = f()
        for d in range(1, 256**2 // start**2 + 1):
            if d % 4 < 2:
                assert d in t and t[d] <= 100 * start


def verify(t, A, p):
    checks = steps = 0
    for d, units in t.items():
        h = R(units, 100)
        r = coeff(d)
        # Compare by squaring twice. Avoid any decimal square roots.
        b = R(127, 2) - A - 1 / h
        assert b > 0 and b**2 > r * r * d

        def clears(k, den, tar):
            width = h - tar
            if width <= 0:
                return False
            net = b - (1 + 3 * p) ** 2 * h / (width * den) ** 2
            return net >= 0 and net * net >= r * r * d

        for k in range(2, 34):
            checks += 1
            q = d * k * k
            den = p + (1 - p) * sin_bound(k) if k < 33 else p
            if q in t and k < 33:
                assert clears(k, den, R(t[q], 100)), (d, k)
                steps += 1
            else:
                # A strict excess over the capacity. Round the capacity up,
                # strictly, to the next millionth.
                cap = R(isqrt((256000000**2) // q) + 1, 1000000)
                assert cap**2 * q > 256**2
                assert clears(k, den, cap), (d, k, cap)
    print("Target", A, "states", len(t), "steps into table", steps, "checks", checks)


def finish():
    # determinant, guaranteed mass, capacity bound, max bad mass, possible refinements
    data = [
        (1, 58, 256, R(8, 7), {2: 50, 3: 49, 4: 43, 5: 45}),
        (4, 50, 128, R(8, 7), {2: 43, 3: 40}),
        (5, 58, 115, R(8, 7), {2: 50}),
        (8, 58, 91, R(8, 7), {}),
        (9, 49, 86, R(47, 100), {2: 38}),
        (16, 43, 64, R(8, 7), {}),
    ]
    for d, h, C, B, allowed in data:
        assert C * C * d >= 256**2
        norm = R(h) / B
        for k in range(2, 10):
            cap = R(C, k)
            if k in allowed:
                assert allowed[k] < h and (h - allowed[k]) ** 2 * sin_bound(k) ** 2 > norm
            else:
                assert cap < h and (h - cap) ** 2 * sin_bound(k) ** 2 > norm, (d, k)
        c = 256 if d == 1 else 128
        assert h * 2 <= c and c * c * d >= 256**2
        low = R(14, 5) * (R(h * h, 4 * c) - R(c, 400))
        assert low > 0 and low**2 > norm
        reserve = R(2, 3) if d == 9 else R(0)
        assert B + R(1, h) + reserve < R(7, 6)
        print("Final determinant", d, "mass", h, "possible orders", *allowed)
    for d, h in [(12, 58), (13, 58), (17, 58), (20, 50), (25, 45), (36, 38)]:
        assert h * h * d > 192**2
    assert R(12, 9) < R(7, 6) ** 2 and R(36, 36) < R(7, 6) ** 2
    # Occupancy and torus estimates
    beta = R(25039, 100000)
    assert beta * R("63.5") < R("15.9") and beta * R(7, 6) < R("0.3")
    assert beta - 4 * R(34000) ** -197 > R("0.25038")
    assert (1 + R(1, 659)) / 4 < R("0.25038")
    print("Capacity, final budgets and torus thresholds passed")


if __name__ == "__main__":
    constants()
    verify(table1(), 53, R(1, 4))
    verify(table2(), 58, R(3, 20))
    finish()
