"""Independent fixed-scale tests for the binary plane.

Use 25600 units per unit of mass for the price comparison. Check
the bounds on intervals by outward estimates on the full mesh.
"""

from itertools import product
from math import isqrt

s = 25600
minimum = 619 * s // 40
touched = 0
retained = 0
large = 0
smallest = 10**30
byh = [0] * 9
dist = [0] * 9


def price(t, nozero, level=0, unit=1, seen=0, R=0, bound=16 * s):
    global touched, retained, large, smallest
    # unit = double the price. Each node represents the whole list so far.
    free = (s // 4) * 2 ** (8 - t) * (4 * 3 ** (t - level) if level <= t else 0)
    if level <= t:
        free //= 1 << (t - level)
        free -= (s // 4) * 2 ** (8 - t) * (2 if nozero else 1)
    if level <= 4:
        bound = min(bound, seen + free)
    if level:
        touched += 1
        if min(bound, seen + free) >= minimum - R:
            retained += 1
            assert R <= 2 * s
            if 16 * R > 31 * s:
                assert not nozero and t == level == 4 and unit == 1
                large += 1
            if not nozero:
                out = s // 2
                A = 16 * s - R - out - s // 40
                w7 = 7 * A - 16 * R - 24 * out - 6 * s // 5
                if level == t:
                    w7 = max(w7, 7 * (A - seen))
                for h in range(t, 9):
                    if 4 * w7 > 21 * s * 2 ** (8 - h):
                        continue
                    assert 1 <= h <= 4
                    f, g = [(0, 1), (128, 10), (32, 3), (8, 1), (8, 1)][h]
                    gap = w7 * g - f * 7 * s
                    smallest = min(smallest, gap)
                    assert gap > 0
                    byh[h] += 1
                    dist[h] = min(dist[h] or gap, gap)
    if level < t + nozero:
        y = unit
        while y <= 32:
            extra = 3 if not level and nozero else 2
            price(t, nozero, level + 1, y, seen + s * y // 2, R + s * extra // (4 * y), bound)
            y *= 2


for k, missing in product(range(9), [0, 1]):
    price(k, missing)
# First four prefixes and the final one, a weaker test than imposing all shorter prefixes.
assert touched == 17856
print("lists, survivors, edge", touched, retained, large)
print("retained by dimension", byh, "minimum gaps scaled by 7*s*denominator", dist)


def squares():
    # Bound a from below on four iterations in decimal units.
    # e + max(0,16-mass) is at most 1/200+1/(4a).
    S = 10**6
    a = 3998000
    assert a <= S * 3199 // 800
    for _ in range(4):
        e = S // 200 + (S * S + 4 * a - 1) // (4 * a)
        d = S // 10 - e
        a = 16 * S - e - d - (S * S + 4 * d - 1) // (4 * d)
        print("a lower", a, "e upper", e)
    assert e <= S // 40
    # Use intervals [i/S,(i+1)/S] and the weaker right-hand bounds.
    # A>=13.975-d, q<=1/(4d), p belongs to the two stated ranges.
    S = 20000
    left = []
    right = []
    for i in range(3 * S // 40, S // 2):
        A = 559 * S // 40 - (i + 1)
        q = (S * S + 4 * i - 1) // (4 * i)
        assert 4 * A >= 9 * q
        left.append(20 * A - 5 * q - 256 * S)
        loss = max(A // 3, A - (2 * S * S + i - 1) // i)
        right.append(7 * loss - 32 * (i + 1) - 32 * 31 * S // 40)
    print("first cut minimum margins over denominator", 32 * S, min(left), min(right))
    assert min(left) > 0 and min(right) > 0
    # Last cut. Enumerate the actual integral root counts including h=3, p<7/32.
    tests = 0
    for h in [1, 2, 3]:
        n = 512 >> h
        for a in range([0, 56, 24, 2][h], 15 * n // 32 + 1, 2):
            tests += 1
            if h == 2 and 32 * a < 7 * n:
                # With at least two twelves, all other terms zero, twelve or sixteen.
                assert {
                    sum(t)
                    for t in product((0, 12, 16), repeat=4)
                    if t.count(12) >= 2 and sum(t) < 28
                } == {24}
                assert 10 * 139 - 8 * 10 > 128 * 10
            elif h == 3 and 32 * a < 7 * n:
                # The even part has mass at least 11.8.
                assert (n - a) * 118 > 8 * 10 * n
            else:
                # Treat all mass except guaranteed even mass as charged at the
                # lower of 1-p, 4p/3 on the even half.
                assert 3 * (n - a) * 619 * a - max(0, 3 * n - 7 * a) * (63 * n) > 8 * 40 * 3 * n * a
    print("last cut root counts", tests)


squares()


def components():
    # List the root systems of rank at most eight built out of
    # components that pass the clique test at each threshold.
    for h in (2, 3):
        lists = []
        types = [("A1", 1, 2, 2), ("A2", 2, 6, 3)]
        if h == 2:
            types += [("A3", 3, 12, 4), ("A4", 4, 20, 5), ("D4", 4, 24, 4), ("D5", 5, 40, 4)]

        def grow(prefix, rank, roots, det, start):
            if rank > 8:
                return
            lists.append((prefix, rank, roots, det))
            for j in range(start, len(types)):
                name, a, num, d = types[j]
                grow(prefix + name, rank + a, roots + num, det * d, j)

        grow("", 0, 0, 1, 0)
        feasible = []
        for m in range(h + 1):
            for a in range(1 << m):
                if m == 3 and a == 1:
                    continue
                n = (256 + 32 * a) // (1 << m) - 16
                for diagram, j, count, det in lists:
                    if count != n:
                        continue
                    if j == 8:
                        if det % 4**m:
                            continue
                        index = det // 4**m
                        if isqrt(index) ** 2 != index:
                            continue
                    if h == 3 and a == 0 and "A2" in diagram:
                        continue
                    feasible.append((diagram, j, n, det, m, a))
        print("E8 factor", h, feasible)
        assert feasible == (
            [("D4D4", 8, 48, 16, 2, 0)] if h == 2 else [("A1" * 8, 8, 16, 256, 3, 0)]
        )


components()
