"""Independent integral with a different mesh and cumulative counts."""

from math import isqrt

if not __debug__:
    raise ValueError("Enable assertions")
assert 18 * 50 * 160**8 < 1048 * 157**8
assert 18**2 * 4**66 > 4**16 * 3**66
assert 18**2 * 4**55 * 20**11 < 4**16 * 19**11 * 3**55
grid = 401
scale = 800
# Take an upper bound .951 rather than .95 for the first shrinking squared side.
sides = [(951 * 3**k, 1000 * 4**k) for k in reversed(range(11))] + [(1, 1)] * 5
upper = 157 * scale // 40
# below[t] counts choices with total upper cost <= t.
below = [1] * (upper + 1)
for num, den in sides:
    end = (scale * num + den - 1) // den
    ranks = [min(grid, isqrt(j * den * grid**2 // (scale * num))) for j in range(end + 1)]
    assert ranks[-1] == grid and ranks[0] == 0
    buckets = [(j, k - h) for j, (h, k) in enumerate(zip(ranks, ranks[1:]), 1) if k > h]
    below = [sum(n * below[t - j] for j, n in buckets if j <= t) for t in range(upper + 1)]
num, den = below[upper], grid**16
print(num, "/", den)
print("volume lower bound in millionths", 18 * num * 10**6 // den)
assert 9 * num > 8 * den
