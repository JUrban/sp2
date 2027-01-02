"""Scalar arithmetic for elastic.tex. No floating point or search."""

from fractions import Fraction as Q

N = 4320
lam = Q(128, 45)
tail = Q(134, 10**6)
lower = Q(37, 10000)

# D_16 frame estimate, completing a square
assert Q(16, 260 - 256) <= 6
assert Q(480, 4 * 260) == Q(6, 13)
print("direction coefficient", Q(6, 13))
# Values at the left endpoint and slope after gradient correction
assert Q(14, 100000) - tail == Q(6, 10**6)
slope = lower - Q(15, 4) * tail - 3 * Q(N, 3072**2) * Q(13, 6)
assert slope > Q(2, 10000)
print("slope at least", slope)
# Affine cancellation
assert lam * Q(2 * 1080, 6144) == 1
assert lam * Q(1080, 6144) == Q(1, 2)
assert Q(N * 16, 16 * 18) == 240
assert Q(2 * 15 * N, 16 * 18) == 450
U = lam * (240 * lower - 450 * tail) / 2
print("coefficients after determinant and affine corrections", U - Q(1, 2), 2 * U - 1)
assert U - Q(1, 2) > Q(2, 3) and 2 * U - 1 > Q(4, 3)
assert 1 - lam / 3 == Q(7, 135)
print("coefficient for amplitude variance", 1 - lam / 3)
print("OK")
