"""A shorter test requiring only the six intervals, for a bound affine in pair and triangle counts."""

from fractions import Fraction as Q
from math import comb
from itertools import product
from patterns import shapes

if not __debug__:
    raise RuntimeError("Enable assertions")
shapes()
g = Q(".0024")
D = (Q(".00476") ** 2 + 4 * (2 * Q(".34883")) ** 2 + 11 * Q(".00876") ** 2) / 2
assert D < 1 - g
size = 2**15 // sum(comb(15, i) for i in range(3))
assert size == 270
print("First interval", size)

s = Q(".389")
low = Q(".43")
high = Q(".791")
assert low * Q("1.415") * Q("1.00002") < Q(".61047")
assert high * Q("1.414") > Q("1.11741")
for a, b in product([low, high], repeat=2):
    k = Q(".5001") - a * b
    assert k <= 0 or k * k < s * s * (1 - a * a) * (1 - b * b)
print("Projection cap", s)


def F(t):
    return (t - s) * (t + 1) * (t + Q(".406")) ** 2 * (t + Q(".01")) ** 2


def values(t):
    P = [Q(1), t]
    for j in range(1, 6):
        P.append(((2 * j + 13) * t * P[-1] - j * P[-2]) / (j + 13))
    return P + [F(t)]


A = [values(Q(t)) for t in range(7)]
for i in range(7):
    m = A[i][i]
    A[i] = [x / m for x in A[i]]
    for j in range(7):
        if j == i:
            continue
        z = A[j][i]
        A[j] = [x - z * y for x, y in zip(A[j], A[i])]
c = [row[-1] for row in A]
assert min(c) > 0 and sum(c) == F(Q(1))
print("Coefficients", *map(str, c))
cap = F(Q(1)) / c[0]
print("Other intervals", cap, cap.numerator // cap.denominator)
assert cap < 1200
assert 30 + 270 + 1200 == 1500
# For b <= H + (n-7300)^2/100.
assert 5500**2 * 100 < 4 * 60 * 7300 * (7300 - 5500)
print("PASS incidence comparisons")
