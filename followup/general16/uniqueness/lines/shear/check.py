"""Small algebra checks in the triangle-profile proof. No case search."""

from fractions import Fraction as Q
from math import comb


def weight(w):
    count, remainder = divmod(
        2 * comb(16, w) + 30 * (-1) ** (w // 2) * comb(8, w // 2), 32
    )
    assert w % 2 == remainder == 0
    return count


assert weight(4) == 140 and weight(6) == 448 and weight(8) == 870
n4 = 32 + 16 * weight(4) + 2048
n6 = 64 * weight(6) + 16 * 2048
n8 = 480 + 32 * 12 * weight(4) + 256 * weight(8) + comb(16, 2) * 2048
assert (n4, n6, n8) == (4320, 61440, 522720)
print("shell sizes", n4, n6, n8)
c0, c1, c2, c4 = (1710, 1024, 280, 1)
assert c0 + 2 * (c1 + c2 + c4) == n4
m = Q(1)
for j in range(1, 4):
    m *= Q(16 * (2 * j - 1), 16 + 2 * j - 2)
    assert 2 * (c1 + c2 * 2 ** (2 * j) + c4 * 4 ** (2 * j)) == m * n4
mean = Q(n4 * c0, n8)
print("mean at eight", mean)
assert mean == Q(1710, 121)
m2, m4, m6 = Q(1, 4), Q(1, 6), Q(1, 6)
margin = m6 - Q(5, 4) * m4 + Q(17, 64) * m2 - Q(1, 64)
assert margin == Q(7, 768)
print("direction polynomial mean", margin)
