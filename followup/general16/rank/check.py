"""Exact comparisons in the affine dependency estimate."""

from fractions import Fraction as Q

E = Q(1, 100)
T = Q(8, 5)


def quadratic(x):
    return Q(1, 2) - Q(7, 15) * (1 - x + E) / (1 - E**2 / T)


assert 16 * Q(".0037") - Q(".0595") < 0
assert quadratic(Q(".0037")) > Q(".0285") == 16 * Q(".0055") - Q(".0595")
L = Q(".989875")
H = Q("1.0045")
eta = Q(".004525")
s = Q(".00005")
assert L <= 1 - Q(".0101") - E**2 / 4
assert H >= 1 - Q(".0055") + E
assert eta >= E - Q(".0055") + E**2 / 4
assert s >= E**2 / 4
c = eta / L
assert 1 - 15 * c > 0 and 30 * (1 - c) / (1 - 15 * c) < 33
assert 1 - L / (2 * H + 62 * eta) < Q(".57")
print("Cosine bound", c, "real size bound", 30 * (1 - c) / (1 - 15 * c))
y = Q(".57") * E**2
t = Q(".007625")


def rate(d):
    return 16 * d - Q(".0595")


def gap(d):
    return 1 - rate(d) * (32 - 16 * (d - s) ** 2 / y)


def slope(d):
    return -16 * (32 - 16 * (d - s) ** 2 / y) + rate(d) * 32 * (d - s) / y


x = Q(".0075")
assert rate(t) == Q(1, 16) and (t - s) ** 2 > y
assert rate(Q(".0055")) > 0 and Q(".0055") > s
assert gap(x) > Q(".006") and -10 < slope(x) < 0
assert Q(".006") - 10 * (t - x) > 0
print("Tangent data", gap(x), slope(x))
z = Q(".0101")
assert Q(1, 64) + Q(3, 4) * z < quadratic(z)
assert quadratic(1) - quadratic(0) < Q(3, 4)
for n, q in [(3, 3), (4, 4), (4, 8), (4, 15), (15, 2), (15, 3)]:
    assert Q(1 - q, n + 1) + q * z < 0
    assert 4 * (q - 1) >= 256 * q**2 * E**2
print("All comparisons passed")
