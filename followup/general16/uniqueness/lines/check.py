"""Rational comparisons for lines.tex. No geometric optimization."""

from fractions import Fraction as Q
from math import comb

assert __debug__
z = [[Q(1)], [Q(0), Q(1, 4)]]
for j in range(1, 6):
    z.append(
        [
            ((2 * j + 14) * a / 4 - j * b) / (j + 14)
            for a, b in zip([Q(0)] + z[-1], z[-2] + [Q(0), Q(0)], strict=True)
        ]
    )
c = [1, 12, Q(765, 11), Q(3000, 11), 680, Q(14688, 11), Q(15504, 11)]
p = [
    sum(a * v for a, v in zip(c, row))
    for row in zip(*(y + [0] * (7 - len(y)) for y in z))
]
assert p == [Q(3, 4) * x for x in [0, 12, 4, -15, -5, 3, 1]]
evaluate = lambda t: sum(a * t**i for i, a in enumerate(p))
assert evaluate(4) == 3780 and evaluate(-4) == 540
assert all(evaluate(t) == 0 for t in range(-3, 3))
print("R coefficients and endpoint values verified")
moments = [Q(1)]
for j in range(1, 4):
    moments.append(moments[-1] * 4 * (2 * j - 1) / (16 + 2 * j - 2))
a = Q("1.02")
mean = sum(
    comb(2, j) * Q(-1, 8) ** (2 - j) * (moments[j + 1] - a * a * moments[j])
    for j in range(3)
)
assert mean == Q(171, 40000)
print("Projection polynomial mean", mean)
assert Q(".995") / 8 > Q(".12")
for beta in [Q(".12"), Q(".50")]:
    sq = 1 - 2 * a * beta + Q("4.01") * beta**2
    assert sq < Q(".992") ** 2
    print("Maximum squared ratio at", beta, "is", sq)
assert 2 * 4 + 2 * 4 - Q(".1") ** 2 == Q("15.99")
assert 2 * Q("4.01") + 2 * Q("4.01") == Q("16.04")
assert Q(".1") ** 2 * Q("4.01") < Q(".5") ** 2
assert Q(24576, 5) - 4320 == Q(2976, 5)
assert all(96 > 6 * (8 + degree) for degree in [0, 2, 4, 6])
print("Radial intervals and cusp orders verified")
