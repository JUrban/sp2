"""Rational comparisons for the near-orthoplex proof. No floating point input."""

from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")

eps = Q(".00004")
D = Q(".000081")
h = Q(".000015")
r = Q("1.00002")
R = Q("1.415")
m = Q("1.414")
c = Q(".00017")
assert r**2 >= 1 + eps and m**2 < 2 - 2 * D and 2 + 2 * D < R**2
assert 2 * eps + 2 * h * h < D and eps / (2 * m) < h
assert 2 * eps + 2 * h * h + D < (1 - D - 2 * h * h) * c
assert (1 - D) ** 2 < 1 - D - 2 * h * h and (1 + D) ** 2 > 1 + D + 2 * eps
print("Common-neighbor projections passed")

p = Q("1.0052")
b = Q(".010")
f = Q(".021")
assert 1 + 30 * c / (1 - c) < p
variance = (p - 1) ** 2 * (p + 2)
assert variance < b * b
assert (1 - c) * (2 - b) > Q("1.98")
assert (p * p - 1) ** 2 + (2 + b) ** 2 * variance < f * f
assert 1 - f - f * f / (1 - f) > Q(".989") ** 2
assert 2 + 2 * (c - (1 - c) * Q(".989")) < Q(".16") ** 2
assert 2 * Q(".989") ** 2 > 1 + f
L = list(map(Q, (".16", ".10", ".04", ".008", ".0016", ".00131")))
for a, l in zip(L, L[1:]):
    assert a**4 / 2 + 28 * (2 * c + a * a) ** 2 < Q("1.98") * l * l
print("Frame bounds and pairing", *(str(t) for t in L))
L = L[-1]
g = Q(".0024")
assert 14 * c + 15 * L * L / 4 < g
err = Q(".00054")
assert h + (D + L / 2) / m < err
assert 2 * eps + 2 * r * err < Q(".0012")
assert R * err < Q(".001")
assert 2 * eps + 2 * (g + D) * r * r < Q(".006")
assert D + (g + D) * R * R / 2 < Q(".003")
assert 2 + r * R < Q("3.42") and 2 + R * R / 2 < Q("3.1")
assert Q(".0012") * 10000 == 12 and 4 * err < 1
print("Two scalar error budgets passed")

d = Q(".00015")
assert D / 2 + R * h + h * h + D * (2 + D) / 2 < d
low = Q(".4995")
high = Q(".5001")
assert (1 - 3 * c - L * L) / 2 - d > low * r * r
assert Q(".5") + eps < high
opp = Q(".00016")
assert L * L / 4 + d < opp
assert high < Q(".6")
assert 1 - D - eps / 2 > Q(".9998") * r
assert 1 + eps - low * low < Q(".867") ** 2
assert 2 + 2 * D - Q(".9998") ** 2 < Q("1.001") ** 2
assert low * Q(".9998") - Q(".867") * Q("1.001") > Q("-.45")
s = Q(".3345")
assert (high - low**2) / (1 - high**2) < s
assert (-opp - high**2) / (1 - high**2) > Q("-.335")
assert (opp - low**2) / (1 - low**2) < Q("-.331")
print("Angular comparisons passed")


def zonal(t):
    # Dimension 15, normalized at one.
    a = [Q(1), t]
    for j in range(1, 5):
        a.append(((2 * j + 13) * t * a[-1] - j * a[-2]) / (j + 13))
    return a


def poly(t):
    return (t - s) * (t + Q(".73")) ** 2 * (t + Q(".03")) ** 2


# Six exact values determine a polynomial of degree at most five.
rows = [zonal(Q(t)) + [poly(Q(t))] for t in range(6)]
for i in range(6):
    p = rows[i][i]
    rows[i] = [x / p for x in rows[i]]
    for j in range(6):
        if i != j:
            rows[j] = [x - rows[j][i] * y for x, y in zip(rows[j], rows[i])]
coef = [v[-1] for v in rows]
assert min(coef) > 0 and sum(coef) == poly(Q(1))
cost = (s + Q(".331")) * Q(".395") ** 2 * Q(".301") ** 2
bound = poly(Q(1)) ** 2 / (112 * coef[0] * cost)
assert bound < 2000
print("Zonal coefficients", *map(str, coef))
print("Upper bound for multiplicity", bound)

assert (1 + eps + 2 + 2 * D - 1) / 2 < Q("1.001")
assert 30 * Q(".45") - (30 * err) ** 2 / 60 > 9 * Q("1.451")
print("Incidence estimate passed")
