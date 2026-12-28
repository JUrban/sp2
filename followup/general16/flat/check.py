"""Exact comparisons in the weighted trace estimate."""

from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Enable assertions")


def cubic(m, pmax, u):
    k = m - 16
    assert 1 + k - u >= Q(15, 2)
    assert 6 - 6 * (pmax + k - u) / 225 > 0

    def gap(p):
        return p**3 + k - (p + k - u) ** 3 / 225

    upper = max(gap(Q(1)), gap(pmax))
    assert upper < 0
    print(m, "p through", pmax, "loss", u, "upper", upper)


a = Q(".025")
t = Q(".0252")
d = 2 - 2 * t
delta = a * a / (2 * d)
assert d > Q("1.94")
assert (a + t + delta) / (1 - delta) < Q(".051")
c = Q(".051")
cubic(35, 1 + 35 * c / (1 - c), Q(0))
for m in range(31, 35):
    cost = Q(".016") * (m - 30)
    assert (1 / Q(".04") + 1 / (2 * d)) * a * a * (m - 30) < cost
    for b in (t, Q(".01")):
        upper = 1 + b * m + Q(".041") * (m - 30)
        cubic(m, upper, cost + (m * b if b < t else 0))
print("Weighted negative D bound passed")

for a, K in [(Q(".016"), Q("23.3")), (Q(".025"), Q("21.8"))]:
    h = 1 + a
    delta = a * a / 4
    kappa = 1 - (1 - delta) / (2 * h + 28 * (a + delta))
    assert kappa * (1 + a / 4) * K < 14
    assert (a + delta) / (1 - delta) < t
    assert K / (900 * a) > Q(7, 30)
    assert (30 - K * Q(".026") / a) < 16
    print("Positive D through width", a, "slope", K)
print("PASS")
