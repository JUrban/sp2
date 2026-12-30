"""Exact checks for the binary and angular estimates in lifts.pdf. Python >= 3.10."""

from fractions import Fraction as Q


def add(*a):
    return [sum(r) for r in zip(*a, strict=True)]


def mul(a, x):
    return [r * x for r in a]


def shift(a):
    assert not a[-1]
    return [Q(0)] + a[:-1]


def at(a, t):
    return sum(c * t**i for i, c in enumerate(a))


one = [Q(1)] + [Q(0)] * 7
z = [one, mul(shift(one), Q(1, 4))]
for j in range(1, 7):
    z.append(mul(add(mul(shift(z[-1]), Q(2 * j + 14, 4)), mul(z[-2], -j)), Q(1, j + 14)))


def polynomial(name, roots, factor=0):
    a = one
    for t in roots:
        a = add(shift(a), mul(a, -t))
    if factor:
        a = add(shift(shift(a)), mul(a, -factor))
    coeff = [Q(0)] * 8
    b = a
    for j in reversed(range(8)):
        coeff[j] = b[j] / z[j][j]
        b = add(b, mul(z[j], -coeff[j]))
    assert not any(b) and min(coeff) >= 0
    print(name, "zonal", *coeff, "values", *(at(a, t) for t in [-4, -3, *odd, 4]))
    return a, coeff


odd = list(map(Q, ["1/2", "-3/2", "-5/2"]))
roots = [0, 1, -1, 2, -2]
P, c = polynomial("P", roots + [-4, -4])
assert at(P, 4) == 4320 * c[0] and min(c) > 0 and at(P, -3) < 0
J, b = polynomial("J", roots)
F, a = polynomial("F", roots, Q(263, 44))
assert at(F, -3) < 0 and at(F, 4) == 896 * min(-at(F, t) for t in odd)
K = add(J, mul(z[3], -2 * (b[3] - 105)), mul(z[5], -2 * b[5]))
assert b[3] >= 105
print("K values", *(at(K, t) for t in odd))
assert max(at(K, t) for t in odd) <= -Q(24, 5) and at(J, 4) == 720 and at(J, -3) < 0
R, c = polynomial("R", roots + [-3, Q(103, 39)])
D = Q(151552, 167)
lam = Q(2048, 22545)
rho = min(-at(R, t) for t in odd[:2])
assert at(R, 4) + at(R, -4) == 4320 * c[0]
assert D * rho == -2 * at(R, -4) and lam * rho == 2 * c[0]
T, c = polynomial("T", roots + [-4])
assert at(T, 4) == 4320 * c[0] and at(T, -4) == 0
for t in odd:
    L = at(T, t) - Q(7, 6) * (Q(8, 35) * b[3] * at(z[3], t) + Q(7, 4) * b[5] * at(z[5], t))
    print("simplex", t, L)
    assert L < -Q(1, 20)
for k in range(10, 17):
    assert k < sum(1 + 7 // (1 << j) for j in range(k - 8))
for s, a, e in zip(
    range(1, 9),
    [3738, 3762, 4142, 4110, 4094, 4086, 4082, 4080],
    [3933, 3612, 3450, 3368, 3327, 3307, 3297, 3291],
    strict=True,
):
    w = 2**s
    zmax = 4608 // w - 18
    B = Q(w, w - 1)
    n = e + 1
    u = n - zmax
    h = (B * u - 2304 - D) * u - lam * (4320 - n) * n
    print("s", s, "zmax", zmax, "ordinary", a, "additional cut", min(a, e), "slack", h)
    assert a == zmax + (2304 + 2 * min(896, 150 * w)) / B
    assert 2 * B * u > 2304 + 2 * D
    assert h > 90 and n > 2160
