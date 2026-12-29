"""Exact angular estimates and coefficient arithmetic for first.tex. Needs SymPy."""

import sympy as sp

t = sp.symbols("t")
P = [sp.cancel(sp.gegenbauer(j, 7, t) / sp.binomial(13 + j, j)) for j in range(12)]
assert all(f.subs(t, 1) == 1 for f in P)


def polynomial(b, shifts, even=0):
    f = (t - b) * (t + 1) ** even * sp.prod((t + sp.Rational(i, 1000)) ** 2 for i in shifts)
    g = sp.Poly(f, t)
    a = []
    for p in P[: g.degree() + 1][::-1]:
        z = sp.Poly(p, t)
        c = g.nth(z.degree()) / z.LC()
        a.insert(0, c)
        g -= c * z
    assert g.is_zero and min(a) >= 0 and a[0] > 0
    return f / a[0]


f = polynomial(sp.Rational(1, 3), [500, 260, -35])
U = [sp.Rational(i, 4) for i in [-4, -2, -1, 0, 1, 2]]
M = sp.Matrix([[p.subs(t, u) for p in P[3:7]] for u in U])
A = sp.Matrix([1 - f.subs(t, u) for u in U])
K = [0, 1, 4, 5]
c = M[K, :].inv() * A[K, :]
assert min(c) > 0 and min(A - M * c) >= 0
price = sum(c) + f.subs(t, 1) - 1
assert 2631 < price < 2632
print("Correction", *[v.evalf(9) for v in c])
print("Outside largest", price.evalf(10))

rows = [
    (34, [653, 381, 84, -225], 0, 13106),
    (36, [619, 339, 40, -262], 0, 21773),
    (38, [572, 289, -6, -298], 1, 33877),
    (40, [706, 474, 214, -60, -334], 0, 48600),
    (41, [688, 451, 192, -79, -350], 0, 59286),
]
last = 0
score = 0
for j, (v, r, e, limit) in enumerate(rows):
    g = polynomial(1 - sp.Rational(16, v), r, e)
    val = g.subs(t, 1)
    assert val < limit
    print("Squared radius", v, "/8. Angular bound", val.evalf(10))
    # exp(-3*j/8) <= reciprocal Taylor sum.
    weight = (1 - sp.Rational(2 * j, 9)) / sum(
        sp.Rational(3 * j, 8) ** k / sp.factorial(k) for k in range(11)
    )
    score += weight * (limit - last)
    last = limit
assert score < 22774
print("Unmarked shell score", score.evalf(10))
e = sp.Rational(11, 200)
h = 16 * sp.Rational(4548, 10**5) / 3000
eta = 2 * e * (1 - 2631 * h) - e**2 * (1 + 22774 * h)
assert eta > sp.Rational(1, 50)
print("Credit", eta, eta.evalf(10))
