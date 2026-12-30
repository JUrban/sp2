"""Rational comparisons for the joint endpoint of radial width and angular slack."""

from sympy import symbols, Poly, Rational as Q, expand

x, y, j, m = symbols("x y j m")
g = s = Q(1, 15)
U, a, b, c = Q(15, 14), Q(13, 14), Q(8, 15), Q(4, 5)
rho = Q(13, 30) - (2 * U - 1 + g) / (4 * a)
f0 = s * (1 - b * b)
lam = b * b - 2 * s * b + Q(3, 17)
eta = g / U * (s + b + g / U) ** 2
k = 2 * U * c
P0 = (
    f0 * m * (m - 46) + k * (m * (s + b * b) - (1 + b) ** 2) - k * k / 4 * (1 - s + 4 * b * b / lam)
)
P = P0 + (46 * f0 - eta * m) * j
beta = g * m - 2 + g * g * j / 4
Z = m * (m - 30) / 15 + (4 - g * (1 + s) * m) * j - Q(24, 1000) * j * j


def eliminate(alpha):
    return expand(Z * (U * rho * (m - 2) - alpha) - Q(3, 5) * (beta * j * (m - 2) + 2 * m * alpha))


def simplex(v, d):
    result = 0
    for (i, l), coef in Poly(v, m, j).terms():
        result += (
            coef
            * (30 * (1 + x + y) + Q(15, 2) * x) ** i
            * (d * y) ** l
            * (1 + x + y) ** (4 - i - l)
        )
    return Poly(result, x, y)


def rect(v):
    r, t = symbols("r t")
    p = Poly(expand(v.subs(m, 30 - 2 * j * r / 3).subs(j, 16 * t)), r, t)
    return Poly(
        sum(a * x**i * (1 + x) ** (4 - i) * y**l * (1 + y) ** (4 - l) for (i, l), a in p.terms()),
        x,
        y,
    )


def verify():
    assert rho == Q(7, 65)
    assert g**2 * ((1+g)*13**2 + 13) < a
    assert rho > (g/2)*13/(U*11)
    assert (1 - g) / U**2 > c and 2 * a > (1 + g) ** 2
    for v in (a, 2):
        assert (8 * v - 4) ** 2 * a > 9 * (1 + g) ** 2 * v**3
    assert 0 < eta < f0
    assert P0.subs(m, Q(75, 2)) > Q(1, 2)
    assert 46 * f0 > Q(75, 2) * eta
    A, B, C = Poly(expand(P.subs(j, Q(8, 5) * (Q(75, 2) - m))), m).all_coeffs()
    assert A > 0 and C - B**2 / (4 * A) > Q(47, 100)
    assert g * 28 - 2 + g * g * 28 / 4 + g * 13 / 11 < 0
    assert rho - (g * Q(75, 2) - 2 + g * g * Q(75, 2) / 4 + g * Q(75, 2) / 2) / (U * 26) > 0

    # Chord lower bound for (sqrt(u)+sqrt(2-u))/2 and lower bound on its mean.
    assert 2 * Q(707, 1000) ** 2 < 1
    v = 2 * (Q(707, 1000) + Q(272, 1000) * U)
    assert v * v > 2 and (v * v - 2) ** 2 < 4 * U * a
    assert Q(707, 1000) + Q(272, 1000) * (1 - g - Q(1, 28)) > Q(95, 100)
    assert 2 < (16 * Q(9, 100)) ** 2
    assert (1 - Q(9, 100)) ** 2 * U < a
    assert U < Q(26, 25) ** 2
    # Positive term estimates for the second cubic.
    h = s * U / 2 + (1 + s) * U * U / (4 * a)
    l = r = 0
    for w, d in [(Q(80, 27), 2), (Q(8, 3), 1)]:
        p = 2 * w * Q(9, 100)
        t = d * g
        e = 4 * (w * Q(19, 20) ** 2 - d)
        assert e > 0
        h += p * p / e
        l += 2 * p * t / e
        r += t * t / e
    assert h < Q(52, 100) and l < Q(7, 100) and r < Q(8, 1000)
    assert Q(7, 100) ** 2 < 4 * Q(8, 100) * Q(16, 1000)
    print("Cubic error coefficients below 0.52, 0.07, 0.008")
    v = eliminate(g * j / 2 + beta)
    assert Poly(v, m, j).total_degree() <= 4
    z = simplex(v, 12) * Poly((1 + x + y) ** 2, x, y)
    assert z.total_degree() == 6 and z.nth(0, 0) == 0 and len(z.terms()) == 27
    assert min(z.coeffs()) > 0
    print("Simplex", len(z.terms()), "positive coefficients, minimum", min(z.coeffs()))
    for alpha in [g * j / 2, g * j / 2 + beta]:
        v = eliminate(alpha)
        assert Poly(v, m, j).total_degree() <= 4
        z = rect(v)
        assert z.degree(x) == z.degree(y) == 4
        assert len(z.terms()) == 20 and all(z.nth(i, 0) == 0 for i in range(5))
        assert min(z.coeffs()) > 0
        print("Rectangle", len(z.terms()), "positive coefficients, minimum", min(z.coeffs()))
    # 28 < m < 30, j < 1.5*(30-m)
    t = Q(68, 1000)
    for delta in [0, Q(10, 9)]:
        assert g / U * (Q(14, 13) - Q(39, 40) * delta) < t * (1 - Q(9, 10) * delta)
    J = Q(5, 3)
    assert rho - g * J / (2 * U * 26) > Q(105, 1000)
    assert 1 - g * J / (2 * 26) > Q(99, 100)
    assert t < Q(105, 1000) * Q(65, 100)
    assert t < Q(99, 100) * Q(7, 100)
    assert t * Q(3, 2) * Q(5, 18) < Q(17, 100) ** 2
    assert ((Q(65, 100) + U * Q(7, 100)) * Q(3, 2) + 30 * Q(1, 14)) / (26 * U) < Q(12, 100)
    w = Q(12, 100) * Q(10, 9)
    assert 1 + w / 28 < Q(1005, 1000)
    assert (Q(6, 5) - Q(1005, 1000)) ** 2 * 28**2 > 30 * Q(65, 100) * Q(6, 5)
    assert Q(1005, 1000) / (2 * a) < Q(55, 100)
    assert g * g / 2 * (30 + Q(6, 5) * J) * Q(6, 5) + w * w / 28 * Q(6, 5) < Q(87, 1000)
    r = Q(76, 100)
    assert 2 * r**2 - 1 > s + g / U and 2 * r / (1 - r) < Q(634, 100)
    assert Q(8, 5) * Q(55, 100) < Q(84, 10) * Q(105, 1000)
    assert Q(84, 10) * 2 * g / U > 1
    assert Q(8, 3) * Q(87, 1000) + Q(84, 10) * t < 1 - Q(17, 100)
    assert Q(84, 10) * t * Q(9, 10) > s
    print("Matching contradiction at all remaining masses")


if __name__ == "__main__":
    if not __debug__:
        raise ArithmeticError
    verify()
