"""Polynomial sign proofs by exact translation and Arb Bernstein subdivision."""

from math import comb

from flint import arb, arb_poly, fmpq as Q, fmpq_poly as Poly


def positive_interval(polynomial, left, right):
    """Prove strict positivity on a closed interval with de Casteljau subdivision."""
    assert left < right
    degree = polynomial.degree()
    power = arb_poly(polynomial)(arb_poly([arb(left), arb(right - left)]))
    coefficients = [
        sum((arb(Q(comb(i, j), comb(degree, j))) * power[j] for j in range(i + 1)), arb(0))
        for i in range(degree + 1)
    ]
    stack = [(coefficients, 0)]
    accepted = 0
    while stack:
        values, depth = stack.pop()
        assert values[0] > 0 and values[-1] > 0, (depth, values[0], values[-1])
        if all(value > 0 for value in values):
            accepted += 1
            continue
        assert depth < 72, "Bernstein subdivision did not certify strict positivity"
        lower, upper = [values[0]], [values[-1]]
        while len(values) > 1:
            values = [(a + b) / 2 for a, b in zip(values, values[1:])]
            lower.append(values[0])
            upper.append(values[-1])
        stack.extend([(lower, depth + 1), (upper[::-1], depth + 1)])
    return accepted


def positive_ray(polynomial, left, tail):
    """Reduce a ray to a compact interval with a positive exact shifted tail."""
    assert polynomial(left) > 0 and polynomial.leading_coefficient() > 0
    tail = max(left + 1, Q(tail))
    for _ in range(16):
        shifted = polynomial(Poly([tail, 1]))
        if shifted[0] > 0 and min(shifted.coeffs()) >= 0:
            return positive_interval(polynomial, left, tail)
        tail *= 2
    raise AssertionError("The exact shifted polynomial did not give a positive tail")


def angular_polynomial(n, coefficients):
    """Prove the two angular conditions of the compact cyclic kernel."""
    assert coefficients[0] == 1 and min(coefficients) >= 0
    t = Poly([0, 1])
    g = [Poly([1]), t]
    for k in range(1, len(coefficients) - 1):
        g.append(((2 * k + n - 2) * t * g[-1] - k * g[-2]) / (k + n - 2))
    polynomial = sum((a * p for a, p in zip(coefficients, g)), Poly([]))
    assert polynomial(1) == sum(coefficients)
    positive_interval(-polynomial, Q(-1), Q(1, 2))
    slope = polynomial.derivative()(Poly([Q(1, 2), 1]))
    assert min(slope.coeffs()) >= 0
    return polynomial
