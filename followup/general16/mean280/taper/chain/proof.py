"""Verify the recursion by exact polynomial operations and Sturm counts."""

from polynomials import *
from flint import fmpq as R, fmpq_poly as P


def q(x):
    return R(x.numerator, x.denominator)


def convert(p):
    return P([q(x) for x in p.all_coeffs()[::-1]])


def basis(d, m):
    Z = [P([1]), x]
    for j in range(1, m):
        Z.append(((2 * j + d - 2) * x * Z[-1] - j * Z[-2]) / (j + d - 2))
    return Z[: m + 1]


def harmonic(d, f):
    Z = basis(d, f.degree())
    b = []
    while Z:
        z = Z.pop()
        b.append(f[z.degree()] / z[z.degree()])
        f -= b[-1] * z
    assert not f and min(b) >= 0 and b[-1] > 0
    return b[::-1]


def negative(f, l, r):
    assert f(l) < 0 and f(r) < 0
    chain = [f, f.derivative()]
    while chain[-1]:
        chain.append(-(chain[-2] % chain[-1]))

    def changes(t):
        values = [p(t) > 0 for p in chain if p(t)]
        return sum(a != b for a, b in zip(values, values[1:]))

    assert changes(l) == changes(r)


def product_test(d, a, b):
    if d == 11:
        assert b + a < 1 and (b + a) * q(H[d]) < q(T[d])
        return (b + a) * q(H[d])
    m = d - 1
    line = q(H[m]) - (q(H[m]) - q(T[m])) * x
    if m in ncap:
        z = (ncap[m] - q(H[m])) / (ncap[m] + q(T[m]) - q(H[m]))
        assert 0 < z < 1
        pieces = [(0, z, line), (z, 1, ncap[m] * (1 - x))]
    else:
        pieces = [(0, 1, line)]
    worst = R(0)
    for l, r, rate in pieces:
        p = (a + b * x) * rate
        candidates = [l, r]
        if p[2] < 0:
            z = -p[1] / (2 * p[2])
            if l < z < r:
                candidates.append(z)
        worst = max(worst, *(p(t) for t in candidates))
    assert worst < q(T[d]), (d, worst)
    return worst


def ceil6(x):
    return str((-((-(10**6) * x).floor()))) + " e-6"


def build(d):
    # The polynomial expressions are evaluated in sympy and then converted
    # to flint. The top polynomial is built directly from the recurrence.
    import sympy as sp

    y = sp.Symbol("y")
    pieces = [("f", lower)] if d < 16 else []
    if d in ncap:
        pieces.append(("n", support))
    return {k: convert(sp.Poly(f(d, y), y, domain="QQ")) for k, f in pieces}


x = P([0, 1])


def check(d):
    s0 = q(s(d))
    c0 = q(c(d))
    assert 0 < s0 < c0 < 1 and c0 * c0 < s0
    if d > 11:
        assert s0 / (1 + s0) == q(s(d - 1))
    data = build(d)
    if d in ncap:
        f = data["n"]
        value = f(1) / harmonic(d, f)[0]
        print("Support", d, value, "<", ncap[d])
        assert value < ncap[d]
        # Negativity away from roots follows from the factorization.
        assert f(c0) == 0
    if d == 16:
        f = sum(v * z for v, z in zip(ROOT, basis(16, 13), strict=True))
        negative(f, -1, s0)
    else:
        f = data["f"]
        assert f(s0) == 0
    g = f / harmonic(d, f)[0]
    assert g(1) <= q(H[d])
    # Convexity above s by signs of coefficients after translation.
    assert min(g(x + s0).coeffs()[1:]) >= 0
    a = 2 * g((c0 + s0) / 2)
    b = g(c0) - a
    assert a > 0 and b > 0
    worst = product_test(d, a, b)
    print("Dimension", d, "ratio", g(1), "T upper", ceil6(worst), "vs", T[d])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for d in range(11, 17):
        check(d)
    print("PASS")
