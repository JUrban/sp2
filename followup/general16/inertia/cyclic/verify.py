"""Exact checks for the cyclic Gaussian in sixteen dimensions. Run with Python and SymPy."""

import sympy as sp

if not __debug__:
    raise RuntimeError("Run without -O")

x, y, m, h, n, j = sp.symbols("x y m h n j")
p = 4 * m**2 + (x - y) ** 2
b = 8 * m**2 - p
f = (x + y) ** 2
g = 16 * m**3 - 3 * m * p
rows = [m, b, m * p, m * f, b * p, b * f, m * g]
witness = sum(q * v for q, v in zip([6920, -48, 140, 24, -2, 2, 9], rows, strict=True))
N = 2 * n + j


def e(u):
    return 4 * u * (u + j + 7)


def lower(t, k):
    return sp.prod(t - i for i in range(k))


def reduce_h(A):
    return sp.rem(sp.expand(A), h * h + h - sp.Rational(1, 12), h)


def blocks(P):
    """Normal polynomial and its diagonal and next entry, with a square root removed."""
    deriv = sp.expand(P)
    res = 0
    i = 0
    while deriv != 0:
        res += (-h) ** i / sp.factorial(i) * deriv
        deriv = sp.expand(
            4 * m * sp.diff(deriv, x, y)
            + 2 * x * sp.diff(deriv, x, m)
            + 2 * y * sp.diff(deriv, y, m)
            + 16 * sp.diff(deriv, m)
            + m * sp.diff(deriv, m, 2)
        )
        i += 1
        assert i <= 5
    assert sp.expand(res - res.subs({x: y, y: x}, simultaneous=True)) == 0
    D = O = 0
    for (a, c, k), q in sp.Poly(res, x, y, m).terms():
        if c < a:
            continue
        r = q * sp.prod(e(n - i) for i in range(a)) * lower(N - 2 * a, k)
        if c == a:
            D += r
        else:
            assert c - a == 2
            O += r
    return reduce_h(D), reduce_h(O)


lo, hi = map(lambda z: sp.Rational(z, 10**9), (77350269, 77350270))
assert 0 < lo and lo**2 + lo < sp.Rational(1, 12) < hi**2 + hi


def positive(P):
    a = sp.Poly(P, n, j)
    assert a
    for z in a.coeffs():
        assert sp.degree(z, h) <= 1
        assert z.subs(h, lo) > 0 and z.subs(h, hi) > 0
    return len(a.coeffs())


def certificate():
    D, O = blocks(witness)
    D = D - 10 - N**4 / sp.Integer(50)
    S = reduce_h(e(n + 1) * e(n + 2) * O**2)
    T = D.subs(n, n + 2)
    splits = [(9, 10), (3, 40), (1, 8), (1, 4)]
    for i in range(7):
        a, b = splits[i // 2]
        G = reduce_h(a * D * T - b * S)
        if i == 6:
            print("n >= 6", positive(D.subs(n, n + 6)), positive(G.subs(n, n + 6)))
        else:
            count = 0
            for k in range(4):
                subs = {j: j + 3 if k == 3 else k, n: i}
                U = D.subs(subs)
                H = G.subs(subs)
                if i == k == 0:
                    U += 20000
                    H += 20000 * a * T.subs(subs)
                count += positive(U) + positive(H)
            print("n =", i, count)


def separation():
    terms = [blocks(P) for P in rows[:4]]

    def ray(i, k, r):
        return [
            reduce_h(
                (D + 2 * r * O + r * r * D.subs(n, n + 2) / (e(n + 1) * e(n + 2))).subs(
                    {n: k, j: i}
                )
            )
            for D, O in terms
        ]

    rays = sp.Matrix([ray(1, 0, 0), ray(1, 0, 16), ray(3, 0, -20), ray(3, 0, 0), ray(1, 1, -21)])
    minors = [
        reduce_h(
            (-1) ** i
            * rays.extract([k for k in range(5) if i != k], range(4)).det(method="berkowitz")
        )
        for i in range(5)
    ]
    if minors[0].subs(h, lo) < 0:
        minors = [-m for m in minors]
    for v in minors:
        positive(v)
    print("five signed minors of one strict sign")


if __name__ == "__main__":
    certificate()
    separation()
    print("passed")
