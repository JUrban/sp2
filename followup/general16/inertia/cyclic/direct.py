"""Independent polynomial audit using the two vector Laplacians in physical space."""

import sympy as sp

import verify

if not __debug__:
    raise RuntimeError("Run without -O")

s, t, c, u = sp.symbols("s t c u")
r = sp.sqrt(3)
q = 2 - r
h = 1 / r - sp.Rational(1, 2)
X, Y, M = verify.x, verify.y, verify.m


def expect(B, v, w):
    """Gaussian expectation with covariance (vI,wI;wI,vI), evaluated at the mean."""
    B = sp.expand(B)
    out = B
    for i in range(1, 6):
        diag = (
            4 * s * B.diff(s, 2)
            + 4 * t * B.diff(t, 2)
            + 32 * (B.diff(s) + B.diff(t))
            + 4 * c * (B.diff(s, c) + B.diff(t, c))
            + (s + t) * B.diff(c, 2)
        )
        cross = (
            4 * c * B.diff(s, t)
            + 2 * s * B.diff(s, c)
            + 2 * t * B.diff(t, c)
            + c * B.diff(c, 2)
            + 16 * B.diff(c)
        )
        B = sp.expand((v * diag / 2 + w * cross) / i)
        out += B
    assert B == 0
    return sp.expand(out)


def polynomial():
    # alpha=1/4, the general case follows by changing both length units.
    T = s + t - c
    U = 4 * c - s - t
    D = s * t - c * c
    m = U / 12
    b = 8 * m * m - (T * T - 3 * D) / 9
    g = 16 * m**3 - m * (T * T - 3 * D) / 3
    R = (
        6920 * m
        - 48 * b
        + 140 * m * (T * T - 3 * D) / 9
        + 24 * m * T * T / 9
        + 2 * b * D / 3
        + 9 * m * g
    )
    return expect(R, -2 / r, -1 / r)


def test():
    P = polynomial()
    F = P.subs(c, (s + t - u) / 2)
    assert sp.expand(F - F.xreplace({s: t, t: s})) == 0
    assert sp.expand(F + F.xreplace({s: t, t: u, u: s}) + F.xreplace({s: u, t: s, u: t})) == 0
    normal = expect(P, 1, q)
    z = sp.expand(
        normal.subs(
            {s: (2 + r) * X + q * Y + 2 * M, t: (2 + r) * Y + q * X + 2 * M, c: X + Y + 4 * M}
        )
    )
    assert sp.Poly(z, X, Y, M).total_degree() == 4
    expected = [
        1175040 * h**4 - 2608128 * h**3 - 55296 * h**2 - 110720 * h,
        -293760 * h**3 + 489024 * h**2 + 6912 * h + 6920,
        22160 * h**2 - 29312 * h - 192,
        560 - 584 * h,
        4,
    ]
    T = sum(b * M**i for i, b in enumerate(expected))
    T += X * Y * (31960 * h * h + 4640 * h - 96 + M * (-3196 * h - 232) + 70 * M * M + 16 * X * Y)
    T += (X * X + Y * Y) * (
        48 - 3280 * h - 8940 * h * h + M * (164 + 894 * h) - 19 * M * M - 8 * X * Y
    )
    assert sp.expand(T - z) == 0
    assert sp.expand(expected[0] + 10000) < 0
    print("Physical polynomial is cyclic and symmetric. Normal symbol agrees in all terms.")
    assert (
        sp.expand(
            verify.blocks(verify.witness)[0].subs({verify.n: 0, verify.j: 0, verify.h: h})
            - expected[0]
        )
        == 0
    )
    print("Ground entry agrees and lies below -10000.")


if __name__ == "__main__":
    test()
