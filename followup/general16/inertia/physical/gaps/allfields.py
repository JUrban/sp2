"""Check the profile condition over the physical ball for the new positive pair."""

from gaps import check
from ripple import R, Q, ball, ctx, coefficients, costs, limit, low, high
from waves import r, gamma, q, delta, entries, integral, radialpoly, Poly, field, common


def estimate():
    band, fine = costs(coefficients(low))
    ctx.prec = 1050
    p, _, Q0 = radialpoly()
    U = Poly(entries()[0])
    rr, g = ball(r), ball(gamma)
    rho = ball(check.RHO)
    b = rho / rr
    v = b * field("R")(0)
    assert v > 6700
    # Compare both spherical functions at once on 0 <= y=|x|^2 <= 1.
    h = []
    for s, m in band:
        u = ball(s) * R.pi() ** 2
        y = Poly([0, u])
        tau = 5040 * u**48 / common.factorial(48) / common.factorial(55)
        assert tau < R("1e-50")
        h.append((common.bessel(48)(y) + R(0, tau.abs_upper())) * ball(m))
    total = h[0] + h[1]
    N = 64
    for j in range(N):
        cell = Poly([R(2 * j + 1) / (2 * N), R(1) / (2 * N)])
        for f in (
            h[1],
            h[0] - ball(low) * total,
            ball(high) * total - h[0],
            rr * p - total,
            R("1.01") * total - rr * p,
        ):
            z = f(cell)
            assert z[0] > sum(map(abs, z.coeffs()[1:]))
    print("both transforms, their ratio and the profile pass on", N, "cells")
    for s, m in band:
        t = ((ball(s / q)).sqrt() - 1) / ball(delta)
        u = U(t) + R(0, "1e-8")
        v -= ball(m) * u * u / rr
    assert v > 2400
    charge = g * rr**2 * integral(Q0 * p * p)
    print("remaining coefficient", float(v), "charge", float(charge))
    assert 2196000 < charge < 2200000 and 5 * charge / 108 > 101000
    assert limit * 200000 == Q(".15")
    assert Q(3, 4) - Q(1, 3) - Q(10, 27) == Q(5, 108)
    assert 2 * 16 * r * 42000 < 200000
    assert 2 * 2 * 16 * r * 12900 < 200000


if __name__ == "__main__":
    assert __debug__
    estimate()
    print("PASS")
