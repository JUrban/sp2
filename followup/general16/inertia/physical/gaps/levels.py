"""Show that no choice of the clipping levels in the earlier method suffices."""

from gaps import check, pair
from ripple import R, Q, ball, ctx, limit
from waves import r, gamma, integral, radialpoly, Poly, field, kernel


def spatial():
    # Compute the integral of the positive part of R from below.
    # In y=a|x|^2 write R dx as h(y) exp(-y) dy, after spherical averaging.
    a, p = kernel("R", True)
    h = p * (R.pi() / a) ** 8 * Poly([0] * 7 + [R(1) / 5040])
    t = h.coeffs()
    for i in reversed(range(len(t) - 1)):
        t[i] += t[i + 1] * (i + 1)
    f = Poly(t)
    assert abs(t[0] - field("R")(0)) < R("1e-100")
    y = [a * (R(12) * i / 128) ** 2 for i in range(129)]
    v = [f(x) * (-x).exp() for x in y]
    mass = sum((u - w).max(R(0)) for u, w in zip(v, v[1:]))
    print("positive mass exceeds", int(float(mass)) - 1)
    assert mass > 2600000000 and mass / (16 * ball(r)) > 1000000000


def test():
    _, b = pair()
    ctx.prec = 1024
    spatial()
    rf = field("R")
    dsq = sum(ball(w) * rf(ball(x * Q("9.5"))) ** 2 for x, w in b if x <= 1)
    assert dsq > 24**2
    rr = ball(r)
    p, _, Q0 = radialpoly()
    rho = ball(check.RHO)
    charge = ball(gamma) * rr**2
    A = charge * (integral((Q0 - p * p) * p * p) + rho * integral(p * p) ** 2)
    T = charge * rho * integral(p) ** 2
    print("D squared lower", float(dsq), "charge", float(A), "level coefficient", float(T))
    assert A > 1890000 and T > R(".005")
    lam = 2200000
    M = 185000
    u = lam * limit * 32 * r
    cost1 = 2 * u * M + Q(lam * lam, 10**9)
    assert 2 * lam < M * 24
    cost2 = u**2 / Q(".005")
    print("at most", M, "charge", float(cost1), "above", M, "charge", float(cost2))
    assert cost1 < 1860000 and cost2 < 5100


if __name__ == "__main__":
    assert __debug__
    test()
    print("PASS")
