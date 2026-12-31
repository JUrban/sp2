"""Enclose an affine fourth moment score on the fixed 716 nodes.

Independent physical envelope checks are also required. All decisions
and inequalities here are made with Arb intervals or rational numbers.
"""

from angular import evaluate
from common import (
    DSTAR,
    E1,
    E2,
    A,
    B,
    C,
    Poly,
    Q,
    R,
    ball,
    bessel,
    ctx,
    factorial,
    field,
    gamma,
    integral,
    kernel,
    model,
    moment,
    r,
    radialpoly,
    raw,
    wave,
)


def high():
    # Bound Gaussian integral with exponent c=.24, then dominate the four tails
    c = ball(Q("0.24"))
    s0 = ball(Q("32.4"))
    g = R.pi() ** 2 / c
    assert g > 40
    y = 4**16 * (-160 * R(1)).exp()
    assert y < R("1e-40") and R("1.25") ** 16 * (-200 * R(1)).exp() < R("0.5")
    budget = (R.pi() / c) ** 8 * (1 + 2 * y) / ball(r) * (c * s0).exp()
    assert budget < 10**14
    for name in raw:
        a, p = kernel(name)
        assert a > c / 2
        t = a * s0
        coeff = p(Poly([t, 1])).coeffs()
        error = max(
            (abs(x) * factorial(i) / (1 - c / (2 * a)) ** i * (-t).exp()).abs_upper()
            for i, x in enumerate(coeff)
        )
        print("spectral tail", name, float(error))
        assert error < R("1e-11")
    assert R("1e-22") * budget < R("1e-8")


def disk(poly, n=140):
    # polynomial on the unit ball (argument squared radius), nonnegative
    h = Poly([v * moment(poly, i) for i, v in enumerate(bessel(n).coeffs())])
    top = R.pi() ** 2 * ball(Q("32.42"))
    assert top / ((n + 1) * (n + 8)) < R(".5")
    err = 2 * integral(poly) * 5040 * top**n / factorial(n) / factorial(n + 7)
    assert err > 0 and err < R("1e-80")

    def value(s):
        return h(s * R.pi() ** 2) + R(0, "1e-80")

    return value


def scalar(spectrum=None):
    ctx.prec = 780
    high()
    p, z, _ = radialpoly()
    # positivity of p is checked with the physical bounds
    assert ball(r) * integral(p**4) < 10**10
    u = disk(p * p)
    v = disk(z * p)
    R0 = field("R")
    E = field("E")
    upper = field("upper")
    lower = field("lower")
    M, V, Q0, Z = R(0), R(0), R(0), R(0)
    d2, e1, e2 = R("1e-8"), R("1e-8"), R("2e-8")
    for s0, mu in model() if spectrum is None else spectrum:
        s = ball(s0)
        g = ball(mu)
        w = wave(s0)
        D = R0(s)
        d2 += g * D**2
        e1 += g * (E(s) - w) ** 2
        e2 += g * ((upper(s) - w) ** 2 + (lower(s) - w) ** 2)
        M += g * w**2
        V += g * u(s) * D
        if w != 0:
            Z += g * v(s) * w
    Q0 = ball(r) * (integral(z * p * p) - 2 * Z)
    print(
        "M",
        float(M),
        "R0",
        float(R0(0)),
        "D",
        float(d2.sqrt()),
        "errors",
        float(e1.sqrt()),
        float(e2.sqrt()),
    )
    # Young majorants for D e_i
    mix = lambda e, y: (d2 * ball(y) / DSTAR + e * DSTAR / ball(y)) / 2
    terms = [
        R0(0) * M,
        ball(r) * V + 10,
        d2 / (4 * ball(gamma)),
        ball(gamma) * (A**2 * M + Q0),
        2 * B * mix(e1, E1),
        (B + A + 7384) * mix(e2, E2),
        C * e1,
    ]
    print("right terms per M", *[float(x / M) for x in terms])
    print("right constant per M", float(sum(terms) / M))
    return M, sum(terms)


if __name__ == "__main__":
    assert __debug__
    m, right = scalar()
    S, loss, M, _, _ = evaluate(False)
    assert abs(m - M) < R("1e-24")
    t = 5427
    left = 2 * t * S - t * t - loss
    print(
        "lower per M",
        float(left / M),
        "gap per M",
        float((left - right) / M),
        "total",
        float(left - right),
    )
    assert left - right > 672000
    assert (left - right) > 91 * M
