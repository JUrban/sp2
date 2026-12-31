"""A second perturbation. Optimize the wave amplitudes and the angular tangent
before checking if the fourth moment inequality still gives anything.
"""

from stable import (
    R,
    ball,
    r,
    gamma,
    Poly,
    Q,
    ctx,
    here,
    integral,
    disk_poly,
    radialpoly,
    entries,
    field,
    wide,
    q,
    delta,
)
from shifted import A, C
from deform import different, test, check


def upper(B):
    rr = ball(r)
    rho = ball(check.RHO)
    b = rho / rr
    g = ball(gamma)
    p, z, _ = radialpoly()
    f = disk_poly(p * p)
    h = disk_poly(z * p)
    base, cost = map(Poly, entries())
    R0 = field("R")
    E = field("E")
    norm = R(0)
    fixed = -rr**2 * g * integral(z * p * p)
    rest = integral(p**4) - rho * integral(p**2) ** 2
    band = []
    for x, w in B:
        s0 = Q(19, 2) * x
        if x > 1:
            continue
        s = ball(s0)
        m = ball(w)
        y = f(s) + R(0, "1e-80")
        rest -= m * y**2
        fixed -= m * (rr * R0(s) * y + R0(s) ** 2 / (4 * g))
        # zero-mean or Gaussian corrections of Fourier rate >=64*pi^2
        e = E(s) + R(0, (abs(E(0)) * (-64 * R.pi() ** 2 * s).exp()).abs_upper())
        if abs(s0 - q) < wide:
            v = ((s / ball(q)).sqrt() - 1) / ball(delta)
            assert abs(v) < 1
            u = base(v) + R(0, "1e-10")
            norm += m * u**2
            band.append((m, e, g * rr * (h(s) + R(0, "1e-80"))))
        else:
            fixed -= m * C * e**2
    assert rest > 0 and len(band) == 2
    fixed += rest * rr**2 * g
    J = norm / rr - b * R0(0) - g * A**2
    assert J < C
    # Stable form after completing squares independently at the two nodes.
    value = fixed + sum(m * (J * e**2 + 2 * u * e + (u + J * e) ** 2 / (C - J)) for m, e, u in band)
    print("upper after optimizing, dropping angular penalty and mixed charges", value.str(10))
    assert value < -190000


if __name__ == "__main__":
    assert __debug__
    args = (20000, here / "move2.txt", Q(".02"))
    test(*args)
    ctx.prec = 960
    _, b = different(*check.read(), *args)
    upper(b)
    print("PASS")
