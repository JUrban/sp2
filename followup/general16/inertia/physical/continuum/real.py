"""Translate the minorant into a signed physical pair inequality."""

from polynomial import polynomial
from common import (
    R,
    ball,
    Poly,
    ctx,
    comb,
    factorial,
    kernel,
    field,
    r,
    radialpoly,
    integral,
    gamma,
    E1,
    E2,
    DSTAR,
    A,
    B,
    C,
)


def physical(p):
    # P(s) = sum d_j L_j^7(pi^2 s) / L_j^7(0).
    u = Poly(
        [
            t * (-1) ** i * factorial(7 + i) / 5040 / R.pi() ** (2 * i)
            for i, t in enumerate(p.coeffs())
        ]
    )
    d = u(Poly([-1, 1]))
    a = d(Poly([-1, -1]))
    v = Poly([x * (-4) ** i * 5040 / factorial(7 + i) for i, x in enumerate(a.coeffs())])
    return d, v * (2 / R.pi()) ** 8


def constants(p):
    c = ball(gamma)
    rr = ball(r)
    cD = 1 / (4 * c) + (2 * B * ball(E1) + (B + A + 7384) * ball(E2)) / (2 * DSTAR)
    c1 = C + B * DSTAR / ball(E1)
    c2 = (B + A + 7384) * DSTAR / (2 * ball(E2))
    t = field("R")(0)
    z = cD * t**2 + c1 * field("E")(0) ** 2 + c2 * (field("upper")(0) ** 2 + field("lower")(0) ** 2)
    prof, U, _ = radialpoly()
    H = rr * t * integral(prof**2)
    D = 5427**2 + c * rr * integral(U * prof**2) + 10 + (cD + c1 + 2 * c2) * R("1e-8")
    print("Z H D", float(z), float(H), float(D))
    Y0 = -z - H
    assert Y0 >= p(0)
    print("zero slack", float(Y0 - p(0)))
    # Density times mean of the sum including self plus B0 is <= A0
    A0 = -(rr**2) * (p(0) + H)
    B0 = -rr * (2 * p(0) + H + 57850000)
    print("A0 B0 B0/A0", float(A0), float(B0), float(B0 / A0))
    assert 0 < D < 57850000 and A0 > 0 and B0 > 0
    return A0, B0


if __name__ == "__main__":
    assert __debug__
    ctx.prec = 1250
    p = polynomial()
    A0, B0 = constants(p)
    d, v = physical(p)
    assert abs(d(1) - p(0)) < R("1e-80")
    print("max coefficient", float(max(abs(t) for t in d.coeffs())))
    print("self", float(v(0)), "constant after self", float((v(0) + B0) / A0))
    for j in [4, 5, 6, 7, 8, 10, 12, 16, 24, 36, 64]:
        print(j, float(v(j) * R(-2 * j).exp() / A0))
