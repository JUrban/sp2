"""Integrate the full revised wave score outside [0,1.5], at the three vertices."""

from waves import (
    Q,
    R,
    ctx,
    Poly,
    field,
    kernel,
    gamma,
    ball,
    integral,
    q,
    wide,
    delta,
    r,
    disk_poly,
    entries,
    H,
    D,
    C1,
    C2,
    T,
    prefix,
    names,
    profiles,
    here,
)
from common import volume, factorial
from deform import different, check
from pair_value import integrate, exterior

end = 80
mid = Q("9.5")
unwanted = R("1e-80")


def tail(a, p):
    s = Poly([0, 1])
    return 8 * volume() * integrate(s**7 * p**2, 2 * a, end)


def evaluate(u, vertex):
    aa, bb = check.read()
    if vertex == 1:
        aa, bb = different(aa, bb, u)
    if vertex == 2:
        aa, bb = different(aa, bb, u, here.parent / "filtered" / "move2.txt", Q(".02"))
    U, _ = check.finite(aa, bb)
    ctx.prec = 3400
    prof, _, h, cap = profiles()
    n = 220
    assert (
        2
        * integral(prof**2)
        * factorial(7)
        * (R.pi() ** 2 * end) ** n
        / factorial(n)
        / factorial(n + 7)
        < unwanted
    )
    f = disk_poly(prof**2, n)
    rr, g = ball(r), ball(gamma)
    base, cost = map(Poly, entries())
    fR, fE, fU, fL = map(field, names)
    R0 = fR(0)
    assert 56165930 < cap < 56165931

    def value(x):
        s = ball(x)
        y, e, top, low = [k(s) for k in (fR, fE, fU, fL)]
        total = -rr * y * (f(s) + R(0, unwanted)) - D * y**2
        w = R(0)
        if abs(x - q) <= wide:
            assert abs(x - q) < wide / 2
            t = ((s / ball(q)).sqrt() - 1) / ball(delta)
            w = (-3 * (s - ball(q))).exp()
            total += 2 * T * w * (base(t) - R("1e-10"))
            total -= w**2 * (cost(t * t) + R0 + g * H**2)
            total += 2 * g * rr * w * (h(s) + R(0, unwanted))
        return total - C1 * (e - w) ** 2 - C2 * ((top - w) ** 2 + (low - w) ** 2)

    assert all(x * mid < end for x, _ in bb)
    atom = sum(ball(m) * value(x * mid) for x, m in bb if x * mid > prefix) - rr * cap
    assert sum(m for x, m in bb if x * mid <= prefix) <= Q("4e-7")

    spec, err, sup = exterior(aa, U)
    s = Poly([0, 1])
    jac = 8 * volume() * s**7

    def part(a, p):
        v = jac * p
        out = integrate(v * spec, a, mid) - integrate(v * spec, a, end)
        norm = integrate(v * p, 2 * a, mid)
        return out + R(0, (err * (volume() * end**8 * norm).sqrt()).abs_upper())

    out = R(0)
    for k, mult in zip(names, (D, C1, C2, C2)):
        a, pol = kernel(k)
        p = pol(a * s)
        total_tail = tail(a, p)
        assert 0 < total_tail < R("1e-120")
        assert sup * mult * total_tail < R("1e-30")
        out += part(2 * a, -mult * p**2) + R(0, "1e-30")
        if k == "R":
            out += part(a, -rr * p * f)
            rem = unwanted * (volume() * end**8 * integrate(jac * p * p, 2 * a, mid)).sqrt()
            rem2 = (total_tail * integral(prof**4)).sqrt()
            assert sup * rr * (rem + rem2) < R("1e-30")
            out += R(0, "1e-30")

    net = atom + out
    print(
        "vertex",
        vertex,
        "shells minus cap",
        atom.str(12),
        "continuum",
        out.str(12),
        "excess",
        net.str(12),
    )
    assert net > 192700
    # Lower the tangent from 5601 to 4700 and compare two exterior averages.
    tangent = mass2 = R(0)
    rho = ball(check.RHO)
    for x, m in bb:
        if abs(x * mid - q) <= wide:
            s = ball(x * mid)
            t = ((s / ball(q)).sqrt() - 1) / ball(delta)
            w = (-3 * (s - ball(q))).exp()
            tangent += w * (base(t) - R("1e-10")) * ball(m) / rho
            mass2 += w**2 * ball(m) / rho
    measure = (net + rr * cap) / rho - 2 * (T - 4700) * tangent
    print("two exterior scores", measure.str(11), mass2.str(11))
    assert measure > 48100000 and mass2 > 7380
    for b in (ball(".08") / rr, R(1)):
        excess = b * (48100000 + (1 - b) * 6707 * 7380) - 18300 / rr - cap + T**2 - 4700**2
        assert excess > 23000


if __name__ == "__main__":
    assert __debug__
    for j, u in enumerate([0, 10000, 20000]):
        evaluate(u, j)
    print("PASS")
