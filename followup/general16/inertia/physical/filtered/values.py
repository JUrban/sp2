"""Independent power-basis evaluation from the two ball corrections."""

from stable import R, ctx, ball, r, coefficients, lo
from deform import different, check
from spatial_pair import integrate, audit


def integers(a):
    rows = []
    for x, w in a:
        i, j = x * 760000000, w * 10**50
        assert i.denominator == j.denominator == 1
        rows.append((int(i), int(j)))
    return rows


def endpoint(u):
    A, B = check.read()
    if u:
        A, B = different(A, B, u)
    A, B = integers(A), integers(B)
    h, k = audit.solve(A, B)
    ctx.prec = 3100
    p = coefficients()
    val = integrate(A, B, h, k, p)
    print("line parameter", u, "value", val.str(19))
    rho = ball(check.RHO)
    z = ball(lo)
    t = p(z) * (-z * R.pi() ** 2 / 2).exp()
    net = val * rho - ball(r) * 58557000
    high = net - t * ball("2e-11") * u
    print("slack", float(net), "without lowest", float(high))
    assert net > 53400 and high > 69080
    assert high - 9 * 10**10 * R("7e-7") > 6000
    return val


if __name__ == "__main__":
    assert __debug__
    for u in (0, 10000):
        endpoint(u)
    print("PASS")
