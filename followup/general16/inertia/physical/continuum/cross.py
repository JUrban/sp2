"""Second subdivision, forming the unsquared fields before multiplying."""

import json
from polynomial import here, check_tail, target, norm
from angular_input import entries
from common import (
    R,
    ball,
    ctx,
    Poly,
    r,
    radialpoly,
    integral,
    gamma,
    DSTAR,
    E1,
    E2,
    A,
    B,
    C,
    q,
    wide,
    delta,
    kernel,
    factorial,
)
from minor import disk_poly


def alternate():
    # Build P by the product rule for the sum of fractions,
    # sharing the product of squared linear factors.
    data = json.loads((here / "polynomial.json").read_text())
    t = Poly([0, 1])
    top, bot = Poly([]), Poly([1])
    for a, h, c, d in zip(
        *(data[j] for j in ("nodes", "weights", "values", "slopes")), strict=True
    ):
        u = t - ball(a)
        top = top * u * u + bot * ball(h) * (ball(c) + ball(d) * u)
        bot = bot * u * u
    assert top.degree() == 129
    return top


def collapse(f, n=43):
    h = f.coeffs()
    return Poly(h[:n]) + R(0, sum(map(abs, h[n:]), R(0)).upper())


def ex(f, n=42):
    u = f - f[0]
    z = norm(u)
    assert z < 2
    g = Poly([R(1) / factorial(i) for i in range(n)])(u)
    return collapse(g + R(0, (z.exp() * z**n / factorial(n)).upper())) * f[0].exp()


def sign(f):
    b = f.coeffs()
    if b and b[0] > sum(abs(x) for x in b[1:]):
        return 1
    return 0


def check(p):
    data = [kernel(k) for k in ("R", "E", "upper", "lower")]
    a, b = entries()
    c0 = Poly(a) - R("1e-10")
    c1 = Poly(b)
    prof, z, _ = radialpoly()
    f = disk_poly(prof * prof, 150)
    h = disk_poly(z * prof, 150)
    g = ball(gamma)
    rr = ball(r)
    h0 = data[0][1][0]

    def cell(low, high, on, depth=0):
        v = Poly([(low + high) / 2, (high - low) / 2])
        s = ball(q) * (1 + ball(delta) * v) ** 2 if on else v
        R1, E, U, L = [collapse(P(k * s) * ex(-k * s)) for k, P in data]
        if on:
            w = ex(-3 * (s - ball(q)))
            left = 2 * 5427 * c0(v) * w - c1(v * v) * w**2
        else:
            w = left = Poly([])
        # Use the same squared-error expressions as the original inequality.
        D2 = R1**2
        e1 = (E - w) ** 2
        e2 = (U - w) ** 2 + (L - w) ** 2

        def product(E2, e):
            return (D2 * (ball(E2) / DSTAR) + e * (DSTAR / ball(E2))) * R(".5")

        rhs = h0 * w**2 + rr * R1 * (f(s) + R(0, "1e-80")) + D2 * (1 / (4 * g))
        rhs += g * (A**2 * w**2 - 2 * rr * (h(s) + R(0, "1e-80")) * w)
        rhs += 2 * B * product(E1, e1) + (B + A + 7384) * product(E2, e2) + C * e1
        val = collapse(left - rhs - p(s) * ex(-s * (R.pi() ** 2 / 2)))
        if sign(val):
            return 1
        assert depth < 22 and val[0].upper() > 0, (low, high, on, val[0])
        mid = (low + high) / 2
        return cell(low, mid, on, depth + 1) + cell(mid, high, on, depth + 1)

    d = ball(wide)
    a = ball(q)
    lo = ((1 - d / a).sqrt() - 1) / ball(delta)
    hi = ((1 + d / a).sqrt() - 1) / ball(delta)
    edge = d - ball(".001")
    for x, y, n, on in [
        (R(0), a - edge, 53, False),
        (a + edge, ball("32.42"), 649, False),
        (lo, hi, 39, True),
    ]:
        stops = [x + (y - x) * j / n for j in range(n + 1)]
        print(
            "base", n, "checked", sum(cell(i, j, on) for i, j in zip(stops, stops[1:])), flush=True
        )


if __name__ == "__main__":
    assert __debug__
    ctx.prec = 1450
    p = alternate()
    v, w = target(p)
    assert v > 58276000 and v + w > 58272000
    check_tail(p, end=62, step=25)
    check(p)
    print("PASS")
