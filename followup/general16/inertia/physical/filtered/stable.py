"""Verify the filtered inequality for one Gaussian polynomial on the half-line."""

from shifted import (
    Q,
    Poly,
    R,
    ctx,
    ball,
    integral,
    field,
    radialpoly,
    gamma,
    q,
    wide,
    delta,
    r,
    H,
    lo,
    check_space,
    coeffs,
    disk_poly,
    entries,
    norm,
    Path,
    json,
)
from common import kernel
from resquare import collapse, ex, sign
from minorant import positive

here = Path(__file__).resolve().parent


def coefficients():
    p = Poly([])
    h = Poly([1])
    y = json.loads((here / "polynomial.json").read_text())
    for a, g, c, d in zip(*(y[j] for j in ("nodes", "weights", "values", "slopes")), strict=True):
        u = Poly([-ball(a), 1])
        p = p * u * u + h * ball(g) * (ball(c) + ball(d) * u)
        h *= u * u
    assert p.degree() == 207
    return p


def tail(p):
    for j in range(900):
        low, high = (38 + R(82) * i / 900 for i in [j, j + 1])
        x = Poly([(low + high) / 2, (high - low) / 2])
        positive(-p(x))
    assert all(v < 0 for v in p(Poly([120, 1])).coeffs())
    x = Poly([ball(lo) / 2, ball(lo) / 2])
    s = p(x)
    print("origin", float(p(0)), "low norm", float(norm(s)))
    positive(s + R("9e10"))
    assert -17300000000 < p(0) < -17000000000
    print("tail and low frequencies pass", flush=True)


def check(p):
    data = [kernel(k) for k in ("R", "E", "upper", "lower")]
    prof, _, Q0 = radialpoly()
    z = H**2 + Q0
    d, c1, c2, t = coeffs()
    a, b = entries()
    base = Poly(a) - R("1e-10")
    cost = Poly(b)
    r0 = data[0][1][0]
    f = disk_poly(prof * prof, 150)
    h = disk_poly(z * prof, 150)
    g = ball(gamma)
    rr = ball(r)
    cap = t * t + g * rr * integral(z * prof**2) + 10 + (d + c1 + 2 * c2) * R("1e-8")
    print("constant", float(cap))
    assert cap < 58557000
    kk = 64 * R.pi() ** 2

    def cell(low, high, on, short, depth=0):
        v = Poly([(low + high) / 2, (high - low) / 2])
        s = ball(q) * (1 + ball(delta) * v) ** 2 if on else v
        R1, E, U, L = [collapse(P(k * s) * ex(-k * s)) for k, P in data]
        if on:
            w = ex(-3 * (s - ball(q)))
            left = 2 * t * base(v) * w - cost(v * v) * w**2
        else:
            w = left = Poly([])
        K = ex(-kk * s) if short else Poly([R(0, (-kk * (ball(".25"))).exp().abs_upper())])
        E, U, L = [z - K * P[0] for z, (_, P) in zip([E, U, L], data[1:])]
        rhs = r0 * w**2 + rr * R1 * (f(s) + R(0, "1e-80")) + d * R1**2
        rhs += g * (H**2 * w**2 - 2 * rr * (h(s) + R(0, "1e-80")) * w)
        rhs += c1 * (E - w) ** 2 + c2 * ((U - w) ** 2 + (L - w) ** 2)
        val = collapse(left - rhs - p(s) * ex(-s * (R.pi() ** 2 / 2)))
        if sign(val):
            return 1
        assert depth < 22 and val[0].upper() > 0, (low, high, on, val[0])
        mid = (low + high) / 2
        return cell(low, mid, on, short, depth + 1) + cell(mid, high, on, short, depth + 1)

    w = ball(wide)
    a = ball(q)
    l, u = (((1 + t / a).sqrt() - 1) / ball(delta) for t in [-w, w])
    assert -1 < l and u < 1 and a - w > R(".25")
    for x, y, n, on, short in [
        (R(0), R(".25"), 101, False, True),
        (R(".25"), a - w, 47, False, False),
        (a + w, R(38), 765, False, False),
        (l, u, 32, True, False),
    ]:
        stops = [x + (y - x) * j / n for j in range(n + 1)]
        print(
            "base",
            n,
            "checked",
            sum(cell(i, j, on, short) for i, j in zip(stops, stops[1:])),
            flush=True,
        )


if __name__ == "__main__":
    assert __debug__
    ctx.prec = 1620
    check_space()
    p = coefficients()
    tail(p)
    check(p)
    print("PASS")
