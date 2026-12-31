"""All-frequency minorant, using the wave argument with its actual mean."""

from testpoly import polynomial, here
import json
from common import (
    R,
    ball,
    ctx,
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
)
from common import Poly, moment, field, kernel, bessel, factorial


def disk_poly(p, n=140):
    t = R.pi() ** 2
    z = t * ball("38")
    assert z / ((n + 1) * (n + 8)) < R(".5")
    assert 2 * integral(p) * 5040 * z**n / factorial(n) / factorial(n + 7) < R("1e-80")
    return Poly([v * moment(p, j) * t**j for j, v in enumerate(bessel(n).coeffs())])


def spectral(name):
    a, p = kernel(name)
    return a, p(Poly([0, a]))


def errors():
    # Bound sup of the Fourier transform by the physical L1 norm.
    a, h = kernel("R", True)
    h *= (R.pi() / a) ** 8
    beta = R(".125")
    rr = sum(v * factorial(7 + j) / (2 - beta) ** (8 + j) for j, v in enumerate((h * h).coeffs()))
    size = (rr / (5040 * beta**8)).sqrt()
    assert size < R("1e20")
    assert (ball(r) * size + 4 * ball(gamma * r)) * R("1e-80") < R("1e-55")
    assert (3 * ball(wide)).exp() < 2
    print("R L1 bound", float(size))
    assert size < 60000000000


def build(p):
    # Compare each smooth endpoint expression with p(s) exp(-pi^2 s/2).
    rr = ball(r)
    g = ball(gamma)
    t = 5601
    f, z, _ = radialpoly()
    zp = disk_poly(z * f)
    p2 = disk_poly(f * f)
    a, h = spectral("R")
    e, v = spectral("E")
    l, u = spectral("upper")
    k, w = spectral("lower")
    # Use distinct rate enclosures for each term below.
    cD = 1 / (4 * g) + (2 * B * ball(E1) + (B + A + 7384) * ball(E2)) / (2 * DSTAR)
    c1 = C + B * DSTAR / ball(E1)
    c2 = (B + A + 7384) * DSTAR / (2 * ball(E2))
    cm = field("R")(0) + g * A * A
    assert min(cD, c1, c2, cm) > 0
    assert t * t + g * rr * integral(z * f * f) + 10 + (cD + c1 + 2 * c2) * R("1e-8") < 57587000
    simple = [
        (R.pi() ** 2 / 2, -p),
        (a, -rr * h * p2),
        (2 * a, -cD * h * h),
        (2 * e, -c1 * v * v),
        (2 * l, -c2 * u * u),
        (2 * k, -c2 * w * w),
    ]
    b, d = entries()
    assert all(v >= 0 for v in d)
    x = Poly([0, 1])
    s = ball(q) * (1 + ball(delta) * x) ** 2
    scale = (3 * ball(q)).exp()
    U = Poly(b) - R("1e-10")
    V = Poly(d)(x * x)
    joint = [(a, p(s)) for a, p in simple] + [
        (e + 3, 2 * c1 * scale * v(s)),
        (l + 3, 2 * c2 * scale * u(s)),
        (k + 3, 2 * c2 * scale * w(s)),
        (R(3), scale * (2 * t * U + 2 * g * rr * zp(s))),
        (R(6), -(scale**2) * (cm + c1 + 2 * c2 + V)),
    ]
    return (simple, x), (joint, s)


def positive(p, depth=0):
    c = p.coeffs()
    if c and c[0] > sum(abs(x) for x in c[1:]):
        return 1, depth
    assert depth < 24 and c and c[0].upper() > 0, (depth, float(c[0]), str(p[0])[:95])
    a, d = positive(p(Poly([R("-.5"), R(".5")])), depth + 1)
    b, e = positive(p(Poly([R(".5"), R(".5")])), depth + 1)
    return a + b, max(d, e)


def cell(pair, lo, hi, n=44, keep=54):
    tt, arg = pair
    z = Poly([(hi + lo) / 2, (hi - lo) / 2])
    s = arg(z)
    y = s - s[0]
    value = Poly([-R("1e-55")])
    for a, P in tt:
        t = -a * y
        u = sum(map(abs, t.coeffs()))
        # Taylor in the exponent, with a uniform remainder on [-1,1]
        assert u < R(2)
        e = Poly([R(1) / factorial(i) for i in range(n)])(t)
        e += R(0, (u.exp() * u**n / factorial(n)).upper())
        value += P(z) * e * (-a * s[0]).exp()
    v = value.coeffs()
    return positive(Poly(v[:keep]) - sum(abs(x) for x in v[keep:]))


def piece(pair, lo, hi, n):
    total = 0
    mx = 0
    for j in range(n):
        a, b = [lo + (hi - lo) * i / n for i in (j, j + 1)]
        try:
            k, d = cell(pair, a, b)
        except Exception:
            print("cell", j, "endpoints", float(a), float(b), flush=True)
            raise
        total += k
        mx = max(mx, d)
    print("range", float(lo), float(hi), "base", n, "tested", total, "max depth", mx, flush=True)


def entries():
    t = json.loads((here / "angular.json").read_text())
    return [list(map(ball, t[k])) for k in ("base", "cost")]


def tail(p, n=420):
    for j in range(n):
        low, high = (38 + R(52) * i / n for i in [j, j + 1])
        x = Poly([(low + high) / 2, (high - low) / 2])
        positive(-p(x))
    assert all(v >= 0 for v in (-p(Poly([90, 1]))).coeffs())
    print("polynomial tail negative")
    c = ball(".24")
    assert R.pi() ** 2 / c > 40
    y = 4**16 * R(-160).exp()
    assert y < R("1e-40") and R("1.25") ** 16 * R(-200).exp() < R(".5")
    budget = (R.pi() / c) ** 8 * (1 + 2 * y) / ball(r) * (c * 38).exp()
    assert budget < 10**15
    for name in ("R", "E", "upper", "lower"):
        a, h = kernel(name)
        assert a > c / 2
        t = a * 38
        top = max(
            (abs(x) * factorial(i) / (1 - c / (2 * a)) ** i * (-t).exp()).abs_upper()
            for i, x in enumerate(h(Poly([t, 1])).coeffs())
        )
        print(name, "tail multiplier", float(top))
        assert top < R("1e-12")
    assert budget * R("1e-24") < R("1e-8")
    prof, _, _ = radialpoly()
    assert ball(r) * integral(prof**4) < 10**10


def main():
    assert __debug__
    ctx.prec = 1480
    errors()
    p = polynomial()
    print("integral of the spatial kernel", float(p(0)))
    assert p(0) < 0
    tail(p)
    joint = build(p)
    a = ball(q)
    d = ball(wide)
    piece(joint[0], R(0), a - d, 26)
    piece(joint[0], a + d, R(38), 398)
    lo, hi = (((1 + t / a).sqrt() - 1) / ball(delta) for t in [-d, d])
    assert lo > -1 and hi < 1
    piece(joint[1], lo, hi, 16)
    print("PASS")


if __name__ == "__main__":
    main()
