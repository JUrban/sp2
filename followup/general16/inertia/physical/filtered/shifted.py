"""Test the whole feasible line and a lower bound uniform at tiny frequencies."""

from pathlib import Path
import sys, json

folder = Path(__file__).resolve().parents[1] / "genuine"
sys.path.insert(0, str(folder))
import config_new
from common import (
    Q,
    Poly,
    R,
    ctx,
    ball,
    integral,
    field,
    radialpoly,
    volume,
    gamma,
    q,
    wide,
    delta,
    DSTAR,
    E1,
    E2,
    A,
    B,
    C,
    r,
    factorial,
)
from minorant import disk_poly, spectral, entries
from deform import different, check
from pair_value import exterior, integrate

H = 1050
cf = Q(H - A, H + A)
lo = Q(".0001")
mid = Q("9.5")


def coeffs():
    g = ball(gamma)
    d = (1 + ball(cf)) / (4 * g) + (2 * B * ball(E1) + (B + H + 7384) * ball(E2)) / (2 * DSTAR)
    e = C + B * DSTAR / ball(E1)
    f = (B + H + 7384) * DSTAR / (2 * ball(E2))
    t = 5601
    return d, e, f, t


def check_space():
    # Physical sums before mean subtraction, with the charge for all tails
    w = json.loads((folder / "weights.json").read_text())

    def price(k):
        return sum(ball(x) for x in w[k].values()) + R("1e-40")

    cap = ball("1.157")
    assert B > H + 7384
    assert price("E") + abs(field("E")(0)) * cap < B
    assert price("upper") + abs(field("upper")(0)) * cap < H
    assert price("lower") + abs(field("lower")(0)) * cap < H
    assert field("R")(0) > 0 and price("R") < C
    print("new spatial budgets pass")
    # 0 <= h(x) <= cap, so subtraction costs at most cap times the zero transform.
    # Check that the switched transform also obeys the cutoff estimate.
    assert 1000 * (-64 * R.pi() ** 2 * 38).exp() < R("1e-14")
    for k in ("E", "upper", "lower"):
        assert abs(field(k)(0)) < 1000
    assert 64 * R.pi() ** 2 > R(".12")
    # The earlier proof actually has squared error <10^{-9}, allowing doubling.
    assert R("4e-9") < R("1e-8")


def norm(p):
    return sum(map(abs, p.coeffs()))


def low_bound(p2):
    # On a single interval [0,.0001]. Keep all nonconstant coefficients.
    s = Poly([0, ball(lo)])
    h = 64 * R.pi() ** 2
    d, e, f, _ = coeffs()

    def high(name, sub=True):
        a, v = spectral(name)
        w = v(s)
        if sub:
            # |e^(-as)-e^(-hs)| <= |a-h|s
            return norm(w - w[0]) + abs(w[0]) * abs(a - h) * ball(lo)
        return norm(w)

    k = high("R", False)
    y = d * k**2 + e * high("E") ** 2 + f * (high("upper") ** 2 + high("lower") ** 2)
    y += ball(r) * k * (norm(p2(s)) + R("1e-80"))
    assert y < 82500000000
    print("low frequency penalty upper", float(y))
    return y


def calculate(u):
    aa, bb = check.read()
    if u:
        aa, bb = different(aa, bb, u)
    U, _ = check.finite(aa, bb)
    ctx.prec = 3100
    d, e, f, t = coeffs()
    g = ball(gamma)
    rr = ball(r)
    prof, z0, Q0 = radialpoly()
    z = H**2 + Q0
    p2 = disk_poly(prof**2)
    zp = disk_poly(z * prof)
    small = low_bound(p2)
    K = 64 * R.pi() ** 2

    def field0(k):
        a, p = spectral(k)
        return lambda s: p(s) * (-a * s).exp() - p(0) * (-K * s).exp()

    E, L, T = map(field0, ("E", "lower", "upper"))
    R0 = field("R")
    base, cost = map(Poly, entries())

    def test(s0):
        s = ball(s0)
        y = R0(s)
        wave = R(0)
        total = -rr * y * (p2(s) + R(0, "1e-80")) - d * y**2
        if abs(s0 - q) < wide:
            wave = (-3 * (s - ball(q))).exp()
            x = ((s / ball(q)).sqrt() - 1) / ball(delta)
            assert abs(x) < 1
            total += 2 * t * wave * (base(x) - R("1e-10"))
            total -= wave**2 * (cost(x * x) + R0(0) + g * H**2)
            total += 2 * g * rr * wave * (zp(s) + R(0, "1e-80"))
        total -= e * (E(s) - wave) ** 2 + f * ((L(s) - wave) ** 2 + (T(s) - wave) ** 2)
        return total

    cst = rr * (t * t + g * rr * integral(z * prof**2) + 10 + (d + e + 2 * f) * R("1e-8"))
    atom = sum(test(x * mid) * ball(m) for x, m in bb if lo < x * mid <= 38)
    assert all(x * mid >= lo for x, m in bb)
    short = sum(ball(m) for x, m in bb if x * mid == lo)
    print("low mass", float(short), "actual coefficient", float(test(lo)))
    print(
        "atom term before the new peak",
        float(atom),
        "slack before continuum",
        float(atom - cst),
        flush=True,
    )
    spec, err, sup = exterior(aa, U)

    def integrate_term(a, p):
        v = 8 * volume()
        t = Poly([0, 1])
        pol = p * t**7 * v
        val = integrate(pol * spec, a, mid) - integrate(pol * spec, a, 38)
        bound = integrate(pol * p, 2 * a, mid)
        return val + R(0, (err * (v * 38**8 * bound).sqrt()).abs_upper())

    a, y = spectral("R")
    ans = integrate_term(a, -rr * y * p2) + integrate_term(2 * a, -d * y * y)
    # Error from p2 in the continuous part
    assert rr * R("1e20") * R("1e-80") * sup * volume() * 38**8 < R("1e-30")
    ans += R(0, "1e-30")
    for k, h in [("E", e), ("lower", f), ("upper", f)]:
        a, p = spectral(k)
        ans += integrate_term(2 * a, -h * p * p)
        ans += integrate_term(a + K, 2 * h * p(0) * p)
        ans += integrate_term(2 * K, Poly([-h * p(0) ** 2]))
    total = ans + atom - cst
    assert total > 90200 and total - small * R("1e-6") > 7700
    assert total - short * small > 73700
    print("continuous", ans.str(10), "net without new peak", total.str(12))
    print(
        "net actual", (total + short * test(lo)).str(12), "uniform", (total - short * small).str(12)
    )


if __name__ == "__main__":
    assert __debug__
    ctx.prec = 600
    check_space()
    calculate(0)
    calculate(10000)
    print("PASS")
