"""Upper bounds for the polynomial test and for the wave score itself.
The modified pair comes from deform.py by linear interpolation.
"""

from deform import different, check
from common import (
    Q,
    Poly,
    R,
    ball,
    r,
    q,
    delta,
    ctx,
    wide,
    integral,
    field,
    radialpoly,
    gamma,
    A,
    B,
    C,
    DSTAR,
    E1,
    E2,
)
from testpoly import polynomial
from pair_value import evaluate
from minorant import disk_poly, entries


def wave_upper(atoms):
    # Upper estimate of the unconstrained wave comparison at this pair.
    rr = ball(r)
    rho = ball(check.RHO)
    b = rho / rr
    t = 5601
    g = ball(gamma)
    prof, z, _ = radialpoly()
    f = disk_poly(prof**2)
    h = disk_poly(z * prof)
    base, cost = map(Poly, entries())
    R0 = field("R")
    E = field("E")
    U = field("upper")
    L = field("lower")
    cD = 1 / (4 * g) + (2 * B * ball(E1) + (B + A + 7384) * ball(E2)) / (2 * DSTAR)
    c1 = C + B * DSTAR / ball(E1)
    c2 = (B + A + 7384) * DSTAR / (2 * ball(E2))
    ans = power = R(0)
    rest = integral(prof**4) - rho * integral(prof**2) ** 2
    for v, m in atoms:
        s0 = Q(19, 2) * v
        if s0 > Q(19, 2):
            continue
        s = ball(s0)
        x = ((s / ball(q)).sqrt() - 1) / ball(delta)
        w = R(0)
        peak = R(0)
        if abs(s0 - q) < wide:
            assert abs(x) < 1
            w = (-3 * (s - ball(q))).exp()
            peak = 2 * t * w * (base(x) + R("1e-10")) - w**2 * (cost(x * x) + b * R0(0) + g * A * A)
            peak += 2 * g * rr * w * (h(s) + R(0, "1e-80"))
            power += ball(m) * w**2
        y = f(s) + R(0, "1e-80")
        rest -= ball(m) * y**2
        ans += ball(m) * (
            peak
            - rr * R0(s) * y
            - cD * R0(s) ** 2
            - c1 * (E(s) - w) ** 2
            - c2 * ((U(s) - w) ** 2 + (L(s) - w) ** 2)
        )
    # Here we only need the explicit rational comparison, so the upper
    # estimate also follows with base(x)-1e-10 in place of base(x)+1e-10.
    assert rest > 0
    extra = rest * rr**2 / (4 * cD)
    lim = rr * (t * t + g * rr * integral(z * prof**2))
    print(
        "first power",
        float(power / rho),
        "short difference",
        float(ans - lim),
        "tail allowance",
        float(extra),
    )
    return ans + extra - lim, power


if __name__ == "__main__":
    assert __debug__
    for u in [1, 1000, 10000]:
        aa, bb = different(*check.read(), u)
        print("line parameter", u)
        if u == 1:
            U, V = check.finite(aa, bb)
            ctx.prec = 3000
            lo, hi, _ = evaluate(polynomial(), aa, bb, U)
        ctx.prec = 1120
        diff, power = wave_upper(bb)
        if u == 1:
            b = ball(check.RHO) / ball(r)
            gap = ball(r) * 57587000 - ball(check.RHO) * hi - (1 - b) * field("R")(0) * power
            print("slack including power", float(gap))
            assert gap > 60000
        else:
            assert diff < 0
    print("PASS")
