"""The revised clipping levels, the physical proof and the one-sided score."""

from pathlib import Path
import sys
import json

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "genuine"))
import config_new as cfg
import common
import physical
from common import (
    Q,
    R,
    ctx,
    Poly,
    field,
    kernel,
    radialpoly,
    gamma,
    ball,
    integral,
    q,
    wide,
    delta,
    r,
)
from minorant import disk_poly, entries

# Keep A=915 in the angular kernel, lowering only the constant term of Z.
H, B, C = 670, 42000, 16300000000
D, C1, C2 = 398, 18000000000, 10900000
T = 5601
prefix = Q(3, 2)
names = ("R", "E", "upper", "lower")
common.raw.update(json.loads((here / "aux.json").read_text()))


def parameters():
    assert 0 < H < common.A == 915 and H + 7384 < B
    d1 = Q(".0018")
    d2 = Q(".16")
    k = 69
    assert D > 1 / (4 * gamma) + (2 * B * d1 + (B + H + 7384) * d2) / (2 * k)
    assert C1 > C + B * k / d1
    assert C2 > (B + H + 7384) * k / (2 * d2)
    assert (
        sum(map(ball, json.loads((cfg.here / "weights.json").read_text())["R"].values()))
        + R("1e-40")
        < C
    )
    assert field("R")(0) > 0 and field("upper")(0) < 0 and field("lower")(0) > 0
    print("constant coefficients and signs pass")


def profiles():
    p, _, g = radialpoly()
    z = H**2 + g
    f = disk_poly(p * p)
    h = disk_poly(z * p)
    cap = T**2 + ball(r) * ball(gamma) * integral(z * p**2)
    return p, f, h, cap


def physical_bounds():
    ctx.prec = 620
    parameters()
    physical.A, physical.B = H, B
    physical.config.clear()
    physical.config.update({"E": (256, 12), "upper": (512, 12), "lower": (512, 12)})
    physical.verify(json.loads((here / "auxg.json").read_text()))


def price():
    # Bound minus the score on [0,1.5]. Evaluate P(a+h[-1,1]) by
    # coefficient sums and bound the exponential at the smaller endpoint.
    ctx.prec = 640
    p, _, _, cap = profiles()
    inputs = [kernel(k) for k in names]
    limit = R("18.3e9")
    worst = R(0)
    count = 0

    def cell(x, y, depth=0):
        nonlocal worst, count
        s = Poly([(x + y) / 2, (y - x) / 2])
        vals = [sum(map(abs, u(a * s).coeffs())) * (-a * x).exp() for a, u in inputs]
        v, e, top, low = vals
        cost = D * v**2 + C1 * e**2 + C2 * (top**2 + low**2) + ball(r) * v * integral(p * p)
        if cost < limit:
            worst = worst.max(cost)
            count += 1
        else:
            assert depth < 22, (x, y, cost)
            cell(x, (x + y) / 2, depth + 1)
            cell((x + y) / 2, y, depth + 1)

    cell(R(0), ball(prefix))
    print("cap", cap.str(15), "low cells", count, "worst upper", float(worst.upper()))


if __name__ == "__main__":
    assert __debug__
    price()
    physical_bounds()
    print("PASS")
