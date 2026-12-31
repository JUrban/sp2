"""A second simple polynomial below the squared wave selector."""

import json
from polynomial import here, polynomial, target
from common import R, ball, Poly, ctx, r, q, field, A, B, C
import physical


def energy():
    xi = list(map(ball, json.loads((here / "polynomial.json").read_text())["nodes"]))
    c = R.pi() ** 2 / 2
    z = ball(q)
    edge = R(".199")
    pts = [x for x in xi if abs(z - x) > R(".25")]
    assert len(pts) == 62
    a = (6 - c) / 2 + sum(1 / (z - x) for x in pts)
    assert abs(a) * edge < 1 and all(abs(x - z) > edge for x in pts)
    t = Poly([-z, 1])
    h = 1 - a * t
    for x in pts:
        h *= 1 + t * (1 / (z - x))
    P = (1 - (t * (1 / edge)) ** 2) * h**2 * (z * c).exp()
    assert P.degree() == 128
    print("power profile tilt", float(a))
    return P


def physical_tests():
    # Use the weights of physical.py, whose pointwise comparisons must also
    # be checked. The worst budgets on 0 <= b <= 1 are at an endpoint.
    w = json.loads((physical.source / "weights.json").read_text())
    assert field("R")(0) > 0 and field("upper")(0) < 0 and field("lower")(0) > 0
    limits = {
        "R": C,
        "E": B - abs(field("E")(0)),
        "upper": A + field("upper")(0),
        "lower": A - field("lower")(0),
    }
    for k in limits:
        assert sum(ball(x) for x in w[k].values()) + R("1e-40") < limits[k]
    print("all mean shifts through b=1")


def thresholds():
    assert field("R")(0) > 6758
    for rho, high, low in [
        (".0911", 58270000, 7383),
        (".0912", 58250000, 7380),
        (".092", 58200000, 7300),
    ]:
        for b in (ball(rho) / ball(r), R(1)):
            surplus = b * (high + (1 - b) * 6758 * low) - 57850000
            assert surplus > 0
            print("density", rho, "scores", high, low, "b", float(b), "margin", float(surplus))


if __name__ == "__main__":
    assert __debug__
    ctx.prec = 1250
    a, d = target(energy())
    assert a > R("7383.79") and a + d > R("7383.79")
    physical_tests()
    thresholds()
    print("PASS")
