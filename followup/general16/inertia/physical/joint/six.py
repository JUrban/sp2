"""Inputs and inequalities in physical space. Only python-flint required."""

from pathlib import Path
import json
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "gaps"))
from gaps import check
import common, physical
from common import R, Q, ball, Poly, ctx, field, kernel, r, integral, radialpoly, volume, moment

raw = json.loads((here / "kernels.json").read_text())
names = ("R", "E", "upper", "lower")
common.raw.update({k: raw[k] for k in names})
gamma = Q(raw["g"])
selector = list(map(Q, raw["w"]))
points = list(map(Q, ("2", "2.1", "2.2241172", "2.2249155", "2.4", "2.6")))
Iplus, Iminus = 630, 338
H = (Iplus + Iminus) // 2
alpha = (Iplus - Iminus) // 2
C, B = 155000000000, 28100


def verify():
    ctx.prec = 960
    assert len(selector) == 6 and gamma > 0
    assert field("R")(0) > 0
    assert 0 < alpha < H <= common.A
    assert Iplus + 7384 < B
    physical.check_profile()
    P = Poly(list(map(ball, physical.h_coeff())))
    assert ball(Q("1.519")) < R(4**7 * common.factorial(7) ** 2) / common.factorial(14) / R.pi()
    assert Q("1.414") ** 2 < 2
    inputs = json.loads((here / "weights.json").read_text())
    for name, N, T, cap in zip(
        names, (144, 384, 1024, 1024), (27, 14, 14, 14), (C, B, Iplus, Iminus), strict=True
    ):
        w = {int(j): ball(value) for j, value in inputs[name].items()}
        assert all(v >= 0 for v in w.values())
        count = 0
        for i, v0 in physical.bins(name, N, T):
            h = sum(v * physical.amount(i, N, j, P) for j, v in w.items())
            assert h > v0, (name, i, h, v0)
            count += 1
        tail = physical.tail(*kernel(name, True), T)
        assert tail < R("1e-40")
        price = sum(w.values()) + tail
        if name != "R":
            price += abs(field(name)(0))
        print(
            name, "positive bins", count, "of", N * T, "price", float(price), "cap", cap, flush=True
        )
        assert price < cap


if __name__ == "__main__":
    assert __debug__
    verify()
    print("PASS")
