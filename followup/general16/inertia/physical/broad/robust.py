"""A wider wave and a polynomial minorant on the 716 locations.

Read profilewave.tex for the construction. Set all parameters before
importing the derived routines. Run as a fresh Python process.
"""

from pathlib import Path
import json
import sys
from fractions import Fraction as Q

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "lens"))
import common

narrow = "--narrow" in sys.argv
if not narrow:
    common.L = 70
    common.delta = Q(".0461")
    common.wide = Q(".2")

import sampling

if not narrow:
    sampling.Jmax = 190

from common import (
    R,
    ball,
    ctx,
    model,
    field,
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
    wave,
    L,
)
from angular import evaluate
from score import scalar, disk


def minorant(co, s):
    t = R.pi() ** 2 * s
    a, b = R(1), 1 - t / 8
    acc = co[0] + co[1] * b
    for j in range(1, len(co) - 1):
        a, b = b, ((2 * j + 8 - t) * b - j * a) / (j + 8)
        acc += co[j + 1] * b
    return acc * (-t / 2).exp()


def make_test(base, costs):
    rr = ball(r)
    g = ball(gamma)
    t = 5427
    p, z, _ = radialpoly()
    zp = disk(z * p)
    p2 = disk(p * p)
    R0 = field("R")
    E = field("E")
    upper = field("upper")
    lower = field("lower")
    # At b=1 with unit atom at zero.
    cD = 1 / (4 * g) + (2 * B * ball(E1) + (B + A + 7384) * ball(E2)) / (2 * DSTAR)
    c1 = C + B * DSTAR / ball(E1)
    c2 = (B + A + 7384) * DSTAR / (2 * ball(E2))
    offset = -t * t - g * rr * integral(z * p * p) - 10 - (cD + c1 + 2 * c2) * R("1e-8")
    cm = R0(0) + g * A * A
    assert len(base) == len(costs) == L

    def test(value):
        s = ball(value)
        assert s > 0 and s < ball(Q("32.4185"))
        if abs(s - ball(q)) >= ball(wide):
            w = x = R(0)
        else:
            assert abs(s - ball(q)) < ball(wide - Q(".001"))
            w = (-3 * (s - ball(q))).exp()
            x = ((s / ball(q)).sqrt() - 1) / ball(delta)
        low = sum(
            2 * t * a * w * x**i - b * w**2 * x ** (2 * i)
            for i, (a, b) in enumerate(zip(base, costs))
        )
        k = R0(s)
        return (
            low
            - cm * w * w
            + 2 * g * rr * w * zp(s)
            - rr * k * p2(s)
            - cD * k**2
            - c1 * (E(s) - w) ** 2
            - c2 * ((upper(s) - w) ** 2 + (lower(s) - w) ** 2)
        )

    return offset, test


def run():
    assert __debug__ and not narrow
    S, loss, M, base, costs = evaluate(False, maxcost=57)
    m, right = scalar()
    assert abs(m - M) < R("1e-18")
    offset, test = make_test(base, costs)
    co = list(map(ball, json.loads((here / "minor.json").read_text())))
    assert len(co) == 80
    actual = lower = offset
    diffs = []
    for j, (s, weight) in enumerate(model()):
        top = test(s)
        bot = minorant(co, ball(s))
        diffs.append(top - bot)
        actual += ball(weight) * top
        lower += ball(weight) * bot
    compare = 2 * 5427 * S - 5427**2 - loss - right
    print("offset, actual, lower", *map(float, [offset, actual, lower]))
    print("smallest absolute slack", float(min(x.lower() for x in diffs)))
    assert abs(actual - compare) < R("1e-16")
    assert all(x > 0 for x in diffs)
    assert lower > 189000
    assert actual > 767000
    assert offset > -57850000
    print("PASS")


if __name__ == "__main__":
    run()
