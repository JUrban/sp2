"""Independent check of the combined local energy inequality by interval subdivision."""

import json
from weights_cross import here, D, new, perp, plus, scale, at, sign, zonal, R


def small():
    q, s, neg, f = D.shell_block(json.loads((here / "combined.json").read_text()), R("4.89898"))
    assert q < -R("5.25") and s < 2911 and neg > -R("4.392")
    vec = D.values("0 .00078298 .00265816 .00230067 .04450404 0 .09259332 0")[0]
    assert min(vec) >= 0
    g = plus(*(scale(u, zonal(16, i, 4)) for i, u in enumerate(vec)))
    a = R(".000061")
    assert max(at(g, x) for x in [0, 1, 2]) < a
    rate = R(".0002135")
    b = R(".62") / 4320
    p = plus(
        [a],
        scale(-1, g),
        scale(-1, f),
        scale(-R(".375") / 360, D.W0),
        scale(-b, new),
        scale(rate, perp),
    )
    for k in (-4, -3, -2):
        sign(p, k, k + 1, True)
    loss = at(new, -4) * b
    h = R("4.392") + R("1.189") - 3 - loss + sum(vec) - a
    assert h > R(".09") + rate * 173
    maximum = 0
    for d in range(420, 4321):
        m = 4320 - d
        base = 2911 - R("4.72") * d + R(".006") * d * d
        base += m * (R("6.62") * d / 4320 + h + a * m + rate * (R(".35") * m + 198))
        maximum = max(maximum, base / d)
    assert maximum < R(368, 9) + R(".21")
    print("Combined estimate accepted, maximum cost ratio", maximum)


if __name__ == "__main__":
    small()
