"""Independent check of partner bounds with fractions, Bernstein signs and quadratic roots."""

from fractions import Fraction as R
from pathlib import Path
from math import floor, ceil, isqrt
import json, sys

where = Path(__file__).resolve().parent
from heights_cross import limits, prices, c

sys.path.insert(0, str(where.parent / "weighted"))
from weights_cross import star, new, perp, D, plus, scale, at, sign, zonal
from energy_cross import J

eta = R(".0002135")
Y, B, C, E = D.values("""
.01408101 .30046749 0 3.37134492 6.24596486 7.43100070 19.18973033 16.44435598
.038207 .722897422 0 7.573468191 16.957635737 13.526626629 52.099629795 0
.00000001 .0022592490 .0099817727 .0180739918 .1613103766 0 .3980385917 0
.00000001 .0027614834 .0122007359 .0220918676 .1971699179 0 .4865231741 0
""")
points = [-1, 0, 1, 2]


def subtract(v):
    assert len(v) == 8 and min(v) >= 0
    r = plus([v[0]], *(scale(-b, zonal(16, j, 4)) for j, b in enumerate(v) if j))
    assert min(at(r, i) for i in points) > 0
    return r


def polys():
    assert c == R("1.93")
    m = subtract(Y)
    sign(m, -4, -2, True)
    sign(plus(m, [R("-10.6"), R("-5.3")]), -2, -c, True)
    assert sum(Y[1:]) + 4319 * Y[0] < 115 and Y[0] * R("3.34") < 1
    assert 299 + 115 * R("3.34") < 700
    assert R("5.3") * (2 - c) * 470 < 45 * (2 + c)
    extra = plus(scale(R(".375") / 360, D.W0), scale(R(".62") / 4320, new), scale(-eta, perp))
    for j, row in enumerate([B, C, E]):
        if not j:
            raw = star
        else:
            file = where / "combined.json" if j == 1 else where.parent / "segments" / "joint.json"
            q, s, neg, f = D.shell_block(json.loads(file.read_text()), R("4.89898"))
            assert q < [0, R("-.65"), R("-.90")][j] and s < [0, 625, R("33.65")][j]
            assert -neg < [0, R("1.087"), R("2.6")][j]
            raw = plus(f, extra)
        # Work in the inner product, which is the negative of the parameter.
        h = plus(raw, scale(-1, subtract(row)))
        assert R("2.828427125") ** 2 > 8 > R("2.82") ** 2
        sign(scale(-1, h), -R("2.828427125"), -c, True)
        a, b = -R("3.66"), -R("2.82")
        sign([-(i + 1) * v for i, v in enumerate(h[1:])], a, b, True)
        sign([i * (2 - i) * v for i, v in enumerate(h) if i], a, b, True)
        yield h


def envelope(g, h):
    r = h * h - 8
    assert r > 0
    n = 0
    y = 8
    while y >= r:
        y -= r
        n += 1
    x = R(isqrt(ceil((y + 8) * 2**80)) + 1, 2**40)
    assert y + 8 < x * x and x < R("3.66")
    return n * max(0, at(g, -h)) + max(0, at(g, -x))


def endpoint(t, H, v):
    # v*U - B[0]*(U-1)*U <= n*(t-H)
    n = 4320 - t
    if n * (v - (n - 1) * B[0]) <= n * (t - H):
        return n
    if t <= H:
        return 0
    a = B[0]
    b = v + a
    d = n * (t - H)
    disc = b * b - 4 * a * d
    assert disc > 0
    root = R(isqrt(floor(2**72 * disc)), 2**36)
    u = floor((b - root) / (2 * a))
    assert 0 <= u < n and u * (b - a * u) <= d < (u + 1) * (b - a * (u + 1))
    return u


def verify():
    p, f, g = polys()
    assert prices[limits.index(366)] == 700 and prices[limits.index(354)] > 299
    fee = R("631.8") - sum(B[1:])
    assert fee - 4319 * B[0] > envelope(p, R("3.66")) and B[0] < 1
    assert min(y - x for x, y in zip(J, J[1:])) > -R(".09")
    loss = R(".62") * at(new, -4) / 4320
    j = 0
    maxcost = R(0)
    for x, prev in zip(limits, [R(0)] + prices):
        if x > 354:
            break
        cap = R(x, 100)
        rate = fee - envelope(p, cap)
        assert rate > B[0] * 4319
        amount = R("1.087") + sum(C[1:]) + envelope(f, cap)
        legacy = R("2.6") + sum(E[1:]) + envelope(g, cap)
        term = R("1.189") - 3 - loss
        assert min(amount, legacy) + term + eta * (R(".35") * 4020 + 198 - R(".02") * 8640) > R(
            ".09"
        )
        count = 0
        for t in range(1, 300):
            u = endpoint(t, prev, rate)
            if u < 235:
                continue
            assert t > 1
            n = 4320 - t
            joint = min(
                625 - R(".65") * t + amount * u + C[0] * u * (u - 1),
                R("33.65") - R(".9") * t + legacy * u + E[0] * u * (u - 1),
            )
            cost = (
                joint
                + R(".006") * t * t
                + R(".53") * t
                + J[t + u]
                + term * u
                + R("6.62") * n * t / 4320
            )
            cost += eta * ((R(".35") * n + 198) * u + R(".02") * (n - u) * (t + u))
            assert cost / t < R(368, 9) + R(".21")
            count += 1
            if cost / t > maxcost:
                maxcost = cost / t
                loc = cap, t, u
        j += count
        print("At", cap, "endpoints", count)
    print(
        "Compared", j, "endpoints. Maximum times 10^9, rounded up", ceil(10**9 * maxcost), "at", loc
    )


if __name__ == "__main__":
    verify()
