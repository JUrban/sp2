"""Harmonic sampling from quadratic packing weights in dimension 16."""

from pathlib import Path
import sys
from math import comb, factorial

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "genuine"))
import config_new as cfg
import sampling

from common import R, Poly, ctx, ball, q, delta, wide, volume, r

I = 22
J = 192
sampling.Jphys = I
assert sampling.Jmax == J


def moment(d, n=64):
    z = (2 * ball(q)).sqrt() * R.pi()
    y = ball(delta)
    c = [
        5040 * (-1) ** i * z ** (d + 2 * i) / factorial(i) / factorial(i + d + 7)
        for i in range(n + 1)
    ]
    tail = abs(c[-1]) * (1 + y) ** (d + 2 * n) * 2
    assert (z * (1 + y)) ** 2 / ((n + 1) * (n + d + 8)) < R(".5")
    dim = comb(d + 15, 15) - comb(d + 13, 15)
    assert tail < R("1e-50")
    rem = 256 * volume() * dim * ball(r) * tail * (2 + tail)
    g = []
    for i in range(n):
        g.extend([c[i] * sum(8 * c[j] / ((8 + i + j + d) * (9 + i + j + d)) for j in range(n)), 0])
    h = (256 * volume() * dim * ball(r)) * Poly([0] * d + g)(Poly([1, y]))
    return h, rem


def projections():
    ctx.prec = 400
    assert (1 - delta) ** 2 * q < q - wide < q + wide < (1 + delta) ** 2 * q
    v = [moment(i) for i in range(I + 1)]
    for j in range(J + 1):
        block = {}
        for a, (h, rem) in zip(sampling.products(j), v):
            for d, coeff in a.items():
                if d > J or not coeff:
                    continue
                prev, err = block.get(d, (Poly([0]), R(0)))
                block[d] = prev + ball(coeff) * h, err + ball(coeff) * rem
        yield j, block


def costs():
    best = {}
    for j, block in projections():
        for d, (h, rem) in block.items():
            lo = h[0] - sum(map(abs, h.coeffs()[1:])) - rem
            if lo > 0:
                raw = (h[0] + rem) / lo**2
                k = int((raw * 1000).upper().ceil().unique_fmpz()) + 1
                assert raw < R(k) / 1000
                if d not in best or k < best[d][0]:
                    best[d] = k, j
    return [best[d] for d in range(J + 1)]


def report():
    best = costs()
    print("first bounds (thousandths, j)", best[:16])
    print("highest", max(best), "above degree 3", max(best[4:]), "above degree 4", max(best[5:]))
    print(
        "d=9,10 exact improvement over 237 and 238 by factors",
        *[float(x * 1000 / y[0]) for x, y in zip((237, 238), best[9:11])],
    )


if __name__ == "__main__":
    assert __debug__
    report()
