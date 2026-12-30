"""First-order test on squared-length dilation of the Barnes-Wall packing."""

from fractions import Fraction as Q
from math import prod

assert __debug__
C = Q(24576, 5)
for u in [8, 12]:
    alpha, beta = (Q(3, 1000), Q(3, 100)) if u == 8 else (Q(1, 320), Q(1, 50))
    roots = [-4, -4, -2, -1, 0, 1] + [0 if u == 8 else -2]
    scale = 576000 if u == 8 else 1105920

    def poly(t):
        return prod(t - x for x in roots) / scale

    def dprice(d):
        t = 4 - Q(d, 2)
        return -sum(
            prod(t - y for j, y in enumerate(roots) if j != i) for i in range(len(roots))
        ) / (2 * scale)

    assert poly(Q(2)) == alpha
    assert poly(Q(4)) == 1 - 280 * alpha
    nu = {6: 1024, 8: 1710, 10: 1024, 12: 280, 16: 1}
    rates = {s: 4320 * n * s * dprice(s) for s, n in nu.items()}
    edge = -8 * alpha * 4320 * 280
    full = edge + sum(rates.values())
    diag = 4320 * (-8 + 2 * beta)
    ratio = 1 - (full - diag) / (8 * C)
    # First-order effect per inward unit of squared length at six.
    # A new common leg has q' = -1/2 in x, and occurs in both orders of the
    # edge between each common center and one endpoint, per oriented pair.
    gap = alpha * 36 + 72 * dprice(6) - Q(256, 6**5) - beta / 2
    print("Switch", u, "edge derivative", edge)
    print("Chords", " ".join(f"{d} -> {v}" for d, v in rates.items()))
    print("Total", full, "diagonal", diag, "retained at C", ratio)
    print("Compression gap at six", gap, "remaining with 320/9", ratio - gap * Q(320, 9) * 2160 / C)
