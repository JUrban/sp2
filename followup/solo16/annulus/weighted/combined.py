"""A single comparison for n<=3900, permitting all contact angles."""

from weights import home, D, Q, x, R, F, L
import json
from math import prod

# Zonal coefficients starting with the constant bound, in units of 10^-8.
coeff = [6100, 78298, 265816, 230067, 4450404, 0, 9259332, 0]


def check():
    (f, g, h), (u, v, t) = D.reconstruct(json.loads((home / "combined.json").read_text()))
    a, b = divmod(-g, -x * (x + 1) ** 2 * (x + 2) ** 2 * (x + 3) ** 2)
    assert not b and Q(4899, 1000) ** 2 > 24
    D.sturm(a, -Q(4899, 1000), 0)
    a, b = divmod(-h, (1 - x) * (x + 6) * prod((x + i) ** 2 for i in range(5)))
    assert not b
    D.sturm(a, -6, 1)
    v1 = 4320 * u + 61440 * v
    v2 = 4320 * v + 61440 * t
    assert 2 * v2 - h(6) == 1
    assert 2 * v1 - f(4) - f(-4) < -Q(525, 100)
    assert 4320 * (f(4) + f(-4) - v1) + 61440 * (h(6) - v2) < 2911
    assert -f(-4) < Q(4392, 1000)
    c = [Q(i, 10**8) for i in coeff]
    Z = D.basis(1, 7)
    G = sum(c[j] * Z[j](x / 4) for j in range(1, 8))
    assert min(c) >= 0 and max(G(k) for k in [0, 1, 2]) < c[0]
    P = f + Q(375, 360000) * D.W + Q(62, 432000) * R - L * F + G
    D.sturm(c[0] - P, -4, -1)
    assert R(-4) == Q(19440, 43)
    return c[0], sum(c[1:])


def low():
    c, H = check()
    # Worst case at U=n. Account for the sign of the quadratic term.
    assert min(D.mark(d + 1) - D.mark(d) for d in range(420, 4320)) > -Q(9, 100)
    assert Q(4392 + 1189, 1000) - 3 - Q(62, 432000) * R(-4) - c - L * Q(2, 100) * 8640 > Q(9, 100)
    best = Q(100)
    for n in range(3901):
        d = 4320 - n
        K = (Q(35, 100) * n + 198) * n
        shell = (
            2911 - Q(525, 100) * d + Q(6, 1000) * d * d + Q(4392, 1000) * n + (c * (n - 1) + H) * n
        )
        loss = shell + Q(53, 100) * d + Q(1189, 1000) * n + L * K
        loss += (Q(662, 100) * n * d - 6 * 2160 * n - Q(62, 100) * R(-4) * n) / 4320
        gap = Q(368, 9) + Q(71, 100) - loss / d
        assert gap > Q(1, 2), (n, gap)
        if gap < best:
            best = gap
            loc = n
    print("All 3901 smaller contact counts passed, least margin", best, "at", loc)


if __name__ == "__main__":
    low()
