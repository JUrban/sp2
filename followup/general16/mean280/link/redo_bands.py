"""Independent check by forward evaluation. Standard library only."""

import json, sys
from fractions import Fraction as Q
from functools import lru_cache as memo
from pathlib import Path
from math import comb, factorial

sys.path.insert(0, str(Path(__file__).resolve().parent))
from second import value, check, capden


def interpolate(vals):
    # Newton forward formula on the grid 0,1/5,...,1 followed by conversion to Bernstein coefficients.
    arr = list(vals)
    y = [Q(0)] * 6
    factor = [Q(1)]
    for j in range(6):
        for i, k in enumerate(factor):
            y[i] += k * arr[0] / factorial(j)
        factor = [5 * s - j * t for s, t in zip([0] + factor, factor + [0])]
        arr = [v - u for u, v in zip(arr, arr[1:])]
    return [sum(c * comb(i, j) / comb(5, j) for j, c in enumerate(y[: i + 1])) for i in range(6)]


def redo(dat):
    h, w, N, k0, K, codes = dat
    assert min(codes) >= 0 and len(codes) == 15
    a = 1 - (4 + Q(w, 1000)) / 8
    c = 1 - 2 / (4 + Q(h, 1000))
    assert Q(495, 1000) <= a <= Q(1, 2) <= c < Q(505, 1000)
    D = (c - a) ** 2 / (2 - 2 * c)
    L = lambda t: 2 * a * a / (1 + t)
    assert (c + D) ** 2 < L(c) * (1 - D) ** 2
    B = [Q(v, 10**12) for v in codes]
    b = B[:8]
    g = B[8:-2]
    A, eta = B[-2:]
    assert N > 0 or not eta
    W = 1 + sum(g) - (2 * k0 - 1) * A
    assert W > 0

    @memo(None)
    def H(t):
        v = (t - a * a) / (1 - a * a)
        u = (t - c * c) / (1 - c * c)
        return interpolate([A + value((i * v + (5 - i) * u) / 5, 15, g) for i in range(6)])

    @memo(None)
    def F(t):
        return eta - value(t, 16, b)

    pieces = check(F, -Q(1), c, 8) + check(lambda t: F(t) - W, a, c, 8)
    nodes = [2 * a * a / (c + (1 - c) / i) - 1 for i in range(1, 16)] + [2 * a * a / (c + D) - 1]
    for j, (l, r) in enumerate(zip(nodes, nodes[1:]), 1):
        assert l < r
        for i in range(6):
            pieces += check(lambda t: F(t) - j * H(t)[i], l, r, 8)
    third = Q(1, 3)
    proj = lambda t: (c + D - L(t)) / (1 - L(t) - D)
    assert 1 - L(nodes[-1]) - D > 0 and proj(nodes[-1]) == 0
    assert Q(1, 5) <= proj(third) <= Q(11, 50) and proj(c) <= Q(27, 100)
    for left, right, d, edge in ((nodes[-1], third, 3, 0), (third, a, 4, 0), (a, c, 4, W)):
        assert left < right

        @memo(None)
        def pair(t):
            s = proj(t)
            v = (1 + t) * (1 - D - L(t))
            den = (1 - 14 * s**2 if d == 3 else 1 + 2 * s - 16 * s**2) * v**2
            # Reuse the spherical LP formula from the exact-radius case with product r/(1+2r)=s.
            ratio = capden(s / (1 - 2 * s), d)
            return den, ratio

        for i in range(6):

            def P(t):
                den, ratio = pair(t)
                assert den > 0
                return den * (F(t) - edge - ratio * H(t)[i])

            pieces += check(P, left, right, 10)
    upper = sum(b) + (N - 1) * eta + k0 * k0 * A
    assert upper < Q(K)
    print("radii", h, w, "N", N, "k0", k0, "upper", upper, "<", K, "pieces", pieces, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for d in json.loads(Path(__file__).with_name("bands.json").read_text()):
        redo(d)
