"""Exact mean degree checks for marked edges. See bands.md."""

from fractions import Fraction
from math import comb
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_rate import P, Q, t, check, zonal


def cap(a, c):
    D = (c - a) ** 2 / (2 * (1 - c))
    Y = 2 * a * a / (c + D) - 1
    assert (c + D) ** 2 < (1 - D) ** 2 * 2 * a * a / (1 + c)
    nodes = [2 * a * a * j / (1 + (j - 1) * c) - 1 for j in range(1, 16)] + [Y]
    for j in range(1, 16):
        yield nodes[j - 1], nodes[j], j, 1
    x = (c + D) * (1 + t) - 2 * a * a
    y = (1 - D) * (1 + t) - 2 * a * a
    b = Q(1, 3)
    assert y(Y) > 0 and x(Y) == 0
    assert Q(1, 5) <= x(b) / y(b) <= Q(11, 50) and x(c) / y(c) <= Q(27, 100)
    yield Y, b, 14 * (y - x) * (2 * y + 15 * x), y * y - 14 * x * x
    U = 28 * (y - x) * (y + 16 * x)
    V = y * y + 2 * y * x - 16 * x * x
    yield b, a, U, V
    yield a, c, U, V


def bernstein(p, l, r, n=5):
    assert p.degree() <= n
    for i in range(n + 1):
        yield sum(
            p[j]
            / comb(n, j)
            * sum(comb(i, k) * comb(n - i, j - k) * r**k * l ** (j - k) for k in range(j + 1))
            for j in range(n + 1)
        )


def verify(h, w, N, k0, K, row):
    scale = 10**12
    assert len(row) == 15 and min(row) >= 0
    assert min(h, w) >= 0 and max(h, w) <= 40
    a = Q(1, 2) - Q(w, 8000)
    c = 1 - Q(2000, 4000 + h)
    assert c * c < a < c
    b = row[:8]
    g = row[8:13]
    A, eta = row[13:]
    assert N > 0 or not eta
    F = eta - zonal(t, b, 16)
    H = A + zonal(t, g, 15)
    L = scale + sum(g) + (1 - 2 * k0) * A
    assert L > 0
    leaves = check(F, Q(-1), c) + check(F - L, a, c)
    coeff = list(bernstein(H, (t - c * c) / (1 - c * c), (t - a * a) / (1 - a * a)))
    for l, r, u, v in cap(a, c):
        assert l < r
        if type(v) is P:
            leaves += check(v, l, r)
            leaves += check(u, l, r)
        else:
            assert v > 0 and u > 0
        T = F - L if l == a else F
        for d in coeff:
            leaves += check(v * T - u * d, l, r)
    ceiling = Q(sum(b) + A * k0 * k0 + (N - 1) * eta, scale)
    assert ceiling < Q(str(Fraction(K)))
    print("radii", h, w, "N", N, "k0", k0, "upper", ceiling, "<", K, "leaves", leaves, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for d in json.loads(Path(__file__).with_name("bands.json").read_text()):
        verify(*d)
