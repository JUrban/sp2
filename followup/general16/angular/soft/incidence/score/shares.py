"""One-edge derivatives of the measured surpluses. Exact scalar checks."""

from fractions import Fraction as Q
from math import comb
from pathlib import Path
import runpy
import sys

assert __debug__
other = sys.argv[1:] == ["other"]
M = runpy.run_path(str(Path(__file__).with_name("interpolate.py")))
F, g, ell_over_g = (M[k] for k in ("F", "g", "a"))
alpha = M["P"](Q(4))
beta = Q(1, 50) if other else Q(3, 100)
counts = {
    # Squared distance from the second endpoint to a contact of the first.
    4: {4: 280, 6: 1024, 8: 1710, 10: 1024, 12: 280, 16: 1},
    6: {4: 72, 6: 378, 8: 1080, 10: 1260, 12: 1080, 14: 378, 16: 72},
}


def diagonal(d):
    # This is g^2 times the per-edge surplus.
    x = (d - 4) / 2
    return (1 - x) * M["diagonal"](x)


def triangle(d, b, c):
    # Only d varies. Its direction is from four or six into (4,6).
    def term(s, t, v):
        x, y, z = ((a - 4) / 2 for a in (s, t, v))
        if x >= 1 or y >= 1:
            return Q(0)
        qx = ((1 - x) + (1 - x) ** 3) / 2
        qy = ((1 - y) + (1 - y) ** 3) / 2
        # The invariant opposite distances outside the ring are even, hence
        # the long chord term vanishes. The moving edge always lies in the ring.
        charge = alpha * qx * qy * max(0, 1 - z) ** 4
        return charge - ell_over_g(x) * ell_over_g(y) * F(x, y, v)

    x = (d - 4) / 2
    return g(x) ** 2 * (term(d, b, c) + term(c, d, b) + term(b, c, d))


def derivative(f, origin):
    # Lagrange differentiation at the first equispaced node.
    # After clearing g^2 all degrees are <= 17.
    n = 20
    h = Q(1 if origin == 4 else -1, 16)
    assert f(Q(origin)) == 0
    return (
        sum(Q((-1) ** (j - 1) * comb(n, j), j) * f(origin + j * h) for j in range(1, n + 1))
        * 16
        / g(Q(origin - 4, 2)) ** 2
    )


for origin in counts:
    k = derivative(diagonal, origin)
    assert k >= 0
    print("Moving edge", origin, "diagonal", k)
    for z, m in counts[origin].items():
        v = derivative(lambda t: triangle(t, Q(4), Q(z)), origin)
        assert v >= 0
        # Common contacts are counted once. All other cases occur at both ends.
        k += m * v * (1 if z == 4 else 2)
        print("Triangle", origin, 4, z, "slope", v)
    target = (
        {4: Q(9, 1600), 6: Q(341707, 6220800)} if other else {4: Q(11, 100), 6: Q(98567, 1944000)}
    )[origin]
    print("Total", k, "target", target)
    assert k == target
