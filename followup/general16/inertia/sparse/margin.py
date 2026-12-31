"""Exact scalar replay for the proof using the invariant measure on defects."""

from fractions import Fraction as Q
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from angular import interpolation, zonal
from estimates import budget, root_up

M = 4320


def opposite():
    nodes = [1 - Q(i, 4) for i in range(9)]
    reduced = nodes[:1] + nodes[2:]
    b = interpolation(reduced, [M] + [0] * 7)
    c = interpolation(reduced, [0] * 7 + [M])
    limit = interpolation(nodes, [2] + [0] * 7 + [-2])
    for j in range(4):
        a = interpolation(nodes, [int(i == j) - int(8 - i == j) for i in range(9)])
        assert not any(a[::2])
    assert limit == [2 * (x - y) / M for x, y in zip(b, c)] + [0]
    assert all(x > 0 for x in b)
    assert all(y <= 16 * x / M for y, x in zip(limit, b))
    print("opposite-view limit coefficients", *limit)
    print("largest multiplier relative to b", max(M * y / x for y, x in zip(limit, b)), "/ M")
    # Check the normalization of all eight Gegenbauer expansions at one.
    assert all(zonal(j, 1) == 1 for j in range(9))


def inward():
    assert 4 * 8 < 36
    cap = Q(7, 192)
    # First error term is the Gram energy divided by M.
    gram = 2 + Q(540**2 * 174 * 5, 768 * M)
    assert gram < 80
    print("Gram ratio", gram, "< 80")
    shift = sum(w * j**2 for j, w in [(1, 2), (2, 1)]) * 16
    assert shift == 96
    incoming = 2 * Q(".001") + Q(".015")
    charge = 6 * budget * shift * Q(80, M)
    final = (root_up(incoming) + root_up(charge)) ** 2
    print("incoming", incoming, "marked", charge)
    print("combined upper", final, "< .021 <", cap)
    assert final < Q(".021") < cap


if __name__ == "__main__":
    assert __debug__
    opposite()
    inward()
    print("PASS")
