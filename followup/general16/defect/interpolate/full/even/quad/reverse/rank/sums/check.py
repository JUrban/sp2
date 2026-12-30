"""Standard library replay. Start from this directory. Also run small.py."""

from fractions import Fraction as Q
from pathlib import Path
import sys
import json
from itertools import combinations_with_replacement

sys.path.insert(0, str(Path(__file__).resolve().parent))
import levels as s


def check_tree(piece, node):
    assert type(node) is list
    if type(node[0]) is int:
        s.check_one(piece, node)
        return 1
    return sum(check_tree(part, sub) for part, sub in zip(s.half_pieces(piece), node, strict=True))


def angles():
    data = json.loads(Path("caps.json").read_text())
    bounds = {}
    nleaf = 0
    for t, (K, nodes) in zip(s.tests(), data, strict=True):
        assert type(K) is int and K >= 1
        assert t[0] >= 2 and Q(1, 16) <= t[2] <= t[3] <= 3 and (not t[-1] or t[2] < t[3])
        nleaf += sum(
            check_tree(piece, node) for piece, node in zip(s.pieces(*t, K), nodes, strict=True)
        )
        bounds[t] = K
    print("Angular estimates", len(bounds), "subintervals", nleaf)
    return bounds


def test(T, w, cost):
    C, _ = s.PARAMS[w]
    v = w * w // 2
    num = 0
    least = 1
    t = []
    u = []
    g = []
    for z, q in zip(T, cost, strict=True):
        assert type(q) is int
        G, J = s.row(z, w)
        t.append(Q(q, 100000))
        assert 0 <= t[-1] <= J
        u.append((J - t[-1]) / z[4])
        g.append(G)
    for i, j in combinations_with_replacement(range(len(T)), 2):
        d, l, h, K, B = T[i]
        D, L, H, A, E = T[j]
        if d + D > 15 or 4 * h * H < 1:
            continue
        left = u[i] + u[j] + t[i] / (v * min(A, B)) + t[j] / (v * min(K, E))
        right = 2 + C * g[i] * g[j] / w
        assert left > right, (i, j, left, right)
        num += 1
        least = min(least, left - right)
    a = 16 * (w - 1) * C
    q = (7 * a) // 1024 + 1
    print("w", w, "profiles", len(T), "pair tests", num, "least residual", least)
    print(
        "ordered odd pairs at most", a, "paired points at most", 4320 - q, "suffice for strictness"
    )
    assert q * 1024 > 7 * a


if __name__ == "__main__":
    assert __debug__
    T = list(s.types(angles()))
    for w, t in zip((8, 16), json.loads(Path("transfer.json").read_text()), strict=True):
        test(T, w, t)
    print("PASS")
