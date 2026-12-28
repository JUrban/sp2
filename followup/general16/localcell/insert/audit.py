"""Independent check by rotating the original shells, expanding every image and evaluating at a unisolvent set."""

import sys
import json
from itertools import product, combinations
from math import lcm
from fractions import Fraction
from pathlib import Path
from functools import reduce
from operator import xor

if not __debug__:
    raise RuntimeError("Enable assertions")

folder = Path(__file__).parent
sys.path.insert(0, str(folder.parent))
from coords import inner


# Coordinates in the second frame, multiplied by two.
def change(x):
    return tuple((x[2 * i] + s * x[2 * i + 1]) // 2 for i in range(8) for s in (1, -1))


S, T = [set(map(change, A)) for A in inner()]
assert len(S) == 4320 and len(T) == 61440


def maps(q):
    for c, d in product(range(4, 16), repeat=2):
        f = [(i & 3) ^ (c if i & 4 else 0) ^ (d if i & 8 else 0) for i in range(16)]
        if len(set(f)) == 16 and f[q] == q:
            yield f + [16]


def sign_change(p, q):
    # Use one actual sign set for the stated syndrome. Other choices differ
    # by a code sign change of the lattice.
    for m in range(5):
        for v in combinations(range(1, 16), m):
            if m % 2 == p and reduce(xor, v, 0) == q:
                return [-1 if i in v else 1 for i in range(16)]
    raise ValueError


def allowed(a, sign):
    if min(a) >= 0 and sum(a) == 1:
        return True
    if a[0] == -125 and a[16] == 148 and a[1:16] == [0] * 15:
        return True
    if (
        sorted(a) == [-1] + [0] * 15 + [1]
        and a.index(1) in (1, 2)
        and a.index(1) < a.index(-1) < 16
    ):
        return True
    # Both integral and doubled factors are tested against the actual shells.
    for k in (1, 2):
        vec = [-k * x * z for x, z in zip(a, sign)]
        if a[-1] == 0:
            vec[0] += 4
            if tuple(vec) in S:
                return True
        if a[-1] * k == 6 and tuple(vec) in T:
            return True
    return False


def evaluate(P, z):
    return sum(
        c * sum(x * y for x, y in zip(a, z)) * sum(x * y for x, y in zip(b, z)) for c, a, b in P
    )


def check(p, q, rows):
    G = list(maps(q))
    signs = sign_change(p, q)
    D = lcm(200, *(m.denominator for m, _, _ in rows))
    P = []
    for m, a, b in rows:
        assert m > 0 and len(a) == len(b) == 17
        for g in G:
            h = [g.index(i) for i in range(17)]
            u, v = ([r[i] for i in h] for r in (a, b))
            assert allowed(u, signs) and allowed(v, signs)
            P.append((int(m * D), u, v))
    # A homogeneous quadratic in 17 variables is determined by these 153 values.
    for i in range(17):
        for j in range(i, 17):
            z = [0] * 17
            z[i] = z[j] = 1
            g = z[16]
            w = (2 * g, g, g, 0)
            target = 200 * (3 * g * g - sum(y * y for y in z[:16])) - sum(
                (2 * y - b) ** 2 for y, b in zip(z, w)
            )
            assert 200 * evaluate(P, z) == D * len(G) * target
    print(p, q, "checked", len(P), "terms at 153 arguments")
    return len(P)


if __name__ == "__main__":
    data = {(p, q): [] for p in (0, 1) for q in range(5)}
    with (folder / "products.jsonl").open() as f:
        for line in f:
            p, q, m, a, b = json.loads(line)
            data[p, q].append((Fraction(m), a, b))
    n = sum(check(*k, d) for k, d in data.items())
    print(n, "terms passed")
