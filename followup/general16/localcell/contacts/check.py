"""The contact-count threshold and two exact local calculations. Standard library only."""

import sys
import json
from itertools import combinations
from functools import reduce
from operator import xor
from pathlib import Path
from fractions import Fraction as F
from collections import Counter

if not __debug__:
    raise RuntimeError("Enable assertions")

folder = Path(__file__).parent
sys.path.insert(0, str(folder.parent))
from coords import inner


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def det(A):
    B = [list(map(F, row)) for row in A]
    v = 1
    for i in range(len(B)):
        j = next(j for j in range(i, len(B)) if B[j][i])
        if i != j:
            v = -v
            B[i], B[j] = B[j], B[i]
        p = B[i][i]
        v *= p
        for j in range(i + 1, len(B)):
            q = B[j][i] / p
            B[j] = [x - q * y for x, y in zip(B[j], B[i])]
    return v


def change(x):
    return tuple((x[2 * i] + s * x[2 * i + 1]) // 2 for i in range(8) for s in (1, -1))


def spreads():
    L = [set(a) for a in combinations(range(1, 16), 3) if reduce(xor, a) == 0]
    V = set(range(1, 16))

    def go(A, I):
        if not A:
            yield frozenset(I)
            return
        for i, u in enumerate(L):
            if min(A) in u and u <= A:
                yield from go(A - u, I + [i])

    P = list(go(V, []))
    assert len(set(P)) == len(P) == 56
    assert all(sum(i in a for a in P) == 8 for i in range(35))
    assert all(
        (sum(i in a and j in a for a in P) > 0) == L[i].isdisjoint(L[j])
        for i, j in combinations(range(35), 2)
    )
    print("spreads", len(P))
    masks = [sum(1 << j for j in J) for J in L]
    words = [u for u in range(1 << 16) if u % 2 == 0]
    n = Counter(sum((u & v).bit_count() % 2 for v in masks) for u in words)
    assert n[0] == 16 and min(k for k in n if k) > 6
    print("line parity weights", sorted(n.items()))


def main():
    S0 = inner()[0]
    S = set(map(change, S0))
    assert len(S) == 4320
    q = (3, -1, 1, 1, 1, 1, 1, 1) + (0,) * 8
    D = [s for s in S if dot(q, s) > 8]
    M = [s for s in S if dot(q, s) == 8]
    assert len(D) == 8 and len(M) == 252
    assert all(sum(v) == 6 * t for v, t in zip(zip(*D), q))
    assert all(dot(q, s) % 4 == 0 for s in S)
    counts = Counter(dot(q, s) // 4 for s in S)
    assert counts == {-3: 8, -2: 252, -1: 1080, 0: 1640, 1: 1080, 2: 252, 3: 8}
    print("products", sorted(counts.items()))
    rows = [tuple(r) for r in json.loads((folder / "shared.json").read_text())]
    assert len(rows) == 16 and set(rows) <= set(M)
    signed = det(rows) / 2**16
    assert abs(signed) == 32
    print("shared sites determinant", signed)
    # Independent moments for two distinct-coordinate monomials and a triple.
    for exps, k in [
        ([2], 1080),
        ([4], 720),
        ([2, 2], 240),
        ([6], 720),
        ([4, 2], 144),
        ([2, 2, 2], 48),
    ]:
        v = sum(
            F(reduce(lambda a, i: a * s[i] ** exps[i], range(len(exps)), 1), 2 ** sum(exps))
            for s in S
        )
        assert v == k, (v, k)
    b = F(1, 2)
    assert 2160 * (F(8, 3) * b - 3 * b * b) > 9 * (F(64, 9) - 4) * (F(64, 9) - b) ** 2
    print("moment estimates passed")
    spreads()


if __name__ == "__main__":
    main()
