"""Integer pair tests, including the subspaces of good labels for four equal blocks."""

from itertools import product, permutations, combinations_with_replacement
from math import comb, prod
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Assertions required")
root = Path(__file__).parent


def matrix(k):
    def entry(a, i):
        if i == 0:
            return 1
        if i > k:
            return 1 if a <= k else -1
        if a > k:
            return 0
        return sum((-1) ** j * comb(a, j) * comb(k - a, i - j) for j in range(i + 1))

    return [[entry(a, i) for i in range(k + 2)] for a in range(k + 2)]


def evaluate(m, W, target):
    assert all(type(u) == int and u >= 0 for u in W) and W[0] > 0
    assert len(W) == prod(k + 2 for k in m)
    V = W.copy()
    stride = 1
    for k in reversed(m):
        A = matrix(k)
        block = stride * (k + 2)
        for t in range(0, len(V), block):
            for i in range(t, t + stride):
                v = V[i : i + block : stride]
                V[i : i + block : stride] = [sum(x * y for x, y in zip(row, v)) for row in A]
        stride = block
    assert V[0] <= target * W[0]
    return V


def sq(x):
    return ((x | (x >> 4)) & 15).bit_count() % 2


def orth(v, u):
    return sq(v ^ u) == (sq(v) ^ sq(u))


def spaces():
    S = {(0,)}
    for _ in range(3):
        L = set()
        for P in S:
            for x in range(P[-1] + 1, 256):
                if not any(sq(x ^ u) for u in P):
                    L.add(tuple(sorted(P + tuple(x ^ u for u in P))))
        S = L
        if _ >= 1:
            yield from S


def orbit(T):
    def apply(t, i):
        return sum(((i >> j) & 1) << t[j] for j in range(4))

    for p in permutations(range(4)):
        row = [apply(p, x) + 16 * apply(p, x >> 4) for x in T]
        for s in range(16):
            yield tuple(sorted(x ^ ((s & x) << 4) for x in row))


def verify():
    m = (4, 4, 4, 4)
    data = json.loads((root / "table4.json").read_text())
    rows = list(product(range(6), repeat=4))
    costs = [sum(1 if i == 5 else i for i in row) for row in rows]
    V = evaluate(m, data["even"], 4096)
    assert all(v <= 0 for c, v in zip(costs, V) if c >= 4 and c % 2 == 0)
    possibilities = []
    for row in rows:
        mask = sum((u == 5) << j for j, u in enumerate(row))
        same = sum((u % 2) << j for j, u in enumerate(row)) & ~mask
        possibilities.append({mask + 16 * (same | (a & mask)) for a in range(16)})
    todo = set(spaces())
    assert len(todo) == 1575 + 2025
    totals = {}
    for T, target, W in data["spaces"]:
        O = set(orbit(T))
        assert tuple(T) in O and O <= todo
        todo -= O
        assert target in (2048, 4096)
        H = set(T) if target == 2048 else {v for v in range(256) if all(orth(v, t) for t in T)}
        V = evaluate(m, W, target)
        for c, A, v in zip(costs, possibilities, V):
            if c >= 4 and H & A:
                assert v <= 0
                if c % 2 == 1 and target == 4096:
                    assert v < 0
        tag = (len(T), target)
        totals[tag] = totals.get(tag, 0) + len(O)
    assert not todo
    print("Subspaces by size and target", totals)
    print("All 3600 subspaces and the even-cost bound passed.")


if __name__ == "__main__":
    verify()
