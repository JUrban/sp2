"""Verify the binary reduction for 2+2+6+6. Standard Python."""

from itertools import product, permutations
from pathlib import Path
import json, sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "symmetric"))
from pairs4 import evaluate

if not __debug__:
    raise RuntimeError("Assertions required")
K = (2, 2, 6, 6)


def canonical(t):
    return t ^ 240 if t & 128 else t


V = {v for v in range(128) if (v & 15).bit_count() % 2 == 0}


def q(z):
    b = z & 15
    p = z >> 4
    a = sum(k for i, k in enumerate(K) if b >> i & 1)
    assert a % 4 == 0
    return ((p & ~b).bit_count() + a // 4) % 2


def perp(v, w):
    return q(v ^ w) == (q(v) ^ q(w))


def orbit(T):
    for pi in permutations(range(4)):
        if tuple(K[i] for i in pi) != K:
            continue

        def perm(u):
            return sum(((u >> j) & 1) << pi[j] for j in range(4))

        for mask in range(16):

            def move(t):
                b = perm(t & 15)
                return canonical(b + 16 * (perm(t >> 4) ^ (mask & b)))

            yield tuple(sorted(move(t) for t in T))


def check():
    assert len(V) == 64
    for x in V:
        assert q(x) == q(x ^ 240)
        assert sum(perp(x, w) for w in V) == (64 if not x else 32)
    todo = {(0, z) for z in V if z and not q(z)}
    todo |= {
        tuple(sorted((0, u, v, u ^ v)))
        for u in V
        for v in V
        if u and v and u != v and not (q(u) or q(v) or q(u ^ v))
    }
    assert len(todo) == 35 + 105
    data = json.loads(Path(__file__).with_name("table26.json").read_text())
    rows = list(product(*(range(k + 2) for k in K)))
    costs = []
    choices = []
    for row in rows:
        mask = sum((u > k) << i for i, (u, k) in enumerate(zip(row, K)))
        same = sum((u % 2) << i for i, u in enumerate(row)) & ~mask
        costs.append(sum(k if u > k else 4 * u for u, k in zip(row, K)))
        choices.append({canonical(mask + 16 * (same | (v & mask))) for v in range(16)})
        if costs[-1] % 4 == 0:
            assert all(x in V and 4 * q(x) == costs[-1] % 8 for x in choices[-1])
    F = evaluate(K, data["even"], 4096)
    assert all(v <= 0 for c, v in zip(costs, F) if c >= 16 and c % 8 == 0)
    print("All-even size bound passed.")
    for T, t, W in data["spaces"]:
        O = set(orbit(T))
        assert tuple(T) in O and O <= todo and t in (2048, 4096)
        todo -= O
        H = set(T) if t == 2048 else {x for x in V if all(perp(x, y) for y in T)}
        F = evaluate(K, W, t)
        for c, A, v in zip(costs, choices, F):
            if c >= 16 and A & H:
                assert v <= 0
                if t == 4096 and c % 8:
                    assert v < 0
        print(T, "orbit", len(O), "target", t)
    assert not todo
    print("All 140 subspaces passed.")


if __name__ == "__main__":
    check()
