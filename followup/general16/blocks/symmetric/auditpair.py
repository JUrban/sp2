"""Independent Walsh check and enumeration by generating ordered bases."""

from math import prod
from functools import lru_cache, reduce
from itertools import product, permutations, combinations_with_replacement
from pathlib import Path
import numpy as np
import sys, json

root = Path(__file__).parent
sys.path.insert(0, str(root.parent / "last"))
from cross import pairmat

if not __debug__:
    raise RuntimeError("Assertions required")


@lru_cache(None)
def matrix(k):
    return pairmat(k)


def pair(m, V, t):
    assert (
        len(V) == prod(k + 2 for k in m) and all(type(x) == int and x >= 0 for x in V) and V[0] > 0
    )
    Y = np.array(V, object).reshape(tuple(k + 2 for k in m))
    for k in m:
        Y = np.tensordot(Y, matrix(k), axes=(0, 0))
    assert Y.size == len(V) and Y.flat[0] <= t * V[0]
    return Y


def verify():
    P = json.loads((root / "table4.json").read_text())
    D = (4,) * 4
    rows = list(product(range(6), repeat=4))
    C = np.array([sum(1 if i == 5 else i for i in row) for row in rows])
    even = pair(D, P["even"], 4096).ravel()
    assert max(even[(C >= 4) & (C % 2 == 0)]) <= 0
    # pair a sector bit and parity into a symbol from 0 to 3
    labels = list(product(range(4), repeat=4))

    def encode(u):
        return sum(((s & 1) << i) + ((s >> 1) << (4 + i)) for i, s in enumerate(u))

    sym = {encode(u): u for u in labels}
    q = [sum(bool(i) for i in sym[x]) % 2 for x in range(256)]
    compatible = [
        [
            i
            for i, t in enumerate(rows)
            if all((a > 4) == bool(j & 1) and (a > 4 or a % 2 == j >> 1) for a, j in zip(t, u))
        ]
        for u in (sym[x] for x in range(256))
    ]
    groups = []
    for p in permutations(range(4)):
        for choice in product([0, 2], repeat=4):
            groups.append(
                [
                    encode([u[i] ^ (z if u[i] & 1 else 0) for i, z in zip(p, choice)])
                    for u in (sym[x] for x in range(256))
                ]
            )
    covered = set()
    for T, t, Y in P["spaces"]:
        assert t in (2048, 4096)
        H = T if t == 2048 else [x for x in range(256) if all(q[x ^ v] == q[x] for v in T)]
        W = pair(D, Y, t).ravel()
        for x in H:
            for i in compatible[x]:
                if C[i] >= 4:
                    assert W[i] <= -(q[x] if t == 4096 else 0)
        for g in groups:
            covered.add(frozenset(g[x] for x in T))
    v = [i for i in range(1, 256) if not q[i]]
    for a in v:
        for b in v:
            if b == a or q[a ^ b]:
                continue
            L = [0, a, b, a ^ b]
            covered.discard(frozenset(L))
            for c in v:
                if c in L or q[c ^ a] or q[c ^ b] or q[c ^ a ^ b]:
                    continue
                covered.discard(frozenset(L + [x ^ c for x in L]))
    assert not covered
    # Check coverage in the other direction as well.
    expected = set()
    for a in v:
        for b in v:
            if b <= a or q[a ^ b]:
                continue
            L = [0, a, b, a ^ b]
            expected.add(frozenset(L))
            for c in v:
                if c <= b or c in L or q[c ^ a] or q[c ^ b] or q[c ^ a ^ b]:
                    continue
                expected.add(frozenset(L + [x ^ c for x in L]))
    used = {frozenset(g[x] for x in T) for g in groups for T, _, _ in P["spaces"]}
    assert used == expected
    print("Independent label check passed for", len(used), "subspaces.")


if __name__ == "__main__":
    verify()
