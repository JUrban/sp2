"""Independent Walsh sums and label check for both pair arguments."""

import sys, json
from pathlib import Path
from itertools import product, permutations
import numpy as np

root = Path(__file__).parent
sys.path.insert(0, str(root.parent / "last"))
from cross import pairmat

if not __debug__:
    raise SystemExit("Enable assertions")


def tensor(K, V):
    assert all(type(z) == int and z >= 0 for z in V) and V[0] > 0
    Y = np.array(V, object).reshape(tuple(k + 2 for k in K))
    for k in K:
        Y = np.tensordot(Y, pairmat(k), axes=(0, 0))
    return Y


def signs():
    K = (1, 3, 5, 7)
    for j in [0, 1]:
        *F, h = json.loads((root / f"direct{j}.json").read_text())
        assert type(h) is int and h > 0
        T = tensor(K, F)
        fee = []
        for q in np.ndindex(T.shape):
            n = sum(k for k, i in zip(K, q) if i == k + 1)
            if n + 4 * sum(i for k, i in zip(K, q) if i <= k) < 16:
                continue
            u = 20 if n % 4 else -int(n in ((4, 12), (8,))[j])
            fee.append(T[q] + h * u)
        r = 4096 * (T.flat[0] - 4096 * F[0] + 4095 * max(fee))
        assert 0 <= r < h
        print(K, j, r, h)


def planes():
    K = (2, 2, 6, 6)
    data = json.loads((root / "table26.json").read_text())

    def encode(s):
        v = sum(((x & 1) + 16 * (x >> 1)) << i for i, x in enumerate(s))
        return min(v, v ^ 240)

    words = {encode(v): v for v in product(range(4), repeat=4) if sum(v) % 2 == 0}
    assert len(words) == 64
    SQ = {
        i: (sum(k if j & 1 else 4 * (j >> 1) for k, j in zip(K, u)) // 4) % 2
        for i, u in words.items()
    }
    todo = set()
    for a in words:
        if not a or SQ[a]:
            continue
        todo.add(frozenset([0, a]))
        for b in words:
            if b and b != a and not SQ[b] and not SQ[a ^ b]:
                todo.add(frozenset([0, a, b, a ^ b]))
    assert len(todo) == 140
    Y = tensor(K, data["even"])
    assert Y.flat[0] <= 4096 * data["even"][0]
    valid = {i: [] for i in words}
    for r in np.ndindex(Y.shape):
        w = sum(k if j > k else j * 4 for j, k in zip(r, K))
        if w < 16 or w % 4:
            continue
        if w % 8 == 0:
            assert Y[r] <= 0
        for u in product(*([1, 3] if a > k else [2 * (a % 2)] for a, k in zip(r, K))):
            i = encode(u)
            valid[i].append(r)
            assert SQ[i] == (w // 4) % 2
    for T, t, F in data["spaces"]:
        A = tensor(K, F)
        assert t in (2048, 4096) and A.flat[0] <= t * F[0]
        if t == 2048:
            use = T
        else:
            use = [x for x in words if all(SQ[x] == SQ[x ^ y] for y in T)]
        for x in use:
            for r in valid[x]:
                assert A[r] <= -(SQ[x] if t == 4096 else 0)
        covered = set()
        for p in permutations(range(4)):
            if tuple(K[i] for i in p) != K:
                continue
            for z in product([0, 2], repeat=4):
                covered.add(
                    frozenset(
                        encode([words[x][i] ^ (j if words[x][i] & 1 else 0) for i, j in zip(p, z)])
                        for x in T
                    )
                )
        assert frozenset(T) in covered and covered <= todo
        todo -= covered
    assert not todo
    print(K, "140 subspaces and even case passed")


if __name__ == "__main__":
    signs()
    planes()
