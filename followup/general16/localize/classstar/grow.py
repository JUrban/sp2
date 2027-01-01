"""Explore the fourth shell at the overloaded star. Use one thread for BLAS."""

import sys
from pathlib import Path
from itertools import product, combinations
import numpy as np
from collections import Counter

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "sparsegrid" / "mixed"))
from check import roots, shell


def contacts():
    X = range(16)
    for i in X:
        for j in (4, -4):
            q = [0] * 16
            q[i] = j
            yield q
    for supp in combinations(X, 4):
        for signs in product([-2, 2], repeat=4):
            q = [0] * 16
            for i, z in zip(supp, signs):
                q[i] = z
            yield q
    for signs in product([-1, 1], repeat=16):
        if sum(signs) % 4 == 0:
            yield list(signs)
    for m in range(1, 16):
        for b in (0, 1):
            H = [i for i in X if (i & m).bit_count() % 2 == b]
            J = [i for i in X if i not in H]
            for signs in product([-1, 1], repeat=8):
                q = [0] * 16
                for i, z in zip(H, signs):
                    q[i] = z
                if sum(signs) % 4 == 0:
                    for i, j in combinations(J, 2):
                        for r, t in ((2, 2), (-2, 2), (2, -2), (-2, -2)):
                            q[i], q[j] = r, t
                            yield q.copy()
                        q[i], q[j] = 0, 0
                else:
                    for i in H:
                        q[i] *= 3
                        yield q.copy()
                        q[i] //= 3


def labelrows(x):
    G = np.column_stack(((x // 2) % 2, (x % 2)))
    G[:, :16] %= 2
    a = np.bitwise_xor.reduce(G[:, :16] * np.arange(16), axis=1)
    return 16 * a + (G[:, [17, 18, 20, 24]] ^ G[:, 16, None]).dot(np.array([1, 2, 4, 8]))


def counts(k, l, Q):
    A, B = roots()
    P = np.array(A[:k] + B[:l], dtype="float32")
    S = np.array(list(shell()), dtype="float32")
    L = S[(S @ P.T).max(axis=1) <= 2]
    allowed = Q[(Q @ P.T).max(axis=1) <= 4]
    filters = []
    for i in range(0, len(allowed), 3000):
        tmp = allowed[i : i + 3000]
        filters.append(tmp[(tmp @ L.T).max(axis=1) <= 6])
    U = np.concatenate(filters).astype(np.int32)
    cells = Counter(labelrows(U))
    need = 4320 - 15 * len(P) - 135 * len(L) / 16
    print(
        k,
        l,
        "3-shell",
        len(L),
        "4-shell",
        len(U),
        "threshold",
        need,
        "cosets",
        Counter(cells.values()),
        flush=True,
    )
    return U


if __name__ == "__main__":
    Q = np.array(list(contacts()), dtype="float32")
    print(Q.shape, flush=True)
    assert Q.shape == (522720, 16)
    for k in range(1, 5):
        for l in range(1, k + 1):
            U = counts(k, l, Q)
            np.save(sys.argv[1] + "/u" + str(k) + str(l), U)
