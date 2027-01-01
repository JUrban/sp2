"""Count single-outer probes by eliminating the ambient coordinates."""

from itertools import combinations, product
from collections import Counter
import math
import numpy as np


def patterns(n, r):
    # All choices of additional points, affine spanning frame fixed,
    # reduce the subsets of r+1 identifiers under permutations.
    from itertools import permutations

    K = [i for i in range(1, 1 << r) if i.bit_count() > 1]
    todo = set(combinations(K, n - r - 1))
    out = []
    while todo:
        A = min(todo)
        out.append(A)
        for p in permutations([0] + [1 << i for i in range(r)]):
            B = tuple(sorted([compose(x, p) for x in A]))
            todo.discard(B)
    return [[0] + [1 << i for i in range(r)] + list(a) for a in out]


def compose(x, p):
    y = p[0]
    for i, a in enumerate(p[1:]):
        if (x >> i) & 1:
            y ^= p[0] ^ a
    return y


def qtable(r):
    # q and its Walsh transform indexed by all forms. Avoid r>5 here.
    X = np.arange(1 << r)
    F = [(X >> i) & 1 for i in range(r)]
    F += [a * b for a, b in combinations(F, 2)]
    out = np.zeros((1, 1 << r), np.int8)
    for f in reversed(F):
        out = np.vstack([out, out ^ f.astype(np.int8)])
    wt = np.asarray([(-1) ** int(i).bit_count() for i in X], np.int16)
    W = (1 - 2 * out) @ wt[X[:, None] & X]
    # q extends to a plus-eight space only if the total solution counts never negative
    # (both constants are needed).
    ok = abs(W).max(1) <= 16
    return out[ok], W[ok]


def profile(t, Q, W):
    n = len(t)
    r = Q.shape[1].bit_length() - 1
    N = len(Q)
    e = np.eye(n + 1, dtype=np.int8)[:, :n]
    orders = np.arange(N)
    q = Q[:, t]
    tt = np.array(t)
    ps = Q[:, tt[:, None] ^ tt]
    all_counts = []
    force = np.zeros((N, n), np.int16)
    safe = np.zeros(N, np.int16)
    count0 = 0
    for i, err in enumerate(e):
        v = q ^ err ^ err[0]
        u = v[:, 1 : r + 1] @ (1 << np.arange(r, dtype=np.int16))
        K = 16 + (1 - 2 * int(err[0])) * W[orders, u]
        assert np.all((K * 8) % (1 << r) == 0)
        K = K * 8 // (1 << r)
        for j in range(1 + r, n):
            ids = [a + 1 for a in range(r) if t[j] >> a & 1]
            K *= np.bitwise_xor.reduce(v[:, ids], axis=1) == v[:, j]
        # count z=h+x+y that realizes the full pattern
        if i < n:
            cand = {x ^ y ^ t[i] for x, y in combinations(t[:i] + t[i + 1 :], 2)}
            for a in cand:
                K -= (Q[:, tt ^ a] == err).all(1)
            assert K.min() >= 0
            safe += K
            force += ps[:, :, i] * K[:, None]
        else:
            count0 = K
    bad = (safe == 0) & (count0 == 0)
    nof = (force == 0) & (count0[:, None] == 0)
    # unforced crossing edges
    ex = ps & nof[:, :, None] & nof[:, None, :]
    rr = np.max((force * 0 + nof).sum(1) * (count0 == 0))
    return (
        len(Q),
        int((count0 == 0).sum()),
        int(bad.sum()),
        int((nof.any(1)).sum()),
        int(ex.any((1, 2)).sum()),
        int(rr),
    ), ps[bad][:2]


if __name__ == "__main__":
    for r in range(3, 6):
        Q, W = qtable(r)
        for t in patterns(7, r):
            ans, b = profile(t, Q, W)
            print(t, ans, flush=True)
            if len(b):
                print(b[0])
