"""Numerical discovery for the E8 occupancy test. No solver is used by verify8.py.
Pass the path for the output and optionally a worker index, number of workers.
"""

from itertools import product
from math import ceil
import numpy as np
from scipy.optimize import linprog
from functools import lru_cache
import sys, json

# Entries are twice ambient coordinates. Root order used here is immaterial.
R = []
for i in range(8):
    for j in range(i):
        for a, b in product([2, -2], repeat=2):
            r = [0] * 8
            r[i], r[j] = a, b
            R.append(r)
R = np.array(R + [r for r in product([1, -1], repeat=8) if sum(r) % 4 == 0])
A = np.r_[
    [[1, -1, -1, -1, -1, -1, -1, 1], [2, 2, 0, 0, 0, 0, 0, 0]],
    2 * np.diff(np.eye(8, dtype=int), axis=0)[:6],
]
g = A @ A.T // 4
dual = np.rint(np.linalg.inv(g) @ A).astype(int)
co = np.max(dual @ R.T // 4, axis=1)
assert np.any(np.all((co @ A) == R, axis=1))


def reps(k):
    for m in product(*(range(1 + k // x) for x in co)):
        a = np.array(m)
        if a @ co <= k and np.any(a % 2):
            yield a @ dual


def idx(X):
    return ((X @ dual.T // 4) % 2) @ (1 << np.arange(8))


B = (np.arange(256)[:, None] >> np.arange(8) & 1) @ A
z = idx(R)
prod = B @ R.T // 4 % 2


def table(k, b):
    i = R @ b // 4
    D = B @ b // 4 % 2
    P = np.arange(256)
    for j in np.flatnonzero(i % k == 0):
        q = np.arange(256) ^ (z[j] * ((prod[:, j] + i[j] // k) % 2))
        np.minimum.at(P, q, P)
        for l in range(8):
            P = P[P]
    while np.any(P[P] != P):
        P = P[P]
    for j in np.flatnonzero(i % k == 0):
        q = np.arange(256) ^ (z[j] * ((prod[:, j] + i[j] // k) % 2))
        assert np.all(P == P[q])
    X, M = np.unique(P, return_inverse=True)
    F = len(X)
    num = F * k
    Z = np.arange(num) // k
    C = 2 * (np.arange(num) % k) + D[X[Z]]
    cnt = np.bincount(M)[Z]
    nxt = M[X[Z, None] ^ z]
    J = (C[:, None] + k * (1 + prod[X[Z]]) - i) % (2 * k)
    assert np.all(J % 2 == D[X[nxt]])
    V = nxt * k + J // 2
    return X[Z], C, cnt, V


@lru_cache(None)
def pool(big):
    i, j = np.where(R @ R.T == 0)
    H = np.r_[R, R[i] + R[j]]
    if big:
        i, j = np.where(R @ R.T == -4)
        H = np.r_[H, R[i] - R[j]]
    H = np.unique(H, axis=0)
    U = np.rint(np.random.default_rng(16).normal(size=(36000 if big else 1200, 8)) * 1e5).astype(
        int
    )
    v = np.r_[H, H, U, np.zeros((1, 8), int)]
    ww = np.r_[
        2 * np.maximum(0, (H @ R.T)) ** 2 / (H**2).sum(axis=1)[:, None],
        1 + np.sign(v[len(H) :] @ R.T),
    ]
    return v, len(H), ww


scale = 10**9


def search(k, b, sh, big, stop=0.799):
    v, nproj, ww = pool(big)
    A, C, cnt, V = table(k, b)
    n = len(cnt)
    good = (C + sh) % (2 * k) <= k
    G = np.zeros((0, n))
    rows = []
    for t in range(65):
        opt = (
            linprog(
                -cnt[good] / (16 * k),
                G[:, good],
                np.full(len(G), 16.0),
                bounds=(0, None),
                method="highs-ds",
            )
            if t
            else None
        )
        x = np.zeros(n)
        if opt is None:
            x[good] = 2
        else:
            assert opt.success, opt.message
            x[good] = opt.x
            if -opt.fun < stop:
                break
        val = ww @ x[V].T + 16 * x
        i = (val.max(0) > 16.00000005).nonzero()[0]
        if not len(i):
            break
        j = val[:, i].argmax(0)
        add = np.array([np.bincount(V[a], ww[r], minlength=n) for a, r in zip(i, j)])
        add[np.arange(len(i)), i] += 16
        G = np.r_[G, add]
        rows.extend(zip(i, j))
    if -opt.fun >= stop and not big:
        return search(k, b, sh, True, stop)
    cert = []
    for val, (i, j) in zip(-opt.ineqlin.marginals * (16 * k), rows):
        if val < 1e-13:
            continue
        proj = j < nproj
        d = int(v[j] @ v[j]) if proj else 1
        pay = int(ceil(val * scale / d) + 2)
        cert.append([int(A[i]), int(C[i]), int(proj), v[j].tolist(), pay])
    print(k, b.tolist(), sh, len(G), len(cert), -opt.fun, flush=True)
    assert -opt.fun < 0.8
    return [k, b.tolist(), sh, cert]


if __name__ == "__main__":
    rows = [(k, b, h) for k in (4, 8) for b in reps(k) for h in (0, 1)]
    p, n = map(int, sys.argv[2:4]) if len(sys.argv) > 2 else (0, 1)
    with open(sys.argv[1], "w") as f:
        for k, b, h in rows[p::n]:
            print(json.dumps(search(k, b, h, k == 4), separators=(",", ":")), file=f, flush=True)
