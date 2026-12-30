"""Positive equilibrium on the common contact graphs from two projective triple systems.

Floating-point factorizations propose matrices. Only signed 64-bit and
arbitrary-precision integer inequalities are used to accept a proposal.
"""

from pathlib import Path
from itertools import combinations
from functools import lru_cache
import sys
import os

for key in ["OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"]:
    os.environ[key] = "1"
import numpy as np
from scipy import sparse
from scipy.linalg.lapack import dpotrf, dpotri

if not __debug__:
    raise RuntimeError("Enable assertions")


@lru_cache(maxsize=2)
def systems(p):
    assert sorted(p) == list(range(1, 16))
    triples = [t for t in combinations(range(15), 3) if p[t[0]] ^ p[t[1]] ^ p[t[2]] == 0]
    assert len(triples) == 35
    v = -np.ones((36, 15), dtype=np.int64)
    for i, t in enumerate(triples, 1):
        v[i, list(t)] = 3
    return v


def model(label):
    a = systems(tuple(range(1, 16)))
    b = systems(tuple(int(j, 16) for j in label))
    Z = np.vstack((a, -b))
    # The omitted coordinate is minus the coordinate sum divided by three.
    e = -Z.sum(axis=1)
    assert (e % 3 == 0).all()
    full = np.column_stack((e // 3, Z))
    assert np.all(full.sum(axis=0) == 0)
    G = full @ full.T
    assert (G.diagonal() == 40).all()
    assert G[np.triu_indices(72, k=1)].max() <= 8
    return Z, np.where(np.triu(G == 8, 1))


def equilibrium(Z, IJ):
    i, j = IJ
    n, m = Z.shape
    d = n * m
    r = len(i)
    ix = np.r_[i, j][:, None] * m + np.arange(m)
    dx = Z[i] - Z[j]
    A = sparse.coo_matrix(
        (np.r_[dx, -dx].ravel(), (ix.ravel(), np.tile(np.arange(r).repeat(m), 2))),
        shape=(d, r),
        dtype=np.int64,
    ).tocsr()
    A.eliminate_zeros()
    return A


def constraints(Z):
    n, m = Z.shape
    i, j = np.triu_indices(m, k=1)
    l = len(i)
    D = np.zeros((n, m, m + l), dtype=np.int64)
    D[:, :, :m] = np.eye(m, dtype=np.int64)
    D[:, i, m + np.arange(l)] = Z[:, j]
    D[:, j, m + np.arange(l)] = -Z[:, i]
    return sparse.csr_matrix(D.reshape(n * m, -1))


def norm(X):
    return int(abs(X).sum(axis=1).max())


def proposed(B):
    L, info = dpotrf(B, overwrite_a=True)
    assert info == 0
    C, info = dpotri(L, overwrite_c=True)
    assert info == 0
    C = np.triu(C)
    return C + np.triu(C, 1).T


def exact(X, scale):
    assert np.max(np.abs(X)) * scale < 2**38
    return np.rint(X * scale).astype(np.int64)


def check(label):
    Z, IJ = model(label)
    z = Z.ravel()
    A = equilibrium(Z, IJ)
    D = constraints(Z)
    assert np.max(abs(z)) <= 3
    assert (D.T @ A).count_nonzero() == 0 and not (D.T @ z).any()
    S = sparse.hstack([A, D], format="csr")
    T = S.T.tocsr()
    d = len(z)
    # Bounds also ensure that all absolute row sums below fit in int64.
    assert S.dtype == np.int64 and d == 1080 and norm(S) < 2**12 and norm(T) < 2**10
    scale = 2**28
    B = proposed((S @ T).toarray().astype(float, order="F"))
    u = exact(A.T @ (B @ z), scale)
    m = int(u.min())
    if m <= 0:
        raise ValueError((label, m))
    E = exact(B, scale)
    assert norm(E) < 2**35
    R = S @ (T @ E)
    R.flat[:: d + 1] -= scale
    h = norm(R)
    assert 2 * h < scale
    e = int(np.max(abs(scale * z - A @ u)))
    assert 2 * norm(A.T) * norm(E) * e < m * scale
    return label, len(u), m, h, norm(E), e


def rows():
    data = Path(__file__).with_name("orbits.txt").read_text().splitlines()
    assert len(data) == 3374 and sum(int(line.split()[1]) for line in data) == 64864800
    return [line.split()[2] for line in data]


def run():
    from multiprocessing import Pool
    from collections import Counter

    labels = rows()
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    assert 1 <= workers <= 20
    counts = Counter()
    with Pool(workers) as pool:
        for i, (label, n, m, h, M, e) in enumerate(pool.imap(check, labels)):
            assert label == labels[i]
            assert m > 2**21 and h < 2**20 and M < 2**29 and e < 128
            counts[n] += 1
    print("Pairs of triple systems", sum(counts.values()))
    print("Contact edges and number of pairs")
    for n, c in sorted(counts.items()):
        print(n, c)
    print("All positive weights certified")
    print("Scale 2^28, every proposed numerator exceeds 2^21")
    print("Inverse residual below 2^20, inverse numerator norm below 2^29")
    print("Equilibrium residual below 128")


if __name__ == "__main__":
    run()
