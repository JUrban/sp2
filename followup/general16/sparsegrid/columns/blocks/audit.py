"""Cross-check every price in arrays of signed coordinates using NumPy.

The C++ test also proves coverage. The orbit search is not repeated here.
"""

import lzma
from itertools import product, combinations

import numpy as np


def require(q):
    if not q:
        raise ArithmeticError("check failed")


def points(d):
    roots = []
    projections = []
    E = np.eye(8, dtype=np.int64)
    for indices in sorted(combinations(range(d), 4), key=lambda col: sum(2**i for i in col)):
        dest = projections if np.bitwise_xor.reduce(indices) else roots
        for sign in product([1, -1], repeat=4):
            dest.append(np.array(sign[::-1]) @ E[list(indices)])
    roots.extend(s * E[j] for j in range(d) for s in (2, -2))
    if d == 7:
        roots.extend((2 * E[7], -2 * E[7]))
    return np.array(roots), np.array(projections)


def coordinates(A):
    B = np.loadtxt("systems.txt", dtype=np.int64).reshape(15, 16, 16)
    require(
        np.array_equal(B @ B.transpose(0, 2, 1), np.tile(8 * np.eye(16, dtype=int), (15, 1, 1)))
    )
    T = (A @ B[:, :8, :8]).transpose(1, 0, 2)
    require(not (T % 2).any())
    return np.concatenate([T // 2, -T // 2], axis=2).reshape(len(A), 240)


def tables(d):
    P, X = points(d)
    R = coordinates(P)
    Z = coordinates(X)
    cost0 = (R == 2).astype(int)
    # Row numbers are sparse. Use invalid as sentinel for unlisted rows.
    weights = np.full((27168, len(X)), 7, np.int8)
    coeff = np.zeros((27168, len(P)), np.int64)
    limits = np.full(27168, -100, int)
    incident = np.full(27168, -1, int)
    for a in range(240):
        row = 32 * a
        limits[row] = 16
        coeff[row] = 8 * cost0[:, a]
        weights[row] = Z[:, a] == 2
        orth = [16 * (a // 16) + j for j in range(16) if j % 8 != a % 8]
        for j, b in enumerate(orth):
            r = row + 1 + j
            weights[r] = (Z[:, a] == 2) * (1 + Z[:, b])
            limits[r] = 8
            coeff[r] = 4 * cost0[:, a] * R[:, b]
            incident[r] = a
    t = 0
    for ijk in combinations(range(8), 3):
        others = [j for j in range(8) if j not in ijk]
        rest = [j for j in others if j != np.bitwise_xor.reduce(ijk)]
        terms = X[:, others]
        labels = np.array(list(product([-1, 1], repeat=4)))
        add = (labels @ X[:, rest].T) == 1
        for signs in product([-1, 1], repeat=3):
            hdr = np.all(X[:, ijk] == signs, axis=1)
            limits[10000 + t] = 4
            weights[10000 + t] = hdr
            sl = slice(10448 + 10 * t, 10448 + 10 * (t + 1))
            limits[sl] = 4
            weights[sl] = hdr * (1 + np.vstack((terms.T, -terms.T)))
            sl = slice(20000 + t, None, 448)
            limits[sl] = 2
            weights[sl] = hdr & add
            t += 1
    correct = limits >= 0
    require(weights[correct].min() >= 0 and weights[correct].max() <= 2)
    return P, X, P @ P.T, P @ X.T > 1, weights, limits, coeff, incident, cost0


def main():
    for d in (7, 8):
        P, X, gram, conflict, A, B, F, inc, C = tables(d)
        ncases, rows = 0, 0
        with lzma.open("prices.xz", "rt") as inp:
            for line in inp:
                if int(line[0]) != d:
                    continue
                q = np.fromstring(line, dtype=np.int64, sep=" ")
                m = q[1]
                cand = q[2 : 2 + m]
                if d == 7:
                    cand = np.r_[cand, len(P) - 2, len(P) - 1]
                require(np.max(gram[cand][:, cand] - 4 * np.eye(len(cand), dtype=int)) == 0)
                den, k = q[2 + m : 4 + m]
                codes = q[4 + m :: 2]
                f = q[5 + m :: 2]
                require(
                    len(f) == k
                    and 0 < den <= 1000000
                    and 0 < k <= 500
                    and 0 < f.min() <= f.max() <= 1000000
                )
                rem = ~conflict[cand].any(axis=0)
                axes = inc[codes]
                require(np.all(C[cand].sum(0)[axes[axes >= 0]] == 1))
                require(np.min(B[codes]) >= 0)
                rhs = B[codes] - F[codes[:, None], cand].sum(1)
                require(rhs.min() >= 0)
                price = f @ rhs
                coverage = f @ A[codes]
                price += 2 * np.maximum(0, den - coverage[rem]).sum()
                require(price < den * ([208, 272][d - 7] + 1 - 16 * m))
                ncases += 1
                rows += len(f)
        print(d, "coordinates", ncases, "certificates", rows, "rows paid")


if __name__ == "__main__":
    main()
