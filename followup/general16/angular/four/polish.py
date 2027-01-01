"""Numerical repair in the space of four-point probabilities."""

import os, sys
import numpy as np
from scipy import sparse
from scipy.linalg import lstsq
from search import Test, unvec
from extra import apply
from blocks import Array


def repair(r, N, q, D, marks=-1):
    a = Test(r, N)
    if marks >= 0:
        a.anchored(marks)
    apply(a, str(D))
    G = sparse.vstack([r.tri.lo @ r.L, r.L, sparse.eye(r.kq)], format="csc")
    w = np.maximum(q, 0)
    w /= sum(w)
    blocks = []
    for lab, n, A, f, sl, scale in a.blocks:
        blocks.append((lab, n, (A @ G).tocsr(), f))

    def check(v):
        need = []
        price = 0.0
        for lab, n, M, f in blocks:
            y = M @ v + f
            if n == 0:
                e, U = y, np.eye(len(y))
            else:
                e, U = np.linalg.eigh(unvec(y, n))
            if min(e) <= 0:
                need.append((lab, min(e)))
            price += np.linalg.norm(np.minimum(e, 0)) ** 2
        if min(v) < 0:
            need.append(("q", min(v)))
        return need, np.sqrt(price)

    b, s = check(w)
    print("first", len(b), s, min(q), b[:7], flush=True)
    fac = float(os.getenv("POWER", ".33"))
    sign = float(os.getenv("FLOOR", "1.e-13"))
    for j in range(int(os.getenv("STEPS", "12"))):
        if not b:
            break
        target = float(os.getenv("GOAL", "3.e-6"))
        F = []
        H = []
        for lab, n, M, f in blocks:
            y = M @ w + f
            if n == 0:
                # only for well-centered solutions
                continue
            e, U = np.linalg.eigh(unvec(y, n))
            cut = float(os.getenv("GATE", "1.2e-4"))
            keep = np.flatnonzero(e < cut)
            if not len(keep):
                continue
            u, v = np.tril_indices(n)
            i, k = np.tril_indices(len(keep))
            B = U[:, keep]
            a0 = (
                B[u[:, None], i] * B[v[:, None], k] + B[u[:, None], k] * B[v[:, None], i]
            ) / np.where(u == v, 2.0, np.sqrt(2.0))[:, None]
            f0 = (M.T @ a0).T
            h = (i == k) * np.maximum(0, target - e[keep[i]])
            F.append(f0)
            H.append(h)
        # Truncated SVD in relative coordinates.
        A = np.vstack(F)
        A -= A.mean(axis=1, keepdims=True)
        rhs = np.concatenate(H)
        weights = (np.maximum(w, 1.0e-16) / np.max(w)) ** fac
        Z = A * weights
        x, res, rank, sing = lstsq(
            Z, rhs, cond=float(os.getenv("COND", "1.e-6")), lapack_driver="gelsd"
        )
        v = x * weights
        v -= v.mean()
        candidates = []
        for h in [1.0, 0.8, 0.5, 0.3, 0.2, 0.1, 0.05]:
            y = np.maximum(w + h * v, sign)
            y /= sum(y)
            need, g = check(y)
            candidates.append((g, need, y, h))
        g, need, y, h = min(candidates, key=lambda x: x[0])
        print(
            "loop",
            j,
            "shape",
            A.shape,
            "rank",
            rank,
            "cost",
            g,
            "step",
            h,
            "size",
            np.max(abs(v)),
            len(need),
            need[:2],
            flush=True,
        )
        if g > s * 0.9999:
            break
        w = y
        b = need
        s = g
    return w


if __name__ == "__main__":
    z = np.load(sys.argv[1])
    N = int(os.getenv("N", z["N"]))
    r = Array(z["t"])
    q = repair(r, N, z["q"], int(sys.argv[2]), int(os.getenv("MARKS", "-1")))
    if name := os.getenv("SAVE"):
        np.savez(name, t=r.t, q=q, N=N, rep=r.rep)
