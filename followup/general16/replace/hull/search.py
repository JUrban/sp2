"""Fit signed shell polynomials. Only the exact check can establish a strict inequality."""

import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np
from functools import lru_cache
from scipy.optimize import linprog
from math import comb, factorial, sqrt, pi
from scipy.special import eval_gegenbauer


def zonal(w, l, d):
    a = w.real
    b = w.imag
    u = [np.ones_like(a)]
    if l and d > 1:
        u.append(13 * b)
    for j in range(2, min(l + 1, d)):
        u.append(((2 * j + 11) * b * u[-1] - (j + 11) * (1 - a * a) * u[-2]) / j)
    return np.array([eval_gegenbauer(l - j, 7 + j, a) * p for j, p in enumerate(u)])


mass = np.array([4320, 61440, 522720])
D = np.array([4.0, 6.0, 8.0])


def relations(l):
    if l == 0:
        return np.array([[-1, 1, 0], [-1, 0, 1]], float)
    if l <= 6:
        return np.eye(3)
    if l == 8:
        return np.array([[16, 1, 0], [-88, 0, 1]])
    if l == 10:
        return np.array([[-8, 1, 0], [272, 0, 1]])
    if l == 12:
        return np.array([[-200, 8, 1]])
    if l == 14:
        return np.array([[160, -16, 1]])
    raise ValueError


def matrix(m, w, J=11, K=14):
    m = m - 2
    F = [relations(0)[:, m]]
    # use average normalization and cone variables
    for l in range(2, K + 1, 2):
        v = relations(l) * mass * D ** (l // 2)
        p = zonal(w, l, J)
        F.append((v[:, None, m] * p[None, :, :]).reshape(len(v) * len(p), -1))
    return np.concatenate(F)


@lru_cache(None)
def scale(J, K):
    s = np.linspace(0, np.pi / 2, 120)
    w = np.tile(np.cos(s) + 1j * np.sin(s), 3)
    m = np.repeat([2, 3, 4], len(s))
    return np.maximum(1, np.max(abs(matrix(m, w, J, K)), axis=1))


def lp(M):
    b = np.zeros(M.shape[1])
    A = np.c_[M.T, np.ones(len(b))]
    t = linprog(
        np.r_[np.zeros(len(M)), -1],
        A_ub=A,
        b_ub=b,
        bounds=(-1, 1),
        options={
            "threads": 1,
            "presolve": True,
            "ipm_optimality_tolerance": 1e-10,
            "dual_feasibility_tolerance": 1e-9,
            "primal_feasibility_tolerance": 1e-9,
        },
        method="highs-ipm",
    )
    if not t.success:
        print("STATUS", t.status, t.message[:60], flush=True)
        return np.zeros(len(M)), 0
    return t.x[:-1], t.x[-1]


import cover as pc
from fractions import Fraction as Q
import time, sys


@lru_cache(None)
def rule(k):
    x = 0.5 - 0.5 * np.cos(np.linspace(0, np.pi, k + 1))
    B = np.array([comb(k, i) * (x**i) * (1 - x) ** (k - i) for i in range(k + 1)]).T
    return x, np.linalg.inv(B)


def array(box, J=7, K=12, step=14, ydiv=2):
    coord = []
    ms = []
    xt, U = rule(K)
    yt, V = rule(J - 1)
    for m in range(2, 5):
        for x, y, (a, b), (c, d) in pc.tiles(m, box, step):
            xx = float(x) + float(y - x) * xt
            bottom = float(a) + xx * float(b)
            top = float(c) + xx * float(d)
            for j in range(ydiv):
                yy = bottom[:, None] + (top - bottom)[:, None] * (yt[None, :] + j) / ydiv
                coord.append((xx[:, None] + 1j * yy) / sqrt(2 * m))
                ms.append(m)
    coord = np.array(coord)
    m = np.repeat(ms, (K + 1) * J)
    S = scale(J, K)
    B = matrix(m, coord.ravel(), J, K) / S[:, None]
    W = B.reshape((len(B), *coord.shape))
    R = U @ W @ V.T
    return R.reshape(len(B), -1), coord.ravel(), S


def optimize(B, coord, it=20, verbose=False):
    # initial grid
    sel = np.arange(0, len(coord), max(2, len(coord) // 710))
    for k in range(it):
        v, score = lp(B[:, sel])
        p = v @ B
        if verbose:
            print("step", k, len(sel), round(score, 10), round(np.max(p), 10), flush=True)
        if score < 1e-10:
            return None, k, score
        if max(p) < -0.1 * score:
            return v, k, score
        t = np.where(p > -0.3 * score)[0]
        t = t[np.argsort(-p[t])]
        add = []
        keep = np.minimum(len(t), 90)
        for i in t:
            if all(abs(coord[i] - coord[j]) > 0.04 / (1 + k * 0.4) for j in add):
                add.append(i)
                if len(add) >= keep:
                    break
        sel = np.unique(np.r_[sel, add]).astype(np.int32)
    return None, k, score


def sbox(box):
    return [str(t) for t in box]


def fit(box):
    if pc.skip(box):
        return "outside"
    l, r, u, v = box
    tech = [(6, 12, 4, 14)]
    if max(r - l, v - u) < Q(7, 100):
        tech = [(8, 18, 4, 21)]
    if max(r - l, v - u) < Q(4, 100):
        tech.append((10, 20, 6, 40))
    for J, h, d, it in tech:
        B, w, s = array(box, J, 14, h, d)
        vec, k, g = optimize(B, w, it)
        if vec is not None:
            c = vec / s
            factors = [1, 1]
            for n in range(2, 15, 2):
                for _ in relations(n):
                    factors.extend(factorial(n - j) * factorial(j) for j in range(min(n + 1, J)))
            data = [round(float(t) / f * 10**42) for t, f in zip(c, factors, strict=True)]
            return [sbox(box), J, h, d, data]
    return None


def children(box):
    a, b, c, d = box
    if b - a >= (d - c):
        x = (a + b) / 2
        return (a, x, c, d), (x, b, c, d)
    x = (c + d) / 2
    return (a, b, c, x), (a, b, x, d)


def grid():
    x = [Q(0), Q(1), Q(6, 5), Q(27, 20), Q(29, 20), Q(31, 20), Q(33, 20), Q(7, 4)]
    y = [Q(-1, 192), Q(1, 8), Q(1, 4), Q(3, 8), Q(1, 2), Q(5, 8), Q(3, 4), Q(1)]
    return [(a, b, c, d) for a, b in zip(x, x[1:]) for c, d in zip(y, y[1:])]


def main(jobs, out):
    start = time.time()
    done = {}
    with ProcessPoolExecutor(jobs) as pool:
        todo = {pool.submit(fit, k): k for k in grid()}
        while todo:
            key = next(as_completed(todo))
            box = todo.pop(key)
            ans = key.result()
            if ans is None:
                if box[1] - box[0] < Q(1, 96) and box[3] - box[2] < Q(1, 96):
                    print("unresolved", sbox(box), flush=True)
                    done[box] = [sbox(box), "unresolved"]
                else:
                    for p in children(box):
                        todo[pool.submit(fit, p)] = p
            elif ans == "outside":
                done[box] = [sbox(box), "outside"]
            else:
                done[box] = ans
            print(
                round(time.time() - start, 1),
                len(done),
                len(todo),
                sbox(box),
                "split" if ans is None else "skip" if ans == "outside" else "ok",
                flush=True,
            )
            if ans is not None and len(done) % 10 == 0:
                Path(out).write_text("".join(json.dumps(z) + "\n" for k, z in sorted(done.items())))
    Path(out).write_text("".join(json.dumps(z) + "\n" for k, z in sorted(done.items())))
    print("leaves", len(done))


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2])
