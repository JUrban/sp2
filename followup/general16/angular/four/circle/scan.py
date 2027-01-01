"""Inspect a fitted array through a specified frame degree. Exploratory."""

from functools import lru_cache
import sys
import os
import ctypes as ct
import numpy as np
from turn import matrix
from pathlib import Path


@lru_cache(maxsize=None)
def arrange(top):
    coeff = []
    loc = {}
    end = 0
    for d in range(1, top + 1):
        for q in range(d // 2 + 1):
            p = d - q
            coeff.extend(matrix(p, q)[-1])
            h = p - q + 1
            r = h // 2 + int(h % 2 == 1 and q % 2 == 0)
            if r:
                loc[p, q] = (end, r)
                end += r * r
    return np.ascontiguousarray(coeff, float), loc, end


@lru_cache(maxsize=1)
def lib():
    f = ct.CDLL(os.path.join(os.getenv("WC", "."), "spin.so")).spin
    f.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 5
    f.restype = ct.c_int
    return f


def run(X, top, m=0, pairs=(), weight=()):
    X = np.ascontiguousarray(X, dtype=np.float64)
    assert X.ndim == 2 and X.shape[0] == 4
    n = X.shape[1]
    pairs = np.ascontiguousarray(pairs, dtype=np.int32)
    weight = np.ascontiguousarray(weight, dtype=np.float64)
    if m:
        assert pairs.shape == weight.shape == (n,) and min(pairs) >= 0 and max(pairs) < m * m
    W = m * m if m else n
    fc, loc, end = arrange(top)
    V = np.zeros(end * W)
    args = (X, fc, pairs, weight, V)
    assert lib()(top, m, n, *(v.ctypes.data for v in args)) == 0
    for (p, q), (j, r) in loc.items():
        yield p, q, V[j * W : (j + r * r) * W].reshape(W, r, r)


def import_file(name):
    from blocks import Array

    if str(name).endswith(".json"):
        import json

        u = json.loads(Path(name).read_text())
        r = Array(np.array(u["products"]) / u["den"])
        D = {tuple(y[:-1]): y[-1] for y in u["entries"]}
        q = np.array([D.get(tuple(y), 0) for y in r.rep], float) * r.cnt4
        assert np.count_nonzero(q) == len(D)
        N = u["N"]
    else:
        u = np.load(name)
        r = Array(u["t"])
        assert np.array_equal(u["rep"], r.rep)
        q = np.maximum(u["q"], 0.0)
        N = int(u["N"])
    return r, N, q / sum(q)


def spectrum(r, N, q, top):
    from extra import frames

    i, j, col, w, X = frames(r, N)
    p, t = r.marginal(q)
    v = np.r_[p, t, q][col] * w / np.sqrt(p[i] * p[j])
    selected = v != 0.0
    m = r.m
    for a, b, Y in run(X[:, selected], top, m, (i * m + j)[selected], v[selected]):
        d = m * Y.shape[1]
        A = Y.reshape(m, m, -1, Y.shape[1]).transpose(0, 2, 1, 3).reshape((d, d))
        yield a, b, (A + A.T) * 0.5


def report(name, D):
    from time import perf_counter

    r, N, q = import_file(name)
    print("grid", r.t, "N", N, "positive entries", sum(q > 0), flush=True)
    t0 = perf_counter()
    A = {}
    for p, b, V in spectrum(r, N, q, D):
        y = np.linalg.eigvalsh(V)
        A[p + b, b] = (y[0], y[-1], sum(y < 0))
    print("seconds", round(perf_counter() - t0, 3), flush=True)
    for k in range(1, D + 1):
        worst, b = min((v, j) for (a, j), v in A.items() if a == k)
        neg = [f"{j}({z})" for (a, j), (x, y, z) in A.items() if a == k and x < -1.0e-6]
        print(k, b, "%.7g" % worst[0], "%.7g" % worst[1], ",".join(neg), flush=True)


if __name__ == "__main__":
    for name in sys.argv[2:]:
        report(name, int(sys.argv[1]))
