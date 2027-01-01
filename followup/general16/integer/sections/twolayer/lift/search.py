"""Continuous separation on [-1,1]^16 by a fast polynomial gradient."""

from scipy.optimize import minimize
import ctypes as c
from pathlib import Path
import numpy as np
from collections import Counter
import os, sys
import general

lib = c.CDLL(os.environ.get("JET", str(Path(__file__).with_name("jet.so"))))
lib.evaluate.restype = c.c_double
lib.evaluate.argtypes = [c.c_int] * 4 + [
    c.c_void_p,
    c.c_int,
    c.c_void_p,
    c.c_void_p,
    c.c_void_p,
    c.c_double,
]


def arcs(X):
    return np.array(X, dtype="i4,i4,i4,i4,f8")


class Polynomial:
    def __init__(self, C, M):
        X = {(): 0}
        A = []

        def rec(d):
            if d in X:
                return X[d]
            U = []
            for v, w in Counter(d).items():
                k = d.index(v)
                U.append((rec(d[:k] + d[k + 1 :]), len(d) - 1, v, w / len(d)))
            i = X[d] = len(X)
            A.extend((i, *t) for t in U)
            return i

        self.coeff = arcs(
            [(rec(C[i]), rec(C[j]), 0, 0, M[i, j]) for i, j in zip(*np.where(abs(M) > 1.0e-12))]
        )
        self.arcs = arcs(A)
        self.args = (
            len(X),
            max(max(y) for y in C),
            0,
            len(A),
            self.arcs.ctypes.data,
            len(self.coeff),
            self.coeff.ctypes.data,
        )
        self.penalty = 0.0

    def __call__(self, x):
        x = np.ascontiguousarray(x, dtype=float)
        assert x.size == 16
        g = np.empty(16)
        f = lib.evaluate(*self.args, x.ctypes.data, g.ctypes.data, self.penalty)
        return f, g


def starts(seed, n):
    rng = np.random.default_rng(seed)
    for k in range(n):
        if k % 4 == 0:
            x = np.cos(rng.uniform(0.0, np.pi, size=16))
        elif k % 4 == 1:
            x = rng.uniform(-1.0, 1.0, size=16)
        elif k % 4 == 2:
            x = rng.choice([1.0, 0.0, 0.70710678], size=16) + rng.normal(size=16) * 0.08
            x[rng.integers(16)] *= -1
        else:
            x = np.r_[rng.uniform(-1.0, 1.0, size=8), rng.choice([0.0, 1.0], size=8)]
        yield x.clip(-1, 1)


def canon(x):
    Y = []
    for y in x.copy().reshape(2, 8):
        t = np.sort(abs(y))[::-1]
        if np.prod(y) < 0:
            t[0] *= -1
        Y.append(t)
    return np.concatenate(sorted(Y, key=tuple))


def worst(poly, init, num=500, seed=1, penalty=0.0, eps=1.0e-8):
    poly.penalty = penalty
    seen = {}
    bounds = [(-1.0, 1.0)] * 16
    from itertools import chain

    for x in chain(init, starts(seed, num)):
        s = minimize(
            poly,
            x,
            method="L-BFGS-B",
            jac=True,
            bounds=bounds,
            options={"ftol": 1.0e-14, "gtol": 1.0e-8, "maxiter": 200},
        )
        if s.fun < -eps:
            z = canon(s.x)
            key = tuple(z.round(4))
            if key not in seen or s.fun < seen[key][0]:
                seen[key] = (float(s.fun), z)
    return sorted(seen.values(), key=lambda z: z[0])


def run(path, R, n):
    C = sorted(general.orbits(R), key=lambda d: sum(v * v for v in d))
    v = np.load(path)
    M = v["M"]
    poly = Polynomial(C, M)
    from scipy.optimize import check_grad

    x = next(starts(1, 1))
    print("error", check_grad(lambda z: poly(z)[0], lambda z: poly(z)[1], x))
    print("objective", poly(np.ones(16))[0])
    cuts = worst(poly, [], n)
    print("violations", len(cuts))
    for f, x in cuts[:6]:
        print(round(f, 10), x.round(5))


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
