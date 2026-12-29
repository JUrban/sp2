import sys, os
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "four"))
import check as cc
from large import *
from scipy.optimize import linprog


def gen():
    if os.path.exists("period.npz"):
        return
    B = cc.grid()
    C = cc.integral(2 * B.inv())
    Pr, Du = cc.automorphisms(B)
    D = cc.orbits(Du)
    reps = cc.bits[list(D)]
    H = [np.load("base.npz")["P"], np.load("base.npz")["Y"], A, X, W]
    T = []
    for z in H:
        r = np.zeros((len(D), 1 << 16), np.int64)
        for t in range(0, len(z), 200000):
            w = z[t : t + 200000] @ C // 4 % 4
            idx = cc.index(w)
            y = reps @ w.T % 4
            for k, yy in enumerate(y):
                r[k] += np.bincount(idx, weights=cc.real[yy], minlength=1 << 16).astype(np.int64)
        T.append(cc.walsh(r))
    spec = np.stack(T, axis=2).reshape(-1, len(T))
    u, ix = np.unique(spec, axis=0, return_index=True)
    loc = (reps[ix // 65536] + 2 * cc.bits[ix % 65536]) @ C.T / 8
    print(len(D), len(u), u[-1], len(W))
    np.savez("period.npz", u=u, ix=ix, loc=loc)


def test():
    u = np.load("period.npz")["u"]
    a, b, c, d, e = u.T
    f = 1 + a / 32 + b / 512
    h = -1 - a / 36 + (c + d) / 4320
    j = -b / 512 + e / 18432
    for v in (0, 1):
        ind = np.where((abs(h) > 1.0e-6) | (abs(f) > 1.0e-6))[0]
        if v == 0:
            print(max(-f[h > 1.0e-6] / h[h > 1.0e-6]), min(-f[h < -1.0e-6] / h[h < -1.0e-6]))
        z = linprog(
            [0, v, 30],
            np.c_[-h, -j, -np.ones(len(u))],
            f,
            bounds=[(0, 1), (0, 1 if v else 0), (0, None)],
            options=dict(threads=1),
        )
        q = z.ineqlin.marginals < -1.0e-6
        print(v, z.x, u[q])


if __name__ == "__main__":
    gen()
    test()
