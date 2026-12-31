"""Fit identities to W0 at individual edges of one star."""

from pathlib import Path
import numpy as np, json, lzma, sys, os
from scipy import sparse
import clarabel as cl

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "angular/record/kr"))
from upper_bounds import edge_basis as eb


def setup(name, count=850):
    h1 = Path(__file__).resolve().parents[2] / "mean280/taper/total"
    a = np.load(h1 / "search" / name / "final.npz")
    f = json.loads(lzma.decompress((h1 / name / "certificate.json.xz").read_bytes()))
    h = f["h"][0] / f["h"][1]
    N = f["N"]
    scale = 2 ** round(np.log2(float(sum(f["b"]) / 2**232 / a["b"].sum())))
    last = 1 - 2 / (4 + h)
    x = np.unique(
        np.r_[
            0.75 * np.cos(np.linspace(0, np.pi, count)) - 0.25,
            np.linspace(0.5, last, 91),
            np.arange(-64, 34) / 64,
        ]
    )
    x = x[(x >= -1) & (x <= last)]
    zz = np.maximum(x - 0.5, 0.0) * 8 / h
    t = np.minimum(x, 0.5)
    d = 1 - zz
    D = 0
    for k in range(37):
        z = np.c_[eb.evaluate(t, 36 - k, k, True), zz, zz**2]
        F = z @ a["F%d" % k]
        if k == 0:
            B = F
        D += (1 - x * x) ** k * np.sum(F * F, axis=1)
    mesh, j, p, q, v = np.array(f["tilt"]).T
    p = p / 64
    q = q / 64
    v = v * 3.0 / 2**42 / scale
    L = (p * p + q * q) * 0.5 + p * q * x[:, None]
    K = (L * np.maximum(0.0, 1 - np.abs(mesh * x[:, None] - j))) @ v
    U = d * D + (N - 1) * K
    lower = np.where(x < 0.5, D, 0.0)
    W = np.polynomial.chebyshev.chebvander((4 * t + 1) / 3, 36)
    P = np.c_[W, zz, zz**2]
    # coefficients in Chebyshev basis
    C = np.linalg.lstsq(P, B, rcond=None)[0]
    A, s, T = np.linalg.svd(C)
    return locals()


def fit(F, Y, risk):
    # Y >= c + Fv. Max c - risk |v|^2
    n, k = F.shape
    scales = np.maximum(1.0, np.max(np.abs(F), axis=1))
    m = np.c_[np.ones(n), F] / scales[:, None]
    B = cl.DefaultSettings()
    B.verbose = False
    B.max_threads = 1
    B.tol_gap_abs = B.tol_gap_rel = B.tol_feas = 2.0e-10
    obj = sparse.diags([0.0] + [risk * 2.0] * k).tocsc()
    alg = cl.DefaultSolver(
        obj, np.r_[-1.0, np.zeros(k)], sparse.csc_matrix(m), Y / scales, [cl.NonnegativeConeT(n)], B
    )
    r = alg.solve()
    v = np.array(r.x[1:])
    c = float(np.min(Y - F @ v))
    return c, v


if __name__ == "__main__":
    for name in sys.argv[1:] or ["fifth"]:
        a = setup(name)
        globals().update({k: a[k] for k in "x D K U lower scale C A s T P B d N h".split()})
        print(name, h, scale, "D min max", D.min(), D.max(), "U mean", U.mean(), "rank", s.size)
        print("sv", s.round(5))
        for rank in [8, 12, 16, 20, 24, 28, 33]:
            L = P @ (A[:, :rank] * s[:rank])
            for risk in [1.0, 0.2, 2.0] if rank == 20 else [1.0]:
                a, v = fit(L, lower, risk / (4 * N))
                b, z = fit(L, -U, risk / (4 * N))
                b = -b
                z = -z
                print(
                    rank,
                    risk,
                    "c,C=%.5f %.5f" % (a, b),
                    "norm %.6f %.6f dot %.6f" % (v @ v, z @ z, v @ z),
                    "ratio %.5f" % ((a - v @ v / (4 * N)) / (b + z @ z / (4 * N))),
                )
