from tilt import *
from scipy.optimize import linprog


def gegen(t, kmax=18):
    g = [np.ones(len(t)), t]
    for k in range(1, kmax):
        g.append(((14 + 2 * k) * t * g[-1] - k * g[-2]) / (14 + k))
    return np.array(g[1:]).T


def mix(L, Y, G, m, risk, shift=None):
    # Y <= c - G p + L v
    n, k = L.shape
    d = G.shape[1]
    B = cl.DefaultSettings()
    B.verbose = False
    B.max_threads = 1
    B.tol_gap_abs = B.tol_gap_rel = B.tol_feas = 2.0e-10
    obj = sparse.diags([0.0] * (1 + d) + [risk * 2.0] * k).tocsc()
    a = np.c_[-np.ones(n), G, -L]
    pen = 1.0 / m
    if shift is None:
        shift = np.zeros(k)
    cons = sparse.vstack(
        [sparse.csc_matrix(a), sparse.diags(-np.ones(d), 1, shape=(d, 1 + d + k))]
    ).tocsc()
    alg = cl.DefaultSolver(
        obj,
        np.r_[1.0, np.full(d, pen), -2 * risk * shift],
        cons,
        np.r_[-Y, np.zeros(d)],
        [cl.NonnegativeConeT(n + d)],
        B,
    )
    r = alg.solve()
    p = np.maximum(0.0, np.array(r.x[1 : 1 + d]))
    v = np.array(r.x[1 + d :])
    c = float(np.max(Y + G @ p - L @ v))
    return c, v, p


def price(a, rank=23, deg=12, r=1.0):
    x, D, d, U, B, A, P, s, N = [a[k] for k in "x D d U B A P s N".split()]
    G = gegen(x, deg)
    L = P @ (A[:, :rank] * s[:rank])
    low = np.where(x < 0.5, D, 0.0)
    c, v = fit(L, low, 1.0 / (4 * N))
    C, z, p = mix(L, U, G, N - 1, r / (4 * N))
    return c, v, C, z, p


if __name__ == "__main__":
    for name in sys.argv[1:] or ["fifth"]:
        a = setup(name, 1600)
        N = a["N"]
        print("name", name)
        for r in [0.001, 0.01, 0.03, 0.05, 0.1, 0.2, 0.4, 1.0]:
            c, v, C, z, p = price(a, r=r)
            print(
                "%.3f c %.5f U raw %.5f net %.5f P1 %.1f cost %.2f ratio %.4f dot %.1f"
                % (
                    r,
                    c,
                    C,
                    C + p.sum() / N,
                    p.sum(),
                    z @ z,
                    (c - v @ v / (4 * N)) / (C + p.sum() / N),
                    v @ z,
                )
            )
