from model import *
from itertools import combinations_with_replacement
from math import sqrt


def gen(H, deg=15, grid=17, offset=0):
    tmax = (4 + H[:, None] + H) / (2 * np.sqrt((4 + H[:, None]) * (4 + H)))
    if os.getenv("CLUSTER"):
        lo = np.array(
            [
                -0.96,
                -0.85,
                -0.75,
                -0.7,
                -0.64,
                -0.6,
                -0.52,
                -0.46,
                -0.4,
                -0.36,
                -0.31,
                -0.27,
                -0.23,
                -0.17,
                -0.135,
                -0.1,
                -0.04,
                0.0,
                0.04,
                0.08,
                0.105,
                0.13,
                0.16,
                0.22,
                0.26,
                0.3,
                0.34,
                0.375,
                0.42,
                0.465,
            ]
        )
        aa = np.unique(
            np.r_[-1, lo[np.linspace(0, len(lo) - 1, max(1, grid - 2)).round().astype(int)], 0.5]
        )
    else:
        aa = np.linspace(-1, 0.5, grid)
    angles = np.unique(np.r_[aa, tmax.ravel()])
    data = base(H, deg, angles=angles)
    t = data["t"]
    a, inv = np.unique(t, return_inverse=True)
    data.update(angles=a, inv=inv.ravel())
    return data


def img(x, deg):
    return int(np.sqrt(x.shape[0] * 2))


def diagvec(z):
    i, j = np.triu_indices(len(z))
    return z[i] * z[j] * np.where(i == j, 1.0, np.sqrt(2.0))


def pack(x):
    j, i = np.tril_indices(x.shape[-1])
    return x[..., i, j] * np.where(i == j, 1.0, np.sqrt(2.0))


def solve2(data, extra, verbose=False):
    st = time.time()
    n = data["n"]
    s = data["s"]
    c = data["cost"]
    comp = [sparse.csc_matrix(np.r_[np.ones(n), np.zeros(s - n)][None, :])] + data.get("eq", [])
    ne = sum(x.shape[0] for x in comp)
    comp.extend(extra)
    comp.extend([-A for A in data["psd"]])
    dual = sparse.vstack(comp).tocsc()
    dual.eliminate_zeros()
    q = dual.shape[0]
    lin = q - ne - sum(A.shape[0] for A in data["psd"])
    A = sparse.vstack([-dual.T, -sparse.eye(q, format="csc")[ne:]])
    b = np.r_[-c, np.zeros(q - ne)]
    cones = [cl.NonnegativeConeT(s + lin)] + [cl.PSDTriangleConeT(img(x, 0)) for x in data["psd"]]
    par = cl.DefaultSettings()
    par.verbose = verbose
    par.max_threads = 1
    par.tol_gap_abs = par.tol_gap_rel = par.tol_feas = float(os.getenv("TOL", 2.0e-8))
    par.max_iter = 200
    par.max_step_fraction = 0.99
    par.static_regularization_constant = 1.0e-9
    par.chordal_decomposition_enable = False
    solver = cl.DefaultSolver(
        sparse.csc_matrix((q, q)), np.r_[1.0, np.zeros(q - 1)], A.tocsc(), b, cones, par
    )
    res = solver.solve()
    z = np.array(res.z[:s])
    print(
        "result",
        res.status,
        round(C * res.obj_val, 4),
        round(C * res.obj_val_dual, 4),
        n,
        s,
        lin,
        res.iterations,
        round(time.time() - st, 2),
        flush=True,
    )
    print("H", data["H"], "fractions", z[:n].round(5), flush=True)
    return z, res
