from kt import *
from upper_bounds.refine_edges import dimension
from copy import copy
from scipy.linalg.blas import dsyrk
import time, os


def newfit(size):
    return Fit(size, b.copy(), [u.copy() for u in F], prices * (N - 2) / (size - 2))


def trans(obj, kmax):
    # Basis rescaling and rotation into principal directions.
    qs = np.r_[np.cos(np.linspace(0, np.pi, 190)) * 0.75 - 0.25, np.linspace(0.5, cap, 14)]
    G = []
    for k, L in enumerate(obj.F[:kmax]):
        w = (1 - qs**2) ** (0.5 * k)
        Z = basis(qs, len(L) - 1, k) * w[:, None]
        _, s, T = np.linalg.svd(Z, full_matrices=False)
        R = T.T * np.minimum(200, 9 / (s + 1.0e-9))
        if len(L) > 2:
            R[-2:] *= float(os.getenv("FLEX", "3.0"))
        Q = np.linalg.svd(np.linalg.solve(R, L), full_matrices=False)[2]
        obj.F[k] = L @ Q.T
        G.append(R * min(dimension(16, k) ** 0.45, 320.0))
    return G


def negcut(mat, rhs, v, sc, tol=5.0e-7, floor=None, ignore=True):
    # cost quadratic. enforce nonnegativity on the first s variables
    n, m = mat.shape
    x = v / sc
    if ignore:
        ds = np.flatnonzero(x < max(2.0, np.sqrt(max(1.0, rhs.max() - (floor or -5)) * 2.0)))
    else:
        ds = np.arange(len(x))
    for _ in range(10):
        g = np.zeros((len(ds), m))
        g[np.arange(len(ds)), ds] = -1.0
        A = np.vstack([mat, g])
        r = np.r_[rhs, -x[ds]]
        u = np.r_[np.ones(n), np.zeros(len(ds))]
        if floor is not None:
            A = np.vstack([A, np.zeros(m)])
            r = np.r_[r, floor]
            u = np.r_[u, 1.0]
        p, t, y = r9.minimax(A, r, u, tol)
        bad = np.flatnonzero(p[: len(v)] + x < -1.0e-8)
        if min(p[: len(v)] + x, default=0.0) > -1.0e-7 or len(np.setdiff1d(bad, ds)) == 0:
            p[: len(x)] = np.maximum(p[: len(x)], -x)
            return p, t, y[:n]
        ds = np.union1d(ds, bad)
    raise ValueError("negativity violation")


def sel(x, v, w, d=3):
    j = v.argsort()[::-1]
    _, k = np.unique(x[j].round(d), return_index=True, axis=0)
    return j[np.sort(k)[:w]]


def copyfit(f, step, changes, bs, fr, p, scale=1.0):
    new = copy(f)
    new.F = f.F.copy()
    db, df, dk = np.split(p, [len(bs), len(bs) + len(fr)])
    new.b = np.maximum(0.0, f.b + scale * db * bs)
    new.fees = np.maximum(0.0, f.fees + scale * df * fr)
    for k, T in enumerate(changes):
        j = min(7, len(T))
        off = j * len(T)
        new.F[k] = f.F[k].copy()
        new.F[k][:, :j] += scale * T @ dk[:off].reshape(len(T), j)
        dk = dk[off:]
    return new


def select_cut(a, rhs, x, T, L, nmax, iterations=6, prior=(), floor=None):
    # solve a small active set of peak constraints, adding missing violators
    ix = np.unique(np.r_[sel(x, rhs, nmax, 3), np.asarray(prior, dtype=int)])
    for ii in range(iterations):
        p, t, y = negcut(a[ix], rhs[ix], T, L, floor=floor)
        vv = np.zeros_like(rhs)
        vv[ix] = y
        gap = rhs + a @ p
        if gap.max() < t + 1.0e-4:
            break
        rank = ix[y.argsort()[::-1]]
        ix = np.union1d(rank[: nmax + 100], sel(x, gap, 175, 5))
    return p, t, vv, gap.max()


def rates(obj, step):
    size = obj.size
    u = 0.00012 * size
    bs = np.minimum([dimension(16, j) for j in range(1, len(obj.b) + 1)], size) * u * step / size**2
    fr = np.full_like(obj.fees, 120 * u * step / size**2)
    fr[obj.rules[:, 2] == 12] *= 0.06
    fr[np.logical_and(obj.rules[:, 2] == 14, obj.rules[:, 3] > 0)] *= 5.0
    return bs, fr


def update(obj, x, trans, step=0.05, iterations=6, limit=460, prior=(), floor=None):
    size = obj.size
    changes = [g * (step * (0.00012 * size) ** 0.5 / size) for g in trans]
    bs, fr = rates(obj, step)
    raw, wt, pair, fees, gg = obj.linear(x, changes, True)
    rhs = raw * wt
    a = np.column_stack([pair * bs, fees * fr, *gg]) * wt[:, None]
    p, t, y, worst = select_cut(
        a,
        rhs,
        x,
        np.r_[obj.b, obj.fees],
        np.r_[bs, fr],
        limit,
        iterations=iterations,
        prior=prior,
        floor=floor,
    )
    trial = copyfit(obj, step, changes, bs, fr, p)
    v = trial.linear(x, full=True)[0] * wt
    linear = rhs + a @ p
    nonlin = v - linear
    opt = -y @ (a @ p)
    err = y @ nonlin
    pred = y @ linear
    return trial, dict(
        t=t,
        y=y,
        wt=wt,
        rhs=rhs,
        gap=linear,
        nl=nonlin,
        norm=p @ p,
        nact=sum(y > 1.0e-5),
        price=opt,
        err=err,
        pred=pred,
        dom=np.max(abs(v - linear)),
    )


def stats(v):
    return "max %.3f pred %.3f (%.3f) act %d cost %.3g risk %.3g %.3g y %.4g" % (
        v["rhs"].max(),
        v["t"],
        v["gap"].max(),
        v["nact"],
        v["norm"],
        v["err"],
        v["dom"],
        v["y"].sum(),
    )


def save(where, fit, **kw):
    np.savez(
        where,
        size=fit.size,
        b=fit.b,
        fees=fit.fees,
        rules=fit.rules,
        **{"F%d" % k: u for k, u in enumerate(fit.F)},
        **kw,
    )


def read(where, size=None, brief=False):
    a = np.load(where)
    src = a["size"].item()
    fit = Fit(
        size or src,
        a["b"],
        [a["F%d" % k] for k in range(len(a["b"]) // 2 + 1)],
        a["fees"] * (src - 2) / ((size or src) - 2),
    )
    if len(fit.b) == 74 and len(fit.F[0]) == 39:
        # Legacy checkpoints had only 74 pair terms and one trailing zero block omitted.
        fit.b = np.r_[fit.b, 0.0, 0.0]
        fit.F.append(np.zeros((1, 1)))
    assert [len(g) for g in fit.F] == list(range(len(fit.F), 0, -1))
    assert len(fit.b) == 2 * len(fit.F) - 2
    if len(fit.fees) != len(fit.rules):
        fit.rules = a["rules"]
    return fit if brief else (fit, a["x"], a)


if __name__ == "__main__":
    size = int(sys.argv[1]) if len(sys.argv) > 1 else N
    fit = newfit(size)
    T = trans(fit, 11)
    x = np.vstack([np.load(z)["y"] for z in ("grid.npz", "grid128.npz")])
    v = fit.linear(x)
    x = x[sel(x, v, 1500)]
    for step in (0.02, 0.08, 0.2, 0.4, 1.0):
        st = time.time()
        trial, res = update(fit, x, T, step)
        print("%.2fs step %.3g" % (time.time() - st, step), stats(res), flush=True)
        z = trial.grid(128)
        u = trial.refine(z[:425], 45)
        vv = trial.linear(u[:, :3])
        print(
            "after step sample",
            np.round(vv.max(), 3),
            np.round((res["gap"] + res["nl"]).max(), 3),
            u[vv.argmax(), :3],
            flush=True,
        )
        save("try%g" % step, trial, x=x, **res)
