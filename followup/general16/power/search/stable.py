"""Iterated linearized peak suppression. Not a proof."""

import speed
from sweep import *
from hess import spectra

CLIP = float(os.getenv("CLIP", "2."))


# Adaptive changes in the projected kernels by using the aggregate curvature
def correct(f, X, w, step, scale):
    if not CLIP:
        return
    old = f.trans
    f.trans = f.unmodified
    mod = []
    keep = w > 1.0e-10
    for k, v, V, H0 in spectra(f, X[keep], (scale * w)[keep]):
        diag = 1.0 + CLIP * step * step * np.maximum(v, 0.0)
        M = V / np.sqrt(diag)
        mod.append(f.unmodified[k] @ M)
    f.trans = mod


IV = int(os.getenv("ITERS", "4"))
LIM = int(os.getenv("LIM", "445"))


def free(v):
    return np.array(v, float)


def solve(A, r, c, sc, floor=None, tol=2.0e-6):
    n = len(r)
    idx = np.flatnonzero(c < sc * max(1.0, np.sqrt(max(1.0, r.max()) * 2)))
    ratio = c / sc
    for k in range(10):
        extra = np.zeros((len(idx), A.shape[1]))
        extra[np.arange(len(idx)), idx] = -1.0
        m = np.vstack([A, extra])
        b = np.r_[r, -ratio[idx]]
        u = np.r_[np.ones(n), np.zeros(len(idx))]
        if floor is not None:
            m = np.vstack([m, np.zeros((1, m.shape[1]))])
            b = np.r_[b, floor]
            u = np.r_[u, 1.0]
        p, t, y = speed.minimax(m, b, u, tol)
        bad = np.flatnonzero(p[: len(c)] < -ratio - 1.0e-7)
        if not np.setdiff1d(bad, idx).size:
            p[: len(c)] = np.maximum(p[: len(c)], -ratio)
            return p, t, y[:n]
        idx = np.union1d(idx, bad)
    raise ArithmeticError("nonnegativity cuts")


def take(X, value, num, d=5):
    idx = np.argsort(-value)
    j = np.unique(X[idx].round(d), axis=0, return_index=True)[1]
    return idx[np.sort(j)[:num]]


def cuts(A, r, X, c, sc, nprior=0, limit=LIM):
    idx = np.union1d(take(X, r, limit, 3), np.arange(nprior))
    for it in range(IV):
        p, t, y = solve(A[idx], r[idx], c, sc)
        g = r + A @ p
        if g.max() < t + 1.0e-4:
            break
        if it + 1 < IV:
            keep = idx[y.argsort()[::-1][: int((y > 1.0e-9).sum()) + 20]]
            mask = np.flatnonzero(g > t + 1.0e-5)
            idx = np.union1d(keep, mask[take(X[mask], g[mask], 180)])
    vv = np.zeros_like(r)
    vv[idx] = y
    return p, t, vv, g


def update(f, X, step, prior=0, rate=0.8):
    vals, D, P, Q, L = f.values(X, True)
    c = np.r_[f.b, f.fees]
    bs, fr = f.rates()
    sc = np.r_[bs, fr]
    unit = (f.N - 1) ** 2 / np.clip(D, 0.4, 30.0)
    A = np.column_stack([P * bs, Q * fr, *L])
    A *= step * unit[:, None]
    r = vals * unit
    delta, t, w, g = cuts(A, r, X, c, sc * step, prior)
    act = np.sum(w > 1.0e-8)
    dd = f.move(delta, step)
    raw = dd.values(X)[0] * unit
    nonlinear = raw - g
    risk = w @ nonlinear
    cond = -w @ (g - r)
    # contraction
    best = rate
    if risk > 0 and risk * 2 > max(cond, 1.0e-5):
        best = min(rate, max(0.06, cond * 0.6 / risk))
    if os.getenv("NORISK"):
        best = rate
    hit = t
    hh = f.move(delta, step * best)
    hh.b = hh.b.clip(0)
    hh.fees = hh.fees.clip(0)
    cost = np.linalg.norm(delta)
    pred = r + best * (g - r) + best**2 * nonlinear
    info = dict(raw=r, g=g, w=w, nl=nonlinear, t=t, frac=best, unit=unit)
    msg = (
        f"max {r.max():.4g} pred {hit:.4g} ({g.max():.4g}) bump {nonlinear.max():.4g} "
        f"act {act} cost {cost:.3g} risk {risk:.4g}/{cond:.4g} rate {best:.4g}"
    )
    return hh, w, pred, msg, info


def initial(f, h):
    z = []
    for name in ["initial", "wide"]:
        p = np.load(name + ".npz")
        tr = p["x"]
        X = np.column_stack([tr, np.zeros_like(tr)])
        z.append(X[feasible(X)])
        y = np.maximum(0, (tr - 0.5) * 8)
        y = np.broadcast_to(np.minimum(np.max(y, axis=1), h[-1])[:, None], tr.shape)
        X = np.column_stack([tr, y])
        z.append(X[feasible(X)])
    x, y = grid(f, h)
    return unique(np.vstack(z + [x]))


def go(f, X, h, prefix="t", count=12, step=0.45, rate=0.86, res=64, prior=0):
    f.prep()
    f.unmodified = f.trans.copy()
    if hasattr(f, "first"):
        X0, y0, u0 = f.first
        correct(f, X0, y0, step, u0)
        prior = int((y0 > 1.0e-8).sum())
    start = time.time()
    if X is None:
        X = initial(f, h)
    else:
        X = X[feasible(X) & (X[:, 3:].max(axis=1) <= max(h) + 0.0001)]
        u, v = grid(f, h, res=res)
        X = unique(np.vstack([X, u[:520]]))
    print(
        "n",
        f.N,
        "support",
        h,
        "start",
        X.shape,
        "params",
        f.rank * sum(len(g) for g in f.trans),
        flush=True,
    )
    tr = []
    np.set_printoptions(precision=4)
    for j in range(count):
        st = time.time()
        ff, w, q, msg, info = update(f, X, step, prior, rate)
        correct(ff, X, w, step, info["unit"])
        t1 = time.time()
        r = res + [0, 17, -6, 25, 9, 38][j % 6]
        z, v = grid(ff, h, res=r)
        rank = w.argsort()[::-1]
        active = rank[: int((w > 1.0e-8).sum()) + 20]
        tr.append(X[active])
        zz = X[take(X, q, 580, 4)]
        new = unique(np.vstack([X[active], z[:500], zz, *tr[-3:-1]]))
        if j % 3 == 2 or j + 1 == count:
            ff.save(prefix + str(j), x=X, z=z, y=v, advance=new, **info)
        print(
            f"{j:3d} {time.time() - start:6.1f} dt {t1 - st:.2f} s{step:.2f} {msg} grid {v[0]:.4g} {z[0]}",
            flush=True,
        )
        prior = len(active)
        if os.getenv("ADAPT"):
            if info["frac"] < rate * 0.6 or info["g"].max() > info["t"] + max(50, abs(info["t"])):
                step = max(step * 0.72, float(os.getenv("LOW", ".45")))
            elif info["frac"] == rate and info["w"] @ info["nl"] < 8.0:
                step = min(step * 1.14, float(os.getenv("HIGH", "2.8")))
        f, X = ff, new
    return f, X


if __name__ == "__main__":
    case = sys.argv[1]
    out = sys.argv[2]
    h = list(map(float, sys.argv[3].split(",")))
    if case in ["initial", "wide"]:
        f = start(case, int(os.getenv("KEEP", "17")), int(os.getenv("TOP", "16")))
        X = None
    else:
        f = read(case)
        c = np.load(case)
        X = c["advance"]
        f.first = c["x"], c["w"], c["unit"]
    if os.getenv("TRUNC"):
        take0 = int(os.getenv("TRUNC"))
        f.b = f.b.reshape(len(f.slope), -1)[:, :take0].copy().ravel()
    go(
        f,
        X,
        h,
        out,
        int(os.getenv("COUNT", "16")),
        float(os.getenv("STEP", ".65")),
        float(os.getenv("RATE", ".88")),
        int(os.getenv("RES", "71")),
    )
