import os, time, numpy as np

os.environ.update(
    POWER="6", C0="540", EDGE=".02", TE="2.8e-5", RE="1.6e-7", SE="2.5e-6", REF="1", EIG="1.1e-8"
)
a = np.load("fit.npz")
os.environ["NECK"] = str(a["neck"])
from weightcap import WithCap

os.environ["EPS"] = str(a["eps"])
spec = ",".join(
    ":".join(str(a[f"cap{i}_{k}"]) for k in ("j", "m", "ell", "f")) for i in range(int(a["count"]))
)


def go(tag, zz):
    st = time.time()
    m = WithCap(float(a["T"]), len(a["z"]) - 1, len(a["aux"]), int(a["p"]), int(a["h"]), spec)
    x, width, rate, price = np.array(zz).T

    ends = 4 * (16384 / np.array([16370, 16357, 16345, 16335])) ** 2 - 4
    pw = np.array([1.0, 0.985, 0.971, 0.958])
    price = np.r_[price, 7220, 7244]

    def F(Y, x=x):
        u = Y[:, None] * (4 * m.T)
        P = np.where(
            u <= x, (1 - rate * u) * np.minimum(1, np.maximum(0, (x + width - u) / width)), 0.0
        )
        C = np.searchsorted(ends, u.ravel())
        P = np.c_[P, np.r_[pw[:3], 0, 0][C], np.r_[pw, 0][C]]
        return P

    x0 = np.r_[x, ends]

    m.func = F
    m.price = price
    Y = np.unique(
        np.r_[
            a["Y"],
            np.linspace(0, 0.1, 65),
            np.maximum(0, x[:, None] + np.arange(-6, 7)[None, :] * 0.00011).ravel() / (4 * m.T),
            np.r_[x, x + 1e-11] / (4 * m.T),
        ]
    )
    Y = np.unique(np.r_[Y, x0 / (4 * m.T), (x0 + 1.0e-11) / (4 * m.T)])
    m.testfit()
    from general import keep, chain

    x = [a["x0"], a["x1"]]
    X = a["X"]
    if os.getenv("RES"):
        init = np.load(os.getenv("RES") + ".npz")
        x = [init["x0"], init["x1"]]
        X, Y = init["X"], init["Y"]
    for it in range(int(os.getenv("ITER", "15"))):
        g = x, Y, X
        v = m.solve(g)
        if v is None:
            break
        print(
            tag,
            it,
            "objective",
            v,
            "nu",
            m.nu.value,
            "time",
            round(time.time() - st, 2),
            "grid",
            *[len(j) for j in [*x, Y, X]],
            flush=True,
        )
        a1, a2 = m.separate2(g)
        print(
            "max",
            *[float("%.4g" % t.max()) for _, t in a1 + a2],
            "worst",
            *[np.round(v[t.argmax()], 7) for v, t in a1 + a2],
            flush=True,
        )
        data = m.data()
        data.update(Y=Y, X=X, val=v, dY=m.duals[0], dX=m.duals[1], nu=m.nu.value)
        for i, j in enumerate(x):
            data["x%d" % i] = j
            data["dx%d" % i] = m.duals[i + 2]
        np.savez("new%d" % it, **data)
        add = [keep(v, t, -1.0e-8) for v, t in a1]
        ext = [v[t > -2.0e-8] for v, t in a2]
        if not any(map(len, add + ext)):
            break
        x = [chain(np.vstack([v, u])) if len(u) else v for u, v in zip(add, x)]
        Y, X = [chain(np.r_[u, v]) for u, v in zip(ext, [Y, X])]


if __name__ == "__main__":
    q = [(0.002, 1.0e-6, 0.0, 7031), (0.01, 1.0e-6, 0.0, 7161)]
    q.append((0.04, 1.0e-6, 0.0, 7670))
    go("6", q)
