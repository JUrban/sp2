import os, time, numpy as np

os.environ.update(
    POWER="6",
    C0="540",
    EDGE=".02",
    TE="2.8e-5",
    RE="1.6e-7",
    SE="2.5e-6",
    REF="1",
    EIG="1.1e-8",
)
a = np.load("fit.npz")
os.environ["NECK"] = str(a["neck"])
from diagwt import WithCap

os.environ["EPS"] = str(a["eps"])
spec = ",".join(
    ":".join(str(a[f"cap{i}_{k}"]) for k in ("j", "m", "ell", "f"))
    for i in range(int(a["count"]))
)


def go(tag, zz):
    st = time.time()
    m = WithCap(
        float(a["T"]), len(a["z"]) - 1, len(a["aux"]), int(a["p"]), int(a["h"]), spec
    )
    from diagfit import Diag

    m.dg = Diag(m)
    h, price = np.array(zz).T

    def F(Y):
        u = Y[:, None] * (4 * m.T)
        return np.maximum(0.0, 1.0 - u / h)

    x = x0 = h
    m.func = F
    m.price = price
    Y = np.unique(
        np.r_[
            a["Y"],
            np.linspace(0, 0.1, 65),
            np.maximum(0, x[:, None] + np.arange(-6, 7)[None, :] * 0.00011).ravel()
            / (4 * m.T),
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
    d = m.dg.K[m.dg.K >= 4 * m.r]
    X = np.unique(np.r_[X, d * 4, np.linspace(4 * m.r, 12.5, 50) * 4])
    print("extra", m.dg.n, m.dg.D, m.dg.e, flush=True)
    for it in range(int(os.getenv("ITER", "20"))):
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
        dg = m.dg.save()
        data = m.data()
        print("B", dg["B"], "A-F", dg["A"] - dg["F"], flush=True)
        np.savez(
            os.getenv("NAME", "dres"),
            **data,
            **{"dg" + k: v for k, v in dg.items()},
            Y=Y,
            X=X,
            val=v,
            dY=m.duals[0],
            dX=m.duals[1],
            x0=x[0],
            x1=x[1],
            dx0=m.duals[2],
            dx1=m.duals[3],
            nu=m.nu.value,
        )
        return


if __name__ == "__main__":
    choices = {
        "V": [(0.2, 7070)],
        "X": [(0.15, 7045)],
        "Y": [(0.125, 7040), (0.15, 7045), (0.2, 7070)],
    }
    tag = os.getenv("TAG", "Y")
    go(tag, choices[tag])
