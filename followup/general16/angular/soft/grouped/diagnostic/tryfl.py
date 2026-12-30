import os, sys, time, numpy as np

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

    if tag == "6":
        ends = 4 * (16384 / np.array([16370, 16357, 16345, 16335])) ** 2 - 4
        pw = np.array([1.0, 0.985, 0.971, 0.958])
        price = np.r_[price, 7220, 7244]

    def F(Y):
        u = Y[:, None] * (4 * m.T)
        P = np.where(
            u <= x, (1 - rate * u) * np.minimum(1, np.maximum(0, (x + width - u) / width)), 0.0
        )
        if tag == "6":
            C = np.searchsorted(ends, u.ravel())
            P = np.c_[P, np.r_[pw[:3], 0, 0][C], np.r_[pw, 0][C]]
        return P

    if tag == "6":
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
    if tag == "6":
        Y = np.unique(np.r_[Y, x0 / (4 * m.T), (x0 + 1.0e-11) / (4 * m.T)])
    m.testfit()
    v = m.solve(([a["x0"], a["x1"]], Y, a["X"]))
    print(tag, "objective", v, "nu", m.nu.value, "time", time.time() - st, flush=True)
    np.savez("trial" + tag, **m.data())
    print("saved")


if __name__ == "__main__":
    q = [(0.002, 1.0e-6, 0.0, 7031), (0.01, 1.0e-6, 0.0, 7161)]
    label = sys.argv[1]
    if label == "2":
        q.append((0.024, 0.00001, 2.3, 7170))
    if label == "3":
        q.extend([(0.024, 0.00001, 2.4, 7060), (0.05, 0.00001, 2.5, 7150)])
    if label == "4":
        q.extend([(0.08, 0.00001, 2.33, 7100), (0.2, 0.00001, 2.32, 7180)])
    if label == "5":
        q.extend([(0.01, 0.00001, 2.3, 7070), (0.024, 0.00001, 2.28, 7130)])
    if label == "6":
        q.append((0.04, 1.0e-6, 0.0, 7670))
    go(label, q)
