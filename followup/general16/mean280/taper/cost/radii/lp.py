from scipy.optimize import linprog, minimize_scalar
import numpy as np
from scipy.special import eval_gegenbauer as G
import os, sys, warnings

warnings.filterwarnings("ignore")


def g(t, d, n=16):
    x, y = np.ones_like(t), t
    p = [y]
    for j in range(1, d):
        x, y = y, ((2 * j + n - 2) * t * y - j * x) / (j + n - 2)
        p.append(y)
    return np.array(p).T


def trial(h, n=16, s=0.5):
    s = 1 - (1 - s) * 4 / (4 + h)
    d = int(os.getenv("DEG", 60))
    t = np.linspace(-1, s, 2001)
    Y = g(t, d, n)
    for i in range(12):
        r = linprog(np.ones(d), Y, -np.ones(len(t)), options={"threads": 1})
        assert r.success
        v = Y[:2001] @ r.x + 1
        idx = np.where((v[1:-1] >= v[:-2]) & (v[1:-1] > v[2:]) & (v[1:-1] > -0.002))[0] + 1
        more = []
        for j in idx:
            opt = minimize_scalar(
                lambda t: -float(g(t, d, n) @ r.x) - 1,
                bounds=(t[j - 1], t[j + 1]),
                method="bounded",
            )
            if opt.fun < -2.0e-8:
                more.append(opt.x)
        if not more:
            break
        Y = np.vstack([Y, g(np.array(more), d, n)])
        t = np.r_[t, more]
    z = (r.fun + 1) * (1 - h / 2) ** 4
    return (s, r.fun + 1, z, np.where(r.x > 0.001)[0][-1] + 1)


if __name__ == "__main__":
    for h in [
        0,
        0.001,
        0.005,
        0.01,
        0.025,
        0.05,
        0.1,
        0.15,
        0.2,
        0.3,
        0.4,
        0.5,
        0.6,
        0.7,
        0.75,
        0.8,
        0.9,
        1,
        1.1,
        1.25,
        1.4,
        1.5,
        1.6,
        1.7,
        1.8,
        1.9,
        2,
    ]:
        print("%.4f %.6f %.3f %.4f %d" % (h, *trial(h)), flush=True)
