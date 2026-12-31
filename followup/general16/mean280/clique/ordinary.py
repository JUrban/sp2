import numpy as np
from scipy.optimize import linprog


def P(t, k=14, n=16):
    t = np.array(t, float)
    g = [t * 0 + 1, t]
    for d in range(1, k):
        g.append(((2 * d + n - 2) * t * g[d] - d * g[d - 1]) / (d + n - 2))
    return np.stack(g, axis=-1)


def go(k, deg=24, res=1600, upper=None, penalty=0.0):
    n = 17 - k
    t = np.r_[1 / (k + 1), np.linspace((2.0 - k) / (2 * (k + 1)), -1.0, res)]
    # include integer norms, 16,14,12,10,8,6,4 as valid
    y = 2.0 * (k + 1) / k
    for d in [6, 8, 10, 12, 14, 16]:
        a = 1.0 - d / (2 * y)
        if a >= -1:
            t = np.r_[t, a]
    C = P(t, deg, n)[:, 1:]
    cap = [(0, None)] * len(t)
    cap[0] = (0, upper)
    obj = np.ones(len(t))
    obj[0] -= penalty
    sol = linprog(-obj, A_ub=-C.T, b_ub=np.ones(deg), bounds=cap, options={"threads": 1})
    if not sol.success:
        print(sol.message)
        return
    tot = 1.0 - sol.fun
    sel = sol.x > 1.0e-6
    support = np.round(np.c_[2 * y * (1 - t[sel]), sol.x[sel]], 3).tolist()
    print("%2d size %.4f deg %.4f" % (k, tot, sol.x[0]), support)
    return int(tot + 0.0001)


if __name__ == "__main__":
    for r in range(2):
        u = 1
        for k in range(15, 0, -1):
            u = go(k, deg=38, upper=u if r else None)
