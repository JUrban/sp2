"""Explore the entire line of calibrated contact windows."""

from window import *


def measures():
    m = np.eye(4)[i][:, None, :] * np.eye(4)[b][:, :, None]
    return (mult[:, None, None] * m).reshape(R, 16).T


def matrix(t):
    return np.array([t, t, 135 - 120 * t, 135 / 16])


def scalar(y):
    d = y[diag] * n
    return (np.round(d, 4), d @ matrix(0), d @ matrix(1) - d @ matrix(0))


def base():
    y, d, W = setvar()
    E = rows()
    W.extend([E @ y <= 0, *capvar(y, d, 2)])
    return y, d, W


def run():
    y, d, W = base()
    c0 = cp.Parameter(4)
    h = cp.Parameter(R)
    pc = cp.Problem(cp.Maximize(h @ y / 4320.0), W + [c0 @ d == 1])
    for step in range(21):
        t = step / 20
        c0.value = matrix(t)
        h.value = mult * c0.value[i] * c0.value[b]
        v = pc.solve(solver="CLARABEL", tol_gap_abs=1.0e-9, tol_gap_rel=1.0e-9, tol_feas=1.0e-9)
        q = y.value * (v * 4320)
        x, m, a = scalar(q)
        print("s", t, "squared count", round(v * 4320, 5), pc.status, x, round(a, 2), flush=True)
        np.save("scan/j%d" % step, q)


def uniform():
    y, d, W = base()
    F = measures()
    sc = np.array([4320.0, 4320.0, 32.0, 512.0])
    M = cp.reshape((F / sc.repeat(4)[:, None] / np.tile(sc, 4)[:, None]) @ y, (4, 4), order="C")
    x = cp.reshape(cp.multiply(1 / sc, d), (4, 1), order="C")
    W.append(cp.bmat([[np.ones((1, 1)), x.T], [x, M]]) >> 0)
    W.extend([d[0] + d[1] == 120 * d[2]])
    # Stronger new inequalities conditional on an extra selected point.
    h = np.array([1.0, 1.0, 15.0, 1.0 / 40])
    for k in range(4):
        W.append((mult * (i == k) * h[b]) @ y <= 4320 * d[k])
    pc = cp.Problem(cp.Maximize(matrix(0) @ d / 4320), W)
    v = pc.solve(solver="CLARABEL", tol_gap_abs=1.0e-9, tol_gap_rel=1.0e-9, tol_feas=1.0e-9)
    print("common trial", v * 4320, pc.status, scalar(y.value), flush=True)
    np.save("scan/common", y.value)


if __name__ == "__main__":
    run()
    uniform()
