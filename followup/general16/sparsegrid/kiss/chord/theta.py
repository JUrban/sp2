from chord import *
from g import a as A, b as B, q

caps = np.c_[A, B]
wt = caps.sum(axis=1) // 2
assert np.array_equal(wt, wt[roots][types])


def solve(weight, mode=0, out=None):
    y, d, W = setvar()
    if mode >= 1:
        w = []
        for j in range(4):
            for k in range(60):
                w.append(np.bincount(c[j], weights=caps[:, k], minlength=R))
        w = np.unique(w, axis=0)
        row = i[np.argmax(w, axis=1)]
        u = cp.multiply(n[row], w @ y)
        W.append(u <= 7 * d[row])
    if mode >= 2:
        W.append(u >= 4 * d[row])
    W.append(weight @ d == 1.0)
    obj = (mult * weight[i] * weight[b]) @ y
    prob = cp.Problem(cp.Maximize(obj / 128), W)
    res = prob.solve(solver="CLARABEL", tol_gap_abs=1.0e-7, tol_gap_rel=1.0e-7, tol_feas=1.0e-7)
    print(
        weight,
        mode,
        res and res * 128,
        prob.status,
        d.value * res * 128 if d.value is not None else None,
        flush=True,
    )
    if out:
        np.savez(out, c=y.value, val=res * 128, d=d.value)


if __name__ == "__main__":
    for j in [0, 2]:
        solve(wt[roots], j, "pay%d" % j)
        solve(np.ones(4), j, "ord%d" % j)
