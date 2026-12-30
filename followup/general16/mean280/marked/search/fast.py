import numpy as np
from scipy import linalg
from scipy.linalg.blas import dsyrk
import time, os


def solve_step(Q, rhs, weights, ids, tol):
    # dual predictor-corrector, normalizing columns of implicit inequality multipliers
    r = rhs[ids]
    u = weights[ids]
    K = Q[np.ix_(ids, ids)]
    l = len(ids)
    y = np.ones(l) / (u.sum() + 1.0e-24)
    z = np.maximum(K @ y - r, 0) + 0.1
    t = 0.0
    eye = np.diag_indices(l)
    for it in range(40):
        err = r - K @ y - u * t
        dual = 1 - u @ y
        gap = z @ y
        if gap < tol and np.max(np.abs(err + z)) < tol:
            break
        diag = z / y
        H = K.copy()
        H[eye] += diag + 1.0e-14
        try:
            factor = linalg.cho_factor(H, lower=True, check_finite=False, overwrite_a=True)
        except np.linalg.LinAlgError:
            H = K.copy()
            H[eye] += diag + 1.0e-9
            factor = linalg.cho_factor(H, lower=True, check_finite=False, overwrite_a=True)
        q = linalg.cho_solve(factor, u, check_finite=False)
        corr = 0
        for stage in range(2):
            w = linalg.cho_solve(factor, err + corr, check_finite=False)
            dt = (u @ w - dual) / (q @ u)
            dy = w - q * dt
            dz = corr - z - diag * dy
            sy = 1 / max(1, np.max(-dy / y))
            sz = 1 / max(1, np.max(-dz / z))
            if stage == 0:
                mu = min(1.0, (y + sy * dy) @ (z + sz * dz) / gap) ** 3 * gap / l
                corr = (mu - dy * dz) / y
        y += 0.993 * sy * dy
        z += 0.993 * sz * dz
        t += 0.993 * sz * dt
    return y, t, it


def solve(A, z, prior=(), steps=10, floor=-30, limit=510, tol=2.0e-5):
    st = time.time()
    n = len(z)
    up = np.argsort(-z)[: (limit if not len(prior) else 300)]
    ii = np.unique(np.r_[up, np.array(prior).astype(int)])
    a = np.vstack([A, np.zeros(A.shape[1])])
    zn = np.r_[z, floor]
    nm = np.maximum(1.0, np.linalg.norm(a, axis=1))
    a /= nm[:, None]
    rhs = zn / nm
    weights = 1 / nm
    Q = a @ a.T
    prep = time.time() - st
    show = os.getenv("DEBUG")
    if show:
        print("gram", a.shape, round(prep, 3))
    for j in range(steps):
        ids = np.r_[ii, n]
        y, t, it = solve_step(Q, rhs, weights, ids, tol)
        s = np.zeros(n + 1)
        s[ids] = y
        v = zn - (Q @ s) * nm
        Y = s[:-1] * weights[:-1]
        viol = np.maximum(0, v[:-1] - t)
        if show:
            print(
                "step",
                j,
                len(ii),
                round(t, 4),
                round(max(viol), 4),
                sum(viol > 0.05),
                sum(Y > 1.0e-9),
                it,
                round(time.time() - st, 3),
                flush=True,
            )
        if max(viol) < 0.08 or j == steps - 1:
            break
        remove = ii[(Y[ii] > 1.0e-10) | (t - v[ii] < 0.8)]
        if len(remove) > max(530, limit):
            remove = ii[(-Y[ii]).argsort()[: max(530, limit)]]
        missed = np.setdiff1d(np.where(viol > 0.04)[0], ii)
        best = missed[(-viol[missed]).argsort()[:220]]
        ii = np.unique(np.r_[remove, best, ii if j >= 4 else []]).astype(int)
    return -a.T @ s, t, v[:-1], Y, j + 1
