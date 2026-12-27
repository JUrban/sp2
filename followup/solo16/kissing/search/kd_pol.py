from kd import *
from pathlib import Path
import ctypes as ct
from functools import lru_cache
from scipy.optimize import minimize

Qp = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
fun = ct.CDLL(str(Path(__file__).with_name("kd_fast.so"))).scores
fun.argtypes = [ct.c_int] * 3 + [Qp] * 3 + [ct.c_double, ct.c_int, Qp, Qp]
fun.restype = None


class Eval:
    def __init__(self, T, z):
        self.T = T
        self.z = z
        v = T.norm * z
        assert T.r <= 12 and T.J == 4
        self.arg = [
            T.r,
            T.n,
            int(T.exact),
            v,
            np.ascontiguousarray(T.center),
            np.ascontiguousarray(T.fr4),
            T.q @ v,
        ]

    def __call__(self, p):
        y = np.zeros(len(p))
        fun(*self.arg, len(p), np.ascontiguousarray(p, dtype=float), y)
        return y

    def check(self, pts):
        assert np.max(abs(self(pts) - self.T.orbit(pts) @ self.z)) < 1.0e-10
        return True


def simplexes():
    a = [0, 0, 0, 0]
    b = [0, 0, 0, 1]
    c = [0, 0, 1, 1]
    return [
        np.array(q, dtype=float)
        for q in (
            [a, b, c, [0, 1, 1, 1]],
            [a, b, c, [0, 0.5, 0.5, 1]],
            [a, c, [0, 0.5, 0.5, 1], [0, 2 / 3, 2 / 3, 2 / 3]],
            [[1, 0, 0, 0], [1, 0, 1, 0], [1, 0.5, 0.5, 0]],
            [
                [2, 0, 0, 0],
                [
                    2,
                    0.5,
                    0,
                    0,
                ],
            ],
            [[3, 0, 0, 0]],
        )
    ]


def index(d, N):
    if d == 1:
        yield (N,)
        return
    for a in range(N + 1):
        for v in index(d - 1, N - a):
            yield (a,) + v


@lru_cache(None)
def mesh(d, N):
    idx = np.array(list(index(d, N)))
    pos = {tuple(v): i for i, v in enumerate(idx)}
    tab = []
    for v in idx:
        ns = [-1]
        for i in range(d):
            if not v[i]:
                continue
            for j in range(d):
                if i == j:
                    continue
                u = v.copy()
                u[i] -= 1
                u[j] += 1
                ns.append(pos[tuple(u)])
        tab.append(ns + [-1] * (d * d - len(ns)))
    return idx / N, np.array(tab)


def perm(v):
    if v[0] == 0:
        a, b, c = np.sort(abs(v[1:]))
        return np.array([0, a, b, -c if np.prod(v[1:]) < 0 else c])
    return v


def climb(ev, pts, m, N=24):
    d = len(pts)
    if d == 1:
        return pts
    bary, tab = mesh(d, N)
    score = ev(bary @ pts)
    peaks = np.nonzero(score >= np.r_[score, -1e20][tab].max(axis=1))[0]
    # gradient refinement on simplex via projected pairwise mass shifts.
    x = bary[peaks].copy()
    pairs = np.array(list(combinations_with_replacement(range(d), 2)))
    pairs = pairs[pairs[:, 0] != pairs[:, 1]]
    ix, iy = pairs.T
    step = 1.0 / N
    for k in range(24):
        h = np.minimum(
            step if k < 6 else 3 * step, 0.45 * np.maximum(1.0e-8, np.maximum(x[:, ix], x[:, iy]))
        )
        v = np.eye(d)[ix] - np.eye(d)[iy]
        ap = np.minimum(x[:, ix], h)
        am = np.minimum(x[:, iy], h)
        lo = ev(((x[:, None, :] - h[:, :, None] * v[None, :, :]) @ pts).reshape(-1, 4)).reshape(
            h.shape
        )
        hi = ev(((x[:, None, :] + h[:, :, None] * v[None, :, :]) @ pts).reshape(-1, 4)).reshape(
            h.shape
        )
        y0 = ev(x @ pts)
        delta = h * (lo - hi) * 0.5 / np.minimum(lo + hi - 2 * y0[:, None], -1.0e-30)
        stepv = np.maximum(-ap, np.minimum(am, delta))
        prop = x[:, None, :] + stepv[:, :, None] * v[None, :, :]
        y = ev((prop @ pts).reshape(-1, 4)).reshape(h.shape)
        best = y.argmax(axis=1)
        w = np.nonzero(y.max(axis=1) > y0)[0]
        x[w] = prop[w, best[w]]
        step *= 0.62 if k < 10 else 0.46
    # correct rounding and tag
    x = np.clip(x, 0.0, 1.0)
    x /= x.sum(axis=1)[:, None]

    # polish possible violations by local constrained optimization
    def objective(w):
        r = (pts[0] + w @ (pts[1:] - pts[0]))[None, :]
        diff = 1.0e-6 * (pts[1:] - pts[0])
        t = -1.0e4 * ev(np.vstack((r, r + diff, r - diff)))
        return t[0], (t[1:d] - t[d:]) * 5.0e5

    for i in np.nonzero(ev(x @ pts) > -2.0e-7)[0]:
        s = minimize(
            objective,
            x[i, 1:],
            jac=True,
            bounds=[(0.0, 1.0)] * (d - 1),
            constraints=[
                dict(type="ineq", fun=lambda p: 1 - p.sum(), jac=lambda p: -np.ones(d - 1))
            ],
            method="SLSQP",
            options={"ftol": 1.0e-13, "maxiter": 35},
        )
        w = np.r_[1 - s.x.sum(), s.x]
        w = np.maximum(0.0, w)
        w /= w.sum()
        if ev(w[None, :] @ pts)[0] > ev(x[i : i + 1] @ pts)[0]:
            x[i] = w
    out = x @ pts
    out[:, 0] = np.rint(out[:, 0])
    return out


def separate(T, z, N=22):
    ev = Eval(T, z)
    # sorted tetrahedron, then the negative product part of the cut cube.
    out = []
    for j, V in enumerate(simplexes()):
        if j in (1, 2):
            V[:, -1] *= -1
        x = climb(ev, V, j, N)
        out.extend(x)
    x = np.vstack(out)
    a = ev(x)
    return x, a


def solve(r=5, n=2161, k=10, N=24, relax=0.3, steps=60, exact=True, file="cand.npz", reg=1.0e-9):
    T = Kernel(r, n, exact)
    base = grid(k)
    M = T.orbit(base)
    v = base
    for i in range(steps):
        t, z, u = T.optimize(v, M, reg=reg)
        assert Eval(T, z).check(v[:16])
        x, a = separate(T, z, N)
        if a.max() * 1e4 < -t * 0.45:
            x, a = separate(T, z, N * 2)
        val = a.max() * 1.0e4
        print(
            i,
            len(v),
            len(a),
            "bound",
            float(t),
            "obs",
            round(float(val), 9),
            "peak",
            np.round(x[np.argmax(a)], 6),
            "q",
            round(T.q @ (z * T.norm), 5),
            flush=True,
        )
        np.savez(file, z=z, v=v, u=u, r=r, n=n, exact=int(exact), t=t, a=a, x=x)
        if t < 0 or val < -t * 0.75:
            break
        P = x[a * 1e4 > -t * 0.98]
        if i % 4 == 3:
            keep = (np.arange(len(v)) < len(base)) | (u > 1.0e-9) | ((M @ z) * 1e4 > -t * 1.03)
            v = v[keep]
            M = M[keep]
        v = np.vstack([v, P])
        M = np.vstack([M, T.orbit(P)])
    return T, z, v


if __name__ == "__main__":
    r, n, k, N = map(int, sys.argv[1:5])
    z = solve(r, n, k, N, file=sys.argv[5], exact=not len(sys.argv) > 6)
