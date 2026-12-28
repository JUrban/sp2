"""Last numerical SDP for edgecost.tex. Run from this directory. Redirect stdout to JSON."""

import itertools
import json
from math import floor

import cvxpy as cp
import numpy as np
from scipy.linalg import block_diag

from scipy.special import comb as binom

zsub = 2


# polynomial basis in s-t and distance
def binv(n):
    a = (1 - np.cos(np.linspace(0, np.pi, n + 1))) / 2 if n else np.array([0.0])
    k = np.arange(n + 1)
    B = a[:, None] ** k * (1 - a[:, None]) ** (n - k) * binom(n, k)
    return a, np.linalg.inv(B)


def mesh(*ns):
    z = [binv(n) for n in ns]
    B = z[0][1]
    for y in z[1:]:
        B = np.kron(B, y[1])
    return (*[x.ravel() for x in np.meshgrid(*[x[0] for x in z], indexing="ij")], B)


def blocks(n):
    return np.cumsum([0] + [k * k for k in n])


class Build:
    def __init__(self, l, deg, order):
        self.l = l
        self.deg = deg
        self.sizes = [max(order + 1 - (j // 2), 1) for j in range(deg + 1)]
        self.gs = [cp.Variable((n + int(i == 0),) * 2, PSD=True) for i, n in enumerate(self.sizes)]
        self.b = blocks([g.shape[0] for g in self.gs])
        self.cols = cp.hstack([cp.reshape(g, (g.size,), order="C") for g in self.gs])
        self.dim = self.b[-1]
        self.zdeg = max(j + 2 * (n - 1) for j, n in enumerate(self.sizes))
        self.u = self.gs[0][0, 0]

    def moment(self, z):
        a = -self.val(z, z, z * 0)
        w = self.poly(z)
        a[:, 1 : self.sizes[0] + 1] += 2 * w
        return a

    def poly(self, x):
        return np.polynomial.chebyshev.chebvander(2 * x / self.l - 1, self.sizes[0] - 1)

    def val(self, s, t, d):
        x = (s + t - d) / (2 * self.l)
        y = s * t / self.l**2
        v0 = x * 0 + 1
        v = x
        f = np.zeros((len(s), self.dim))
        M = self.poly(s)
        N = self.poly(t)
        for j, n in enumerate(self.sizes):
            if j == 0:
                z = v0
            elif j == 1:
                z = v
            else:
                v0, v = v, ((2 * j + 12) * x * v - (j - 1) * y * v0) / (j + 13)
                z = v
            a = M[:, :n, None] * N[:, None, :n]
            a = (a + a.transpose(0, 2, 1)) * 0.5
            if j == 0:
                a = np.pad(a, ((0, 0), (1, 0), (1, 0)))
            f[:, self.b[j] : self.b[j + 1]] = z[:, None] * a.reshape((len(s), -1))
        return f

    def trace(self):
        return sum(cp.trace(g) for g in self.gs)


def pos(lo, hi, n):
    v = []
    if lo < hi / 2:
        v.extend(np.linspace(lo, hi / 2, n + 1).tolist())
    v.extend(np.linspace(max(lo, hi / 2), hi, n + 1).tolist())
    v = np.unique(v)
    return list(itertools.pairwise(v)) if len(v) > 1 else [(v[0], v[0])]


def bs(f):
    return [a.shape[0] for a in f.gs]


def pack(z, f, g):
    out = []
    for X in f.gs + g.gs:
        m = X.size
        out.append(z[:m].reshape(X.shape).tolist())
        z = z[m:]
    return out[: len(f.gs)], out[len(f.gs) :]


def constraints(f, g, n):
    x = f.zdeg
    y = g.zdeg
    a = f.dim
    b = g.dim

    def row(F=None, G=None, P=None, K=None):
        r = next(len(i) for i in [F, G, P, K] if i is not None)
        arr = np.zeros((r, a + b + 9))
        if F is not None:
            arr[:, :a] = F
        if G is not None:
            arr[:, a : a + b] = G
        if P is not None:
            arr[:, a + b : -1] = P
        if K is not None:
            arr[:, -1] = K
        return arr

    c = [row(G=np.eye(b)[[0]])]
    t, B = mesh(max(x, 7))

    def p(s):
        return ((4 - np.atleast_1d(s)[:, None]) / 4) ** np.arange(8)

    profs = [np.loadtxt("profiles.txt"), 32 * p(2), p(0) + 875 * p(4), 512 * p(3)]
    pp = np.unique(np.vstack(profs).round(8), axis=0)
    c.append(row(P=-pp, K=np.ones(len(pp))))
    for l, h in pos(0, 4, n):
        s = l + (h - l) * t
        c.append(row(F=-B @ f.moment(s), P=B @ p(s)))
    A, bx, Q = mesh(max(x, y), x // 2)
    for dist in range(4, 17, 2):
        for l, h in pos(dist / 4, 4, n):
            m = l + (h - l) * A
            w = np.sqrt(bx) * np.minimum(m, 4 - m)
            X = Q @ f.val(m + w, m - w, dist)
            c.append(row(F=X, G=-Q @ g.moment(m - 1) if dist == 4 else None))
    A, bx, Z, Q = mesh(y, y // 2, g.deg)
    for l, h in pos(1, 3, n):
        m = l + (h - l) * A
        w = np.sqrt(bx) * np.minimum(m, 3 - m)
        for sub in range(zsub):
            c.append(row(G=Q @ g.val(m + w, m - w, 4 + 4 * (m - 1) * (Z + sub) / zsub)))
    mat = np.vstack(c)
    costs = np.zeros(a + b + 9)
    costs[0] = 1
    costs[-1] = -1
    return mat, costs


def solve():
    # The cone is reparameterized in the approximate eigenbases of the
    # two systems. The seed does not need to be feasible.
    with open("seed.json") as data:
        n, V, ff, gg, pp = json.load(data)
    f = Build(4, len(ff) - 1, len(ff[0]) - 2)
    g = Build(3, len(gg) - 1, len(gg[0]) - 2)
    mat, obj = constraints(f, g, n)
    size = bs(f) + bs(g)
    sl = 2.0e-8
    epsilon = 1.0e-4
    cols = []
    for a in ff + gg:
        w, v = np.linalg.eigh(np.array(a))
        dx = np.sqrt(np.clip(w, epsilon, None))
        q = dx[None, :] * v
        cols.append(np.kron(q, q))
    cols.append(np.diag(np.maximum(np.r_[pp, V], 0.1)))
    C = block_diag(*cols)
    A = mat @ C
    b = np.full(len(mat), -sl)
    b[0] = 1.0
    cost = obj @ C
    norms = np.linalg.norm(A, axis=1)
    ratio = np.maximum(norms, 1e-10)
    scale = ratio.max() / ratio
    scale /= np.median(scale)
    x = [cp.Variable((v, v), PSD=True) for v in size]
    tail = cp.Variable(9, nonneg=True)
    z = cp.hstack([cp.reshape(a, (a.size,), order="C") for a in x] + [tail])
    tr = sum(cp.trace(a) for a in x)
    con = [(A * scale[:, None]) @ z <= b * scale - 2.0e-7] + [
        a >> 1.0e-6 * np.eye(a.shape[0]) for a in x
    ]
    fobj = cost @ z / 200 + 1.0e-7 * tr
    prob = cp.Problem(cp.Minimize(fobj), con)
    prob.solve(solver="CLARABEL", max_iter=150)
    out = C @ z.value
    ft, gt = pack(out, f, g)
    return n, ft, gt, out[-9:-1].tolist()


def main():
    n, ff, gg, pp = solve()
    den = 10**14

    def arr(ff):
        return [[[round(a * den) for a in row] for row in m] for m in ff]

    p = [floor(x * 1e9 / 4**i) for i, x in enumerate(pp)]
    f = arr(ff)
    g = arr(gg)
    for b in f + g:
        for j, r in enumerate(b):
            for i in range(j):
                r[i] = b[i][j] = (r[i] + b[i][j]) // 2
    result = {"n": n, "q": zsub, "den": den, "f": f, "g": g, "p": p, "lower": 806}
    print(json.dumps(result, separators=(",", ":")), end="")


if __name__ == "__main__":
    main()
