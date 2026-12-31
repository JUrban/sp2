"""Sampled constraints on the successive links of cliques. Use squared distances."""

import numpy as np
import clarabel as cl
import os
import sys
import time
from ordinary import P
from scipy import sparse
from itertools import permutations, combinations_with_replacement

DEFAULT = np.array([0, 4320, 280, 75, 30, 18, 12, 10, 8, 7, 6, 5, 4, 3.8, 2.7, 2.0, 1.3, 1])


def angles(k, grid):
    1 / (k + 1)
    x = 4 * (1 + 1 / k)
    L = [4.0, 6.0, 8.0, 10.0, 12.0, 16.0]
    if grid == "neg":
        L += [6.75, 7.5, 8.5, 9.25, 10.5, 11.0, 11.5, 13, 14, 15.75]
    if grid == "a8":
        L = [4.0, 6.0, 8.0, 8.5, 10.5, 11.0, 13.0, 14.0]
    if grid == "a9":
        L = [4.0, 6.0, 8.0, 8.5, 10.0, 10.5, 11.0, 13.0, 14.0]
    if grid == "a10":
        L = [4.0, 6.0, 8.0, 8.5, 10.0, 10.5, 11.0, 12.0, 13.0, 14.0]
    if grid == "a11":
        L += [8.5, 10.5, 11.0, 13.0, 14.0]
    if grid == "a12":
        L += [8.5, 9.25, 10.5, 11.0, 13.0, 14.0]
    if grid == "A":
        L += [
            6.25,
            6.5,
            6.75,
            7.0,
            7.5,
            8.5,
            9.0,
            9.25,
            9.5,
            9.75,
            10.5,
            11.0,
            11.5,
            13,
            14,
            15,
            15.75,
        ]
    if grid == "B":
        L += [6.5, 7.0, 7.5, 8.5, 9.0, 9.5, 10.5, 11.0, 12.5, 14, 15]
    if grid == "shift":
        L += [6.4, 6.68, 6.8, 7.2, 7.6, 8.2, 8.5, 8.85, 9.2, 9.6, 10.3, 10.7, 11.5, 12.5, 14, 15]
    if grid == "even":
        L += [14]
    if grid == "through":
        L += [6.5, 7.0, 7.5, 8.5, 9.0, 9.5, 12.5, 13, 13.5, 14, 15]
    if grid == "tiny":
        L += [6.625, 7.0, 8.5, 9.0, 9.5, 12.5, 14.0]
    if grid == "fair":
        L += [6.5, 6.667, 7.0, 7.5, 8.5, 9.0, 9.5, 10.5, 11.0, 12.5, 14, 15]
    if grid != "even" and grid != "through" and not os.getenv("NOEND"):
        L += [2 * x]
    if os.getenv("COMMON") and k >= 2:
        L = [v for v in L if v in [4, 6, 12] or 6 <= v <= 8]
    if os.getenv("EXTRA"):
        L += list(map(float, os.getenv("EXTRA").split(",")))
    v = np.array(sorted(set(L)))
    return v[v <= 2 * x + 1.0e-10]


def tr(i, j):
    return j * (j + 1) // 2 + i


class Model:
    def __init__(self):
        self.variables = 0
        self.blocks = []
        self.cs = []

    def var(self, k):
        start = self.variables
        self.variables += k
        return np.arange(start, start + k)

    def add(self, r, c, v):
        i, j, z = [a.ravel() for a in np.broadcast_arrays(r, c, v)]
        self.cur.append((i, j, z))

    def begin(self):
        self.cur = []

    def end(self, kind, n, b=None, adjust=1.0):
        a, r, c, v = self.variables, *map(np.concatenate, zip(*self.cur))
        if b is None:
            b = np.zeros(n)
        h = len(b)
        A = sparse.coo_matrix((-v, (r, c)), shape=(h, a)).tocsc()
        A.eliminate_zeros()
        if kind == "p":
            scale = 1.0 / max(1.0, np.max(np.abs(A.data)))
        else:
            scale = 1.0 / np.maximum(1.0, np.asarray(abs(A).max(axis=1).toarray()).ravel())
        scale = scale ** float(os.getenv("SCALE", ".82")) * adjust
        if kind == "p":
            A = A * scale
            cone = cl.PSDTriangleConeT(n)
        else:
            A = sparse.diags(scale) @ A
            cone = cl.ZeroConeT(h) if kind == "e" else cl.NonnegativeConeT(h)
        self.blocks.append((A, scale * b, cone))
        self.cur = []

    def post(self, l):
        self.end("l", l)

    def equality(self, l):
        self.end("e", l)

    def psd(self, m, s=1.0):
        self.end("p", m, np.zeros(tr(0, m)), s)

    def varpsd(self, i, j, c, v):
        i, j, c, v = np.broadcast_arrays(i, j, c, v)
        self.add(tr(np.minimum(i, j), np.maximum(i, j)), c, v * np.where(i == j, 1.0, 2**0.5))

    def solution(self, q):
        n = self.variables
        A, b, cones = zip(*self.blocks)
        A = sparse.vstack(
            [sparse.hstack([X, sparse.csc_matrix((X.shape[0], n - X.shape[1]))]) for X in A]
            + [-sparse.eye(n)]
        ).tocsc()
        b = np.r_[np.concatenate(b), np.zeros(n)]
        cones = list(cones) + [cl.NonnegativeConeT(n)]
        par = cl.DefaultSettings()
        par.max_threads = 1
        par.verbose = bool(os.getenv("VERBOSE"))
        par.tol_gap_abs = par.tol_gap_rel = par.tol_feas = float(os.getenv("TOL", "1.e-7"))
        par.max_iter = 200
        par.static_regularization_constant = float(os.getenv("REG", "1.e-10"))
        par.chordal_decomposition_enable = False
        start = time.time()
        print("initial", A.shape, A.nnz, flush=True)
        alg = cl.DefaultSolver(sparse.csc_matrix((n, n)), q, A, b, cones, par)
        r = alg.solve()
        print(
            "status",
            r.status,
            "objective",
            r.obj_val,
            r.obj_val_dual,
            "res",
            r.r_prim,
            r.r_dual,
            "time %.2f" % (time.time() - start),
            flush=True,
        )
        return np.array(r.x), r


def permuted(A):
    b = np.vstack([np.column_stack([np.arange(len(A)), A[:, p]]) for p in permutations(range(3))])
    return np.unique(b, axis=0).T


class Links(Model):
    def unit(self, i, amount=1.0):
        self.begin()
        self.add(0, i, 1.0)
        self.end("e", 1, np.array([-amount]))

    def __init__(self, kmax=4, grid="B", degree=7, config="n"):
        super().__init__()
        self.K = kmax
        self.grid = grid
        self.config = config
        # normalization: Ck units = product of reference counts for lower links
        size = DEFAULT.copy()
        self.c = C = self.var(kmax + 4)
        self.size = size
        self.links = [None]
        self.begin()
        self.unit(C[1 if config == "n" else 2])
        if config == "nmin":
            self.begin()
            self.add(0, C[1], -1.0)
            self.end("l", 1, np.ones(1) * float(os.getenv("RATIO", "1.")))
        if os.getenv("FIX"):
            self.unit(C[1], float(os.getenv("FIX")))
        for k in range(1, kmax + 1):
            g = grid.split(":")
            d = degree if isinstance(degree, int) else degree[min(len(degree) - 1, k - 1)]
            v = angles(k, g[min(k - 1, len(g) - 1)])
            m = len(v)
            L = np.arange(m)
            tau = 1 - v / (4.0 * (1 + 1.0 / k))
            dim = 17 - k
            # units: D per ordered pair C_{k+1}*(size[k]/m), E per ordered triple C_{k+1}*(size[k]/m)^2
            r = size[k] / m
            D = self.var(m)
            self.begin()
            self.add(0, D[0], r)
            self.add(0, C[k + 2], -size[k + 1])
            self.equality(1)
            if k > 1:
                # E_{k-1}(4,4,a)=D_k(a)
                up = self.links[-1]
                es = up["E"]
                a = up["V"]
                d0 = up["v"]
                pre = {}
                new = {val: i for i, val in enumerate(v)}
                for j, x in enumerate(a):
                    if x[1] == 0:
                        pre[d0[x[2]]] = es[j]
                keys = sorted(set(new) | set(pre))
                for j, z in enumerate(keys):
                    if z in pre:
                        self.add(j, pre[z], up["r"] ** 2)
                    if z in new:
                        self.add(j, D[new[z]], -r * size[k])
                self.equality(len(keys))
            # at each base clique
            self.varpsd(0, 0, C[k], 1.0)
            self.varpsd(0, 1, C[k + 1], 1.0)
            self.varpsd(1, 1, C[k + 1], 1.0 / size[k])
            self.varpsd(1, 1, D, r / size[k])
            self.psd(2)
            high = int(os.getenv("HIGH", "18"))
            J = np.arange(high)
            Z = P(tau, high, dim)
            self.add(J, C[k + 1], 1.0)
            self.add(J[:, None], D[None, :], r * Z[:, 1:].T)
            self.post(high)
            # analytical upper bounds from nonnegative entries and maxima
            if os.getenv("CEIL"):
                U = [0, 6999, 533, 209, 103, 62, 45, 35, 28, 22, 18, 14, 11, 8, 5, 3, 1][k]
                self.add(0, C[k], U / size[k])
                self.add(0, C[k + 1], -1.0)
                self.post(1)
            V = np.array(list(combinations_with_replacement(L, 3)))
            a0, b0, c0 = tau[V].T
            V = V[1 + 2 * a0 * b0 * c0 - a0 * a0 - b0 * b0 - c0 * c0 >= -1.0e-10]
            E = self.var(len(V))
            root, j, b, a = permuted(V)
            choose = b <= a
            j1, b1, a1, col = [z[choose] for z in (j, b, a, E[root])]
            # j opposite marked direction; b,a incident angles
            f = tau[j1]
            z = tau[b1]
            w = tau[a1]
            fact = np.sqrt(np.maximum(0, (1 - z * z) * (1 - w * w)))
            tt = (f - z * w) / np.maximum(fact, 1.0e-11)
            assert np.max(abs(tt[fact > 1.0e-9])) < 1 + 1.0e-6
            if d >= 0:
                X = P(np.clip(tt, -1.0, 1.0), d, dim - 1)
                X[fact < 1.0e-9, 1:] = 0.0
                for l in range(d + 1):
                    if not l:
                        self.varpsd(m, m, C[k + 1], 1.0)
                        self.varpsd(L, m, D, 1.0)
                        self.varpsd(L, L, D, 1.0 / r)
                        self.varpsd(b1, a1, col, X[:, l])
                        self.psd(m + 1)
                    else:
                        self.varpsd(L, L, D, 1.0)
                        self.varpsd(b1, a1, col, r * X[:, l])
                        self.psd(m)
            self.links.append(dict(k=k, v=v, t=tau, D=D, r=r, E=E, V=V))
        if os.getenv("OPP"):
            from opposite import level

            self.O = [None] + [level(self, k, int(os.getenv("OPP"))) for k in range(1, kmax - 1)]
        if os.getenv("ORDER"):
            import rank

            rank.tests(self, int(os.getenv("N", "4321")), int(os.getenv("ORDER")))
        if os.getenv("SECOND"):
            import second

            self.second = second.sphere(
                self,
                1,
                int(os.getenv("SECOND")),
                os.getenv("MODE", "side"),
                int(os.getenv("LIMIT", "1")),
            )
        self.q = np.zeros(self.variables)
        if config == "n":
            self.q[C[2]] = -1.0
        elif config in ["u", "u0"]:
            self.q[C[3]] = -1.0
        elif config == "nmin":
            self.q[C[3]] = 1.0
        elif config == "line":
            self.q[C[3]] = 1.0
            self.q[C[1]] = float(os.getenv("SL", "1."))
        elif config == "n280":
            self.begin()
            self.add(0, C[2], 1)
            self.add(0, C[3], -1)
            self.post(1)
            self.q[C[1]] = 1.0
        else:
            raise ValueError(config)

    def solve(self):
        x, sol = self.solution(self.q)
        for b in self.links[1:]:
            k = b["k"]
            u = self.size[k]
            v = b["v"]
            r = b["r"]
            mean = x[self.c[k + 1]] / x[self.c[k]] * u
            weights = x[b["D"]] * r / x[self.c[k + 1]]
            print(
                k,
                "link %.7f" % mean,
                "moment %.6f" % (weights.sum() + 1.0),
                "next %.6f" % weights[0],
                flush=True,
            )
            if os.getenv("SHOW"):
                print(
                    "  ",
                    [
                        (round(float(z), 4), round(float(y), 3))
                        for z, y in zip(v, weights)
                        if y > 0.001
                    ],
                )
        return x, sol


if __name__ == "__main__":
    for label in sys.argv[1:]:
        k, grid, deg, mode = label.split(",")
        print(label, flush=True)
        m = Links(int(k), grid, list(map(int, deg.split(":"))), mode)
        m.solve()
