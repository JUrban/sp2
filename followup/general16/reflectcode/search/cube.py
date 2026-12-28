import numpy as np, cvxpy as cp, sys, os
from partner_search import Model, angle, cheb, N
from math import *
import blkcvx
from itertools import combinations_with_replacement
from time import time


def mesh(*v):
    return np.stack(np.meshgrid(*v), axis=-1).reshape(-1, len(v))


def cvec(M):
    return cp.reshape(M, (M.size,), order="C")


class Cube(Model):
    def __init__(self, l, k, p, d, s=16):
        super().__init__(1, p, k, d)
        self.s = s
        self.l = l
        self.T = 1
        self.scale = [0.005, 0.35, 1, 1] + [2.0] * (p + 1)
        self.M = [cp.Variable((2 * k + int(i == 0),) * 2, symmetric=True) for i in range(p + 1)]
        self.G = cp.hstack(
            [cvec(m[-2 * k :, -2 * k :]) * self.scale[j] for j, m in enumerate(self.M)]
        )
        self.aux = self.M[0][0, 1:] * np.sqrt(self.scale[0]) * self.center
        self.G0 = self.M[0][0, 0] * (self.center**2)
        self.h = int(os.getenv("H", "0"))
        self.b = cp.Variable(2, nonneg=True)
        self.mplus = cp.Variable(2, nonneg=True)
        self.z = cp.Variable((d + 1, 2))
        self.G3 = {}
        for i in [0, 1]:
            for j in [0, 1]:
                self.G3[i, j] = cp.hstack(
                    [
                        cvec(m[-2 * k :, -2 * k :][i * k : i * k + k, j * k : j * k + k])
                        * self.scale[l]
                        for l, m in enumerate(self.M)
                    ]
                )

    def V(self, x):
        return self.pol(x) * (2 - x[:, None]) ** self.h

    def K(self, r, s, d, i, j):
        t = (r + s - d) / (2 * np.sqrt(r * s))
        w = angle(t, self.p)
        return (
            w[:, :, None, None] * self.V(r)[:, None, :, None] * self.V(s)[:, None, None, :]
        ).reshape(len(r), -1) @ self.G3[i, j]

    def sum3(self, U, i, j, k):
        r, s, t = U.T
        f = 1 if i + j < 2 else 2.5 if k == 0 else 1.25
        a = 1 if not i or not j else (0.5 if not k else 1 / 3)
        b = 2 * (r + s) - t
        if i + j + k == 3:
            if self.l > 0.5:
                a = np.where(t < 2 * self.l, 1.0, a)
        if i == j == 1 and k == 0 and self.l > 0.75:
            a = np.where(t < 4 * self.l - 2, 1.0, a)
        return f * self.K(r, s, t, i, j) + cp.multiply(a, self.radial(b) @ self.z[:, k])

    def cyc(self, U, i, j, k):
        return (
            self.sum3(U, i, j, k)
            + self.sum3(U[:, [1, 2, 0]], j, k, i)
            + self.sum3(U[:, [2, 0, 1]], k, i, j)
        )

    def diag(self, Y, i):
        v = self.V(Y) @ self.aux[self.k * i : self.k * (i + 1)]
        return (
            self.radial(Y) @ self.z[:, i]
            + v
            + (0.5 if not i else 1.25) * self.K(Y, Y, np.zeros_like(Y), i, i)
        )

    def solve0(self, n, geo=0):
        k, p, d = self.k, self.p, self.d
        l = self.l
        X = 1 + cheb(n)
        m = np.array(list(combinations_with_replacement(X, 3)))
        z = cheb(p + 3)
        q = mesh(X, X, z)
        q = q[q[:, 0] <= q[:, 1]]
        Y = np.unique(np.clip(np.r_[1 + cheb(191), 2 * l, 1 + l], 1, 2))
        R = self.radial(Y)
        sc = np.maximum(1, np.max(abs(R), axis=1)) ** -0.5
        G = self.z
        Q = self.rays(-(np.linspace(0, sqrt(self.limit), d * 13) ** 2))
        L1 = self.rays(np.linspace(sqrt(2 * self.s), sqrt(self.limit), d * 13) ** 2)
        cons = [self.sig @ (G[:, 0] + 10 * G[:, 1]) == 5] + [
            v >> 2.0e-8 * np.eye(v.shape[0]) for v in self.M
        ]
        cons.extend(
            [
                Q @ (G[:, 0] + 10 * G[:, 1]) <= -3e-8,
                Q @ (G[:, 0] - 2 * G[:, 1]) <= -3e-8,
                L1 @ G <= -3e-8,
            ]
        )
        eps = 5.0e-7
        # zero label: short pairs satisfy a+b>=4*l
        D0 = self.diag(Y, 0)
        D1 = self.diag(Y, 1)
        cons.extend(
            [
                cp.multiply(sc, D0 - self.b[0]) <= -eps,
                cp.multiply(sc, D0 - self.b[0] / 2 - self.mplus[0] * (2 * l - Y)) <= -eps,
                cp.multiply(sc, D1 - self.b[1] / 2) <= -eps,
                cp.multiply(sc, D1 - self.b[1] / 4 - self.mplus[1] * (1 + l - Y)) <= -eps,
            ]
        )
        for typ in [(0, 0, 0), (1, 1, 1), (1, 1, 0)]:
            w = m if typ[2] == typ[0] else np.vstack([np.roll(m, i, axis=1) for i in range(3)])
            cons.append(100 * self.cyc(w, *typ) <= -1.0e-5)
        for i, j in [(0, 0), (1, 1), (0, 1), (1, 0)]:
            r, s, t = q.T
            rhs = np.maximum(1.0e-3, (2 - r) * (2 - s)) ** self.h
            if self.h:
                self.h = 0
                h = self.K(r, s, 2 + t * (r + s - 2), i, j)
                self.h = 1
            else:
                h = self.K(r, s, 2 + t * (r + s - 2), i, j)
            cons.append(h <= -1.0e-7)
        cost = cp.sum(G[:, 0]) + self.G0 / (2 * N) + self.b @ np.array([4096, 40960]) / N
        prob = cp.Problem(cp.Minimize(cost), cons)
        result = prob.solve(
            solver="CVXOPT",
            kktsolver=blkcvx.setup,
            max_iters=120,
            verbose=True,
            feastol=0.03,
            abstol=1.0e-5,
            reltol=1.0e-6,
            refinement=1,
        )
        val = result * (self.s / (8 * pi)) ** 8
        print(l, k, p, d, n, self.s, len(m), len(q), prob.status, result, val, 1 / val)
        print(
            "const",
            self.G0.value / (2 * N),
            np.sum(G.value[:, 0]),
            self.b.value,
            self.mplus.value,
            self.sig @ G.value,
        )


if __name__ == "__main__":
    t = time()
    l = float(sys.argv[1])
    k, p, d, n, s = map(int, sys.argv[2:])
    Cube(l, k, p, d, s).solve0(n)
    print(time() - t)
