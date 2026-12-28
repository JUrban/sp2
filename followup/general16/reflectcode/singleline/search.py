"""Numerical proposal only. The proof checker needs neither CVXPY nor this search."""

from partner_search import *
from cuts import Fit
from math import *
from itertools import combinations_with_replacement
from time import time
import blkcvx, os


def fl(n, v):
    return float(os.getenv(n, v))


def mesh(*v):
    return np.stack(np.meshgrid(*v, indexing="ij"), axis=-1).reshape(-1, len(v))


class One(Model):
    check = Fit.check
    pts = Fit.pts

    def __init__(self, l, u, k, p, d, s=16):
        super().__init__(1, p, k, d)
        self.l = l
        self.u = u
        self.s = s
        self.scale = [0.005, 0.35, 1, 1] + [2.0] * (p + 1)
        self.G = cp.hstack(
            [
                cp.reshape(m[-k:, -k:], (k * k,), order="C") * self.scale[j]
                for j, m in enumerate(self.M)
            ]
        )
        self.aux = self.M[0][0, 1:] * np.sqrt(self.scale[0]) * self.center
        self.a = cp.Variable(k)
        self.b = cp.Variable(nonneg=True)
        self.m = cp.Variable(nonneg=True)
        self.H = cp.Variable()

    def V(self, x):
        return (
            self.pol(x)
            * (2 - x[:, None])
            * (1 - fl("TA", 0.55) * (x[:, None] - 1)) ** int(fl("EP", 4))
        )

    def K(self, r, s, d):
        t = (r + s - d) / (2 * np.sqrt(r * s))
        w = angle(t, self.p)
        return (
            w[:, :, None, None] * self.V(r)[:, None, :, None] * self.V(s)[:, None, None, :]
        ).reshape(len(r), -1) @ self.G

    def harm(self, r, s, t):
        b = 2 * (r + s) - t
        V = np.ones_like(t)
        return self.K(r, s, t) + cp.multiply(V, self.radial(b) @ self.z)

    def diag(self, W, ax, fit, raw=False):
        # W columns normalized s, t in [0,1] and bit for exception
        u, t, c = W.T
        r = 1 + u
        q = np.where(c >= 0.5, 1.0, np.minimum(1.0, u / ((1 - self.l) * r)) * t)
        P = self.V(r)
        v = angle(np.sqrt(q), ax)[:, 1:]
        C = (P[:, None, :] * v[:, :, None]).reshape((len(v), -1))
        w = (P[:, :, None] * P[:, None, :]).reshape((len(P), -1))
        F = (2 * N * r * q * np.exp(-8 * r))[:, None] * lag(20, self.d - 1, 16 * r)
        G, A, axial, z, Z, b, H = fit
        if raw:
            K = G.reshape((-1, self.k**2)).sum(0)
        else:
            K = cp.sum(cp.reshape(G, (self.p + 1, self.k**2), order="C"), axis=0)
        return self.radial(r) @ z + F @ Z + P @ A + 0.5 * w @ K + C @ axial - (1 - c) * b - c * H

    def mray(self, T, z, z0, Z):
        A = lag(16, self.d, abs(T))
        sc = np.max(abs(A), axis=1)[:, None]
        B = lag(20, self.d - 1, abs(T))
        if T[0] > 0:
            return A / sc @ z, B / sc @ Z
        E = -(A / sc * self.sig) @ z0
        F = (-T[:, None] / 256 * B / sc * self.sig[:-1]) @ Z
        return E - F, E + 15 * F

    def marks(self, a, fit, n=80):
        from scipy.ndimage import maximum_filter

        def f(X):
            return self.diag(X, a, fit, True)

        R = np.r_[cheb(n + 1) * self.l, 0.9 * cheb(n // 2) + 0.1, cheb(n + 1)]
        R = np.unique(R)
        T = cheb(23)
        Q = mesh(R, T, np.array([0]))
        Y = f(Q)
        ok = Y >= maximum_filter(Y.reshape((len(R), len(T))), 3).ravel()
        Q = Q[ok]
        X, Z = peaks(np.linspace(0, 1, 1001), lambda t: f(np.c_[t, t * 0 + 1, t * 0 + 1]))
        Q = np.r_[Q, np.c_[X, X * 0 + 1, X * 0 + 1]]
        F = f(Q)
        for it in range(24):
            h = 0.02 * (0.60**it)
            for k in range(2):
                B = Q.copy()
                C = Q.copy()
                B[:, k] = np.minimum(1, B[:, k] + h)
                C[:, k] = np.maximum(0, C[:, k] - h)
                v, w = f(np.r_[B, C]).reshape(2, -1)
                M = Q.copy()
                M[:, k] = np.clip(
                    Q[:, k]
                    + h * np.clip(0.5 * (w - v) / np.minimum(v + w - 2 * F, -1.0e-70), -1.0, 1.0),
                    0.0,
                    1.0,
                )
                for u, y in [(M, f(M)), (B, v), (C, w)]:
                    ok = y > F
                    Q[ok] = u[ok]
                    F[ok] = y[ok]
        return Q, F

    def solve1(self, J):
        k, p, d = self.k, self.p, self.d
        r, s, t = J[0].T
        z = self.z
        a = int(fl("AXIS", 6))
        mills = [cp.Variable((k + 1,) * 2, symmetric=True) for j in range(a)]
        self.M[1 : a + 1] = mills
        self.G = cp.hstack(
            [
                cp.reshape(m[-k:, -k:], (k * k,), order="C") * self.scale[j]
                for j, m in enumerate(self.M)
            ]
        )
        aux = cp.hstack(
            [x[0, 1:] * np.sqrt(self.scale[j + 1]) * self.center for j, x in enumerate(mills)]
        )
        G0 = self.G0 + sum(x[0, 0] for x in mills) * self.center**2
        Z = cp.Variable(d)
        m = self.s
        assert m == 16
        H = np.zeros((d + 1, d))
        for j in range(d):
            for v in range(j + 2):
                H[v, j] = comb(v + 7, 7) * (8 if v <= j else -j - 1) / comb(j + 9, 9) / (16 * m)
        z0 = z + H @ Z
        self.tm = fl("TOL", 2.0e-7)
        self.ta = fl("AG", 2.0e-7)
        self.tp = fl("EPOS", 1.0e-8)
        cons = [self.sig @ z0 == 1] + [m >> self.tp * np.eye(m.shape[0]) for m in self.M]
        nu = fl("RAY", 1.0e-7)
        for v in self.mray(J[2], z, z0, Z):
            cons.append(v <= -nu)
        for v in self.mray(J[3], z, z0, Z):
            cons.append(v <= -nu)
        params = (self.G, self.aux, aux, z, Z, self.b, self.H)
        cons.extend(
            [
                self.diag(J[4], a, params) <= -self.tm,
                self.H >= 0,
                self.harm(r, s, t) + self.harm(s, t, r) + self.harm(t, r, s) <= -self.ta,
            ]
        )
        r, s, t = J[1].T
        v = 2 + (r + s - 2) * t
        w = angle((r + s - v) / (2 * np.sqrt(r * s)), p)
        A = (
            w[:, :, None, None] * self.pol(r)[:, None, :, None] * self.pol(s)[:, None, None, :]
        ).reshape(len(r), -1)
        cons.append(A @ self.G <= -fl("TL", 2.0e-6))
        cost = cp.sum(z) + G0 / (2 * N) + self.b + self.H / N
        prob = cp.Problem(cp.Minimize(cost), cons)
        result = prob.solve(
            solver="CVXOPT",
            kktsolver=blkcvx.setup,
            max_iters=130,
            feastol=0.01,
            abstol=fl("AB", 2.0e-7),
            reltol=fl("AB", 2.0e-7),
            refinement=1,
        )
        self.fit = tuple(v.value for v in params)
        self.Z = Z.value
        self.z0 = z0.value
        self.G0a = G0.value
        self.axial = aux.value
        self.params = [np.ascontiguousarray(v.value) for v in (self.G, z)]
        self.e = int(fl("EP", 4))
        self.delta = fl("TA", 0.55)
        self.lo = self.up = 0.0
        self.price = self.b
        self.mode = 0
        self.dual = [u.dual_value for u in cons[-2:]]
        self.val = sqrt(self.l) / result * (8 * pi / self.s) ** 8
        self.a = a
        if np.isfinite(result):
            print(
                self.l,
                k,
                p,
                d,
                prob.status,
                result,
                self.val,
                G0.value / (2 * N),
                np.sum(self.z.value),
                self.b.value,
                self.H.value / N,
                flush=True,
            )

    def loop(self, n, name):
        X = 1 + cheb(n)
        q = mesh(X, X, cheb(self.p + 2))
        t = np.array(list(combinations_with_replacement(X, 3)))
        E = 1 - self.l
        U = np.unique(np.r_[cheb(95), self.l, self.l / (1 - self.l) if self.l < 0.5 else 1])
        W = np.r_[mesh(U, cheb(11), [0]), np.c_[U, U * 0 + 1, U * 0 + 1]]
        J = [
            t,
            q[q[:, 0] <= q[:, 1]],
            -(np.linspace(0, sqrt(self.limit), self.d * 7) ** 2),
            np.linspace(sqrt(32), sqrt(self.limit), self.d * 7) ** 2,
            W,
        ]
        if os.getenv("INIT"):
            D = np.load(os.getenv("INIT") + ".npz")
            J = [
                np.unique(np.r_[g, D["J" + str(k)]], axis=0) if "J" + str(k) in D else g
                for k, g in enumerate(J)
            ]
        from scipy.optimize import minimize

        if os.getenv("POLISH"):
            J[0] = np.vstack([J[0], np.array([[1.0, 1.1135, 1.6046], [1.0, 1.1135, 1.6048]])])
        if os.getenv("REPLAY"):
            D = np.load(os.getenv("REPLAY") + ".npz")
            J = [D["J" + str(k)] for k in range(5)]
        for step in range(int(fl("IT", 18))):
            self.solve1(J)
            G = [m.value for m in self.M]
            np.savez(
                name,
                **(
                    {"J" + str(k): A for k, A in enumerate(J)}
                    | {"M" + str(k): A for k, A in enumerate(G)}
                ),
                Z=self.Z,
                axial=self.axial,
                G0=self.G0a,
                G=self.G.value,
                aux=self.aux.value,
                z=self.z.value,
                b=self.b.value,
                H=self.H.value,
                val=self.val,
                base=[self.l, self.a, self.k, self.p, self.d, self.s, self.e, self.delta],
                scale=self.scale,
                center=self.center,
            )
            print(step, round(time() - begin, 3), flush=True)
            if os.getenv("REPLAY"):
                return
            for k in range(5):
                if k < 2:
                    q, f = self.pts(int(fl("DENSE", 55)), (4, 0)[k])
                    if k == 0 and os.getenv("POLISH"):
                        seeds = J[k][self.dual[k] > 1.0e-7]
                        seeds = np.unique(
                            np.round(np.vstack((seeds, q[:70], [[1.0, 1.1135, 1.6046]])), 3), axis=0
                        )
                        fun = lambda v: -self.check(np.array([v]), 4)[0] * 1.0e6
                        more = np.array(
                            [
                                np.sort(
                                    minimize(
                                        fun,
                                        x,
                                        method="L-BFGS-B",
                                        bounds=[(1, 2)] * 3,
                                        tol=1.0e-9,
                                        options={"maxiter": 45},
                                    ).x
                                )
                                for x in seeds
                            ]
                        )
                        q = np.vstack((q, more))
                        f = self.check(q, 4)
                elif k < 4:
                    g = lambda t: np.maximum(*self.mray(t, self.z.value, self.z0, self.Z))
                    rays = (
                        np.linspace(0 if k == 2 else sqrt(32), sqrt(self.limit), self.d * 65) ** 2
                    )
                    if k == 2:
                        rays = -rays[::-1]
                    q, f = peaks(rays, g)
                    ok = q <= 0 if k == 2 else q >= 32
                    q, f = q[ok], f[ok]
                else:
                    q, f = self.marks(self.a, self.fit)
                print(k, len(J[k]), "err", f.max(), q[f.argmax()], flush=True)
                z = q[f > -fl("RAY", 1.0e-7) * 0.4]
                if k < 2 and step % 6 == 5 and step < 10:
                    keep = (np.arange(len(J[k])) < 100) | (self.dual[k] > 1e-8)
                    J[k] = J[k][keep]
                J[k] = np.unique(np.concatenate([J[k], np.round(z, 12)]), axis=0)


if __name__ == "__main__":
    l = fl("LEVEL", 8 / 15)
    k, p, d, n = map(int, sys.argv[1:5])
    begin = time()
    One(l, l, k, p, d, 16).loop(n, sys.argv[5])
    print(time() - begin)
