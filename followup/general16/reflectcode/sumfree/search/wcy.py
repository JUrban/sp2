from partner_search import Model, angle, N, cp, np
from math import *
from time import time
import blkcvx, os


def fl(s, v):
    return float(os.getenv(s, v))


def mesh(*v):
    return np.stack(np.meshgrid(*v, indexing="ij"), axis=-1).reshape(-1, len(v))


def cvec(M):
    return cp.reshape(M, (M.size,), order="C")


class Joint(Model):
    def __init__(self, l, h, k, K, p, d, s=20):
        super().__init__(0.75, p, k, d)
        self.l = l
        self.h = h
        self.s = s
        self.K = K
        self.scale = [0.005, 0.35, 1, 1] + [2.0] * (p + 1)
        self.M = [cp.Variable((k + K + int(j == 0),) * 2, symmetric=True) for j in range(p + 1)]
        self.G0 = self.M[0][0, 0] * (self.center**2)
        self.aux = [
            r * np.sqrt(self.scale[0]) * self.center
            for r in [self.M[0][0, 1 : k + 1], self.M[0][0, k + 1 :]]
        ]
        self.cuts = [slice(-k - K, -K), slice(-K, None)]
        self.mat = {
            (i, j): cp.hstack([cvec(m[a, b]) * self.scale[l] for l, m in enumerate(self.M)])
            for i, a in enumerate(self.cuts)
            for j, b in enumerate(self.cuts)
            if i <= j
        }

    def Kp(self, r, s, a, i=0, j=0):
        t = (r + s - a) / (2 * np.sqrt(r * s))
        w = angle(t, self.p)
        return (
            w[:, :, None, None] * self.V(r, i)[:, None, :, None] * self.V(s, j)[:, None, None, :]
        ).reshape(len(r), -1)

    def K0(self, r, s, a, i=0, j=0):
        return self.Kp(r, s, a, i, j) @ self.mat[i, j]

    def D(self, r, i):
        mat = self.Kp(r, r, r * 0, i, i) * 0.5
        return self.radial(r) @ self.z + self.V(r, i) @ self.aux[i] + mat @ self.mat[i, i]
