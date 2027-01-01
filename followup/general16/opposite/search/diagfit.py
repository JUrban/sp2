import os
import numpy as np
from scipy import sparse
import cvxpy as cp
from policy import knots, capL, rule, grid2, spl, scale

N = 65535


def pr(d, u):
    eps = 0.025
    neck = 0.016
    delta = 0.5 * d - 1.0
    v = np.maximum.reduce(
        [np.zeros_like(delta), delta, np.minimum(1 / 30, 6 * (delta + 0.0252))]
    )
    for n in (30, 26, 22, 18, 16):
        v = np.maximum(
            v, np.minimum(1 / 16, (2 * n - 30.0 + 23.3 * delta / neck) / (n * n))
        )
    for n in range(1, 16):
        p0 = 1 / (n + 1)
        v = np.maximum(v, np.minimum(1 / n, p0 + p0 / eps * (delta - p0)))
    for b0 in [0.33, 0.4, 0.5, 0.6, 0.75, 1, 1.25, 1.5]:
        av = ((1 / 15 + b0**2) - (1 - delta) * ((1 - 2 * b0) / 15 + b0**2)) / (
            1 + b0
        ) ** 2
        v = np.maximum(v, av)
    width = neck + (eps - neck) * np.clip((abs(delta) - 0.026) / 0.024, 0, 1)
    return np.clip(v, 0, 1) * np.maximum(0, 1 - u / width)


class Diag:
    def __init__(self, m):
        self.m = m
        e = self.e = float(os.getenv("E", "0.005"))
        d = self.D = int(os.getenv("DEG", 6))
        self.w = int(os.getenv("EXP", 4))
        K = self.K = knots(e, int(os.getenv("FMT", 1)))
        L = self.L = capL(K)
        alpha = np.exp(
            np.interp(K, [4, 6.52, 10, 12.5], np.log([5e-5, 3e-5, 2.0e-5, 5e-6]))
        )
        scale = np.repeat(alpha[:, None], d + 1, axis=1)
        scale[:, 0] = alpha / L
        self.scale = scale
        self.v = cp.Variable(scale.size, nonneg=True)
        self.coef = c = cp.multiply(scale.ravel(), self.v)
        self.c0 = a = c[:: d + 1]
        self.F = cp.sum(cp.reshape(c, (len(K), d + 1), order="C"), axis=1)
        self.A = cp.multiply(a, 2 * L)
        self.B = cp.multiply(a, L**2)
        pts = grid2(K, e, int(os.getenv("STEPS", 2)), int(os.getenv("END", 2)))
        self.H = rule(d, K, pts, split=bool(int(os.getenv("SEPARATE", 0))))
        self.n = len(pts)

    def single(self, Y):
        return spl(4 * (1 + self.m.T * Y), self.K) @ self.B

    def rays(self, X):
        x = np.where(
            (X >= self.m.r * self.m.s) & (4 * X / self.m.s <= self.K[-1]), X, 0
        )
        sc = np.exp(x / 2) / (N * scale(x, self.m.d))
        return cp.multiply(sc, spl(4 * x / self.m.s, self.K) @ self.B)

    def cons(self):
        return [self.H @ self.coef * 1e5 <= 0, self.v <= float(os.getenv("UB", 10))]

    def block(self, q, i):
        T = self.m.T
        x, y, z = q.T

        def term(a, b, d, f):
            taper = lambda a: np.maximum(0.0, 1.0 - (a * (T / self.e)) ** self.w)
            g = taper(a) * taper(b)
            c = 2 * g * f
            J = spl(d * 4, self.K)
            return cp.multiply(c * g * (1 - a) * (1 - b), J @ self.F) - cp.multiply(
                c, J @ self.A
            )

        if i:
            r, s = 1 + T * x, 1 + T * y
            lo = -2 * np.sqrt(r * s)
            d = r + s - lo - z * (r + s - self.m.r - lo)
            return term(x, y, d, 1) + cp.multiply(
                2 * pr(d, r + s - 2), spl(4 * d, self.K) @ self.B
            )
        a, b, c = 1 - x, 1 - x * y, 1 - x * y * z
        return (
            term(a, b, 1 + T * c, 1)
            + term(a, c, 1 + T * b, z)
            + term(b, c, 1 + T * a, y * z)
        )

    def save(self):
        return dict(
            F=self.F.value,
            A=self.A.value,
            B=self.B.value,
            coeff=self.coef.value,
            K=self.K,
            e=self.e,
            L=self.L,
            EXP=self.w,
            D=self.D,
        )
