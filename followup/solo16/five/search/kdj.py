"""Continuous coupled angular / parity / radial certificates. Numerical stage."""

from kd import Kernel, poly, actual, cp, chebvander, np, sys, product, combinations_with_replacement
from even_probe import lag
from pathlib import Path
import math, json, os


def mask(x, c):
    return abs(x - c) < 1.0e-7


def orbgrid(g, k=8):
    h = (4 - g / 2) / 2
    pts = set(np.linspace(0, h, k + 1))
    pts.update([0, 0.5, h, 1 - h, 1 / 3, 2 / 3])
    pts = sorted(set(round(p, 12) for p in pts if p <= h + 1e-8))
    # ordinary, contact triangle with no other contacts, with one contact etc
    v = [(0, a, b, c) for a, b, c in combinations_with_replacement(pts, 3)]
    v.extend(
        (0, a, b, -c)
        for a, b, c in combinations_with_replacement(pts, 3)
        if a > 0 and a + b + c < 2.00000000001
    )
    v.extend((1, a, b, 0.0) for a, b in combinations_with_replacement(pts, 2) if a + b <= h + 1e-10)
    v.extend(
        (2, a, 0.0, 0.0)
        for a in list(np.linspace(1 - h, 0.5, k + 1))
        + [a for a in pts if a >= 1 - h - 1.0e-10 and a <= 0.5 + 1.0e-10]
    )
    v.append((3, 0.0, 0.0, 0.0))
    v.append((4, 0.0, 0.0, 0.0))
    return np.unique(np.array(v), axis=0)


def fourier(d):
    vals = json.loads((Path(__file__).resolve().parents[2] / "bridge.json").read_text())
    z = [np.array(f["z"]) / (2.0**36) for f in vals.values()]
    L = max(map(len, z))
    Z = np.stack([np.pad(q, (0, L - len(q))) for q in z], axis=1)
    return Z / (2 * lag(16, L - 1, np.array([16.0])) @ Z * np.exp(-8.0))


class Joint:
    def __init__(self, n=2150, end=2160, r=4, p=7, w=7, g=5.25, exact=True):
        self.n = n
        self.N = end
        self.T = T = 4 - g / 2
        self.g = g
        self.basis = K = Kernel(r, n, exact)
        self.exact = exact
        # scale scalar harmonic variables by 1
        K.norm[:] = 1.0
        K.q[:] = 0.0
        self.z = fourier(0)
        self.dims = K.dims
        self.nk = K.nv
        self.p = p
        self.w = w
        self.tail = p + w + 4  # u:p+1 v:w+1 q:1 r:1
        self.nu = K.nv + self.tail
        self.nv = self.nu + self.z.shape[1] + 1
        self.mul = np.r_[
            np.ones(K.nv - K.h),
            np.full(K.h, 0.03),
            np.full(p + 1, 0.002),
            np.full(w + 1, 0.00004),
            1.0,
            0.001,
            np.ones(self.z.shape[1]),
            0.001,
        ]
        self.idx = np.arange(self.nv)
        self.Q = self.idx[self.nu - 2]
        self.R = self.Q + 1
        self.s0 = K.nv - K.h
        self.tail0 = self.nk + p + 1
        self.rho = self.nv - 1
        self.fc = self.z.sum(axis=0) - (np.pi / 2) ** 8 / 16 * (
            ((-1.0) ** np.arange(len(self.z))) @ self.z
        )

    def H(self, a):
        a = np.atleast_1d(a)
        return 2 * lag(16, len(self.z) - 1, 4 * a) @ self.z * np.exp(-2 * a[:, None])

    def ut(self, t, contact):
        u = chebvander(t / self.T, 2 * (self.p - 1))[:, ::2]
        u[contact] = 0.0
        return np.c_[u, contact]

    def vt(self, t):
        b = abs(t) < 1.0e-8
        v = chebvander(((t - 1) / (self.T - 1)).clip(-1, 1), self.w - 1)
        v[b | mask(t, 2)] = 0
        return np.c_[v, b]

    def pair(self, mat, mode="no"):
        t, m, c, gate = mat.T
        z = (t == 0) & (m > 1)
        co = t == 2
        a = np.where(co, 0.0, 0.5 / np.maximum(1, m))
        a[z] = 1.0 / (m[z] * (m[z] - 1))
        H = self.H(8 - 2 * t) * a[:, None] + self.H(8 + 2 * t) * 0.5
        H[z] = self.H([8]) / (m[z, None] - 1.0)
        A = np.zeros((len(t), self.nv))
        A[:, self.nu : -1] = H
        A[:, -1] = -a
        A[:, self.nk : self.tail0] = -self.ut(t, co)
        A[:, self.tail0 : self.Q] = -self.vt(t) * c[:, None]
        x = t * t
        D = x * (x - 1) * (x - 4) / 4096.0
        W = {
            "no": 0 * t,
            "non": gate * 0.001,
            "Z": D,
            "O": 0.01 * np.where((t > 1) & (~co), x * (x - 1) * (8 - x) / 48, 0.0),
            "cost": gate * 0.001 + 2.0 * D,
        }[mode]
        return A, W

    def diag(self, a, b, c):
        K = self.basis
        tag = abs(a) > 1.5
        A = np.zeros((len(a), self.nu))
        A[:, : self.nk] = K.diag(a)
        # remove 1/(n-1) scalar contribution
        A[:, self.s0 : self.nk] -= 1 / (K.n - 1)
        A[:, self.nk : self.tail0] = self.ut(abs(actual(a)) * 2, tag)
        A[:, self.Q] = tag
        A[:, self.R] = -1.0
        return A

    def core(self, a, b, c, n):
        K = self.basis
        A = (self.diag(a, b, c) + self.diag(b, a, c) + self.diag(c, b, a)) / 3 / (n - 2)
        A[:, : self.nk] += K.F(a, b, c)
        for t, u, v in [(a, b, c), (b, a, c), (c, a, b)]:
            A[:, self.tail0 : self.Q] += (
                self.vt(abs(actual(t)) * 2) * ((abs(u) > 1.5) & (abs(v) > 1.5))[:, None] / 3.0
            )
        return A

    def orb(self, X, n):
        out = np.zeros((len(X), self.nv))
        C = lambda *args: self.core(*args, n)
        for j in range(5):
            h = X[:, 0] == j
            if not h.any():
                continue
            a, b, c = X[h, 1:].T
            tag = 2 + 0 * a
            if not j:
                M = C(a, b, c)
            if j == 1:
                M = (C(tag, a, -b) + C(tag, a, a + b) + C(tag, b, a + b)) / 3
            if j == 2:
                b = 1 - a
                M = 0.5 * C(tag, a, -b) + 0.25 * (C(tag, tag, a) + C(tag, tag, b))
            if j == 3:
                M = (C(tag, tag, tag) + 3 * C(tag, tag, a)) / 4
            if j == 4:
                M = C(tag, tag, -tag)
                M[:, self.Q] -= 1
            out[h, : self.nu] = M
        return out

    def obj(self, n):
        n = np.atleast_1d(n)
        out = np.zeros((len(n), self.nv))
        out[:, self.R] = n - 1
        out[:, self.nu : -1] = 1.0 + self.fc / n[:, None]
        out[:, self.s0 : self.nk] = 1.0
        out[:, -1] = 65535.0 / n - 1
        return out


import time
