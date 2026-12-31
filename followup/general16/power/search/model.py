"""Experimental coupled radial optimizer, no certification."""

import math, sys, os, time
from pathlib import Path
import numpy as np
from copy import deepcopy, copy

sys.path.insert(0, "kr")
from upper_bounds import edge_basis as eb
from upper_bounds import refine_9 as r9
from upper_bounds.refine_edges import dimension

H = float(os.getenv("WIDTH", "1.8"))
POW = int(os.getenv("POWER", "4"))
NN = float(os.getenv("TRIAL", "7100"))
DEG = int(os.getenv("D", "12")) if os.getenv("D", "12").isdigit() else 12
RANK = int(os.getenv("RANK", "7"))
FLOOR = float(os.getenv("PF", ".01"))
RB = int(os.getenv("RB", "1"))
MX = int(os.getenv("MX", "9"))
NR = 7 + MX
LEAF = float(os.getenv("LEAF", "1"))
INTER = float(os.getenv("INTER", "1"))
FS = float(os.getenv("FS", "2."))
OFFSETS = np.array([0.0, *map(float, filter(None, os.getenv("BS", "").split(",")))])


def enrich(f, npieces=1):
    old = len(f.b) // len(f.slope)
    assert old * len(f.slope) == len(f.b)
    if len(OFFSETS) > len(f.slope):
        assert list(OFFSETS[: len(f.slope)]) == list(f.slope)
        f.b = np.pad(f.b, (0, old * (len(OFFSETS) - len(f.slope))))
        f.slope = OFFSETS
    for k, c in enumerate(f.F[:15]):
        count = len(c) - f.deg[k] - 5
        assert count <= NR * npieces and count % npieces == 0
        b = len(c) - count
        extra = np.pad(
            c[b:].reshape(npieces, -1, c.shape[1]),
            ((0, 3 - npieces), (0, NR - count // npieces), (0, 0)),
        )
        f.F[k] = np.vstack([c[:b], extra.reshape(-1, c.shape[1])])
    return f


def weight(h):
    return (1 - h / H) ** POW


ANCHOR = float(os.getenv("ANCHOR", ".6"))
SHAPE = float(os.getenv("SHAPE", "0"))


def pairbase(x, nd):
    r = radius(x)
    if SHAPE == 0.0:
        return np.ones((*x.shape, nd)), r[..., None] * np.ones(nd)
    a = ANCHOR
    deg = np.arange(1, nd + 1)
    if SHAPE > 0:
        R = lambda x: (1.0 + np.asarray(x)[..., None] / 4.0) ** (deg * SHAPE * 0.5)
    else:
        R = lambda x: (1.0 - np.minimum(np.asarray(x)[..., None] / H, 0.82)) ** (SHAPE * deg / 7.0)
    w = R(x)
    v = R(a)
    r0 = radius(a)
    return w * (1.0 + r[..., None] / r0 * (1.0 / v - 1.0)), w * (r[..., None] / v)


def T(x, y):
    return (4 + x + y) / (2 * np.sqrt((4 + x) * (4 + y)))


def dgram(t):
    x, y, z = t.T
    return 1 + 2 * x * y * z - x * x - y * y - z * z


def canon(X):
    a = np.argsort(X[:, :3], axis=1)
    i = np.arange(len(X))[:, None]
    out = np.column_stack([X[i, a], X[i, a + 3]])
    return out


def unique(X, d=7):
    return X[np.sort(np.unique(X.round(d), axis=0, return_index=True)[1])]


def rows(T):
    return np.roll(T, -1, axis=1), np.roll(T, 1, axis=1)


def feasible(X):
    t = X[:, :3]
    h = X[:, 3:]
    a, b = rows(h)
    return (
        np.all(t < T(a, b) + 1.0e-10, axis=1)
        & (dgram(t) >= -1.0e-10)
        & np.all((h >= -1.0e-10) & (h <= H + 1.0e-10), axis=1)
    )


def charges(X, rules, N, endpoint=True):
    # each row [scale,center,a,b]. symmetric in endpoint order
    t = X[:, :3].ravel()
    u, v = [a.ravel() for a in rows(X[:, :3])]
    x = X[:, 3:]
    y, z = [a.ravel() * 0.25 for a in rows(x)]
    x = x.ravel() * 0.25
    wt = weight(x * 4)
    gamma = (N - 2) / (N - weight(y * 4) - weight(z * 4))
    delta = 1.0 / ((1 - x) * np.maximum(FLOOR, wt))
    G = np.zeros((len(X), len(rules)))
    for d in np.unique(rules[:, 0]):
        ii = np.flatnonzero(rules[:, 0] == d)
        s = rules[ii]
        ids = np.flatnonzero((d * t > s[:, 1].min() - 1) & (d * t < s[:, 1].max() + 1))
        r, l = np.nonzero(np.abs(t[ids, None] * d - s[:, 1]) < 1.0)
        r = ids[r]
        _, mz, a, b = s[l].T
        val = 1 - np.abs(t[r] * d - mz)
        L = 0.5 * (a * a + b * b) + a * b * t[r]
        pay = (
            np.maximum(np.maximum(0.0, a * u[r] + b * v[r]) ** 2 - L * (1 + x[r]), 0)
            + np.maximum(np.maximum(0.0, a * v[r] + b * u[r]) ** 2 - L * (1 + x[r]), 0)
        ) * 0.5

        def sub(h):
            return (
                0.5
                * (
                    np.maximum(0.0, np.maximum(a + b * t[r], 0.0) ** 2 - L * (1 + h))
                    + np.maximum(0.0, np.maximum(b + a * t[r], 0.0) ** 2 - L * (1 + h))
                )
                / (1 - h)
            )

        left = L - sub(y[r]) - sub(z[r]) if endpoint else L
        c = gamma[r] * left - (N - 2) * pay * delta[r]
        np.add.at(G, (r // 3, ii[l]), val * c)
    return G


def additions(t):
    # extra angle basis above .5, bounded
    v = np.maximum(t - 0.5, 0.0)
    w = v / (v + 0.05)
    return np.column_stack((w, w * w, w**3, w**4))


def radial(t):
    z = (np.minimum(t, 0.5) + 1) / 1.5
    parts = [z**4, z**12, z**30, additions(t)]
    if MX:
        parts.append(np.polynomial.chebyshev.chebvander(2 * z - 1, MX - 1))
    return np.column_stack(parts)


def radius(x):
    if RB == 2:
        return 1 - weight(x)
    if RB == 3:
        return x / (x + 0.3)
    return x / H


def basis(t, d, k):
    z = eb.evaluate(np.minimum(t, 0.5), d, k, True)
    if k <= 14:
        z = np.column_stack((z, additions(t)))
    return z


def start(name="wide", rk=11, cut=16):
    p = np.load(name + ".npz")
    L = p["rules"]
    f = p["fees"]
    d, e, k, a, b = L.T
    for m, h, j in [(0, 1, 1), (1, -1, -1), (2, 1, -1)]:
        a[k == m] = h
        b[k == m] = j
    f[k == 2] *= 2
    rules = np.column_stack((d, e, a, b))
    keep = f > 1.0e-10
    obj = Fit()
    obj.slope = np.zeros(1)
    obj.b = p["b"][:40].copy()
    obj.fees = f[keep]
    obj.rules = rules[keep]
    obj.F = []
    obj.deg = []
    extra = 1.0 / 3 if name == "wide" else 0.2
    for k in range(cut + 1):
        old = p["F" + str(k)]
        d = len(old) - 3
        C = old[: d + 1]
        if k <= 14:
            # retain the derivatives of the extra columns at small excess
            q = 0.4 / extra
            ext = np.vstack((old[-2] * q, old[-1] * q * q * 0.6, old[-1:] * np.zeros((2, 1))))
            C = np.vstack((C, ext, np.zeros((7, C.shape[1]))))
        qs = np.r_[np.linspace(-1, 0.5, 170), np.linspace(0.5, 0.65, 21)]
        z = basis(qs, d, k)
        vv = z @ C[: z.shape[1]]
        _, s, T = np.linalg.svd(vv * (1 - qs[:, None] ** 2) ** (k * 0.5), full_matrices=False)
        obj.F.append(C @ T[:rk].T)
        obj.deg.append(d)
    return enrich(obj)


class Fit:
    def __init__(self):
        self.N = NN

    def save(self, name, **extra):
        np.savez(
            name,
            size=self.N,
            anchor=ANCHOR,
            shape=SHAPE,
            parts=3,
            slope=self.slope,
            mx=MX,
            rb=RB,
            fees=self.fees,
            b=self.b,
            rules=self.rules,
            deg=self.deg,
            **{"F%d" % k: c for k, c in enumerate(self.F)},
            **extra,
        )

    def rates(self, step=1.0):
        n = self.N
        fr = np.full_like(self.fees, 120.0 * step / n**2)
        fr[self.rules[:, 2] > 0] *= 3.0
        bs = (
            np.minimum([dimension(16, k + 1) for k in range(len(self.b) // len(self.slope))], n)
            * step
            / n**2
        )
        speed = float(os.getenv("BF", "1"))
        cutoff = float(os.getenv("BC", "2"))
        bs = np.minimum(speed * bs, 0.001)
        bs = np.outer(np.minimum(1.0, cutoff**2 / (0.5 + self.slope**2)), bs).ravel()
        return bs, fr * float(os.getenv("RF", "1"))

    def prep(self, deg=DEG, rank=RANK):
        R = []
        for k, c in enumerate(self.F[:deg]):
            q = np.r_[np.linspace(-1, 0.5, 140), np.linspace(0.5, 0.65, 26)]
            q0 = basis(q, self.deg[k], k)
            w = (1 - q**2) ** (k * 0.5)

            def tran(v, t):
                _, s, l = np.linalg.svd(v * w[:, None], full_matrices=False)
                return l.T * np.minimum(200.0, t / (s + 1.0e-8))

            A = tran(q0, 9.0)
            if k <= 14:
                B = tran(radial(q), 12.0) * FS
                from scipy.linalg import block_diag

                A = block_diag(A, B, B * LEAF, B * INTER)
            r = np.linalg.svd(np.linalg.solve(A, c), full_matrices=False)[2]
            self.F[k] = c @ r.T
            R.append(A * min(dimension(16, k) ** 0.45, 320.0))
        self.trans = R
        self.rank = rank

    def values(self, X, grad=False):
        # t_i = product of leaves j and k of root i
        N = self.N
        m = N - 1
        t = X[:, :3]
        x = X[:, 3:]
        w = weight(x)
        u, v = rows(t)
        y, z = rows(w)
        gamma = (N - 2) / (N - y - z)
        # basis at positions t_i, one row per undirected edge
        vals = t.ravel()
        ps = [np.ones_like(t), t]
        for k in range(1, len(self.b) // len(self.slope)):
            ps.append(((14 + 2 * k) * t * ps[-1] - k * ps[-2]) / (14 + k))
        pair = np.stack(ps[1:], axis=-1)
        L0, L1 = pairbase(x, pair.shape[-1])
        cols = []
        for a in self.slope:
            h, j = rows(L0 + a * L1)
            w1 = gamma[..., None] * h * j
            w2 = gamma[..., None] * (
                0.5 * h * h * (y / (N - y))[..., None] + 0.5 * j * j * (z / (N - z))[..., None]
            )
            cols.append((pair * w1 + w2).mean(axis=1))
        pair = np.column_stack(cols)
        fees = charges(X, self.rules, N)
        diag = np.zeros_like(t)
        off = np.zeros_like(t)
        p = q = np.ones_like(t)
        power = np.ones_like(t)
        prod = (1 - u * u) * (1 - v * v)
        ww = 1 - t * t
        sr = radius(x)
        out = []
        # k,t_i either root j (adjacent to leaf k) or k (adjacent to leaf j)
        R, S = rows(sr)
        for k, c in enumerate(self.F):
            q0 = basis(vals, self.deg[k], k)
            f0 = (q0 @ c[: q0.shape[1]]).reshape(len(t), 3, -1)
            if k <= 14:
                z0 = radial(vals)
                g0, g1, g2 = [(z0 @ c1).reshape(len(t), 3, -1) for c1 in np.split(c[-3 * NR :], 3)]
                both = f0 + (R * S)[..., None] * g2
                fj = both + R[..., None] * g0 + S[..., None] * g1
                fk = both + S[..., None] * g0 + R[..., None] * g1
            else:
                fj = fk = f0
            # at root i: v=t_k uses fj for edge k; u=t_j uses fk for edge j
            gi = np.roll(fj, 1, axis=1)
            hi = np.roll(fk, -1, axis=1)
            off += q * np.sum(gi * hi, axis=2)
            diag += (
                gamma * power * 0.5 * (z * np.sum(fj * fj, axis=2) + y * np.sum(fk * fk, axis=2))
            )
            if grad and k < len(self.trans):
                # derivative at edge i of root j from off term at j
                r = self.rank
                uj = fj[:, :, :r] * (gamma * power * z / m)[..., None] + np.roll(
                    hi[:, :, :r] * ((1 - 1 / m) * q)[..., None], -1, axis=1
                )
                uk = fk[:, :, :r] * (gamma * power * y / m)[..., None] + np.roll(
                    gi[:, :, :r] * ((1 - 1 / m) * q)[..., None], 1, axis=1
                )
                all0 = q0.reshape(len(t), 3, -1).transpose(0, 2, 1) @ (uj + uk)
                if k <= 14:
                    all1 = z0.reshape(len(t), 3, -1).transpose(0, 2, 1) @ (
                        R[..., None] * uj + S[..., None] * uk
                    )
                    all2 = z0.reshape(len(t), 3, -1).transpose(0, 2, 1) @ (
                        S[..., None] * uj + R[..., None] * uk
                    )
                    all3 = z0.reshape(len(t), 3, -1).transpose(0, 2, 1) @ (
                        (R * S)[..., None] * (uj + uk)
                    )
                    all0 = np.concatenate([all0, all1, all2, all3], axis=1)
                out.append(
                    np.einsum("nab,ac->ncb", all0, self.trans[k], optimize=True).reshape(len(t), -1)
                    / (3 * N)
                )
            p, q = q, ((13 + 2 * k) * (t - u * v) * q - k * prod * p) / (13 + k)
            power *= ww
        score = pair @ self.b + fees @ self.fees + ((1 - 1 / m) * off + diag / m).mean(axis=1)
        scale = diag.mean(axis=1) + self.b.sum()
        if not grad:
            return score, scale
        return score, scale, pair, fees, out

    def move(self, p, step=1.0):
        y = copy(self)
        b, f = self.rates(step)
        db, df, dk = np.split(p, [len(b), len(f) + len(b)])
        y.b = self.b + b * db
        y.fees = self.fees + f * df
        y.F = list(self.F)
        for k, q in enumerate(self.trans):
            w = self.rank
            n = len(q) * w
            y.F[k] = self.F[k].copy()
            y.F[k][:, :w] += step / self.N * (q @ dk[:n].reshape(-1, w))
            dk = dk[n:]
        return y


def read(name, NN=NN):
    d = np.load(name)
    f = Fit()
    f.N = NN
    f.b = d["b"]
    f.rules = d["rules"]
    f.fees = d["fees"]
    f.deg = d["deg"]
    f.F = [d["F%d" % i] for i in range(len(f.deg))]
    f.slope = d["slope"] if "slope" in d else np.zeros(1)
    return enrich(f, int(d["parts"]) if "parts" in d else 1)


def test():
    f = start()
    a = np.load("wide.npz")
    X = np.column_stack((a["x"][:200], np.zeros((200, 3))))
    X[:100, 3:] = np.random.default_rng(42).uniform(0.05, 1.0, size=(100, 3))
    f.prep()
    r, sc, pp, ff, ds = f.values(X, True)
    p, q = f.rates()
    mat = np.column_stack([pp * p, ff * q, *ds])
    g = np.random.default_rng(41).normal(size=mat.shape[1])
    v = mat @ g
    h = 0.001
    u = (f.move(g, h).values(X)[0] - f.move(g, -h).values(X)[0]) / (2 * h)
    print(mat.shape, np.min(v), np.max(v), np.max(abs(v - u)), np.max(abs(v - u)) / np.max(abs(v)))
    print("initial", r.min(), r.max(), sc.min(), sc.max())
    print("all contact", r[100:].min(), r[100:].max())


if __name__ == "__main__":
    test()
