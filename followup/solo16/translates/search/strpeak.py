"""Separation for tightly curved ridges. For proposing cuts only."""

import numpy as np
from scipy import ndimage
import os


def sharpen(m, p, f, i, steps=9):
    L = np.array([1.0, 1.0, float(i < 2)])
    D = np.vstack([np.eye(3), [1, 1, 0], [1, 0, 1], [0, 1, 1]])
    E = np.eye(3)[None, :, :]
    for j in range(steps):
        eps = 0.0002 if j < steps - 3 else 0.000018
        q = np.vstack([d[None, :] * eps + p for d in np.vstack([D, -D])])
        y = m.check2(q, i).reshape(2, 6, -1)
        g = (y[0, :3] - y[1, :3]).T / (2 * eps)
        d = ((y[0] + y[1] - 2 * f) / eps**2).T
        a, b, c = d[:, :3].T
        u, v, w = ((d[:, 3:] - d[:, [0, 0, 1]] - d[:, [1, 2, 2]]) * 0.5).T
        H = np.stack([a, u, v, u, b, w, v, w, c], axis=1).reshape(-1, 3, 3)
        ok = ((p > L + 2.0e-10) | (g > 0)) & ((p < L + 1.0 - 2.0e-10) | (g < 0))
        g = g * ok
        H = -H * ok[:, :, None] * ok[:, None, :] + (~ok)[:, :, None] * E
        eig, U = np.linalg.eigh(H)
        r = np.maximum(eig, 1.0e-6 * np.maximum(1.0e-6, eig[:, -1:]))
        path = U @ ((U.swapaxes(1, 2) @ g[:, :, None]) / r[:, :, None])
        v0 = path[:, :, 0]
        v0 *= np.minimum(1.0, 0.04 / np.maximum(1.0e-18, np.max(abs(v0), axis=1)))[:, None]
        T = (
            p[None]
            + np.array([1.0, 0.65, 0.35, 0.15, 0.06, 0.02, 0.004])[:, None, None] * v0[None, :]
        )
        T = np.clip(T, L, L + 1)
        b = m.check2(T.reshape(-1, 3), i).reshape(len(T), -1)
        k = np.argmax(b, axis=0)
        l = np.where(b[k, np.arange(len(p))] > f)[0]
        if len(l) == 0:
            break
        p[l] = T[k[l], l]
        f[l] = b[k[l], l]
    if i != 3:
        p[:, : 2 + (i == 0)] = np.sort(p[:, : 2 + (i == 0)], axis=1)
    return p, f


def seed(m, i, n):
    shape = (n, n, n if i in (0, 1, 4, 5) else n // 2 + 1)
    ix = np.indices(shape, dtype=np.int32).reshape(3, -1).T
    if i != 3:
        ix = ix[ix[:, 0] <= ix[:, 1]]
    if i == 0:
        ix = ix[ix[:, 1] <= ix[:, 2]]
    L = np.array([1.0, 1.0, float(i < 2)])

    def cheb(t):
        return (1 - np.cos(np.linspace(0, np.pi, t))) * 0.5

    p = L + np.stack([cheb(k)[v] for k, v in zip(shape, ix.T)], axis=1)
    y = m.check2(p, i)
    full = np.full(shape, -np.inf)
    full[tuple(ix.T)] = y
    ii = np.where(y >= ndimage.maximum_filter(full, size=3)[tuple(ix.T)])[0]
    ii = ii[np.argsort(-y[ii])[:230]]
    return p[ii], y[ii]


def separate(m, i, n, old):
    p, f = old(i, n)
    for k in (n - 9, n + 14) if i != 5 else (n - 9, n, n + 14, n + 33):
        a, b = seed(m, i, k)
        p = np.vstack([p, a])
        f = np.r_[f, b]
    return sharpen(m, p, f, i, steps=12)
