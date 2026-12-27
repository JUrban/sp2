"""Refine small support regions for the midpoint test."""

import numpy as np
from scipy import ndimage
import gpeaks


def refine(m, i, n):
    r0 = (m.R - 1.0) / m.T
    out = []

    def cheb(n):
        return (1.0 - np.cos(np.linspace(0, np.pi, n))) * 0.5

    def search(image, grid):
        class G:
            def check2(self, x, j):
                return m.check2(image(x), i)

        g = G()
        q = np.stack(np.meshgrid(*grid, indexing="ij"), axis=-1)
        w = g.check2(q.reshape(-1, 3), 0).reshape(q.shape[:3])
        use = (w >= ndimage.maximum_filter(w, 3)) & (w >= -3.0e-4)
        if not np.any(use):
            return
        t = np.argsort(-w[use])[:100]
        a, b = gpeaks.sharpen(g, q[use][t], w[use][t], 0, steps=11)
        out.append((image(a), b))

    a = cheb(max(10, n // 3))
    b = cheb(n)
    if i:

        def image(x):
            p, q, z = x.T
            s = r0 * p
            return np.c_[s, s + (r0 - s) * q, z]

        search(image, [a, a, b])

        def large(x):
            p, q, z = x.T
            return np.c_[r0 * p, r0 + (1 - r0) * q, z]

        search(large, [a, b, b])
    else:

        def one(x):
            p, q, z = x.T
            r = 1 - p * r0
            s = (1 - r0) * (1 - q)
            return np.c_[r, s / r, z]

        def two(x):
            p, q, z = x.T
            r = 1 - p * r0
            s = 1 - r0 + (r0 - p * r0) * q
            return np.c_[r, s / r, (1 - r0) * z / s]

        def three(x):
            p, q, z = x.T
            r = 1 - p * r0
            s = 1 - r0 + (r0 - p * r0) * q
            return np.c_[r, s / r, (1 - r0 + (s - 1 + r0) * z) / s]

        search(one, [a, b, b])
        search(two, [a, a, b])
        search(three, [a, a, a])
    if not out:
        return np.empty((0, 3)), np.empty(0)
    return np.vstack([v for v, w in out]), np.concatenate([w for v, w in out])
