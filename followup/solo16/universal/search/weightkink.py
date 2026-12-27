"""Separation at the support of the price and its changes of slope."""

import numpy as np
from itertools import combinations
from scipy import ndimage
import gpeaks


def corners(m):
    L = [(0.0, 0.0), (1.0, 0.0), (1.0, -1.0), (0.5, -7 / 15)]
    for b in [0.25, 0.33, 0.4, 0.5, 0.75, 1.0, 2.0, 4.0]:
        L.append(((1 / 15 + b * b) / (1 + b) ** 2, -((1 - 2 * b) / 15 + b * b) / (1 + b) ** 2))
    e = m.eps
    # Lines in D=d/2-1, with each integer branch capped at its own height.
    J = 1 - e**2 / m.r
    terms = [(a + b * (1 + e) / J, -b / J, 1.0) for a, b in L if not (a == 1.0 and b == 0.0)]
    terms.append((-6 * e**2, 1.0, 1.0))
    terms.extend([(-32 * e - 31.0 / (n + 1), 32.0, 1.0 / n) for n in range(1, 10)])
    for b in [0.33, 0.4, 0.5, 0.6, 0.75, 1.0, 1.25, 1.5]:
        terms.append(
            (
                2 * b / (15 * (1 + b) ** 2) - (1 + (b >= 1.0)) * e**2,
                ((1 - 2 * b) / 15 + b * b) / (1 + b) ** 2,
                1.0,
            )
        )
    lines = [(a, b) for a, b, t in terms] + [(t, 0.0) for a, b, t in terms]
    arr = []
    for (a, b), (c, d) in combinations(lines, 2):
        if b == d:
            continue
        D = (a - c) / (d - b)
        if abs(max(min(t, x + y * D) for x, y, t in terms) - a - b * D) > 1.0e-10:
            continue
        r = 2 * (1 + D)
        if m.r < r <= 4 + 2 * e:
            arr.append(r)
    return np.unique(np.r_[m.r, arr, 4 + 2 * e])


def sep(m):
    eps = m.eps
    z = corners(m)
    W = []
    for a, b in zip(z, z[1:]):
        if b - a < 1.0e-10:
            continue

        def image(x):
            u, v, t = x.T
            h = u * eps
            p = h * v * 0.5
            q = h - p
            hi = 2 + h + 2 * np.sqrt((1 + p) * (1 + q))
            d = np.minimum(a + (b - a) * t, hi)
            return np.stack([p / m.T, q / m.T, (hi - d) / (hi - m.r)], axis=1)

        class Eval:
            def check2(self, x, i):
                return m.check2(image(x), 1)

        f = Eval()
        u = 0.5 - 0.5 * np.cos(np.linspace(0, np.pi, 11))
        v = np.linspace(0, 1, 7)
        t = 0.5 - 0.5 * np.cos(np.linspace(0, np.pi, int(22 + 95 * (b - a))))
        A = np.stack(np.meshgrid(u, v, t, indexing="ij"), axis=-1)
        B = f.check2(A.reshape(-1, 3), 0).reshape(A.shape[:3])
        use = B >= ndimage.maximum_filter(B, 3)
        p, w = gpeaks.sharpen(f, A[use], B[use], 0, steps=12)
        W.append((image(p), w))
    return np.vstack([v for v, w in W]), np.concatenate([w for v, w in W])


def separate(m, i, n):
    x, y = gpeaks.separate(m, i, n)
    if i:
        v, w = sep(m)
        x = np.vstack([x, v])
        y = np.r_[y, w]
    return x, y
