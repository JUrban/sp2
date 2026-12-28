from pathlib import Path
import numpy as np, json, os

TABLE = np.array(json.loads(Path(__file__).with_name("table.json").read_text())) / 100000.0
X = np.arange(len(TABLE)) * 0.001 + 1.0
C = float(os.getenv("C0", "540"))
POWER = int(os.getenv("POWER", "6"))
E = 0.0045


def f(t):
    return np.maximum(0.0, 1.0 - (t / E) ** POWER)


def row(T, x):
    return C * C * (1 - x) * f(x * T)


def add(T, x, y, d):
    return (2 * f(x * T) * f(y * T)) * (
        np.interp(d, X, TABLE) - (2 * C - 243.05) * f(d - 1.0) * (1.0 - (d - 1.0) / T)
    )


def term(T, L, i):
    x, y, z = L.T
    if i:
        r, s = 1 + T * x, 1 + T * y
        hi = r + s + 2 * np.sqrt(r * s)
        d = hi + z * (1 + T - hi)
        return add(T, x, y, d)
    u, v, w = 1 - x, 1 - x * y, 1 - x * y * z
    return add(T, u, v, 1 + T * w) + z * add(T, u, w, 1 + T * v) + y * z * add(T, v, w, 1 + T * u)


def small(m, i):
    from gpeaks import sharpen
    from scipy.ndimage import maximum_filter

    u = E / m.T
    if not i:
        x = 1 - u * np.linspace(0, 1.012, 8)
        y = 1 - u * np.linspace(0, 1.012, 8)
        z = np.unique(
            np.r_[
                1 - u * np.linspace(0, 1.02, 11),
                np.linspace(0, 1, 71),
                1.0 - (X[X < 1 + m.T] - 1) / m.T,
            ]
        )
        g = np.stack(np.meshgrid(x, y, z, indexing="ij"), axis=-1)
    else:
        x = y = u * np.linspace(0, 1.05, 9)
        z = np.unique(np.r_[X[X >= m.r], 2.01817, np.linspace(m.r, 2.52, 71)])
        g = np.stack(np.meshgrid(x, y, z, indexing="ij"), axis=-1)
        a, b, d = g.reshape(-1, 3).T
        r, s = 1 + m.T * a, 1 + m.T * b
        hi = r + s + 2 * np.sqrt(r * s)
        d[:] = (hi - d) / (hi - m.r)
    D = m.check2(g.reshape(-1, 3), i).reshape(g.shape[:3])
    q = D >= maximum_filter(D, size=3)
    p, v = g[q], D[q]
    j = np.argsort(-v)[:80]
    return sharpen(m, p[j], v[j], i, steps=14)
